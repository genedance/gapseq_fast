# Optional HiGHS-backed FBA. Falls back to cobra::fba (GLPK) when the highs
# package is unavailable or errors. Returns a cobra FluxPrediction-compatible
# object with stat = 5 for optimal (matching the GLPK convention used in
# gf.suite.R, where stat <- c(2, 5)).

gf_highs_available <- function() {
  requireNamespace("highs", quietly = TRUE)
}

# --- Persistent HiGHS solver with basis hot start ---
# The gap-fill loops re-solve LPs whose constraint matrix is unchanged while
# only bounds or objective coefficients differ (reaction essentiality testing,
# pFBA coefficient relaxation, medium changes). The one-shot highs_solve()
# re-uploads and re-presolves the full model on every call. When the r-highs
# persistent solver API is available (r-highs >= 1.14), we instead keep one
# solver instance per constraint matrix and push only the differences
# (change_variable_bounds / set_objective), so HiGHS reuses the previous basis.
# Falls back to the one-shot path when the persistent API is unavailable.

.gf_hs <- new.env(parent = emptyenv())
.gf_hs_stats <- new.env(parent = emptyenv())
for (nm in c("calls", "rebuilds", "extends", "rows_added", "cols_added",
             "bound_updates", "obj_updates", "iters",
             "solve_time", "oneshot_calls", "oneshot_time"))
  assign(nm, 0, envir = .gf_hs_stats)
.gf_hs_instrument <- FALSE

gf_hs_available <- function() {
  if (nzchar(Sys.getenv("GAPSEQ_HS_DISABLE", ""))) return(FALSE)
  gf_highs_available() && requireNamespace("rlang", quietly = TRUE) &&
    all(c("highs_model", "hi_new_solver", "hi_solver_run", "hi_solver_status",
          "hi_solver_info", "hi_solver_get_solution", "hi_solver_set_option",
          "hi_solver_change_variable_bounds", "hi_solver_set_objective",
          "hi_solver_status_message") %in% getNamespaceExports("highs"))
}

hs_reset <- function() {
  .gf_hs$solvers <- list()
  .gf_hs$tick <- 0L
}

# Small LRU cache of persistent solvers keyed by constraint-matrix hash, so
# alternating LP shapes (e.g. FBA on S and pFBA on the doubled [S,-S]) both
# keep their basis instead of rebuilding on every switch.
.gf_hs_max_solvers <- 4L

hs_stats_report <- function() {
  cat("solver stats (instrumented):\n")
  cat("  hot-start LP solves: ", .gf_hs_stats$calls, "\n")
  cat("  solver (re)builds:   ", .gf_hs_stats$rebuilds, "\n")
  cat("  incremental extends: ", .gf_hs_stats$extends,
      " (rows +", .gf_hs_stats$rows_added, ", cols +", .gf_hs_stats$cols_added, ")\n")
  cat("  bound updates:       ", .gf_hs_stats$bound_updates, "\n")
  cat("  objective updates:   ", .gf_hs_stats$obj_updates, "\n")
  cat("  simplex iterations:  ", .gf_hs_stats$iters, "\n")
  cat("  time in hi_solver_run:", round(.gf_hs_stats$solve_time, 3), "s\n")
  cat("  one-shot LP solves:  ", .gf_hs_stats$oneshot_calls, "\n")
  cat("  time in highs_solve: ", round(.gf_hs_stats$oneshot_time, 3), "s\n")
}

# HiGHS treats |bound| >= 1e30 as infinite (kHighsInf)
hs_fix_inf <- function(x) {
  inf <- is.infinite(x)
  if (any(inf)) x[inf] <- sign(x[inf]) * 1e30
  x
}

hs_diff_idx <- function(new, old) {
  if (is.null(old) || length(new) != length(old)) return(seq_along(new))
  same <- (is.na(new) & is.na(old)) | (!is.na(new) & !is.na(old) & new == old)
  which(!same)
}

# One-shot solve via highs_solve() (full model upload + presolve). Used as
# fallback and for LPs where a warm basis does not help. Returns the same
# list structure as hs_solve().
hs_oneshot <- function(S, obj_coef, lowbnd, uppbnd, maximum = TRUE) {
  n <- ncol(S)
  t0 <- proc.time()[["elapsed"]]
  res <- highs::highs_solve(L = obj_coef, lower = lowbnd, upper = uppbnd,
                            A = S, lhs = rep(0, nrow(S)), rhs = rep(0, nrow(S)),
                            types = rep.int(1L, n), maximum = maximum)
  el <- proc.time()[["elapsed"]] - t0
  iters <- tryCatch(res$info$simplex_iteration_count, error = function(e) NA_integer_)
  if (isTRUE(.gf_hs_instrument)) {
    .gf_hs_stats$oneshot_calls <- .gf_hs_stats$oneshot_calls + 1L
    .gf_hs_stats$oneshot_time <- .gf_hs_stats$oneshot_time + el
  }
  if (nzchar(Sys.getenv("GAPSEQ_HS_DEBUG", "")))
    cat(sprintf("OS %dx%d nnz=%d t=%.4f it=%d\n", nrow(S), ncol(S), length(S@x),
                el, if (is.na(iters)) -1L else iters), file = stderr())
  list(stat = res$status, obj = res$objective_value,
       fluxes = as.numeric(res$primal_solution),
       msg = as.character(res$status_message), iters = iters, rebuilt = NA)
}

# Solve obj_coef'v (max if maximum) s.t. S v = 0, lowbnd <= v <= uppbnd on the
# persistent solver. Returns list(stat, obj, fluxes, msg, iters, rebuilt).
hs_matrix_hash <- function(S) {
  rlang::hash(list(d = S@Dim, i = S@i, p = S@p, x = S@x))
}

# Try to extend a cached solver incrementally when the new constraint matrix
# appends rows/columns to a cached one. gapseq model mutations are append-only
# (addReact/add_met_sink append at the end), so instead of rebuilding the
# solver we push the new rows (hi_solver_add_rows) and columns
# (hi_solver_add_cols) and keep the previous basis. Returns list(entry,
# from_key) or NULL when no cached matrix is a top-left block of S.
hs_try_extend <- function(solvers, S, obj_coef, lowbnd, uppbnd, maximum) {
  new_nrow <- nrow(S)
  new_ncol <- ncol(S)
  # most recently used entries first: append chains match their parent matrix
  ord <- order(vapply(solvers, function(e) e$last, integer(1)), decreasing = TRUE)
  for (ki in ord) {
    k <- names(solvers)[ki]
    e <- solvers[[k]]
    if (!identical(e$maximum, maximum)) next
    old_nrow <- e$dim[1L]
    old_ncol <- e$dim[2L]
    if (new_nrow < old_nrow || new_ncol < old_ncol) next
    if (new_nrow == old_nrow && new_ncol == old_ncol) next
    dn_row <- new_nrow - old_nrow
    dn_col <- new_ncol - old_ncol
    # Reject shape-changing "extensions": the pFBA doubled matrix [A,-A]
    # prefix-matches A, but doubling a solver costs as much as rebuilding and
    # destroys the cached FBA entry. gapseq's genuine mutations append small
    # blocks (single sinks, candidate batches), so only extend when the
    # appended block is small relative to the cached matrix.
    if (dn_col > max(256L, old_ncol %/% 4L)) next
    if (dn_row > max(256L, old_nrow %/% 4L)) next
    block <- S[seq_len(old_nrow), seq_len(old_ncol), drop = FALSE]
    if (!identical(hs_matrix_hash(block), e$hash)) next
    best <- list(entry = e, from_key = k, old_nrow = old_nrow, old_ncol = old_ncol,
                 dn_row = dn_row, dn_col = dn_col)
    break
  }
  if (!exists("best", inherits = FALSE)) return(NULL)
  e <- best$entry
  old_nrow <- best$old_nrow
  old_ncol <- best$old_ncol
  dn_row <- best$dn_row
  dn_col <- best$dn_col
  k <- best$from_key
  solver <- e$solver
  if (dn_row > 0L) {
    # new rows x old cols block as row-wise (CSR) triplets
    sub <- S[(old_nrow + 1L):new_nrow, seq_len(old_ncol), drop = FALSE]
    tri <- as(sub, "TsparseMatrix")
    ord <- order(tri@i, tri@j)
    ri <- tri@i[ord]
    cj <- tri@j[ord]
    vv <- tri@x[ord]
    if (length(vv) > 0L) {
      start <- c(0L, cumsum(tabulate(ri + 1L, nbins = dn_row)))[seq_len(dn_row)]
      highs::hi_solver_add_rows(solver, rep(0, dn_row), rep(0, dn_row),
                                as.integer(start), as.integer(cj), as.double(vv))
    } else {
      # no nonzeros: pass a single explicit zero (harmless) to satisfy the API
      highs::hi_solver_add_rows(solver, rep(0, dn_row), rep(0, dn_row),
                                rep(0L, dn_row), 0L, 0.0)
    }
  }
  if (dn_col > 0L) {
    # new cols x all rows as column-wise (CSC) slices of the dgCMatrix slots
    p0 <- S@p[old_ncol + 1L]
    p1 <- S@p[new_ncol + 1L]
    start <- S@p[(old_ncol + 1L):new_ncol] - p0
    cols <- (old_ncol + 1L):new_ncol
    if (p1 > p0) {
      idx <- (p0 + 1L):p1
      highs::hi_solver_add_cols(solver, as.double(obj_coef[cols]),
                                as.double(lowbnd[cols]), as.double(uppbnd[cols]),
                                as.integer(start), as.integer(S@i[idx]), as.double(S@x[idx]))
    } else {
      highs::hi_solver_add_cols(solver, as.double(obj_coef[cols]),
                                as.double(lowbnd[cols]), as.double(uppbnd[cols]),
                                as.integer(start), 0L, 0.0)
    }
  }
  # diff bounds/objective over the pre-existing columns only (new columns
  # were added with their current values)
  old.cols <- seq_len(old_ncol)
  b.chg <- union(hs_diff_idx(lowbnd[old.cols], e$lb), hs_diff_idx(uppbnd[old.cols], e$ub))
  if (length(b.chg) > 0L) {
    highs::hi_solver_change_variable_bounds(solver, b.chg - 1L, lowbnd[b.chg], uppbnd[b.chg])
    if (isTRUE(.gf_hs_instrument)) .gf_hs_stats$bound_updates <- .gf_hs_stats$bound_updates + 1L
  }
  o.chg <- hs_diff_idx(obj_coef[old.cols], e$obj)
  if (length(o.chg) > 0L) {
    highs::hi_solver_set_objective(solver, o.chg - 1L, obj_coef[o.chg])
    if (isTRUE(.gf_hs_instrument)) .gf_hs_stats$obj_updates <- .gf_hs_stats$obj_updates + 1L
  }
  e$dim <- c(new_nrow, new_ncol)
  e$hash <- hs_matrix_hash(S)
  e$lb <- lowbnd
  e$ub <- uppbnd
  e$obj <- obj_coef
  if (nzchar(Sys.getenv("GAPSEQ_HS_DEBUG", "")))
    cat(sprintf("HS-EXTEND %dx%d -> %dx%d (dn_row=%d dn_col=%d)\n",
                old_nrow, old_ncol, new_nrow, new_ncol, dn_row, dn_col), file = stderr())
  if (isTRUE(.gf_hs_instrument)) {
    .gf_hs_stats$extends <- .gf_hs_stats$extends + 1L
    .gf_hs_stats$rows_added <- .gf_hs_stats$rows_added + dn_row
    .gf_hs_stats$cols_added <- .gf_hs_stats$cols_added + dn_col
  }
  return(list(entry = e, from_key = k))
}

hs_solve <- function(S, obj_coef, lowbnd, uppbnd, maximum = TRUE) {
  lowbnd <- hs_fix_inf(lowbnd)
  uppbnd <- hs_fix_inf(uppbnd)
  key <- paste0(hs_matrix_hash(S), "|", maximum)
  rebuilt <- FALSE
  if (is.null(.gf_hs$solvers)) hs_reset()
  solvers <- .gf_hs$solvers
  entry <- solvers[[key]]
  if (is.null(entry)) {
    ext <- hs_try_extend(solvers, S, obj_coef, lowbnd, uppbnd, maximum)
    if (!is.null(ext)) {
      solvers[[ext$from_key]] <- NULL
      entry <- ext$entry
    } else {
      m <- highs::highs_model(L = obj_coef, lower = lowbnd, upper = uppbnd,
                              A = S, lhs = rep(0, nrow(S)), rhs = rep(0, nrow(S)),
                              types = rep.int(1L, length(obj_coef)), maximum = maximum)
      solver <- highs::hi_new_solver(m)
      highs::hi_solver_set_option(solver, "output_flag", FALSE)
      # HiGHS re-presolves after structural changes (appended rows/cols), which
      # pays off; on bound-only changes it is roughly neutral
      # (override with GAPSEQ_HS_PRESOLVE=off)
      highs::hi_solver_set_option(solver, "presolve",
                                  Sys.getenv("GAPSEQ_HS_PRESOLVE", "on"))
      entry <- list(solver = solver, dim = dim(S), hash = hs_matrix_hash(S),
                    lb = lowbnd, ub = uppbnd, obj = obj_coef, maximum = maximum,
                    last = 0L)
      rebuilt <- TRUE
      if (isTRUE(.gf_hs_instrument)) .gf_hs_stats$rebuilds <- .gf_hs_stats$rebuilds + 1L
    }
  } else {
    solver <- entry$solver
    b.chg <- union(hs_diff_idx(lowbnd, entry$lb), hs_diff_idx(uppbnd, entry$ub))
    if (length(b.chg) > 0) {
      highs::hi_solver_change_variable_bounds(solver, b.chg - 1L, lowbnd[b.chg], uppbnd[b.chg])
      entry$lb <- lowbnd
      entry$ub <- uppbnd
      if (isTRUE(.gf_hs_instrument)) .gf_hs_stats$bound_updates <- .gf_hs_stats$bound_updates + 1L
    }
    o.chg <- hs_diff_idx(obj_coef, entry$obj)
    if (length(o.chg) > 0) {
      highs::hi_solver_set_objective(solver, o.chg - 1L, obj_coef[o.chg])
      entry$obj <- obj_coef
      if (isTRUE(.gf_hs_instrument)) .gf_hs_stats$obj_updates <- .gf_hs_stats$obj_updates + 1L
    }
  }
  .gf_hs$tick <- .gf_hs$tick + 1L
  entry$last <- .gf_hs$tick
  if (length(solvers) >= .gf_hs_max_solvers && is.null(solvers[[key]]))
    solvers[[which.min(vapply(solvers, function(e) e$last, integer(1)))]] <- NULL
  solvers[[key]] <- entry
  .gf_hs$solvers <- solvers
  solver <- entry$solver
  t0 <- proc.time()[["elapsed"]]
  highs::hi_solver_run(solver)
  el <- proc.time()[["elapsed"]] - t0
  st <- highs::hi_solver_status(solver)
  info <- highs::hi_solver_info(solver)
  sol <- highs::hi_solver_get_solution(solver)
  msg <- highs::hi_solver_status_message(solver)
  if (isTRUE(.gf_hs_instrument)) {
    .gf_hs_stats$calls <- .gf_hs_stats$calls + 1L
    .gf_hs_stats$solve_time <- .gf_hs_stats$solve_time + el
    .gf_hs_stats$iters <- .gf_hs_stats$iters + info$simplex_iteration_count
  }
  if (nzchar(Sys.getenv("GAPSEQ_HS_DEBUG", "")))
    cat(sprintf("HS %dx%d nnz=%d t=%.4f it=%d %s\n", nrow(S), ncol(S), length(S@x),
                el, info$simplex_iteration_count,
                if (rebuilt) "rebuild" else "hit"), file = stderr())
  list(stat = st, obj = info$objective_function_value,
       fluxes = as.numeric(sol$col_value), msg = as.character(msg),
       iters = info$simplex_iteration_count, rebuilt = rebuilt)
}

# Hot start wins on small/medium models with incremental changes, but HiGHS
# skips presolve when a warm basis exists, so on large highly-reducible models
# (e.g. the full SEED reaction model used in gapfill4) the one-shot path with
# presolve is faster. Use the hot path only below this nonzero threshold
# (override with GAPSEQ_HS_MAX_NNZ, e.g. Inf to always use hot start).
hs_max_nnz <- function() {
  as.numeric(Sys.getenv("GAPSEQ_HS_MAX_NNZ", "30000"))
}

hs_enabled_for <- function(S) {
  gf_hs_available() && length(S@x) <= hs_max_nnz()
}

fba_highs <- function(mod) {
  S <- mod@S
  n <- ncol(S)
  hot <- hs_enabled_for(S)
  if (hot)
    r <- hs_solve(S, mod@obj_coef, mod@lowbnd, mod@uppbnd, maximum = TRUE)
  else
    r <- hs_oneshot(S, mod@obj_coef, mod@lowbnd, mod@uppbnd, maximum = TRUE)
  st <- if (r$stat == 7L) 5L else 0L
  new("FluxPrediction", stat = st, obj = r$obj,
      fluxes = r$fluxes, algorithm = if (hot) "highs (hot start)" else "highs",
      ok = as.integer(st == 5L), ok_term = r$msg,
      stat_term = r$msg, obj_sec = NA_real_,
      redCosts = rep(NA_real_, n))
}

# Memoization of LP solutions: the gapfill loops re-solve identical
# (S, bounds, objective) models many times. The key is built from the exact
# contents, so a hit implies an identical LP. Cache is capped to bound memory.
# HiGHS reimplementation of cobra::pfbaHeuristic (forward/backward split LP,
# same objective regularization), returning a FluxPrediction-compatible object.
pfba_highs <- function(mod, costcoeffw = NULL, pFBAcoeff = 1e-06) {
  if (constraint_num(mod) > 0)
    return(cobra::pfbaHeuristic(mod, costcoeffw = costcoeffw, pFBAcoeff = pFBAcoeff))
  nc <- react_num(mod)
  if (is.null(costcoeffw)) fw <- rep(1, nc) else fw <- costcoeffw
  MAX <- COBRAR_SETTINGS("MAXIMUM")
  aS <- mod@S
  aLB <- ifelse(mod@lowbnd > 0, mod@lowbnd, 0)
  aUB <- ifelse(mod@uppbnd > 0, mod@uppbnd, 0)
  bLB <- ifelse(-mod@uppbnd > 0, -mod@uppbnd, 0)
  bUB <- ifelse(-mod@lowbnd > 0, -mod@lowbnd, 0)
  newS <- cbind(aS, -aS)
  newLB <- c(aLB, bLB)
  newUB <- c(aUB, bUB)
  newUB <- ifelse(abs(newUB) > MAX, sign(newUB) * MAX, newUB)
  newLB <- ifelse(abs(newLB) > MAX, sign(newLB) * MAX, newLB)
  if (mod@obj_dir == "maximize")
    newObj <- c(mod@obj_coef, -mod@obj_coef) - pFBAcoeff * c(fw, fw)
  else
    newObj <- c(mod@obj_coef, -mod@obj_coef) + pFBAcoeff * c(fw, fw)
  hot <- hs_enabled_for(newS)
  if (hot)
    r <- hs_solve(newS, newObj, newLB, newUB, maximum = (mod@obj_dir == "maximize"))
  else
    r <- hs_oneshot(newS, newObj, newLB, newUB, maximum = (mod@obj_dir == "maximize"))
  st <- if (r$stat == 7L) 5L else 0L
  fwflx <- r$fluxes[1:nc]
  bwflx <- r$fluxes[(nc + 1):(2 * nc)]
  lp_fluxes <- as.numeric(ifelse(bwflx > fwflx, -bwflx, fwflx))
  objRes <- as.numeric(lp_fluxes %*% mod@obj_coef)
  new("FluxPrediction",
      algorithm = if (hot) "pFBA (heuristic, highs, hot start)" else "pFBA (heuristic, highs)",
      stat = st, obj = objRes,
      fluxes = lp_fluxes, ok = as.integer(st == 5L),
      ok_term = r$msg, stat_term = r$msg,
      obj_sec = r$obj, redCosts = rep(NA_real_, nc))
}

gf_pfba <- function(mod, costcoeffw = NULL, pFBAcoeff = 1e-06) {
  if (gf_highs_available()) {
    if (requireNamespace("rlang", quietly = TRUE)) {
      key <- rlang::hash(list(pfba = TRUE, ncol = ncol(mod@S), nrow = nrow(mod@S),
                              obj = which(mod@obj_coef != 0), lb = mod@lowbnd,
                              ub = mod@uppbnd, Si = as.integer(mod@S@i),
                              Sp = as.integer(mod@S@p), Sx = mod@S@x,
                              w = costcoeffw, c = pFBAcoeff))
      hit <- .gf_fba_cache[[key]]
      if (!is.null(hit))
        return(hit)
      sol <- tryCatch(pfba_highs(mod, costcoeffw = costcoeffw, pFBAcoeff = pFBAcoeff),
                      error = function(e) cobra::pfbaHeuristic(mod, costcoeffw = costcoeffw, pFBAcoeff = pFBAcoeff))
      if (.gf_fba_cache_n >= .gf_fba_cache_max) {
        rm(list = ls(.gf_fba_cache), envir = .gf_fba_cache)
        .gf_fba_cache_n <<- 0L
      }
      .gf_fba_cache[[key]] <- sol
      .gf_fba_cache_n <<- .gf_fba_cache_n + 1L
      return(sol)
    }
    return(tryCatch(pfba_highs(mod, costcoeffw = costcoeffw, pFBAcoeff = pFBAcoeff),
                    error = function(e) cobra::pfbaHeuristic(mod, costcoeffw = costcoeffw, pFBAcoeff = pFBAcoeff)))
  }
  cobra::pfbaHeuristic(mod, costcoeffw = costcoeffw, pFBAcoeff = pFBAcoeff)
}

.gf_fba_cache <- new.env(parent = emptyenv())
.gf_fba_cache_n <- 0L
.gf_fba_cache_max <- 500L

gf_fba <- function(mod) {  if (!gf_highs_available())
    return(cobra::fba(mod))
  if (!requireNamespace("rlang", quietly = TRUE))
    return(tryCatch(fba_highs(mod), error = function(e) cobra::fba(mod)))
  key <- rlang::hash(list(ncol = ncol(mod@S), nrow = nrow(mod@S),
                          obj = which(mod@obj_coef != 0), lb = mod@lowbnd,
                          ub = mod@uppbnd, Si = as.integer(mod@S@i),
                          Sp = as.integer(mod@S@p), Sx = mod@S@x))
  hit <- .gf_fba_cache[[key]]
  if (!is.null(hit))
    return(hit)
  sol <- tryCatch(fba_highs(mod), error = function(e) cobra::fba(mod))
  if (.gf_fba_cache_n >= .gf_fba_cache_max) {
    rm(list = ls(.gf_fba_cache), envir = .gf_fba_cache)
    .gf_fba_cache_n <<- 0L
  }
  .gf_fba_cache[[key]] <- sol
  .gf_fba_cache_n <<- .gf_fba_cache_n + 1L
  sol
}

# Benchmark instrumentation: set GAPSEQ_HS_INSTRUMENT=1 to count LP solves,
# solver rebuilds, incremental updates, iterations and solver time; the report
# is printed when the R session ends. Set GAPSEQ_HS_DISABLE=1 to force the
# one-shot highs_solve() path (baseline comparison).
if (nzchar(Sys.getenv("GAPSEQ_HS_INSTRUMENT", ""))) {
  .gf_hs_instrument <- TRUE
  reg.finalizer(.gf_hs_stats, function(e) hs_stats_report(), onexit = TRUE)
}
