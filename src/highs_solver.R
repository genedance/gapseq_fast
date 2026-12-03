# Optional HiGHS-backed FBA. Falls back to cobra::fba (GLPK) when the highs
# package is unavailable or errors. Returns a cobra FluxPrediction-compatible
# object with stat = 5 for optimal (matching the GLPK convention used in
# gf.suite.R, where stat <- c(2, 5)).

gf_highs_available <- function() {
  requireNamespace("highs", quietly = TRUE)
}

fba_highs <- function(mod) {
  S <- mod@S
  n <- ncol(S)
  res <- highs::highs_solve(L = mod@obj_coef, lower = mod@lowbnd, upper = mod@uppbnd,
                            A = S, lhs = rep(0, nrow(S)), rhs = rep(0, nrow(S)),
                            types = rep(1L, n), maximum = TRUE)
  st <- if (res$status == 7L) 5L else 0L
  new("FluxPrediction", stat = st, obj = res$objective_value,
      fluxes = as.numeric(res$primal_solution), algorithm = "highs",
      ok = as.integer(st == 5L), ok_term = as.character(res$status_message),
      stat_term = as.character(res$status_message), obj_sec = NA_real_,
      redCosts = rep(NA_real_, n))
}

# Memoization of LP solutions: the gapfill loops re-solve identical
# (S, bounds, objective) models many times. The key is built from the exact
# contents, so a hit implies an identical LP. Cache is capped to bound memory.
.gf_fba_cache <- new.env(parent = emptyenv())
.gf_fba_cache_n <- 0L
.gf_fba_cache_max <- 500L

gf_fba <- function(mod) {
  if (!gf_highs_available())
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
