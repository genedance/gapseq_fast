args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("Usage: Rscript community_dynfba.R <base_model.RDS> <medium.csv> <out_prefix> [exo_rxn_id] [hours] [dt]\n")
  cat("Two-species community dynFBA with one shared extracellular (e0) pool.\n")
  cat("Species 1 (WT) keeps the exoenzyme e0 reaction; species 2 (mutant) lacks it.\n")
  q(status = 1)
}
base.file <- args[1]
medium.file <- args[2]
out.prefix <- args[3]
exo.rxn <- if (length(args) >= 4) args[4] else "rxn90038_c0_e0"
hours <- if (length(args) >= 5) as.numeric(args[5]) else 24
dt <- if (length(args) >= 6) as.numeric(args[6]) else 0.1

suppressMessages(library(cobrar))
suppressMessages(library(data.table))
suppressMessages(library(Matrix))

mod <- readRDS(base.file)
media <- fread(medium.file, header = T, select = 1:3, col.names = c("compounds", "name", "maxFlux"))

met.id <- mod@met_id
rxn.id <- mod@react_id
S <- as(mod@S, "dgCMatrix")
lb <- mod@lowbnd
ub <- mod@uppbnd
obj <- mod@obj_coef
e0.comp <- which(mod@mod_compart == "e0")
is.e0.met <- mod@met_comp == mod@mod_compart[e0.comp]
is.ex <- grepl("^EX_", rxn.id)
met.in.rxn <- lapply(seq_len(ncol(S)), function(j) which(S[, j] != 0))
rxn.e0only <- vapply(met.in.rxn, function(nz) all(is.e0.met[nz]), logical(1))
is.ex.shared <- is.ex & rxn.e0only

internal.mets <- met.id[!is.e0.met]
e0.mets <- met.id[is.e0.met]
species <- c("s1", "s2")
comm.mets <- c(e0.mets, paste0(internal.mets, "_s1"), paste0(internal.mets, "_s2"))
met.idx <- setNames(seq_along(comm.mets), comm.mets)

comm.rxns <- character(0)
rows <- list(); cols <- list(); vals <- list()
lb.v <- c(); ub.v <- c(); obj.v <- c()
add.rxn <- function(id, mn, coefs, l, u, o) {
  idx <- met.idx[mn]
  if (any(is.na(idx))) stop(paste("unmapped metabolite in reaction", id))
  comm.rxns <<- c(comm.rxns, id)
  rows[[length(rows) + 1]] <<- idx
  cols[[length(cols) + 1]] <<- rep(length(comm.rxns), length(idx))
  vals[[length(vals) + 1]] <<- coefs
  lb.v <<- c(lb.v, l); ub.v <<- c(ub.v, u); obj.v <<- c(obj.v, o)
}

for (j in which(is.ex.shared)) add.rxn(rxn.id[j], met.id[met.in.rxn[[j]]], S[met.in.rxn[[j]], j], lb[j], ub[j], 0)
for (j in which(rxn.e0only & !is.ex)) add.rxn(paste0(rxn.id[j], "_shared"), met.id[met.in.rxn[[j]]], S[met.in.rxn[[j]], j], lb[j], ub[j], 0)
for (s in species) {
  for (j in which(!(is.ex.shared) & !(rxn.e0only & !is.ex))) {
    nz <- met.in.rxn[[j]]
    mn <- ifelse(is.e0.met[nz], met.id[nz], paste0(met.id[nz], "_", s))
    add.rxn(paste0(rxn.id[j], "_", s), mn, S[nz, j], lb[j], ub[j], obj[j])
  }
}

S.comm <- sparseMatrix(i = unlist(rows), j = unlist(cols), x = unlist(vals),
                       dims = c(length(comm.mets), length(comm.rxns)), dimnames = list(comm.mets, comm.rxns))
lb.v[is.na(lb.v)] <- -1000
ub.v[is.na(ub.v)] <- 1000
lb.v[lb.v < -1000] <- -1000
ub.v[ub.v > 1000] <- 1000
obj.v[is.na(obj.v)] <- 0

media.max <- setNames(media$maxFlux, media$compounds)
ex.idx <- grep("^EX_", comm.rxns)
ex.cpd <- gsub("^EX_|_e0$", "", comm.rxns[ex.idx])
base.lb <- -ifelse(ex.cpd %in% names(media.max), media.max[ex.cpd], 0)
lb.v[ex.idx] <- ifelse(is.na(base.lb), 0, base.lb)

amyl.idx <- match(paste0(exo.rxn, "_shared"), comm.rxns)
if (is.na(amyl.idx)) stop(paste("exoenzyme reaction not found or not e0-only:", exo.rxn))
starch.met <- match("cpd90003[e0]", comm.mets)
amyl.all <- which(S.comm[starch.met, ] < 0 & grepl("_shared$", comm.rxns))

obj.rxn <- rxn.id[which(obj != 0)]
if (length(obj.rxn) != 1) stop("expected exactly one objective reaction in base model")

track.cpd <- c("cpd90003", "cpd00027", "cpd00179")
track.ex <- paste0("EX_", track.cpd, "_e0")
track.ex <- track.ex[track.ex %in% comm.rxns]
track.idx <- match(track.ex, comm.rxns)
track.max <- media$maxFlux[match(gsub("^EX_|_e0$", "", track.ex), media$compounds)]
track.max[is.na(track.max)] <- 0

track.cpd.id <- gsub("^EX_|_e0$", "", track.ex)
exo.tsv <- file.path(dirname(normalizePath(commandArgs(trailingOnly = FALSE)[grep("--file=", commandArgs(trailingOnly = FALSE))])), "../dat/exoenzymes.tsv")
if (!file.exists(exo.tsv)) exo.tsv <- "/workspace/github__genedance__gapseq_fast/dat/exoenzymes.tsv"
exo.tbl <- fread(exo.tsv)
km.map <- setNames(as.numeric(exo.tbl$km_mM), exo.tbl$polymer_cpd)
track.km <- ifelse(track.cpd.id %in% names(km.map), km.map[track.cpd.id], 1)
track.km[is.na(track.km)] <- 1

enz.scale <- 5

run.ratio <- function(ratio) {
  Xtot <- 0.01
  X1.0 <- Xtot * ratio / (1 + ratio)
  X2.0 <- Xtot / (1 + ratio)
  X1 <- X1.0; X2 <- X2.0
  S.v <- setNames(as.numeric(track.max), track.ex)
  for (step in 1:(hours / dt)) {
    for (k in seq_along(track.ex)) {
      vmax <- if (track.max[k] > 0) track.max[k] else 1000
      mm <- vmax * S.v[k] / (track.km[k] + S.v[k])
      lb.v[track.idx[k]] <<- -min(mm, S.v[k] / dt)
    }
    ub.v[amyl.all] <<- enz.scale * X1
    solve.step <- function(L) {
      highs::highs_solve(L = L, lower = lb.v, upper = ub.v,
                         A = S.comm, lhs = rep(0, nrow(S.comm)), rhs = rep(0, nrow(S.comm)),
                         types = rep(1L, length(comm.rxns)), maximum = TRUE)
    }
    res <- solve.step(obj.v)
    if (res$status != 7L) break
    fl <- res$primal_solution
    o1 <- obj.v; o1[] <- 0; o1[match(paste0(obj.rxn, "_s1"), comm.rxns)] <- 1
    o2 <- obj.v; o2[] <- 0; o2[match(paste0(obj.rxn, "_s2"), comm.rxns)] <- 1
    mu1 <- solve.step(o1)$primal_solution[match(paste0(obj.rxn, "_s1"), comm.rxns)]
    mu2 <- solve.step(o2)$primal_solution[match(paste0(obj.rxn, "_s2"), comm.rxns)]
    S.v <- S.v + fl[track.idx] * (X1 + X2) * dt
    S.v[S.v < 1e-12] <- 0
    X1 <- X1 + mu1 * X1 * dt
    X2 <- X2 + mu2 * X2 * dt
    if (all(S.v <= 1e-9)) break
  }
  data.frame(ratio = ratio, X_wt = X1, X_mut = X2,
             fold_wt = X1 / X1.0, fold_mut = X2 / X2.0,
             rel_fitness_mut = (X2 / X2.0) / (X1 / X1.0),
             starch_left = S.v[["EX_cpd90003_e0"]])
}

ratios <- c(1/100, 1/50, 1/10, 1/5, 1/2, 1, 2, 5, 10, 50, 100)
res <- do.call(rbind, lapply(ratios, run.ratio))
res$wt_mut_ratio <- paste0(round(res$ratio, 4), ":1")
fwrite(res, paste0(out.prefix, "-community-dynfba.tsv"), sep = "\t")
print(res[, c("wt_mut_ratio", "fold_wt", "fold_mut", "rel_fitness_mut", "starch_left")])
