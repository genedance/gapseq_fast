args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("Usage: Rscript dynfba_exoenzymes.R <model.RDS> <medium.csv> <out_prefix> [hours] [dt]\n")
  q(status = 1)
}
model.file <- args[1]
medium.file <- args[2]
out.prefix <- args[3]
hours <- if (length(args) >= 4) as.numeric(args[4]) else 20
dt <- if (length(args) >= 5) as.numeric(args[5]) else 0.1

suppressMessages(library(cobrar))
suppressMessages(library(data.table))

repo <- dirname(dirname(Sys.getenv("RSCRIPT_PATH", unset = "unit/dynfba_exoenzymes.R")))
if (!file.exists(paste0(repo, "/src/constrain.model.R")))
  repo <- "/workspace/github__genedance__gapseq_fast"
source(paste0(repo, "/src/constrain.model.R"))

mod <- readRDS(model.file)
media <- fread(medium.file, header = T, select = 1:3,
               col.names = c("compounds", "name", "maxFlux"))
mod <- constrain.model(mod, media = media)

track <- c("cpd00027", "cpd90003", "cpd11463")
track.ex <- paste0("EX_", track, "_e0")
track.ex <- track.ex[track.ex %in% mod@react_id]
track.idx <- match(track.ex, mod@react_id)
track.max <- media$maxFlux[match(sub("_e0$", "", sub("^EX_", "", track.ex)), media$compounds)]

X <- 0.01
S <- setNames(as.numeric(track.max), track.ex)
res <- data.frame(h = 0, biomass = X, as.data.frame(as.list(S)))
for (step in 1:(hours / dt)) {
  h <- step * dt
  for (k in seq_along(track.ex)) {
    i <- track.idx[k]
    mod@lowbnd[i] <- max(-track.max[k], -S[k] / dt)
  }
  sol <- fba(mod)
  mu <- sol@obj
  upt <- -sol@fluxes[track.idx]
  upt[upt < 0] <- 0
  S <- S - upt * X * dt
  S[S < 0] <- 0
  X <- X + mu * X * dt
  res <- rbind(res, data.frame(h = round(h, 3), biomass = X, as.data.frame(as.list(S))))
  if (all(S <= 1e-9)) break
}
fwrite(res, paste0(out.prefix, "-dynfba.tsv"), sep = "\t")
cat("final biomass:", round(X, 4), " final substrates:", paste(round(S, 4), collapse = ", "), "\n")
