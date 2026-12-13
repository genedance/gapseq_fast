load_exo_table <- function(script.dir, exo.cats = NULL, kinetics.file = NULL) {
  exo.tbl <- fread(paste0(script.dir, "/../dat/exoenzymes.tsv"), header = T, sep = "\t",
                   na.strings = c("", "NA"))
  exo.tbl[, kcat_s := as.numeric(kcat_s)]
  exo.tbl[, km_mM := as.numeric(km_mM)]

  if (!is.null(exo.cats) && !is.na(exo.cats) && exo.cats != "") {
    cats <- trimws(str_split(exo.cats, ",")[[1]])
    exo.tbl <- exo.tbl[category %in% cats]
  }

  if (!is.null(kinetics.file) && !is.na(kinetics.file) && file.exists(kinetics.file)) {
    kin <- fread(kinetics.file, header = T, sep = "\t", na.strings = c("", "NA"))
    kin[, kcat_s := as.numeric(kcat_s)]
    kin[, km_mM := as.numeric(km_mM)]
    if ("category" %in% colnames(kin) && "category" %in% colnames(exo.tbl)) {
      exo.tbl[kin, on = "category", kcat_s := i.kcat_s]
      exo.tbl[kin, on = "category", km_mM := i.km_mM]
    } else if ("ec" %in% colnames(kin)) {
      kin.long <- kin[, .(ec = unlist(str_split(ec, ";"))), by = .(kcat_s, km_mM)]
      kin.long <- kin.long[, .(kcat_s = mean(kcat_s, na.rm = T), km_mM = mean(km_mM, na.rm = T)), by = "ec"]
      exo.long <- exo.tbl[, .(category, ec = unlist(str_split(ec, ";"))), by = .(kcat_s, km_mM, polymer_cpd, product_cpd, polymer_name, name)]
      exo.long[kin.long, on = "ec", kcat_s := i.kcat_s]
      exo.long[kin.long, on = "ec", km_mM := i.km_mM]
      exo.tbl <- exo.long[, .(kcat_s = mean(kcat_s, na.rm = T), km_mM = mean(km_mM, na.rm = T),
                             polymer_cpd = paste(unique(polymer_cpd), collapse = ";"),
                             product_cpd = paste(unique(product_cpd), collapse = ";"),
                             polymer_name = paste(unique(polymer_name), collapse = ";"),
                             name = paste(unique(name), collapse = ";"),
                             ec = paste(unique(ec), collapse = ";")), by = "category"]
    }
  }
  return(exo.tbl)
}

exo_ec_list <- function(exo.tbl) {
  ec.list <- str_split(exo.tbl$ec, ";")
  names(ec.list) <- exo.tbl$category
  return(ec.list)
}

exo_hit_cats <- function(ecs, ec.list) {
  ecs <- ecs[!is.na(ecs) & ecs != ""]
  hit <- character(0)
  for (cat in names(ec.list)) {
    exo.ecs <- ec.list[[cat]]
    if (any(vapply(exo.ecs, function(e) any(ecs == e | (nchar(ecs) > nchar(e) & substr(ecs, 1, nchar(e)) == e & substr(ecs, nchar(e) + 1, nchar(e) + 1) == ".")), logical(1)))) {
      hit <- c(hit, cat)
    }
  }
  return(hit)
}

load_secreted_genes <- function(exo.mode) {
  if (is.null(exo.mode) || is.na(exo.mode) || exo.mode %in% c("auto", "all", "none")) return(NULL)
  if (!file.exists(exo.mode))
    stop(paste("Exoenzyme mode file does not exist:", exo.mode))
  genes <- unique(trimws(readLines(exo.mode)))
  genes <- genes[genes != "" & !grepl("^#", genes)]
  if (length(genes) == 0) return(NULL)
  return(genes)
}

add_exo_attr_columns <- function(mod) {
  if (!"kcat" %in% colnames(mod@react_attr)) mod@react_attr$kcat <- NA_real_
  if (!"km" %in% colnames(mod@react_attr)) mod@react_attr$km <- NA_real_
  if (!"exo.category" %in% colnames(mod@react_attr)) mod@react_attr$exo.category <- NA_character_
  return(mod)
}

set_exo_attr <- function(mod, j, seed.id, ec, cats, exo.tbl) {
  mod@react_attr$gs.origin[j] <- 10
  mod@react_attr$seed[j] <- seed.id
  mod@react_attr$ec[j] <- ec
  mod@react_attr$exo.category[j] <- paste(cats, collapse = ";")
  kcat.vals <- as.numeric(exo.tbl[category %in% cats, kcat_s])
  km.vals <- as.numeric(exo.tbl[category %in% cats, km_mM])
  mod@react_attr$kcat[j] <- ifelse(all(is.na(kcat.vals)), NA_real_, mean(kcat.vals, na.rm = T))
  mod@react_attr$km[j] <- ifelse(all(is.na(km.vals)), NA_real_, mean(km.vals, na.rm = T))
  return(mod)
}

add_exoenzyme_reactions <- function(mod, script.dir, exo.mode = "auto", exo.cats = NULL, kinetics.file = NULL) {

  if (is.null(exo.mode) || is.na(exo.mode) || exo.mode == "none") return(mod)

  exo.tbl <- load_exo_table(script.dir, exo.cats, kinetics.file)
  if (nrow(exo.tbl) == 0) return(mod)

  secreted.genes <- load_secreted_genes(exo.mode)
  mod <- add_exo_attr_columns(mod)

  ec.list <- exo_ec_list(exo.tbl)

  rxn.ec <- mod@react_attr$ec
  if (is.null(rxn.ec)) rxn.ec <- rep(NA_character_, length(mod@react_id))

  ec.map <- fread(paste0(script.dir, "/../dat/seed_Enzyme_Class_Reactions_Aliases_unique_edited.tsv"),
                 header = T, sep = "\t", select = c(1, 3), col.names = c("rxns", "ec"))
  ec.db <- ec.map[, .(seed = unlist(str_split(rxns, "\\|"))), by = .(ec)]
  ec.db <- ec.db[, .(ec = paste(unique(ec), collapse = ";")), by = "seed"]
  setkey(ec.db, seed)
  na.ec <- is.na(rxn.ec) | rxn.ec == ""
  if (any(na.ec)) {
    rxn.ec[na.ec] <- ec.db[sub("_c0$", "", mod@react_id[na.ec]), ec]
  }

  added <- 0
  for (i in seq_along(mod@react_id)) {
    rid <- mod@react_id[i]
    if (grepl("_e0$", rid)) next
    hit.cats <- exo_hit_cats(unlist(str_split(rxn.ec[i], ";")), ec.list)
    if (length(hit.cats) == 0) next

    nz <- which(mod@S[, i] != 0)
    mets <- mod@met_id[nz]

    rxn.genes <- mod@genes[[i]]
    if (!is.null(secreted.genes)) {
      if (is.null(rxn.genes) || !any(rxn.genes %in% secreted.genes)) next
    }

    new.id <- paste0(rid, "_e0")
    if (new.id %in% mod@react_id) next

    scoef <- mod@S[nz, i]
    met.ids.e0 <- gsub("\\[c0\\]$", "[e0]", mets)
    met.names <- gsub("-c0$", "-e0", mod@met_name[nz])

    mod <- addReact(model = mod,
                    id = new.id,
                    met = met.ids.e0,
                    Scoef = scoef,
                    metComp = rep(mod@mod_compart[which(mod@mod_compart == "e0")], length(met.ids.e0)),
                    ub = mod@uppbnd[i],
                    lb = mod@lowbnd[i],
                    reactName = paste0(mod@react_name[i], " (extracellular)"),
                    metName = met.names)

    j <- which(mod@react_id == new.id)
    mod@gprRules[j] <- mod@gprRules[i]
    mod@genes[[j]] <- rxn.genes
    mod <- set_exo_attr(mod, j, rid, rxn.ec[i], hit.cats, exo.tbl)
    added <- added + 1
  }

  e0.comp <- mod@mod_compart[which(mod@mod_compart == "e0")]
  for (k in seq_len(nrow(exo.tbl))) {
    for (pcpd in unlist(str_split(exo.tbl$polymer_cpd[k], ";"))) {
      ex.id <- paste0("EX_", pcpd, "_e0")
      if (ex.id %in% mod@react_id) next
      mod <- addReact(model = mod,
                      id = ex.id,
                      met = paste0(pcpd, "[e0]"),
                      Scoef = -1,
                      metComp = e0.comp,
                      ub = COBRAR_SETTINGS("MAXIMUM"),
                      lb = 0,
                      reactName = paste0(exo.tbl$name[k], " Exchange"),
                      metName = paste0(exo.tbl$polymer_name[k], "-e0"))
      j <- which(mod@react_id == ex.id)
      mod <- set_exo_attr(mod, j, ex.id, NA_character_, exo.tbl$category[k], exo.tbl)
    }
  }

  cat("Added", added, "extracellular copies of draft exoenzyme reactions\n")
  return(mod)
}

detect_exoenzyme_reactions <- function(mod, dt, dt_genes, script.dir, exo.mode = "auto",
                                      exo.cats = NULL, exo.kinetics = NULL, min.bs = 50) {

  if (is.null(exo.mode) || is.na(exo.mode) || exo.mode == "none") return(mod)

  exo.tbl <- load_exo_table(script.dir, exo.cats, exo.kinetics)
  if (nrow(exo.tbl) == 0) return(mod)

  secreted.genes <- load_secreted_genes(exo.mode)
  mod <- add_exo_attr_columns(mod)
  ec.list <- exo_ec_list(exo.tbl)

  if (!exists("get_gene_logic_string"))
    source(paste0(script.dir, "/get_gene_logic_string.R"))

  seed.db <- fread(paste0(script.dir, "/../dat/seed_reactions_corrected.tsv"), header = T, stringsAsFactors = F)
  seed.db <- seed.db[gapseq.status %in% c("approved", "corrected") & is_obsolete == 0]
  setkey(seed.db, id)

  cand <- dt[!is.na(bitscore) & bitscore >= min.bs & !is.na(seed) & seed != "" & !is.na(ec)]
  if (nrow(cand) == 0) {
    cat("Detected 0 exoenzyme reactions in genome candidates\n")
    return(mod)
  }

  cand[, hit := lapply(str_split(ec, ";"), exo_hit_cats, ec.list = ec.list)]
  cand <- cand[lengths(hit) > 0]
  if (nrow(cand) == 0) {
    cat("Detected 0 exoenzyme reactions in genome candidates\n")
    return(mod)
  }

  e0.comp <- mod@mod_compart[which(mod@mod_compart == "e0")]
  detected <- 0
  for (seed.id in unique(cand$seed)) {
    new.id <- paste0(seed.id, "_c0_e0")
    if (new.id %in% mod@react_id) next
    if (paste0(seed.id, "_c0") %in% mod@react_id) next

    rows <- cand[seed == seed.id]
    hit.cats <- unique(unlist(rows$hit))
    ecs <- unique(unlist(str_split(rows$ec, ";")))

    g <- dt_genes[seed == seed.id & rm == F & bitscore >= min.bs]
    if (nrow(g) == 0) next
    if (!is.null(secreted.genes) && !any(g$gene %in% secreted.genes)) next
    g <- g[!duplicated(paste(stitle, gene, complex, sep = "$"))]
    g <- g[order(stitle, gene, complex, -bitscore)]
    g <- g[!duplicated(paste(stitle, gene, sep = "$"))]
    gpr <- if (nrow(g) > 0) get_gene_logic_string(g$complex, g$gene) else ""

    db.row <- seed.db[.(seed.id)]
    if (is.na(db.row$id[1])) next
    db.row <- db.row[1]

    rxn.info <- str_split(unlist(str_split(db.row$stoichiometry, ";")), ":", simplify = T)
    if (ncol(rxn.info) < 5) next
    met.comp <- rxn.info[, 3]
    met.comp.n <- ifelse(met.comp == 0, "c0", "e0")
    met.comp.n <- ifelse(met.comp >= 2, "p0", met.comp.n)
    met.ids <- paste0(rxn.info[, 2], "[", met.comp.n, "]")
    met.ids <- gsub("\\[c0\\]$", "[e0]", met.ids)
    met.scoef <- as.numeric(rxn.info[, 1])
    met.name <- gsub("-c0$", "-e0", paste0(str_replace_all(rxn.info[, 5], "\\\\\"", ""), "-", met.comp.n))
    met.name <- gsub("-c0$", "-e0", met.name)
    met.name[met.name == "-e0" | met.name == ""] <- met.ids[met.name == "-e0" | met.name == ""]

    is.rev <- db.row$reversibility %in% c("<", "=")
    only.backwards <- db.row$reversibility == "<"

    mod <- addReact(model = mod,
                    id = new.id,
                    met = met.ids,
                    Scoef = met.scoef,
                    metComp = gsub(".*\\[(.*)\\]$", "\\1", met.ids),
                    ub = ifelse(only.backwards, 0, COBRAR_SETTINGS("MAXIMUM")),
                    lb = ifelse(is.rev, -COBRAR_SETTINGS("MAXIMUM"), 0),
                    reactName = paste0(db.row$name, " (extracellular, detected)"),
                    metName = met.name)

    j <- which(mod@react_id == new.id)
    mod@gprRules[j] <- gpr
    mod@genes[[j]] <- unique(g$gene)
    mod <- set_exo_attr(mod, j, paste0(seed.id, "_c0"), paste(ecs, collapse = ";"), hit.cats, exo.tbl)
    detected <- detected + 1
  }

  cat("Detected", detected, "exoenzyme reactions in genome candidates and added them to e0\n")
  return(mod)
}

add_exoenzyme_protein_cost <- function(mod, script.dir, exo.cats = NULL, exo.kinetics = NULL,
                                       f.prot = 0.05, ptot.g = 0.5, mw.kda = 50) {
  exo.tbl <- load_exo_table(script.dir, exo.cats, exo.kinetics)
  ra <- mod@react_attr
  exo.rxns <- which(ra$gs.origin == 10 & grepl("_e0$", mod@react_id) & !grepl("^EX_", ra$seed))
  if (length(exo.rxns) == 0) {
    cat("No exoenzyme reactions for protein-cost modeling\n")
    return(mod)
  }
  mw.g.per.mmol <- mw.kda
  budget.per.enzyme <- f.prot * ptot.g / mw.g.per.mmol / length(exo.rxns)
  c0.comp <- mod@mod_compart[which(mod@mod_compart == "c0")]
  e0.comp <- mod@mod_compart[which(mod@mod_compart == "e0")]
  S <- as(mod@S, "dgCMatrix")
  for (i in exo.rxns) {
    rid <- mod@react_id[i]
    kcat <- ra$kcat[i]
    if (is.na(kcat) || kcat <= 0) kcat <- 50
    emet <- paste0("exoE_", ra$seed[i])
    mod <- addReact(model = mod, id = paste0("syn_", emet, "_c0"),
                    met = paste0(emet, "[c0]"), Scoef = 1, lb = 0,
                    ub = budget.per.enzyme, metComp = c0.comp,
                    reactName = paste0("Exoenzyme synthesis ", emet))
    mod <- addReact(model = mod, id = paste0("sec_", emet),
                    met = c(paste0(emet, "[c0]"), paste0(emet, "[e0]")),
                    Scoef = c(-1, 1), lb = 0, ub = COBRAR_SETTINGS("MAXIMUM"),
                    metComp = c(c0.comp, e0.comp),
                    reactName = paste0("Exoenzyme secretion ", emet))
    S <- as(mod@S, "dgCMatrix")
    j <- which(mod@react_id == rid)
    m.row <- which(mod@met_id == paste0(emet, "[e0]"))
    S[m.row, j] <- -1 / kcat
    mod@S <- S
    for (syn.id in c(paste0("syn_", emet, "_c0"), paste0("sec_", emet))) {
      k <- which(mod@react_id == syn.id)
      mod@react_attr$gs.origin[k] <- 10
      mod@react_attr$seed[k] <- ra$seed[i]
      mod@react_attr$exo.category[k] <- ra$exo.category[i]
      mod@react_attr$kcat[k] <- kcat
    }
  }
  cat("Added GECKO-style enzyme production cost for", length(exo.rxns),
      "exoenzymes (budget per enzyme:", round(budget.per.enzyme, 6), "mmol/gDW)\n")
  return(mod)
}
