add_exoenzyme_reactions <- function(mod, script.dir, exo.mode = "auto", exo.cats = NULL, kinetics.file = NULL) {

  if (is.null(exo.mode) || is.na(exo.mode) || exo.mode == "none") return(mod)

  exo.tbl <- fread(paste0(script.dir, "/../dat/exoenzymes.tsv"), header = T, sep = "\t",
                   na.strings = c("", "NA"))

  if (!is.null(exo.cats) && !is.na(exo.cats) && exo.cats != "") {
    cats <- trimws(str_split(exo.cats, ",")[[1]])
    exo.tbl <- exo.tbl[category %in% cats]
  }
  if (nrow(exo.tbl) == 0) return(mod)

  if (!is.null(kinetics.file) && !is.na(kinetics.file) && file.exists(kinetics.file)) {
    kin <- fread(kinetics.file, header = T, sep = "\t", na.strings = c("", "NA"))
    if ("category" %in% colnames(kin)) {
      exo.tbl[kin, on = "category", kcat_s := i.kcat_s]
      exo.tbl[kin, on = "category", km_mM := i.km_mM]
    } else if ("ec" %in% colnames(kin)) {
      exo.tbl[, ec.ex := str_split(ec, ";")]
      kin[, ec.ex := str_split(ec, ";")]
      kin.long <- kin[, .(ec = unlist(ec.ex), kcat_s, km_mM), by = .(ec)]
      exo.tbl.long <- exo.tbl[, .(category, ec = unlist(ec.ex), kcat_s, km_mM)]
      exo.tbl.long[kin.long, on = "ec", kcat_s := i.kcat_s]
      exo.tbl.long[kin.long, on = "ec", km_mM := i.km_mM]
      exo.tbl <- exo.tbl.long[, .(kcat_s = mean(kcat_s, na.rm = T), km_mM = mean(km_mM, na.rm = T),
                                   polymer_cpd = paste(unique(polymer_cpd), collapse = ";"),
                                   product_cpd = paste(unique(product_cpd), collapse = ";"),
                                   ec = paste(unique(ec), collapse = ";")), by = "category"]
    }
  }

  secreted.genes <- NULL
  if (!exo.mode %in% c("auto", "all")) {
    if (!file.exists(exo.mode))
      stop(paste("Exoenzyme mode file does not exist:", exo.mode))
    secreted.genes <- unique(trimws(readLines(exo.mode)))
    secreted.genes <- secreted.genes[secreted.genes != "" & !grepl("^#", secreted.genes)]
    if (length(secreted.genes) == 0) return(mod)
  }

  if (!"kcat" %in% colnames(mod@react_attr)) mod@react_attr$kcat <- NA_real_
  if (!"km" %in% colnames(mod@react_attr)) mod@react_attr$km <- NA_real_
  if (!"exo.category" %in% colnames(mod@react_attr)) mod@react_attr$exo.category <- NA_character_

  ec.list <- str_split(exo.tbl$ec, ";")
  names(ec.list) <- exo.tbl$category
  poly.list <- str_split(exo.tbl$polymer_cpd, ";")
  names(poly.list) <- exo.tbl$category

  rxn.ec <- mod@react_attr$ec
  if (is.null(rxn.ec)) rxn.ec <- rep(NA_character_, length(mod@react_id))

  added <- 0
  for (i in seq_along(mod@react_id)) {
    rid <- mod@react_id[i]
    if (grepl("_e0$", rid)) next
    ecs <- unique(unlist(str_split(rxn.ec[i], ";")))
    ecs <- ecs[!is.na(ecs) & ecs != ""]
    if (length(ecs) == 0) next

    hit.cats <- character(0)
    for (cat in names(ec.list)) {
      exo.ecs <- ec.list[[cat]]
      if (any(vapply(exo.ecs, function(e) any(ecs == e | (nchar(ecs) > nchar(e) & substr(ecs, 1, nchar(e)) == e & substr(ecs, nchar(e) + 1, nchar(e) + 1) == ".")), logical(1)))) {
        hit.cats <- c(hit.cats, cat)
      }
    }
    if (length(hit.cats) == 0) next

    mets <- mod@met_id[which(mod@S[i, ] != 0)]
    if (!any(paste0(unlist(poly.list[hit.cats]), "[c0]") %in% mets)) next

    if (!is.null(secreted.genes)) {
      gpr <- mod@gprAssoc[[rid]]
      if (is.null(gpr) || !any(gpr)) next
      genes <- unique(unlist(regmatches(gpr, gregexpr("[A-Za-z0-9_\\.\\-]+", gpr))))
      if (!any(genes %in% secreted.genes)) next
    }

    new.id <- paste0(rid, "_e0")
    if (new.id %in% mod@react_id) next

    scoef <- mod@S[i, which(mod@S[i, ] != 0)]
    met.ids <- mets
    met.ids.e0 <- gsub("\\[c0\\]$", "[e0]", met.ids)
    met.names <- mod@met_name[which(mod@S[i, ] != 0)]
    met.names <- gsub("-c0$", "-e0", met.names)
    gpr <- mod@gprAssoc[[rid]]
    if (is.null(gpr)) gpr <- ""

    mod <- addReact(model = mod,
                    id = new.id,
                    met = met.ids.e0,
                    Scoef = scoef,
                    metComp = rep(mod@mod_compart[which(mod@mod_compart == "e0")], length(met.ids.e0)),
                    ub = mod@ub[i],
                    lb = mod@lb[i],
                    reactName = paste0(mod@react_name[i], " (extracellular)"),
                    metName = met.names,
                    gprAssoc = gpr)

    j <- which(mod@react_id == new.id)
    mod@react_attr$gs.origin[j] <- 8
    mod@react_attr$seed[j] <- rid
    mod@react_attr$ec[j] <- rxn.ec[i]
    mod@react_attr$name[j] <- mod@react_attr$name[i]
    mod@react_attr$exo.category[j] <- paste(hit.cats, collapse = ";")
    kcat.vals <- as.numeric(exo.tbl[category %in% hit.cats, kcat_s])
    km.vals <- as.numeric(exo.tbl[category %in% hit.cats, km_mM])
    mod@react_attr$kcat[j] <- ifelse(all(is.na(kcat.vals)), NA_real_, mean(kcat.vals, na.rm = T))
    mod@react_attr$km[j] <- ifelse(all(is.na(km.vals)), NA_real_, mean(km.vals, na.rm = T))
    added <- added + 1
  }

  cat("Added", added, "extracellular exoenzyme reactions\n")
  return(mod)
}
