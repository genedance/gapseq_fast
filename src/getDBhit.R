# Get gapseq reaction database hits for reaction queries by EC and/or name. The
# function also identifies alternative ECs (for later reference sequence
# collection).
#
# Arguments:
# `rea` - Reaction ID in query data source (in most cases: metacyc rection ID)
# `reaName` - Reaction name
# `ec` - Enzyme Commission (EC) number
# `database` - Target database. "seed" or "vmh" (Support for vmh might be stopped soon)
#
.nz <- function(x) if (is.null(x)) character(0) else x

getDBhit <- function(rea = NULL, reaName = NULL, ec = NULL, database, n_threads = 1) {
  require(parallel)
  stopifnot(!is.null(rea) || !is.null(reaName) || !is.null(ec))

  if(is.null(rea))
    rea <- ""
  if(is.null(reaName))
    reaName <- ""
  if(is.null(ec))
    ec <- ""

  stopifnot(length(rea) == length(reaName), length(rea) == length(ec))

  res <- mclapply(seq(length(rea)), mc.cores = n_threads, FUN = function(i) {
    dbhit <- c()

    ectmp <- unique(str_split(ec[i], "/")[[1]])
    reatmp <- rea[i]
    rntmp <- reaName[i]

    # Check if EC numbers are complete and valid
    EC_test <- grepl("^[0-9]+\\.[0-9]+\\.[0-9]+\\.[0-9]+$",ectmp)

    # EC with escaped points
    ec_esc <- gsub(".","\\.", ectmp, fixed = TRUE)

    # get KEGG ID(s) for metacyc reaction (comma-separated)
    kegg <- metaRea[id == paste0("|",reatmp,"|"), kegg]

    # 1) search in target reaction DB by query EC (works with multiple EC input)
    if(any(EC_test)) {
      if(database == "vmh") {
        dbhit <- reaDB1[grepl(paste0(ec_esc[EC_test],"($| |,|;)", collapse = "|"), ecnumber), abbreviation]
      } else if(database == "seed") {
        dbhit <- unlist(strsplit(.nz(unlist(seedEC_by_ec[ectmp[EC_test]])), "\\|"))
      }
    }

    # 2) search in target reaction DB by query KEGG ID
    if(length(kegg) == 1 && kegg != "") {
      if(database == "vmh") {
        hittmp <- reaDB1[grepl(gsub(",","|",kegg), keggId), abbreviation]
        dbhit <- c(dbhit, hittmp)
      } else if(database == "seed") {
        hittmp <- unlist(strsplit(.nz(unlist(reaDB5_by_other[strsplit(kegg, ",", fixed = TRUE)[[1]]])), "\\|"))
        dbhit <- c(dbhit, hittmp)
      }
    }

    # 3) search in target reaction DB by query alternative EC
    altec <- character(0L)
    altec_src <- character(0L)
    if(sum(EC_test) > 0) {
      for(i in 1:length(ectmp)) {
        if(EC_test[i]) {
          if(database == "seed") {
            lns <- unique(unlist(altec_by_tok[ectmp[i]], use.names = FALSE))
            altectmp <- if(length(lns) > 0) unlist(strsplit(altecdb[lns],",", fixed = TRUE)) else NULL
          } else {
            altectmp <- altecdb[grepl(paste0(ec_esc[i],"($|,)"),altecdb)]
            altectmp <- unlist(strsplit(altectmp,","))
          }
          altectmp <- altectmp[altectmp %notin% ectmp]
          altec_srctmp <- rep("altec.csv", length(altectmp))

          if(is.null(altectmp)) {
            if(database == "seed") {
              lns <- unique(unlist(brenda_by_tok[ectmp[i]], use.names = FALSE))
              brendaec <- if(length(lns) > 0) brenda[lns] else character(0L)
            } else {
              brendaec <- brenda[grepl(paste0(ec_esc[i],"($|,| |\\t|;)"),brenda)]
            }
            brendaec <- paste(brendaec, collapse = ";")
            brendaec <- str_extract_all(brendaec, "[0-9]\\.[0-9]+\\.[0-9]+\\.[0-9]+(?=$|,|;|\\.)")[[1]]
            bralttmp <- unique(brendaec[brendaec %notin% ectmp])
            if(length(bralttmp) <= 3) {
              # Too many matches (>3) would suggest ambiguity, so they are discarded.
              altectmp <- bralttmp
              altec_srctmp <- rep("brenda", length(altectmp))
            } else {
              altectmp <- character(0L)
              altec_srctmp <- character(0L)
            }
          }

          altec <- c(altec, altectmp)
          altec_src <- c(altec_src, altec_srctmp)

          # remove unspecific alternative ECs (i.e., EC numbers with unknown acceptors)
          altec_unspecific <- grepl("\\.99\\.[0-9]+$",altec)
          altec <- altec[!altec_unspecific]
          altec_src <- altec_src[!altec_unspecific]

          if(length(altectmp) > 0) {
            if(database == "vmh") {
              altec_esc <- gsub(".","\\.", altectmp, fixed = TRUE)
              altec_esc_comb <- paste0(altec_esc,"(,|$|;)", collapse = "|")
              hittmp <- reaDB1[grepl(altec_esc_comb, ecnumber), abbreviation]
              dbhit <- c(dbhit, hittmp)
            } else if(database == "seed") {
              hittmp <- unlist(strsplit(.nz(unlist(seedEC_by_ec[altectmp])), "\\|"))
              dbhit <- c(dbhit, hittmp)
            }
          }
        }
      }
    }

    # 4) search in target reaction DB by metacycID (only when target database is vmh)
    if(database == "vmh" && length(reatmp) == 1 && reatmp != "") {
      hittmp <- reaDB2[grepl(paste0("META:",reatmp,"($|;)"),database_links),bigg_id]
      dbhit <- c(dbhit, hittmp)
    }

    # 5) match reaction using mnxref namespace
    if(database == "vmh") {
      hittmp <- reaDB6[other == reatmp, bigg]
      dbhit <- c(dbhit, hittmp)
    } else if(database == "seed") {
      hittmp <- reaDB5[other == reatmp, seed]
      dbhit <- c(dbhit, hittmp)
    }

    # 6) match reaction using custom/alternative enzyme-name - seedID mapping only
    if(database == "seed" && length(rntmp) == 1 && rntmp != "") {
      hittmp <- seedEnzymesNames[enzyme.name == rntmp, seed.rxn.id]
      dbhit <- c(dbhit, hittmp)
    }

    return(list(dbhit = paste(sort(unique(dbhit)), collapse = " "),
                altec = paste(altec, collapse = "/"),
                altec_src = paste(altec_src, collapse = ",")))

  })
  res <- rbindlist(res)
  return(res)
}

# make sure script path is defined
if(!exists("script.dir"))
  stop("Script path not defined for 'getDBhit()' function")

# load database files
metaRea <- fread(paste0(script.dir, "/../dat/meta_rea.tbl"))
reaDB1 <- fread(paste0(script.dir, "/../dat/vmh_reactions.tsv"))
reaDB2 <- fread(paste0(script.dir, "/../dat/bigg_reactions.tbl"))
reaDB3 <- fread(paste0(script.dir, "/../dat/seed_reactions_corrected.tsv"))
reaDB4 <- fread(paste0(script.dir, "/../dat/mnxref_seed.tsv"))
reaDB5 <- fread(paste0(script.dir, "/../dat/mnxref_seed-other.tsv"))
reaDB6 <- fread(paste0(script.dir, "/../dat/mnxref_bigg-other.tsv"))
seedEC <- fread(paste0(script.dir, "/../dat/seed_Enzyme_Class_Reactions_Aliases_unique_edited.tsv"))
altecdb <- readLines(paste0(script.dir, "/../dat/altec.csv"))
brenda <- readLines(paste0(script.dir, "/../dat/brenda_ec_edited.csv"))
seedEnzymesNames <- fread(paste0(script.dir, "/../dat/seed_Enzyme_Name_Reactions_Aliases.tsv"))

# keys and hash indexes (built once; replace per-query regex scans with lookups)
setkey(metaRea, id)
setkey(reaDB5, other)
setkey(seedEnzymesNames, enzyme.name)
seedEC_by_ec <- split(seedEC$`MS ID`, seedEC$`External ID`)
reaDB5_by_other <- split(reaDB5$seed, reaDB5$other)
.altec_tok <- strsplit(altecdb, ",", fixed = TRUE)
altec_by_tok <- split(rep.int(seq_along(altecdb), lengths(.altec_tok)), unlist(.altec_tok))
.brenda_tok <- strsplit(brenda, "[,; \t]+")
brenda_by_tok <- split(rep.int(seq_along(brenda), lengths(.brenda_tok)), unlist(.brenda_tok))
rm(.altec_tok, .brenda_tok)
