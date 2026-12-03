prepare_candidate_reaction_tables <- function(blast.res, transporter.res, high.evi.rxn.BS, min.bs.for.core, conflicts_tab) {
  # Read reaction blast results
  require(data.table)

  dt <- fread(blast.res, header=T, stringsAsFactors = F, blank.lines.skip = T, skip = "rxn	")
  dt[complex == "", complex := NA_character_]

  dt <- dt[,.(rxn, name, ec, tc = NA_character_, qseqid, pident, evalue, bitscore, qcovs, stitle, sstart, send, pathway, status,
              pathway.status, seed = dbhit, complex, exception, complex.status)]

  # Read transporter blast results
  dt.trans <- fread(transporter.res, header=T, stringsAsFactors = F, blank.lines.skip = T, skip = "id	")
  dt.trans <- dt.trans[,.(rxn = id, name = paste("transport",tc,sub,sep="-"), ec = NA_character_, tc, qseqid, pident, evalue, bitscore, qcovs, stitle,
                          sstart, send, pathway = NA_character_, status = NA_character_, pathway.status = NA_character_, seed = rea,
                          complex = NA_character_, exception = 0, complex.status = NA_integer_)]
  dt.trans[bitscore >= high.evi.rxn.BS, status := "good_blast"]
  dt.trans[bitscore <  high.evi.rxn.BS, status := "bad_blast"]

  dt.trans <- dt.trans[!grepl("B8F5K7",rxn)] # sequence wrongly mapped to Glucose-transport

  # This function checks if an gene was assigned to two different ec numbers, which however catalyse different reactions that are
  # usually catalysed by individual enzymes. Thus, the EC assignment with the lower bitscore is dismissed.
  resolve_common_EC_conflicts <- function(ec1, ec2, dt) {
    ec1 <- gsub("\\.","\\\\.", ec1)
    ec1 <- paste0("(^|/)",ec1,"($|/)")

    ec2 <- gsub("\\.","\\\\.", ec2)
    ec2 <- paste0("(^|/)",ec2,"($|/)")

    rm.ids <- c()
    hit1 <- grepl(ec1, dt$ec) & !is.na(dt$bitscore)
    hit2 <- grepl(ec2, dt$ec) & !is.na(dt$bitscore)
    stitle_idx <- split(seq_len(nrow(dt)), dt$stitle)
    for(i_cont in names(stitle_idx)) {
      if(i_cont == "" || is.na(i_cont)) next
      cont.ids <- stitle_idx[[i_cont]]
      one.hits.id <- cont.ids[hit1[cont.ids]]
      two.hits.id <- cont.ids[hit2[cont.ids]]
      if(length(one.hits.id) > 0 & length(two.hits.id) > 0) {

        oneIR <- IRanges(start = pmin(dt[one.hits.id, sstart], dt[one.hits.id, send]),
                         end   = pmax(dt[one.hits.id, sstart], dt[one.hits.id, send]))
        twoIR <- IRanges(start = pmin(dt[two.hits.id, sstart], dt[two.hits.id, send]),
                         end   = pmax(dt[two.hits.id, sstart], dt[two.hits.id, send]))

        tmp_ol  <- findOverlaps(oneIR, twoIR)
        tmp_olw <- pintersect(oneIR[tmp_ol@from],twoIR[tmp_ol@to])

        dt_ol <- data.table(i   = tmp_ol@from,
                            j   = tmp_ol@to,
                            l.i = oneIR[tmp_ol@from]@width,
                            l.j = twoIR[tmp_ol@to]@width,
                            b.i = dt[one.hits.id[tmp_ol@from], bitscore],
                            b.j = dt[two.hits.id[tmp_ol@to], bitscore],
                            ol  = tmp_olw@width)
        dt_ol[, ols := ol / ((l.i + l.j)/2)]
        dt_ol <- dt_ol[ols > 0.2]

        rm.ids <- c(rm.ids, unique(two.hits.id[dt_ol[b.i > max(dt[two.hits.id, bitscore]), j]]))
        rm.ids <- c(rm.ids, unique(one.hits.id[dt_ol[b.j > max(dt[one.hits.id, bitscore]), i]]))
      }
    }
    rm.ids <- unique(rm.ids)
    if(length(rm.ids > 0))
      dt <- dt[-rm.ids]
    return(dt)
  }

  resolve_common_TC_conflicts <- function(tc1, tc2, dt) {
    rm.ids <- c()
    hit1 <- dt$tc == tc1 & !is.na(dt$bitscore)
    hit2 <- dt$tc == tc2 & !is.na(dt$bitscore)
    stitle_idx <- split(seq_len(nrow(dt)), dt$stitle)
    for(i_cont in names(stitle_idx)) {
      if(i_cont == "" || is.na(i_cont)) next
      cont.ids <- stitle_idx[[i_cont]]
      one.hits.id <- cont.ids[hit1[cont.ids]]
      two.hits.id <- cont.ids[hit2[cont.ids]]
      if(length(one.hits.id) > 0 & length(two.hits.id) > 0) {

        oneIR <- IRanges(start = pmin(dt[one.hits.id, sstart], dt[one.hits.id, send]),
                         end   = pmax(dt[one.hits.id, sstart], dt[one.hits.id, send]))
        twoIR <- IRanges(start = pmin(dt[two.hits.id, sstart], dt[two.hits.id, send]),
                         end   = pmax(dt[two.hits.id, sstart], dt[two.hits.id, send]))

        tmp_ol  <- findOverlaps(oneIR, twoIR)
        tmp_olw <- pintersect(oneIR[tmp_ol@from],twoIR[tmp_ol@to])

        dt_ol <- data.table(i   = tmp_ol@from,
                            j   = tmp_ol@to,
                            l.i = oneIR[tmp_ol@from]@width,
                            l.j = twoIR[tmp_ol@to]@width,
                            b.i = dt[one.hits.id[tmp_ol@from], bitscore],
                            b.j = dt[two.hits.id[tmp_ol@to], bitscore],
                            ol  = tmp_olw@width)
        dt_ol[, ols := ol / ((l.i + l.j)/2)]
        dt_ol <- dt_ol[ols > 0.2]

        # TODO instead of "max(dt[two.hits.id, bitscore])" also b.i should be better
        # but better test it before
        rm.ids <- c(rm.ids, unique(two.hits.id[dt_ol[b.i > max(dt[two.hits.id, bitscore]), j]]))
        rm.ids <- c(rm.ids, unique(one.hits.id[dt_ol[b.j > max(dt[one.hits.id, bitscore]), i]]))
      }
    }
    rm.ids <- unique(rm.ids)
    if(length(rm.ids > 0))
      dt <- dt[-rm.ids]
    return(dt)
  }

  # specific reaction and transporter conflict fixes
  for(i in 1:nrow(conflicts_tab)) {
    if(conflicts_tab[i, type] == "ec") {
      dt <- resolve_common_EC_conflicts(conflicts_tab[i, num_a],
                                        conflicts_tab[i, num_b],
                                        dt)
    }
    if(conflicts_tab[i, type] == "tc") {
      dt.trans <- resolve_common_TC_conflicts(conflicts_tab[i, num_a],
                                              conflicts_tab[i, num_b],
                                              dt.trans)
    }
  }

  # Due to BRENDA's alternative ECs theres a mismatch of metacyc reactions to seed reaction for EC 2.6.1.36 and EC 2.6.1.13 ... remove the mismatches.
  dt <- dt[!(rxn == "L-LYSINE-AMINOTRANSFERASE-RXN" & grepl("rxn00467|rxn20496|rxn33315", seed))]

  if(all(c("NAD-SYNTH-GLN-RXN","NAD-SYNTH-NH3-RXN") %in% dt$rxn)) {
    if(dt[!duplicated(rxn) & rxn == "NAD-SYNTH-GLN-RXN",status] %in% c("no_blast","bad_blast") &
       dt[!duplicated(rxn) & rxn == "NAD-SYNTH-NH3-RXN",status] == "good_blast") {
      dt[rxn == "NAD-SYNTH-GLN-RXN", pathway.status := NA_character_]
    }
    if(dt[!duplicated(rxn) & rxn == "NAD-SYNTH-NH3-RXN",status] %in% c("no_blast","bad_blast") &
       dt[!duplicated(rxn) & rxn == "NAD-SYNTH-GLN-RXN",status] == "good_blast") {
      dt[rxn == "NAD-SYNTH-NH3-RXN", pathway.status := NA_character_]
    }
  }

  # prepare reaction/transporter blast results table
  dt <- splitcol2rows_mget(dt, "seed", " ")
  dt.trans <- splitcol2rows_mget(dt.trans, "seed", ",")
  dt.trans <- dt.trans[!(seed %in% c("rxn90052","rxn10576"))] # ad hoc workaround. This is sometimes recognized as sodium transporter
  dt <- rbind(dt, dt.trans)

  #
  # construct gapfill candidate reactions and their weight
  #
  dt.cand <- copy(dt)

  #
  # 1. Handling reactions associated with complexes (i.e. multi-mer enzymes)
  #
  dt.cand.clpx <- copy(dt.cand[!is.na(complex)])
  if(nrow(dt.cand.clpx) > 0) {
    dt.cand.clpx[is.na(bitscore), bitscore := 0] # no blast hit -> NA -> 0 BS
    dt.cand.clpx[, max.bs := max(bitscore, na.rm=TRUE), by = c("seed","complex")]
    dt.cand.clpx <- dt.cand.clpx[max.bs == bitscore] # get only the best hits
    dt.cand.clpx <- dt.cand.clpx[!duplicated(paste(seed,complex, sep = "$"))]
    dt.cand.clpx[, max.bs := NULL]

    # filter out "Subunit undefined" rows if they map to a range of a defined subunit of the enzyme
    dt.cand.clpx[grepl("Subunit undefined", complex), complex := "ZSubunit undefined"]
    dt.cand.clpx <- dt.cand.clpx[order(stitle,seed,complex,-bitscore)]
    dt.cand.clpx[grepl("ZSubunit undefined", complex), complex := "Subunit undefined"]
    dt.cand.clpx[, rm := F]
    dt.cand.clpx[, itmp := .I]
    # Calculating overlaps (vectorized per stitle/seed group via IRanges)
    rm.itmp <- integer(0)
    for (g in split(dt.cand.clpx, by = c("stitle", "seed"))) {
      ok <- which(!is.na(g$sstart) & !is.na(g$send))
      if (length(ok) < 2) next
      ir <- IRanges(start = pmin(g$sstart[ok], g$send[ok]),
                    end   = pmax(g$sstart[ok], g$send[ok]))
      ov <- findOverlaps(ir, ir)
      q <- queryHits(ov); s <- subjectHits(ov)
      keep <- q < s
      q <- q[keep]; s <- s[keep]
      if (length(q) == 0) next
      ol.w <- width(pintersect(ir[q], ir[s]))
      ols <- ol.w / ((width(ir[q]) + width(ir[s])) / 2)
      rm.itmp <- c(rm.itmp, g$itmp[ok[unique(s[ols > 0.5])]])
    }
    dt.cand.clpx[itmp %in% rm.itmp, rm := T]
    dt.cand.clpx <- dt.cand.clpx[rm == F]
    dt.cand.clpx[, rm := NULL]
    dt.cand.clpx[, itmp := NULL]

    dt.cand.clpx[is.na(complex.status), median.bs := median(bitscore, na.rm = T), by = "seed"] # to be conservative, choose the subunit with the bitscore closest to the median
    dt.cand.clpx[is.na(complex.status), diff.median.bs := abs(bitscore - median.bs)]
    dt.cand.clpx[is.na(complex.status), min.diff.bs := min(diff.median.bs, na.rm = T), by = "seed"]
    dt.cand.clpx <- dt.cand.clpx[diff.median.bs == min.diff.bs | is.na(min.diff.bs)]
    dt.cand.clpx <- dt.cand.clpx[order(seed, bitscore)]
    dt.cand.clpx <- dt.cand.clpx[!duplicated(paste0(seed, diff.median.bs, sep = "$"))] # This is for the case of ties (same distance of bitscore to median). Choosing the hit with the lower bitscore.
    dt.cand.clpx[, diff.median.bs := NULL]
    dt.cand.clpx[, min.diff.bs := NULL]
    dt.cand.clpx[, median.bs := NULL]
  }

  # 2. Handling of reactions which have pathway topology evidences
  dt.cand.topo <- copy(dt.cand[status %in% c("bad_blast","no_blast") & pathway.status %in% c("full","threshold","keyenzyme")])
  dt.cand.topo[, bitscore := high.evi.rxn.BS]
  dt.cand.topo <- dt.cand.topo[!duplicated(seed)]

  # 3. Handling of single reactions associated to monomer enzymes
  dt.cand.mono <- copy(dt.cand[is.na(complex)])
  dt.cand.mono[, all.na := all(is.na(bitscore)), by = c("seed")]
  dt.cand.mono <- dt.cand.mono[all.na == FALSE] # remove reactions & complex subunits which have no bitscore at all
  dt.cand.mono[, all.na := NULL]
  dt.cand.mono[, max.bs := max(bitscore, na.rm=TRUE), by = "seed"]
  dt.cand.mono <- dt.cand.mono[max.bs == bitscore]
  dt.cand.mono[, max.bs := NULL]
  dt.cand.mono <- dt.cand.mono[!duplicated(seed)]

  # 3.5. Handling of spontaneous reactions
  dt.cand.spon <- copy(dt[status=="spontaneous" & is.na(bitscore)])
  dt.cand.spon[, bitscore := high.evi.rxn.BS]
  dt.cand.spon <- dt.cand.spon[!duplicated(seed)]

  # 4. Combine all three parts and choose highest support
  dt.cand <- rbindlist(list(dt.cand.clpx, dt.cand.mono, dt.cand.topo, dt.cand.spon))
  dt.cand[, max.bs := max(bitscore, na.rm=TRUE), by = "seed"]
  dt.cand <- dt.cand[max.bs == bitscore]
  dt.cand[, max.bs := NULL]
  dt.cand <- dt.cand[!duplicated(seed)]

  # 5. transfortm best bitscores to weights
  dummy.weight <- 100
  dt.cand[, bs.tmp := bitscore]
  dt.cand[bs.tmp > high.evi.rxn.BS, bs.tmp := high.evi.rxn.BS] # if bitscore is higher than the bitscore threshold then assign a weight, that woulb be close to 0.
  dt.cand[, weight := (bs.tmp - high.evi.rxn.BS) * ((0.005 - dummy.weight)/(high.evi.rxn.BS - min.bs.for.core)) + 0.005]
  dt.cand[weight < 0.005, weight := 0.005]
  dt.cand[weight > dummy.weight, weight := dummy.weight]
  dt.cand[, bs.tmp := NULL]

  return(list(dt = dt, dt.cand = dt.cand))
}

# a little helper function to calculate the overlap of two genetic regions
calc_seq_overlap <- function(astart, aend, bstart, bend) {
  out <- numeric(length = length(bstart))
  for(i in seq_along(bstart)){
    out[i] <- length(intersect(astart:aend,bstart[i]:bend[i]))/((length(astart:aend)+length(bstart[i]:bend[i]))/2)
  }
  return(out)
}

splitcol2rows_mget <- function(dtInput, col2split, sep){
  dtInput <- dtInput[, .(tmp.add.col = unlist(strsplit(get(col2split),sep,T))), by=names(dtInput)]

  dtInput[, c(col2split):=NULL];
  setnames(dtInput, 'tmp.add.col', col2split);
  return(dtInput);
}
