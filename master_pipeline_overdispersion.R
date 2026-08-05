##### phylogenetic overdispersion of reference-grade genomes
# Groups differ only in: (1) NCBI taxon, (2) nomenclatural reference, (3) mega-tree,
# (4) whether the tree is time-calibrated. Everything else is shared, so the
# cross-taxon comparison is identical by design.

###Load packages
if(!require("pacman")){
  install.packages("pacman")
  library(pacman)}
p_load("ggplot2", "dplyr", "piggyback", "remotes", "data.table", "ape", "readxl", "stringdist",
       "rgbif", "readxl", "castor", "taxizedb", "DBI", "patchwork", "moments")
if(!require("megatrees")){
  remotes::install_github("daijiang/megatrees")
  library(megatrees)}
if(!require("V.PhyloMaker2")){
  library(devtools)
  devtools::install_github("jinyizju/V.PhyloMaker2")
  library(V.PhyloMaker2)}

#### PHASE 1. CONFIG: one entry per run
# match: "u.taxonstand" (plants, aligned offline DB) or
#        "tiplabel"     (match NCBI names against the tree's own tip labels
#                        + a synonym pass; the pragmatic route for animals)
# dated: TRUE  -> ultrametric; distances in Myr (patristic/2); report Myr + NTI
#        FALSE -> substitution branch lengths; report NTI only (NOT Myr)
runs <- list(
  plants_LCVP = list(taxon="Viridiplantae", dated=TRUE,
                     tree="GBOTB.extended.LCVP", taxonomy="Plants_LCVP", match="u.taxonstand"),
  # plant backbone sensitivity — same species set, alternate nomenclatures:
  plants_TPL  = list(taxon="Viridiplantae", dated=TRUE,
                     tree="GBOTB.extended.TPL",  taxonomy="Plants_TPL",  match="u.taxonstand"),
  plants_WP   = list(taxon="Viridiplantae", dated=TRUE,
                     tree="GBOTB.extended.WP",   taxonomy="Plants_WP",   match="u.taxonstand"),
  plants_carruthers = list(taxon = "Viridiplantae", dated = TRUE,
                           tree = "carruthers_megatree.tre", taxonomy = "Plants_WCVP", match = "u.taxonstand"),
  # vertebrates — dated VertLife / birdtree / fishtree class-level megatrees:
  mammals     = list(taxon="Mammalia",       dated=TRUE,  tree="mammal_megatree.tre",    match="tiplabel"),
  birds       = list(taxon="Aves",           dated=TRUE,  tree="bird_megatree.tre",      match="tiplabel"),
  amphibians  = list(taxon="Amphibia",       dated=TRUE,  tree="amphibian_megatree.tre", match="tiplabel"),
  squamates   = list(taxon="Squamata",       dated=TRUE,  tree="squamate_megatree.tre",  match="tiplabel"),
  fishes      = list(taxon="Actinopterygii", dated=TRUE,  tree="fish_megatree.tre",      match="tiplabel"),
  # insects — comprehensive (insectphylo.org / Chesters) but NOT dated:
  insects     = list(taxon="Insecta",        dated=FALSE, tree="insect_megatree.tre",    match="tiplabel")
)

#For plants:
#for (nm in c("plants_LCVP","plants_TPL","plants_WP"))
#  runs[[nm]]$tree <- paste0(runs[[nm]]$tree, ".tre")
#for (nm in c("GBOTB.extended.TPL","GBOTB.extended.LCVP","GBOTB.extended.WP"))
#  ape::write.tree(get(nm), paste0(nm, ".tre"))

# then in the pipeline, load_tree collapses to:
load_tree <- ape::read.tree
# and set the config tree values to the filenames, e.g. tree = "GBOTB.extended.LCVP.tre"

# Tree files for animals: fetch from the `megatrees` GitHub collection
# (plugs into U.PhyloMaker) or the source projects (birdtree.org, fishtree.org,
# VertLife). Each ships a genus list for grafting.

# Download the datasets from the repository
#mammals_raw     <- get_tree_mammal_n100_vertlife() # Upham et al. 2019
#birds_raw       <- tree_bird_McTavish            # McTavish et al. 2025
#amphibians_raw  <- get_tree_amphibian_n100()       # Jetz & Pyron 2018
#squamates_raw   <- get_tree_reptile_n100()         # Tonini et al. 2016
#fishes_raw      <- get_tree_fish_32k_n50()         # Rabosky et al. 2018
#plants_carruthers_raw <- tree_plant_Carruthers  #Carruthers et al. 2026 (Kew Angiosperms353)

#For insects: download from insectphylo.org (v2, Feb 2026): https://insectphylo.org/insecta_v2/
insect_tree <- read.tree("Insecta_v2.nwk")

# Extract the first tree from each posterior distribution and save locally
#write.tree(plants_carruthers_raw, file = "carruthers_megatree.tre")
#write.tree(mammals_raw[[1]], file = "mammal_megatree.tre")
#write.tree(birds_raw,  file = "bird_megatree.tre")
#write.tree(amphibians_raw[[1]], file = "amphibian_megatree.tre")
#write.tree(squamates_raw[[1]],  file = "squamate_megatree.tre")
#write.tree(fishes_raw[[1]], file = "fish_megatree.tre")
#write.tree(insect_tree, file = "insect_megatree.tre")

#check ultrametric and fix the config so the value is the FILE, not the object
tree_files <- c(
  plants_LCVP       = "GBOTB.extended.LCVP.tre",
  plants_TPL        = "GBOTB.extended.TPL.tre",
  plants_WP         = "GBOTB.extended.WP.tre",
  plants_carruthers = "carruthers_megatree.tre",
  mammals           = "mammal_megatree.tre",
  birds             = "bird_megatree.tre",
  amphibians        = "amphibian_megatree.tre",
  squamates         = "squamate_megatree.tre",
  fishes            = "fish_megatree.tre",
  insects           = "insect_megatree.tre")

for (nm in names(tree_files)) runs[[nm]]$tree <- tree_files[[nm]]

diag <- rbindlist(lapply(names(tree_files), function(nm) {
  tr <- read.tree(tree_files[nm])
  data.table(run = nm,
             tips   = Ntip(tr),
             genera = uniqueN(sub("_.*", "", tr$tip.label)),
             ultra  = ape::is.ultrametric(tr, tol = 1e-6))
}))
print(diag)

#### PHASE 2. QUALITY-BASED GENOME SET
# Two-arm quality gate, applied UNIFORMLY across all seven groups:
#   arm 1: on RefSeq (curated reference annotation) AND not flagged
#   arm 2: GenBank coverage >= threshold
#   both within a categorical contiguity floor (level >= Scaffold)
# BUSCO is joined from RefSeq as a REPORTED attribute, not a gate requirement
# (it is empty on the GenBank side and ~8% NA even on RefSeq).
#
# Collapse: FIRST reference-grade date per species (for accumulation
# figure) + best assembly as representative + which arm(s) admitted it.
#
# gate = "two_arm" for the main analysis; rerun with gate = "coverage" for the
# uniform robustness check (coverage exists for ~all assemblies in every group).
#

## config: one row per group
taxa <- c(plants="Viridiplantae", mammals="Mammalia", birds="Aves",
          amphibians="Amphibia", squamates="Squamata",
          fishes="Actinopterygii", insects="Insecta")
groups <- data.table(group = names(taxa),
                     genbank = paste0(taxa, ".tsv"),
                     refseq  = paste0(taxa, "_refseq.tsv"))

## pull only needed columns, by matching tidy names to
## the file's RAW header, then tidy
read_ncbi <- function(file, keep_tidy) {
  raw  <- names(fread(file, quote = "", nrows = 0))
  tidy <- tolower(gsub("[^A-Za-z0-9]+", "_", raw))
  dt   <- fread(file, quote = "", select = raw[tidy %in% keep_tidy])
  setnames(dt, tolower(gsub("[^A-Za-z0-9]+", "_", names(dt))))
  dt
}

## per-group processor — unified outcome-based quality gate
##
## Reference-grade = usable for comparative genomics, which is a property
## of the finished assembly, not of the technology that made it.
## Contig N50 measures that property directly, so it is the primary criterion;
## coverage is retained only in the contiguity range where N50 alone is
## ambiguous about correctness. An assembly qualifies if it is:
##  - curated by NCBI (RefSeq), OR
##  - contiguous at the EBP scale: contig N50 >= 1 Mb, with >=25x depth
##       (the EBP diploid long-read recommendation; NA depth passes, as the
##        1 Mb contigs already demonstrate the outcome depth would secure), OR
##  - moderately contiguous with compensating depth: contig N50 >= 100 kb
##       AND >=56x (the short-read de novo range; Sims et al. 2014, Weisenfeld
##       et al. 2017) — usable for gene- and ortholog-level comparison.
process_group <- function(gb_file, rs_file,
                          n50_hi_min = 1e6, n50_lo_min = 1e5,
                          cov_hi = 25, cov_lo = 56, gate = "tech") {
  gb <- read_ncbi(gb_file, c(
    "assembly_accession","organism_name","assembly_level","assembly_release_date",
    "assembly_stats_scaffold_n50","assembly_stats_contig_n50","assembly_stats_genome_coverage",
    "assembly_paired_assembly_accession","assembly_atypical_is_atypical","assembly_status"))
  rs <- read_ncbi(rs_file, c("assembly_accession","annotation_busco_complete"))
  
  # species / date / coverage / contiguity
  gb[, species  := sub("^([A-Z][a-z]+ [a-z-]+).*", "\\1", organism_name)]
  gb <- gb[grepl("^[A-Z][a-z]+ [a-z]", species)]
  gb <- gb[!grepl("^(hybrid|sp|spp|cf|aff|x|nr|indet|environmental|uncultured)\\.?$",
                  sub("^\\S+ ", "", species))]
  gb[, rel_date   := as.Date(sub("T.*", "", assembly_release_date))]
  gb[, cov        := as.numeric(sub("^[^0-9]*([0-9.]+).*", "\\1",
                                    as.character(assembly_stats_genome_coverage)))]
  gb[, contig_n50 := as.numeric(assembly_stats_contig_n50)]
  lvl <- c("Contig"=1,"Scaffold"=2,"Chromosome"=3,"Complete Genome"=4)
  gb[, level_rank := lvl[assembly_level]]
  
  # GLOBAL not-flagged pre-filter
  gb <- gb[(assembly_atypical_is_atypical == FALSE | is.na(assembly_atypical_is_atypical)) &
             (is.na(assembly_status) | !grepl("suppress", assembly_status, ignore.case = TRUE))]
  
  # BUSCO joined from RefSeq by paired accession (GenBank spine preserved)
  n1 <- nrow(gb)
  gb <- merge(gb, rs[, .(pair = assembly_accession, busco_complete = annotation_busco_complete)],
              by.x = "assembly_paired_assembly_accession", by.y = "pair", all.x = TRUE)
  stopifnot(nrow(gb) == n1)
  gb[, on_refseq := assembly_paired_assembly_accession %in% rs$assembly_accession]
  
  floor_ok <- gb$assembly_level %in% c("Scaffold","Chromosome","Complete Genome")
  
  # contiguity arms
  gb[, hi_arm := !is.na(contig_n50) & contig_n50 >= n50_hi_min &
       (is.na(cov) | cov >= cov_hi)]                       # 1 Mb + 25x (NA depth ok)
  gb[, lo_arm := !is.na(contig_n50) & contig_n50 >= n50_lo_min &
       !is.na(cov) & cov >= cov_lo]                        # 100 kb + 56x
  
  gb[, ref_grade := switch(gate,
                           ## PRIMARY: curated, or contiguity-with-appropriate-depth
                           tech      = (on_refseq | hi_arm | lo_arm) & floor_ok,
                           ## diagnostics / sensitivity
                           hi_only   = (on_refseq | hi_arm) & floor_ok,                  # 1 Mb arm alone
                           refseq    =  on_refseq & floor_ok,
                           n50       = (!is.na(contig_n50) & contig_n50 >= n50_hi_min) & floor_ok,
                           coverage  = (!is.na(cov) & cov >= cov_lo) & floor_ok)]
  
  # collapse to first reference-grade date + best rep + per-arm provenance
  ref <- gb[ref_grade == TRUE]
  setorder(ref, species, -level_rank, -contig_n50, na.last = TRUE)
  ref[, .(first_grade_date = { d <- rel_date[!is.na(rel_date)]; if (length(d)) min(d) else as.Date(NA) },
          rep_accession    = assembly_accession[1],
          via_refseq       = any(on_refseq),
          via_hi_arm       = any(hi_arm),
          via_lo_arm       = any(lo_arm & !hi_arm),                 # admitted ONLY by the 100 kb arm
          contig_n50_rep   = contig_n50[1],
          busco_rep        = { v <- busco_complete[!is.na(busco_complete)]; if (length(v)) max(v) else NA_real_ },
          genus            = sub(" .*", "", species[1])),
      by = species]
}

## Check:
## 1) How many species does the gate admit? 
## 2) Does the gate's technology bias differ by clade?

gate_sweep <- rbindlist(lapply(seq_len(nrow(groups)), function(i) {
  g <- groups[i]
  rbindlist(lapply(c("tech", "hi_only"), function(gt) {
    r <- tryCatch(process_group(g$genbank, g$refseq, gate = gt), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    data.table(group = g$group, gate = gt, n_species = nrow(r))
  }))
}))
dcast(gate_sweep, group ~ gate, value.var = "n_species")

## N50 threshold sensitivity — 1 Mb is the EBP standard, but see what it costs
n50_sweep <- rbindlist(lapply(seq_len(nrow(groups)), function(i) {
  g <- groups[i]
  rbindlist(lapply(c(1e5, 3e5, 1e6, 3e6), function(th) {
    r <- tryCatch(process_group(g$genbank, g$refseq, n50_min = th, gate = "ebp"),
                  error = function(e) NULL)
    if (is.null(r)) return(NULL)
    data.table(group = g$group, n50_min = th, n_species = nrow(r))
  }))
}))
dcast(n50_sweep, group ~ n50_min, value.var = "n_species")

## Differential technology bias: does the long-read share of the marginal band
## differ across clades? If so, ANY coverage-based criterion penalises some
## clades more than others, which would bias the cross-clade comparison.
tech_by_group <- rbindlist(lapply(seq_len(nrow(groups)), function(i) {
  g <- groups[i]
  d <- tryCatch(read_ncbi(g$genbank, c("assembly_stats_genome_coverage",
                                       "assembly_sequencing_tech")),
                error = function(e) NULL)
  if (is.null(d) || ncol(d) < 2) return(NULL)
  setnames(d, c("cov_raw", "tech"))
  d[, cov := as.numeric(sub("^[^0-9]*([0-9.]+).*", "\\1", as.character(cov_raw)))]
  d <- d[cov >= 45 & cov < 56]
  if (!nrow(d)) return(NULL)
  d[, long := grepl("pacbio|hifi|nanopore|ont|revio|sequel|minion|promethion",
                    tech, ignore.case = TRUE)]
  data.table(group = g$group, n_band = nrow(d),
             pct_long = round(100 * mean(long, na.rm = TRUE)),
             pct_tech_missing = round(100 * mean(is.na(tech) | tech == "")))
}))
print(tech_by_group)

## loop over the seven groups
ref_sets <- list(); prov <- list()
for (i in seq_len(nrow(groups))) {
  g <- groups[i]; message("processing ", g$group, " ...")
  res <- tryCatch(process_group(g$genbank, g$refseq),
                  error = function(e){ message("  FAILED: ", conditionMessage(e)); NULL })
  if (is.null(res)) next
  ref_sets[[g$group]] <- res
  prov[[g$group]] <- data.table(
    group        = g$group,
    n_species    = nrow(res),
    only_refseq  = sum(res$via_refseq & !res$via_hi_arm & !res$via_lo_arm),
    via_hi_arm   = sum(res$via_hi_arm),
    via_lo_only  = sum(res$via_lo_arm),          # already defined as lo & !hi
    median_busco = round(median(res$busco_rep, na.rm = TRUE), 3))
  rm(res); gc()                                    # release the big raw table before next group
}

provenance <- rbindlist(prov)
print(provenance)
write.csv(provenance, "provenance.csv", row.names = TRUE)

#### PHASE 3. NAME HARMONIZATION
# Exact matching against clade-specific checklists, with a rule-based
# canonical retry (ICZN Art. 58 variants + gender endings, ambiguity-guarded).
# NOT U.Taxonstand::nameMatch — its max.distance argument is inert and its
# fuzzy matches were ~90% false (see resolve() header).
# - plants  -> Plants_LCVP / TPL / WP / WCVP  (xlsx; .RData has numeric-coerced IDs)
# - mammals -> Mammals_COL, birds -> Birds_ITIS, amphibians -> Amphibians_COL,
# - squamates -> Reptiles_COL, fishes -> Fishes_FishBase, insects -> Arthropoda_COL

## normalize varying column spellings to canonical names
normalize_ref <- function(dt) {
  setDT(dt)
  key   <- gsub("[^A-Z]", "", toupper(names(dt)))          # collapse case + underscores
  canon <- c(ID="ID", NAME="NAME", AUTHOR="AUTHOR", RANK="RANK",
             ACCEPTEDID="ACCEPTED_ID", FAMILY="FAMILY",
             NAMECLEAN="NameClean", GENUS="GENUS")
  hit <- key %in% names(canon)
  if (any(hit)) setnames(dt, names(dt)[hit], unname(canon[key[hit]]))
  dt
}

## loader: xlsx-first (all-text), .RData-fallback, with ID guard
load_reference <- function(name, base = "//wsl.localhost/Ubuntu/usr/local/Database") { #INSERT OWN PATH
  dir   <- file.path(base, name)
  files <- list.files(dir, full.names = TRUE)
  xlsx  <- files[tolower(tools::file_ext(files)) %in% c("xlsx","xls")]
  rdata <- files[tolower(tools::file_ext(files)) %in% c("rdata","rda")]
  
  if (length(xlsx)) {
    dt <- rbindlist(lapply(xlsx, function(f)
      as.data.table(read_excel(f, col_types = "text"))), fill = TRUE)
  } else if (length(rdata)) {
    e <- new.env(); load(rdata[1], e); dt <- as.data.table(get(ls(e)[1], e))
  } else stop("no xlsx or .RData in ", dir)
  
  dt <- normalize_ref(dt)
  idcols <- intersect(c("ID","ACCEPTED_ID"), names(dt))
  dt[, (idcols) := lapply(.SD, as.character), .SDcols = idcols]   # coerce, don't refuse
  
  # guard on the REAL failure mode: linkage broken after coercion
  p <- dt$ACCEPTED_ID[!is.na(dt$ACCEPTED_ID) & dt$ACCEPTED_ID != ""]
  if (length(p) && mean(p %in% dt$ID) < 0.2)
    stop(name, ": accepted-ID linkage broken after coercion — fetch the xlsx version.")
  as.data.frame(dt)
}

## load all references once
ref_dbs <- c(plants_LCVP="Plants_LCVP", plants_TPL="Plants_TPL", plants_WP="Plants_WP", plants_carruthers="Plants_WCVP",
             mammals="Mammals_COL", birds="Birds_ITIS", amphibians="Amphibians_COL",
             squamates="Reptiles_COL", fishes="Fishes_FishBase", insects="Arthropoda_COL")
references <- lapply(ref_dbs, load_reference)

for (nm in names(references)) {
  r <- as.data.table(references[[nm]])
  p <- r$ACCEPTED_ID[!is.na(r$ACCEPTED_ID) & r$ACCEPTED_ID != ""]
  cat(sprintf("%-12s n=%8d  link=%.3f  cols=%s\n", nm, nrow(r),
              if (length(p)) mean(p %in% r$ID) else NA_real_, paste(names(r), collapse=",")))
}
# want link > ~0.5 for every group; a 0 means an ID-format/type break to fix first.

### unified harmonize
## Exact match first; names with no exact match get ONE canonical retry
## (ICZN Art. 58 variants + gender endings, ambiguity-guarded). No fuzzy.

canon <- function(x) {
  x <- tolower(trimws(x))
  g <- sub(" .*", "", x)
  e <- sub("^\\S+ ", "", x)
  
  # --- ICZN Art. 58: spellings deemed identical --------------------------
  e <- sub("ii$",      "i",     e)   # 58.7/58.10  -ii / -i   (patronyms)
  e <- sub("iae$",     "ae",    e)   # 58.7        -iae / -ae
  e <- sub("iensis$",  "ensis", e)   # 58.11
  e <- gsub("ph",      "f",     e)   # 58.5        ph / f
  e <- gsub("ch",      "c",     e)   # 58.6        ch / c
  e <- gsub("k",       "c",     e)   # 58.8        c / k
  e <- gsub("ae|oe",   "e",     e)   # 58.1        ae / oe / e
  e <- gsub("ei|y",    "i",     e)   # 58.2        ei / i / y
  e <- gsub("ti",      "ci",    e)   # 58.3        ci / ti
  e <- gsub("h",       "",      e)   # 58.9        presence/absence of h
  e <- gsub("(.)\\1",  "\\1",   e)   # 58.4        double / single consonant
  
  # --- gender agreement (Art. 31.2/34.2): ending carries no species info --
  e <- sub("(us|um|is|a|e)$", "", e)
  
  paste(g, e)
}

## match a query set to a target set on canonical form, refusing ambiguity
## returns a named vector: query -> matched target (NA where none/ambiguous)
canon_match <- function(query, target) {
  tg <- data.table(target = unique(target), k = canon(unique(target)))
  tg <- tg[!duplicated(k) & !duplicated(k, fromLast = TRUE)]   # GUARD: drop ambiguous canonicals
  qr <- data.table(query = unique(query), k = canon(unique(query)))
  qr <- tg[qr, on = "k"]
  qr[query == target, target := NA_character_]                 # already exact; nothing to recover
  setNames(qr$target, qr$query)
}

## after the exact join, retry the unmatched against the checklist's names:
##   miss <- q[is.na(accepted), submitted]
##   rescued <- canon_match(miss, ref$NAME)
## then re-resolve the rescued names through the ID/ACCEPTED_ID chain.

## for names standardized but absent from the tree, retry against tip labels:
##   miss <- h[is.na(tip) & !is.na(accepted), accepted]
##   rescued <- canon_match(miss, gsub("_", " ", megatree$tip.label))
##   h[!is.na(tip_rescued), `:=`(tip = gsub(" ", "_", tip_rescued),
##                               name_status = "canonical")]

## Each should be an obvious gender/orthographic variant of the SAME name. Any
## pair that looks like two different species means a rule is too aggressive.
##   r <- canon_match(miss, tips); r <- r[!is.na(r)]
##   data.table(from = names(r), to = unname(r))[]

resolve <- function(sp, ref) {
  ref  <- as.data.table(ref)
  lk   <- unique(ref[, .(key_ = tolower(trimws(NAME)), ID, ACCEPTED_ID)], by = "key_")
  nmap <- unique(ref[, .(target = ID, accepted = NAME)], by = "target")
  
  join_it <- function(d) {                      # join d$lookup against the checklist
    d[, key_ := tolower(trimws(lookup))]
    if ("ID" %in% names(d)) d[, c("ID", "ACCEPTED_ID") := NULL]
    lk[d, on = "key_"]
  }
  
  q <- data.table(submitted = unique(sp), canonical = FALSE)
  q[, lookup := submitted]
  q <- join_it(q)                               # pass 1: exact
  
  miss <- q[is.na(ID), submitted]               # pass 2: canonical retry
  if (length(miss)) {
    r <- canon_match(miss, ref$NAME); r <- r[!is.na(r)]
    if (length(r)) {
      q[submitted %in% names(r), `:=`(lookup = unname(r[submitted]), canonical = TRUE)]
      q <- join_it(q)
    }
  }
  
  # accepted names have a blank ACCEPTED_ID and point to themselves; synonyms point out
  q[, target := fifelse(is.na(ACCEPTED_ID) | ACCEPTED_ID == "", ID, ACCEPTED_ID)]
  q <- nmap[q, on = "target"]
  q[, .(submitted, accepted, id = target, canonical)]
}

### synonym expansion: does the tree hold this species under ANY name? --
## resolve() checks two strings against the tips (submitted, accepted). The
## backbone may label the species with the synonym current when
## the tree was built (Jetz 2012 for birds, Rabosky 2018 for fishes, Chesters
## for insects all predate current COL/ITIS/FishBase opinion). The checklist
## already groups every synonym under one ACCEPTED_ID, so we can ask it directly.
expand_syn <- function(h, ref, tips) {
  ref <- as.data.table(ref)
  r <- ref[, .(NAME, acc_id = fifelse(is.na(ACCEPTED_ID) | ACCEPTED_ID == "",
                                      ID, ACCEPTED_ID))]
  hits <- r[NAME %in% tips]
  hits <- hits[, if (.N == 1L) .SD, by = acc_id]   # guard: refuse acc_ids with >1 tip
  if (!nrow(hits)) return(h)
  setnames(hits, "NAME", "syn_")                    # explicit name, no ambiguity
  h[hits, on = c(id = "acc_id"), syn_ := i.syn_]
  h[is.na(tip) & !is.na(syn_),
    `:=`(tip = gsub(" ", "_", syn_), name_status = "synonym_tip")]
  h[, syn_ := NULL][]
}
### GBIF rescue: a second taxonomic authority, last resort
## Targets anything still unplaced. GBIF sometimes knows a synonym the clade
## checklist does not, and sometimes lumps a post-2012 split back to its parent
## - EXACT only — never GBIF's fuzzy matching
## - refuse a tip already occupied by an earlier, better-evidenced placement
## - refuse many-to-one — two genomes cannot share a tip
## Placements are tagged "gbif_tip" so they can be reported, audited, or dropped.
gbif_rescue <- function(h, tips, chunk = 100, pause = 1) {
  if (!requireNamespace("rgbif", quietly = TRUE)) return(h)
  h[, q_ := fifelse(is.na(accepted), submitted, accepted)]
  miss <- unique(na.omit(h[is.na(tip), q_]))
  if (!length(miss)) { h[, q_ := NULL]; return(h) }
  
  idx <- split(seq_along(miss), ceiling(seq_along(miss) / chunk))
  g <- rbindlist(lapply(idx, function(i) {
    r <- try(rgbif::name_backbone_checklist(data.frame(scientificName = miss[i])),
             silent = TRUE)
    Sys.sleep(pause)
    if (inherits(r, "try-error")) return(NULL)
    as.data.table(r)
  }), fill = TRUE)
  
  if (!nrow(g) || !all(c("matchType","species","verbatim_name") %in% names(g))) {
    h[, q_ := NULL]; return(h)
  }
  g <- g[matchType == "EXACT" & !is.na(species) & species %in% tips,
         .(q_ = verbatim_name, gtip = species)]
  if (!nrow(g)) { h[, q_ := NULL]; return(h) }
  
  taken <- unique(na.omit(h$tip))
  g <- g[!gsub(" ", "_", gtip) %in% taken]
  g <- g[, if (.N == 1L) .SD, by = gtip]
  g <- unique(g, by = "q_")
  
  h[g, on = "q_", gtip_ := i.gtip]
  h[is.na(tip) & !is.na(gtip_),
    `:=`(tip = gsub(" ", "_", gtip_), name_status = "gbif_tip")]
  h[, c("q_", "gtip_") := NULL]
  h[]
}

## HARMONIZE
# tip-matching cascade, strongest evidence first:
#   1. submitted name IS a tip                    (tree's vocabulary governs)
#   2. accepted name IS a tip
#   3. any checklist synonym of the accepted taxon is a tip   [expand_syn]
#   4. ICZN Art. 58 / gender canonical retry                  [canon_match]
#   5. GBIF exact match resolves to a tip                     [gbif_rescue]
harmonize <- function(sp, cfg, megatree, ref, use_gbif = TRUE) {
  sp   <- unique(sp)
  tips <- gsub("_", " ", megatree$tip.label)
  
  h <- resolve(sp, ref)
  h[, name_status := fcase(is.na(accepted), "unmatched",
                           canonical,       "canonical",
                           default =        "exact")]
  
  h[, tip := fcase(                                   # 1 & 2
    submitted %in% tips,                     gsub(" ", "_", submitted),
    !is.na(accepted) & accepted %in% tips,   gsub(" ", "_", accepted),
    default = NA_character_)]
  
  h <- expand_syn(h, ref, tips)                       # 3
  
  h[, q_ := fifelse(is.na(accepted), submitted, accepted)]   # 4
  miss <- h[is.na(tip), q_]
  if (length(miss)) {
    r <- canon_match(miss, tips); r <- r[!is.na(r)]
    if (length(r)) h[is.na(tip) & q_ %in% names(r),
                     `:=`(tip = gsub(" ", "_", unname(r[q_])), name_status = "canonical_tip")]
  }
  h[, q_ := NULL]
  
  if (use_gbif) h <- gbif_rescue(h, tips)             # 5
  
  h[, review := name_status %in% c("canonical", "canonical_tip", "gbif_tip")]
  h[]
}

trees <- lapply(runs, function(r) read.tree(r$tree))
stopifnot(all(sapply(trees, inherits, "phylo")))     # else R's built-in `trees` masks it silently
print(sapply(trees, ape::Ntip))

## c. run (GBIF calls are slow and insects take a while)
harmonized <- lapply(names(runs), function(nm) {
  message("harmonizing ", nm, " ...")
  harmonize(ref_sets[[sub("_.*", "", nm)]]$species, runs[[nm]],
            trees[[nm]], references[[nm]])
})
names(harmonized) <- names(runs)

matched <- sapply(harmonized, function(h) {
  h <- as.data.table(h); no <- is.na(h$accepted)
  c(n = nrow(h), placed = uniqueN(na.omit(h$tip)),
    pct = round(100 * uniqueN(na.omit(h$tip)) / nrow(h)),
    via_synonym = sum(h$name_status == "synonym_tip"),
    via_gbif    = sum(h$name_status == "gbif_tip"),
    matched_absent = sum(!no & is.na(h$tip)),
    nomatch_absent = sum( no & is.na(h$tip)))
}) |> t()
write.csv(matched, "matched.csv", row.names = TRUE)

### MANDATORY AUDIT for every GBIF genus change
gbif_aud <- rbindlist(lapply(names(harmonized), function(nm) {
  h <- as.data.table(harmonized[[nm]])[name_status == "gbif_tip"]
  if (!nrow(h)) return(NULL)
  data.table(run = nm, from = h$submitted, to = gsub("_", " ", h$tip))
}))
gbif_aud[, genus_change := sub(" .*", "", from) != sub(" .*", "", to)]
gbif_aud[genus_change == TRUE]     # cross-genus jumps: where the errors hide
fwrite(gbif_aud, "gbif_rescues_audit.csv")

#h <- as.data.table(harmonized$plants_LCVP)
#miss <- h[is.na(tip) & is.na(accepted), submitted]
#g <- as.data.table(rgbif::name_backbone_checklist(data.frame(name = miss)))
#g[, .N, by = matchType]                                    # did GBIF know them?
#sum(g[matchType == "EXACT", species] %in% gsub("_"," ",trees$plants_LCVP$tip.label))

## d. MANDATORY AUDIT
## Rescue counts should be small (tens). Print EVERY rescue and read it: each
## pair must be transparently the same name in different dress (gender ending,
## -ii/-i, ae/e...). Any pair that looks like two species means a canon() rule
## is too aggressive — tighten it before trusting the run.
sapply(harmonized, function(h) table(factor(as.data.table(h)$name_status,
                                            levels = c("exact","canonical","canonical_tip","unmatched")))) |> t()

aud <- rbindlist(lapply(names(harmonized), function(nm) {
  h <- as.data.table(harmonized[[nm]])[review == TRUE]
  if (!nrow(h)) return(NULL)
  data.table(run = nm, status = h$name_status,
             from = h$submitted, to = fifelse(is.na(h$accepted), h$tip, h$accepted))
}))
print(aud, nrows = 200)          # all 130
fwrite(aud, "canonical_rescues_audit.csv")

sapply(harmonized, function(h) {
  h <- as.data.table(h)
  c(n = nrow(h), matched = sum(!is.na(h$accepted)), placed = sum(!is.na(h$tip)))
}) |> t()

#### PHASE 4. PLACE ON TREE, FLAG GRAFTS
# Pool = the mega-tree's own tips. Genome tips = accepted names present on the
# backbone. Grafted/absent names are excluded from distances (scenario-invariant).
place <- function(h, megatree) {
  list(pool        = megatree,
       genome_tips = unique(na.omit(h$tip)),                         # placed, ##incl. bridged
       absent      = h[!is.na(accepted) & is.na(tip), submitted],    # standardized, not on tree
       unmatched   = h[is.na(accepted), submitted])                  # couldn't standardize
}

placed <- Map(place, harmonized, trees[names(harmonized)])
identical(names(placed), names(harmonized))   # TRUE

#Check how it did:
oo <- sapply(harmonized, function(h) {
  h <- as.data.table(h)
  no_match  <- is.na(h$accepted)
  c(n            = nrow(h),
    placed_tips  = uniqueN(na.omit(h$tip)),                    # what enters the analysis
    pct_analysed = round(100 * uniqueN(na.omit(h$tip)) / nrow(h)),
    matched_placed   = sum(!no_match & !is.na(h$tip)),         # checklist match + tip
    matched_absent   = sum(!no_match &  is.na(h$tip)),         # checklist match, no tip
    nomatch_placed   = sum( no_match & !is.na(h$tip)),         # no checklist match, but IS a tip
    nomatch_absent   = sum( no_match &  is.na(h$tip)))         # neither
}) |> t()
write.csv(oo, "genomes_per_group_new.csv", row.names = TRUE)
Map(function(h, p) c(placed_rows = sum(!is.na(h$tip)), unique_tips = length(p$genome_tips)),
    harmonized, placed)

## PHASE 5 — the DISTRIBUTION of nearest-taxon distances of sequenced genomes
# The mean (MNTD) hides the story on heavily right-skewed data: clumps of
# species with tiny NTD + a long tail of isolated species with huge NTD, with
# few species near the mean. So we keep and test the whole distribution.
#
# Per run:
# - raw NTD vector (nn)               : the primary object, for plotting
# - median NTD + IQR + skew           : robust "typical gap" and shape
# - frac_above(threshold)             : % of species with NO relative within X
# - NTI_mean / NTI_median             : standardized MNTD (mean- and median-based)
# - SES_var                           : is the SPREAD more extreme than random?  <- clumped-and-gapped test
# - NRI                               : standardized MPD (deep clustering)  vs  NTI (shallow)

## nearest-taxon + mean-pairwise from ONE distance matrix
disp_stats <- function(pool, idx, dated) {
  D <- castor::get_all_pairwise_distances(pool, only_clades = idx)
  if (dated) D <- D / 2
  diag(D) <- NA
  list(nn  = apply(D, 1, min, na.rm = TRUE),        # nearest-taxon distances
       mpd = mean(D[upper.tri(D)]))                 # mean pairwise distance
}

dispersion <- function(pool, genome_tips, dated, nrep = 999, seed = 1, threshold = NA) {
  gt  <- intersect(genome_tips, pool$tip.label)
  k   <- length(gt); idx <- match(gt, pool$tip.label)
  o   <- disp_stats(pool, idx, dated)
  nn  <- o$nn
  skew <- mean((nn - mean(nn))^3) / sd(nn)^3
  
  set.seed(seed); ntip <- length(pool$tip.label)
  ns <- replicate(nrep, {                            # null: keep the moments of each draw's NTD vector
    d <- disp_stats(pool, sample.int(ntip, k), dated)
    c(mean = mean(d$nn), median = median(d$nn), var = var(d$nn), mpd = d$mpd)
  })
  ses <- function(obs, nl) (obs - mean(nl)) / sd(nl)
  
  list(
    k = k, units = if (dated) "Myr" else "subst",
    nn = setNames(nn, gt),                           # raw distribution (plot this)
    median = median(nn), IQR = IQR(nn), q90 = quantile(nn, .9, names = FALSE),
    var = var(nn), skew = skew,
    frac_above = if (!is.na(threshold)) mean(nn > threshold) else NA_real_,
    NTI_mean   = -ses(mean(nn),   ns["mean",]),      # standardized MNTD (mean)
    NTI_median = -ses(median(nn), ns["median",]),    # robust to skew  <- better headline
    SES_var    =  ses(var(nn),    ns["var",]),       # >0 = spread MORE extreme than random (clumped+gapped)
    p_var      =  mean(ns["var",] >= var(nn)),
    NRI        = -ses(o$mpd,      ns["mpd",])         # standardized MPD (deep clustering)
  )
}

disp <- lapply(names(placed), function(nm)
  dispersion(trees[[nm]], placed[[nm]]$genome_tips, runs[[nm]]$dated,
             nrep = 999, threshold = if (runs[[nm]]$dated) 10 else NA))  # 10 Myr placeholder ref
names(disp) <- names(placed)

collate <- rbindlist(lapply(names(disp), function(nm) with(disp[[nm]],
    data.table(run = nm, k = k, units = units,
    median = round(median,2), IQR = round(IQR,2), skew = round(skew,2),
    pct_isolated = round(100*frac_above,0),          # % with no relative within threshold
    NTI_med = round(NTI_median,2), NTI_mean = round(NTI_mean,2),
    SES_var = round(SES_var,2), NRI = round(NRI,2)))))
print(collate)
write.csv(collate, "collate_new.csv", row.names = TRUE)

### the primary figure: NTD distributions (one panel per group)
nn_long <- rbindlist(lapply(names(disp), function(nm)
  data.table(run = nm, units = disp[[nm]]$units, ntd = disp[[nm]]$nn)))

refs <- data.table(run = names(disp))
refs[, units := sapply(disp, `[[`, "units")]
refs <- refs[units == "Myr"]
refs[, med := sapply(disp[run], `[[`, "median")]
refs[, thr := 10]

ggplot(nn_long[units == "Myr"], aes(ntd)) +
  geom_histogram(bins = 40) +
  geom_vline(data = refs, aes(xintercept = thr), colour = "red",       lty = 2) +
  geom_vline(data = refs, aes(xintercept = med), colour = "steelblue", lty = 1) +
  scale_x_continuous(trans = "log10") +
  facet_wrap(~ run, scales = "free_y") +
  labs(x = "log(Myr to nearest sequenced relative)", y = "species") +
  theme_minimal()

# read the SHAPE: a right-skewed pile-low-with-long-tail,
# most species isolated, a minority in dense pockets.

# READING IT:
#  - obs_mntd (Myr, dated runs): the "phantom gap" — typical distance to the nearest
#    sequenced relative. Compare against a mechanism-tractability reference to make
#    the "too far to study" point. NOT comparable between dated and undated runs.
#  - NTI: comparable across ALL ten. Consistent sign across groups = a general pattern;
#    magnitude differences (e.g. plants vs insects) = the cross-taxon story.
#  - plant backbone runs (LCVP/TPL/WP) should agree = backbone-robustness;
#    Carruthers is provisional pending the grafted-tip check.

#### PHASE 6. ACCUMULATION THROUGH TIME
# Do the gaps fill, or persist?
#
# The median NTD always fall as n grows (adding tips can only shrink nearest-
# neighbor distances). So "median dropped over time" proves nothing. The real
# test is NTI_median at each time increment — the offset from a random draw of that
# year's n. If NTI stays flat/rises as genomes accumulate, the clumped-and-gapped
# structure persists despite growth ("more genomes, same gaps"). If NTI falls to
# 0, accumulation is randomizing / filling gaps.

## earliest reference-grade date per tip (a tip exists once its first genome crossed the bar)
tip_dates <- function(nm) {
  grp <- sub("_.*", "", nm)
  h   <- as.data.table(harmonized[[nm]])[!is.na(tip), .(submitted, tip)]
  rs  <- as.data.table(ref_sets[[grp]])[, .(species, first_grade_date)]
  m   <- merge(h, rs, by.x = "submitted", by.y = "species", all.x = TRUE)
  m[!is.na(first_grade_date), .(date = min(first_grade_date)), by = tip]
}

## per-year: cumulative n, median NTD, pct_isolated, and NTI_median vs random-n null
accumulate <- function(pool, td, dated, threshold, nrep = 99, min_n = 20, seed = 1) {
  ntip  <- length(pool$tip.label)
  yrs   <- seq(as.integer(format(min(td$date), "%Y")),
               as.integer(format(Sys.Date(), "%Y")))
  set.seed(seed)
  rbindlist(lapply(yrs, function(y) {
    tips_y <- td[date <= as.Date(paste0(y, "-12-31")), tip]
    k <- length(tips_y); if (k < min_n) return(NULL)
    idx <- match(tips_y, pool$tip.label)
    nn  <- disp_stats(pool, idx, dated)$nn
    nulmed <- replicate(nrep, median(disp_stats(pool, sample.int(ntip, k), dated)$nn))
    data.table(year = y, n = k,
               median       = median(nn),
               pct_isolated = if (!is.na(threshold)) 100 * mean(nn > threshold) else NA_real_,
               NTI_median   = -(median(nn) - mean(nulmed)) / sd(nulmed))
  }))
}

## run across groups
accum <- lapply(names(placed), function(nm) {
  td <- tip_dates(nm)
  cbind(run = nm, accumulate(trees[[nm]], td, runs[[nm]]$dated,
                             threshold = if (runs[[nm]]$dated) 10 else NA))
})
accum <- rbindlist(accum)

## Threshold calibration — anchor "close relative" to reference-genome pairs
# measured on each tree, in that tree's own units (Myr for dated, substitutions
# for the undated insect tree). This makes the undated insect result parallel in
# meaning to the dated ones, and avoids assuming an abstract substitution cutoff
# maps onto the tree's (compressed) branch-length scale.

pair_dist <- function(tree, labels, dated) {
  present <- intersect(labels, tree$tip.label)
  if (length(present) < 2) { message("missing: ", paste(setdiff(labels, present), collapse=", ")); return(NULL) }
  D <- castor::get_all_pairwise_distances(tree, only_clades = match(present, tree$tip.label))
  if (dated) D <- D / 2
  dimnames(D) <- list(present, present); round(D, 4)
}
## INSECTS: divergence tiers, in the insect tree's units
pair_dist(trees$insects, c(
  "Drosophila_melanogaster","Drosophila_simulans",     # sibling   (~2.5-5 Mya, ~0.12 dS)
  "Drosophila_yakuba",                                  # subgroup  (~10-13 Mya, ~0.35 dS), same as D. melanogaster–teissieri substitutions=0.0015
  "Drosophila_pseudoobscura",                           # subgenus  (~25-40 Mya, saturated)
  "Drosophila_virilis"), dated = FALSE)                 # deep      (~40-50+ Mya)

it <- trees$insects
subgroup_pairs <- list(
  Drosophila = c("Drosophila_melanogaster","Drosophila_yakuba"),      # ~10-13 My
  Anopheles  = c("Anopheles_gambiae","Anopheles_stephensi"),          # ~10-25 My
  Heliconius = c("Heliconius_melpomene","Heliconius_erato"),          # ~6-12 My
  Apis       = c("Apis_cerana","Apis_dorsata"),                    # cavity vs giant, ~8-15 My
  Diabrotica = c("Diabrotica_virgifera","Diabrotica_undecimpunctata") # ~14-17 My (beetle)
)

subgroup_d <- sapply(subgroup_pairs, function(p) {
  pres <- intersect(p, it$tip.label)
  if (length(pres) < 2) { message("missing: ", paste(setdiff(p,pres), collapse=", ")); return(NA_real_) }
  D <- castor::get_all_pairwise_distances(it, only_clades = match(pres, it$tip.label)); D[1,2]
})
subgroup_d
median(subgroup_d, na.rm = TRUE)     # <- the insect-wide subgroup threshold

thr_insect <- 0.0138 #central tendency of the non-Drosophila, Drosophila being an outlier.

#grep("Drosophila", trees$insects$tip.label, value = TRUE)   # see the full Drosophila sampling
#dros_present <- grep("Drosophila", trees$insects$tip.label, value = TRUE)
#Dd <- pair_dist(trees$insects, dros_present, dated = FALSE)
#Dd["Drosophila_melanogaster", ]   # all distances from mel to its tree-mates, sorted

## PLANTS: validate with Arabidopsis on the dated tree
pair_dist(trees$plants_LCVP,
          c("Arabidopsis_thaliana","Arabidopsis_lyrata"), dated = TRUE)   # expect ~5-10 Myr
# This lands near 10-Myr threshold, 10 Myr is the Arabidopsis-group scale.

## ---- add insects to the pct_isolated figure with the calibrated threshold ----
td_ins  <- tip_dates("insects")
acc_ins <- cbind(run = "insects",
                 accumulate(trees$insects, td_ins, dated = FALSE, threshold = thr_insect))
accum2  <- rbind(accum[run != "insects"], acc_ins)   # now every group has pct_isolated

## ---- and add insects to the phase-5 NTD histogram (substitution axis, separate panel) ----
ggplot(data.frame(ntd = disp$insects$nn), aes(ntd)) +
  geom_histogram(bins = 40) +
  geom_vline(xintercept = thr_insect, colour = "red", lty = 2) +   # calibrated threshold
  geom_vline(xintercept = median(disp$insects$nn), colour = "steelblue", lty = 1) +  # median
  scale_x_continuous(trans = "log10") +
  labs(x = "log(subs/site to nearest sequenced relative)", y = "species") +
  theme_minimal()

### figure 2a: "more genomes, same gaps" — pct_isolated (or median) vs cumulative n
cols <- c("#00AFBB","#FF4D6FFF",  "#BD777AFF","#DF7713FF", "#F9C000FF", "#86AD34FF", "#5D7298FF", "#81B28DFF", "#7E1A2FFF", "#C8350DFF", "#2D2651FF")
ggplot(accum2[!is.na(pct_isolated)], aes(n, pct_isolated, colour = run)) +
  geom_line() + geom_point(size = .8) +
  scale_color_manual(values = cols) +
  labs(x = "cumulative reference-grade genomes",
       y = "% isolated (beyond clade's close-relative threshold)") +
  theme_minimal()
# A line that stays HIGH as n climbs rightward = gaps persist despite growth;
# a line sloping down toward 0 = accumulation is filling the isolated tail.

### figure 2b: the rigorous test — NTI_median trajectory (n-dependence removed)
ggplot(accum, aes(year, NTI_median, colour = run)) +
  geom_hline(yintercept = 0, lty = 3) + geom_line() + geom_point(size = .8) +
  scale_color_manual(values = cols) +
  labs(x = "year", y = "NTI (median), vs random draw of that year's n") +
  theme_minimal()
# Flat or rising above 0 means structure persists/intensifies as genomes
# accumulate. FALLING toward 0 means growth randomizes the sample.

yy <- print(accum[, .SD[c(1, .N)], by = run])   # first vs last time-slice per group
write.csv(yy, "accumulation_slices.csv", row.names = FALSE)

### Significance testing for the dispersion metrics
#
# Permutation p-values from the same null (k random tips from the pool, nrep
# draws). Correctly defined:
# - +1 correction: p = (1 + #{null as-extreme}) / (nrep + 1), so the lower limit is
#    1/(nrep+1) = 0.001 at nrep=999.
# - direction matters per metric:
#    MNTD / MPD  : clustering = obs below null  -> test "clustered"
#    NTD variance: clumped+gapped = obs above null -> test "high"
# - NTI = -SES(MNTD), NRI = -SES(MPD): positive = clustered.

perm <- function(obs, null) {
  n <- length(null); d <- obs - mean(null)
  list(SES         = d / sd(null),
       p_two       = (1 + sum(abs(null - mean(null)) >= abs(d))) / (n + 1),
       p_clustered = (1 + sum(null <= obs)) / (n + 1),   # obs below null
       p_high      = (1 + sum(null >= obs)) / (n + 1))   # obs above null
}

dispersion_sig <- function(pool, genome_tips, dated, nrep = 999, seed = 1) {
  gt  <- intersect(genome_tips, pool$tip.label); k <- length(gt)
  idx <- match(gt, pool$tip.label)
  o   <- disp_stats(pool, idx, dated)
  obs <- c(mean = mean(o$nn), median = median(o$nn), var = var(o$nn), mpd = o$mpd)
  
  set.seed(seed); ntip <- length(pool$tip.label)
  ns <- replicate(nrep, { d <- disp_stats(pool, sample.int(ntip, k), dated)
  c(mean = mean(d$nn), median = median(d$nn),
    var = var(d$nn), mpd = d$mpd) })
  
  pm  <- perm(obs["mean"],   ns["mean",])
  pmd <- perm(obs["median"], ns["median",])
  pmp <- perm(obs["mpd"],    ns["mpd",])
  pv  <- perm(obs["var"],    ns["var",])
  
  data.table(
    metric = c("NTI_mean","NTI_median","NRI","var"),
    k      = k,
    observed = round(c(obs["mean"], obs["median"], obs["mpd"], obs["var"]), 3),
    effect   = round(c(-pm$SES, -pmd$SES, -pmp$SES, pv$SES), 2),   # NTI/NRI = -SES; var = SES
    p_two    = c(pm$p_two, pmd$p_two, pmp$p_two, pv$p_two),
    p_dir    = c(pm$p_clustered, pmd$p_clustered, pmp$p_clustered, pv$p_high),  # directional
    dated    = dated)
}

## run across the ten groups
sig <- rbindlist(lapply(names(placed), function(nm)
  cbind(run = nm, dispersion_sig(trees[[nm]], placed[[nm]]$genome_tips,
                                 runs[[nm]]$dated, nrep = 999))))

## multiple-testing correction across all tests
sig[, p_dir_fdr := p.adjust(p_dir, method = "BH")]   # Benjamini-Hochberg across the 40 tests
sig_median <- sig[metric == "NTI_median"]                    # the headline metric, all groups
print(sig_median)
write.csv(sig_median, "sig_median_headline.csv", row.names = FALSE)
print(sig)                                            # full table
write.csv(sig, "sig.csv", row.names = FALSE)
# READING:
#  - effect > 0 for NTI/NRI = clustered; effect > 0 for var being more spread than random.
#  - p_dir at the 0.001 floor = observed beyond all 999 nulls.
#  - var p_dir non-significant means the gap-distribution spread is approximately
#    random even though the center is clustered — location shifted, shape did not.

#### Phase 7: Orchestration
thr_of <- function(nm) if (runs[[nm]]$dated) 10 else 0.0138   # calibrated close-relative cutoff

req <- c("taxon","dated","tree","taxonomy"); sapply(names(runs), \(nm) setdiff(req, names(runs[[nm]])))

disp$insects$frac_above <- mean(disp$insects$nn > 0.0138)

results <- lapply(setNames(names(runs), names(runs)), function(nm) {
  pl <- placed[[nm]]; ha <- as.data.table(harmonized[[nm]])
  list(
    disp        = disp[[nm]],
    sig         = sig[run == nm],
    accum       = accum2[run == nm],
    genome_tips = pl$genome_tips,          # store the tips (for the beetle extraction)
    n_placed    = length(pl$genome_tips),
    n_absent    = length(pl$absent),       # standardized, not on tree
    n_unmatched = length(pl$unmatched),    # couldn't standardize
    n_review    = sum(ha$review),
    match_rate  = mean(ha$name_status != "unmatched"),
    dated       = runs[[nm]]$dated)
})

#### Phase 8. Beetles as extracted clade
it <- trees$insects
tip_genus <- sub("_.*", "", it$tip.label)

results$insects$disp$k     # want ~1623

# map genus -> family via taxizedb (offline NCBI dump), then keep Coleoptera families
taxizedb::db_download_ncbi()      # downloads + builds the local NCBI taxonomy SQLite (one-time, ~large)
taxizedb::src_ncbi()              # should connect without error

con   <- dbConnect(RSQLite::SQLite(), "C:/Users/jared/AppData/Local/Cache/R/taxizedb/NCBI.sql") #INSERT OWN PATH
nodes <- as.data.table(dbReadTable(con, "nodes"))
names <- as.data.table(dbReadTable(con, "names"))
dbDisconnect(con)
str(nodes); str(names)    

#beetle-specific NTD skew
skewness(results$beetles$disp$nn)

kids <- function(x) nodes[parent_tax_id %in% x, tax_id]
all_ids <- ids <- 7041L
repeat { ids <- kids(ids); if (!length(ids)) break; all_ids <- c(all_ids, ids) }

gen_ids       <- nodes[tax_id %in% all_ids & rank == "genus", tax_id]
beetle_genera <- names[tax_id %in% gen_ids & name_class == "scientific name", name_txt]  # name_txt!

beetle_tips   <- it$tip.label[sub("_.*","", it$tip.label) %in% beetle_genera]
length(beetle_genera); length(beetle_tips)
"Agrilus" %in% beetle_genera        # must be TRUE — the jewel beetles in your tips

# numerator
beetle_pool <- ape::keep.tip(it, beetle_tips)
beetle_gt   <- intersect(results$insects$genome_tips, beetle_tips)
length(beetle_gt)                       # beetle genomes placed on the tree: 202

length(intersect(placed$insects$genome_tips, beetle_tips))   # new numerator over 202

# denominator, beetle genome species in reference-grade set (post-quality-gate)
ins_gen  <- ref_sets$insects            # reference-grade insect species + first_grade_date
# how many of those are beetles (by genus membership)?
# computed from ref_sets
rg_beetle <- as.data.table(ref_sets$insects)[sub(" .*", "", species) %in% beetle_genera]
#rg_beetle <- ins_gen[sub(" .*","",species) %in% beetle_genera] #alternative calculation should match
nrow(rg_beetle)                         # beetles surviving the QUALITY gate: 414

# the nesting check: is every placed beetle in the reference-grade beetle set?
sum(beetle_gt %in% gsub(" ", "_", rg_beetle$species))   # should equal 199

setdiff(beetle_gt, gsub(" ", "_", rg_beetle$species))   # the one
h <- as.data.table(harmonized$insects)
h[gsub(" ", "_", tip) %in% setdiff(beetle_gt, gsub(" ", "_", rg_beetle$species)),
  .(submitted, accepted, tip, name_status)]

results$beetles <- list(
  disp = dispersion(beetle_pool, beetle_gt, dated = FALSE, threshold = 0.0138),
  sig  = dispersion_sig(beetle_pool, beetle_gt, dated = FALSE),
  dated = FALSE)

beetle_nn <- results$beetles$disp$nn
ggplot(data.frame(ntd = beetle_nn), aes(ntd)) +
  geom_histogram(bins = 25) +                                   
  geom_vline(xintercept = 0.0138, colour = "red",       lty = 2) +   
  geom_vline(xintercept = median(beetle_nn), colour = "steelblue", lty = 1) +  
  scale_x_continuous(trans = "log10") +                          
  labs(x = "log(subs/site to nearest sequenced relative)",
       y = "number of beetle genomes") +
  theme_minimal()

#### PHASE 9. COLLATE (cross-taxon result)
final_collate <- rbindlist(lapply(names(results), function(nm) {
  d <- results[[nm]]$disp
  s <- results[[nm]]$sig
  data.table(
    run          = nm,
    k            = d$k,
    units        = d$units,
    median_ntd   = round(d$median, 3),
    pct_isolated = round(100 * d$frac_above, 0),
    NTI_median   = round(s[metric == "NTI_median", effect], 2),
    NRI          = round(s[metric == "NRI",        effect], 2),
    SES_var      = round(s[metric == "var",        effect], 2),
    p_NTI        = s[metric == "NTI_median", p_dir],
    p_var        = s[metric == "var",        p_dir])
}), fill = TRUE)
print(final_collate)
write.csv(final_collate, "final_collate.csv", row.names = TRUE)

#### PHASE 10. SENSITIVITY ANALYSIS (placement of threshold)
grid_myr  <- c(2, 5, 10, 15, 20)
sens <- rbindlist(lapply(names(disp), function(nm) {
  d <- disp[[nm]]; if (!results[[nm]]$dated) return(NULL)   # dated clades on Myr grid
  data.table(run = nm, thr = grid_myr,
             pct = sapply(grid_myr, function(t) 100 * mean(d$nn > t)))
}))
sens
write.csv(sens, "sensitivity.csv", row.names = TRUE)

# on-tree insect subgroup calibration (five genera, four orders):
#   Drosophila 0.0015 (low outlier), Apis 0.0082, Heliconius 0.0125,
#   Diabrotica 0.0152, Anopheles 0.0410; primary threshold = 0.0138
grid_sub <- sort(c(0.0015, subgroup_d["Apis"], subgroup_d["Heliconius"],
                   0.0138, subgroup_d["Diabrotica"], 0.0273, subgroup_d["Anopheles"]))
grid_sub <- unname(round(unique(grid_sub), 4))

thr_insect <- 0.0138   # primary: near-median of the five-genus subgroup calibration

sens_ins <- rbindlist(lapply(c("insects","beetles"), function(nm) {
  d <- if (nm == "beetles") results$beetles$disp$nn else disp[[nm]]$nn
  data.table(run = nm, thr = grid_sub,
             pct = sapply(grid_sub, function(t) 100 * mean(d > t)))
}))
sens_ins
write.csv(sens_ins, "sensitivity_insects.csv", row.names = TRUE)

newcols <- c("#00AFBB","#FF4D6FFF",  "#BD777AFF", "#F9C000FF", "#86AD34FF", "#5D7298FF", "#81B28DFF", "#7E1A2FFF", "#C8350DFF", "#2D2651FF")
bugcols <- c("#579EA4FF","#DF7713FF")
p_dated <- ggplot(sens, aes(thr, pct, colour = run)) +
  geom_line() + geom_point(size = .8) +
  geom_vline(xintercept = 10, lty = 3) +
  scale_color_manual(values = newcols) +
  labs(x = "close-relative threshold (Myr)", y = "% isolated") + theme_minimal()
p_sub <- ggplot(sens_ins, aes(thr, pct, colour = run)) +
  geom_line() + geom_point(size = .8) +
  geom_vline(xintercept = 0.0138, lty = 3) +
  scale_color_manual(values = bugcols) +
  scale_x_continuous(trans = "log10") +
  labs(x = "close-relative threshold (subst/site)", y = NULL) + theme_minimal()
p_dated + p_sub + plot_layout(widths = c(2, 1))

#### PHASE 11. BOUNDING ANALYSIS — does the unplaced remainder change the answer?
# Species absent from a backbone cannot be placed, and the residual is large in
# some clades (insects 50%, plants 34%). Rather than impute their positions —
# which would manufacture the dependent variable — I BOUND the result: assign
# every unplaced reference-grade species the SMALLEST nearest-taxon distance it
# could possibly have, and ask whether the isolated fraction survives.
#
# Best case per unplaced species U (genus g):
# 1) g contains a placed genome  -> 0    (U could be sister to that genome;
#                                          that genome's own NTD also -> 0)
# 2) g is on the tree, no genome -> min over tips of g of the distance to the
#                                    nearest genome tip (U must attach in or
#                                    near g, so it cannot do better)
# 3) g absent from the tree      -> 0    (maximally generous; counted separately)
# The resulting number is a lower bound: the isolated fraction cannot be lower than this.

bound_isolation <- function(nm, thr) {
  tree  <- trees[[nm]]
  dated <- runs[[nm]]$dated
  h     <- as.data.table(harmonized[[nm]])
  gt    <- unique(na.omit(h$tip))                 # placed genome tips
  nn    <- disp[[nm]]$nn                          # observed NTDs, named by tip
  
  ## distance from EVERY tip to its nearest genome tip — O(n), not a full matrix
  fnt <- castor::find_nearest_tips(tree, target_tips = gt)$nearest_distance_per_tip
  if (dated) fnt <- fnt / 2                       # patristic/2 = Myr
  gmin <- tapply(fnt, sub("_.*", "", tree$tip.label), min)   # per-genus best case
  # NB genera containing a genome tip get 0 automatically (that tip is its own target)
  
  ## unplaced reference-grade species
  un       <- h[is.na(tip), submitted]
  un_genus <- sub(" .*", "", un)
  best     <- unname(gmin[un_genus])
  off_tree <- is.na(best)                         # (c) genus not on the backbone at all
  best[off_tree] <- 0
  
  ## (a) an unplaced congener means the placed genome's own NTD could be 0 too
  shared <- intersect(un_genus, sub("_.*", "", gt))
  nn_adj <- nn
  nn_adj[sub("_.*", "", names(nn_adj)) %in% shared] <- 0
  
  all_ntd <- c(nn_adj, best)
  data.table(run = nm,
             n_placed   = length(nn),
             n_unplaced = length(best),
             n_off_tree = sum(off_tree),          # weakest assumption; report it
             obs_pct    = round(100 * mean(nn > thr), 1),        # placed subset only
             bound_pct  = round(100 * mean(all_ntd > thr), 1))   # ALL reference-grade
}

bounds <- rbindlist(lapply(names(disp), function(nm) bound_isolation(nm, thr_of(nm))))
print(bounds)
write.csv(bounds, "bounds.csv", row.names = TRUE)

# obs_pct   = the number reported in the main analysis (placed species only)
# bound_pct = the number if every unplaced species had the closest relative it
#             possibly could. The true value lies between, and much nearer
#             obs_pct, since rules 1-3 are deliberately extreme.

##For beetle-specific bounds
nn_adj <- results$beetles$disp$nn
mean(nn_adj > 0.0138)                    

# beetle induced subtree and its genome tips
bgt   <- intersect(placed$insects$genome_tips, beetle_tips)
btree <- keep.tip(trees$insects, beetle_tips)
# adapt bound_isolation for the beetle objects (undated, thr 0.0138):
fnt   <- castor::find_nearest_tips(btree, target_tips = bgt)$nearest_distance_per_tip
gmin  <- tapply(fnt, sub("_.*","", btree$tip.label), min)

h_ins <- as.data.table(harmonized$insects)
un    <- h_ins[is.na(tip) & sub(" .*","",submitted) %in% beetle_genera, submitted]
best  <- unname(gmin[sub(" .*","", un)]); best[is.na(best)] <- 0

shared <- intersect(sub(" .*","",un), sub("_.*","", bgt))
nn_adj[sub("_.*","",names(nn_adj)) %in% shared] <- 0

c(obs = 100*mean(results$beetles$disp$nn > 0.0138),
  n_total = length(nn_adj) + length(best),
  bound = 100*mean(c(nn_adj, best) > 0.0138))

##bias test
bias_test <- function(nm) {
  h <- as.data.table(harmonized[[nm]])
  h[, genus := sub(" .*", "", submitted)][, n_cong := .N - 1L, by = genus]
  h[, .(n = .N,
        median_congener_genomes = as.double(median(n_cong)),
        pct_singleton = round(100 * mean(n_cong == 0))), by = .(placed = !is.na(tip))]
}
bias <- rbindlist(lapply(names(harmonized), function(nm) cbind(run = nm, bias_test(nm))))
write.csv(bias, "bias.csv", row.names = FALSE)

#h <- as.data.table(harmonized$amphibians)
#h[is.na(tip), .N, by = .(genus = sub(" .*", "", submitted))][order(-N)]
#h[!is.na(tip) & grepl("^Desmognathus", submitted), .N]     # placed Desmognathus

#### PHASE 12. POST HOC GENUS-RICHNESS OF THE REFERENCE-GRADE SET  (tree-free, 100% coverage)
# Every other analysis here is conditional on placement, so a fraction of each
# clade (from 7% mammals to 50% insects) is unaccounted. Genus membership needs
# no tree, so this description covers the complete reference-grade set and is
# immune to the coverage problem — the natural companion to the bias analysis.
# This measures taxonomic clumping, not phylogenetic proximity, and the singleton fraction is
# not comparable across clades as an absolute. The calibration below quantifies
# how well having a congener genome predicts having a close relative per clade.

## being in a genus doesn't depend on a tree, so the four plant runs share a genome set
grp_run <- c(plants = "plants_carruthers", mammals = "mammals", birds = "birds",
             amphibians = "amphibians", squamates = "squamates",
             fishes = "fishes", insects = "insects")

gen <- rbindlist(lapply(names(grp_run), function(g) {
  h <- as.data.table(harmonized[[grp_run[g]]])
  h[, .(group = g, genus = sub(" .*", "", submitted), placed = !is.na(tip))]
}))

## beetles: a taxonomic subset of insects, tree-free via beetle_genera
gen <- rbind(gen, gen[group == "insects" & genus %in% beetle_genera][, group := "beetles"])

### Fig4: genera by number of reference-grade genomes
## each includes complete set and the subset the tree can use
rich <- rbind(
  gen[,                 .N, by = .(group, genus)][, .(n_genera = .N), by = .(group, k = pmin(N, 8))][, set := "all reference-grade"],
  gen[placed == TRUE,   .N, by = .(group, genus)][, .(n_genera = .N), by = .(group, k = pmin(N, 8))][, set := "placed on mega-tree"])

ggplot(rich, aes(k, n_genera, fill = set)) +
  geom_col(position = "dodge") +
  facet_wrap(~ group, scales = "free_y") +
  scale_x_continuous(breaks = 1:8, labels = c(1:7, "8+")) +
  labs(x = "species with reference-grade genomes in genus", y = "number of genera", fill = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
# The gap between the two series shows the coverage problem.

singletons <- gen[, .(genera = uniqueN(genus),
        pct_singleton_genera = round(100 * mean(.SD[, .N, by = genus]$N == 1))),
    by = group]
write.csv(singletons, "singletons.csv", row.names = TRUE)

#### Calibration: does a congener genome mean a close relative?
## For placed species only (the only ones with an NTD), compare congener
## presence against the clade's close-relative threshold. This says how much
## the histogram above can be trusted as a proxy.
calib <- rbindlist(lapply(names(grp_run), function(g) {
  nm <- grp_run[g]
  h  <- as.data.table(harmonized[[nm]])[!is.na(tip)]
  if (g == "beetles") h <- h[sub(" .*", "", submitted) %in% beetle_genera]
  h[, genus := sub(" .*", "", submitted)][, n_cong := .N - 1L, by = genus]
  nn <- if (g == "beetles") results$beetles$disp$nn else disp[[nm]]$nn
  h[, ntd := nn[tip]]
  h <- h[!is.na(ntd)]
  thr <- if (g == "beetles") 0.0138 else thr_of(nm)
  h[, .(group = g, n = .N,
        pct_close_given_congener = round(100 * mean(ntd[n_cong > 0]  <= thr)),
        pct_close_given_none     = round(100 * mean(ntd[n_cong == 0] <= thr)))]
}))
print(calib)
write.csv(calib, "calib.csv", row.names = TRUE)
# pct_close_given_congener near 100 means a genus is a good proxy for proximity in
# this clade, and the histogram reads directly as a phylogenetic statement.
# well below 100 means congeners are often distant; the histogram overstates how
# much of the sampling is mechanistically usable, and should be presented as
# an upper bound on the closeness the full set could have.
