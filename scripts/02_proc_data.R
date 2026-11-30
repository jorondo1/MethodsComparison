# Phyloseq objects of ONE dataset, from its merged tables -> Out/_Rdata/cache/<DS>/ps_raw.RDS, ps_rare.RDS, exclusions.tsv, coverage.tsv
# Usually run by scripts/01_run_all.R, which then assembles all datasets into Out/_Rdata/ps_raw.ls.RDS / ps_rare.ls.RDS.
# By hand: Rscript scripts/02_proc_data.R <dataset>   (or set DS <- '<dataset>' and source() this file)
pacman::p_load(phyloseq,mgx.tools, # unloadNamespace("mgx.tools"); devtools::install_github("jorondo1/mgx.tools", force = TRUE); library(mgx.tools)
       tidyverse, magrittr, doParallel, furrr)

if (length(commandArgs(trailingOnly = TRUE)) > 0) DS <- commandArgs(trailingOnly = TRUE)[1]
if (!exists('DS')) stop('No dataset given: Rscript scripts/02_proc_data.R <dataset>')
cache_dir <- file.path('Out/_Rdata/cache', DS)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
message('### ', DS, ': parsing and rarefaction -> ', cache_dir)

# Cores for the rarefaction: the Slurm allocation on the HPC, else all but one
N_CORES <- as.integer(Sys.getenv('SLURM_CPUS_ON_NODE', parallel::detectCores() - 1))

# Readers for the merged tables (scripts/src/merge_tables.sh on the HPC), meta_parsing() and dataset_fixes()
source('scripts/utils/parse_merged.R')
# Sample data of each dataset (+ the external Moss MAGs object)
source('scripts/utils/sample_data.R')
sam_data <- load_sample_data()

# Full phyloseq objects: one per database, ps_raw$<database>
ps_raw <- meta_parsing(DS, sam_data[[DS]])
ps_raw <- dataset_fixes(DS, ps_raw, sam_data)

write_rds(ps_raw, file.path(cache_dir, 'ps_raw.RDS'), compress = 'gz')

# Inclusion rules (2026-11-30; doc/METHODS.md, section 2) ----------------------------------------------------------
# ps_raw keeps every sample and table; these rules decide what goes into ps_rare, hence into every analysis.
#   1. Profile size, in the tool's own unit: mOTUs >= 100 marker-gene inserts; Kraken-Bracken, sourmash and sylph seq
#      >= 1,000 counts (reads, or weighted hashes), which is also the lowest possible rarefaction depth. With N counts,
#      the detection limit is ~1/N. sylph tax keeps the samples kept for its _Seq twin; MetaPhlAn reports no counts.
#   2. Coverage: a table needs >= MIN_COVERAGE of the dataset's samples, i.e. those with a non-empty profile in at least
#      one database.
# No sequencing-depth rule (dropped 2026-11-30): the profile-size rule already removes the shallowest samples (AD_Skin,
# 48k-99k read pairs) wherever their profile is too thin.
# Tables: exclusions.tsv (one row per sample excluded from a table, with the rule) and coverage.tsv (one row per table).
MIN_COUNTS <- c(marker = 100, sequence = 1000)
MIN_COVERAGE <- 0.5

count_family <- function(db) case_when(
  str_detect(db, '^MOTUS') ~ 'marker',
  str_detect(db, '^KB|^SM_|_Seq$') ~ 'sequence',
  .default = NA_character_) # MetaPhlAn, sylph tax

dataset_samples <- ps_raw %>% map(\(ps) sample_names(ps)[sample_sums(ps) > 0]) %>% reduce(union)

# Rule 1, per table: rule = why the sample is excluded (NA = kept)
rules <- imap(ps_raw, function(ps, db) {
  s <- sample_sums(ps)
  fam <- count_family(db)
  tibble(Sample = names(s), rule = case_when(
    s == 0 ~ 'empty profile',
    !is.na(fam) & s < MIN_COUNTS[fam] ~ paste0('profile < ', format(MIN_COUNTS[fam], big.mark = ','), ' counts'),
    .default = NA_character_))
})
for (db in str_subset(names(rules), '_Tax$')) {
  twin <- str_replace(db, '_Tax$', '_Seq')
  if (!twin %in% names(rules)) next
  seq_kept <- rules[[twin]]$Sample[is.na(rules[[twin]]$rule)]
  rules[[db]] <- mutate(rules[[db]], rule = if_else(is.na(rule) & !Sample %in% seq_kept, paste('not kept for', twin), rule))
}

exclusions <- imap(rules, \(r, db) r %>% filter(!is.na(rule)) %>% mutate(Dataset = DS, Database = db, .before = 1)) %>%
  list_rbind()
# Rule 2
coverage <- imap(rules, \(r, db) tibble(Dataset = DS, Database = db, n_profiled = sum(r$rule != 'empty profile' | is.na(r$rule)),
                                         n_kept = sum(is.na(r$rule)))) %>%
  list_rbind() %>%
  mutate(n_dataset = length(dataset_samples), coverage = n_kept / n_dataset, kept = coverage >= MIN_COVERAGE)
write_tsv(exclusions, file.path(cache_dir, 'exclusions.tsv'))
write_tsv(coverage, file.path(cache_dir, 'coverage.tsv'))

for (i in seq_len(nrow(coverage))) {
  message(sprintf('Inclusion rules: %s %s, %d of %d samples kept (%.1f %%)%s', DS, coverage$Database[i], coverage$n_kept[i],
                  coverage$n_dataset[i], 100 * coverage$coverage[i],
                  if (coverage$kept[i]) '' else sprintf(': TABLE LEFT OUT (< %.0f %%)', 100 * MIN_COVERAGE)))
}

ps_kept <- imap(ps_raw[coverage$Database[coverage$kept]], function(ps, db) {
  keep <- rules[[db]]$Sample[is.na(rules[[db]]$rule)]
  ps <- prune_samples(sample_names(ps) %in% keep, ps)
  prune_taxa(taxa_sums(ps) > 0, ps)
})

# Rarefied: tools whose counts estimate genome-wide reads (Kraken-Bracken, sylph seq) or abundance-weighted k-mer
# hashes (sourmash). Not rarefied: the marker-gene profilers and sylph tax (taxonomic abundances).
# mOTUs counts are reads on 10 marker genes (a few hundred per sample outside the human gut): rarefying them while
# MetaPhlAn stays unrarefied depressed mOTUs richness (2026-11-26). They become proportions (x 100, like MetaPhlAn),
# because Bray-Curtis on unrarefied counts would depend on depth.
ps_rare <- imap(ps_kept, function(db, database_name) {
  if (str_detect(database_name, "^MPA_|^SYLPH_.*_Tax$")) { # proportions already
    message(paste("Skipping rarefaction for:", DS, database_name))
    return(db)
  } else if (str_detect(database_name, "^MOTUS")) {
    message(paste("Skipping rarefaction for:", DS, database_name, "(counts to proportions)"))
    return(transform_sample_counts(db, \(x) 100 * x / sum(x)))
  } else {
    message(paste("Rarefying:", DS, database_name))
    # doRNG: the same result whatever the number of cores
    mgx.tools::rarefy_even_depth2(
      db, rngseed = 1234,
      verbose = TRUE, ncores = N_CORES) %>%
      return()
  }
})

write_rds(ps_rare, file.path(cache_dir, 'ps_rare.RDS'), compress = 'gz')
message('### ', DS, ': done')



# For DA project
# # Prevalence+Abundance filtering, currently hardcoded in filter_low_prevalence()
# ps_filt.ls <- lapply(ps_raw.ls, function(ds) {
#   lapply(ds, filter_low_prevalence, minPrev = 0.10, minAbund = 0)
# })
# write_rds(ps_filt.ls, "Out/_Rdata/ps_filt.ls.RDS", compress = 'bz2')
