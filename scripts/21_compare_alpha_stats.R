# Alpha-diversity comparison, statistics (Tables S2, S3): Pitman-Morgan tests and rank-order consistency
# (Spearman rho, Kendall's W), each on all samples and on the samples profiled by all 9 databases (sensitivity).
# Writes Out/_Rdata/alpha_stats.RDS, read by 21_compare_alpha_plots.R (rank-consistency figure): run this first.
pacman::p_load(magrittr, tidyverse, kableExtra, PairedData, DescTools)
source('scripts/20_alpha_data.R')

#   $$\ $$\         $$$$$$$$\ $$$$$$\  $$$$$$\              $$\
#   $$ \$$ \        $$  _____|\_$$  _|$$  __$$\           $$$$ |
# $$$$$$$$$$\       $$ |        $$ |  $$ /  \__|          \_$$ |
# \_$$  $$   |      $$$$$\      $$ |  $$ |$$$$\             $$ |
# $$$$$$$$$$\       $$  __|     $$ |  $$ |\_$$ |            $$ |
# \_$$  $$  _|      $$ |        $$ |  $$ |  $$ |            $$ |
#   $$ |$$ |        $$ |      $$$$$$\ \$$$$$$  |$$\       $$$$$$\
#   \__|\__|        \__|      \______| \______/ \__|      \______|

# Pitman-Morgan tests -----------------------------------------------------
# Do two method pairs differ in the variance of their per-sample differences (scaled index)?
# Paired test on the samples common to both pairs; Holm across all indices and pairs of pairs.
# Sensitivity: only samples profiled by all 9 databases.

pair_diffs <- segments %>%
  transmute(Index, Dataset, Sample, diff = z - z_b,
            Pair = paste0(Triad, ': ', if_else(pos < pos_b, paste(Method, 'vs', Method_b), paste(Method_b, 'vs', Method))))

pitman_morgan <- function(diffs) {
  diffs %>%
    group_by(Index) %>%
    group_modify(\(d, k) {
      wide <- pivot_wider(d, id_cols = c(Dataset, Sample), names_from = Pair, values_from = diff)
      map_dfr(combn(unique(d$Pair), 2, simplify = FALSE), \(p) {
        sub <- wide %>% select(all_of(p)) %>% drop_na()
        tibble(pair_1 = p[1], pair_2 = p[2], n = nrow(sub),
               var_1 = var(sub[[1]]), var_2 = var(sub[[2]]),
               p = Var.test(sub[[1]], sub[[2]], paired = TRUE)$p.value)
      })
    }) %>%
    ungroup() %>%
    mutate(p_adj = p.adjust(p, method = 'holm'))
}


pitman <- bind_rows(
  `All samples` = pitman_morgan(pair_diffs),
  `Samples in all 9 databases` = pitman_morgan(semi_join(pair_diffs, all_9, by = c('Index', 'Dataset', 'Sample'))),
  .id = 'Samples') %>%
  mutate(Index = these_indices[Index])

# Table S2: the two sample sets side by side, rows grouped by index
fmt_p_adj <- function(p) if_else(p < 0.001, '< 0.001', sprintf('%.3f', p))
pitman_wide <- pitman %>%
  mutate(across(c(var_1, var_2), \(x) sprintf('%.3f', x)), p_adj = fmt_p_adj(p_adj),
         Samples = if_else(Samples == 'All samples', 'all', 'all9')) %>%
  select(Samples, Index, pair_1, pair_2, n, var_1, var_2, p_adj) %>%
  pivot_wider(names_from = Samples, values_from = c(n, var_1, var_2, p_adj), names_glue = '{Samples}_{.value}') %>%
  arrange(factor(Index, these_indices)) %>%
  select(Index, pair_1, pair_2, starts_with('all_'), starts_with('all9_'))

options(knitr.kable.NA = '')
pitman_wide %>%
  select(-Index) %>%
  kable(col.names = c('Pair 1', 'Pair 2', rep(c('n', 'var 1', 'var 2', 'p (Holm)'), 2)),
        caption = paste(
          'Table S2. Pitman-Morgan tests: do two method pairs differ in the variance of their per-sample differences in',
          'scaled alpha diversity? var 1, var 2: variances of the differences of pair 1 and pair 2; p: Holm-adjusted',
          '(per sample set). All samples: the samples profiled by both pairs; sensitivity analysis: the samples',
          'profiled by all 9 databases.')) %>%
  kable_styling(bootstrap_options = c('striped', 'hover', 'condensed', 'responsive')) %>%
  add_header_above(c(' ' = 2, 'All samples' = 4, 'Samples in all 9 databases' = 4)) %>%
  pack_rows(index = table(factor(pitman_wide$Index, unique(pitman_wide$Index)))) %>%
  save_kable('Out/Manuscript/Supp/Tables/TableS2.html')



# Rank-order consistency of samples within triads x datasets ----

# Per dataset (pooled datasets would be ranked apart easily), triad and index: do the 3 methods rank the samples alike?
# Ranks only, so a method that gives systematically higher diversity (database, sensitivity parameter) doesn't count.
# Figure: range of the 3 pairwise Spearman rho of a triad. Table: Kendall's W (one summary per triad;
# for 3 methods, W = (2 * mean pairwise rho + 1) / 3) and the rho range.
# Ties (Richness, near-single-species samples): midranks, + Kendall's tie correction for W (correct = TRUE).
# No p-values: every method profiles the same metagenomes, so "no agreement" is not a plausible null.
# Sensitivity: the same on the samples profiled by all 9 databases, so that every triad ranks the same samples.

rank_consistency_of <- function(dat) {
  dat %>%
    group_by(Index, Triad, Dataset) %>%
    group_modify(\(d, k) {
      ratings <- d %>%
        pivot_wider(id_cols = Sample, names_from = Database, values_from = Index_value) %>%
        select(-Sample)
      rho <- cor(ratings, method = 'spearman') # midranks for ties
      rho <- rho[lower.tri(rho)]
      tibble(n = nrow(ratings),
             W = DescTools::KendallW(ratings, correct = TRUE),
             rho_min = min(rho), rho_max = max(rho), rho_mean = mean(rho))
    }) %>%
    ungroup() %>%
    mutate(Index = factor(these_indices[Index], these_indices),
           Triad = factor(Triad, unique(triads$Triad)))
}

rank_consistency <- bind_rows(
  `All samples` = rank_consistency_of(triad_dat),
  `Samples in all 9 databases` = rank_consistency_of(semi_join(triad_dat, all_9, by = c('Index', 'Dataset', 'Sample'))),
  .id = 'Samples')

# Table S3: the two sample sets side by side, rows grouped by index
rank_wide <- rank_consistency %>%
  transmute(Samples = if_else(Samples == 'All samples', 'all', 'all9'), Index, Triad,
            order = match(Dataset, these_datasets), Dataset = dataset_names[Dataset], n,
            W = sprintf('%.3f', W), rho_min = sprintf('%.3f', rho_min), rho_max = sprintf('%.3f', rho_max)) %>%
  pivot_wider(names_from = Samples, values_from = c(n, W, rho_min, rho_max), names_glue = '{Samples}_{.value}') %>%
  arrange(Index, Triad, order) %>%
  select(Index, Triad, Dataset, starts_with('all_'), starts_with('all9_'))

rank_wide %>%
  select(-Index) %>%
  kable(col.names = c('Triad', 'Dataset', rep(c('n', 'W', 'rho min', 'rho max'), 2)),
        caption = paste(
          "Table S3. Rank-order consistency of samples within each triad of methods, per dataset and alpha-diversity",
          "index: Kendall's W (tie-corrected) and the range of the 3 pairwise Spearman correlations (rho). All samples:",
          "the samples profiled by the 3 methods of the triad; sensitivity analysis: the samples profiled by all 9",
          "databases.")) %>%
  kable_styling(bootstrap_options = c('striped', 'hover', 'condensed', 'responsive')) %>%
  add_header_above(c(' ' = 2, 'All samples' = 4, 'Samples in all 9 databases' = 4)) %>%
  pack_rows(index = table(factor(rank_wide$Index, unique(rank_wide$Index)))) %>%
  save_kable('Out/Manuscript/Supp/Tables/TableS3.html')

write_rds(list(pitman = pitman, rank_consistency = rank_consistency), 'Out/_Rdata/alpha_stats.RDS')
