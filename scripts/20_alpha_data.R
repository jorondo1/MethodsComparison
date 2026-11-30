# Shared data for the alpha-diversity comparisons: sourced by 21_compare_alpha_stats.R and 21_compare_alpha_plots.R.
pacman::p_load(magrittr, tidyverse)
source('scripts/00_config.R')

# How much does each sample's alpha diversity move from one method to the next?
# Methods come in triads (alpha_triads, 00_config.R), each drawn as a closed loop (A -> B -> C -> A) so that
# every pair is adjacent once. Within a triad, only samples profiled by all 3 databases are kept.
# Differences are compared on indices scaled within dataset x database (median/MAD).

axis_desc <- c(
  Richness = 'Richness',
  Shannon = 'Shannon entropy',
  Hill_2 = 'Inverse Simpson index',
  Tail = 'Tail statistic')

# One row per database: triad, position in the loop, labels
triads <- imap_dfr(alpha_triads, \(refs, type) 
                   imap_dfr(refs, \(dbs, ref)
                            tibble(
                              Type = type, 
                              Triad = ref, 
                              Database = names(dbs), 
                              Method = unname(dbs), pos = seq_along(dbs)))) 
triad_colours <- setNames(c('#2a78d6', '#eb6834', '#1baf7a'), unique(triads$Triad))

alpha_div <- read_rds('Out/_Rdata/alpha_div.RDS')[['plot_data']] %>%
  filter(
    Dataset %in% these_datasets, 
    Database %in% triads$Database, 
    Index %in% names(these_indices)) %>%
  group_by(Dataset, Database, Index) %>%
  # MAD is 0 when most samples share one value (Moss, sylph RefSeq: 64 % single-species): fall back to the SD
  mutate(z = (Index_value - median(Index_value)) / if_else(mad(Index_value) > 0, mad(Index_value), sd(Index_value)),
         pct = percent_rank(Index_value)) %>%
  ungroup()

# Samples profiled by all 3 databases of a triad
triad_dat <- alpha_div %>%
  inner_join(triads, by = 'Database') %>%
  group_by(Index, Triad, Dataset, Sample) %>% filter(n() == 3) %>%
  group_by(Index, Triad) %>% mutate(n = n_distinct(Dataset, Sample)) %>% ungroup()

# Loop segments 1 -> 2, 2 -> 3, 3 -> 1 (the last one ends on the repeated first axis, x = 4)
segments <- triad_dat %>%
  inner_join(
    triad_dat %>% 
      select(Index, Triad, Dataset, Sample, pos_b = pos, 
             Method_b = Method, value_b = Index_value, z_b = z),
    by = c('Index', 'Triad', 'Dataset', 'Sample'), relationship = 'many-to-many') %>%
  filter(pos_b == pos %% 3 + 1) %>%
  mutate(dz = abs(z_b - z),
         Strip = if_else(
           # two origins for the strip label
           Type == 'Taxonomic abundances',
           paste0(Type, ' (n = ', n, ')'),
           paste0(Triad, ' (n = ', n, ')')))

# Sensitivity subset: samples profiled by all 9 databases of the triads (per index). A dataset with a triad database
# left out by the coverage rule (02_proc_data.R) has no such sample.
all_9 <- alpha_div %>%
  group_by(Index, Dataset, Sample) %>% filter(n_distinct(Database) == nrow(triads)) %>%
  ungroup() %>% distinct(Index, Dataset, Sample)
