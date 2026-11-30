# Alpha-diversity comparison, figures: Fig 1 (Shannon), Figs S3-S5 (the other indices), S6-S9 (pair matrices of the
# databases) and S10 (rank consistency, from Out/_Rdata/alpha_stats.RDS: run 21_compare_alpha_stats.R first).
pacman::p_load(magrittr, tidyverse, patchwork, ggh4x, ggridges)
source('scripts/20_alpha_data.R')

#   $$\ $$\         $$$$$$$$\ $$$$$$\  $$$$$$\              $$\
#   $$ \$$ \        $$  _____|\_$$  _|$$  __$$\           $$$$ |
# $$$$$$$$$$\       $$ |        $$ |  $$ /  \__|          \_$$ |
# \_$$  $$   |      $$$$$\      $$ |  $$ |$$$$\             $$ |
# $$$$$$$$$$\       $$  __|     $$ |  $$ |\_$$ |            $$ |
# \_$$  $$  _|      $$ |        $$ |  $$ |  $$ |            $$ |
#   $$ |$$ |        $$ |      $$$$$$\ \$$$$$$  |$$\       $$$$$$\
#   \__|\__|        \__|      \______| \______/ \__|      \______|

# PANELS A-C : one closed loop per triad, one segment per sample and pair -------------
# Alpha = |difference in scaled index|; strongest changes drawn last (on top).
# ylim is shared by the 3 loops so their spreads compare directly; the single strip is the panel's title.
loop_plot <- function(dat, idx, ylim, y_title = TRUE) {
  methods <- dat %>% distinct(pos, Method) %>% arrange(pos) %>% pull(Method)
  dat %>%
    arrange(dz) %>%
    ggplot(aes(x = pos, xend = pos + 1, y = Index_value, yend = value_b, alpha = dz)) +
    geom_segment(linewidth = 0.15) +
    facet_wrap(~ Strip) +
    scale_x_continuous(breaks = 1:4, labels = c(methods, methods[1]), expand = expansion(add = 0.25)) +
    scale_y_continuous(limits = ylim) +
    scale_alpha_continuous(
      range = c(0.1, 0.7),
      limits = c(0, 3),
      # convex: opacity grows with the squared difference, so small changes stay faint and large ones stand out
      transform = scales::new_transform('square', \(x) x^2, sqrt, domain = c(0, Inf)),
      oob = scales::squish,
      breaks = 0:3) +
    labs(x = NULL, y = if (y_title) axis_desc[idx], alpha = 'Absolute difference in scaled index') +
    theme_light(base_size = 8) +
    theme(
      !!!strip_theme,
      panel.spacing = unit(0.4, 'lines'),
      panel.grid.major.x = element_line(colour = 'grey70', linewidth = 0.3),
      legend.title.position = 'top')
}

# PANEL D : largest pairwise difference per sample, by triad ------------
spread_plot <- function(dat) {
  spread <- dat %>%
    group_by(Triad, Dataset, Sample) %>%
    summarise(spread = max(dz), .groups = 'drop')
  
  x_max <- quantile(spread$spread, 0.995) # x axis cut at the 99th percentile (long tails, e.g. Inverse Simpson)
  
  spread %>%
    mutate(
      Host = if_else(Dataset %in% human_datasets, 'Human', 'Non-human'),
      Dataset = factor(Dataset, rev(these_datasets)),
      Strip = 'Within-triads disagreement') %>%
    ggplot(aes(x = spread, y = Dataset, fill = Triad)) +
    geom_density_ridges(
      #stat = 'binline', 
      # binwidth = x_max / 30, 
      #  boundary = 0, 
      scale = 1, alpha = 0.5,
      linewidth = 0.1
      # draw_baseline = FALSE
    ) +
    facet_grid(Host ~ Strip, scales = 'free_y', space = 'free_y') +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_discrete(labels = dataset_names, expand = expansion(add = c(0.1, 0.9))) +
    scale_fill_manual(values = triad_colours, guide = guide_legend(order = 3)) +
    coord_cartesian(xlim = c(0, x_max)) +
    labs(x = 'Largest absolute difference in scaled index among triads', y = NULL, fill = NULL) +
    theme_light(base_size = 8) +
    theme(!!!strip_theme, panel.spacing = unit(0.4, 'lines'))
}

alpha_figs <- imap(these_indices, function(label, idx) {
  dat <- filter(segments, Index == idx)
  ylim <- range(dat$Index_value, dat$value_b)
  loop <- \(triad, ...) loop_plot(filter(dat, Triad == triad), idx, ylim, ...)
  triad_names <- unique(triads$Triad) # A, B: sequence-abundance triads; C: taxonomic-abundance triad
  
  # 2 x 2 grid, so A sits over C and B over D. Legends not collected: each is centred under its own column
  # (difference scale under C, triads under D).
  # guides(), not theme(legend.position): the closing & theme() would override the latter
  loop(triad_names[1]) + guides(alpha = 'none') +
    loop(triad_names[2], y_title = FALSE) + guides(alpha = 'none') +
    loop(triad_names[3]) +
    spread_plot(dat) +
    plot_layout(ncol = 2) +
    plot_annotation(tag_levels = 'A') &
    theme(legend.position = 'bottom', legend.margin = margin(0, 0, 0, 0))
})

alpha_figs$Shannon
# Figure 1 : Shannon
save_main_figure(alpha_figs$Shannon, 1, width = 190, height = 200)

# Figures S3-S5 : the same for the other indices
supp_alpha_figs <- c(Richness = 'FigureS3', Hill_2 = 'FigureS4', Tail = 'FigureS5')
iwalk(supp_alpha_figs, \(fig, idx)
      ggsave(paste0('Out/Manuscript/Supp/Figures/', fig, '.pdf'), alpha_figs[[idx]], width = 190, height = 200, units = 'mm'))

# Figures S6-S9 : pair matrix of the databases ----------------------------
# Lower: within-dataset percentiles, one point per sample (diagonal = same rank with both databases).
# Upper: Spearman rho per dataset (bar = median). Samples profiled by both databases of each pair.
db_labels <- method_label(triads$Database)

pair_matrix <- function(idx) {
  dat <- alpha_div %>% filter(Index == idx) %>% select(Dataset, Sample, Database, pct)
  pairs <- combn(triads$Database, 2, simplify = FALSE) %>%
    map_dfr(\(p) inner_join(filter(dat, Database == p[1]) %>% select(Dataset, Sample, x = pct),
                            filter(dat, Database == p[2]) %>% select(Dataset, Sample, y = pct),
                            by = c('Dataset', 'Sample')) %>%
              mutate(db_1 = factor(db_labels[p[1]], db_labels), db_2 = factor(db_labels[p[2]], db_labels)))
  rho <- pairs %>%
    group_by(db_1, db_2, Dataset) %>%
    summarise(rho = cor(x, y, method = 'spearman'), .groups = 'drop') %>%
    rename(db_1 = db_2, db_2 = db_1)   # rho goes above the diagonal
  ggplot() +
    geom_point(data = pairs, aes(x, y), size = 0.1, alpha = 0.2, colour = 'grey20') +
    geom_abline(data = distinct(pairs, db_1, db_2), aes(slope = 1, intercept = 0), colour = '#eb6834', linewidth = 0.3) +
    stat_summary(data = rho, aes(0.5, rho), fun = median, geom = 'crossbar', width = 0.9, linewidth = 0.25) +
    geom_point(data = rho, aes(0.5 + (as.numeric(factor(Dataset, these_datasets)) - 6.5) / 16, rho, colour = Dataset),
               size = 1.1) +
    facet_grid(db_2 ~ db_1, switch = 'y', drop = FALSE) +
    scale_colour_manual(values = dataset_colours, breaks = these_datasets, labels = dataset_names) +
    scale_x_continuous(breaks = NULL) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(0, 1), ylim = c(min(0, rho$rho), 1)) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2.5))) +
    labs(x = NULL, y = NULL, colour = NULL,
         subtitle = paste0(these_indices[idx], '. Lower: percentile within dataset (diagonal = same rank). ',
                           'Upper: Spearman rho per dataset (bar = median).')) +
    theme_light(base_size = 7) +
    theme(!!!strip_theme, panel.spacing = unit(0.2, 'lines'), legend.position = 'bottom')
}

# Figures S6-S9
pair_matrix_figs <- c(Richness = 'FigureS6', Shannon = 'FigureS7', Hill_2 = 'FigureS8', Tail = 'FigureS9')
iwalk(pair_matrix_figs, \(fig, idx)
      ggsave(paste0('Out/Manuscript/Supp/Figures/', fig, '.pdf'), pair_matrix(idx), width = 250, height = 255, units = 'mm'))

# Figure S10 : rank-order consistency (21_compare_alpha_stats.R), all samples --------------
stats_file <- 'Out/_Rdata/alpha_stats.RDS'
if (!file.exists(stats_file) || file.mtime(stats_file) < file.mtime('Out/_Rdata/alpha_div.RDS'))
  stop(stats_file, ' missing or older than alpha_div.RDS: run scripts/21_compare_alpha_stats.R first')
rank_consistency <- read_rds(stats_file)$rank_consistency %>% filter(Samples == 'All samples')

# Datasets sorted by median rho within host group (least consistent at the bottom),
# one bar per index spanning its 3 pairwise rho
rank_dat <- rank_consistency %>%
  mutate(Host = if_else(Dataset %in% human_datasets, 'Human', 'Non-human'),
         Dataset = fct_reorder(Dataset, rho_mean, median)) %>%
  # every other dataset row shaded, counted within host group
  mutate(shade = dense_rank(Dataset) %% 2 == 0, .by = Host)

rank_plot <- rank_dat %>%
  ggplot(aes(y = Dataset, xmin = rho_min, xmax = rho_max, colour = Triad)) +
  # Row shading. A tile for every row (unshaded = transparent): a layer drawn first with only some datasets would
  # set the y order. x = rho_min only so the tile trains the free x scale on real data; width = Inf spans the panel.
  geom_tile(aes(x = rho_min, fill = shade), width = Inf, height = 1, colour = NA, show.legend = FALSE) +
  geom_errorbar(width = 0.6, linewidth = 0.4, orientation = 'y',
                position = position_dodge(width = 0.75, orientation = 'y', reverse = TRUE)) + # first triad on top
  facet_grid(Host ~ Index, scales = 'free', space = 'free_y') +
  scale_y_discrete(labels = dataset_names, expand = c(0, 0.5)) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  scale_colour_manual(values = triad_colours) +
  scale_fill_manual(values = c(`TRUE` = 'grey98', `FALSE` = NA)) +
  labs(x = "Within-triad range of pairwise Spearman's rho", y = NULL, colour = NULL) +
  theme_light() +
  theme(
    !!!strip_theme,
    panel.spacing.y = unit(0.2, 'lines'),
    panel.spacing.x = unit(0.2, 'lines'), # free x: room for the edge labels of neighbouring panels
    panel.grid.major.y = element_blank(),
    legend.position = 'bottom'); rank_plot

ggsave('Out/Manuscript/Supp/Figures/FigureS10.pdf', rank_plot, width = 240, height = 160, units = 'mm')
