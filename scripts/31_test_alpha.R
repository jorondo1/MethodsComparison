library(pacman)
p_load(magrittr, mgx.tools, # devtools::install_github("jorondo1/mgx.tools")
       tidyverse, ggh4x, ggpubr, kableExtra,
       rstatix)

source("scripts/00_config.R")
source("scripts/30_test_plots.R")
theme_set(theme_light())
#
# $$$$$$$$\ $$$$$$\  $$$$$$\  $$\   $$\ $$$$$$$\  $$$$$$$$\       $$\   $$\
# $$  _____|\_$$  _|$$  __$$\ $$ |  $$ |$$  __$$\ $$  _____|      $$ |  $$ |
# $$ |        $$ |  $$ /  \__|$$ |  $$ |$$ |  $$ |$$ |            $$ |  $$ |
# $$$$$\      $$ |  $$ |$$$$\ $$ |  $$ |$$$$$$$  |$$$$$\          $$$$$$$$ |
# $$  __|     $$ |  $$ |\_$$ |$$ |  $$ |$$  __$$< $$  __|         \_____$$ |
# $$ |        $$ |  $$ |  $$ |$$ |  $$ |$$ |  $$ |$$ |                  $$ |
# $$ |      $$$$$$\ \$$$$$$  |\$$$$$$  |$$ |  $$ |$$$$$$$$\             $$ |
# \__|      \______| \______/  \______/ \__|  \__|\________|            \__|
#
# Alpha diversity tests ###

alpha_div <- read_rds('Out/_Rdata/alpha_div.RDS')

# Effect sizes ------------------------------------------------------------

# Rank-biserial correlation from the Mann-Whitney U (rstatix `statistic` = W of group A):
# 2U / (n1 n2) - 1 = P(A > B) - P(B > A)
wilcox.pdat <- alpha_div[['wilcox_tests']] %>%
  filter(Index %in% names(these_indices)) %>%
  mutate(rank_biserial = 2 * statistic / (n1 * n2) - 1) %>%
  method_rows_data() %>%
  split(.$Index)

# Plots -------------------------------------------------------------------

wilcox.plots <- imap(wilcox.pdat, function(df, idx) {
  method_rows_plot(
    df,
    x = rank_biserial,
    x_lab = paste0('Rank-biserial correlation (', these_indices[[idx]], ')'),
    zero_line = TRUE) +
    scale_x_continuous(
      breaks = scales::breaks_width(0.25),
      expand = expansion(add = 0.02))
}); wilcox.plots$Shannon

# Figures S11-S13 (Shannon is Fig 4A)
supp_wilcox_figs <- c(Richness = 'FigureS11', Hill_2 = 'FigureS12', Tail = 'FigureS13')
iwalk(supp_wilcox_figs, function(fig, idx) {
  plot <- wilcox.plots[[idx]]
  ggsave(paste0('Out/Manuscript/Supp/Figures/', fig, '.pdf'),
         plot = plot,
         bg = 'white',
         width = 2000, height = 2000,
         units = 'px', dpi = 280)
})

# Tables ------------------------------------------------------------------

# Tables S4-S7: rank-biserial correlation [p] per dataset (rows) and method (columns), on all samples and, as a
# sensitivity analysis, on the samples kept in every table of the dataset (03_diversity_metrics.R; skipped until the
# HPC objects have them)
wilcox_cells <- function(tests) {
  tests %>%
    filter(Index %in% names(these_indices)) %>%
    mutate(rank_biserial = 2 * statistic / (n1 * n2) - 1) %>%
    method_rows_data() %>%
    # two lines per cell (effect size, then p), so that the table fits a landscape page
    mutate(value = sprintf('%.2f<br><span style="color:#666">%s</span>', rank_biserial, fmt_p(p)))
}
wilcox_all <- wilcox_cells(alpha_div[['wilcox_tests']])
wilcox_common <- if (!is.null(alpha_div[['wilcox_tests_common']])) wilcox_cells(alpha_div[['wilcox_tests_common']]) else {
  message('No common-sample Wilcoxon tests in alpha_div.RDS (HPC rerun pending): Tables S4-S7 show all samples only')
  NULL
}
db_order <- intersect(methods$Database, wilcox_all$Database)

wilcox_tables <- c(Richness = 'TableS4', Shannon = 'TableS5', Hill_2 = 'TableS6', Tail = 'TableS7')
options(knitr.kable.NA = '')
iwalk(wilcox_tables, function(tab, idx) {
  rows <- bind_rows(
    `All samples` = filter(wilcox_all, Index == idx) %>% mutate(n_label = NA_character_),
    `Same samples in every table` = if (!is.null(wilcox_common)) {
      filter(wilcox_common, Index == idx) %>% mutate(n_label = paste0(' (n = ', n1 + n2, ')'))
    },
    .id = 'Samples') %>%
    mutate(order = match(Dataset, these_datasets), Dataset = paste0(dataset_names[Dataset], coalesce(n_label, ''))) %>%
    select(Samples, order, Dataset, Database, value) %>%
    pivot_wider(names_from = Database, values_from = value) %>%
    arrange(Samples, order) %>%
    select(Samples, Dataset, any_of(db_order))
  rows %>%
    select(-Samples) %>%
    kable(format = 'html', escape = FALSE, col.names = c('Dataset', method_label(names(rows)[-(1:2)])),
          caption = paste0(
            str_replace(tab, 'S', ' S'), '. Wilcoxon rank-sum tests of ', these_indices[[idx]], ' between the two groups of ',
            'each dataset: rank-biserial correlation and p. All samples: every sample with a group in the table; ',
            'same samples in every table (sensitivity analysis): the samples with a group kept in every table of the dataset.')) %>%
    kable_styling(bootstrap_options = c("striped", "hover", "condensed", "responsive")) %>%
    pack_rows(index = table(factor(rows$Samples, unique(rows$Samples)))) %>%
    save_kable(paste0('Out/Manuscript/Supp/Tables/', tab, '.html'))
})

# Example: violin plots ---------------------------------------------------

violin.pdat <- alpha_div[['plot_data']] %>%
  filter(Dataset == 'P19_Gut',
         Database %in% c('KB45', 'MPA_db2025'),
         Index == 'Shannon') %>%
  mutate(
    Group = factor(Grouping_var, labels = c('No', 'Yes')),  # A/B = diarr FALSE/TRUE
    # hardcoded with a line break: method_label() is too wide for the narrow strips
    Method = recode(Database, KB45 = 'Kraken-Bracken\n0.45 (RefSeq)', MPA_db2025 = 'MetaPhlAn\n2025'),
    Index = 'Shannon index')

violin.test <- violin.pdat %>%
  group_by(Index, Method) %>%
  wilcox_test(Index_value ~ Group) %>%
  add_xy_position(x = 'Group') %>%
  mutate(p_label = fmt_p(p))

violin.plot <- violin.pdat %>%
  ggplot(aes(x = Group, y = Index_value)) +
  geom_violin(
    aes(fill = Group),
    quantiles = 0.5,
    quantile.linetype = 1,
    linewidth = line_width) +
  geom_jitter(
    width = 0.15,
    size = point_size / 2,
    colour = 'grey20') +
  stat_pvalue_manual(
    violin.test,
    label = 'p_label',
    size = ex_text_size,
    bracket.size = line_width,
    tip.length = 0.02) +
  facet_wrap(~ Method) +
  scale_fill_manual(values = ex_fills, name = 'Diarrhea') +
  ex_theme

# Figure 4 ----------------------------------------------------------------

fig4 <- plot_grid(
  wilcox.plots$Shannon + tag_room,
  violin.plot + tag_room,
  ncol = 2,
  rel_widths = c(7, 2.3),
  labels = c('A.', 'B.'),
  label_size = 14,
  label_x = 0, hjust = 0); fig4

save_test_figure(fig4, 4)
