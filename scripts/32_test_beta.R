library(pacman)
p_load(magrittr, mgx.tools, # devtools::install_github("jorondo1/mgx.tools")
       tidyverse, ggh4x, kableExtra)

source("scripts/00_config.R")
source("scripts/30_test_plots.R")
theme_set(theme_light())

#  $$$$$$$$\ $$$$$$\  $$$$$$\  $$\   $$\ $$$$$$$\  $$$$$$$$\       $$$$$$$\  
#  $$  _____|\_$$  _|$$  __$$\ $$ |  $$ |$$  __$$\ $$  _____|      $$  ____| 
#  $$ |        $$ |  $$ /  \__|$$ |  $$ |$$ |  $$ |$$ |            $$ |      
#  $$$$$\      $$ |  $$ |$$$$\ $$ |  $$ |$$$$$$$  |$$$$$\          $$$$$$$\  
#  $$  __|     $$ |  $$ |\_$$ |$$ |  $$ |$$  __$$< $$  __|         \_____$$\ 
#  $$ |        $$ |  $$ |  $$ |$$ |  $$ |$$ |  $$ |$$ |            $$\   $$ |
#  $$ |      $$$$$$\ \$$$$$$  |\$$$$$$  |$$ |  $$ |$$$$$$$$\       \$$$$$$  |
#  \__|      \______| \______/  \______/ \__|  \__|\________|       \______/ 
#
# PERMANOVA tests ###

permanova.ds <- read_rds('Out/_Rdata/permanova.ds.RDS')

# Plot --------------------------------------------------------------------

permanova.pdat <- method_rows_data(permanova.ds)

permanova.plot <- method_rows_plot(
  permanova.pdat,
  x = R2,
  x_lab = expression('PERMANOVA R'^2*' (Bray-Curtis)'),
  shade_from = 0) +
  scale_x_log10(
    breaks = c(0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2),
    labels = scales::label_number(drop0trailing = TRUE),
    expand = expansion(mult = 0.03)); permanova.plot

# Table S8: R2 [p] per dataset (rows) and method (columns), on all samples and, as a sensitivity analysis, on the samples
# kept in every table of the dataset (03_diversity_metrics.R; skipped until the HPC objects have them)
permanova_cells <- function(res) {
  # two lines per cell (R2, then p), so that the table fits a landscape page
  method_rows_data(res) %>% mutate(value = sprintf('%.3f<br><span style="color:#666">%s</span>', R2, fmt_p(p)))
}
common_file <- 'Out/_Rdata/permanova_common.ds.RDS'
permanova_common <- if (file.exists(common_file)) permanova_cells(read_rds(common_file)) else {
  message(common_file, ' not found (HPC rerun pending): Table S8 shows all samples only')
  NULL
}
db_order <- intersect(methods$Database, permanova.pdat$Database)
permanova_rows <- bind_rows(
  `All samples` = mutate(permanova_cells(permanova.ds), n_label = NA_character_),
  `Same samples in every table` = if (!is.null(permanova_common)) mutate(permanova_common, n_label = paste0(' (n = ', n, ')')),
  .id = 'Samples') %>%
  mutate(order = match(Dataset, these_datasets), Dataset = paste0(dataset_names[Dataset], coalesce(n_label, ''))) %>%
  select(Samples, order, Dataset, Database, value) %>%
  pivot_wider(names_from = Database, values_from = value) %>%
  arrange(Samples, order) %>%
  select(Samples, Dataset, any_of(db_order))

options(knitr.kable.NA = '')
permanova_rows %>%
  select(-Samples) %>%
  kable(format = 'html', escape = FALSE, col.names = c('Dataset', method_label(names(permanova_rows)[-(1:2)])),
        caption = paste(
          'Table S8. PERMANOVA (Bray-Curtis, 9,999 permutations) between the two groups of each dataset: R2 and p.',
          'All samples: every sample with a group in the table; same samples in every table (sensitivity analysis):',
          'the samples with a group kept in every table of the dataset.')) %>%
  kable_styling(bootstrap_options = c('striped', 'hover', 'condensed', 'responsive')) %>%
  pack_rows(index = table(factor(permanova_rows$Samples, unique(permanova_rows$Samples)))) %>%
  save_kable('Out/Manuscript/Supp/Tables/TableS8.html')

# Example: PCoA -----------------------------------------------------------

pcoa.ex <- read_rds('Out/_Rdata/pcoa_noVST.ls.RDS')[['RA_Gut']][c('KB45_GTDB', 'KB45')]

pcoa.strips <- method_label(names(pcoa.ex))

# % variance on PCo1, PCo2
pcoa.var <- map_chr(pcoa.ex, function(pcoa) {
  var <- pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0]) * 100
  sprintf('PCo1 %.0f%%, PCo2 %.0f%%', var[1], var[2])
})

pcoa.pdat <- imap_dfr(pcoa.ex, function(pcoa, db) {
  tibble(
    Database = db,
    PCo1 = pcoa$coordinates[, 1],
    PCo2 = pcoa$coordinates[, 2],
    Group = pcoa$metadata$Group)
}) %>%
  filter(!is.na(Group)) %>%
  mutate(
    Group = factor(Group, levels = c('N', 'RA'), labels = c('Control', 'RA')),
    Method = factor(pcoa.strips[Database], levels = pcoa.strips))

pcoa.labels <- permanova.ds %>%
  filter(Dataset == 'RA_Gut',
         Database %in% names(pcoa.ex)) %>%
  mutate(
    Method = factor(pcoa.strips[Database], levels = pcoa.strips),
    label = paste0('R² = ', round(R2, 3), ', ', fmt_p(p), '\n', pcoa.var[Database]))

pcoa.plot <- pcoa.pdat %>%
  ggplot(aes(x = PCo1, y = PCo2)) +
  stat_ellipse(
    aes(colour = Group),
    linewidth = line_width) +
  geom_point(
    aes(fill = Group),
    shape = 21,
    size = point_size,
    stroke = point_stroke,
    colour = 'grey20') +
  geom_text(
    data = pcoa.labels,
    aes(label = label),
    x = -Inf, y = Inf,
    hjust = -0.1, vjust = 1.2,
    size = ex_text_size,
    lineheight = 0.9) +
  facet_wrap(~ Method, ncol = 1, scales = 'free') +  # stacked: near-square ordinations
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +  # room for the label
  scale_fill_manual(values = ex_fills, name = 'RA status') +
  scale_colour_manual(values = ex_lines, name = 'RA status') +
  labs(x = 'Bray-Curtis PCoA') +
  ex_theme +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.x = element_text())

# Figure 5 ----------------------------------------------------------------

fig5 <- plot_grid(
  permanova.plot + tag_room,
  pcoa.plot + tag_room,
  ncol = 2,
  rel_widths = c(7, 2.3),
  labels = c('A.', 'B.'),
  label_size = 14,
  label_x = 0, hjust = 0); fig5

save_test_figure(fig5, 5)
