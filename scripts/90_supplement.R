# Compiles the supplementary figures and tables into one PDF each (run last, after every figure and table script):
#   Out/Manuscript/SupplementaryFigures.pdf  Supp/Figures/FigureS<n>.pdf, one per page with its title (LaTeX, tinytex)
#   Out/Manuscript/SupplementaryTables.pdf   Supp/Tables/TableS<n>.html printed by headless Chrome (chromote), then
#                                            combined (qpdf). Titles come from each table's kable caption.
# Wide tables are printed in landscape and scaled down to the page width.
pacman::p_load(tidyverse, tinytex, chromote, qpdf, jsonlite)

out_dir <- 'Out/Manuscript'
supp_dir <- file.path(out_dir, 'Supp')

# Short titles, in figure order (the full legends go in the manuscript)
fig_titles <- c(
  FigureS1 = 'Samples with a non-empty profile, per dataset and method',
  FigureS2 = 'Classification rates (identifiability) per dataset and method',
  FigureS3 = 'Alpha-diversity differences between methods: Richness',
  FigureS4 = 'Alpha-diversity differences between methods: Inverse Simpson',
  FigureS5 = 'Alpha-diversity differences between methods: Tail statistic',
  FigureS6 = 'Pairwise agreement between methods: Richness',
  FigureS7 = 'Pairwise agreement between methods: Shannon',
  FigureS8 = 'Pairwise agreement between methods: Inverse Simpson',
  FigureS9 = 'Pairwise agreement between methods: Tail statistic',
  FigureS10 = 'Rank-order consistency of samples within triads of methods',
  FigureS11 = 'Group differences in alpha diversity (Wilcoxon): Richness',
  FigureS12 = 'Group differences in alpha diversity (Wilcoxon): Inverse Simpson',
  FigureS13 = 'Group differences in alpha diversity (Wilcoxon): Tail statistic')
tables <- paste0('TableS', 1:9)

# Missing or stale inputs: warn, and compile what exists
check_inputs <- function(files) {
  missing <- files[!file.exists(files)]
  if (length(missing) > 0) warning('Missing, left out: ', paste(basename(missing), collapse = ', '), call. = FALSE)
  present <- files[file.exists(files)]
  # the objects assembled on the HPC (scripts/01_run_all.R), not the Mac's own (alpha_stats.RDS)
  hpc_objects <- file.path('Out/_Rdata', c('alpha_div.RDS', 'pcoa_noVST.ls.RDS', 'procrustes.RDS', 'permanova.ds.RDS', 'coverage.tsv'))
  newest_data <- max(file.mtime(hpc_objects[file.exists(hpc_objects)]))
  stale <- present[file.mtime(present) < newest_data]
  if (length(stale) > 0) warning('Older than the HPC objects in Out/_Rdata (rerun their script?): ',
                                 paste(basename(stale), collapse = ', '), call. = FALSE)
  present
}


# Figures -----------------------------------------------------------------------------------------------------
fig_files <- check_inputs(file.path(supp_dir, 'Figures', paste0(names(fig_titles), '.pdf')))
fig_names <- tools::file_path_sans_ext(basename(fig_files))

pages <- map_chr(fig_names, \(f) paste0(
  '\\clearpage\n\\section*{', str_replace(f, '^FigureS', 'Figure S'), '. ', fig_titles[[f]], '}\n',
  '\\begin{center}\n\\includegraphics[width=\\textwidth,height=0.88\\textheight,keepaspectratio]{Supp/Figures/', f, '.pdf}\n',
  '\\end{center}\n'))
tex <- c(
  '\\documentclass[11pt]{article}',
  '\\usepackage[letterpaper,margin=1.5cm]{geometry}',
  '\\usepackage{graphicx}',
  '\\usepackage[T1]{fontenc}',
  '\\usepackage{helvet}',
  '\\renewcommand{\\familydefault}{\\sfdefault}',
  '\\setlength{\\parindent}{0pt}',
  '\\begin{document}',
  '\\section*{Supplementary figures}',
  paste0('\\noindent ', str_replace(fig_names, '^FigureS', 'Figure S'), '. ', fig_titles[fig_names], '\\\\'),
  pages,
  '\\end{document}')

# compiled from Out/Manuscript, so that the figure paths are relative to it
withr::with_dir(out_dir, {
  writeLines(tex, 'SupplementaryFigures.tex')
  tinytex::pdflatex('SupplementaryFigures.tex')
  file.remove('SupplementaryFigures.tex')
})
message('Written: ', file.path(out_dir, 'SupplementaryFigures.pdf'), ' (', length(fig_files), ' figures)')


# Tables ------------------------------------------------------------------------------------------------------
table_files <- check_inputs(file.path(supp_dir, 'Tables', paste0(tables, '.html')))

# Letter paper, 0.4 in margins: printable width in CSS pixels (96 per inch)
margin_in <- 0.4
printable_px <- c(portrait = (8.5 - 2 * margin_in) * 96, landscape = (11 - 2 * margin_in) * 96)

# Any Chromium-based browser works: Chrome if chromote finds it, else Brave (the Mac's)
if (Sys.getenv('CHROMOTE_CHROME') == '' && is.null(suppressMessages(chromote::find_chrome()))) {
  brave <- '/Applications/Brave Browser.app/Contents/MacOS/Brave Browser'
  if (file.exists(brave)) Sys.setenv(CHROMOTE_CHROME = brave) else stop('No Chromium-based browser: set CHROMOTE_CHROME')
}
chrome <- ChromoteSession$new()
print_table <- function(html, pdf) {
  loaded <- chrome$Page$loadEventFired(wait_ = FALSE)
  chrome$Page$navigate(paste0('file://', normalizePath(html)), wait_ = FALSE)
  chrome$wait_for(loaded)
  # natural table width: bootstrap stretches tables to the page (full_width), which would hide how wide they are.
  # Body cells don't wrap (a value and its p stay on one line); headers still can.
  width <- chrome$Runtime$evaluate(paste(
    "document.querySelectorAll('table').forEach(t => t.style.setProperty('width', 'auto', 'important'));",
    "document.querySelectorAll('td').forEach(td => td.style.setProperty('white-space', 'nowrap', 'important'));",
    "Math.max(...Array.from(document.querySelectorAll('table')).map(t => t.scrollWidth))"))$result$value
  orientation <- if (width <= printable_px[['portrait']]) 'portrait' else 'landscape'
  scale <- min(1, printable_px[[orientation]] / width)
  res <- chrome$Page$printToPDF(landscape = orientation == 'landscape', printBackground = TRUE, scale = max(scale, 0.1),
                                paperWidth = 8.5, paperHeight = 11, marginTop = margin_in, marginBottom = margin_in,
                                marginLeft = margin_in, marginRight = margin_in)
  writeBin(base64_dec(res$data), pdf)
  message(sprintf('  %s: %s, scale %.2f', basename(html), orientation, scale))
}

table_pdfs <- file.path(tempdir(), str_replace(basename(table_files), '\\.html$', '.pdf'))
walk2(table_files, table_pdfs, print_table)
chrome$close()

pdf_combine(table_pdfs, output = file.path(out_dir, 'SupplementaryTables.pdf'))
message('Written: ', file.path(out_dir, 'SupplementaryTables.pdf'), ' (', length(table_files), ' tables)')
