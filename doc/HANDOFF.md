# Handoff

Read at the start of a session and keep it current. Open items: `doc/TODO.md`. Older logs: `git log -p -- doc/HANDOFF.md`.

## Current state (2026-11-30, Mac)

- **Ready for a full HPC rerun.** All the changes below are in the scripts; none of the HPC or Mac objects include the last three.
  - mOTUs not rarefied: proportions (× 100), like MetaPhlAn (`scripts/02_proc_data.R`, 2026-11-26).
  - **Inclusion rules** (`02_proc_data.R`, between `ps_raw` and `ps_rare`; `ps_raw` stays unfiltered). Parsing no longer filters anything: `assemble_phyloseq()`'s hidden 100-count floor is off (`parse_merged.R`).
    1. profile ≥ 100 mOTUs inserts / ≥ 1,000 counts for Kraken, sourmash and sylph Seq (sylph Tax follows Seq; MetaPhlAn has no counts, so no minimum);
    2. a table needs ≥ 50 % of the dataset's samples.
    - No sequencing-depth rule: considered and dropped (`METHODS.md` §2).
    - Writes `cache/<DS>/exclusions.tsv` and `coverage.tsv`, assembled into `Out/_Rdata/sample_exclusions.tsv` and `coverage.tsv`.
  - **Common-sample tests** (`03_diversity_metrics.R`): Wilcoxon and PERMANOVA also run on the samples kept in every table of a dataset (`alpha_wilcox_common.RDS`, `permanova_common.RDS`; assembled into `alpha_div$wilcox_tests_common` and `Out/_Rdata/permanova_common.ds.RDS`). PERMANOVA tables now have an `n` column.
  - sourmash GTDB r220 name for Oilfield, Grapevine and Horse (`dataset_fixes()`).
- Mac checks:
  - dry run of the rules on Moss, Bee, AD_Skin and Maple: the exclusions are as expected (`doc/METHODS.md` §2, "Inclusion rules");
  - the refactored tests reproduce the current Wilcoxon and PERMANOVA results exactly (P19_Gut, Bee).
- `21_compare_alpha` split into `20_alpha_data.R`, `21_compare_alpha_stats.R` (run first) and `21_compare_alpha_plots.R` (Mac only).
- Output reorganisation (Mac, figure scripts + `90_supplement.R`): see `TODO.md`.

## HPC session 2026-11-30

- Repo already matched `origin/benchmark` (fe3894261).
- mgx.tools is 0.1.0 on the HPC. `03_diversity_metrics.R` now computes Simpson as `1 - 1/Hill_2` (Gini-Simpson), so it no longer depends on the mgx.tools version (checked: identical to `1 - 1/Hill_2` in all 12 datasets). Changes staged, not committed; `rerun` reset to `character(0)`.
- Full rerun: job 410220 on bio (cv3401), done in 1 h, but **Maple was skipped**: its merged mOTUs 3/4 tables had never been built (88 profiles from 2026-11-07 present). Merged them (`merge_tables.sh --tools motus Maple`), set `rerun <- c('Maple')`, resubmitted: job 410233 (`logs/run_all_20261130b-410233.log`), done; all 12 datasets assembled. **Ready for the Mac sync (step 7).** Maple: mOTUs 3 54/88, mOTUs 4 58/88, KB90 59/88 (−29, as expected), sylph RefSeq 58/88; no Maple table left out; common samples 45.
- Results of 410220 (11 datasets) match the `METHODS.md` expected list. Tables left out: Moss mOTUs 3/4; Bee mOTUs 3/4, KB90, KB90_GTDB; Horse sourmash RefSeq (99/744), sylph RefSeq Seq/Tax (140/744), KB90 (71/744). Horse mOTUs 3 587/744, mOTUs 4 682/744. Common-sample n: P19_Saliva 26, P19_Gut 21, Moss 85, NAFLD 31, AD_Skin 60, RA_Gut 168, Bee 34, PD 719, Oilfield 81, Grapevine 78, Horse 584.
- **Moss MetaPhlAn 2022/2023 and KB90 restored** (3rd run, job 410255, `logs/run_all_20261130c-410255.log`, done). `dataset_fixes()` (`parse_merged.R`) had dropped them since 2024-10, a leftover from before their profiles were complete; this caused the Moss gaps in Figures 4–5 and Tables S4–S8. Now: MPA_db2022 and MPA_db2023 140/140 kept; KB90 64/140 (45.7 %), **left out by the coverage rule**. Moss common samples stay 85. Tables left out are now Moss mOTUs 3/4 and KB90, plus the Bee and Horse tables below.
- Horse sylph RefSeq 140/744: all 744 samples were profiled. 597 profiles are header-only (0 % of reads detected), and 7 of the other 147 are under 1,000 counts. sylph GTDB rs220 detects ≥ 5 % of reads in all 744. This is a gap in reference coverage; no runs failed.
- CPUs: bio (cv3401) is an AMD EPYC 7643 (Zen 3), faster per core than c-3t (cp0359, Xeon E7-8870 v3, Haswell). The benchmark stays on cp0359.

## Task for the next HPC session

1. `git pull` (branch `benchmark`), after the user commits and pushes.
2. **No profiling job is needed.** AD_Skin SRR20002432 (48k read pairs) has no sylph or MetaPhlAn sample in the tables, but both tools ran: sylph detected 0 % of reads, and MetaPhlAn found only *Candida albicans* (removed with the eukaryotes). Rerunning them would give the same empty profiles.
3. Check `packageVersion('mgx.tools')` (Mac: 0.1.2, whose Simpson is Σp²; `TODO.md`).
4. `rerun <- datasets` is set in `scripts/01_run_all.R`. Run it with `sbatch` (heavy; `module load StdEnv/2023 r/4.4.0`). PERMANOVA now runs twice per table.
5. Check the logs:
   - `logs/run_all_<DS>_02_proc_data.log`: `Inclusion rules:` lines (samples kept per table, `TABLE LEFT OUT`) and `Skipping rarefaction for: <DS> MOTUS4 (counts to proportions)`;
   - `logs/run_all_<DS>_03_diversity_metrics.log`: `Common samples (...)`.
6. Report back the tables left out (`Out/_Rdata/coverage.tsv`, `kept == FALSE`), the Horse rows, and the common-sample n per dataset.
7. Then the Mac syncs (`scripts/utils/sync_from_hpc.sh`) and regenerates the figures and the supplement.

## Sync to the Mac

From the Mac repo root: `bash scripts/utils/sync_from_hpc.sh <user@host>` (`--dry-run` to preview; key from `$SSH_KEY`, default `~/.ssh/ronj`). It pulls `Out/classification_rates/*.tsv`, the `Out/_Rdata/*.RDS` the figures read, and `Out/benchmark/*.{tsv,pdf}`. `-u` keeps newer local files.

## Next steps on the Mac

- After the sync, run in order: `11_dataset_summary`, `12_identifiability`, `13_benchmark_plot`, `21_compare_alpha_stats`, `21_compare_alpha_plots`, `22_compare_beta`, `31_test_alpha`, `32_test_beta`, then `90_supplement` (compiles the supplement; Chrome, or Brave on this Mac, prints the HTML tables).
- Outputs (2026-11-30): `Out/Manuscript/Figures/Figure1–6.pdf`, `Submission/Fig1–6.tif` (PLOS: 190 mm wide, 300 dpi, LZW), `Tables/Table1.html`, `Supp/Figures/FigureS1–S13.pdf`, `Supp/Tables/TableS1–S9.html`, `SupplementaryFigures.pdf`, `SupplementaryTables.pdf`. Old outputs: `Out/Manuscript/archive_2026-11-30/`.
- Recompute the mOTUs numbers in the text (`TODO.md`).

## Decisions on record

- **Samples:** every post-QC sample enters the diversity comparisons; samples without metadata only drop out of the Wilcoxon tests and PERMANOVA. `scripts/src/dropped_samples.tsv` removes samples from everything (P19_Gut controls and mock, PD's 5 SP/SC runs, AD_Skin's 78 runs without metadata). 2,216 samples post-QC, 2,185 with metadata.
- **Rarefaction** (2026-11-16): at the minimum sample, per dataset × database, after the inclusion rules (so ≥ 1,000); single seeded draw with replacement. A sensitivity analysis with an outlier rule (< 10 % of the table median) may come later.
- **mOTUs** (2026-11-26): not rarefied, analysed as proportions, like MetaPhlAn and sylph tax.
- **Inclusion rules** (2026-11-30): profile ≥ 100 mOTUs inserts / ≥ 1,000 counts (Kraken, sourmash, sylph Seq); table coverage ≥ 50 % (provisional; revisit if reviewers ask); common-sample sensitivity tests. No depth rule.
- **Benchmark:** every job on cp0359 (c-3t), so the hardware is identical. Cost model: Gamma GLM, identity link (variance grows with the mean; `a` = overhead per sample). Kraken's index copy (< 0.15 CPU-h per dataset) is left out.
- **Planned:** a supplementary sample table (per sample: post-QC reads, group, why it was dropped, presence per database after rarefaction).

## HPC cleanup (the user's call)

- Stale: `Out/_Rdata/{ps_filt,ps_radEmu,ps_taxranks,ps_rare_taxranks}` (2025), `data/Grapevine/_partial_*`, `data/Mosquito/`.
- Jobs 405784_27–30 are stuck COMPLETING on cp0419; only admins can clear them.
- `Out/benchmark/`: outputs of the old plot script (`benchmark_cost.pdf`, `cost_projection.tsv`, `benchmark_fit.pdf`, `benchmark_ridges.pdf`, `benchmark_scaling.pdf`, `summary.tsv`), on both machines.

## Rules

- No commits or pushes unless asked. Never `git reset --hard` or `git clean`. Sync clones with fetch + mixed reset.
- Don't rerun profilers unless asked (the benchmark reruns above are asked). Never delete per-sample profiler outputs.
- Never replace a script that running jobs read (NFS: they stop silently with exit 0).
- HPC interactive node: at most 2 cores unless the user grants more. Heavy work goes through sbatch.
- Out of scope: GTDB 214, GenBank, full GTDB rs220, Olive.
