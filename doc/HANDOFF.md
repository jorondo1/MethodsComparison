# Handoff

Read at the start of a session and keep it current. Open items: `doc/TODO.md`. Older logs: `git log -p -- doc/HANDOFF.md`.

## Current state (2026-11-26, Mac)

- **Scripts renamed** (two-digit stages; x0 = shared helpers of a stage). After `git pull` on the HPC, use the new names:
  - `0_config` → `00_config`, `0_run_all` → `01_run_all`, `0_proc_data` → `02_proc_data`, `1_diversity_metrics` → `03_diversity_metrics`;
  - `6.2_dataset_summary` → `11_dataset_summary`, `6.1_Identifiability` → `12_identifiability`, `10_benchmark_plot` → `13_benchmark_plot`;
  - 21/22 (comparisons) and 30/31/32 (tests) are unchanged.
- **mOTUs no longer rarefied** (`02_proc_data.R`): converted to proportions (× 100), like MetaPhlAn. Why: `doc/METHODS.md`, "Rarefaction".
  - The Mac reran `03_diversity_metrics.R` for all 12 datasets from the synced `ps_raw.ls` / `ps_rare.ls` (2026-11-12). The Mac's `Out/_Rdata/*.RDS` are rebuilt from that; the old ones are in `Out/_Rdata/pre_motus_unrarefied_2026-11-26/`.
  - The HPC's objects are now stale. The Mac rerun changed only mOTUs results, plus `Simpson`: the Mac's mgx.tools 0.1.2 returns Σp² instead of 1 − Σp². Check `packageVersion('mgx.tools')` on the HPC before the rerun (`TODO.md`).
- Methods changes for the manuscript: `doc/METHODS.md`. Open items: `doc/TODO.md`.
- The resource benchmark is finished (60 samples × 17 tools, sourmash 4.9.4); details are in the previous version of this file (`git log -p -- doc/HANDOFF.md`).

## Task for the next HPC session

1. `git pull` (branch `benchmark`). `scripts/02_proc_data.R` and `03_diversity_metrics.R` changed: PERMANOVA now uses `parallel = availableCores()`.
2. Rerun every dataset in `scripts/01_run_all.R`: set `rerun <- datasets`. This also covers the pending sourmash GTDB r220 fix for Oilfield, Grapevine and Horse (`TODO.md`).
   - Heavy: run it through `sbatch`, not on the login node.
   - Check one log for `Skipping rarefaction for: <DS> MOTUS4 (counts to proportions)`.
3. Then the Mac syncs (`scripts/utils/sync_from_hpc.sh`), which replaces its local rerun.

## Sync to the Mac

From the Mac repo root: `bash scripts/utils/sync_from_hpc.sh <user@host>` (`--dry-run` to preview; key from `$SSH_KEY`, default `~/.ssh/ronj`). It pulls `Out/classification_rates/*.tsv`, the `Out/_Rdata/*.RDS` the figures read, and `Out/benchmark/*.{tsv,pdf}`. `-u` keeps newer local files.

## Next steps on the Mac

- Regenerate all figures and tables (`11_`–`13_`, `21_`, `22_`, `31_`, `32_`) once the rerun is assembled; recompute the mOTUs numbers in the text (`TODO.md`).

## Decisions on record

- **Samples:** every post-QC sample enters the diversity comparisons; samples without metadata only drop out of the Wilcoxon tests and PERMANOVA. `scripts/src/dropped_samples.tsv` removes samples from everything (P19_Gut controls and mock, PD's 5 SP/SC runs, AD_Skin's 78 runs without metadata). 2,216 samples post-QC, 2,185 with metadata.
- **Rarefaction** (2026-11-16): at the minimum sample, per dataset × database; no depth floor; single seeded draw with replacement. A sensitivity analysis with an outlier rule (< 10 % of the table median) may come later.
- **mOTUs** (2026-11-26): not rarefied, analysed as proportions, like MetaPhlAn and sylph tax.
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
