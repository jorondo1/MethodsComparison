# MethodsComparison TODO (untracked: doc/ is in .gitignore)

Started 2026-11-03; cleaned up 2026-11-26. Methods text to update: `doc/METHODS.md`. Finished items: `git log -p -- doc/TODO.md` (doc/ is force-added).

## Results to regenerate (HPC)

- [ ] **Full rerun, 2026-11-30 (`rerun <- datasets` is set in `01_run_all.R`).** It covers mOTUs unrarefied, the inclusion rules, the common-sample tests, and sourmash rs220 for Oilfield, Grapevine and Horse. Then the Mac syncs (`sync_from_hpc.sh` pulls `coverage.tsv`, `sample_exclusions.tsv` and `permanova_common.ds.RDS`).
- [ ] **Inclusion rules (2026-11-30; `METHODS.md` §2):** profile ≥ 100 mOTUs inserts / ≥ 1,000 counts, table coverage ≥ 50 %, plus common-sample tests (no depth rule: dropped, see `METHODS.md`). After the rerun, check the excluded tables and samples against the expected list in `METHODS.md` (Horse wasn't checkable on the Mac) and update the numbers there.
- [ ] Beta-sensitivity objects (`pcoa_BC_VST`, `pcoa_rAitchison`, 2026-11-16; script not in the repo) still use rarefied mOTUs. Regenerate them if they're used.
- [ ] **sourmash GTDB r220 missing for Oilfield, Grapevine, Horse** (their objects are named `SM_gtdb-rs220-reps`). `parse_merged.R` now renames for every dataset. Rerun `01_run_all.R` with `rerun <- c('Oilfield', 'Grapevine', 'Horse')`, sync, rerun the figures.
- [ ] **Classification rates:** rerun the mOTUs (fixed: `awk -F'\t'`, rate = assigned/total), MetaPhlAn (100 − Σ species) and sylph blocks (`rate_motus`, `rate_mpa`, `rate_sylph` in `scripts/src/classification_rates.sh`). This also fills the 10 PD mOTUs 3 rows that are NA (they show as `unknown` in `Out/dataset_summary/dataset_summary.tsv`).
- [ ] **P19 GQ19 (Saliva) and GQ38 (Gut): the production sourmash sketches come from older read files** (2024 `.fastq` on `/nfs3_ib/.../preproc/<s>/`), not the current `preproc/*.fastq.gz`. GQ19: 205,897 hashes in production against 209,816 now; the GQ38 production sketch is 4 % larger. The other 6 P19 benchmark samples match exactly.
  - To do: check which reads the other tools used for these samples, and whether more P19 samples are affected (compare `sig describe` sizes against a fresh sketch). If so, re-sketch and re-gather (sourmash only, both databases).
- [ ] **PD mOTUs 3:** rerun `merge_tables.sh PD` and the PD mOTUs 3 figures with the 70 rerun profiles (2026-11-07), if not done yet (**check**).
- [ ] **sylph 1.0.0, status unclear (check):** rerun all datasets × databases (first delete the old `per_sample/` dirs and the sketches made with 0.9.0), merge with `sylph_merge.sh [-f]`, then the one-off: build `merged_species.tsv` from `merged_all_ranks.tsv` and delete the latter.

## Decisions pending (the user's call)

- [ ] **Adapter clipping skipped in 9 datasets** (found 2026-11-18). Either correct the methods text or re-QC and reprofile.
  - Cause: in the HPC kneaddata runs since 2024, `ILLUMINACLIP` pointed at `/cvmfs/soft.mugqic/.../TruSeq3-PE-2.fa`. The container mounts only the roots of the host-index paths (`/net`), so Trimmomatic couldn't read the file. It clipped nothing, raised no error, and still applied `SLIDINGWINDOW:4:20 MINLEN:50`.
  - Test: a log with adapters loaded has 4 `Using Long Clipping Sequence` lines.
    - Counts: P19_Gut 0/28, NAFLD 0/35, AD_Skin 0/148, PD 0/724, Bee 0/40, RA_Gut 0/168, Maple 0/88, Oilfield 0/87, Grapevine 0/78.
    - Clipped: P19_Saliva 25/26 and Moss 140/140 (2023 runs), Horse 744/744 (Fir).
  - Effect (Horse SRR28771685, same raw reads): 0.3 % more pairs survive without clipping (547,965 vs 546,276), and read-through adapter tails stay on the reads.
  - Fix for any new run: `--trimmomatic_adapters $FAST/adapters/TruSeq3-PE-2.fa`, a copy of the /cvmfs file (same md5) under `/net`. Check one log for the 4 lines.
- [ ] **sylph counts ÷ classification rate:** confirm with the sylph authors (`doc/sylph_methods_note.txt`).

## Figures and manuscript

- [ ] Regenerate every figure and table into `Out/Manuscript/` once the mOTUs rerun is assembled (all figures with mOTUs change). Figs 1, 4, rank consistency and benchmark have so far only been checked in scratch renders.
- [ ] Rewrite the manuscript's "MetaPhlAn 4 > mOTUs 4 richness in 91.4 % of samples" (line 310): with unrarefied mOTUs it is 0.8 % (`METHODS.md`, "Rarefaction"). Check any other mOTUs numbers in the text.
- [ ] **mgx.tools differs between the machines:** on the Mac (0.1.2), `estimate_diversity(ps, 'Simpson')` returns Σp²; the HPC objects hold 1 − Σp². Simpson isn't plotted (Hill 2 is, and it matches), but align the versions before the next HPC rerun, or the Mac's local rerun and the HPC's will disagree on Simpson.
- [ ] Colour-blind-friendly palettes (Okabe-Ito) everywhere: `tool_colours` and `index_colours` already use them. `dataset_colours`, `triad_colours` and the `methods$colour` column used by the benchmark plot don't.
- [ ] Check any figure or text about AD_Skin or Moss Procrustes agreement involving MetaPhlAn (values moved after the MetaPhlAn normalisation fix).
- [ ] Check the submitted Wilcoxon effect-size figure and text: it was r = Z/√N labelled as rank-biserial (`METHODS.md` §6).
- [ ] Write the methods updates in `doc/METHODS.md` into the manuscript.
- [ ] **Methods section: add the 3 inclusion rules** (`METHODS.md` §2, "Inclusion rules"), and use them in the response to the two reviewer comments. Excluded tables and samples go in Table S1.
- [ ] **Output reorganisation** (2026-11-30): `Out/Manuscript/{Figures,Submission,Tables,Supp}/`, `scripts/90_supplement.R` compiles `SupplementaryFigures.pdf` and `SupplementaryTables.pdf`. Rerun all figure scripts + 90 after the sync.
- [ ] Planned: a supplementary sample table (per sample: post-QC reads, group, why dropped, presence per database after rarefaction).
- [ ] **Discussion point:** at Kraken confidence 0.45, RefSeq puts a larger share of reads at species rank than GTDB in the human datasets, the reverse of 0.10 and of every other tool. It's not a parsing bug: the Bracken-summary totals equal the kreport totals for all 13,819 samples.
  - Numbers (medians, human datasets, 0.45):
    - GTDB: 0.87–0.93 of the reads classified at any rank, 0.07–0.16 at species;
    - RefSeq: 0.49–0.72 at any rank, 0.13–0.25 at species.
    - In the non-human datasets GTDB is higher at every confidence (RefSeq barely classifies anything there).
  - Likely reason: GTDB r220 splits gut genera into many single-genome species, so a read's k-mers spread across sister species and the read stops at genus. RefSeq has many strains of the common human-associated species, so a read either matches one clearly or stays unclassified. Reference: Nasko et al. 2018, Genome Biol 19:165.
  - The species-rank share mixes "is the read classified?" with "how deep?".
  - Optional HPC check: recompute from one kreport per database (Grapevine KB45 vs KB45_GTDB) and compare with the rate file.
- Out of scope: rarefaction curves (`9.1`/`9.2`), DAA scripts (`5.0`–`5.4`).

## Datasets in progress

- [ ] **Snake** (PRJNA1353898): cloacal swabs of Eastern Indigo Snakes (*Drymarchon couperi*), Florida 2025. PLOS ONE 2026, doi:10.1371/journal.pone.0350824.
  - 80 snakes: 60 captive, 20 wild; NovaSeq X.
  - Grouping: wild vs captive, from the BioSample location (the paper's *Cryptosporidium* status isn't public).
  - Host: *Drymarchon corais* (GCA_043091225.1).
  - Status: 3 samples downloaded as a test. Not in the analysis.

## Before the next Zenodo snapshot

- [ ] Purge data/ and Out/ from the git history: `doc/git_history_purge_steps.txt`.

## Adding a dataset

`scripts/01_run_all.R` builds the phyloseq objects and the diversity metrics one dataset at a time. Results are cached per dataset in `Out/_Rdata/cache/<DS>/`, and the script then assembles the usual `Out/_Rdata/*.RDS` files. Only datasets without a complete cache are computed; list datasets in `rerun` to recompute them anyway.

1. HPC:
   - run the profilers;
   - add a line to `scripts/src/datasets.tsv`;
   - run `bash scripts/src/merge_tables.sh <DS>`, plus `scripts/utils/sylph_merge.sh <DS> <db> <sample tsv>` for each sylph database.
2. `scripts/utils/sample_data.R`: add the sample data to `load_sample_data()`'s list.
3. `scripts/00_config.R`: add `grouping_variable` and `dataset_names` entries.
4. Add `<DS>` to `datasets` in `scripts/01_run_all.R` and run it on the HPC (`Rscript scripts/01_run_all.R`).
   - Before parsing, it checks steps 1–3 and reports anything missing, with the fix.
5. Sync (`scripts/utils/sync_from_hpc.sh`), then make the figures.
