# Methods: what to update in the manuscript

Changes since the start of the reviewer response (late Oct 2026). Last updated 2026-11-30.
**Check** = a fact to confirm before writing. **Decide** = the user's call, still open. Open tasks stay in `doc/TODO.md`.

## 1. Datasets and samples

### New datasets (Oilfield, Grapevine, Horse)
- Shared preprocessing (same settings as Maple):
  - raw paired reads from the SRA; each run's read count checked against the archive's;
  - KneadData 0.12.0: Trimmomatic `SLIDINGWINDOW:4:20 MINLEN:50`, then host removal with Bowtie2 `--very-sensitive-local`.
- **Oilfield** (PRJNA1196024): oil-contaminated coastal wetland soils, 0–20 cm. Commun. Earth Environ. 2025, doi:10.1038/s43247-025-02062-1.
  - 87 samples, one per site (Shengli 44, Dagang 43). NovaSeq 6000, 2×150.
  - Grouping: oilfield, from the sample names (`-SL` / `-DG`).
  - Host filter: human GRCh38 only (contamination; there is no host).
- **Grapevine** (PRJNA1153634): grapevine root rot, Ningxia. Genome Biol. 2026, doi:10.1186/s13059-025-03905-y.
  - 78 samples from 39 vines: healthy/diseased × 2 sites × 2 cultivars × rhizosphere soil and root. DNBSEQ-T7, 2×150. Metadata decoded from the sample names.
  - Grouping: health status (`00_config.R`; compartment is the alternative).
  - Host: *Vitis vinifera* PN40024 T2T (GCF_030704535.1).
  - **Pseudo-replication (state as a limitation; the user will mention it):** each vine gives a soil and a root sample, so the unpaired health test counts every vine twice.
- **Horse** (PRJNA1102860): 744 samples. Host filter: human + horse (EquCab3). Profiled on Fir (Alliance).
  - Grouping: `island_side` (East/West); the alternative is `age_class_rev` (foal/adult).

### Sample numbers (a reviewer found them inconsistent across the manuscript)
- State both sample sets once in the methods and in the dataset table (Table 1, `Out/Manuscript/Tables/Table1.html`):
  - diversity comparisons (alpha, PCoA, distances, Procrustes, rank consistency): every post-QC sample, **2,216**;
  - Wilcoxon and PERMANOVA: only samples with a value for the grouping variable, **2,185** (Moss 131/140, Maple 66/88).
- Removed from everything beforehand (`scripts/src/dropped_samples.tsv`):
  - Gut COV: 7 controls (mock community MSA-3001; GQ27–29, GQ54–56);
  - PD: 5 runs that are neither PD nor control (libraries SP*/SC*);
  - Skin AD: 78 runs absent from the study's metadata, mostly very shallow.
- The `n` in figure labels must match the set the panel uses. The test figures use the tested n.

### Preprocessing caveat: adapter clipping (**decide**)
- In 9 datasets Trimmomatic couldn't read the adapter file, so no adapters were clipped. It raised no error and still applied `SLIDINGWINDOW:4:20 MINLEN:50`.
  - Affected: P19_Gut, NAFLD, AD_Skin, PD, Bee, RA_Gut, Maple, Oilfield, Grapevine.
  - Clipped: P19_Saliva, Moss, Horse.
- Measured effect (Horse SRR28771685): 0.3 % more pairs survive without adapter clipping, and read-through adapter tails stay on the reads.
- The current text says adapters were clipped in every dataset. Either correct the text, with the datasets and the measured effect, or re-QC and reprofile the 9 datasets.
- Full detail: `doc/TODO.md`, "Decisions pending".

### PD mOTUs 3: 70 profiles rerun
- 70 of the 725 PD profiles were empty files from a batch that failed (2025-03-29). They were rerun on 2026-11-07 with the same mOTUs 3.1.0 and database.
- Mention it in the methods or in the response letter.

## 2. Profiling and abundance tables

- **sylph 1.0.0** added, against RefSeq and GTDB r220, as two outputs:
  - sequence abundance (`--estimate-read-counts`): rarefied like the other count-based tools;
  - taxonomic abundance: proportions, not rarefied.
- **sylph read counts:** each sample's counts are divided by its classification rate (the "% of reads detected" in the log). As the source code reads, the counts sum to about rate² × reads.
  - The correction is a per-sample constant, so relative abundances are unchanged.
  - Draft text and evidence: `doc/sylph_methods_note.txt`. **Check** with the sylph authors before stating it.
### Rarefaction (changed 2026-11-26; answers reviewer comment 2)
- **Rule:** rarefy only the tables whose counts estimate genome-wide signal; analyse the marker-gene profilers as proportions.
  - Rarefied (sequence abundances): Kraken-Bracken (reads), sylph seq (rate-corrected reads), sourmash (see below).
  - Not rarefied (taxonomic abundances): MetaPhlAn, mOTUs, sylph tax. These are proportions; mOTUs counts are converted to proportions so Bray-Curtis doesn't depend on depth.
- **What changed:** mOTUs was rarefied until 2026-11-26.
  - Its counts are reads on 10 marker genes, rarefied down to ~100 per sample in AD_Skin, Oilfield, Horse and Moss (medians 140–1,100).
  - Its richness was therefore depressed next to the unrarefied MetaPhlAn. This is the reviewer's point about MetaPhlAn 4 > mOTUs 4 richness in 91.4 % of samples (line 310).
  - Now all three methods of the tool-specific triad get the same treatment.
  - **Result (Mac rerun 2026-11-26; delicate, it reverses the manuscript's statement):** MetaPhlAn 4 (2025 database) richness > mOTUs 4 in **0.8 %** of 1,888 samples, against 63.2 % with rarefied mOTUs. The manuscript's 91.4 % comes from older objects.
    - Unrarefied mOTUs 4 richness is higher in every dataset; median per dataset, MetaPhlAn 4 vs mOTUs 4: PD 198 vs 243, Horse 18 vs 36, NAFLD 214 vs 217.
    - The 2022/2023 MetaPhlAn databases give 0.5 %.
  - **Other effects** (only mOTUs objects changed):
    - Procrustes, pairs involving mOTUs: median change +0.006 (range −0.025 to +0.054);
    - PERMANOVA, mOTUs: R² moves by up to +0.02 (Oilfield); no p crosses 0.05;
    - mOTUs richness: × 1.8 (median, per sample).
- **Reviewer's alternative**, MetaPhlAn `-t rel_ab_w_read_stats`, then rarefy everything: needs rerunning MetaPhlAn (3 databases × 2,216 samples). Not done.
  - **Delicate:** the response should say why the marker-based tools stay as compositions. Their counts are either reads on a few marker genes (mOTUs) or extrapolations from them, so rarefying them doesn't put them on the same footing as genome-wide read counts.
  - Richness of unrarefied profiles still depends on depth. That affects all three tool-specific methods alike, and the comparisons within a triad are paired by sample.
- **(i) Draws:** a single draw per table, seeded (`rngseed = 1234`; identical whatever the number of cores), **with replacement** (`replace = TRUE`, phyloseq's default; `mgx.tools::rarefy_even_depth2`). **Delicate:** say "with replacement" explicitly.
- **(ii) sourmash "counts":** abundance-weighted FracMinHash hashes, not reads.
  - Per species: `f_weighted_at_rank × total_weighted_hashes` from `sourmash tax metagenome`, rounded. This equals the summed `unique_intersect_bp / scaled × average_abund` of the species' genomes, at scaled = 1,000.
  - Rarefaction subsamples these hashes (`scripts/utils/parse_merged.R`, `parse_merged_sourmash()`).
- **(iii) Excluded samples:** see "Inclusion rules" below (until 2026-11-30, a hidden 100-count floor in parsing, not "none" as stated before).
  - The depth is each table's smallest remaining sample, per dataset × database; the profile-size rule makes it ≥ 1,000.
  - Depths and sample counts per table: `Out/_Rdata/rarefaction_depths_2026-11-12.tsv`.
  - **Delicate:** with no floor, the depth can be very low next to the median. AD_Skin examples: Kraken RefSeq 0.90, 495 reads (median 412k); sourmash GTDB, 3,371 hashes (median 303k). The reviewer may push on this. A sensitivity analysis with a floor is on record as a possibility.
- **Corrections that changed results** (for the response letter rather than the methods):
  - MetaPhlAn: relative abundances were normalised over all samples instead of per sample. Fixed. Alpha diversity is unchanged; beta diversity changed slightly (Bray-Curtis old vs new r ≥ 0.93; no PERMANOVA p crossed 0.05; a few Procrustes values moved, most in Moss and AD_Skin).
  - sourmash RefSeq: joining the lineages on the bare accession number duplicated GCA/GCF twins, which roughly doubled the counts. Fixed by taking the lineages from the sylph taxonomy table. Shannon shifted by 0.1–0.7 at most per dataset.

### Inclusion rules (new 2026-11-30): **write into the manuscript methods**
Answers two reviewer points: rarefaction and excluded samples (comment 2), and "the lower tool sensitivity of D2M methods may partly come from which samples were profiled". Code: `scripts/02_proc_data.R` (rules 1–2), `scripts/03_diversity_metrics.R` (rule 3).
1. **Profile size**, in each tool's counting unit. With N counts, taxa below ~1/N relative abundance are mostly missed.
   - mOTUs: ≥ 100 marker-gene inserts.
   - Kraken-Bracken (reads), sylph seq (reads), sourmash (abundance-weighted hashes): ≥ 1,000. This is also the lowest possible rarefaction depth (Horse KB90 was rarefied to 100 before).
   - sylph tax follows sylph seq (same run). MetaPhlAn reports no counts, so it has no minimum. **State this asymmetry.**
2. **Coverage:** a dataset × database table enters only if it keeps ≥ 50 % of the dataset's samples (samples with a non-empty profile in at least one database). 50 % is a first choice, to revisit if reviewers ask.
3. **Same-sample sensitivity analysis:** the Wilcoxon tests and PERMANOVA are repeated on the samples that have a group and are kept in every table of the dataset, so that every tool is tested on the same samples (Tables S4–S8). The alpha comparisons are already paired (triads; samples in all 9 databases).
- **No sequencing-depth rule** (considered and dropped 2026-11-30). Only 4 samples have < 100k read pairs, all in AD_Skin: 48k, 80k, 90k and 99k; the next has 133k.
  - Rule 1 already removes them wherever their profile is too thin. All 4 fail mOTUs (0–27 inserts). The 48k sample also fails sourmash (729 hashes) and Kraken 0.90 (495–691 reads), but has 1,952–22,304 Kraken reads at 0.10/0.45.
  - That 48k sample has no prokaryotic profile from sylph (0 % of reads detected) or MetaPhlAn (only *Candida albicans*, removed with the eukaryotes). Both tools did run; the profiles are genuinely empty.
  - Rule 3 leaves all 4 out of the same-sample tests, since none has a mOTUs profile.
- Low counts reflect the reference, not the depth: Moss has a median of 9.8 M read pairs but only 51 mOTUs inserts per sample (5 per M pairs, against ~600 in human gut). So rules 1–2 exclude mainly mOTUs and KB90 in non-human datasets. **Delicate:** that is a result about reference coverage (D2M tools see little of these communities) and should be stated as such, not hidden.
- Expected exclusions (Mac dry run 2026-11-30 on the pre-rerun tables; **check** after the HPC rerun, `Out/_Rdata/coverage.tsv`):
  - Tables left out: Moss mOTUs 3 (3/140 samples), mOTUs 4 (15/140) and KB90 (64/140; observed 2026-11-30 once `dataset_fixes()` stopped dropping it); Bee mOTUs 3 and 4 (0/40), KB90 (5/40), KB90_GTDB (10/40); Horse sylph RefSeq and sourmash RefSeq (19–25 %), Horse KB90 (probably).
  - So Moss and Bee leave the tool-specific alpha triad, and Horse leaves the RefSeq triad.
  - Samples: Moss KB90_GTDB −20, Maple KB90 −29, Horse mOTUs 4 ≈ −62, AD_Skin mOTUs −8/−9 and KB90 −1.
- Tables: `Out/_Rdata/coverage.tsv` (per table) and `Out/_Rdata/sample_exclusions.tsv` (per sample × table, with the rule) feed Table S1.
- Why Moss mOTUs 4 used to look non-significant: PERMANOVA on 6 vs 3 samples (p = 0.22), against p = 0.0001 for every other Moss tool. That table is now excluded by rule 2.
- **Draft methods paragraph:** "Within each dataset × method table, profiles with fewer than 100 marker-gene inserts (mOTUs) or 1,000 counts (Kraken-Bracken, sourmash, sylph) were excluded. This mainly affected mOTUs in non-human datasets (Moss, Bee, Maple, Horse) and Kraken-Bracken at confidence 0.90 (Bee, Maple, Moss, Horse). Tables retaining fewer than 50 % of a dataset's samples were then excluded: mOTUs 3 and 4 in Moss and Bee, Kraken-Bracken 0.90 in Bee, and sylph and sourmash with RefSeq in Horse [plus Horse Kraken-Bracken 0.90, to confirm]."

## 3. Identifiability (classification rates; supplementary figure)

- Each tool's rate is on its own scale: compare datasets and databases within a tool, not values between tools (`scripts/12_identifiability.R`).
  - **Kraken 2:** reads assigned at species rank or below / all reads, from Bracken's summary before redistribution.
    - It is neither the Bracken total, which reassigns nearly all classified reads to species, nor the any-rank classified rate the figure used before.
    - It is a per-read measure: reads from conserved regions of known species stay at higher ranks.
  - **sourmash:** sum of `f_unique_weighted`.
  - **sylph:** "% of reads detected in database".
  - **MetaPhlAn:** sum of the species rows.
  - **mOTUs: left out.** Its assigned share counts only reads of 10 single-copy prokaryotic marker genes, so it isn't a share of the reads. Bee median 0.95, against 0.11 for MetaPhlAn.

## 4. Alpha diversity comparison (Fig. 1 and supplements; `scripts/21_compare_alpha_plots.R`, tests in `scripts/21_compare_alpha_stats.R`)

- **Indices:** Richness, Shannon, Inverse Simpson (Hill 2), Tail statistic.
- **Triads** of 3 methods sharing a reference and an abundance type, with sylph in all three:
  - GTDB r220: sylph, Kraken-Bracken 0.45, sourmash;
  - RefSeq: the same three tools;
  - tool-specific (taxonomic abundances): sylph tax (GTDB), MetaPhlAn 4, mOTUs 4.
- Within a triad, only samples profiled by all 3 methods.
- **Scaled index:** within each dataset × database, (value − median) / MAD, or / SD where the MAD is 0 (e.g. Moss with sylph RefSeq, where 64 % of samples hold a single species).
- **Panels A–C:** a closed loop per triad, one segment per sample and pair; opacity scales with the absolute difference in scaled index.
- **Panel D:** per sample, the largest absolute difference among the triad's 3 pairs, shown as a distribution per dataset.
- **Pitman-Morgan tests:** do two method pairs differ in the variance of their per-sample differences (scaled index)?
  - Paired, on the samples common to both pairs; Holm correction across indices and pairs of pairs.
  - Sensitivity analysis: only samples profiled by all 9 databases.
- **Rank-order consistency** (new; a reviewer asked whether samples keep their rank order across methods):
  - Per dataset × triad × index, on the samples profiled by all 3 methods, treated as paired observations.
  - Per dataset, not pooled: pooling would inflate the agreement, because differences between datasets are easy to rank.
  - Rank-based, so systematic shifts in diversity between methods (database size, sensitivity parameter) don't lower it.
  - Figure: range of the 3 pairwise Spearman ρ per triad. Table: Kendall's W (for 3 methods, W = (2 × mean ρ + 1)/3) and the ρ range.
  - Ties: midranks, plus Kendall's tie correction for W (`DescTools::KendallW(correct = TRUE)`).
  - **Delicate (no p-values):** every method profiles the same metagenome, so "no agreement" isn't a plausible null hypothesis. We report the extent of agreement and the least consistent datasets.
  - Sensitivity analysis (supplementary table, 2026-11-30): the same on the samples profiled by all 9 databases. The Pitman-Morgan tests have the same sensitivity analysis. Both tables report both sample sets (`Samples` column).

## 5. Beta diversity comparison (Figs 2–3; `scripts/22_compare_beta.R`)

- Bray-Curtis PCoA per dataset × database.
- **Procrustes:** `vegan::protest` on the first 3 PCoA axes, using the samples shared by each pair of databases. Seeded permutations.
- **Heatmap:**
  - lower triangle: median Procrustes correlation across datasets; upper triangle: its median absolute deviation;
  - only correlations with p < 0.01 enter;
  - methods ordered by hierarchical clustering on 1 − median correlation.
- **Ordination of methods** (new): per dataset, a PCoA of the methods on 1 − Procrustes correlation.

## 6. Group tests (Figs 4–5; `scripts/31_test_alpha.R`, `scripts/32_test_beta.R`)

- **Wilcoxon** rank-sum per dataset × database × index, with no multiple-testing correction (**check** that the text says so). Shown as three p bands: n.s., p < 0.05, p < 0.01.
- **Effect size:** rank-biserial correlation from the Mann-Whitney U, 2U/(n₁n₂) − 1, i.e. P(A > B) − P(B > A).
  - **Delicate:** the previous version plotted rstatix's `wilcox_effsize` (r = Z/√N) under the label "rank-biserial correlation". Check the submitted figure, legend and text; values and scale differ.
- **PERMANOVA:** `adonis2` on Bray-Curtis, 9,999 permutations, seeded. Samples without a group are left out.

## 7. Resource benchmark (new; a reviewer asked for runtime and memory)

- **Samples:** 60, 5 per dataset × 12 datasets, evenly spaced by read-file size within each dataset; files < 10 MB skipped. 0.08–52.3 Gbp per sample (median 3.1), counting all 4 post-QC read files.
- **Steps:** 17 jobs per sample:
  - sylph sketch + 2 databases; sourmash sketch + 2 databases;
  - Kraken2 + Bracken at 3 confidences × 2 databases;
  - mOTUs 3 and 4; MetaPhlAn 2022, 2023, 2025.
- **Hardware:** every job on one node, cp0359: 4 × Intel Xeon E7-8870 v3 @ 2.10 GHz (Haswell), 72 cores, no hyper-threading, 2.83 TiB RAM.
- **Measures** (Slurm accounting):
  - CPU-hours = TotalCPU (CPU time used, so it barely depends on the thread count);
  - wall time;
  - peak memory = MaxRSS. For Kraken, the index loaded into /dev/shm counts: ~85 GB RefSeq, ~502 GB GTDB.
- **Unit of cost = what a user runs for one sample:**
  - sylph and sourmash: sketch + profile;
  - Kraken: Kraken2 + Bracken at one confidence. The 3 confidences cost the same, so they are pooled;
  - left out: Kraken's index copy (< 0.15 CPU-h per dataset run).
- **Cost model:** CPU_h = a + b × Gbp (a = overhead per sample, b = CPU-h per Gbp). Gamma GLM, identity link, because the spread grows with the cost. Through the origin where a < 0 (Kraken RefSeq). Wald 95 % CIs. Results: `Out/benchmark/cost_model.tsv`.
- **sourmash version (delicate):**
  - the benchmark used sourmash 4.9.4 + branchwater 0.9.15 `fastgather`, 24 threads, both databases, with RefSeq converted from an SBT to a zip collection;
  - the profiles in the analysis come from 4.8.11, where RefSeq ran with Python `gather` on the SBT;
  - composition check, benchmark samples: GTDB identical (60/60). RefSeq equivalent: ties between genomes broken differently; Bray-Curtis median 0.0009, max 0.043.
  - Suggested phrasing: "Runtimes for sourmash were measured with version 4.9.4 and the branchwater plugin; species profiles from this version were equivalent to those of version 4.8.11 used in the analyses (median Bray-Curtis dissimilarity 0.0009)."
- **Delicate:** sourmash RefSeq has no gather output for 4 of the 5 Horse samples: no genome reaches the 50 kbp overlap threshold. The search still ran in full, so the timings stand.
