# Coffee Fermentation Atlas v1 — how to reproduce

This rebuilds the v1 catalog of the *Coffee Fermentation Atlas* project (v1 = the catalog, this code, and the re-analysis results reported in the accompanying paper (in preparation); no map is included yet) and runs its re-analysis pipeline.

Developed on macOS (arm64, Apple M-series, 24 GB RAM). All network access is read-only public GET (NCBI E-utilities, ENA Portal/Browser API, NGDC, MG-RAST, Europe PMC, Crossref, Zenodo). NCBI requests are limited to 3 per second; no API key is used.

## A. Rebuild the catalog from the curated inputs (offline, seconds)

Run every command in this file from the repository root.

```bash
(cd 03_catalog && python3 -I scripts/F_merge.py)
shasum -a 256 03_catalog/public_data_catalog_v1.tsv 03_catalog/paper_map_v1.tsv
```

Expected sha256 (verified 2026-12-24 on a clean copy of this repository after the edits described in A2):

| File | sha256 (first 16) |
|---|---|
| `public_data_catalog_v1.tsv` | `dea198de4c49e4fb` |
| `paper_map_v1.tsv` | `88a5108400f72297` |

`F_merge.py` reads `parts/D*_catalog.tsv` (curated per-study tables), `parts/*_paper_map.tsv`, `10_target_projects_v1.tsv`, `raw/A_runs_all.tsv`, `parts/E_work/judged_v1.tsv`, `../02_plan/01_variety_map_v1.tsv`, and from `../05_reanalysis/`: `04_mixed_run_split_v1.tsv`, `02_region_calls_all_runs_v1.tsv`, `10_unit_table_v1.3.tsv`. It writes the catalog, the paper table and `F_work/` (summary tables).

### A2. Write the dataset tables (offline, seconds)

The Hugging Face release (`runs.tsv` etc.) is an English-labelled view of `public_data_catalog_v1.tsv` (same rows, controlled values translated, free text kept in `*_ja` columns). After step A:

```bash
python3 -I 03_catalog/scripts/G_dataset_view.py
```

This writes `03_catalog/dataset_view/runs.tsv`, `curation_notes_ja.tsv`, `papers.tsv` and `variety_map.tsv` and compares each with the sha256 of the released dataset; it exits with code 1 if one differs. Verified 2026-12-24 on a copy of this repository: all four match. Before release (2026-12-20) the input tables were edited in free text only: internal file paths and internal role names in notes were replaced by public file names or by "internal record, not included"; the processing wording taken from the text of the 13 source papers that are not CC BY 4.0, or not confirmed to be, was replaced by short factual descriptions in our own words; and quotations from these papers were removed from the audit table (`parts/E_work/judged_v1.tsv`), leaving the section names. In a second round the same day (after an external review): three quotations from one such paper (PRJNA1031157) that `F_merge.py` wrote into `notes` were replaced by summaries; for 4 runs of PRJEB14106 sampled during drying, `sampling_time_h` is now blank (it had copied the fermentation length; the paper gives no sampling time); for 24 runs of PRJNA706460, `process_src` now also names the BioSample title that the value was read from; and the paper table records that the full text of the PRJNA1031157 paper was read, with a note that its runs cannot be matched to the paper's samples. `G_dataset_view.py` also adds two columns to `runs.tsv`, `lat_lon_src` and `lat_lon_note`. In a third round the same day (after a second external review), `F_merge.py` was changed in two places: the 7 open-tank runs of PRJNA1254155 keep `oxygen = open` (the paper describes the semi-anaerobic arm as an open tank; an earlier rule had moved them to `closed_unsealed` from the name alone), and the 44 runs of PRJNA1031157 now carry `unit_conf = full_text+metadata(run_to_unit_unconfirmed)` with a note in `rep_kind_note_ja`, because which of the paper's bags each run is cannot be confirmed. In a fourth round the same day (after a third external review): two short quotations from papers that are not CC BY 4.0 were reworded in `parts/D1_catalog.tsv` and the audit table (in `oxygen_src` of 9 runs of PRJEB14106 and in the notes of 36 runs of PRJNA666881), and one quotation in the variety map's notes; the farm of PRJNA913882 (30 runs) is now the code `PRJNA913882:farm_A` instead of the name given in its paper; the processing wording of the 8 control runs T25 of PRJNA1267765 now says that no deliberate fermentation step was given; the titles of five papers were corrected to the published titles (in seven rows of the paper tables); for 15 runs of PRJNA1254155, `temperature_src` now points to the section from which the temperature range was computed, and the notes and the paper table now say that 13 of its 16 runs also contain ITS2 reads; `G_dataset_view.py` adds the column `paper_names_project` to `papers.tsv` and classes `farm_A` as a code. In a fifth round the same day (after a fourth external review): `F_merge.py` moves inferred sampling times that no source states (7 runs of PRJNA666881 and PRJEB29145, audit items E0155 and E0478) from `sampling_time_h` to the notes, and writes the region-check note also for the 2 runs whose region was already unknown; the treatment labels of PRJNA1267765 in the notes are written in our own words instead of the English wording of the paper's Table 1, and the control T25 is described as having no deliberate fermentation step in the notes and in `05_reanalysis/10_unit_table_v1.3.tsv` (a text change; no time or arm changed); the notes of PRJNA1120893 say that the paper's data-availability statement names the project; `G_dataset_view.py` adds `coordinate_differs_from_paper` to `lat_lon_note` for the 30 runs of PRJNA913882. In a sixth round the same day (after a fifth external review): in `05_reanalysis/10_unit_table_v1.3.tsv`, the 4 runs of PRJEB29145 sampled after the 24 h soak (SE24, SS24) now say that their time (88 or 40 h, a sum of fermentation length and soak) is our estimate, and `G_dataset_view.py` writes it as `unit_conf = full_text+inferred_time` (the time itself is unchanged); a three-word quotation in Japanese corner brackets from a paper that is not CC BY 4.0 was reworded in the notes of two audit rows (E0659, E0661); and the notes of 7 runs in `parts/D1_catalog.tsv` now say that the term map of v1 was not extended (instead of "to be added"). No other value changed. For version 1.0.1 (2026-12-24), the 24 runs of PRJEB94051 have `process = washed` instead of `washed:dry_ferm`, and their notes and the arm label of 18 of them say that the addition of water is not confirmed (`CHANGELOG.md`). The audit table keeps the values as they were at the audit. `03_catalog/scripts/N_numbers.py` prints the numbers about the catalog and the re-analysis that the paper and the data card quote, from the released tables: `python3 -I 03_catalog/scripts/N_numbers.py --data <the dataset's data/ folder> --out numbers.tsv` (it also needs `flavor_measurements.tsv` and `paper_licenses.tsv`, which are only in the dataset). It does not produce every number in the text: the second-reader comparison, the audit agents' re-check of 1,299 supplementary values, costs, times, dates and the design numbers of the original papers come from records that are not released, and the re-analysis numbers are read from the result tables in `05_reanalysis/results/`. Each key names one number, and the script stops if two keys collide or if a run's cited paper cannot be joined to `papers.tsv`.

Not produced by this script: `flavor_measurements.tsv`, `process_term_map.tsv` and `paper_licenses.tsv`. Their source tables also hold rows that are not released (values from papers that are not CC BY 4.0, verbatim sensory text, internal terms), so they are released only as finished tables in the dataset; check them against the dataset's `MANIFEST.sha256`.

## B. Refresh the public metadata (online; run time not measured)

```bash
cd 03_catalog
for s in scripts/s0[1-9]_*.py scripts/s1[0-6]_*.py; do python3 -I "$s"; done
cd ..
```

This re-runs the database searches and rebuilds `10_target_projects_v1.tsv` and `raw/A_runs_all.tsv`. Public records change over time (new runs, edited BioSamples), so the result may differ from v1. The inclusion decisions are hard-coded in `s09_build_tables.py` (`DECISION`).

**What is not automated**: reading each paper and filling the per-study tables `parts/D*_catalog.tsv`. This was done by AI agents under human supervision; values record their source (`*_src`) and confidence (`*_conf`) so they can be audited (the filled cells that lack one or both are counted in the dataset card, §4), but they cannot be re-generated by a script.

## C. Re-analysis (amplicon → genus tables)

1. **Environment** (micromamba must already be installed; Homebrew is not used):
   ```bash
   bash 05_reanalysis/scripts/P01c_setup_env_v2.sh      # creates env/amplicon2 (python 3.12, R 4.5.3, dada2 1.38.0, cutadapt 5.2)
   bash 05_reanalysis/scripts/DL_07_setup_sra.sh        # sra-tools 3.4.1 for runs not on ENA
   # exact pins: env/amplicon2_explicit.txt, env/sra_explicit.txt
   #   micromamba create -p env/amplicon2 --file env/amplicon2_explicit.txt
   ```
   The project path contains `#` and non-ASCII characters, so scripts call `env/amplicon2/bin/python -m …` and `Rscript` directly rather than relying on shebangs.
2. **Reference databases**: `python3 -I 05_reanalysis/scripts/P02_fetch_refs.py`, then `P02c_unite_toGenus.py` and `P02d_unite_euk_toGenus.py`. Versions and sha256 are checked against `ref/00_reference_db_versions.tsv` (SILVA 138.2, GTDB r220 via Zenodo 13984843, UNITE 10.2 of 2026-11-20). About 1.5 GB.
3. **Download reads**: `DL_01_manifest.py` → `DL_02_fetch.py` (ENA, HTTPS) and `DL_08_fetch_sra.py` (SRA, for the few runs not mirrored on ENA; it reads `00_download_list_v1.tsv` and fetches the runs in `10_unit_table_v1.3.tsv` first). Amplicon runs total tens of GB up to roughly 100 GB (estimate).
4. **Region check and split**: `DL_03_region.py` (primer hits in ~2,000 reads per run → `02_region_calls_all_runs_v1.tsv`), `DL_04_split.py` (separates 16S and ITS reads in mixed runs → `04_mixed_run_split_v1.tsv`). Primers: `scripts/primers_v1.tsv`.
5. **Input checks**: `P05_t1_link.py` (run ↔ sample code), `P06b_t2_region_v2.py` (region), `P07_t3_kingdom.py` / `P07b_t3_kingdom_euk.py` (16S reads are bacterial, ITS reads fungal), `P08_verify_inputs.py` (unit table vs runs).
6. **ASVs per study × region**:
   ```bash
   python3 -I 05_reanalysis/scripts/P10_run_study.py <BioProject> <region_std> [--settings <settings.json>] [--threads N]
   ```
   Steps: choose the best primer pair from the first 5,000 reads → cutadapt → truncation where the median quality falls below 25 → DADA2 (`P11_dada2.R`) → `out/<BioProject>/<region>/asv.tsv` etc.
7. **Taxonomy and genus tables**: `P10_run_study.py … --stage taxonomy --s1-mark <mark file>` → `P13_assign.R` → `P12_genus.py`.
   **Note for v1**: the taxonomy stage of `P10_run_study.py` is gated by an internal review file of the pre-specified plan (`--s1-mark`; internal record, not included). To run taxonomy without it, use `P13_assign.R` and `P12_genus.py` directly on the ASV tables. A public switch for this will be added in v1.1.
8. **Ratio counts**: `python3 -I 05_reanalysis/scripts/R00_ratio_counts_v1.py --out 05_reanalysis/out` reads `asv.tsv` and `taxonomy_<ref>.tsv` for each study in `results/s4_study_dirs_v1.tsv`, counts the numerator, denominator and excluded reads of each ratio per sample, and compares them with `results/s4_sample_counts_v1.tsv`. It prints OK only when all 2,114 sample × ratio × reference counts were found and match, and exits with code 1 when a table is missing or a count is not checked. On the author's machine all 2,114 matched (2026-12-20). The ratio definitions are in the script's header; the denominator of B1 is eight Enterobacterales families, not all Enterobacterales reads (see section D). R00 covers the primary analysis only: the run counts of the within-study comparisons Q3-3 and Q3-4 (224 of the 976 rows of `s5_run_counts_v1.tsv`) come from studies outside it and are not checked by any released script.

**What section C cannot reproduce on its own in v1** (raw reads to results is not complete from this repository):

- `P06b_t2_region_v2.py` reads the 20,000-read reference samples `ref/signatures/_sample_<marker>.fa`, written by an earlier script (P06) that is not included; neither file is released.
- `P10_run_study.py` needs, for taxonomy, the internal review file (`--s1-mark`) and, with `--s1-runs`, an internal table of start and end runs; the per-study settings files used for the paper are not released either.
- The released `flavor_measurements.tsv`, `process_term_map.tsv` and `paper_licenses.tsv` are finished tables (see A2).

What can be checked from released files alone is the step from per-sample read counts to the paper's results (section D), and, once ASV and taxonomy tables exist, the read counts themselves (step C8).

## D. Re-count the paper's results from released files (offline, seconds)

```bash
python3 -I 05_reanalysis/scripts/R01_recount_v1.py
```

Starting from the per-sample read counts in `05_reanalysis/results/`, this re-computes the B1 direction per study and per laboratory group (SILVA 138.2 and GTDB r220; main version and the version without one-sided zeros; all studies and full-text-supported studies only), and the 11 within-study comparisons (two-sided Welch t-test on unit means at the pre-set end time, except Q3-5, with vs without added water, which tests each farm's change from 0 h to its last sampling; Holm correction over each study's main outcome) with the three exploratory alternatives reported in the paper. It compares with the `expected_*` tables the judgment, size, confidence interval and number of units of each study, the laboratory counts, and for each comparison the numbers of units, the difference, the p values and the grade, and exits with code 1 on any mismatch. Verified 2026-12-24: all values match (SILVA main: 5 laboratory groups, 9 studies, up 3, down 0, split 2; within-study: 11 comparisons, 5 testable, 0 below *p* = 0.05 after Holm correction).

**What B1 counts.** B1 is the log ratio of Lactobacillales reads to reads in eight Enterobacterales families of SILVA 138.2 (Enterobacteriaceae, Erwiniaceae, Yersiniaceae, Pectobacteriaceae, Hafniaceae, Morganellaceae, Budviciaceae and Thorselliaceae); with GTDB r220 the denominator is one family, Enterobacteriaceae. Enterobacterales reads without a family assignment, or in another family, are not in the denominator; this was fixed before taxonomic assignment. They are recorded per sample in `s4_sample_counts_v1.tsv` (`b1_entero_family_na`, `b1_entero_other_family`). Their share is not even: in PRJEB14106 the reads without a family are 42.3% of Enterobacterales reads in the start sample (705 of 1,666) and 2.6% in the end sample (509 of 19,276); in PRJNA666881 15.1% and 13.1%; in the other seven counted studies at most 4.9% at either point. **Sensitivity, added after the results were seen:** if reads without a family are added to the denominator (`den` + `b1_entero_family_na`, all other rules unchanged), PRJEB14106 changes from −0.309 to +0.215, no other study changes direction, and the SILVA laboratory counts change from up 3, down 0, split 2 to up 4, down 0, split 1. The main result keeps the definition fixed in advance. `R01_recount_v1.py` re-computes this and compares it with the two `expected_s4_b1_sensitivity*` tables.

| File in `05_reanalysis/results/` | What |
|---|---|
| `s4_sample_counts_v1.tsv` | per sample × ratio × reference: role (start / end / mid / alt_end / not_used), unit, layer, time, depth, numerator, denominator, excluded reads |
| `s4_studies_v1.tsv` | per study: laboratory group, paired or group design, whether it enters the direction count and the full-text edition |
| `s4_study_dirs_v1.tsv` | which `out/<BioProject>/<region>/` folder each study × marker was read from |
| `s5_designs_v1.tsv`, `s5_comparisons_v1.tsv` | within-study comparisons: study, main outcome, treatment and control arms, end time |
| `s5_run_counts_v1.tsv` | per run × ratio (main reference): depth, numerator, denominator; joined to `10_unit_table_v1.3.tsv` for arms, times and tanks |
| `expected_*.tsv` | the values reported in the paper's analysis outputs; the two `expected_s4_b1_sensitivity*` tables hold the sensitivity calculation added after the results were seen |

Columns ending in `_ja` keep Japanese labels (units, layers, arms) exactly as in the unit table, because the code matches on them.

**Not included in v1**: the ASV and taxonomy tables (regenerate them with steps C1–C7), the analysis code as run for the paper (`R00` and `R01` re-implement its counting rules and were checked against its outputs), and the plan documents that fixed the rules before taxonomic assignment (the paper describes the plan, its timing and the amendments). The within-study comparisons were chosen after the primary direction results had been seen.

Cross-study comparison is done on **genus names**, never on ASVs, and only within the same marker (16S or ITS).
