# Changelog

## 1.0.1 (2026-12-24)

Corrections to labels and documentation. No read count, ratio, judgment or count reported in the paper changes.

- PRJEB94051 (24 runs): `process` is now `washed` (still `inferred`) instead of `washed:dry_ferm`. The abstract says "solid-state fermentation" but does not say whether water was added. The curation notes of the 24 runs and the arm label of 18 runs in the unit table (`unit_arm_ja`) now say that this is not confirmed. `process_family` and all counts in the paper are unchanged.
- The documentation now says that the denominator of B1 is eight Enterobacterales families, that Enterobacterales reads without a family assignment are left out, how uneven their share is, and what happens to the result if they are counted (a sensitivity calculation added after the results were seen).
- The description of the within-study test now names its exception: Q3-5 (with vs without added water) tests each farm's change from 0 h to its last sampling, not the value at the end time. The code and the results are unchanged.
- Wording: no specific method was taken from submitter metadata *alone* as a stated value; for 48 runs *we found* no paper that names them; `paper_names_project`, not `mapping_note_ja`, says whether a paper names the project; three exploratory alternatives, not two, fall below *p* = 0.05 without correction.
- `R01_recount_v1.py` now also re-computes the sensitivity calculation of B1 and compares it with two new tables (`expected_s4_b1_sensitivity_v1.tsv`, `expected_s4_b1_sensitivity_counts_v1.tsv`). `N_numbers.py` prints the share of reads without a family for the start and the end samples apart, instead of pooled, and the third exploratory alternative.
- The data card names the peripheral project that sampled civet-digested beans (PRJCA061024), and says how `conf` in `process_term_map` differs from the `*_conf` columns of `runs`.
- The header of `R01_recount_v1.py` now states the rule the code applies: S01_Cesar (20 farms) is judged by the sign of the mean of the farms' changes, and other paired studies with several units are split if their units disagree; it also states how zero counts are handled. The code and the results are unchanged.
- The comments of `F_merge.py` now say that runs whose region the reads could not confirm (rule R1) are set to `unknown` and left out of the re-analysis. `N_numbers.py` now compares `region_std` before and after the read check: 416 of the 1,343 checked runs changed (329 to a fully known region, 49 to ITS with the region unknown, 2 to a mix whose ITS region is unknown, 36 to `unknown`).
- PRJEB94051: the notes of the 6 pre-fermentation fruit runs now say that the words "depulped coffee beans" are in the records of the 18 bean runs of the same study, not in their own. No value changed.
- A line-by-line check of the documentation against the code corrected about 60 descriptions. The code that computes the catalog, the counts and the judgments is unchanged; one check was added to `N_numbers.py` (it stops when `curation_notes_ja.tsv` is missing, instead of printing zeros).
- `REPRODUCE.md`, sections B and C: the steps were run as written on a copy of the repository, and the document now says where they stop and what is missing (the merged download log for `DL_03` and `DL_04`, 48 runs that are not at ENA, GTDB and UNITE for all eukaryotes, UNITE 8.3), gives the arguments of the input checks, and puts the kingdom checks after taxonomy. `03_catalog/scripts/review_set.txt`, the list of 64 projects that `s06_fetch_metadata.py` reads, was missing and is now included.
- `target_region` is no longer listed among the fields copied from the archives: we assigned it from the text of the records and from the papers. The data card also says that about 2,000 reads were scanned per FASTQ file, not per run, and names the other sources that `*_src` can point to. No value in the tables changed for this.

## 1.0.0 (2026-12-22)

First release.
