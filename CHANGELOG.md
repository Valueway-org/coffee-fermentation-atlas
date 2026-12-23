# Changelog

## 1.0.1 (2026-12-24)

Corrections to labels and documentation. No read count, ratio, judgment or count reported in the paper changes.

- PRJEB94051 (24 runs): `process` is now `washed` (still `inferred`) instead of `washed:dry_ferm`. The abstract says "solid-state fermentation" but does not say whether water was added. The curation notes of the 24 runs and the arm label of 18 runs in the unit table (`unit_arm_ja`) now say that this is not confirmed. `process_family` and all counts in the paper are unchanged.
- The documentation now says that the denominator of B1 is eight Enterobacterales families, that Enterobacterales reads without a family assignment are left out, how uneven their share is, and what happens to the result if they are counted (a sensitivity calculation added after the results were seen).
- The description of the within-study test now names its exception: Q3-5 (with vs without added water) tests each farm's change from 0 h to its last sampling, not the value at the end time. The code and the results are unchanged.
- Wording: no specific method was taken from submitter metadata *alone* as a stated value; for 48 runs *we found* no paper that names them; `paper_names_project`, not `mapping_note_ja`, says whether a paper names the project; three exploratory alternatives, not two, fall below *p* = 0.05 without correction.
- `R01_recount_v1.py` now also re-computes the sensitivity calculation of B1 and compares it with two new tables (`expected_s4_b1_sensitivity_v1.tsv`, `expected_s4_b1_sensitivity_counts_v1.tsv`). `N_numbers.py` prints the share of reads without a family for the start and the end samples apart, instead of pooled, and the third exploratory alternative.
- The data card names the peripheral project that sampled civet-digested beans (PRJCA061024), and says how `conf` in `process_term_map` differs from the `*_conf` columns of `runs`.

## 1.0.0 (2026-12-22)

First release.
