# Data terms (v1)

This repository contains two kinds of data in its tables (`*.tsv`). The code is under Apache-2.0 (`LICENSE`).

## 1. What we made: CC BY 4.0

The following were made by the author for the Coffee Fermentation Atlas and are licensed under the
[Creative Commons Attribution 4.0 International licence (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/):

- curated annotations read from the papers (processing method, variety, altitude, farm, fermentation time, oxygen condition, temperature, additives), with their `*_src` and `*_conf` columns, in `03_catalog/parts/*_catalog.tsv`;
- the BioProject ↔ paper tables (`03_catalog/parts/*_paper_map.tsv`);
- the class and reason columns of `03_catalog/10_target_projects_v1.tsv`;
- sampled-audit verdicts (`03_catalog/parts/E_work/judged_v1.tsv`);
- the variety map (`02_plan/01_variety_map_v1.tsv`; it links to World Coffee Research pages and does not copy their text);
- the re-analysis input tables made by us: `05_reanalysis/02_region_calls_all_runs_v1.tsv`, `05_reanalysis/04_mixed_run_split_v1.tsv`, `05_reanalysis/10_unit_table_v1.3.tsv`, `05_reanalysis/ref/00_reference_db_versions.tsv`, and the primer tables in `05_reanalysis/scripts/`;
- the summary tables written by `F_merge.py`;
- the re-count tables in `05_reanalysis/results/` (per-sample read counts, counting rules and expected outputs).

Not covered by this licence: the archive copies in section 2, and text from papers. The free-text processing wording in the curated tables (the column that becomes `process_raw` in the dataset) holds, for some runs, a short excerpt or close paraphrase of a paper's method description, with its DOI and section. Excerpts remain the original authors' text under the paper's own terms. For the 13 source papers that are not CC BY 4.0, or not confirmed to be (see the dataset's `paper_licenses.tsv`), the curated tables hold no such excerpt: where the wording came from such a paper's text, it is a short factual description in our own words, and quotations from these papers were removed from the audit table (`03_catalog/parts/E_work/judged_v1.tsv`), leaving the section names, and from the notes that `03_catalog/scripts/F_merge.py` writes and from its comments. The notes and the audit table may still name a treatment or a table condition of these papers in a few words. On 2026-12-20 every column of every table and every document in this repository was checked by a script against our saved copies of the 36 source papers (for 6 of these 13 we hold no full text: for 2, the publisher's page with the abstract, data availability statement and references; for 4, the bibliographic record and abstract only) for runs of eight or more words and quoted phrases of three or more words (in quotation marks or Japanese corner brackets), after showing that the script finds a planted run of words. Matches also found in archive records, paper titles or section headings, matches made mostly of numbers or a URL, and runs also present in a CC BY 4.0 source paper were set aside; after rewording, no match to these 13 papers remains. The check does not find paraphrase. Third-party text from CC BY 4.0 papers: `03_catalog/scripts/D5_10_flavor.py` holds the cup descriptors of Supplementary Table S10 of doi:10.3390/foods13060839 (CC BY 4.0; attribution in the file), which are not covered by Apache-2.0.

Attribution: Yagi T., *Coffee Fermentation Atlas v1*, Value Way Inc.

## 2. Copies of public archive records: the source archive's terms

Fields copied from public sequence archives are copies of public records. We do not relicense them; they remain under the terms of the archive they came from. This covers, for example, run / experiment / sample / project accessions, sample names and titles, BioSample attributes, country, coordinates, collection dates, platforms, base counts, file URLs and checksums. Files that consist of such copies, except for a few columns that we assigned: `03_catalog/raw/A_runs_all.tsv`, `03_catalog/raw/A_runs_gsa.tsv` and `03_catalog/raw/A_runs_mgrast.tsv` (ours: `sample_type`, `assay`, `target_region`, `region_src`, `class`, `meta_from`; `mean_read_len` is computed from the archive's base and read counts; for 12 of the 14 runs in `A_runs_gsa.tsv`, the location, date, organism and description are assumed from two other samples of the project), `05_reanalysis/00_download_list_v1.tsv` (ours: `set`, `region_std`). The curated tables in section 1 also repeat some of these fields next to our annotations. In the curated tables and the catalog, not every coordinate, country, site or collection date is a copy: some were blank in the archive and were read from the cited paper, or were corrected from it, and for 12 runs of PRJCA061024 these four fields are our inference from two other samples of the same project, and the archive record of the 12 was not read (the dataset's `lat_lon_src` column and the notes say which).

Archive pages we read on 2026-12-20:

| Archive | Page | What it says (summary, not legal advice) |
|---|---|---|
| INSDC | https://www.insdc.org/about-insdc/ | INSDC members provide free and unrestricted access to INSDC data to the public. |
| NCBI (INSDC) | https://www.ncbi.nlm.nih.gov/home/about/policies/ | "Molecular Data Usage": NCBI places no restrictions on the use or distribution of the data; some submitters may claim patent, copyright or other rights. |
| ENA / EMBL-EBI (INSDC) | https://www.ebi.ac.uk/about/terms-of-use/ | EMBL-EBI imposes no additional restriction on data generated by others beyond those of the data owner; attribution is expected. |
| DDBJ (INSDC) | https://www.ddbj.nig.ac.jp/policies-e.html | Unless otherwise restricted, data may be freely used, redistributed and modified; data may be subject to third-party rights (patents, copyrights, access and benefit-sharing), which users must check. |
| NGDC GSA | https://ngdc.cncb.ac.cn/policies | Usage policies and disclaimers of the National Genomics Data Center. We did not find a statement there that names a licence for reuse of GSA metadata; please check this page before reuse. |
| MG-RAST | https://www.mg-rast.org/legal.html | The site states that public data are available without restrictions (CC0 licence), "provided that both MG-RAST and the original authors are cited", and that users will cite MG-RAST. CC0 itself has no attribution condition, but the archive states citation as a condition, so treat it as an obligation: cite MG-RAST and the original authors. |

These summaries are ours. The archive pages are authoritative and may change.

## 3. Not included

- World Coffee Research variety descriptions: not redistributed (see the page in `wcr_url`).
- Reference databases (SILVA, GTDB, UNITE): not redistributed; `05_reanalysis/scripts/P02_fetch_refs.py` downloads them under their own licences.
- Sequence reads: not redistributed; the download scripts fetch them from ENA/SRA.

Please also cite the original studies listed in the catalog.
