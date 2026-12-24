# AI agents annotate and audit processing methods in public coffee fermentation data

**Author:** Toshimasa Yagi (八木俊匡), ORCID https://orcid.org/0009-0004-8763-0132  
**Affiliation:** Value Way Inc. (株式会社 Value Way), Japan  
**Contact:** contact@valueway.coffee, or an issue in this repository

Code and curated inputs that build the **Coffee Fermentation Atlas v1** catalog (dataset on Hugging Face: https://huggingface.co/datasets/valueway/coffee-fermentation-atlas) and run a uniform amplicon re-analysis of the public runs it lists. *Coffee Fermentation Atlas* is the name of the project. v1 consists of the catalog (dataset), the methods and re-analysis code (this repository), and the re-analysis results reported in the accompanying paper (in preparation); no map is included yet.

- **Catalog**: 1,477 public sequencing runs (49 projects; INSDC, NGDC GSA, MG-RAST) of coffee fruit, mucilage, beans and fermentation water, each annotated with processing method, variety, altitude, farm, fermentation time, oxygen condition, temperature and additives, with a source (DOI + section, or metadata field) and a confidence label. In v1, 262 filled cells (254 in the core set) lack a source pointer, a confidence label or both; the dataset card counts them by variable. Coordinates are not masked, and we collected none in the field. Most are copied from the source archive record (INSDC, NGDC GSA or MG-RAST), but not all: of 1,054 runs with coordinates, 852 match the archive record exactly, 28 were copied from it with fewer decimal places, 12 (PRJCA061024) were inferred from two other samples of the same project, and 162 had none in the archive and were filled from the source paper. The column `lat_lon_src` in the dataset says which (`archive`, `archive_rounded`, `inferred_same_project`, `paper`). For the same 12 runs, country, site and collection date are inferred too. Farm names come from the cited papers or archive records (`farm_src`); the farm, or the link of a run to it, is sometimes our inference (`farm_conf = inferred`).
- **Re-analysis pipeline**: download → primer/region check → cutadapt → DADA2 → genus tables, with one fixed set of rules for every study.

The re-analysis results are part of v1 and are reported in the accompanying paper (in preparation). This repository holds the code and the input tables of the re-analysis (`05_reanalysis/`). The paper's direction table and within-study comparisons can be re-counted from released files only: `05_reanalysis/results/` holds the per-sample read counts for each ratio, the counting rules and the expected outputs, and `R01_recount_v1.py` re-counts them (see `REPRODUCE.md`, section D). The primary ratio in the paper (B1) is the log ratio of Lactobacillales reads to reads in eight Enterobacterales families of SILVA 138.2, not to all Enterobacterales reads: reads without a family assignment are left out, as fixed before taxonomic assignment. With this definition B1 rose in 3 laboratories, fell in 0 and split in 2. In a sensitivity calculation added after the results were seen, counting the reads without a family in the denominator gives 4, 0 and 1, because one study (PRJEB14106; such reads are 42.3% of Enterobacterales reads in its start sample and 2.6% in its end sample) changes sign (−0.309 to +0.215). ASV tables and genus profiles are not released, and this repository alone is not enough to regenerate them from the raw reads; the gaps we found, and the result of re-running one study, are in `REPRODUCE.md` (end of section C).

## Repository layout

Directory and file names are in English. The contents of the tables (column names and values) are still partly in Japanese in v1.

| Path | What |
|---|---|
| `03_catalog/` | catalog build |
| `03_catalog/scripts/s01…s16_*.py` | search public databases and download run/BioSample metadata (read-only GET) → `10_target_projects_v1.tsv`, `raw/A_runs_all.tsv` |
| `03_catalog/parts/D1…D6_catalog.tsv`, `*_paper_map.tsv` | per-study curated tables (the 7 variables read from papers), and BioProject ↔ paper tables |
| `03_catalog/parts/E_work/judged_v1.tsv` | verdicts of the sampled audit (worker agents of the same model family as the annotators, not an independent model), applied by `F_merge.py`. Its `value`, `src`, `conf` and `notes` are the values as they were at the audit, before correction (for example the earlier wording "no fermentation" for the control T25 of PRJNA1267765), except where quotations were removed |
| `03_catalog/scripts/F_merge.py` | **merges everything into the catalog** → `public_data_catalog_v1.tsv` (one row per run) and `paper_map_v1.tsv` (BioProject ↔ paper) |
| `03_catalog/scripts/G_dataset_view.py` | writes the English-labelled dataset tables (`runs`, `papers`, `variety_map`, `curation_notes_ja`) from the rebuilt catalog and checks them against the released dataset (`REPRODUCE.md`, A2) |
| `03_catalog/scripts/D5_10_flavor.py`, `D5_11_flavor_913882.py` | flavor tables from paper tables (need the papers' supplementary files, not included; `D5_10_flavor.py` also imports an internal module, not included, so it does not run as released and is kept to show the transcription). The values of Table S10, "transcribed by hand" in its comments, were copied from the supplementary table by an AI agent (Claude), not extracted by a script. `D5_10_flavor.py` contains the cup descriptors of Supplementary Table S10 of doi:10.3390/foods13060839 (CC BY 4.0, attribution in the file); these are the authors' text and are not in the released dataset |
| `03_catalog/scripts/b04_variety_map.py` | variety normalization against the World Coffee Research catalog |
| `02_plan/01_variety_map_v1.tsv` | variety map read by `F_merge.py` (links to the WCR variety page in `wcr_url`; WCR descriptions are not copied) |
| `05_reanalysis/` | re-analysis |
| `05_reanalysis/scripts/DL_*.py` | download FASTQ from ENA/SRA, look for primers in about 2,000 reads each of R1 and R2 (or of the single file), split runs that mix 16S and ITS |
| `05_reanalysis/scripts/P*.py`, `P*.R` | environment, reference DBs, input checks, DADA2 pipeline, genus tables |
| `05_reanalysis/00_download_list_v1.tsv` | download manifest (layout single/paired) |
| `05_reanalysis/02_region_calls_all_runs_v1.tsv` | primer hits per run (region decision) |
| `05_reanalysis/04_mixed_run_split_v1.tsv` | 16S/ITS read counts after splitting the runs of seven projects (23 of the 170 runs turned out not to be mixed) |
| `05_reanalysis/10_unit_table_v1.3.tsv` | replicate units (tank, lot, batch, layer) per run |
| `05_reanalysis/ref/00_reference_db_versions.tsv` | versions and sha256 of SILVA 138.2, GTDB r220, UNITE 10.2 |
| `05_reanalysis/env/*_explicit.txt` | exact conda environments |
| `05_reanalysis/results/` | per-sample read counts behind the paper's ratios, counting rules, expected outputs of the direction table and within-study comparisons |
| `05_reanalysis/scripts/R00_ratio_counts_v1.py`, `R01_recount_v1.py` | ASV + taxonomy tables → read counts (R00); read counts → the paper's direction table and within-study comparisons, checked against the expected outputs (R01) |
| `LICENSE`, `LICENSE-DATA.md` | licence of the code (Apache-2.0) and terms of the data files |
| `CHANGELOG.md` | what changed between versions |
| `MANIFEST.sha256` | sha256 of every file in this repository |

Code comments are mostly in Japanese (`R00`, `R01` and `N_numbers.py` are in English); this README, `REPRODUCE.md` and `ENVIRONMENT.md` are in English. Some comments begin with a short label for the step of the work they belong to (pipeline, review, planning); the labels carry no meaning for reuse. Reviews and re-reviews named in the comments (審査 in Japanese) were carried out by AI models or agents, not by people. 作成者 ("creator") in the comments and notes, as in 作成者の決め (a decision) or 作成者の指示 (an instruction), means the coordinating AI agent (Claude), not the author.

Directory and file names were translated from Japanese after the catalog was built. Some code comments still cite the earlier Japanese file names (the free-text notes in the tables were changed on 2026-12-20 to name the English files, or to say that a file is an internal record that is not included): `02_計画/` = `02_plan/`, `03_目録/` = `03_catalog/`, `05_再解析/` = `05_reanalysis/`, `*_目録.tsv` = `*_catalog.tsv`, `*_論文対応.tsv` = `*_paper_map.tsv`, `公開データ目録_v1.tsv` = `public_data_catalog_v1.tsv`, `02_領域の決め_全run_v1.tsv` = `02_region_calls_all_runs_v1.tsv`, `04_混在の分け_v1.tsv` = `04_mixed_run_split_v1.tsv`, `10_単位の表_v1*.tsv` = `10_unit_table_v1*.tsv`. The rename did not change any table content. The catalog's sha256 has changed since, with the edits listed in `REPRODUCE.md` (A2); the current value is given there.

Some code comments and free-text `notes` in the tables cite internal working records by path. These records are **not part of this release**: the re-analysis plan and its amendment log, review records, curation memos, working copies of papers and supplementary files, run logs, intermediate outputs (`05_reanalysis/out/…`), earlier versions of the unit table (`10_unit_table_v1.tsv` to `v1.2`), and cached downloads under `raw/` other than `raw/A_runs_*.tsv`. Code comments mark them as "internal record, not included". What the paper reports from them (the amendments, the audit and the reviews by AI models) is described in the paper itself. Such path citations in the `notes` inside the tables, and in the strings that `F_merge.py` writes into the catalog's `notes`, were replaced by public file names or by "internal record, not included" (`REPRODUCE.md`, A2).

## Quick start

See `REPRODUCE.md`. In short:

```bash
# run every command from the repository root
# 1. Rebuild the catalog from the curated inputs (no network; Python ≥3.10 standard library only)
(cd 03_catalog && python3 -I scripts/F_merge.py)
shasum -a 256 03_catalog/public_data_catalog_v1.tsv   # expect 1bee0ab6d0d897a8…

# 2. Re-count the paper's direction table and within-study comparisons (no network; seconds)
python3 -I 05_reanalysis/scripts/R01_recount_v1.py   # ends with "OK: all re-counted values match …"

# 3. Re-analysis environment (micromamba; no Homebrew needed)
bash 05_reanalysis/scripts/P01c_setup_env_v2.sh
```

## License

Code: Apache-2.0 (see `LICENSE`).

Data: see `LICENSE-DATA.md`. In short:

- **What we made** (curated annotations, `*_src`/`*_conf` columns, verdicts, BioProject ↔ paper tables, the variety map, region calls, unit table, summaries): CC BY 4.0.
- **Copies of public archive metadata** (INSDC: NCBI/ENA/DDBJ; NGDC GSA; MG-RAST), e.g. accessions, sample names, titles, BioSample attributes, file URLs and checksums, including `03_catalog/raw/A_runs_*.tsv` and `05_reanalysis/00_download_list_v1.tsv` except the columns that we assigned or computed (such as `assay`; listed in `LICENSE-DATA.md`): these are copies of public records and remain under the terms of the source archive. They are not relicensed by us. `LICENSE-DATA.md` lists the archive pages we read.
- Variety descriptions from World Coffee Research are not redistributed; see the WCR page linked in `wcr_url`.
- Reference databases are not redistributed; `P02_fetch_refs.py` downloads SILVA and UNITE (Fungi) from their publishers, and GTDB and UNITE for all eukaryotes are downloaded by hand, all under their own licenses.

## Citation

Please cite the dataset, this repository, the paper, and the original studies listed in the catalog's `papers` table.

- Repository: Yagi T. *AI agents annotate and audit processing methods in public coffee fermentation data* (code), version 1.0.1. Value Way Inc. https://github.com/Valueway-org/coffee-fermentation-atlas
- Dataset: Yagi T. *AI agents annotate and audit processing methods in public coffee fermentation data* (dataset). Value Way Inc. https://huggingface.co/datasets/valueway/coffee-fermentation-atlas
- Paper: preprint in preparation; the link will be added when it is posted

GitHub's "Cite this repository" button uses `CITATION.cff`.

## Use of AI

The analyses were carried out using Claude, an AI model developed by Anthropic, through Claude Code: searching archives, reading papers, building and auditing the catalog, re-analysis and drafting. Other models were used as checks: glm-5.3-flash as a second reader of 29 papers (its readings only flagged rows for re-checking), a separate Claude model for the re-count of the results, and models run through Codex for review of the results, the paper and these files (the last of the Codex reviews used gpt-6.3-astra). A Grok model (xAI) then reviewed later versions of both the paper and these files, and a Gemini model (Google) reviewed excerpts of one later version of the paper only. Anthropic was not involved in the design, analysis, interpretation or writing of this study and did not provide funding. Claude also drafted the definitions of the variables and the re-analysis plan. The author set the aim of the project, asked for models to be compared before the second reader was chosen, agreed with the general direction of the re-analysis plan and required that a separate agent criticise it before it was fixed, read earlier versions of the manuscript and asked for changes, decided how farm names and coordinates are released, made release conditional on a final review (which AI models carried out), and decided anything that involved money, external communication or publication. The author did not systematically check individual catalog readings against the source papers. The author is responsible for the design, decisions and text.
