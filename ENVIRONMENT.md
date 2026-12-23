# Environment versions (v1)

Recorded 2026-12-19 on macOS (arm64). Exact pinned builds are in `05_reanalysis/env/*_explicit.txt` (conda explicit spec); `amplicon2_packages.txt` is a readable list of the packages of `env/amplicon2`.

## Catalog build (`03_catalog/scripts`)

| Tool | Version | Note |
|---|---|---|
| Python | 3.15.2 (system) | standard library only (`csv`, `json`, `urllib`, `xml`, …); any Python ≥3.10 should work |

## Re-analysis environment `env/amplicon2` (micromamba; conda-forge + bioconda, strict channel priority)

| Package | Version (build) |
|---|---|
| python | 3.12.16 |
| r-base | 4.5.3 |
| bioconductor-dada2 | 1.38.0 (r45h97584a2_0) |
| bioconductor-biostrings | 2.78.0 |
| bioconductor-shortread | 1.68.0 |
| cutadapt | 5.2 |
| seqkit | 2.14.0 |
| r-data.table | 1.18.6.1 |
| r-jsonlite | 2.0.0 |
| r-ggplot2 | 4.0.5 |
| pigz | 2.8 |
| curl | 8.24.0 |

Why v2: the earlier environment (R 4.4.3, dada2 1.34.0) could not load `dada2.so` against the installed TBB; dada2 1.38.0 for R 4.5 fixes it (see the header of `P01c_setup_env_v2.sh`).

## Download environment `env/sra`

| Package | Version |
|---|---|
| sra-tools | 3.4.1 |
| curl | 8.21.0 |
| pigz | 2.8 |

## Reference databases (not redistributed; `P02_fetch_refs.py` fetches SILVA and UNITE Fungi, the other two are downloaded by hand)

| Marker | Database | Version | Source |
|---|---|---|---|
| 16S (main) | SILVA nr99 toGenus trainset (DADA2) | 138.2 | Zenodo 14169026 |
| 16S (secondary) | GTDB bac120_arc53 SSU (genus) | r220 | Zenodo 13984843 |
| ITS | UNITE general FASTA, Fungi, dynamic | 10.2 (2026-11-20) | UNITE |
| ITS (kingdom check) | UNITE general FASTA, all eukaryotes, dynamic | 10.2 (2026-11-20) | UNITE |

sha256 of the first three: `05_reanalysis/ref/00_reference_db_versions.tsv` (UNITE for all eukaryotes is not in this table).
