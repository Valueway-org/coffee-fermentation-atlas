#!/bin/bash
# DL_07: sra-tools をプロジェクトの下の micromamba の環境（env/sra）に入れる。brew は使わない。
set -euo pipefail
BASE="$(cd "$(dirname "$0")/.." && pwd)"
export MAMBA_ROOT_PREFIX="$BASE/env/mamba_root"
mkdir -p "$BASE/logs"
micromamba create -y -p "$BASE/env/sra" -c conda-forge -c bioconda --strict-channel-priority sra-tools pigz > "$BASE/logs/DL_07_setup_sra.log" 2>&1
micromamba list -p "$BASE/env/sra" --explicit --md5 > "$BASE/env/sra_explicit.txt"
"$BASE/env/sra/bin/fasterq-dump" --version
