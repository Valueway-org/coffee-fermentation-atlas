#!/bin/bash
# 再解析の道具の環境 v2（2026-12-19）。
# なぜ作り直すか：v1（env/amplicon・R 4.4.3・dada2 1.34.0 r44hb11b259_2）は、dada2.so が古い TBB の
# 記号（tbb::task::note_affinity）を求め、入っている tbb 2023.1.0 に無いので library(dada2) が読み込めない
# （logs/P01b_fix_biocdata.log）。bioconda の新しい dada2 1.38.0（R 4.5・tbb-devel 2022.3 に固定して作られた物）にする。
# v1 の環境は消さない（使わない印だけ）。brew は使わない（作成者の指示）。micromamba は既に有る物を使う。
set -euo pipefail
HERE="$(cd "$(dirname "$0")/.." && pwd)"
export MAMBA_ROOT_PREFIX="$HERE/env/mamba_root"
ENV="$HERE/env/amplicon2"

if [ ! -d "$ENV/conda-meta" ]; then
  micromamba create -y -p "$ENV" -c conda-forge -c bioconda --strict-channel-priority \
    python=3.12 cutadapt=5.2 "r-base=4.5" "bioconductor-dada2=1.38.0" r-jsonlite r-data.table pigz seqkit
fi
micromamba list -p "$ENV" > "$HERE/env/amplicon2_packages.txt"
micromamba env export -p "$ENV" --explicit > "$HERE/env/amplicon2_explicit.txt"
# 置き場の名前に # と日本語があり、env の中の shebang は動かない。python -m・Rscript の実体で呼ぶ
"$ENV/bin/python" -m cutadapt --version
"$ENV/bin/Rscript" -e 'cat(R.version.string, "\n")'
