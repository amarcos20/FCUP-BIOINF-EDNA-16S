#!/usr/bin/env bash
# Corre o wf-16s com parâmetros alterados, sem tocar em config/params.sh.
# Uso: bash scripts/02_run_variant.sh <nome> [MIN_LEN=800 MAX_LEN=2000 MIN_IDENTITY=95 MIN_REF_COVERAGE=90 TAX_RANK=G]
# Saída em results/variants/<nome>/
set -euo pipefail
cd "$(dirname "$0")/.."
source config/params.sh
NAME=$1; shift
for kv in "$@"; do export "$kv"; done   # sobrepõe parâmetros

export NXF_SYNTAX_PARSER=v1
export NXF_SINGULARITY_CACHEDIR="$HOME/.apptainer/nxf-cache"
mkdir -p "results/variants/$NAME"
nextflow run epi2me-labs/wf-16s -r v1.6.1 -profile singularity -c config/local.config \
    -work-dir "work/$NAME" -resume \
    --fastq "$RAW_DIR" --classifier minimap2 \
    --reference "$REF_DIR/$REF_FASTA" --ref2taxid "$REF_DIR/$REF2TAXID" --taxonomy "$REF_DIR/taxonomy" \
    --min_len "$MIN_LEN" --max_len "$MAX_LEN" \
    --min_percent_identity "$MIN_IDENTITY" --min_ref_coverage "$MIN_REF_COVERAGE" \
    --taxonomic_rank "$TAX_RANK" --abundance_threshold 1 --threads 4 \
    --out_dir "results/variants/$NAME"
