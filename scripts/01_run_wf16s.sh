#!/usr/bin/env bash
# Corre o workflow EPI2ME wf-16s v1.6.1 com os parâmetros do relatório de referência.
set -euo pipefail
cd "$(dirname "$0")/.."
source config/params.sh

# O 16S completo mede cerca de 1,5 kb. Uma janela mais estreita do que 800-2000 descarta quase todas as
# leituras (as leituras brutas medem cerca de 1,6 kb com os adaptadores), por isso avisa-se em vez de correr em silêncio.
if [ "$MIN_LEN" -gt 800 ] || [ "$MAX_LEN" -lt 2000 ]; then
    echo "AVISO: janela de comprimento ${MIN_LEN}-${MAX_LEN} pb, mais estreita do que 800-2000. Ver README (O que se verificou)." >&2
    sleep 5
fi

export NXF_SYNTAX_PARSER=v1   # o workflow é anterior ao parser novo do Nextflow
export NXF_SINGULARITY_CACHEDIR="$HOME/.apptainer/nxf-cache"

nextflow run epi2me-labs/wf-16s -r v1.6.1 \
    -profile singularity \
    -c config/local.config \
    -work-dir work \
    -resume \
    --fastq "$RAW_DIR" \
    --classifier minimap2 \
    --reference "$REF_DIR/$REF_FASTA" \
    --ref2taxid "$REF_DIR/$REF2TAXID" \
    --taxonomy "$REF_DIR/taxonomy" \
    --min_len "$MIN_LEN" --max_len "$MAX_LEN" \
    --min_percent_identity "$MIN_IDENTITY" \
    --min_ref_coverage "$MIN_REF_COVERAGE" \
    --taxonomic_rank "$TAX_RANK" \
    --abundance_threshold 1 \
    --threads 4 \
    --igv \
    --out_dir "$OUT_DIR/wf-16s"
