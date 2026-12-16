#!/usr/bin/env bash
# Alinha todas as leituras (sem filtro de comprimento) à base NCBI 16S/18S e guarda o PAF (alinhamento primário).
# Usa o minimap2 da imagem do wf-16s. Serve para varrer limiares de identidade/cobertura em Python
# sem repetir o alinhamento (python/04_param_sweep.py).
set -euo pipefail
cd "$(dirname "$0")/.."
source config/params.sh
IMG=$(ls ~/.apptainer/nxf-cache/ontresearch-wf-metagenomics-*.img | head -1)
mkdir -p results/python/paf
for d in "$RAW_DIR"/*/; do
  s=$(basename "$d"); out="results/python/paf/$s.paf.gz"
  [ -s "$out" ] && continue
  ls "$d"*.fastq.gz >/dev/null 2>&1 || continue
  zcat "$d"*.fastq.gz | apptainer exec --bind "$PWD" "$IMG" \
     minimap2 -cx map-ont -t 4 --secondary=no -K 200M "$REF_DIR/$REF_FASTA" - 2>/dev/null | gzip > "$out"
  echo "$s done"
done
