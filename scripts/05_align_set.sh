#!/usr/bin/env bash
# Alinha um conjunto de leituras a uma base de referência, com as opções de 03_minimap_paf.sh, e guarda o PAF.
# Uso: bash scripts/05_align_set.sh <fastq_dir> <ref_fasta> <pasta_de_saída_dos_PAF>
set -euo pipefail
cd "$(dirname "$0")/.."
IN=$1; REF=$2; OUT=$3
IMG=$(ls ~/.apptainer/nxf-cache/ontresearch-wf-metagenomics-*.img | head -1)
mkdir -p "$OUT"
for f in "$IN"/*.fastq.gz; do
  s=$(basename "$f" .fastq.gz); out="$OUT/$s.paf.gz"
  [ -s "$out" ] && continue
  zcat "$f" | apptainer exec --bind "$PWD" "$IMG" \
     minimap2 -cx map-ont -t 4 --secondary=no -K 200M "$REF" - 2>/dev/null | gzip > "$out"
  echo "$s done"
done
