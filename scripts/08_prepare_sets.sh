#!/usr/bin/env bash
# Alinha os conjuntos que faltam para os testes de parâmetros (python/10_parametros.py). Idempotente: salta o que já existe.
#   leituras aparadas e aparadas com Q >= 10 -> base NCBI do wf-16s
#   leituras brutas das seis bibliotecas de solo de 2025 -> SILVA 138.2 SSU NR99
set -euo pipefail
cd "$(dirname "$0")/.."
source config/params.sh
IMG=$(ls ~/.apptainer/nxf-cache/ontresearch-wf-metagenomics-*.img | head -1)
SOLO25="barcode01_2025 barcode02_2025 barcode03_2025 barcode04_2025 barcode06_2025 barcode07_2025"

bash scripts/05_align_set.sh results/upstream/aparado "$REF_DIR/$REF_FASTA" results/python/paf_aparado
bash scripts/05_align_set.sh results/upstream/aparado_q10 "$REF_DIR/$REF_FASTA" results/python/paf_aparado_q10

mkdir -p results/upstream/bruto results/upstream/bruto_solo25
for s in $SOLO25; do
  [ -s results/upstream/bruto/$s.fastq.gz ] || cat "$RAW_DIR/$s"/*.fastq.gz > results/upstream/bruto/$s.fastq.gz
  ln -sf ../bruto/$s.fastq.gz results/upstream/bruto_solo25/$s.fastq.gz
done
# o índice da SILVA ocupa 1,5 GB: faz-se uma vez para as seis bibliotecas e apaga-se no fim
if ! ls results/python/paf_silva/*.paf.gz >/dev/null 2>&1; then
  apptainer exec --bind "$PWD" "$IMG" minimap2 -x map-ont -t 4 -d results/upstream/silva.mmi refs/silva/silva_nr99_dna.fna.gz
  bash scripts/05_align_set.sh results/upstream/bruto_solo25 results/upstream/silva.mmi results/python/paf_silva
  rm -f results/upstream/silva.mmi
fi
