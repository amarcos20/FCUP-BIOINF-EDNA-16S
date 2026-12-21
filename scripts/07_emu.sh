#!/usr/bin/env bash
# Emu 3.6.2 com a mesma base NCBI do wf-16s (convertida por python/emu_prep.py).
# Entrada: as leituras brutas na janela 800-2000 pb, como na referência, para isolar o efeito do classificador.
# O Emu não usa os limiares de 95 % de identidade e 90 % de cobertura: estima abundâncias por máxima verosimilhança.
set -euo pipefail
cd "$(dirname "$0")/.."
export PATH="$HOME/miniconda3/envs/edna-upstream/bin:$PATH"
O=results/upstream
[ -d $O/emu_db/ncbi16s18s ] || { python3 -I python/emu_prep.py refs $O/emu_db
  emu build-database $O/emu_db/ncbi16s18s --sequences $O/emu_db/ref.fna --seq2tax $O/emu_db/seq2tax.tsv --ncbi-taxonomy refs/taxonomy; }
mkdir -p $O/bruto_800_2000 $O/emu
for s in ${@:-barcode01_2025 barcode02_2025 barcode03_2025 barcode04_2025 barcode06_2025 barcode07_2025}; do
  [ -s $O/emu/${s}_rel-abundance.tsv ] && continue
  chopper --minlength 800 --maxlength 2000 --threads 4 -i $O/bruto/$s.fastq.gz 2>/dev/null | gzip > $O/bruto_800_2000/$s.fastq.gz
  emu abundance $O/bruto_800_2000/$s.fastq.gz --db $O/emu_db/ncbi16s18s --type map-ont --threads 4 \
      --min-abundance 0 --keep-counts --output-unclassified --output-dir $O/emu --output-basename $s
  echo "$s done"
done
