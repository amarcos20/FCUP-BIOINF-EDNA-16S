#!/usr/bin/env bash
# Apara adaptadores e barcodes com o Porechop 0.2.4 e, num segundo conjunto, filtra por Q >= 10 com o Chopper.
# Saídas: results/upstream/{aparado,aparado_q10}/<biblioteca>.fastq.gz e lengths.tsv (comprimento por leitura).
# Ambiente: conda env "edna-upstream" (porechop 0.2.4, chopper 0.15.0, emu 3.6.2, minimap2).
set -euo pipefail
cd "$(dirname "$0")/.."
source config/params.sh
export PATH="$HOME/miniconda3/envs/edna-upstream/bin:$PATH"
O=results/upstream
mkdir -p $O/aparado $O/aparado_q10 $O/logs
for d in "$RAW_DIR"/*/; do
  s=$(basename "$d")
  ls "$d"*.fastq.gz >/dev/null 2>&1 || continue
  [ -s $O/aparado_q10/$s.fastq.gz ] && continue
  zcat "$d"*.fastq.gz > $O/$s.raw.fastq
  porechop -i $O/$s.raw.fastq -o $O/$s.trim.fastq -t 4 > $O/logs/porechop_$s.log 2>&1
  gzip -c $O/$s.trim.fastq > $O/aparado/$s.fastq.gz
  chopper -q 10 --threads 4 -i $O/$s.trim.fastq 2> $O/logs/chopper_$s.log | gzip > $O/aparado_q10/$s.fastq.gz
  rm -f $O/$s.raw.fastq $O/$s.trim.fastq
  echo "$s done"
done
# comprimento de cada leitura (para a % que passa a janela, incluindo as que não alinham)
for set in aparado aparado_q10; do
  for f in $O/$set/*.fastq.gz; do
    s=$(basename "$f" .fastq.gz)
    zcat "$f" | awk -v s="$s" 'NR%4==1{id=substr($1,2)} NR%4==2{print s"\t"id"\t"length($0)}'
  done > $O/$set/lengths.tsv
done
