#!/usr/bin/env bash
# Alinha as subamostras (Veselovsky e as nossas) à base NCBI do wf-16s, com as opções de 03_minimap_paf.sh
# (minimap2 -cx map-ont --secondary=no). As bibliotecas que faltam dividem-se por G grupos que correm em paralelo; em cada grupo
# todas as leituras vão numa só chamada (o índice carrega uma vez): cada leitura leva o prefixo "<biblioteca>|" no nome e o PAF
# divide-se por biblioteca no fim. Escreve num diretório temporário e só move para o destino quando o grupo acaba. Idempotente.
set -euo pipefail
cd "$(dirname "$0")/.."
source config/params.sh
N=${1:-6500}
G=${G:-3}
T=${T:-5}
IMG=$(ls ~/.apptainer/nxf-cache/ontresearch-wf-metagenomics-*.img | head -1)

grupo() {   # $1 = pasta dos FASTQ, $2 = pasta de saída, $3 = nº do grupo, resto = bibliotecas
  local IN=$1 OUT=$2 K=$3; shift 3
  local TMP="$OUT/.tmp$K"; rm -rf "$TMP"; mkdir -p "$TMP"
  for s in "$@"; do
    zcat "$IN/$s.fastq.gz" | awk -v s="$s" 'NR%4==1{print "@" s "|" substr($0,2); next}{print}'
  done | apptainer exec --bind "$PWD" "$IMG" \
      minimap2 -cx map-ont -t "$T" --secondary=no -K 200M "$REF_DIR/$REF_FASTA" - 2>/dev/null \
    | awk -F'\t' -v out="$TMP" 'BEGIN{OFS="\t"} {i=index($1,"|"); lib=substr($1,1,i-1); $1=substr($1,i+1); print | ("gzip > " out "/" lib ".paf.gz")}'
  for s in "$@"; do [ -e "$TMP/$s.paf.gz" ] || : > "$TMP/$s.paf.gz"; done   # biblioteca sem nenhum alinhamento
  mv "$TMP"/*.paf.gz "$OUT"/ && rmdir "$TMP"
  echo "$OUT: grupo $K feito ($# bibliotecas)"
}

alinhar() {   # $1 = pasta dos FASTQ, $2 = pasta de saída dos PAF
  local IN=$1 OUT=$2 faltam=()
  mkdir -p "$OUT"
  for f in "$IN"/*.fastq.gz; do s=$(basename "$f" .fastq.gz); [ -e "$OUT/$s.paf.gz" ] || faltam+=("$s"); done
  [ ${#faltam[@]} -eq 0 ] && { echo "$OUT: PAF já feitos"; return; }
  local k
  for k in $(seq 0 $((G - 1))); do
    local lote=(); local i
    for i in "${!faltam[@]}"; do [ $((i % G)) -eq "$k" ] && lote+=("${faltam[$i]}"); done
    [ ${#lote[@]} -gt 0 ] && grupo "$IN" "$OUT" "$k" "${lote[@]}" &
  done
  wait
}
alinhar results/veselovsky/sub$N results/python/paf_ves$N
alinhar results/upstream/sub$N results/python/paf_nossas$N
echo "feito: $(ls results/python/paf_ves$N | wc -l) PAF de Veselovsky e $(ls results/python/paf_nossas$N | wc -l) nossos"
