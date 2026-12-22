#!/usr/bin/env bash
# Tira do caminho os intermédios de 2026 feitos com outra versão do SGM_26. Os scripts 03, 04 e 05 saltam o que já existe, por isso
# sem isto ficariam alinhamentos antigos ao lado de contagens novas. Não apaga nada: move para uma pasta fora do repositório.
# Uso: bash scripts/10_limpar_2026.sh            só lista
#      bash scripts/10_limpar_2026.sh --mover    move e invalida os carimbos do make que dependem deles
# Os ficheiros de 2025, SILVA, Emu e Veselovsky ficam onde estão.
set -euo pipefail
cd "$(dirname "$0")/.."
source config/params.sh
atual=$(git -C ../SGM_26 rev-parse HEAD)
if [ "$atual" != "$SGM26_COMMIT" ]; then
  echo "ERRO: ../SGM_26 está em ${atual:0:7} e devia estar em ${SGM26_COMMIT:0:7} (config/params.sh)." >&2; exit 1
fi
mapfile -t F < <(find results/python results/upstream -type f \
  \( -name '*_2026.paf.gz' -o -name '*_2026.fastq.gz' -o -name '*_2026.raw.fastq' -o -name '*_2026.trim.fastq' -o -name 'porechop_*_2026.log' -o -name 'chopper_*_2026.log' \) 2>/dev/null | sort)
# comprimentos de todas as bibliotecas: os scripts 01 e 04 voltam a escrevê-los por inteiro
for f in results/python/read_lengths.npz results/upstream/aparado/lengths.tsv results/upstream/aparado_q10/lengths.tsv; do
  if [ -e "$f" ]; then F+=("$f"); fi
done
if [ ${#F[@]} -eq 0 ]; then echo "Não há intermédios de 2026."; exit 0; fi
printf '%s\n' "${F[@]}"
if [ "${1:-}" != "--mover" ]; then echo "(${#F[@]} ficheiros; corre com --mover para os mover)"; exit 0; fi
B="../backup_intermedios_2026_$(date +%Y%m%d_%H%M%S)"
for f in "${F[@]}"; do mkdir -p "$B/$(dirname "$f")"; mv "$f" "$B/$f"; done
rm -f .stamps/qc .stamps/paf .stamps/sets
echo "${#F[@]} ficheiros movidos para $B"
