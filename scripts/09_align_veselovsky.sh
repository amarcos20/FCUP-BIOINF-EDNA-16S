#!/usr/bin/env bash
# Alinha as subamostras (Veselovsky e as nossas) à base NCBI do wf-16s, com as opções de 03_minimap_paf.sh.
# O índice constrói-se uma vez (-x map-ont) e apaga-se no fim. Idempotente.
set -euo pipefail
cd "$(dirname "$0")/.."
source config/params.sh
N=${1:-6500}
IMG=$(ls ~/.apptainer/nxf-cache/ontresearch-wf-metagenomics-*.img | head -1)
MMI=results/upstream/ncbi.mmi
V=results/veselovsky/sub$N; M=results/upstream/sub$N
if ls results/python/paf_ves$N/*.paf.gz >/dev/null 2>&1 && ls results/python/paf_nossas$N/*.paf.gz >/dev/null 2>&1; then
  [ "$(ls results/python/paf_ves$N | wc -l)" -ge 48 ] && [ "$(ls results/python/paf_nossas$N | wc -l)" -ge 6 ] && { echo "PAF já feitos"; exit 0; }
fi
apptainer exec --bind "$PWD" "$IMG" minimap2 -x map-ont -t 4 -d $MMI "$REF_DIR/$REF_FASTA"
bash scripts/05_align_set.sh $V $MMI results/python/paf_ves$N
bash scripts/05_align_set.sh $M $MMI results/python/paf_nossas$N
rm -f $MMI
