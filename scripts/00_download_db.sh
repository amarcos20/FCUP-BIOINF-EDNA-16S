#!/usr/bin/env bash
# Descarrega a base de dados NCBI 16S/18S usada pelo wf-16s.
set -euo pipefail
cd "$(dirname "$0")/.."
source config/params.sh

mkdir -p "$REF_DIR/taxonomy"
for f in "$REF_FASTA" "$REF2TAXID" "$TAXDUMP"; do
    [[ -s "$REF_DIR/$f" ]] && continue
    curl -fsSL --retry 3 -o "$REF_DIR/$f.part" "$DB_URL/$f"
    mv "$REF_DIR/$f.part" "$REF_DIR/$f"
done

# O taxonkit só precisa destes quatro ficheiros do taxdump
unzip -o -q "$REF_DIR/$TAXDUMP" names.dmp nodes.dmp merged.dmp delnodes.dmp -d "$REF_DIR/taxonomy"
(cd "$REF_DIR" && sha256sum "$REF_FASTA" "$REF2TAXID" "$TAXDUMP" > checksums.sha256)
