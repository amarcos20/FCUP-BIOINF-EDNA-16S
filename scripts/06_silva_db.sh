#!/usr/bin/env bash
# Descarrega a SILVA 138.2 SSU Ref NR99, troca U por T e escreve a tabela acessão -> género/filo (refs/silva/).
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p refs/silva; cd refs/silva
F=SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz
[ -s $F ] || curl -sS -O https://www.arb-silva.de/fileadmin/silva_databases/release_138_2/Exports/$F
[ -s silva_nr99_dna.fna.gz ] || zcat $F | awk '/^>/{print;next}{gsub("U","T");print}' | gzip > silva_nr99_dna.fna.gz
[ -s acc2tax.tsv ] || zcat $F | grep '>' | python3 -I ../../python/silva_acc2tax.py > acc2tax.tsv
