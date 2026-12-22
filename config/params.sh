# Parâmetros do relatório EPI2ME (wf-16s v1.6.1). Os scripts fazem "source" deste ficheiro.
RAW_DIR=../SGM_26/all_samples
REF_DIR=refs
OUT_DIR=results

MIN_LEN=800
MAX_LEN=2000
MIN_IDENTITY=95
MIN_REF_COVERAGE=90
TAX_RANK=G

# Versão dos dados do curso (https://github.com/pascoalf/SGM_26). O refs/sgm26.sha256 guarda os hashes dos ficheiros usados.
SGM26_COMMIT=59a27f09735d9819b3630248a9b7a4c29933da07
# Leituras retidas (género, >= 2 leituras) para uma biblioteca de solo entrar em diversidade, distâncias, NMDS, PERMANOVA e composição.
# É lido pelo Python (edna.py) e pelo R (analysis/*.R): muda-se só aqui.
MIN_RETIDAS=100

DB_URL=https://ont-open-data.s3.amazonaws.com/workflow-databases/wf-metagenomics-dbs/ncbi_16s_18s
REF_FASTA=ncbi_targeted_loci_16s_18s.fna
REF2TAXID=ref2taxid.targloci.tsv
TAXDUMP=new_taxdump_2025-01-01.zip
