# Parâmetros do relatório EPI2ME (wf-16s v1.6.1). Os scripts fazem "source" deste ficheiro.
RAW_DIR=../SGM_26/all_samples
REF_DIR=refs
OUT_DIR=results

MIN_LEN=800
MAX_LEN=2000
MIN_IDENTITY=95
MIN_REF_COVERAGE=90
TAX_RANK=G

DB_URL=https://ont-open-data.s3.amazonaws.com/workflow-databases/wf-metagenomics-dbs/ncbi_16s_18s
REF_FASTA=ncbi_targeted_loci_16s_18s.fna
REF2TAXID=ref2taxid.targloci.tsv
TAXDUMP=new_taxdump_2025-01-01.zip
