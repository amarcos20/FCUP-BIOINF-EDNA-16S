# Microbiomas do solo por 16S (Nanopore)

Análise de sequências 16S de solo (2025 e 2026), das reads à ecologia da comunidade.
O upstream usa o workflow EPI2ME [wf-16s](https://github.com/epi2me-labs/wf-16s) v1.6.1, corrido na linha de comandos com Nextflow.

## Estrutura

| Caminho | Conteúdo |
| --- | --- |
| `config/params.sh` | parâmetros da análise |
| `config/local.config` | limites de memória e CPU da máquina |
| `scripts/` | download da base de dados e execução do workflow |
| `refs/` | base de dados NCBI 16S/18S (fora do git, exceto os checksums) |
| `results/` | saídas (fora do git) |

Os FASTQ não fazem parte deste repositório. São esperados em `../SGM_26/all_samples/<amostra>/` (ver `config/params.sh`).

## Requisitos

Nextflow, Apptainer (ou Singularity), `curl` e `unzip`.

## Execução

```bash
bash scripts/00_download_db.sh
bash scripts/01_run_wf16s.sh
```
