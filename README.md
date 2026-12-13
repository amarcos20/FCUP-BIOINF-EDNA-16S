# Microbiomas do solo por 16S (Nanopore)

Análise de sequências 16S de solo (2025 e 2026), das reads à ecologia da comunidade.
O upstream usa o workflow EPI2ME [wf-16s](https://github.com/epi2me-labs/wf-16s) v1.6.1, corrido na linha de comandos com Nextflow.

## Kits e plataforma

- **DNeasy PowerSoil Pro Kit** (Qiagen) para a extração de DNA genómico do solo.
- **Qubit 1X dsDNA HS Assay Kit** (Thermo Fisher Scientific) para quantificação de DNA com deteção de dsDNA de alta sensibilidade.
- **Rapid Sequencing DNA - 16S Barcoding Kit 24 V14** (Oxford Nanopore Technologies, **SQK-16S114.24**) para amplificação/barcoding do 16S completo e sequenciação em dispositivos MinION/GridION.

O diagrama do fluxo laboratorial e bioinformático está em `article/assets/F0_fluxo_trabalho.png` e é incluído no artigo.

Uma nota de arquitetura a preto e branco, com o fluxo de análise e a justificação de cada etapa, está em [`ARCHITECTURE.pdf`](ARCHITECTURE.pdf).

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

## Análise a jusante e sensibilidade dos parâmetros (Python)

Réplica em Python do guião de R da aula e extensões. Ambiente: `python -m venv .venv && .venv/bin/pip install -r python/requirements.txt`.
Corre-se a partir da raiz do repositório, por esta ordem:

| Passo | Script | O que faz |
| --- | --- | --- |
| 1 | `python/01_fastq_qc.py` | leituras, comprimentos e qualidade por barcode, diretamente dos FASTQ |
| 2 | `scripts/02_run_variant.sh <nome> [PARAM=valor ...]` | corre o wf-16s com parâmetros alterados, sem tocar em `config/params.sh` (saída em `results/variants/<nome>/`) |
| 3 | `scripts/03_minimap_paf.sh` | alinha todas as leituras uma vez (minimap2 da imagem do wf-16s) e guarda os PAF |
| 4 | `python/02_downstream.py` | metadados, filtros, profundidade, diversidade alfa e beta (Bray, NMDS), composição |
| 5 | `python/03_explore.py` | extensões: PERMANOVA/ANOSIM/PERMDISP, 4 distâncias x 5 níveis taxonómicos, sensibilidade ao filtro de abundância, rarefação, efeito do ano e do DNA, Mantel, SIMPER, taxa diferenciais, comunidade simulada |
| 6 | `python/04_param_sweep.py` | varrimento de identidade, cobertura e janela de comprimento a partir dos PAF |
| 7 | `python/05_qc_figs.py`, `python/06_article_figs.py` | figuras |
| 8 | `article/render.py` | gera o artigo (DOCX e PDF) a partir de `article/content.py` |

`python/edna.py` tem as funções partilhadas (metadados, filtros, diversidade, distâncias, PCoA, NMDS, PERMANOVA, PERMDISP, ANOSIM, Mantel, Benjamini-Hochberg).
As tabelas ficam em `results/python/tables/` e as figuras em `results/python/figures/`. `article/assets/` não está no git (logótipo e imagem do modelo da UC).

### O que se verificou

- **O upstream é reproduzível.** Uma corrida limpa do wf-16s v1.6.1 com `MIN_LEN=800 MAX_LEN=2000` (os valores do commit inicial) dá uma tabela de contagens idêntica à da aula nas 21 colunas.
- **A janela 1000-1500 pb estraga a análise.** `config/params.sh` no diretório de trabalho está com 1000-1500, que só deixa passar 4-11 % das leituras de 2025 (medem cerca de 1,6 kb) e classifica 0,5 % delas. Confirma o valor pretendido antes de voltar a correr `01_run_wf16s.sh`.
- **O limiar de identidade do wf-16s não conta indels** (correspondências / (correspondências + substituições)). Com essa definição, a reclassificação a partir dos PAF reproduz o wf-16s a 0,1-0,5 % (e, numa corrida com identidade 90 e cobertura 70, 76,6 % contra 76,5 %); com identidade que conta indels, a fração classificada a 95 % cai de 34 % para 18 %.
- Seis das dez bibliotecas de 2026 têm menos de 100 leituras (cinco com 10 ou menos), sem relação com a concentração ou a pureza do DNA da folha de metadados.
- Com 3 réplicas por grupo, a PERMANOVA não pode dar p < 0,1 em 2025 (10 partições distintas dos rótulos).
- Estas leituras estão afetadas por pseudo-replicação em 2026 (as bibliotecas de 10 e 20 ng são da mesma amostra); a PERMANOVA com uma biblioteca por amostra (n = 9) dá R² = 0,26 e p = 0,033.

## O que aprendi

- **Reproduzir o upstream antes de o estender.** Só depois de a corrida limpa do wf-16s dar a tabela de contagens idêntica à da aula (21 colunas) fez sentido mexer em parâmetros.
- **Os parâmetros por omissão são decisões, não factos.** A janela de comprimento, a identidade e a cobertura mudam a fração classificada. Guardar os alinhamentos (PAF) transformou um varrimento de dias em segundos, e foi assim que se viu que o limiar de identidade do wf-16s não conta indels.
- **O desenho experimental limita mais do que o método.** Com 3 réplicas por grupo a PERMANOVA não consegue p < 0,1, e as bibliotecas de 10 e 20 ng da mesma amostra são pseudo-replicação. Contá-las como independentes dá confiança que os dados não têm.
- **A profundidade é um resultado, não um detalhe.** Seis das dez bibliotecas de 2026 têm menos de 100 leituras, sem relação com a concentração ou a pureza do DNA. Ver o QC antes de interpretar a ecologia evita explicar com biologia o que é falha de biblioteca.
- **Escrever os testes de permutação à mão ensina o que cada um mede**: a PERMANOVA testa diferença de centro, o PERMDISP diferença de dispersão, e podem discordar.

## Próximos passos

1. **Desenho:** repetir as bibliotecas com poucas leituras e planear pelo menos 5 réplicas biológicas por grupo, com uma biblioteca por amostra.
2. **Validar `edna.py`:** correr a PERMANOVA, o PERMDISP e o ANOSIM no `vegan` (R) com os mesmos dados e distâncias, e comparar os valores. As funções foram escritas à mão e ainda não foram verificadas contra uma implementação de referência.
3. **Medir o viés do classificador:** sequenciar uma comunidade-modelo (mock community) de composição conhecida com o mesmo kit e ver o que o minimap2 e a base do NCBI recuperam ao nível do género.
4. **Número de cópias do 16S:** corrigir as abundâncias relativas por cópias do gene (por exemplo com o rrnDB) e ver se as conclusões se mantêm.
5. **Um só comando:** juntar os passos 02-07 num Makefile ou Snakemake, como já acontece com o upstream.
6. **Manuscrito:** terminar o artigo com os limites acima escritos de forma explícita.
