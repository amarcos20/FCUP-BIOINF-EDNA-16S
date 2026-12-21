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
| `results/` | saídas (no git só `results/python/`) |

Os FASTQ não fazem parte deste repositório. São esperados em `../SGM_26/all_samples/<amostra>/` (ver `config/params.sh`).

## Requisitos

Nextflow, Apptainer (ou Singularity), `curl` e `unzip`.

## Execução

```bash
bash scripts/00_download_db.sh
bash scripts/01_run_wf16s.sh
```

## Análise final (Makefile + Apptainer)

Requisitos: `make` e Apptainer. Os dados do curso são esperados em `../SGM_26/`.

```bash
make           # constrói a imagem e corre a análise, a estatística, as figuras e o artigo
make upstream  # base de dados e wf-16s (Nextflow, fora da imagem)
make paf       # alinhamentos para o varrimento de limiares
make variante  # downstream completo com leituras aparadas e janela de 1300-1600 pb
make veselovsky # leituras públicas de Veselovsky et al. 2025 (precisa de veselovsky/Table_S1.xlsx, fora do git)
make notebook  # notebooks/comparacao.ipynb executado e exportado para HTML (usa o Jupyter do anfitrião: NBBIN=.../bin)
make html      # article/artigo.html: o artigo numa página única, com figuras e tabelas embutidas
make clean     # apaga os marcadores, para correr tudo outra vez
```

A imagem (`container/edna.def`) instala as versões fixadas em `container/lock.txt`; `make lock` volta a resolvê-las a partir de `container/environment.yml`.

| Passo | Script | O que faz |
| --- | --- | --- |
| 1 | `python/01_fastq_qc.py`, `05_qc_figs.py` | leituras, comprimentos e qualidade por barcode |
| 2 | `python/02_downstream.py` | metadados, filtros, profundidade, diversidade, composição |
| 3 | `python/03_explore.py` | PERMANOVA, ANOSIM, PERMDISP, distâncias, rarefação, Mantel, SIMPER, comunidade simulada |
| 4 | `python/04_param_sweep.py` | identidade, cobertura e janela de comprimento a partir dos PAF |
| 5 | `python/08_scenarios.py` | uma tabela de contagens por cada escolha de análise |
| 6 | `analysis/stats.R` | vegan: validação de `edna.py`, NMDS e robustez das conclusões |
| 7 | `python/06_article_figs.py`, `07_workflow_fig.py`, `09_course_figs.py` | figuras |
| 8 | `python/10_parametros.py` | 45 testes de parâmetros (janela, aparagem, identidade, cobertura, filtro, SILVA, Emu) em `P1_parametros.tsv` |
| 9 | `python/11_variante_aparada.py` a `12_comparar_variante.py` | downstream completo em `results/variantes/aparada_1300_1600/` e comparação das 13 conclusões |
| 10 | `python/13_veselovsky_subamostra.py`, `14_veselovsky.py`, `analysis/veselovsky.R` | Veselovsky et al. 2025: subamostra de 6 500 leituras, análise completa e sorteios de 3 contra 3 (`V1`–`V8`) |
| 11 | `python/15_notebook.py`, `17_figuras_p_v.py` | caderno `notebooks/comparacao.ipynb` e figuras F8–F10 |
| 12 | `article/render.py` | artigo em DOCX e PDF |
| 13 | `python/18_artigo_html.py`, `article/artigo.css` | artigo em página única (`article/artigo.html`) |

`scripts/02_run_variant.sh <nome> [PARAM=valor ...]` corre o wf-16s com outros parâmetros. As tabelas ficam em `results/python/tables/` e as figuras em `results/python/figures/`. `article/assets/` não está no git (logótipo e imagem do modelo da UC).

### Que conclusões sobrevivem às escolhas de análise

Bibliotecas de solo de 2025, 3 contra 3; 52 cenários alternativos (`robustez_resumo.tsv`).

| Conclusão | Mantém-se |
| --- | --- |
| Pseudomonadota é o filo dominante na floresta e no jardim | 52 de 52 |
| Floresta/Jardim é a melhor das 10 partições (p exato = 0,1) | 50 de 52 |
| Shannon maior na floresta | 31 de 52 (não é uma conclusão fiável) |

### Parâmetros do upstream e comparação com Veselovsky et al. (2025)

- A janela de comprimento só conta em leituras brutas e estreitas (1300–1600 pb deixa passar cerca de 61 %); com leituras aparadas e Q ≥ 10 nada muda, e o downstream completo sobre elas não altera nenhuma das 13 conclusões comparadas.
- A identidade mínima, a base e o classificador mudam muito o perfil: Pseudomonadota vale 68 % com os parâmetros de referência e cerca de 44–47 % com identidade 80 %, SILVA ou Emu; Acidobacteriota sobe de 2,6 % para 13–15 %.
- A divisão Floresta/Jardim é a melhor das 10 partições em todos os testes com estatística. Com 3 contra 3 o p mínimo é 0,1.
- Nos dados públicos de Veselovsky et al. (reprocessados com os mesmos parâmetros e subamostrados a 6 500 leituras), sorteios de 3 amostras independentes contra 3 dão a divisão verdadeira como melhor partição em quase 100 % dos sorteios entre solos e em cerca de 10 % no controlo dentro do solo. O R² de 2025 (0,48) está dentro da gama dos sorteios.
- Tudo está em `notebooks/comparacao.html`, que lê as tabelas `P1_*` e `V*` e corre em poucos minutos.

### O que se verificou

- **O upstream é reproduzível.** Uma corrida limpa do wf-16s v1.6.1 com `MIN_LEN=800 MAX_LEN=2000` (os valores do commit inicial) dá uma tabela de contagens idêntica à tabela original de contagens do curso nas 21 colunas (validação, fora do artigo).
- **A janela de comprimento conta.** As leituras brutas de 2025 medem cerca de 1,6 kb com os adaptadores (cerca de 1,47 kb depois de aparadas). Uma janela de 1000-1500 pb, testada no início, só deixava passar 4-11 % das leituras e nela os solos não se separavam. `config/params.sh` usa 800-2000.
- **O limiar de identidade do wf-16s não conta indels** (correspondências / (correspondências + substituições)). Com essa definição, a reclassificação a partir dos PAF reproduz o wf-16s a 0,1-0,5 % (e, numa corrida com identidade 90 e cobertura 70, 76,6 % contra 76,5 %); com identidade que conta indels, a fração classificada a 95 % cai de 34 % para 18 %.
- Seis das dez bibliotecas de 2026 têm menos de 100 leituras (cinco com 10 ou menos), sem relação com a concentração ou a pureza do DNA da folha de metadados.
- Com 3 réplicas por grupo, a PERMANOVA não pode dar p < 0,1 em 2025 (10 partições distintas dos rótulos).
- Estas leituras estão afetadas por pseudo-replicação em 2026 (as bibliotecas de 10 e 20 ng são da mesma amostra); a PERMANOVA com uma biblioteca por amostra (n = 9) dá R² = 0,26 e p = 0,033.

## Lições

- **Reproduzir o upstream antes de o estender.** Só depois de a corrida limpa do wf-16s dar a tabela de contagens idêntica à tabela original do curso (21 colunas) fez sentido mexer em parâmetros.
- **Os parâmetros por omissão são decisões, não factos.** A janela de comprimento, a identidade e a cobertura mudam a fração classificada. Guardar os alinhamentos (PAF) transformou um varrimento de dias em segundos, e o que mostrou que o limiar de identidade do wf-16s não conta indels.
- **O desenho experimental limita mais do que o método.** Com 3 réplicas por grupo a PERMANOVA não consegue p < 0,1, e as bibliotecas de 10 e 20 ng da mesma amostra são pseudo-replicação. Contá-las como independentes dá confiança que os dados não têm.
- **A profundidade é um resultado, não um detalhe.** Seis das dez bibliotecas de 2026 têm menos de 100 leituras, sem relação com a concentração ou a pureza do DNA. Ver o QC antes de interpretar a ecologia evita explicar com biologia o que é falha de biblioteca.
- **Escrever os testes de permutação à mão ensina o que cada um mede**: a PERMANOVA testa diferença de centro, o PERMDISP diferença de dispersão, e podem discordar.

## Próximos passos

1. **Desenho:** repetir as bibliotecas com poucas leituras e planear pelo menos 5 réplicas biológicas por grupo, com uma biblioteca por amostra.
2. **Mais classificadores e bases:** o Emu e a SILVA já estão testados; falta o GTDB.
3. **Medir o viés do classificador:** sequenciar uma comunidade-modelo (mock community) de composição conhecida com o mesmo kit e ver o que o minimap2 e a base do NCBI recuperam ao nível do género.
4. **Número de cópias do 16S:** corrigir as abundâncias relativas por cópias do gene (por exemplo com o rrnDB) e ver se as conclusões se mantêm.

