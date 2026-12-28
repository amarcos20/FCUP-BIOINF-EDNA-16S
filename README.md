# Microbiomas do solo por 16S (Nanopore)

Análise de sequências 16S de solo (2025 e 2026), das reads à ecologia da comunidade.
O upstream usa o workflow EPI2ME [wf-16s](https://github.com/epi2me-labs/wf-16s) v1.6.1, corrido na linha de comandos com Nextflow.

## Kits e plataforma

- **DNeasy PowerSoil Pro Kit** (Qiagen) para a extração de DNA genómico do solo.
- **Qubit 1X dsDNA HS Assay Kit** (Thermo Fisher Scientific) para quantificação de DNA com deteção de dsDNA de alta sensibilidade.
- **Rapid Sequencing DNA - 16S Barcoding Kit 24 V14** (Oxford Nanopore Technologies, **SQK-16S114.24**) para amplificação/barcoding do 16S completo e sequenciação em dispositivos MinION/GridION.

O diagrama do fluxo laboratorial e bioinformático está em `article/assets/F0_fluxo_trabalho.png` e é incluído no artigo.

Uma versão anterior do artigo (v4, Word) está em [`artigo_final/Artigo_eDNA_16S_final_v4.docx`](artigo_final/Artigo_eDNA_16S_final_v4.docx) e em [PDF](artigo_final/Artigo_eDNA_16S_final_v4.pdf). Os ficheiros `article/relatorio_edna_16s.*` são a versão gerada automaticamente por `article/render.py`.

O artigo (v11) pode ser lido em https://amarcos20.github.io/FCUP-BIOINF-EDNA-16S/ ([PDF](artigo_final/Artigo_eDNA_16S_final_v11.pdf), [Word](artigo_final/Artigo_eDNA_16S_final_v11.docx)). A versão em inglês ainda é a v9 ([PDF](artigo_final/Artigo_eDNA_16S_final_v9_EN.pdf), [Word](artigo_final/Artigo_eDNA_16S_final_v9_EN.docx)) e não tem as correções posteriores. O site está em `site/`. As figuras saem de `python/20_figuras_artigo.py`; na v11 a figura S4 do script não é usada e a S5 passou a S4. A Figura 8 do artigo mantém as curvas da versão anterior, com eixos e letra maiores; o script só a desenha de raiz quando há ficheiros PAF.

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

### Versão dos dados do curso

A análise usa o [SGM_26](https://github.com/pascoalf/SGM_26) no commit `59a27f0` (7/12/2026), que substituiu os FASTQ e as contagens de 2026; os de 2025 não mudaram.
O commit está em `config/params.sh` e os hashes em `refs/sgm26.sha256`. Com outra versão, a análise para com um erro.

```bash
git -C ../SGM_26 checkout 59a27f0
bash scripts/10_limpar_2026.sh          # lista os intermédios de 2026 (PAF, leituras aparadas, comprimentos)
bash scripts/10_limpar_2026.sh --mover  # move-os para fora do repositório, para serem refeitos
```

### Bibliotecas com poucas leituras

Uma biblioteca de solo só entra em diversidade, distâncias, NMDS, PERMANOVA e composição com pelo menos 100 leituras retidas (`MIN_RETIDAS` em `config/params.sh`, lido pelo Python e pelo R).
Ficam 10: seis de 2025 e quatro de 2026 (barcodes 01, 03, 06 e 08). As tabelas e figuras de profundidade mostram todas.
O guião do curso exclui antes os barcodes 02, 04, 05 e 07 e mantém o 09 (sem leituras retidas) e o 10 (SF6 20 ng, 105 leituras classificadas e 81 retidas). Com essa regra o solo continua a separar-se (n = 9; R² = 0,38; p exato = 0,008; `sensibilidade_exclusoes_curso.tsv`).

### Barcodes 07 e 08 de 2026

Nos metadados do curso, as etiquetas dos barcodes 07 e 08 estão trocadas. O 07 é a SJ5 20 ng (jardim) e o 08 é a SF4 20 ng (floresta). A troca foi confirmada pela professora.
A correção aplica-se num único sítio, `load_metadata()` em `python/edna.py`; o R lê os metadados já corrigidos. Os ficheiros do SGM_26 não se alteram.
A análise com os rótulos originais fica como sensibilidade (`python/19_sensibilidade_2026.py`).

## Requisitos

Para o upstream: Nextflow, Apptainer (ou Singularity), `curl` e `unzip`. Para `make`: `make`, Apptainer e o que está na tabela, que não vem no repositório.

| O que falta | Onde se obtém | Para que serve |
| --- | --- | --- |
| FASTQ, metadados e contagens do curso | [SGM_26](https://github.com/pascoalf/SGM_26), commit `59a27f0`, em `../SGM_26/` | toda a análise |
| Ficheiros PAF (`results/python/paf/`) | `make paf` (usa a imagem do wf-16s e a base em `refs/`, de `scripts/00_download_db.sh`) | varrimento de limiares, cenários e Figura 8 |
| Ambiente conda `edna-upstream` (porechop 0.2.4, chopper 0.15.0, emu 3.6.2) | criar no anfitrião com conda | leituras aparadas, SILVA e Emu (`make sets`) |
| `veselovsky/Table_S1.xlsx` | material suplementar de Veselovsky et al. (2025) | `make veselovsky`, de que o `make` completo depende |
| `article/assets/` (logótipo e imagem do modelo da UC) | modelo da UC | DOCX e PDF automáticos |
| Jupyter no anfitrião (`NBBIN=.../bin`) | conda ou pip | só `make notebook` |

## Execução

```bash
bash scripts/00_download_db.sh
bash scripts/01_run_wf16s.sh
```

## Análise final (Makefile + Apptainer)

Requisitos: ver a tabela da secção [Requisitos](#requisitos). Só com o Apptainer, o `make` não chega ao fim.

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
| 12 | `python/19_sensibilidade_2026.py` | testes exatos da Tabela 1 do artigo; sensibilidade com os rótulos originais dos barcodes 07 e 08 e com as exclusões do guião do curso |
| 13 | `python/20_figuras_artigo.py` | figuras 3 a 8 e S1 a S5 do artigo v9, em português e inglês |
| 14 | `article/render.py` | artigo em DOCX e PDF |
| 15 | `python/18_artigo_html.py`, `article/artigo.css` | artigo em página única (`article/artigo.html`) |

`scripts/02_run_variant.sh <nome> [PARAM=valor ...]` corre o wf-16s com outros parâmetros. As tabelas ficam em `results/python/tables/` e as figuras em `results/python/figures/`. `article/assets/` não está no git (logótipo e imagem do modelo da UC).

### Que conclusões sobrevivem às escolhas de análise

Bibliotecas de solo de 2025, 3 contra 3; 52 cenários alternativos (`robustez_resumo.tsv`).

| Conclusão | Mantém-se |
| --- | --- |
| Pseudomonadota é o filo dominante na floresta e no jardim | 52 de 52 |
| Floresta/Jardim é a melhor das 10 partições (p exato = 0,1) | 51 de 52 |
| Shannon maior na floresta | 31 de 52 (não é uma conclusão fiável) |

### Parâmetros do upstream e comparação com Veselovsky et al. (2025)

- A janela de comprimento só conta em leituras brutas e estreitas (1300–1600 pb deixa passar cerca de 61 %); com leituras aparadas e Q ≥ 10 nada muda, e o downstream completo sobre elas não altera nenhuma das 13 conclusões comparadas.
- A identidade mínima, a base e o classificador mudam muito o perfil: Pseudomonadota vale 68 % com os parâmetros de referência e cerca de 44–47 % com identidade 80 %, SILVA ou Emu; Acidobacteriota sobe de 2,6 % para 13–15 %.
- A divisão Floresta/Jardim é a melhor das 10 partições em todos os testes com estatística. Com 3 contra 3 o p mínimo é 0,1.
- Nos dados públicos de Veselovsky et al. (reprocessados com os mesmos parâmetros e subamostrados a 6 500 leituras), sorteios de 3 amostras independentes contra 3 dão a divisão verdadeira como melhor partição em quase 100 % dos sorteios entre solos e em cerca de 10 % no controlo dentro do solo. O R² de 2025 (0,48) está dentro da gama dos sorteios.
- Tudo está em `notebooks/comparacao.html`, que lê as tabelas `P1_*` e `V*` e corre em poucos minutos.

### O que se verificou

- **O upstream é reproduzível.** Uma corrida limpa do wf-16s v1.6.1 com `MIN_LEN=800 MAX_LEN=2000` (os valores do commit inicial) dá uma tabela de contagens idêntica à tabela original de contagens do curso nas 21 colunas (validação, fora do artigo). Isto foi verificado com a versão anterior do SGM_26; a tabela atual do curso usa os mesmos parâmetros, mas a corrida não foi repetida.
- **A janela de comprimento conta.** As leituras brutas de 2025 medem cerca de 1,6 kb com os adaptadores (cerca de 1,47 kb depois de aparadas). Uma janela de 1000-1500 pb, testada no início, só deixava passar 4-11 % das leituras e nela os solos não se separavam. `config/params.sh` usa 800-2000.
- **O limiar de identidade do wf-16s não conta indels** (correspondências / (correspondências + substituições)). Com essa definição, a reclassificação a partir dos PAF reproduz o wf-16s a 0,1-0,5 % (e, numa corrida com identidade 90 e cobertura 70, 76,6 % contra 76,5 %); com identidade que conta indels, a fração classificada a 95 % cai de 34 % para 18 %.
- Seis das dez bibliotecas de 2026 têm menos de 100 leituras retidas, sem relação com a concentração ou a pureza do DNA da folha de metadados.
- Com 3 réplicas por grupo, a PERMANOVA não pode dar p < 0,1 em 2025 (10 partições distintas dos rótulos).
- Estas leituras estão afetadas por pseudo-replicação em 2026 (as bibliotecas de 10 e 20 ng são da mesma amostra); a PERMANOVA com uma biblioteca por amostra (n = 8) dá R² = 0,42 e p exato = 0,029, e a divisão por solo é a melhor das possíveis. Sem efeito do ano detetado (R² = 0,08; p = 0,89).
- **A conclusão depende pouco da troca dos barcodes 07 e 08.** A biblioteca do barcode 08 está mais perto da floresta (Bray-Curtis 0,25-0,32) do que do jardim (0,51-0,58), e foi isso que levantou a suspeita. Com os rótulos originais a separação continua significativa (n = 9; R² = 0,30; p exato = 0,032), mas deixa de ser a melhor partição: 3 das 126 divisões possíveis separam melhor as amostras (`sensibilidade_bc07_bc08.tsv`).
- **A robustez aos parâmetros só foi testada em 2025**, onde a separação não é significativa. A significância vem dos dois anos juntos.

## Lições

- **Reproduzir o upstream antes de o estender.** Só depois de a corrida limpa do wf-16s dar a tabela de contagens idêntica à tabela original do curso (21 colunas) fez sentido mexer em parâmetros.
- **Os parâmetros por omissão são decisões, não factos.** A janela de comprimento, a identidade e a cobertura mudam a fração classificada. Guardar os alinhamentos (PAF) transformou um varrimento de dias em segundos, e o que mostrou que o limiar de identidade do wf-16s não conta indels.
- **O desenho experimental limita mais do que o método.** Com 3 réplicas por grupo a PERMANOVA não consegue p < 0,1, e as bibliotecas de 10 e 20 ng da mesma amostra são pseudo-replicação. Contá-las como independentes dá confiança que os dados não têm.
- **A profundidade é um resultado, não um detalhe.** Seis das dez bibliotecas de 2026 têm menos de 100 leituras retidas, mesmo com a sequenciação mais longa, sem relação com a concentração ou a pureza do DNA. Ver o QC antes de interpretar a ecologia evita explicar com biologia o que é falha de biblioteca.
- **Escrever os testes de permutação à mão ensina o que cada um mede**: a PERMANOVA testa diferença de centro, o PERMDISP diferença de dispersão, e podem discordar.

## Próximos passos

1. **Desenho:** repetir as bibliotecas com poucas leituras e planear pelo menos 5 réplicas biológicas por grupo, com uma biblioteca por amostra.
2. **Mais classificadores e bases:** o Emu e a SILVA já estão testados; falta o GTDB.
3. **Medir o viés do classificador:** sequenciar uma comunidade-modelo (mock community) de composição conhecida com o mesmo kit e ver o que o minimap2 e a base do NCBI recuperam ao nível do género.
4. **Número de cópias do 16S:** corrigir as abundâncias relativas por cópias do gene (por exemplo com o rrnDB) e ver se as conclusões se mantêm.

