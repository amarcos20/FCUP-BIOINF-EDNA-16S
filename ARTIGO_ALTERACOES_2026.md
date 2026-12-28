# Artigo: o que mudar com os dados novos de 2026

Gerado em 22/12/2026, a partir do commit `20adfe0`, e atualizado em 28/12/2026 com a correção dos barcodes 07 e 08 (ver secção 5). O texto do `article/content.py` já foi corrigido; o DOCX, o PDF e o HTML automáticos só mudam quando se voltar a correr `make`.

Como foi feito: comparei o texto que o `article/content.py` produz com as tabelas de antes (`e3f8047`, a última versão antes de fixar o SGM_26 no `59a27f0`) e com as tabelas atuais. As linhas citadas são de `article/content.py`.

Os números escritos à mão no relatório (Word, PDF, `artigo.html`) têm de ser conferidos contra esta lista. O `.docx` e o `.pdf` em `article/` são de 21/12 18:30, anteriores aos dados novos.

## 1. Frases que passam a estar erradas (corrigir à mão)

| # | Secção | Linha | Está escrito | Passa a ser | Nota |
|---|--------|-------|--------------|-------------|------|
| 1 | Resultados, "Floresta e Jardim" | 229 | distância ao centroide "0,29 face a 0,14 na floresta", "duas vezes superior" | 0,29 face a **0,17** na floresta; "cerca de 1,7 vezes superior" | O valor real é 0,174 (`chave.json`, 2025). O 0,14 já estava errado antes, não é efeito dos dados novos. |
| 2 | Discussão, "Composição microbiana" | 319 | "0,29 face a 0,14 na floresta" | 0,29 face a **0,17** | Mesmo erro do ponto 1. |
| 3 | Resultados, "Floresta e Jardim" | 224–225 | "a menor riqueza aparente em 2026 decorre da menor profundidade de sequenciação" | Já não se sustenta. Sem rarefação, as 4 bibliotecas utilizáveis de 2026 têm 195–325 géneros, contra 168–278 em 2025. A riqueza rarefeita a 130 leituras é 63 ± 7 (2025) e 62 ± 6 (2026), por isso o resto da frase mantém-se. | Reescrever a conclusão da frase, por exemplo "sem diferença de riqueza entre anos depois de igualar a profundidade". |
| 4 | Resultados, "Floresta e Jardim" | 233 | "cobertura de Good ... entre 0,77 e 0,92 nas quatro bibliotecas utilizáveis de 2026" | **0,94 e 0,98** | 2025 mantém-se em 0,95–0,98. |
| 5 | Resultados, composição | 256 | "34 % e 32 % de Bacillota, mais do dobro do máximo registado em 2025, de 17 % em SJ1" | **32 % e 29 %** (SJ4 10 e 20 ng: 32,5 e 28,9). Isto é 1,7–1,9 vezes o máximo de 2025 (16,8 % em SJ1), por isso "quase o dobro". | O 17 % de SJ1 mantém-se. |
| 6 | Discussão, "Composição microbiana" | 321 | "32–34 % nas duas réplicas técnicas" | **29–32 %** | |

## 2. Números que o `content.py` já atualiza sozinho

São lidos das tabelas, por isso mudam quando se volta a gerar o artigo. Se o texto do relatório foi escrito à mão, conferir:

| Onde | Linha | Antes | Agora |
|------|-------|-------|-------|
| Resultados, "Floresta e Jardim": PERMANOVA solo sem pseudorreplicação (antes n = 9) | 230 | R² 0,26; p 0,033 | **n = 8: R² 0,42; p exato 0,029** (F 4,35) |
| Idem: efeito do ano sem pseudorreplicação | 230 | R² 0,12; p 0,41 | **R² 0,08; p 0,89** |
| Idem: riqueza rarefeita a 130 leituras | 224–225 | 60 ± 8 (2025) e 63 ± 6 (2026) | **63 ± 7 e 62 ± 6** |
| Resultados, composição: réplica técnica SJ4, Bray-Curtis | 258 | 0,36 | **0,19** (rarefeita a 130: 0,37) |
| Fig. 6, legenda: tensão do NMDS | 245 | 0,10 | **0,06** |
| Tab. 3 (diversidade alfa), todas as linhas de 2026 | 236–239 | ver abaixo | ver abaixo |
| Tab. 5 (qualidade do DNA e leituras), colunas de leituras | 269–271 | SJ4 339/3530, SJ5 6/985, SF4 486/9, SF5 10/7, SF6 6/59 | **SJ4 3180/20750, SJ5 62/46, SF4 3302/10313, SF5 50/38, SF6 28/377** (10 ng / 20 ng) |

Tab. 3, linhas de 2026 (biblioteca: leituras, géneros, Chao1, Shannon, Pielou, Good):

| Biblioteca | Antes | Agora |
|------------|-------|-------|
| SJ4 10 ng | 174, 69, 88, 3,86, 0,91, 0,83 | **1539, 207, 333, 4,28, 0,80, 0,94** |
| SF4 10 ng | 177, 78, 127, 4,04, 0,93, 0,77 | **1248, 195, 245, 4,34, 0,82, 0,95** |
| SJ4 20 ng | 853, 151, 253, 4,13, 0,82, 0,92 | **5263, 325, 416, 4,33, 0,75, 0,98** |
| SF4 20 ng (antes rotulada SJ5 20 ng) | 231, 95, 132, 4,13, 0,91, 0,80 | **2169, 219, 315, 4,35, 0,81, 0,96** |

As quatro bibliotecas utilizáveis de 2026 mantêm-se (SJ4 10 e 20 ng, SF4 10 e 20 ng).

## 3. Figuras a trocar

Foram regeneradas em `results/python/figures/artigo/` e mudaram: **F1** (comprimentos), **F2** (profundidade), **F4** (NMDS), **F5** (filos), **F7** (rarefação). **F3, F6 e F8–F10 não mudaram.**

## 4. Frases que continuam certas (conferido)

- Resumo: "6 das 10 bibliotecas de 2026 retiveram menos de 100 leituras" (6 de 10).
- Tab. 5, texto, com a troca corrigida: ρ = 0,60 (concentração) e −0,10 (A260/230), n = 5. A amostra SF5 (A260/230 = 0,83) falhou nas duas quantidades e a SJ4 (0,77) deu mais leituras.
- Limitações: passa a "duas amostras (SJ4 e SF4) forneceram dados utilizáveis" e "p ≈ 0,03 com oito amostras". Já não era verdade com a troca corrigida.
- PERMANOVA do solo em 2025: R² 0,476, F 3,63, p 0,1003. PERMDISP F 9,5, p 0,10.
- "Aparar as leituras ou mudar a janela não mudou as conclusões": confirmado, 0 das 13 mudam (`results/variantes/aparada_1300_1600/comparacao_conclusoes.tsv`). A variante ainda foi calculada com os rótulos antigos (n = 9; p de 0,0346 para 0,0252) e tem de ser refeita com `make variante`.
- Tudo o que usa só 2025 e Veselovsky: robustez (`robustez_resumo.tsv` igual), P1, V*, Tab. 1, 2, 4, 6 e 7.
- Texto da linha 240 ("a maioria das amostras de 2026 termina muito abaixo do patamar de 130 leituras"): continua verdadeiro, porque 6 de 10 bibliotecas têm menos de 100 leituras retidas.

## 5. Barcodes 07 e 08 de 2026: resolvido

A troca foi confirmada [POR CONFIRMAR: nome, data]: barcode 07 = SJ5 20 ng (jardim) e barcode 08 = SF4 20 ng (floresta). A correção está em `load_metadata()` (`python/edna.py`).

| Conjunto (Bray-Curtis, género, uma biblioteca por amostra) | n | R² | p exato | Divisões melhores |
|---|---|---|---|---|
| 2025 | 6 | 0,48 | 0,10 | 0 |
| 2025 + 2026 (corrigido, análise principal) | 8 | 0,42 | 0,029 | 0 |
| 2025 + 2026 (rótulos originais, sensibilidade) | 9 | 0,30 | 0,032 | 3 de 126 |

Tabelas: `tabela1_testes_exatos.tsv` e `sensibilidade_bc07_bc08.tsv`, em `results/python/tables/`.
