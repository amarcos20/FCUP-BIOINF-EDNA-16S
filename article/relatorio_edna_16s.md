# Microbiomas do solo do Jardim Botânico do Porto por sequenciação nanopore do gene 16S completo: efeito dos parâmetros de análise

Marcos, Afonso^a^; Afonso, Pedro^a^

*^a^Departamento de Biologia, Faculdade de Ciências da Universidade do Porto (FCUP), Rua do Campo Alegre 1021 1055, 4169-007 Porto, Portugal*

## Resumo

A composição taxonómica por sequenciação nanopore do 16S rRNA completo depende dos parâmetros de análise. Avaliou-se esse efeito em solos do Jardim Botânico do Porto (2025 e 2026). O limiar de identidade foi decisivo: a 95 %, 34 % das leituras de solo receberam género, contra 87 % a 80 %. Pseudomonadota representou 68 % a 95 %, descendo para 44–47 % a 80 % de identidade ou com SILVA ou Emu. Aparar leituras ou alterar a janela não mudou as conclusões. Em 2025, floresta e jardim separaram-se (R² = 0,48; p = 0,1, mínimo possível). Em três solos de Veselovsky et al. (2025), reamostragens equivalentes identificaram a divisão verdadeira em 99,9–100 % dos casos. Juntando 2025 e 2026 (8 amostras independentes), floresta e jardim separam-se (R² = 0,42; p exato = 0,029; 2026 com poucas leituras).

**Palavras-chave:** 16S rRNA; nanopore; microbioma do solo; parâmetros de análise; PERMANOVA; subamostragem

## Introdução

O solo é um dos ambientes microbianos mais diversos e menos caracterizados.^1^ A sequenciação do gene 16S rRNA completo, com cerca de 1,5 kb, por tecnologia nanopore melhora a resolução taxonómica em relação a regiões curtas,^2,3^ embora apresente uma maior taxa de erro por leitura. O workflow EPI2ME wf-16s^4^ alinha as leituras a uma base de referência com o minimap2^5^ e atribui a taxonomia do NCBI.^6^ Os resultados obtidos dependem de limiares, como o comprimento, a identidade e a cobertura, cuja influência nem sempre é quantificada.

Este trabalho analisa o gene 16S completo de solos de floresta e de jardim do Jardim Botânico do Porto, sequenciados em 2025 e 2026. Espera-se que o maneio do jardim e a cobertura vegetal da floresta originem comunidades microbianas distintas. Procura-se determinar se os dois solos apresentam comunidades diferentes, avaliar em que medida essa resposta e o perfil taxonómico dependem dos parâmetros de análise, nomeadamente da janela de comprimento, aparagem, identidade, cobertura, filtro de abundância, base de dados e classificador, e comparar a separação observada com a de um conjunto público de Veselovsky et al. (2025), reprocessado sob as mesmas condições.

## Material e Métodos

### Dados

As turmas de 2025 e de 2026 da unidade curricular de Sequenciação de Genomas e Metagenomas colheram o solo e sequenciaram as bibliotecas. Em 2025 foram obtidas leituras FASTQ de sete amostras de solo, três de floresta, SF1–SF3, e quatro de jardim, SJ1–SJ4, além de uma comunidade simulada constituída por sete isolados bacterianos de folhas e raízes de eucalipto: *Curtobacterium flaccumfaciens*, *Bacillus* (*B. altitudinis*/*B. stratosphericus*/*B. aerius*/*B. aerophilus*), *Rossellomorea* (*R. marisflavi*/*R. aquimaris*), *Janthinobacterium* (*J. psychrotolerans*/*J. lividum*), *Rahnella victoriana*, *Pseudomonas* (*P. lurida*/*P. tolaasii*) e *Novosphingobium* (*N. rosa*/*N. terrae*/*N. arvoryzae*). Em 2026, a colheita decorreu a 9 de novembro de 2026, entre as 11h59 e as 12h07, até cerca de 1 cm de profundidade em cinco solos, SJ4, SJ5, SF4, SF5 e SF6, preparados com 10 e 20 ng de DNA na reação de PCR, perfazendo 10 bibliotecas; após confirmação laboratorial com a equipa docente, corrigiu-se nos metadados a troca entre os barcodes 07 (SJ5 20 ng) e 08 (SF4 20 ng). A amostra SJ2 de 2025 não possui leituras na pasta de dados, pelo que a comparação desse ano utiliza seis bibliotecas de solo. As coordenadas de 2026 encontram-se em formatos heterogéneos e foram uniformizadas para a área do Jardim Botânico do Porto, em torno de 41,15° N e 8,64° O. Os barcodes 18–20 de 2025 contêm apenas 1–2 leituras e foram tratados como ruído.

O DNA do solo foi extraído com o DNeasy PowerSoil Pro Kit da Qiagen e quantificado com o Qubit 1X dsDNA HS Assay Kit da Thermo Fisher Scientific; em 2026, devido a extrações insuficientes em aula, as extrações foram repetidas e quantificadas no CIIMAR antes da PCR, sendo os extratos diluídos 10 vezes para preparar 10 ou 20 ng de DNA em 15 µl por reação. As bibliotecas foram preparadas com o Rapid Sequencing DNA - 16S Barcoding Kit 24 V14 da Oxford Nanopore Technologies, referência SQK-16S114.24, com amplificação por PCR de 25 ciclos a 95 °C durante 20 s, 55 °C durante 30 s e 65 °C durante 2 min, após desnaturação inicial de 1 min a 95 °C e com extensão final de 5 min a 65 °C. Após paragem com EDTA e quantificação pós-PCR em Qubit, os produtos com *barcode* foram reunidos em *pool*, visando proporções equimolares até 116,18 ng por biblioteca num volume máximo de 37 µl em 2026, purificados com esferas AMPure XP na razão de 0,6×, e carregados em 50 fmol na célula de fluxo FLO-MIN114 (R10.4.1). A sequenciação decorreu em plataforma MinION/GridION em duas corridas, iniciadas a 20 de outubro de 2025 (célula de fluxo FBE20984) e a 27 de novembro de 2026 (célula de fluxo FBF64065), geridas pelo software MinKNOW v6.5.7 da Oxford Nanopore Technologies, Oxford, UK, que executa automaticamente o *basecalling* integrado através do Dorado com o modelo *High Accuracy* v5.0.0, dna_r10.4.1_e8.2_400bps_hac@v5.0.0.

A Figura 1 resume todas as etapas laboratoriais e bioinformáticas seguidas desde a colheita do solo até à análise estatística.

**Figura 1** – Fluxo experimental e bioinformático. Do solo à extração, quantificação, barcoding e sequenciação Nanopore; as leituras passam pelo wf-16s e a contagem resultante é analisada em Python e R.

### Parâmetros de referência

O wf-16s v1.6.1 foi executado com Nextflow e Apptainer,^7^ recorrendo ao minimap2 e à base NCBI 16S/18S do EPI2ME, composta por 30 345 sequências, com leituras brutas de 800–2000 pb, identidade ≥ 95 %, cobertura da referência ≥ 90 % e classificação ao nível do género. Este conjunto é designado como parâmetros de referência. Considerou-se apenas como género qualquer táxon com pelo menos duas leituras numa biblioteca. A identidade corresponde à razão entre correspondências e a soma de correspondências e substituições, não contabilizando indels, tal como no wf-16s.

### Efeito dos parâmetros

As leituras foram alinhadas uma única vez com o minimap2 2.28 usando a opção *-cx map-ont* e retendo apenas o alinhamento primário, sendo os géneros reatribuídos em Python a partir dos ficheiros PAF. Esta reclassificação reproduz o wf-16s, com uma correlação de Spearman média de 0,99 entre as contagens por género e uma diferença de 0,1–0,5 % nas leituras classificadas. Nas seis bibliotecas de solo de 2025, variou-se um parâmetro de cada vez: a identidade entre 80 e 99 %, a cobertura entre 50 e 90 %, a definição de identidade incluindo indels, a janela de comprimento, o filtro de abundância, a base de dados com recurso à SILVA 138.2 SSU NR99^8^ e o classificador Emu 3.6.2,^9^ que atribui cada leitura ao nível da espécie por máxima verosimilhança sem limiar de identidade. Adicionalmente, os adaptadores e barcodes foram removidos com o Porechop^10^ e as leituras filtradas para qualidade Q ≥ 10 com o Chopper.^11^ A tabela completa dos testes encontra-se no material suplementar. Em todos os testes com análise estatística, calculou-se o R² da PERMANOVA e verificou-se se a divisão entre floresta e jardim correspondia à melhor das 10 partições possíveis. A fração de leituras classificadas é calculada sobre o total de leituras brutas, ao passo que a abundância relativa dos filos e géneros é calculada sobre as leituras classificadas ao nível do género.

### Análise a jusante

Calcularam-se a riqueza e o índice de Shannon, a distância de Bray-Curtis^12^ sobre abundâncias relativas, a ordenação NMDS^13^ com a função *metaMDS* do pacote *vegan*^14^ e a composição por filo e género, utilizando pandas, NumPy e SciPy.^15–17^ Os testes estatísticos estão implementados no módulo *edna.py*, nomeadamente PERMANOVA,^18^ PERMDISP,^19^ ANOSIM,^20^ teste de Mantel,^21^ SIMPER^20^ e correção de Benjamini-Hochberg,^22^ com 4 999 a 9 999 permutações nos testes globais e teste exato em desenhos de três contra três e de quatro contra quatro. As estatísticas da PERMANOVA, do ANOSIM e do PERMDISP foram validadas face ao *vegan*.^14^ Incluíram-se ainda os índices de Pielou, Chao1^23^ e cobertura de Good,^24^ rarefação a 130 leituras,^25^ quatro métricas de distância, designadamente Bray-Curtis, Jaccard, Hellinger e Aitchison,^26^ em cinco níveis taxonómicos, táxones diferenciais por transformação CLR com teste de Mann-Whitney,^27^ bem como a avaliação do efeito do ano e da quantidade de DNA. Como as duas bibliotecas de uma mesma amostra constituem réplicas técnicas, repetiu-se a PERMANOVA utilizando apenas uma biblioteca por amostra, selecionando a de maior profundidade, para evitar pseudo-replicação.

### Conjunto público de Veselovsky et al. (2025)

Reprocessaram-se as leituras públicas de Veselovsky et al. (2025)^28^ do BioProject PRJNA1190309, totalizando 48 bibliotecas de 3 tipos de solo. Cada biblioteca foi subamostrada a 6 500 leituras brutas com semente fixa, aplicando-se o mesmo procedimento às seis bibliotecas de solo de 2025. A unidade independente considerada é a parcela, definida por solo, variante e réplica, pelo que as duas profundidades da mesma réplica contam como uma única unidade. O conjunto completo foi analisado quanto à diversidade alfa, ordenação NMDS, PERMANOVA, PERMDISP e composição taxonómica. Para estabelecer uma comparação direta com o desenho de 2025, realizaram-se reamostragens de 3 amostras independentes contra 3 para cada par de solos, num total de 1 000 sorteios ou todas as combinações possíveis quando inferiores, evitando duas bibliotecas da mesma parcela; o procedimento foi repetido com 4, 5 e 6 amostras por grupo. Em cada reamostragem registaram-se o R², o ómega-quadrado, correspondente ao R² ajustado para o viés do número de amostras, e se a divisão verdadeira constituía a melhor das partições possíveis, entre as 10 permitidas pelo desenho 3 contra 3. Como controlo, efetuaram-se divisões arbitrárias de amostras do mesmo solo, cuja probabilidade ao acaso é de 10 %. Os sorteios decorreram tanto com todas as profundidades como apenas na camada superficial de 0–10 cm. Os dados de Veselovsky não foram combinados com os de 2025 em nenhuma análise.

### Reprodutibilidade

Todo o processamento posterior ao wf-16s é executado através de um único comando *make* numa imagem Apptainer com versões fixadas de Python 3.14, R 4.5 e *vegan* 2.7-5, enquanto o wf-16s corre fora dessa imagem, gerido pelo Nextflow.

## Resultados

### As leituras apresentam cerca de 1,6 kb e a janela de comprimento tem impacto reduzido

As leituras de 2025 têm uma mediana de 1579 pb, valor compatível com o gene completo acrescido dos adaptadores (Fig. 2). A janela de 800–2000 pb retém 93–97 % das leituras de cada biblioteca de 2025 e permite classificar 34,2 % das leituras de solo. O estreitamento da janela para 1300–1600 pb em leituras brutas reduz a fração classificada para 24 %, uma vez que apenas cerca de 61 % das leituras são retidas, alterando o R² para 0,44. Após a remoção de adaptadores e barcodes e a filtragem por qualidade, a janela deixa de influenciar os resultados, mantendo-se um R² de 0,474 em todos os testes e uma fração classificada entre 34,3 e 34,4 %. Ao repetir toda a análise a jusante com leituras aparadas e janela de 1300–1600 pb, nenhuma das conclusões de diversidade alfa, beta ou composição se altera.

A Figura 2 apresenta a distribuição dos comprimentos das leituras em 2025 e 2026, bem como a fração retida em cada janela testada.

**Figura 2** – Comprimento das leituras. Em cima: distribuição por ano, onde as linhas marcam as janelas de comprimento. Em baixo: percentagem de leituras retidas em cada janela.

### A identidade mínima, a base e o classificador definem o perfil taxonómico

Com uma identidade mínima de 95 %, entre 56 e 78 % das leituras de solo de 2025 permanecem sem atribuição de género, face a 13 % na comunidade simulada. Com 90 % de cobertura da referência, a fração classificada sobe de 34 % (a 95 % de identidade) para 73 % (a 90 %) e 86 % (a 85 %), e desce para 1 % a 99 % (Fig. 3 e 4, Tab. 1); reduzindo a cobertura para 70 %, atinge 77 % a 90 % de identidade e 92 % a 85 %. A riqueza média sobe de 142 (95 % de identidade e 90 % de cobertura) para 318 géneros por biblioteca (85 % de identidade e 70 % de cobertura). A inclusão de indels na definição de identidade reduz a fração classificada a 95 % de 34 para 18 %.

A proporção dos filos acompanha a variação do limiar. Pseudomonadota representa 68 % nos parâmetros de referência, 46 % com identidade de 80 %, 47 % com a base SILVA e 44 % com o Emu. Acidobacteriota varia entre 2,6 % na referência e 13,6 % com SILVA ou 14,8 % com Emu (Fig. 4). Embora Pseudomonadota seja o filo dominante nos dois solos em todos os testes com estatística, a sua abundância relativa oscila entre 44 % e 77 %.

A Figura 3 resume o efeito conjunto da identidade mínima e da cobertura na fração de leituras classificadas, evidenciando que a maior quebra ocorre entre 90 % e 95 % de identidade e acima deste limiar, enquanto a cobertura tem impacto reduzido.

**Figura 3** – Efeito da identidade mínima e da cobertura da referência na janela de 800–2000 pb, para as bibliotecas de solo de 2025. A linha tracejada marca o limiar de referência de 95 %.

Na Figura 4 comparam-se todos os testes de parâmetros lado a lado: a alteração dos limiares, da base de dados ou do classificador modifica a fração classificada e as proporções relativas dos filos, mas mantém estável o R² da separação entre solos.

**Figura 4** – Em cima: identidade mínima, percentagem de leituras classificadas e proporção de dois filos com cobertura de 90 %. Ao meio: variação da janela e aparagem, SILVA e Emu. Em baixo: R² do solo em cada teste, com a linha a indicar a referência.

A Tabela 1 sintetiza os valores obtidos neste varrimento, permitindo comparar diretamente a fração classificada, a riqueza e o R² entre limiares.

**Tabela 1** – Varrimento dos parâmetros do upstream nas bibliotecas de solo de 2025.

| Identidade | Cob. | Janela (pb) | Classif. (%) | Gén. | Riq. | R² solo |
| --- | --- | --- | --- | --- | --- | --- |
| 80 % | 90 % | 800–2000 | 86,6 | 589 | 305 | 0,44 |
| 85 % | 90 % | 800–2000 | 85,9 | 572 | 300 | 0,44 |
| 90 % | 90 % | 800–2000 | 72,9 | 471 | 248 | 0,44 |
| 95 % | 90 % | 800–2000 | 34,2 | 308 | 142 | 0,47 |
| 97 % | 90 % | 800–2000 | 16,7 | 192 | 80 | 0,47 |
| 99 % | 90 % | 800–2000 | 0,9 | 31 | 10 | 0,46 |
| 95 % | 90 % | 1200–1700 | 34,2 | 308 | 142 | 0,47 |
| 95 % | 90 % | 1300–1600 | 23,9 | 247 | 112 | 0,44 |
| 95 % | 90 % | 0–∞ | 34,3 | 308 | 142 | 0,47 |
| 85 % (com indels) | 90 % | 800–2000 | 75,5 | 493 | 259 | 0,44 |
| 95 % (com indels) | 90 % | 800–2000 | 18,2 | 218 | 96 | 0,47 |

*Gén.: géneros com pelo menos 2 leituras numa biblioteca; Riq.: riqueza média por biblioteca. R² do solo: PERMANOVA (Bray-Curtis, teste exato com 10 partições).*

A separação entre floresta e jardim mantém-se consistente ao longo dos testes: a divisão verdadeira constitui a melhor das 10 partições em 44 de 44 testes com estatística, apresentando valores de R² entre 0,43 e 0,55. Nos 52 cenários adicionais avaliados, que abrangem a distância, o nível taxonómico, o filtro, a identidade e cobertura, a janela e a definição de identidade, a separação persiste em 51, o filo dominante em 52 de 52 e o sentido da diferença do índice de Shannon em apenas 31 (Tab. 2). Tanto os 44 testes como os 52 cenários partilham as mesmas leituras de 2025, pelo que não constituem testes independentes.

**Tabela 2** – Cenários de solo de 2025 em que cada conclusão se mantém.

| Escolha alterada | Separação | Shannon | Filo |
| --- | --- | --- | --- |
| Distância | 3/3 | 3/3 | 3/3 |
| Nível taxonómico | 15/16 | 4/16 | 16/16 |
| Filtro de abundância | 5/5 | 3/5 | 5/5 |
| Identidade e cobertura | 21/21 | 15/21 | 21/21 |
| Janela de comprimento | 3/3 | 2/3 | 3/3 |
| Definição de identidade | 4/4 | 4/4 | 4/4 |

*Referência: parâmetros de referência. Separação: p exato = 0,1; Shannon: mesmo sinal da diferença entre solos.*

### Floresta e Jardim: separação sugestiva com poder estatístico limitado

Em 2025, com o filtro de referência de pelo menos duas leituras por género, a riqueza e o índice de Shannon não diferem entre floresta e jardim, registando-se valores de riqueza de 128,00 ± 22,91 e 157,67 ± 43,89 e um valor de p de Mann-Whitney de 0,4. A rarefação a 130 leituras, aplicada como patamar deliberadamente conservador para igualar todas as bibliotecas utilizáveis (que variam entre 1 215 e 5 263 leituras classificadas), iguala a riqueza entre 2025 e 2026, com médias de 63 ± 7 e 62 ± 6, sem diferença de riqueza entre anos depois de igualar a profundidade (Fig. 5, Tab. 3). Na ordenação NMDS, a composição separa os dois solos (Fig. 6; PERMANOVA R² = 0,48, F = 3,63). Contudo, com três amostras por grupo existem apenas 10 partições possíveis dos rótulos, pelo que o menor valor de p obtenível é 0,1, precisamente o valor observado (0,10), não atingindo significância estatística convencional. Tanto o ANOSIM, com R = 0,63, como o PERMDISP, com F = 9,5 e p = 0,10, apresentam o mesmo valor de p. A distância média ao centroide é cerca de 1,7 vezes superior no jardim, com 0,29 face a 0,17 na floresta, o que sugere que o resultado da PERMANOVA pode refletir simultaneamente diferenças de localização e de dispersão. Ao incluir as 8 amostras independentes de 2025 e 2026, obtém-se R² = 0,42 e p exato = 0,029 (a divisão verdadeira é a melhor das 35 partições possíveis), sem efeito detetável do ano (R² = 0,08; p = 0,89).

Não se detetou correlação significativa entre a dissimilaridade de Bray-Curtis e a distância geográfica em 2025 (Mantel, ρ = 0,39; p = 0,15), embora as amostras distem no máximo 148 m e o teste abranja apenas uma escala local. Sem filtro de abundância, a cobertura de Good situa-se entre 0,95 e 0,98 em 2025 e entre 0,94 e 0,98 nas quatro bibliotecas utilizáveis de 2026.

A Tabela 3 apresenta os índices de diversidade alfa e a cobertura de Good para todas as bibliotecas com pelo menos 100 leituras classificadas.

**Tabela 3** – Diversidade alfa das bibliotecas com pelo menos 100 leituras classificadas, sem filtro de abundância.

| Ano | Biblioteca | Solo | Leit. class. | Gén. | Chao1 | Shan. | Piel. | Good |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2025 | SF1 | F | 1215 | 168 | 251 | 4,28 | 0,83 | 0,95 |
| 2025 | SF2 | F | 1934 | 210 | 308 | 4,42 | 0,83 | 0,96 |
| 2025 | SF3 | F | 2228 | 215 | 276 | 4,36 | 0,81 | 0,97 |
| 2025 | SJ1 | J | 2897 | 172 | 271 | 3,80 | 0,74 | 0,98 |
| 2025 | SJ3 | J | 3226 | 278 | 389 | 4,43 | 0,79 | 0,97 |
| 2025 | SJ4 | J | 2662 | 269 | 381 | 4,64 | 0,83 | 0,97 |
| 2026 | SF4 10 ng | F | 1248 | 195 | 245 | 4,34 | 0,82 | 0,95 |
| 2026 | SF4 20 ng | F | 2169 | 219 | 315 | 4,35 | 0,81 | 0,96 |
| 2026 | SJ4 10 ng | J | 1539 | 207 | 333 | 4,28 | 0,80 | 0,94 |
| 2026 | SJ4 20 ng | J | 5263 | 325 | 416 | 4,33 | 0,75 | 0,98 |

*Solo: F, Floresta; J, Jardim; Leit. class.: leituras classificadas. Chao1: estimador com correção de viés. Good: cobertura de Good (1 − singletons/leituras).*

As curvas de rarefação da Figura 5 mostram que todas as bibliotecas utilizáveis de 2025 e 2026 atingem pelo menos 1 215 leituras classificadas.

**Figura 5** – Curvas de rarefação dos géneros observados. A linha vertical marca as 130 leituras usadas para igualar a profundidade.

A ordenação NMDS da Figura 6 mostra a distribuição global das comunidades: as amostras de floresta e de jardim ocupam zonas distintas do gráfico, mantendo-se essa separação visual entre as amostras de 2025 e as bibliotecas utilizáveis de 2026.

**Figura 6** – Ordenação NMDS com distância de Bray-Curtis ao nível do género das bibliotecas de solo. Círculos: 2025; triângulos: 2026. Stress = 0,06 (bom ajustamento).

A escolha da distância e do nível taxonómico faz variar o R² do solo entre 0,32 e 0,59 (Tab. 4), com a distância de Jaccard a produzir valores inferiores e a de Aitchison a atribuir maior peso aos géneros raros. Dos 132 géneros testados, nenhum se revela diferencial após correção para múltiplos testes, sendo o menor valor de q igual a 0,39, resultado inconclusivo por construção dado o p mínimo de 0,1 em três contra três. Na análise SIMPER, os táxones que mais contribuem para a dissimilaridade são Massilia, Bradyrhizobium, Sporosarcina, Usitatibacter, observando-se maior abundância de *Massilia* e *Sporosarcina* no jardim e de *Usitatibacter* e *Ferruginibacter* na floresta, tendências que permanecem como hipóteses exploratórias.

**Tabela 4** – Separação Floresta/Jardim em 2025 (PERMANOVA, R²) por nível taxonómico e distância.

| Nível | Bray | Jaccard | Hellinger | Aitchison |
| --- | --- | --- | --- | --- |
| Filo | 0,57 | 0,46 | 0,54 | 0,59 |
| Classe | 0,46 | 0,32 | 0,49 | 0,44 |
| Ordem | 0,55 | 0,38 | 0,49 | 0,43 |
| Família | 0,54 | 0,37 | 0,50 | 0,42 |
| Género | 0,48 | 0,32 | 0,44 | 0,35 |

*Seis bibliotecas (3 floresta, 3 jardim). O menor p possível é 0,1.*

Pseudomonadota, Bacillota e Bacteroidota dominam as bibliotecas (Fig. 7), não tendo sido detetadas arqueias em nenhuma amostra. Em 2026, a proporção média de Bacillota passa de 9,6 % em 2025 para 18,3 %, impulsionada pelas duas bibliotecas da amostra SJ4 com 32 % e 29 % (quase o dobro do máximo registado em 2025, de 17 % em SJ1), onde *Tumebacillus* atinge 10–12 % face a menos de 1 % nas restantes amostras (Fig. 8). As réplicas técnicas de 10 e 20 ng exibem uma dissimilaridade de Bray-Curtis de 0,19 em SJ4 e de 0,25 em SF4, valores inferiores à média observada entre solos distintos em 2025, que é de 0,50 num intervalo de 0,29 a 0,69.

Globalmente, a Figura 7 mostra que o perfil ao nível do filo é dominado pelos mesmos três grandes grupos em todas as amostras de solo, contrastando com a composição simplificada da comunidade simulada (Tab. 5).

**Figura 7** – Composição por filo, expressa em abundância relativa entre géneros classificados.

Ao nível do género, a Figura 8 apresenta a abundância relativa dos doze géneros mais abundantes nas dez bibliotecas de solo utilizáveis, destacando-se *Bradyrhizobium*, *Massilia*, *Ramlibacter*, *Paenibacillus*, *Caballeronia*, *Tumebacillus* e *Usitatibacter*.

**Figura 8** – Abundância relativa (%) dos 12 géneros mais abundantes nas dez bibliotecas de solo utilizáveis de 2025 e 2026 (o asterisco assinala as de 2026).

### Comunidade simulada

Na comunidade simulada M1, três géneros de Yersiniaceae (*Rahnella*, *Ewingella* e *Rouxiella*) perfazem 96,6 % das leituras classificadas, detetando-se 10 géneros no total, dos quais três abaixo de 0,1 %; dos sete isolados esperados, recuperaram-se *Rahnella*, *Pseudomonas*, *Bacillus* e *Curtobacterium* (Tab. 5). A Figura 9 ilustra a distribuição da identidade e da cobertura da referência na melhor correspondência, onde as leituras de solo apresentam identidade modal de 91–93 % contra cerca de 98 % na comunidade simulada.

**Tabela 5** – Comunidade simulada M1: composição esperada dos sete isolados e abundância relativa observada ao nível do género.

| Género | Estado | Abundância (%) |
| --- | --- | --- |
| *Rahnella* | Esperado | 65,6 |
| *Ewingella* | Não esperado | 23,8 |
| *Rouxiella* | Não esperado | 7,2 |
| *Pseudomonas* | Esperado | 2,2 |
| *Bacillus* | Esperado | 0,68 |
| *Paraburkholderia* | Não esperado | 0,33 |
| *Yersinia* | Não esperado | 0,13 |
| *Curtobacterium* | Esperado | 0,03 |
| *Serratia* | Não esperado | 0,03 |
| *Hafnia* | Não esperado | 0,01 |
| *Rossellomorea*, *Janthinobacterium*, *Novosphingobium* | Esperados (ausentes) | 0,0 |

*Abundância relativa sobre as 10 222 leituras classificadas (*Hafnia* com 1 leitura).*

**Figura 9** – Identidade, em cima, e cobertura da referência, em baixo, da melhor correspondência. A linha tracejada marca os limiares de referência.

### 6 das 10 bibliotecas de 2026 retiveram menos de 100 leituras classificadas

Em 2025, cada biblioteca de solo conta com 5 500–7 600 leituras, ao passo que em 2026 cinco das dez bibliotecas apresentam menos de 100 leituras totais e 6 retiveram menos de 100 leituras classificadas (Fig. 10, Tab. 6); aplicou-se o corte mínimo de 100 leituras retidas para evitar distorções nas abundâncias relativas, excluindo SF6 20 ng que reteve 81 leituras. Quanto à quantidade de DNA na PCR, a preparação com 20 ng gerou mais leituras totais em três dos cinco pares e 3,1 a 6,5 vezes mais leituras nos dois solos que funcionaram (SJ4 e SF4). Com n = 5, não se detetou associação com a concentração nem com a pureza do DNA, apresentando correlações de Spearman com o máximo de leituras de ρ = 0,60 para a concentração e ρ = -0,10 para a razão A260/230. As amostras SF5 e SJ5 falharam em ambas as quantidades, enquanto a SJ4, com razão A260/230 de 0,77, produziu o maior número de leituras.

A Figura 10 compara o número total de leituras e de leituras classificadas por biblioteca, destacando a quebra acentuada de profundidade em 2026.

**Figura 10** – Leituras por biblioteca: total e classificadas ao nível do género com abundância ≥ 2, em escala symlog; M1 corresponde à comunidade simulada.

A Tabela 6 reúne a concentração, a razão A260/230 e o número de leituras obtidas em cada biblioteca de 2026.

**Tabela 6** – Bibliotecas de 2026: qualidade do DNA e leituras obtidas.

| Amostra | Solo | ng/µl | A260/230 | Leituras 10 ng | Leituras 20 ng |
| --- | --- | --- | --- | --- | --- |
| SJ4 | Jardim | 56,0 | 0,77 | 3180 | 20750 |
| SJ5 | Jardim | 30,5 | 1,10 | 62 | 46 |
| SF4 | Floresta | 74,2 | 1,42 | 3302 | 10313 |
| SF5 | Floresta | 40,8 | 0,83 | 50 | 38 |
| SF6 | Floresta | 71,1 | 1,44 | 28 | 377 |

*Leituras totais depois do wf-16s, incluindo não classificadas. Concentração e razões de absorvância da folha de metadados.*

### Análise independente de Veselovsky et al. (2025)

Nas 48 bibliotecas públicas, o tipo de solo explica R² = 0,41 da composição (PERMANOVA, p = 0,0002); considerando apenas uma biblioteca por parcela, com n = 30, obtém-se R² = 0,45. O teste PERMDISP é igualmente significativo (F = 27,4), indicando que parte da variação pode dever-se a diferenças de dispersão. A riqueza não difere entre solos (Kruskal-Wallis p = 0,21), ao contrário do índice de Shannon, que é inferior no solo Black leached. Sob os mesmos parâmetros, 31 % das leituras são atribuídas a um género, face a 34 % nas seis bibliotecas de solo de 2025, com uma identidade mediana da melhor correspondência de 93,5 % e 93,7 %, respetivamente. A composição por filo também difere, com maior representatividade de Bacillota e Actinomycetota nos solos de Veselovsky do que nos de 2025. Uma das 48 bibliotecas, identificada como 26_ONT, apresentou comprimento médio de 1 151 pb e foi mantida na análise.

### Comparação entre a separação de 2025 e as reamostragens de 3 contra 3

Em reamostragens de 3 amostras independentes contra 3 entre solos de Veselovsky, a divisão verdadeira corresponde à melhor das 10 partições em 99,9–100,0 % dos casos, enquanto em divisões arbitrárias dentro do mesmo solo essa proporção é de 10,0–12,7 %, próxima dos 10 % esperados ao acaso (Fig. 11, Tab. 7). O R² mediano situa-se entre 0,46 e 0,53, face a 0,48 em 2025, e o ómega-quadrado mediano entre 0,29 e 0,37, face a 0,31 em 2025. Entre 40 % e 76 % das reamostragens entre solos atingem um R² igual ou superior ao observado em 2025, ao passo que no controlo dentro do mesmo solo essa proporção é de apenas 0,1–2,0 %. Restringindo a análise à camada superficial, a divisão verdadeira é a melhor em 100 % dos casos, ao passo que o controlo regista 10–11 %. Tal como nos dados de 2025, a dimensão reduzida do desenho 3 contra 3 impede que estas reamostragens atinjam significância estatística convencional, pelo que os resultados de 2025 não são classificados como significativos. Ao aumentar para 4, 5 e 6 amostras por grupo, a divisão verdadeira mantém-se como a melhor partição e o controlo converge para o valor esperado ao acaso (Fig. 11).

A Tabela 7 detalha os resultados das reamostragens de 3 contra 3 em todas as profundidades, incluindo o controlo intrassolo.

**Tabela 7** – Sorteios de 3 amostras independentes contra 3 em Veselovsky et al. (2025), todas as profundidades.

| Comparação | Sort. | Melhor (%) | R² med. | R² (Q1–Q3) | ω² med. | R² ≥ 0,48 (%) |
| --- | --- | --- | --- | --- | --- | --- |
| Black leached vs Gray | 1000 | 100,0 | 0,53 | 0,48–0,58 | 0,37 | 76 |
| Black leached vs Permafrost meadow black | 1000 | 100,0 | 0,50 | 0,46–0,56 | 0,34 | 64 |
| Permafrost meadow black vs Gray | 1000 | 99,9 | 0,46 | 0,41–0,51 | 0,29 | 40 |
| Black leached | 1000 | 10,9 | 0,19 | 0,14–0,24 | -0,01 | 0,1 |
| Gray | 840 | 10,0 | 0,18 | 0,14–0,25 | -0,02 | 0,6 |
| Permafrost meadow black | 840 | 12,7 | 0,18 | 0,13–0,27 | -0,02 | 2,0 |

*Sort.: número de sorteios; Melhor (%): % de sorteios em que a divisão verdadeira é a de maior pseudo-F das 10 (acaso: 10 %); R² ≥ 0,48 (%): % com R² igual ou superior ao de 2025. As três últimas linhas são o controlo, com divisões arbitrárias dentro do mesmo solo. Separação de 2025: R² = 0,48; ω² = 0,31.*

A Figura 11 resume o resultado destas reamostragens, mostrando que os valores de R² obtidos em sorteios de 3 contra 3 se sobrepõem ao observado em 2025 e que, a partir de 4 amostras por grupo, a divisão verdadeira passa a ser sistematicamente identificada.

**Figura 11** – Em cima: R² em sorteios de 3 contra 3 entre solos de Veselovsky, com a linha tracejada a indicar a separação de 2025. Em baixo: percentagem de sorteios em que a divisão verdadeira é a melhor partição, com 3 a 6 amostras por grupo.

Por sua vez, a Figura 12 compara diretamente os dois conjuntos de dados, ilustrando a semelhança na mediana de identidade entre ambos, de cerca de 93,5 % em Veselovsky e 93,7 % no Jardim Botânico, bem como a diferença na proporção relativa dos filos dominantes.

**Figura 12** – Em cima: identidade da melhor correspondência nas leituras de Veselovsky e nas de 2025, com a linha nos 95 %. Em baixo: composição por filo, comparando Veselovsky (V) e Jardim Botânico do Porto de 2025 (JBP).

## Discussão

### Estabilidade dos resultados e dependência dos parâmetros

A separação entre floresta e jardim mantém-se ao alterar a janela, a aparagem, a identidade, a cobertura, o filtro, a base de dados e o classificador, com R² entre 0,43 e 0,55. Em contrapartida, a fração classificada, a riqueza e a lista de géneros variam consoante o limiar de identidade e a profundidade de sequenciação. O sentido da diferença do índice de Shannon entre solos revela-se instável, mantendo-se em apenas 31 de 52 cenários, pelo que não é interpretado como um resultado robusto. Como hipótese explicativa, esta instabilidade poderá resultar da sensibilidade simultânea do índice de Shannon à riqueza e à equitabilidade: ao relaxar ou apertar o limiar de identidade e o filtro de abundância, entram ou saem numerosos táxones raros, alterando o balanço relativo entre os grupos, ao passo que a distância de Bray-Curtis depende sobretudo dos táxones mais abundantes. A comparação da riqueza exige rarefação prévia, devendo evitar-se o confronto direto entre bibliotecas com profundidades muito díspares.

### O filo dominante e o limiar de identidade

Pseudomonadota é o filo mais abundante em todos os testes, mas a proporção de 68 % está associada aos parâmetros de referência e não traduz uma medida absoluta da comunidade. Com identidade de 80 %, base SILVA ou classificador Emu, esta proporção desce para 44–47 %, enquanto Acidobacteriota sobe de 3 % para 13–15 %. Uma explicação possível, ainda que não testada, é que o limiar de 95 % exclui preferencialmente leituras de filos menos representados na base de referência, como Acidobacteriota, inflacionando a fração relativa de Pseudomonadota. As leituras de solo apresentam uma identidade mediana de 93,7 %, abaixo do limiar de 95 %, distribuindo-se em torno de dois picos perto de 91 % e 97 %, contra um único pico próximo de 98 % na comunidade simulada (Fig. 9), o que sugere que muitos géneros do solo divergem das sequências de referência e que a baixa taxa de classificação não decorre apenas de erros de sequenciação. Na comunidade simulada (Tab. 5), a concentração de 96,6 % das leituras em três géneros de Yersiniaceae evidencia um forte desvio face aos sete isolados esperados, cuja causa não foi testada; o alinhamento com erros nanopore distribui parte das leituras de *Rahnella victoriana* por géneros próximos como *Ewingella* e *Rouxiella*, enquanto *Rossellomorea*, *Janthinobacterium* e *Novosphingobium* não foram detetados a 95 % de identidade. A deteção de 10 géneros no total, incluindo três abaixo de 0,1 %, reflete igualmente ruído residual de atribuição não eliminado pelo filtro de duas leituras. Sem uma comunidade de solo de composição conhecida, não é possível determinar qual dos perfis obtidos, seja referência, SILVA ou Emu, se aproxima mais da realidade. A cobertura da referência exerce um efeito negligenciável, visto que quase todas as leituras alinham em mais de 95 % do comprimento da sequência de referência.

### Composição microbiana e contexto ecológico

Do ponto de vista ecológico, a predominância de Pseudomonadota, Bacillota e Bacteroidota é compatível com comunidades bacterianas de solos temperados, onde estes filos desempenham papéis centrais na ciclagem de carbono e azoto.^1,29^ Embora nenhum género tenha atingido significância após correção para múltiplos testes, as tendências apontadas pelo SIMPER sugerem uma diferenciação plausível entre os dois habitats, com *Massilia* e *Sporosarcina* a surgirem com maior peso no jardim e *Usitatibacter* e *Ferruginibacter* na floresta. Adicionalmente, a maior distância média ao centroide observada no jardim em 2025, de 0,29 face a 0,17 na floresta, é consistente com um espaço ajardinado heterogéneo, composto por canteiros com diferentes espécies ornamentais, rega e fertilização, em contraste com uma mancha de floresta mais contínua. A proporção elevada de Bacillota na amostra SJ4 de 2026, com 29–32 % nas duas réplicas técnicas e *Tumebacillus* a atingir 10–12 % em duas bibliotecas de profundidades muito diferentes, ilustra igualmente essa variabilidade local entre pontos de amostragem e torna pouco provável um artefacto de sequenciação. A confirmação destas associações exige, contudo, um maior número de amostras independentes.

### Comparação com Veselovsky et al. (2025)

A magnitude da separação medida com 3 amostras contra 3 em 2025 é comparável à obtida nas reamostragens equivalentes de 3 contra 3 em Veselovsky, com R² mediano de 0,46–0,53, num conjunto em que os solos se distinguem claramente na PERMANOVA completa, com R² entre 0,41 e 0,45. Nos controlos dentro do mesmo solo, apenas 0,1–2,0 % dos sorteios atingem R² ≥ 0,48, contra 40–76 % entre solos distintos, o que sugere que um R² desta magnitude é pouco provável na ausência de diferença real, embora os solos de Veselovsky difiram mais entre si do que floresta e jardim. Este resultado não demonstra por si só que floresta e jardim sejam distintos, uma vez que os solos, a região, a extração e o protocolo de Veselovsky são diferentes e o desenho 3 contra 3 limita o p mínimo a 0,1. Com 4 a 6 amostras por grupo, a divisão verdadeira constitui sistematicamente a melhor partição nesse conjunto público.

### Limitações do estudo

O reduzido poder estatístico em 2025 decorre diretamente do número limitado de réplicas independentes por solo. A combinação dos dois anos aumenta o poder estatístico para p exato = 0,029 com oito amostras independentes (melhor das 35 partições possíveis), mas pressupõe a ausência de efeito do ano e confunde-se com a repetição das extrações no CIIMAR em 2026. Das cinco amostras de 2026 resultaram dez bibliotecas, mas apenas duas amostras, nomeadamente SJ4 e SF4, forneceram dados utilizáveis em ambas as quantidades de DNA (10 e 20 ng), tendo sido corrigida nos metadados a troca laboratorial confirmada entre os barcodes 07 e 08. Com n = 5, não se detetou associação entre a perda de profundidade em 2026 e a concentração ou a razão A260/230, pelo que esta falha poderá dever-se a inibidores de PCR como ácidos húmicos não detetados por espectrofotometria, fragmentação do DNA que impeça a amplificação completa de ~1,5 kb, perdas na purificação ou desequilíbrio no agrupamento dos barcodes antes da sequenciação. A reclassificação em Python considera apenas o alinhamento primário. Adicionalmente, não foram detetadas arqueias devido à especificidade bacteriana dos iniciadores do kit SQK-16S114.24, a base GTDB não foi avaliada, e tanto a SILVA como o Emu foram executados uma única vez, tendo o Emu sido aplicado sobre leituras de 800–2000 pb sem limiar de identidade. No conjunto de Veselovsky, as 48 bibliotecas incluem pseudo-replicação por existirem duas profundidades por parcela, foram subamostradas a 6 500 leituras e uma delas, 26_ONT, apresenta leituras mais curtas. Por fim, as amostras de 2025 e de 2026 partilham a designação SJ4 para solos distintos, tendo sido tratadas como amostras independentes. Além disso, não foram registados a massa de solo colhida, o pH nem o teor de matéria orgânica, e o protocolo laboratorial de 2025 não se encontra documentado em separado.

## Conclusões

A separação entre floresta e jardim em 2025 mantém-se em 44 de 44 testes de parâmetros e após a aparagem das leituras, embora o reduzido número de réplicas de 2025 não permita confirmar significância estatística formal. Juntando as 8 amostras independentes de 2025 e 2026, os dois solos separam-se na PERMANOVA (R² = 0,42; p exato = 0,029), apesar de seis das dez bibliotecas de 2026 terem retido menos de 100 leituras classificadas. Sob os parâmetros de referência, as comunidades de solo são dominadas por Pseudomonadota, Bacillota e Bacteroidota. Contudo, o limiar de identidade, a base de dados e o classificador alteram substancialmente a fração classificada e a proporção relativa dos filos, pelo que as abundâncias obtidas não devem ser interpretadas como valores reais da comunidade. Nos controlos dentro do mesmo solo em Veselovsky, apenas 0,1–2,0 % dos sorteios atingem R² ≥ 0,48, contra 40–76 % entre solos distintos, sugerindo que um R² desta magnitude é pouco provável na ausência de diferença real. Nos dois solos que funcionaram em 2026, 20 ng de DNA gerou 3,1 a 6,5 vezes mais leituras do que 10 ng, pelo que se recomenda esta quantidade em trabalhos futuros, juntamente com mais amostras independentes por solo e agrupamento equimolar dos barcodes.

## Agradecimentos

À equipa docente de Sequenciação de Genomas e Metagenomas, pelos dados, pelos metadados e pelo guião de análise em R, e ao CIIMAR pela quantificação do DNA.

## Referências

1. Fierer, N. Embracing the unknown: disentangling the complexities of the soil microbiome. *Nat. Rev. Microbiol.* **15**, 579–590 (2017).
2. Johnson, J. S. *et al.* Evaluation of 16S rRNA gene sequencing for species and strain-level microbiome analysis. *Nat. Commun.* **10**, 5029 (2019).
3. Callahan, B. J. *et al.* High-throughput amplicon sequencing of the full-length 16S rRNA gene with single-nucleotide resolution. *Nucleic Acids Res.* **47**, e103 (2019).
4. Oxford Nanopore Technologies. EPI2ME wf-16s, versão 1.6.1. https://github.com/epi2me-labs/wf-16s (2025).
5. Li, H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* **34**, 3094–3100 (2018).
6. Schoch, C. L. *et al.* NCBI Taxonomy: a comprehensive update on curation, resources and tools. *Database* **2020**, baaa062 (2020).
7. Di Tommaso, P. *et al.* Nextflow enables reproducible computational workflows. *Nat. Biotechnol.* **35**, 316–319 (2017).
8. Quast, C. *et al.* The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. *Nucleic Acids Res.* **41**, D590–D596 (2013).
9. Curry, K. D. *et al.* Emu: species-level microbial community profiling of full-length 16S rRNA Oxford Nanopore sequencing data. *Nat. Methods* **19**, 845–853 (2022).
10. Wick, R. R. Porechop. https://github.com/rrwick/Porechop (2018).
11. De Coster, W. & Rademakers, R. NanoPack2: population-scale evaluation of long-read sequencing data. *Bioinformatics* **39**, btad311 (2023).
12. Bray, J. R. & Curtis, J. T. An ordination of the upland forest communities of southern Wisconsin. *Ecol. Monogr.* **27**, 325–349 (1957).
13. Kruskal, J. B. Nonmetric multidimensional scaling: a numerical method. *Psychometrika* **29**, 115–129 (1964).
14. Oksanen, J. *et al.* vegan: Community Ecology Package. R package, versão 2.7-5 (2025).
15. McKinney, W. Data structures for statistical computing in Python. *Proc. 9th Python in Science Conf.* 56–61 (2010).
16. Harris, C. R. *et al.* Array programming with NumPy. *Nature* **585**, 357–362 (2020).
17. Virtanen, P. *et al.* SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat. Methods* **17**, 261–272 (2020).
18. Anderson, M. J. A new method for non-parametric multivariate analysis of variance. *Austral Ecol.* **26**, 32–46 (2001).
19. Anderson, M. J. Distance-based tests for homogeneity of multivariate dispersions. *Biometrics* **62**, 245–253 (2006).
20. Clarke, K. R. Non-parametric multivariate analyses of changes in community structure. *Aust. J. Ecol.* **18**, 117–143 (1993).
21. Mantel, N. The detection of disease clustering and a generalized regression approach. *Cancer Res.* **27**, 209–220 (1967).
22. Benjamini, Y. & Hochberg, Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J. R. Stat. Soc. B* **57**, 289–300 (1995).
23. Chao, A. Nonparametric estimation of the number of classes in a population. *Scand. J. Stat.* **11**, 265–270 (1984).
24. Good, I. J. The population frequencies of species and the estimation of population parameters. *Biometrika* **40**, 237–264 (1953).
25. Weiss, S. *et al.* Normalization and microbiome sampling depth. *Microbiome* **5**, 27 (2017).
26. Gloor, G. B. *et al.* Microbiome datasets are compositional: and this is not optional. *Front. Microbiol.* **8**, 2224 (2017).
27. Mann, H. B. & Whitney, D. R. On a test of whether one of two random variables is stochastically larger than the other. *Ann. Math. Stat.* **18**, 50–60 (1947).
28. Veselovsky, V. *et al.* Comparative evaluation of sequencing platforms: Pacific Biosciences, Oxford Nanopore Technologies, and Illumina for 16S rRNA-based soil microbiome profiling. *Front. Microbiol.* **16**, 1633360 (2025). doi:10.3389/fmicb.2025.1633360. Leituras públicas: BioProject PRJNA1190309 (ENA).
29. Delgado-Baquerizo, M. *et al.* A global atlas of the dominant bacteria found in soil. *Science* **359**, 320–325 (2018).

## Disponibilidade do código

Todo o código, incluindo workflow, *Makefile*, receita do contentor, scripts de Python e R, parâmetros e tabelas, encontra-se no repositório *FCUP-BIOINF-EDNA-16S* em https://github.com/amarcos20/FCUP-BIOINF-EDNA-16S, estando as tabelas completas em *results/python/tables/*. O caderno *notebooks/comparacao.ipynb* é executado a partir dessas tabelas. As leituras de Veselovsky et al. são públicas sob o código PRJNA1190309 e não se encontram incluídas no repositório.

## Material suplementar

A Tabela 8 reúne a lista completa dos testes de parâmetros realizados nas bibliotecas de solo de 2025.

**Tabela 8** – Suplementar: lista completa dos testes de parâmetros nas bibliotecas de solo de 2025.

| Teste | Classif. (%) | R² | p exato | Pseudom. (%) | Acidob. (%) |
| --- | --- | --- | --- | --- | --- |
| referência: referência | 34,2 | 0,47 | 0,1 | 67,7 | 2,6 |
| janela, leituras brutas: 1000-2000 | 34,2 | 0,47 | 0,1 | 67,7 | 2,6 |
| janela, leituras brutas: 1200-1700 | 34,2 | 0,47 | 0,1 | 67,7 | 2,6 |
| janela, leituras brutas: 1300-1600 | 23,9 | 0,44 | 0,1 | 74,4 | 3,3 |
| janela, leituras brutas: sem limite | 34,3 | 0,47 | 0,1 | 67,7 | 2,6 |
| janela, leituras aparadas: aparadas 800-2000 | 34,4 | 0,47 | 0,1 | 67,7 | 2,6 |
| janela, leituras aparadas: aparadas 1300-1600 | 34,3 | 0,47 | 0,1 | 67,7 | 2,6 |
| janela, leituras aparadas: aparadas 1300-1600, Q >= 10 | 34,3 | 0,47 | 0,1 | 67,7 | 2,6 |
| identidade x cobertura: identidade 80 %, cobertura 50 % | 95,6 | 0,44 | 0,1 | 44,8 | 12,7 |
| identidade x cobertura: identidade 80 %, cobertura 70 % | 92,7 | 0,44 | 0,1 | 44,8 | 12,7 |
| identidade x cobertura: identidade 80 %, cobertura 90 % | 86,6 | 0,44 | 0,1 | 45,6 | 12,7 |
| identidade x cobertura: identidade 85 %, cobertura 50 % | 94,3 | 0,44 | 0,1 | 45,0 | 12,8 |
| identidade x cobertura: identidade 85 %, cobertura 70 % | 91,5 | 0,44 | 0,1 | 45,1 | 12,8 |
| identidade x cobertura: identidade 85 %, cobertura 90 % | 85,9 | 0,44 | 0,1 | 45,7 | 12,8 |
| identidade x cobertura: identidade 90 %, cobertura 50 % | 78,8 | 0,45 | 0,1 | 51,9 | 11,5 |
| identidade x cobertura: identidade 90 %, cobertura 70 % | 76,5 | 0,45 | 0,1 | 51,9 | 11,5 |
| identidade x cobertura: identidade 90 %, cobertura 90 % | 72,9 | 0,44 | 0,1 | 52,1 | 11,6 |
| identidade x cobertura: identidade 92 %, cobertura 50 % | 61,7 | 0,47 | 0,1 | 57,7 | 8,1 |
| identidade x cobertura: identidade 92 %, cobertura 70 % | 59,9 | 0,47 | 0,1 | 57,8 | 8,1 |
| identidade x cobertura: identidade 92 %, cobertura 90 % | 57,2 | 0,46 | 0,1 | 57,9 | 8,1 |
| identidade x cobertura: identidade 95 %, cobertura 50 % | 36,7 | 0,48 | 0,1 | 67,6 | 2,5 |
| identidade x cobertura: identidade 95 %, cobertura 70 % | 35,6 | 0,47 | 0,1 | 67,7 | 2,5 |
| identidade x cobertura: identidade 95 %, cobertura 90 % | 34,2 | 0,47 | 0,1 | 67,7 | 2,6 |
| identidade x cobertura: identidade 97 %, cobertura 50 % | 17,9 | 0,46 | 0,1 | 74,5 | 1,7 |
| identidade x cobertura: identidade 97 %, cobertura 70 % | 17,3 | 0,46 | 0,1 | 74,7 | 1,7 |
| identidade x cobertura: identidade 97 %, cobertura 90 % | 16,7 | 0,47 | 0,1 | 74,9 | 1,7 |
| identidade x cobertura: identidade 99 %, cobertura 50 % | 1,0 | 0,47 | 0,1 | 74,6 | 0,4 |
| identidade x cobertura: identidade 99 %, cobertura 70 % | 0,9 | 0,49 | 0,1 | 73,6 | 0,4 |
| identidade x cobertura: identidade 99 %, cobertura 90 % | 0,9 | 0,46 | 0,1 | 74,5 | 0,0 |
| definição de identidade: com indels, identidade 80 % | 85,1 | 0,44 | 0,1 | 46,1 | 12,7 |
| definição de identidade: com indels, identidade 85 % | 75,5 | 0,44 | 0,1 | 50,6 | 11,8 |
| definição de identidade: com indels, identidade 90 % | 50,0 | 0,47 | 0,1 | 59,4 | 6,8 |
| definição de identidade: com indels, identidade 92 % | 37,8 | 0,48 | 0,1 | 64,8 | 2,9 |
| definição de identidade: com indels, identidade 95 % | 18,2 | 0,47 | 0,1 | 72,5 | 2,3 |
| definição de identidade: com indels, identidade 97 % | 5,2 | 0,43 | 0,1 | 77,3 | 0,6 |
| definição de identidade: com indels, identidade 99 % | 0,0 | – | – | – | – |
| filtro de abundância: sem filtro | 34,2 | 0,47 | 0,1 | 66,9 | 2,6 |
| filtro de abundância: >= 2 leituras (referência) | 34,2 | 0,47 | 0,1 | 67,7 | 2,6 |
| filtro de abundância: >= 5 leituras | 34,2 | 0,48 | 0,1 | 69,1 | 2,3 |
| filtro de abundância: >= 10 leituras | 34,2 | 0,50 | 0,1 | 70,7 | 1,8 |
| filtro de abundância: >= 0,1 % da biblioteca | 34,2 | 0,48 | 0,1 | 68,3 | 2,4 |
| filtro de abundância: >= 1 % da biblioteca | 34,2 | 0,55 | 0,1 | 72,3 | 1,5 |
| base de dados: SILVA 138.2 SSU NR99 | 77,0 | 0,44 | 0,1 | 46,9 | 13,6 |
| classificador: Emu 3.6.2, base NCBI, >= 2 leituras estimadas | 78,8 | 0,46 | 0,1 | 43,8 | 14,8 |
| classificador: Emu 3.6.2, base NCBI, sem filtro | 78,8 | 0,46 | 0,1 | 43,8 | 14,8 |

*Pseudom.: Pseudomonadota; Acidob.: Acidobacteriota; Classif. (%): percentagem sobre as leituras brutas; Pseudom. (%) e Acidob. (%): abundância relativa sobre as leituras classificadas. Os testes com identidade 99 % e com indels a 99 % deixam bibliotecas sem leituras; os testes em que a identidade ou a base mudam o peso dos filos estão acima. Em todos o valor de p exato é 0,1 (mínimo possível com 3 contra 3).*
