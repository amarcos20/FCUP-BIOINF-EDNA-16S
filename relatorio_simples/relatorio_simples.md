# Estudo da diversidade de procariotas em amostras naturais complexas em solo de jardim e de floresta: Sequenciação por Oxford Nanopore MinION do gene 16S rRNA

*Microbiomas do solo do Jardim Botânico do Porto, 16S completo por nanopore, 2025 e 2026. Unidade curricular de Sequenciação de Genomas e Metagenomas.*

## Em resumo

1. **Floresta e jardim parecem diferentes, mas com os nossos dados não o conseguimos provar.** Em 2025 há três amostras de cada solo. Com três contra três, o menor p que o teste consegue dar é 0,1, por mais diferentes que sejam. Observámos exatamente 0,1.
2. **A diferença parece real e não é um acaso fácil.** A separação (R² = 0,48) é igual à que vemos entre solos realmente diferentes num estudo público (Veselovsky et al. 2025) e muito maior do que entre partes do mesmo solo (R² ≈ 0,18). Isto é um indício forte, não uma prova.
3. **Juntar 2025 e 2026 reforça o indício.** Com nove amostras independentes, o solo separa-se (R² = 0,30; p = 0,035) e o ano não pesa (p = 0,79). Isto assume que o ano não tem efeito.
4. **A conclusão sobre a separação não depende dos parâmetros de análise.** Testámos 52 combinações (identidade, cobertura, janela de comprimento, base de dados, classificador). A separação floresta/jardim aguenta-se em 51.
5. **O que depende muito dos parâmetros são as percentagens.** Com 95 % de identidade só 34 % das leituras recebem género. Com 80 %, são 87 %. A proporção de Pseudomonadota vai de 68 % para 45 %. Estes números não são valores "reais" da comunidade.
6. **Em 2026 a sequenciação correu mal.** Em 6 das 10 bibliotecas ficaram menos de 100 leituras utilizáveis. Não há relação com a concentração nem com a pureza do DNA.
7. **A diferença de diversidade entre os solos não é fiável.** A riqueza e o índice de Shannon não diferem. O sentido da diferença de Shannon só se mantém em 31 de 52 cenários.

## 1. Pergunta e dados

**Pergunta:** a comunidade bacteriana do solo da floresta difere da do jardim?

| | 2025 | 2026 |
|---|---|---|
| Amostras de solo | 3 floresta, 3 jardim (SJ2 não tem leituras) | 5 solos (SJ4, SJ5, SF4, SF5, SF6) |
| Bibliotecas | 6 de solo + 1 comunidade simulada | 10 (cada solo com 10 e 20 ng de DNA) |
| Leituras por biblioteca | 5 500 a 7 600 | 28 a 20 750 |
| Bibliotecas utilizáveis (≥ 100 leituras retidas) | 6 | 4 |

Seguimos o fluxo do guião da aula (SGM_26): metadados, profundidade e filtragem, diversidade alfa, diversidade beta e composição. A tabela de contagens por género vem do EPI2ME (wf-16s). Voltámos a classificar as leituras com minimap2 contra a base NCBI 16S/18S e validámos o resultado: a correlação de Spearman média com o wf-16s é 0,99 e há 44 de 44 estatísticas iguais às do pacote vegan do R.

## 2. Profundidade: onde 2026 falhou

![Leituras por biblioteca](../results/python/figures/artigo/F2_profundidade.png)

- Em 2025 todas as bibliotecas de solo têm milhares de leituras retidas.
- Em 2026, **6 das 10 bibliotecas retiveram menos de 100 leituras**. Só funcionaram SJ4 a 10 e 20 ng, SF4 a 10 ng e SJ5 a 20 ng.
- A concentração de DNA e a razão A260/230 não explicam a falha (correlações de Spearman de −0,10 e −0,40, com n = 5).

**O que isto significa:** em 2026 há pouca informação, e só quatro bibliotecas entram nas comparações. A explicação provável é laboratorial (inibidores de PCR, fragmentação do DNA, desequilíbrio entre barcodes), mas não a conseguimos testar.

## 3. Diversidade alfa: não há diferença entre solos

| 2025 | Floresta | Jardim | p |
|---|---|---|---|
| Riqueza (géneros) | 128 ± 23 | 158 ± 44 | 0,4 |
| Shannon | 4,18 ± 0,10 | 4,16 ± 0,43 | 0,7 |

Com bibliotecas de profundidades tão diferentes, só a riqueza rarefeita é comparável. A 130 leituras, 2025 tem 63 ± 7 géneros e 2026 tem 62 ± 6. **Conclusão:** não há diferença de riqueza entre anos nem entre solos que os dados consigam detetar.

## 4. Diversidade beta: o resultado principal

![NMDS](../results/python/figures/artigo/F4_nmds.png)

*Cada ponto é uma biblioteca. Círculos: 2025. Triângulos: 2026. Stress = 0,06 (boa representação).*

| Teste | Resultado | Leitura simples |
|---|---|---|
| PERMANOVA, solo, 2025 (3 contra 3) | R² = 0,48; F = 3,6; p = 0,10 | Separam-se, mas p = 0,1 é o mínimo possível |
| ANOSIM, 2025 | R = 0,63; p = 0,10 | Idem |
| Dispersão (PERMDISP), 2025 | F = 9,5; p = 0,10 | O jardim é mais heterogéneo (0,29 contra 0,17 ao centroide) |
| PERMANOVA, solo, 2025 e 2026 (9 amostras independentes) | R² = 0,30; p = 0,035 | Separam-se |
| PERMANOVA, ano (9 amostras) | R² = 0,08; p = 0,79 | O ano não pesa |
| Réplica técnica SJ4 (10 contra 20 ng) | Bray-Curtis 0,19 | Mais parecidas entre si do que solos distintos (0,50, entre 0,29 e 0,69). Com a profundidade igualada a 130 leituras sobe para 0,37, por isso parte da semelhança vem da profundidade |

**Nota de cautela:** a PERMANOVA mistura "o centro é diferente" com "a dispersão é diferente". O jardim é mais disperso, por isso parte da separação pode ser dispersão e não localização.

## 5. Composição: quem lá está

![Filos](../results/python/figures/artigo/F5_filos.png)

- **Pseudomonadota** é o filo dominante em todos os solos e em todos os 52 cenários testados. Seguem-se Bacillota, Bacteroidota e Acidobacteriota. Não detetámos arqueias, porque o kit de 16S é para bactérias.
- Em SJ4 de 2026, Bacillota é 32 % (10 ng) e 29 % (20 ng), contra um máximo de 17 % em 2025. Pode ser variação local, e só temos uma amostra.
- Os géneros que mais contribuem para a diferença entre solos (SIMPER) são *Massilia*, *Bradyrhizobium*, *Sporosarcina*, *Usitatibacter* e *Ferruginibacter*. **Nenhum resiste à correção para testes múltiplos** (132 géneros testados, menor q = 0,39). São pistas para estudar, não resultados.

**Comunidade simulada (controlo):** três géneros de Yersiniaceae (*Rahnella*, *Ewingella*, *Rouxiella*) somam 96,6 % das leituras classificadas, como esperado. Os 12,9 % de leituras sem classificação e os 7 géneros adicionais (3 abaixo de 0,1 %) dão uma ideia do ruído do método.

## 6. Testámos além do guião: e se mudarmos os parâmetros?

No guião há um só conjunto de parâmetros. Repetimos a análise das seis bibliotecas de solo de 2025 variando um parâmetro de cada vez:

| O que mudámos | Efeito |
|---|---|
| **Identidade mínima** 95 % → 80 % | Leituras classificadas: 34 % → 87 %. Géneros por biblioteca: 142 → 305. Pseudomonadota: 68 % → 45 % |
| **Identidade 99 %** | Quase nada classifica (0,9 %) |
| **Cobertura** 50 % → 90 % | A 95 % de identidade quase não muda (37 % → 34 %). A 80 % muda mais (96 % → 87 %) |
| **Com indels** na identidade | A 95 %, classifica 18 % em vez de 34 % |
| **Base SILVA** em vez de NCBI | 77 % classificadas; Pseudomonadota 47 %; Acidobacteriota 14 % (era 3 %) |
| **Emu** em vez de minimap2 | 79 % classificadas; Pseudomonadota 44 % |
| **Janela 1300–1600 pb**, leituras brutas | Perde cerca de 39 % das leituras; classificadas 24 % |
| **Aparar adaptadores e barcodes**, com ou sem filtro de qualidade | A janela deixa de importar; nenhuma das 13 conclusões muda |
| **Filtro de abundância** | Muda os números, não a separação |

![Efeito dos parâmetros](../results/python/figures/artigo/F8_parametros.png)

**O que fica:** em todas as variações o R² da separação floresta/jardim fica entre 0,43 e 0,49, e a separação é a melhor das 10 partições possíveis em 51 de 52 cenários. **Aquilo que se mantém é a separação. O que muda é quanta "comunidade" se vê.** Por isso, o limiar de identidade tem de ser sempre indicado.

Isto também mostra que 34 % de leituras classificadas não significa um solo "difícil": as leituras de solo têm identidade típica de 91–93 % com a referência (contra 98 % na comunidade simulada). Muitos géneros do solo simplesmente não estão na base.

## 7. Comparação com um estudo a sério: Veselovsky et al. (2025)

Veselovsky et al. (2025, *Front. Microbiol.*) sequenciaram três solos com várias réplicas e plataformas. As leituras de nanopore são públicas (PRJNA1190309). Reprocessámos 48 bibliotecas com a mesma análise. A pergunta era: **o R² = 0,48 que obtivemos com 3 contra 3 é compatível com solos realmente diferentes, ou com ruído?**

![Sorteios de 3 contra 3](../results/python/figures/artigo/F9_sorteios.png)

| Em Veselovsky, sorteios de 3 contra 3 | R² mediano | A divisão verdadeira é a melhor partição |
|---|---|---|
| Entre solos diferentes | 0,46 a 0,53 | 99,9 a 100 % dos casos |
| Dentro do mesmo solo (divisão arbitrária) | 0,18 a 0,19 | 10 a 13 % (o acaso dá 10 %) |
| **Os nossos 2025** | **0,48** | Sim, a melhor das 10 partições possíveis |

- **O nosso R² cai no intervalo de solos diferentes** e está longe do de amostras do mesmo solo.
- Mesmo em Veselovsky, com solos tão diferentes, o p exato com 3 contra 3 é 0,1. Com 4 por grupo desce para 0,03 e com 6 para 0,002. **O problema é o desenho, e não os nossos dados serem fracos.**
- As leituras são parecidas: 31 % classificadas contra os nossos 34 %, e identidade mediana de 93,5 % contra 93,7 %. O método comporta-se do mesmo modo nos dois conjuntos.
- Em Veselovsky o solo explica R² = 0,41 da composição (p = 0,0002), mas a dispersão também difere (PERMDISP significativo), tal como nos nossos dados.

## 8. O que não conseguimos concluir

- **Que floresta e jardim sejam estatisticamente diferentes.** Faltam amostras: com três por grupo, é impossível.
- **Que géneros específicos distinguem os solos.** Nenhum passa a correção para testes múltiplos.
- **Que o jardim tenha mais ou menos diversidade do que a floresta.** O sentido varia com os parâmetros.
- **Quais são as abundâncias reais.** Dependem do limiar de identidade e da base. Sem uma comunidade de solo de composição conhecida, não sabemos qual dos perfis se aproxima mais da realidade.
- **Que 2026 seja comparável a 2025.** Só há quatro bibliotecas utilizáveis e uma amostra (SJ4) domina.
- **Se os barcodes 07 e 08 de 2026 estão trocados.** Se estiverem, o R² do solo com 2025 e 2026 sobe de 0,29 para 0,40 (p = 0,008). Precisa de confirmação do docente.
- **Que as amostras SJ4 de 2025 e de 2026 sejam o mesmo solo.** Partilham o nome, mas são solos diferentes.

## 9. Conclusão

Com os dados que temos, **não podemos afirmar que o solo da floresta e o do jardim são diferentes, mas há bons indícios de que são**: a separação é consistente em 51 de 52 combinações de parâmetros, é do tamanho da de solos realmente distintos num estudo público, e reforça-se quando juntamos 2025 e 2026 (p = 0,035).

O que falta é laboratorial e não computacional: **mais amostras independentes por solo (pelo menos 4 a 6) e bibliotecas de 2026 com leituras suficientes**, preparadas com os barcodes agrupados em quantidades iguais. Com isso, o mesmo pipeline daria uma resposta com p abaixo de 0,05.

---

*Todo o código, as tabelas e os parâmetros estão em https://github.com/amarcos20/FCUP-BIOINF-EDNA-16S (tabelas em `results/python/tables/`). Os números vêm da análise com o SGM_26 no commit `59a27f0`.*
