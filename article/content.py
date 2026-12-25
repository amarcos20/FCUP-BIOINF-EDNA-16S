"""Conteúdo do artigo (português europeu). Os números vêm das tabelas em results/python/tables/."""
import json
from pathlib import Path

import pandas as pd

T = Path(__file__).resolve().parents[1] / "results" / "python" / "tables"
K = json.load(open(T / "chave.json"))
SW = pd.read_csv(T / "S1_varrimento_upstream.tsv", sep="\t")
VAL = pd.read_csv(T / "S0_validacao_minimap_vs_wf.tsv", sep="\t")
X1 = pd.read_csv(T / "X1_filtro_abundancia.tsv", sep="\t")
X2 = pd.read_csv(T / "X2_metrica_nivel.tsv", sep="\t")
X3 = pd.read_csv(T / "X3_alfa_solo.tsv", sep="\t")
X7 = pd.read_csv(T / "X7_taxa_diferenciais.tsv", sep="\t")
X10 = pd.read_csv(T / "X10_qualidade_dna_2026.tsv", sep="\t")
DEP = pd.read_csv(T / "profundidade.tsv", sep="\t")
ALFA = pd.read_csv(T / "alfa.tsv", sep="\t", index_col=0)
QC = pd.read_csv(T.parent / "fastq_qc.tsv", sep="\t").set_index("amostra")
XA = pd.read_csv(T / "X4_alfa_sem_filtro.tsv", sep="\t", index_col=0)
XA = XA[XA.Leituras >= 100].sort_values(["Ano", "Solo", "Biblioteca"])
SIMPER = pd.read_csv(T / "X7_simper_top15.tsv", sep="\t")
P1 = pd.read_csv(T / "P1_parametros.tsv", sep="\t")
V0 = pd.read_csv(T / "V0_amostras.tsv", sep="\t")
V2 = pd.read_csv(T / "V2_resumo.tsv", sep="\t")
V3 = pd.read_csv(T / "V3_bibliotecas.tsv", sep="\t")
V5 = pd.read_csv(T / "V5_completo.tsv", sep="\t")


STRESS = json.load(open(T / "nmds_vegan.json"))["stress"]


ROB = pd.read_csv(T / "robustez_resumo.tsv", sep="\t")


def rob(inicio, familia=None):
    """(cenários em que a conclusão se mantém, cenários testados)."""
    r = ROB[ROB.conclusao.str.startswith(inicio) & ((ROB.escolha == familia) if familia else True)]
    return int(r.mantem.sum()), int(r.testadas.sum())


ROB_SEP, ROB_SHAN, ROB_FILO = rob("Floresta/Jardim"), rob("Shannon"), rob("Filo dominante")


def pt(x, nd=2):
    """Número com vírgula decimal."""
    return f"{x:.{nd}f}".replace(".", ",")


def sw(i, c, lmin=800, lmax=2000, defn="ident"):
    r = SW[(SW.definicao == defn) & (SW.identidade == i) & (SW.cobertura == c) & (SW.len_min == lmin) & (SW.len_max.astype(str) == str(float(lmax) if lmax < 10**6 else float("inf")))]
    return r.iloc[0]


TITLE = ("Microbiomas do solo do Jardim Botânico do Porto por sequenciação nanopore do gene 16S completo: "
         "efeito dos parâmetros de análise")
TITLE_LINE = f"**{TITLE}**"
# Os números de estudante ficam num ficheiro local, fora do git (article/autores.local.txt, uma linha).
_local = Path(__file__).with_name("autores.local.txt")
AUTHORS = _local.read_text(encoding="utf-8").strip() if _local.exists() else "Marcos, Afonso^a^; Afonso, Pedro^a^"
SHORT_AUTHORS = "Marcos & Afonso"
AFFILIATIONS = ["^a^Departamento de Biologia, Faculdade de Ciências da Universidade do Porto (FCUP), Rua do Campo Alegre 1021 1055, 4169-007 Porto, Portugal"]
KEYWORDS = "16S rRNA; nanopore; microbioma do solo; parâmetros de análise; PERMANOVA; subamostragem"

# ---- números usados no texto
n25 = K["n_2025"]
pm = K["permanova_solo_2025_bray_genero"]
pm_all = K["permanova_solo_sem_pseudorep"]
pm_ano = K["permanova_ano_sem_pseudorep"]
b95, b90, b85, b99 = sw(95, 90), sw(90, 70), sw(85, 70), sw(99, 90)
v_corr = VAL.Spearman_generos.mean()
unc = DEP[(DEP.Ano == 2025) & DEP.Solo.isin(["Floresta", "Jardim"])].Nao_classificadas_pct
b95_estrita = sw(95, 90, defn="ident_estrita")
j_ref = sw(95, 90)

ref = P1[P1.grupo == "referência"].iloc[0]
a80 = P1[P1.opcao == "identidade 80 %, cobertura 90 %"].iloc[0]
silva = P1[P1.base == "silva"].iloc[0]
emu = P1[P1.opcao.str.contains("estimadas")].iloc[0]
bruta1316 = P1[P1.opcao == "1300-1600"].iloc[0]
apar = P1[P1.grupo.isin(["janela, leituras aparadas"])]
com_stat = P1.dropna(subset=["R2"])
n_best = int(com_stat.melhor_particao.astype(bool).sum())
filo_min, filo_max = com_stat.pct_Pseudomonadota.min(), com_stat.pct_Pseudomonadota.max()

# Veselovsky
ves_solo, ves_solo_u = V5.iloc[0], V5.iloc[2]
ves_disp = V5.iloc[3]
ves_sh = V5[V5.analise.str.startswith("alfa Shannon")].iloc[0]
ves_ri = V5[V5.analise.str.startswith("alfa Riqueza")].iloc[0]
V2a = V2[(V2.n == 3) & (V2.modo == "todas as profundidades")]
V2e, V2d = V2a[V2a.tipo == "entre solos"], V2a[V2a.tipo == "dentro do solo"]
V20 = V2[(V2.n == 3) & (V2.modo == "0-10 cm")]
V20e, V20d = V20[V20.tipo == "entre solos"], V20[V20.tipo == "dentro do solo"]
nossa = V2.dropna(subset=["nossa_R2"]).iloc[0]
vm = V3[V3.conjunto == "Veselovsky 2025"].mean(numeric_only=True)
nm = V3[V3.conjunto == "JBP 2025"].mean(numeric_only=True)
n_ves = len(V0)
dep26 = DEP[(DEP.Ano == 2026) & DEP.Total.notna()]
pobres26 = int((dep26.Retidas < 100).sum())

p_min = min(emu.pct_Pseudomonadota, a80.pct_Pseudomonadota, silva.pct_Pseudomonadota)
p_max = max(emu.pct_Pseudomonadota, a80.pct_Pseudomonadota, silva.pct_Pseudomonadota)
ABSTRACT = (
    "A composição taxonómica por sequenciação nanopore do 16S rRNA completo depende dos parâmetros de análise. "
    "Avaliou-se esse efeito em solos do Jardim Botânico do Porto (2025 e 2026). "
    f"O limiar de identidade foi decisivo: a 95 %, {pt(ref.pct_classificadas, 0)} % das leituras de solo receberam género, contra {pt(a80.pct_classificadas, 0)} % a 80 %. "
    f"Pseudomonadota representou {pt(ref.pct_Pseudomonadota, 0)} % a 95 %, descendo para {pt(p_min, 0)}–{pt(p_max, 0)} % a 80 % de identidade ou com SILVA ou Emu. "
    "Aparar leituras ou alterar a janela não mudou as conclusões. "
    f"Em 2025, floresta e jardim separaram-se (R² = {pt(pm['R2'])}; p = 0,1, mínimo possível). "
    f"Em três solos de Veselovsky et al. (2025), reamostragens equivalentes identificaram a divisão verdadeira em {pt(V2e.pct_melhor_particao.min(), 1)}–100 % dos casos. "
    f"Juntando 2025 e 2026 ({K['n_sem_pseudorep']} amostras independentes), floresta e jardim separam-se (R² = {pt(pm_all['R2'])}; p exato = 0,029; 2026 com poucas leituras)."
)
assert V0.solo.nunique() == 3
assert len(ABSTRACT.split()) <= 150, len(ABSTRACT.split())


def lin_sorteios(d):
    return [[r.comparacao.replace(" (divisão arbitrária)", ""), int(r.sorteios), pt(r.pct_melhor_particao, 1), pt(r.R2_mediana), f"{pt(r.R2_p25)}–{pt(r.R2_p75)}",
             pt(r.omega2_mediana), pt(r.pct_sorteios_R2_ge_nossa, 0) if r.tipo == "entre solos" else pt(r.pct_sorteios_R2_ge_nossa, 1)] for r in d.itertuples()]


BLOCKS = [
    ("h1", "Introdução"),
    ("p", "O solo é um dos ambientes microbianos mais diversos e menos caracterizados.^1^ A sequenciação do gene 16S rRNA completo, com cerca de 1,5 kb, por tecnologia nanopore "
          "melhora a resolução taxonómica em relação a regiões curtas,^2,3^ embora apresente uma maior taxa de erro por leitura. O workflow EPI2ME wf-16s^4^ alinha as leituras "
          "a uma base de referência com o minimap2^5^ e atribui a taxonomia do NCBI.^6^ Os resultados obtidos dependem de limiares, como o comprimento, a identidade e a cobertura, "
          "cuja influência nem sempre é quantificada."),
    ("p", "Este trabalho analisa o gene 16S completo de solos de floresta e de jardim do Jardim Botânico do Porto, sequenciados em 2025 e 2026. "
          "Espera-se que o maneio do jardim e a cobertura vegetal da floresta originem comunidades microbianas distintas. "
          "Procura-se determinar se os dois solos apresentam comunidades diferentes, avaliar em que medida essa resposta e o perfil taxonómico dependem dos parâmetros de análise, "
          "nomeadamente da janela de comprimento, aparagem, identidade, cobertura, filtro de abundância, base de dados e classificador, e comparar a separação observada com a de um conjunto público "
          "de Veselovsky et al. (2025), reprocessado sob as mesmas condições."),

    ("h1", "Material e Métodos"),
    ("h2", "Dados"),
    ("p", "As turmas de 2025 e de 2026 da unidade curricular de Sequenciação de Genomas e Metagenomas colheram o solo e sequenciaram as bibliotecas. "
          "Em 2025 foram obtidas leituras FASTQ de sete amostras de solo, três de floresta, SF1–SF3, e quatro de jardim, SJ1–SJ4, além de uma comunidade simulada constituída por sete isolados bacterianos de folhas e raízes de eucalipto: "
          "*Curtobacterium flaccumfaciens*, *Bacillus* (*B. altitudinis*/*B. stratosphericus*/*B. aerius*/*B. aerophilus*), *Rossellomorea* (*R. marisflavi*/*R. aquimaris*), *Janthinobacterium* (*J. psychrotolerans*/*J. lividum*), *Rahnella victoriana*, *Pseudomonas* (*P. lurida*/*P. tolaasii*) e *Novosphingobium* (*N. rosa*/*N. terrae*/*N. arvoryzae*). "
          "Em 2026, a colheita decorreu a 9 de novembro de 2026, entre as 11h59 e as 12h07, até cerca de 1 cm de profundidade em cinco solos, SJ4, SJ5, SF4, SF5 e SF6, preparados com 10 e 20 ng de DNA na reação de PCR, perfazendo 10 bibliotecas; após confirmação laboratorial com a equipa docente, corrigiu-se nos metadados a troca entre os barcodes 07 (SJ5 20 ng) e 08 (SF4 20 ng). "
          "A amostra SJ2 de 2025 não possui leituras na pasta de dados, pelo que a comparação desse ano utiliza seis bibliotecas de solo. "
          "As coordenadas de 2026 encontram-se em formatos heterogéneos e foram uniformizadas para a área do Jardim Botânico do Porto, em torno de 41,15° N e 8,64° O. Os barcodes 18–20 de 2025 contêm apenas 1–2 leituras e foram tratados como ruído."),
    ("p", "O DNA do solo foi extraído com o DNeasy PowerSoil Pro Kit da Qiagen e quantificado com o Qubit 1X dsDNA HS Assay Kit da Thermo Fisher Scientific; em 2026, devido a extrações insuficientes em aula, as extrações foram repetidas e quantificadas no CIIMAR antes da PCR, sendo os extratos diluídos 10 vezes para preparar 10 ou 20 ng de DNA em 15 µl por reação. "
          "As bibliotecas foram preparadas com o Rapid Sequencing DNA - 16S Barcoding Kit 24 V14 da Oxford Nanopore Technologies, referência SQK-16S114.24, com amplificação por PCR de 25 ciclos a 95 °C durante 20 s, 55 °C durante 30 s e 65 °C durante 2 min, após desnaturação inicial de 1 min a 95 °C e com extensão final de 5 min a 65 °C. "
          "Após paragem com EDTA e quantificação pós-PCR em Qubit, os produtos com *barcode* foram reunidos em *pool*, visando proporções equimolares até 116,18 ng por biblioteca num volume máximo de 37 µl em 2026, purificados com esferas AMPure XP na razão de 0,6×, e carregados em 50 fmol na célula de fluxo FLO-MIN114 (R10.4.1). "
          "A sequenciação decorreu em plataforma MinION/GridION em duas corridas, iniciadas a 20 de outubro de 2025 (célula de fluxo FBE20984) e a 27 de novembro de 2026 (célula de fluxo FBF64065), geridas pelo software MinKNOW v6.5.7 da Oxford Nanopore Technologies, Oxford, UK, que executa automaticamente o *basecalling* integrado através do Dorado com o modelo *High Accuracy* v5.0.0, dna_r10.4.1_e8.2_400bps_hac@v5.0.0."),
    ("p", "A Figura 1 resume todas as etapas laboratoriais e bioinformáticas seguidas desde a colheita do solo até à análise estatística."),
    ("fig", "article/assets/F0_fluxo_trabalho.png",
     "Fluxo experimental e bioinformático. Do solo à extração, quantificação, barcoding e sequenciação Nanopore; as leituras passam pelo wf-16s e a contagem resultante é analisada em Python e R."),
    ("h2", "Parâmetros de referência"),
    ("p", "O wf-16s v1.6.1 foi executado com Nextflow e Apptainer,^7^ recorrendo ao minimap2 e à base NCBI 16S/18S do EPI2ME, composta por 30 345 sequências, "
          "com leituras brutas de 800–2000 pb, identidade ≥ 95 %, cobertura da referência ≥ 90 % e classificação ao nível do género. "
          "Este conjunto é designado como parâmetros de referência. Considerou-se apenas como género qualquer táxon com pelo menos duas leituras numa biblioteca. "
          "A identidade corresponde à razão entre correspondências e a soma de correspondências e substituições, não contabilizando indels, tal como no wf-16s."),
    ("h2", "Efeito dos parâmetros"),
    ("p", "As leituras foram alinhadas uma única vez com o minimap2 2.28 usando a opção *-cx map-ont* e retendo apenas o alinhamento primário, sendo os géneros reatribuídos em Python a partir dos ficheiros PAF. "
          f"Esta reclassificação reproduz o wf-16s, com uma correlação de Spearman média de {pt(v_corr)} entre as contagens por género e uma diferença de 0,1–0,5 % nas leituras classificadas. "
          "Nas seis bibliotecas de solo de 2025, variou-se um parâmetro de cada vez: a identidade entre 80 e 99 %, a cobertura entre 50 e 90 %, a definição de identidade incluindo indels, a janela de comprimento, "
          "o filtro de abundância, a base de dados com recurso à SILVA 138.2 SSU NR99^8^ e o classificador Emu 3.6.2,^9^ que atribui cada leitura ao nível da espécie por máxima verosimilhança sem limiar de identidade. "
          "Adicionalmente, os adaptadores e barcodes foram removidos com o Porechop^10^ e as leituras filtradas para qualidade Q ≥ 10 com o Chopper.^11^ "
          "A tabela completa dos testes encontra-se no material suplementar. Em todos os testes com análise estatística, calculou-se o R² da PERMANOVA e verificou-se se a divisão entre floresta e jardim correspondia à melhor das 10 partições possíveis. "
          "A fração de leituras classificadas é calculada sobre o total de leituras brutas, ao passo que a abundância relativa dos filos e géneros é calculada sobre as leituras classificadas ao nível do género."),
    ("h2", "Análise a jusante"),
    ("p", "Calcularam-se a riqueza e o índice de Shannon, a distância de Bray-Curtis^12^ sobre abundâncias relativas, a ordenação NMDS^13^ com a função *metaMDS* do pacote *vegan*^14^ e a composição por filo e género, "
          "utilizando pandas, NumPy e SciPy.^15–17^ Os testes estatísticos estão implementados no módulo *edna.py*, nomeadamente PERMANOVA,^18^ PERMDISP,^19^ ANOSIM,^20^ teste de Mantel,^21^ SIMPER^20^ e correção de Benjamini-Hochberg,^22^ "
          "com 4 999 a 9 999 permutações nos testes globais e teste exato em desenhos de três contra três e de quatro contra quatro. As estatísticas da PERMANOVA, do ANOSIM e do PERMDISP foram validadas face ao *vegan*.^14^ "
          "Incluíram-se ainda os índices de Pielou, Chao1^23^ e cobertura de Good,^24^ rarefação a 130 leituras,^25^ quatro métricas de distância, designadamente Bray-Curtis, Jaccard, Hellinger e Aitchison,^26^ em cinco níveis taxonómicos, "
          "táxones diferenciais por transformação CLR com teste de Mann-Whitney,^27^ bem como a avaliação do efeito do ano e da quantidade de DNA. "
          "Como as duas bibliotecas de uma mesma amostra constituem réplicas técnicas, repetiu-se a PERMANOVA utilizando apenas uma biblioteca por amostra, selecionando a de maior profundidade, para evitar pseudo-replicação."),
    ("h2", "Conjunto público de Veselovsky et al. (2025)"),
    ("p", f"Reprocessaram-se as leituras públicas de Veselovsky et al. (2025)^28^ do BioProject PRJNA1190309, totalizando {n_ves} bibliotecas de {V0.solo.nunique()} tipos de solo. "
          "Cada biblioteca foi subamostrada a 6 500 leituras brutas com semente fixa, aplicando-se o mesmo procedimento às seis bibliotecas de solo de 2025. "
          "A unidade independente considerada é a parcela, definida por solo, variante e réplica, pelo que as duas profundidades da mesma réplica contam como uma única unidade. "
          "O conjunto completo foi analisado quanto à diversidade alfa, ordenação NMDS, PERMANOVA, PERMDISP e composição taxonómica. Para estabelecer uma comparação direta com o desenho de 2025, realizaram-se reamostragens de 3 amostras independentes contra 3 para cada par de solos, "
          "num total de 1 000 sorteios ou todas as combinações possíveis quando inferiores, evitando duas bibliotecas da mesma parcela; o procedimento foi repetido com 4, 5 e 6 amostras por grupo. "
          "Em cada reamostragem registaram-se o R², o ómega-quadrado, correspondente ao R² ajustado para o viés do número de amostras, e se a divisão verdadeira constituía a melhor das partições possíveis, entre as 10 permitidas pelo desenho 3 contra 3. "
          "Como controlo, efetuaram-se divisões arbitrárias de amostras do mesmo solo, cuja probabilidade ao acaso é de 10 %. Os sorteios decorreram tanto com todas as profundidades como apenas na camada superficial de 0–10 cm. "
          "Os dados de Veselovsky não foram combinados com os de 2025 em nenhuma análise."),
    ("h2", "Reprodutibilidade"),
    ("p", "Todo o processamento posterior ao wf-16s é executado através de um único comando *make* numa imagem Apptainer com versões fixadas de Python 3.14, R 4.5 e *vegan* 2.7-5, enquanto o wf-16s corre fora dessa imagem, gerido pelo Nextflow."),

    ("h1", "Resultados"),
    ("h2", "As leituras apresentam cerca de 1,6 kb e a janela de comprimento tem impacto reduzido"),
    ("p", f"As leituras de 2025 têm uma mediana de {pt(QC.loc['barcode01_2025','len_mediana'], 0)} pb, valor compatível com o gene completo acrescido dos adaptadores (Fig. 2). "
          f"A janela de 800–2000 pb retém 93–97 % das leituras de cada biblioteca de 2025 e permite classificar {pt(j_ref.pct_classificadas, 1)} % das leituras de solo. "
          f"O estreitamento da janela para 1300–1600 pb em leituras brutas reduz a fração classificada para {pt(bruta1316.pct_classificadas, 0)} %, uma vez que apenas cerca de 61 % das leituras são retidas, alterando o R² para {pt(bruta1316.R2)}. "
          f"Após a remoção de adaptadores e barcodes e a filtragem por qualidade, a janela deixa de influenciar os resultados, mantendo-se um R² de {pt(apar.R2.min(), 3)} em todos os testes e uma fração classificada entre {pt(apar.pct_classificadas.min(), 1)} e {pt(apar.pct_classificadas.max(), 1)} %. "
          "Ao repetir toda a análise a jusante com leituras aparadas e janela de 1300–1600 pb, nenhuma das conclusões de diversidade alfa, beta ou composição se altera."),
    ("p", "A Figura 2 apresenta a distribuição dos comprimentos das leituras em 2025 e 2026, bem como a fração retida em cada janela testada."),
    ("fig", "results/python/figures/artigo/F1_comprimentos.png",
     "Comprimento das leituras. Em cima: distribuição por ano, onde as linhas marcam as janelas de comprimento. Em baixo: percentagem de leituras retidas em cada janela."),
    ("h2", "A identidade mínima, a base e o classificador definem o perfil taxonómico"),
    ("p", f"Com uma identidade mínima de 95 %, entre {pt(unc.min(), 0)} e {pt(unc.max(), 0)} % das leituras de solo de 2025 permanecem sem atribuição de género, face a 13 % na comunidade simulada. "
          f"Com 90 % de cobertura da referência, a fração classificada sobe de {pt(b95.pct_classificadas, 0)} % (a 95 % de identidade) para {pt(sw(90, 90).pct_classificadas, 0)} % (a 90 %) e {pt(sw(85, 90).pct_classificadas, 0)} % (a 85 %), e desce para {pt(b99.pct_classificadas, 0)} % a 99 % (Fig. 3 e 4, Tab. 1); reduzindo a cobertura para 70 %, atinge {pt(b90.pct_classificadas, 0)} % a 90 % de identidade e {pt(b85.pct_classificadas, 0)} % a 85 %. "
          f"A riqueza média sobe de {pt(b95.riqueza_media, 0)} (95 % de identidade e 90 % de cobertura) para {pt(b85.riqueza_media, 0)} géneros por biblioteca (85 % de identidade e 70 % de cobertura). "
          f"A inclusão de indels na definição de identidade reduz a fração classificada a 95 % de {pt(b95.pct_classificadas, 0)} para {pt(b95_estrita.pct_classificadas, 0)} %."),
    ("p", f"A proporção dos filos acompanha a variação do limiar. Pseudomonadota representa {pt(ref.pct_Pseudomonadota, 0)} % nos parâmetros de referência, {pt(a80.pct_Pseudomonadota, 0)} % com identidade de 80 %, {pt(silva.pct_Pseudomonadota, 0)} % com a base SILVA e {pt(emu.pct_Pseudomonadota, 0)} % com o Emu. "
          f"Acidobacteriota varia entre {pt(ref.pct_Acidobacteriota, 1)} % na referência e {pt(silva.pct_Acidobacteriota, 1)} % com SILVA ou {pt(emu.pct_Acidobacteriota, 1)} % com Emu (Fig. 4). "
          f"Embora Pseudomonadota seja o filo dominante nos dois solos em todos os testes com estatística, a sua abundância relativa oscila entre {pt(filo_min, 0)} % e {pt(filo_max, 0)} %."),
    ("p", "A Figura 3 resume o efeito conjunto da identidade mínima e da cobertura na fração de leituras classificadas, evidenciando que a maior quebra ocorre entre 90 % e 95 % de identidade e acima deste limiar, enquanto a cobertura tem impacto reduzido."),
    ("fig", "results/python/figures/artigo/F3_varrimento.png",
     "Efeito da identidade mínima e da cobertura da referência na janela de 800–2000 pb, para as bibliotecas de solo de 2025. A linha tracejada marca o limiar de referência de 95 %."),
    ("p", "Na Figura 4 comparam-se todos os testes de parâmetros lado a lado: a alteração dos limiares, da base de dados ou do classificador modifica a fração classificada e as proporções relativas dos filos, mas mantém estável o R² da separação entre solos."),
    ("fig", "results/python/figures/artigo/F8_parametros.png",
     "Em cima: identidade mínima, percentagem de leituras classificadas e proporção de dois filos com cobertura de 90 %. Ao meio: variação da janela e aparagem, SILVA e Emu. Em baixo: R² do solo em cada teste, com a linha a indicar a referência."),
    ("p", "A Tabela 1 sintetiza os valores obtidos neste varrimento, permitindo comparar diretamente a fração classificada, a riqueza e o R² entre limiares."),
    ("table", "Varrimento dos parâmetros do upstream nas bibliotecas de solo de 2025.",
     ["Identidade", "Cob.", "Janela (pb)", "Classif. (%)", "Gén.", "Riq.", "R² solo"],
     [[f"{int(r.identidade)} %" + (" (com indels)" if r.definicao == "ident_estrita" else ""), f"{int(r.cobertura)} %",
       f"{int(r.len_min)}–{'∞' if r.len_max == float('inf') else int(r.len_max)}",
       pt(r.pct_classificadas, 1), int(r.generos_total), pt(r.riqueza_media, 0), pt(r.R2_solo)] for r in SW.itertuples()
      if (r.definicao == "ident" and r.cobertura == 90 and r.len_min == 800 and r.identidade in (80, 85, 90, 95, 97, 99))
      or (r.definicao == "ident" and r.len_min != 800 and r.identidade == 95)
      or (r.definicao == "ident_estrita" and r.identidade in (85, 95))],
     "Gén.: géneros com pelo menos 2 leituras numa biblioteca; Riq.: riqueza média por biblioteca. R² do solo: PERMANOVA (Bray-Curtis, teste exato com 10 partições).",
     [1.7, 0.9, 1.5, 1.3, 1.1, 1.1, 1.0], 5.8),
    ("p", f"A separação entre floresta e jardim mantém-se consistente ao longo dos testes: a divisão verdadeira constitui a melhor das 10 partições em {n_best} de {len(com_stat)} testes com estatística, "
          f"apresentando valores de R² entre {pt(com_stat.R2.min())} e {pt(com_stat.R2.max())}. "
          f"Nos {ROB_SEP[1]} cenários adicionais avaliados, que abrangem a distância, o nível taxonómico, o filtro, a identidade e cobertura, a janela e a definição de identidade, "
          f"a separação persiste em {ROB_SEP[0]}, o filo dominante em {ROB_FILO[0]} de {ROB_FILO[1]} e o sentido da diferença do índice de Shannon em apenas {ROB_SHAN[0]} (Tab. 2). "
          "Tanto os 44 testes como os 52 cenários partilham as mesmas leituras de 2025, pelo que não constituem testes independentes."),
    ("table", "Cenários de solo de 2025 em que cada conclusão se mantém.",
     ["Escolha alterada", "Separação", "Shannon", "Filo"],
     [[f.capitalize()] + ["{}/{}".format(*rob(c, f)) for c in ("Floresta/Jardim", "Shannon", "Filo dominante")]
      for f in ("distância", "nível taxonómico", "filtro de abundância", "identidade e cobertura", "janela de comprimento", "definição de identidade")],
     "Referência: parâmetros de referência. Separação: p exato = 0,1; Shannon: mesmo sinal da diferença entre solos.",
     [2.8, 1.3, 1.3, 1.1], 6.2),

    ("h2", "Floresta e Jardim: separação sugestiva com poder estatístico limitado"),
    ("p", f"Em 2025, com o filtro de referência de pelo menos duas leituras por género, a riqueza e o índice de Shannon não diferem entre floresta e jardim, registando-se valores de riqueza de {X3.iloc[0].Floresta.replace('.', ',')} e {X3.iloc[0].Jardim.replace('.', ',')} e um valor de p de Mann-Whitney de {pt(X3.iloc[0].p_MW, 1)}. "
          f"A rarefação a 130 leituras, aplicada como patamar deliberadamente conservador para igualar todas as bibliotecas utilizáveis (que variam entre 1 215 e 5 263 leituras classificadas), iguala a riqueza entre 2025 e 2026, com médias de {pt(K['riqueza_rarefeita130_por_ano']['mean']['2025'], 0)} ± {pt(K['riqueza_rarefeita130_por_ano']['std']['2025'], 0)} e "
          f"{pt(K['riqueza_rarefeita130_por_ano']['mean']['2026'], 0)} ± {pt(K['riqueza_rarefeita130_por_ano']['std']['2026'], 0)}, sem diferença de riqueza entre anos depois de igualar a profundidade (Fig. 5, Tab. 3). "
          f"Na ordenação NMDS, a composição separa os dois solos (Fig. 6; PERMANOVA R² = {pt(pm['R2'])}, F = {pt(pm['F'])}). "
          f"Contudo, com três amostras por grupo existem apenas 10 partições possíveis dos rótulos, pelo que o menor valor de p obtenível é 0,1, precisamente o valor observado ({pt(pm['p'], 2)}), não atingindo significância estatística convencional. "
          f"Tanto o ANOSIM, com R = {pt(K['anosim_solo_2025']['R'])}, como o PERMDISP, com F = {pt(K['permdisp_solo_2025']['F'], 1)} e p = {pt(K['permdisp_solo_2025']['p'], 2)}, apresentam o mesmo valor de p. "
          "A distância média ao centroide é cerca de 1,7 vezes superior no jardim, com 0,29 face a 0,17 na floresta, o que sugere que o resultado da PERMANOVA pode refletir simultaneamente diferenças de localização e de dispersão. "
          f"Ao incluir as {K['n_sem_pseudorep']} amostras independentes de 2025 e 2026, obtém-se R² = {pt(pm_all['R2'])} e p exato = 0,029 (a divisão verdadeira é a melhor das 35 partições possíveis), sem efeito detetável do ano (R² = {pt(pm_ano['R2'])}; p = {pt(pm_ano['p'], 2)})."),
    ("p", f"Não se detetou correlação significativa entre a dissimilaridade de Bray-Curtis e a distância geográfica em 2025 (Mantel, ρ = {pt(K['mantel_2025']['r_spearman'])}; p = {pt(K['mantel_2025']['p'])}), "
          f"embora as amostras distem no máximo {pt(K['mantel_2025']['dist_max_m'], 0)} m e o teste abranja apenas uma escala local. "
          "Sem filtro de abundância, a cobertura de Good situa-se entre 0,95 e 0,98 em 2025 e entre 0,94 e 0,98 nas quatro bibliotecas utilizáveis de 2026."),
    ("p", "A Tabela 3 apresenta os índices de diversidade alfa e a cobertura de Good para todas as bibliotecas com pelo menos 100 leituras classificadas."),
    ("table", "Diversidade alfa das bibliotecas com pelo menos 100 leituras classificadas, sem filtro de abundância.",
     ["Ano", "Biblioteca", "Solo", "Leit. class.", "Gén.", "Chao1", "Shan.", "Piel.", "Good"],
     [[int(r.Ano), r.Biblioteca.replace(" · ", " "), {"Floresta": "F", "Jardim": "J"}.get(r.Solo, r.Solo), int(r.Leituras), int(r.Riqueza), pt(r.Chao1, 0), pt(r.Shannon), pt(r.Pielou), pt(r.Goods)] for r in XA.itertuples()],
     "Solo: F, Floresta; J, Jardim; Leit. class.: leituras classificadas. Chao1: estimador com correção de viés. Good: cobertura de Good (1 − singletons/leituras).",
     [0.85, 1.55, 0.8, 1.15, 0.85, 1.05, 0.95, 0.9, 1.0], 5.6),
    ("p", "As curvas de rarefação da Figura 5 mostram que todas as bibliotecas utilizáveis de 2025 e 2026 atingem pelo menos 1 215 leituras classificadas."),
    ("fig", "results/python/figures/artigo/F7_rarefacao.png",
     "Curvas de rarefação dos géneros observados. A linha vertical marca as 130 leituras usadas para igualar a profundidade."),
    ("p", "A ordenação NMDS da Figura 6 mostra a distribuição global das comunidades: as amostras de floresta e de jardim ocupam zonas distintas do gráfico, mantendo-se essa separação visual entre as amostras de 2025 e as bibliotecas utilizáveis de 2026."),
    ("fig", "results/python/figures/artigo/F4_nmds.png",
     f"Ordenação NMDS com distância de Bray-Curtis ao nível do género das bibliotecas de solo. Círculos: 2025; triângulos: 2026. Stress = {pt(STRESS)} (bom ajustamento)."),
    ("p", f"A escolha da distância e do nível taxonómico faz variar o R² do solo entre {pt(X2.R2.min())} e {pt(X2.R2.max())} (Tab. 4), com a distância de Jaccard a produzir valores inferiores e a de Aitchison a atribuir maior peso aos géneros raros. "
          f"Dos {K['x7_n_testados']} géneros testados, nenhum se revela diferencial após correção para múltiplos testes, sendo o menor valor de q igual a {pt(K['x7_min_q'])}, resultado inconclusivo por construção dado o p mínimo de 0,1 em três contra três. "
          f"Na análise SIMPER, os táxones que mais contribuem para a dissimilaridade são {', '.join(list(K['simper_top5'])[:4])}, observando-se maior abundância de *Massilia* e *Sporosarcina* no jardim e de *Usitatibacter* e *Ferruginibacter* na floresta, tendências que permanecem como hipóteses exploratórias."),
    ("table", "Separação Floresta/Jardim em 2025 (PERMANOVA, R²) por nível taxonómico e distância.",
     ["Nível", "Bray", "Jaccard", "Hellinger", "Aitchison"],
     [[{"Filo": "Filo", "Classe": "Classe", "Ordem": "Ordem", "Familia": "Família", "Genero": "Género"}[lv]] +
      [pt(X2[(X2.Nivel == lv) & (X2.Metrica == m)].R2.iloc[0]) for m in ("bray", "jaccard", "hellinger", "aitchison")]
      for lv in ("Filo", "Classe", "Ordem", "Familia", "Genero")],
     "Seis bibliotecas (3 floresta, 3 jardim). O menor p possível é 0,1.",
     [1.5, 1.2, 1.2, 1.4, 1.4], 6.2),
    ("p", "Pseudomonadota, Bacillota e Bacteroidota dominam as bibliotecas (Fig. 7), não tendo sido detetadas arqueias em nenhuma amostra. Em 2026, a proporção média de Bacillota passa de 9,6 % em 2025 para 18,3 %, impulsionada pelas duas bibliotecas da amostra SJ4 com 32 % e 29 % (quase o dobro do máximo registado em 2025, de 17 % em SJ1), onde *Tumebacillus* atinge 10–12 % face a menos de 1 % nas restantes amostras (Fig. 8). "
          f"As réplicas técnicas de 10 e 20 ng exibem uma dissimilaridade de Bray-Curtis de {pt(K['replica_tecnica_SJ4_bray'])} em SJ4 e de 0,25 em SF4, valores inferiores à média observada entre solos distintos em 2025, que é de {pt(K['bray_medio_entre_solos_2025'])} num intervalo de {pt(K['bray_min_max_entre_solos_2025'][0])} a {pt(K['bray_min_max_entre_solos_2025'][1])}."),
    ("p", "Globalmente, a Figura 7 mostra que o perfil ao nível do filo é dominado pelos mesmos três grandes grupos em todas as amostras de solo, contrastando com a composição simplificada da comunidade simulada (Tab. 5)."),
    ("fig", "results/python/figures/artigo/F5_filos.png",
     "Composição por filo, expressa em abundância relativa entre géneros classificados."),
    ("p", "Ao nível do género, a Figura 8 apresenta a abundância relativa dos doze géneros mais abundantes nas dez bibliotecas de solo utilizáveis, destacando-se *Bradyrhizobium*, *Massilia*, *Ramlibacter*, *Paenibacillus*, *Caballeronia*, *Tumebacillus* e *Usitatibacter*."),
    ("fig", "results/python/figures/artigo/F8_generos_heatmap.png",
     "Abundância relativa (%) dos 12 géneros mais abundantes nas dez bibliotecas de solo utilizáveis de 2025 e 2026 (o asterisco assinala as de 2026)."),
    ("h2", "Comunidade simulada"),
    ("p", f"Na comunidade simulada M1, três géneros de Yersiniaceae (*Rahnella*, *Ewingella* e *Rouxiella*) perfazem {pt(K['mock']['top3_pct'], 1)} % das leituras classificadas, detetando-se {K['mock']['n_generos']} géneros no total, dos quais três abaixo de 0,1 %; dos sete isolados esperados, recuperaram-se *Rahnella*, *Pseudomonas*, *Bacillus* e *Curtobacterium* (Tab. 5). "
          "A Figura 9 ilustra a distribuição da identidade e da cobertura da referência na melhor correspondência, onde as leituras de solo apresentam identidade modal de 91–93 % contra cerca de 98 % na comunidade simulada."),
    ("table", "Comunidade simulada M1: composição esperada dos sete isolados e abundância relativa observada ao nível do género.",
     ["Género", "Estado", "Abundância (%)"],
     [["*Rahnella*", "Esperado", "65,6"],
      ["*Ewingella*", "Não esperado", "23,8"],
      ["*Rouxiella*", "Não esperado", "7,2"],
      ["*Pseudomonas*", "Esperado", "2,2"],
      ["*Bacillus*", "Esperado", "0,68"],
      ["*Paraburkholderia*", "Não esperado", "0,33"],
      ["*Yersinia*", "Não esperado", "0,13"],
      ["*Curtobacterium*", "Esperado", "0,03"],
      ["*Serratia*", "Não esperado", "0,03"],
      ["*Hafnia*", "Não esperado", "0,01"],
      ["*Rossellomorea*, *Janthinobacterium*, *Novosphingobium*", "Esperados (ausentes)", "0,0"]],
     "Abundância relativa sobre as 10 222 leituras classificadas (*Hafnia* com 1 leitura).",
     [4.2, 2.2, 1.8], 6.2),
    ("fig", "results/python/figures/artigo/F6_identidade.png",
     "Identidade, em cima, e cobertura da referência, em baixo, da melhor correspondência. A linha tracejada marca os limiares de referência."),
    ("h2", f"{pobres26} das {len(dep26)} bibliotecas de 2026 retiveram menos de 100 leituras classificadas"),
    ("p", f"Em 2025, cada biblioteca de solo conta com 5 500–7 600 leituras, ao passo que em 2026 cinco das dez bibliotecas apresentam menos de 100 leituras totais e {pobres26} retiveram menos de 100 leituras classificadas (Fig. 10, Tab. 6); aplicou-se o corte mínimo de 100 leituras retidas para evitar distorções nas abundâncias relativas, excluindo SF6 20 ng que reteve 81 leituras. "
          "Quanto à quantidade de DNA na PCR, a preparação com 20 ng gerou mais leituras totais em três dos cinco pares e 3,1 a 6,5 vezes mais leituras nos dois solos que funcionaram (SJ4 e SF4). "
          f"Com n = 5, não se detetou associação com a concentração nem com a pureza do DNA, apresentando correlações de Spearman com o máximo de leituras de ρ = {pt(K['dna_vs_leituras_spearman']['DNA_ng_ul'][0])} para a concentração e ρ = {pt(K['dna_vs_leituras_spearman']['A260_230'][0])} para a razão A260/230. "
          "As amostras SF5 e SJ5 falharam em ambas as quantidades, enquanto a SJ4, com razão A260/230 de 0,77, produziu o maior número de leituras."),
    ("p", "A Figura 10 compara o número total de leituras e de leituras classificadas por biblioteca, destacando a quebra acentuada de profundidade em 2026."),
    ("fig", "results/python/figures/artigo/F2_profundidade.png",
     "Leituras por biblioteca: total e classificadas ao nível do género com abundância ≥ 2, em escala symlog; M1 corresponde à comunidade simulada."),
    ("p", "A Tabela 6 reúne a concentração, a razão A260/230 e o número de leituras obtidas em cada biblioteca de 2026."),
    ("table", "Bibliotecas de 2026: qualidade do DNA e leituras obtidas.",
     ["Amostra", "Solo", "ng/µl", "A260/230", "Leituras 10 ng", "Leituras 20 ng"],
     [[r.Amostra, r.Solo, f"{r.DNA_ng_ul:.1f}".replace(".", ","), f"{r.A260_230:.2f}".replace(".", ","), int(r.Leituras_10ng), int(r.Leituras_20ng)] for r in X10.itertuples()],
     "Leituras totais depois do wf-16s, incluindo não classificadas. Concentração e razões de absorvância da folha de metadados.",
     [1.4, 1.6, 1.2, 1.4, 1.8, 1.8], 6.2),

    ("h2", "Análise independente de Veselovsky et al. (2025)"),
    ("p", f"Nas {n_ves} bibliotecas públicas, o tipo de solo explica R² = {pt(ves_solo.R2)} da composição (PERMANOVA, p = {pt(ves_solo.p, 4)}); considerando apenas uma biblioteca por parcela, com n = {int(ves_solo_u.n)}, obtém-se R² = {pt(ves_solo_u.R2)}. "
          f"O teste PERMDISP é igualmente significativo (F = {pt(ves_disp.F, 1)}), indicando que parte da variação pode dever-se a diferenças de dispersão. "
          f"A riqueza não difere entre solos (Kruskal-Wallis p = {pt(ves_ri.p, 2)}), ao contrário do índice de Shannon, que é inferior no solo Black leached. "
          f"Sob os mesmos parâmetros, {pt(vm.pct_classificadas, 0)} % das leituras são atribuídas a um género, face a {pt(nm.pct_classificadas, 0)} % nas seis bibliotecas de solo de 2025, com uma identidade mediana da melhor correspondência de {pt(vm.ident_mediana, 1)} % e {pt(nm.ident_mediana, 1)} %, respetivamente. "
          "A composição por filo também difere, com maior representatividade de Bacillota e Actinomycetota nos solos de Veselovsky do que nos de 2025. Uma das 48 bibliotecas, identificada como 26_ONT, apresentou comprimento médio de 1 151 pb e foi mantida na análise."),
    ("h2", "Comparação entre a separação de 2025 e as reamostragens de 3 contra 3"),
    ("p", f"Em reamostragens de 3 amostras independentes contra 3 entre solos de Veselovsky, a divisão verdadeira corresponde à melhor das 10 partições em {pt(V2e.pct_melhor_particao.min(), 1)}–{pt(V2e.pct_melhor_particao.max(), 1)} % dos casos, "
          f"enquanto em divisões arbitrárias dentro do mesmo solo essa proporção é de {pt(V2d.pct_melhor_particao.min(), 1)}–{pt(V2d.pct_melhor_particao.max(), 1)} %, próxima dos 10 % esperados ao acaso (Fig. 11, Tab. 7). "
          f"O R² mediano situa-se entre {pt(V2e.R2_mediana.min())} e {pt(V2e.R2_mediana.max())}, face a {pt(nossa.nossa_R2)} em 2025, e o ómega-quadrado mediano entre {pt(V2e.omega2_mediana.min())} e {pt(V2e.omega2_mediana.max())}, face a {pt(nossa.nossa_omega2)} em 2025. "
          f"Entre {pt(V2e.pct_sorteios_R2_ge_nossa.min(), 0)} % e {pt(V2e.pct_sorteios_R2_ge_nossa.max(), 0)} % das reamostragens entre solos atingem um R² igual ou superior ao observado em 2025, ao passo que no controlo dentro do mesmo solo essa proporção é de apenas {pt(V2d.pct_sorteios_R2_ge_nossa.min(), 1)}–{pt(V2d.pct_sorteios_R2_ge_nossa.max(), 1)} %. "
          f"Restringindo a análise à camada superficial, a divisão verdadeira é a melhor em {pt(V20e.pct_melhor_particao.min(), 1) if V20e.pct_melhor_particao.min() < 99.95 else '100'}{'–100' if V20e.pct_melhor_particao.min() < 99.95 else ''} % dos casos, ao passo que o controlo regista {pt(V20d.pct_melhor_particao.min(), 0)}–{pt(V20d.pct_melhor_particao.max(), 0)} %. "
          "Tal como nos dados de 2025, a dimensão reduzida do desenho 3 contra 3 impede que estas reamostragens atinjam significância estatística convencional, pelo que os resultados de 2025 não são classificados como significativos. "
          "Ao aumentar para 4, 5 e 6 amostras por grupo, a divisão verdadeira mantém-se como a melhor partição e o controlo converge para o valor esperado ao acaso (Fig. 11)."),
    ("p", "A Tabela 7 detalha os resultados das reamostragens de 3 contra 3 em todas as profundidades, incluindo o controlo intrassolo."),
    ("table", "Sorteios de 3 amostras independentes contra 3 em Veselovsky et al. (2025), todas as profundidades.",
     ["Comparação", "Sort.", "Melhor (%)", "R² med.", "R² (Q1–Q3)", "ω² med.", f"R² ≥ {pt(nossa.nossa_R2)} (%)"],
     lin_sorteios(V2e) + lin_sorteios(V2d),
     f"Sort.: número de sorteios; Melhor (%): % de sorteios em que a divisão verdadeira é a de maior pseudo-F das 10 (acaso: 10 %); R² ≥ {pt(nossa.nossa_R2)} (%): % com R² igual ou superior ao de 2025. As três últimas linhas são o controlo, com divisões arbitrárias dentro do mesmo solo. Separação de 2025: R² = {pt(nossa.nossa_R2)}; ω² = {pt(nossa.nossa_omega2)}.",
     [2.1, 0.8, 1.0, 0.9, 1.2, 0.9, 1.0], 7.0),
    ("p", "A Figura 11 resume o resultado destas reamostragens, mostrando que os valores de R² obtidos em sorteios de 3 contra 3 se sobrepõem ao observado em 2025 e que, a partir de 4 amostras por grupo, a divisão verdadeira passa a ser sistematicamente identificada."),
    ("fig", "results/python/figures/artigo/F9_sorteios.png",
     "Em cima: R² em sorteios de 3 contra 3 entre solos de Veselovsky, com a linha tracejada a indicar a separação de 2025. Em baixo: percentagem de sorteios em que a divisão verdadeira é a melhor partição, com 3 a 6 amostras por grupo."),
    ("p", "Por sua vez, a Figura 12 compara diretamente os dois conjuntos de dados, ilustrando a semelhança na mediana de identidade entre ambos, de cerca de 93,5 % em Veselovsky e 93,7 % no Jardim Botânico, bem como a diferença na proporção relativa dos filos dominantes."),
    ("fig", "results/python/figures/artigo/F10_comparacao.png",
     "Em cima: identidade da melhor correspondência nas leituras de Veselovsky e nas de 2025, com a linha nos 95 %. Em baixo: composição por filo, comparando Veselovsky (V) e Jardim Botânico do Porto de 2025 (JBP)."),

    ("h1", "Discussão"),
    ("h2", "Estabilidade dos resultados e dependência dos parâmetros"),
    ("p", f"A separação entre floresta e jardim mantém-se ao alterar a janela, a aparagem, a identidade, a cobertura, o filtro, a base de dados e o classificador, com R² entre {pt(com_stat.R2.min(), 2)} e {pt(com_stat.R2.max(), 2)}. "
          "Em contrapartida, a fração classificada, a riqueza e a lista de géneros variam consoante o limiar de identidade e a profundidade de sequenciação. "
          f"O sentido da diferença do índice de Shannon entre solos revela-se instável, mantendo-se em apenas {ROB_SHAN[0]} de {ROB_SHAN[1]} cenários, pelo que não é interpretado como um resultado robusto. "
          "Como hipótese explicativa, esta instabilidade poderá resultar da sensibilidade simultânea do índice de Shannon à riqueza e à equitabilidade: ao relaxar ou apertar o limiar de identidade e o filtro de abundância, entram ou saem numerosos táxones raros, alterando o balanço relativo entre os grupos, ao passo que a distância de Bray-Curtis depende sobretudo dos táxones mais abundantes. "
          "A comparação da riqueza exige rarefação prévia, devendo evitar-se o confronto direto entre bibliotecas com profundidades muito díspares."),
    ("h2", "O filo dominante e o limiar de identidade"),
    ("p", f"Pseudomonadota é o filo mais abundante em todos os testes, mas a proporção de {pt(ref.pct_Pseudomonadota, 0)} % está associada aos parâmetros de referência e não traduz uma medida absoluta da comunidade. "
          f"Com identidade de 80 %, base SILVA ou classificador Emu, esta proporção desce para {pt(p_min, 0)}–{pt(p_max, 0)} %, enquanto Acidobacteriota sobe de {pt(ref.pct_Acidobacteriota, 0)} % para 13–15 %. "
          "Uma explicação possível, ainda que não testada, é que o limiar de 95 % exclui preferencialmente leituras de filos menos representados na base de referência, como Acidobacteriota, inflacionando a fração relativa de Pseudomonadota. "
          "As leituras de solo apresentam uma identidade mediana de 93,7 %, abaixo do limiar de 95 %, distribuindo-se em torno de dois picos perto de 91 % e 97 %, contra um único pico próximo de 98 % na comunidade simulada (Fig. 9), o que sugere que muitos géneros do solo divergem das sequências de referência e que a baixa taxa de classificação não decorre apenas de erros de sequenciação. "
          f"Na comunidade simulada (Tab. 5), a concentração de {pt(K['mock']['top3_pct'], 1)} % das leituras em três géneros de Yersiniaceae evidencia um forte desvio face aos sete isolados esperados, cuja causa não foi testada; o alinhamento com erros nanopore distribui parte das leituras de *Rahnella victoriana* por géneros próximos como *Ewingella* e *Rouxiella*, enquanto *Rossellomorea*, *Janthinobacterium* e *Novosphingobium* não foram detetados a 95 % de identidade. A deteção de {K['mock']['n_generos']} géneros no total, incluindo três abaixo de 0,1 %, reflete igualmente ruído residual de atribuição não eliminado pelo filtro de duas leituras. "
          "Sem uma comunidade de solo de composição conhecida, não é possível determinar qual dos perfis obtidos, seja referência, SILVA ou Emu, se aproxima mais da realidade. "
          "A cobertura da referência exerce um efeito negligenciável, visto que quase todas as leituras alinham em mais de 95 % do comprimento da sequência de referência."),
    ("h2", "Composição microbiana e contexto ecológico"),
    ("p", "Do ponto de vista ecológico, a predominância de Pseudomonadota, Bacillota e Bacteroidota é compatível com comunidades bacterianas de solos temperados, onde estes filos desempenham papéis centrais na ciclagem de carbono e azoto.^1,29^ "
          "Embora nenhum género tenha atingido significância após correção para múltiplos testes, as tendências apontadas pelo SIMPER sugerem uma diferenciação plausível entre os dois habitats, com *Massilia* e *Sporosarcina* a surgirem com maior peso no jardim e *Usitatibacter* e *Ferruginibacter* na floresta. "
          "Adicionalmente, a maior distância média ao centroide observada no jardim em 2025, de 0,29 face a 0,17 na floresta, é consistente com um espaço ajardinado heterogéneo, composto por canteiros com diferentes espécies ornamentais, rega e fertilização, em contraste com uma mancha de floresta mais contínua. "
          "A proporção elevada de Bacillota na amostra SJ4 de 2026, com 29–32 % nas duas réplicas técnicas e *Tumebacillus* a atingir 10–12 % em duas bibliotecas de profundidades muito diferentes, ilustra igualmente essa variabilidade local entre pontos de amostragem e torna pouco provável um artefacto de sequenciação. "
          "A confirmação destas associações exige, contudo, um maior número de amostras independentes."),
    ("h2", "Comparação com Veselovsky et al. (2025)"),
    ("p", f"A magnitude da separação medida com 3 amostras contra 3 em 2025 é comparável à obtida nas reamostragens equivalentes de 3 contra 3 em Veselovsky, com R² mediano de {pt(V2e.R2_mediana.min())}–{pt(V2e.R2_mediana.max())}, num conjunto em que os solos se distinguem claramente na PERMANOVA completa, com R² entre 0,41 e 0,45. "
          "Nos controlos dentro do mesmo solo, apenas 0,1–2,0 % dos sorteios atingem R² ≥ 0,48, contra 40–76 % entre solos distintos, o que sugere que um R² desta magnitude é pouco provável na ausência de diferença real, embora os solos de Veselovsky difiram mais entre si do que floresta e jardim. "
          "Este resultado não demonstra por si só que floresta e jardim sejam distintos, uma vez que os solos, a região, a extração e o protocolo de Veselovsky são diferentes e o desenho 3 contra 3 limita o p mínimo a 0,1. "
          "Com 4 a 6 amostras por grupo, a divisão verdadeira constitui sistematicamente a melhor partição nesse conjunto público."),
    ("h2", "Limitações do estudo"),
    ("p", "O reduzido poder estatístico em 2025 decorre diretamente do número limitado de réplicas independentes por solo. A combinação dos dois anos aumenta o poder estatístico para p exato = 0,029 com oito amostras independentes (melhor das 35 partições possíveis), mas pressupõe a ausência de efeito do ano e confunde-se com a repetição das extrações no CIIMAR em 2026. "
          "Das cinco amostras de 2026 resultaram dez bibliotecas, mas apenas duas amostras, nomeadamente SJ4 e SF4, forneceram dados utilizáveis em ambas as quantidades de DNA (10 e 20 ng), tendo sido corrigida nos metadados a troca laboratorial confirmada entre os barcodes 07 e 08. "
          "Com n = 5, não se detetou associação entre a perda de profundidade em 2026 e a concentração ou a razão A260/230, pelo que esta falha poderá dever-se a inibidores de PCR como ácidos húmicos não detetados por espectrofotometria, fragmentação do DNA que impeça a amplificação completa de ~1,5 kb, perdas na purificação ou desequilíbrio no agrupamento dos barcodes antes da sequenciação. "
          "A reclassificação em Python considera apenas o alinhamento primário. Adicionalmente, não foram detetadas arqueias devido à especificidade bacteriana dos iniciadores do kit SQK-16S114.24, a base GTDB não foi avaliada, e tanto a SILVA como o Emu foram executados uma única vez, tendo o Emu sido aplicado sobre leituras de 800–2000 pb sem limiar de identidade. "
          "No conjunto de Veselovsky, as 48 bibliotecas incluem pseudo-replicação por existirem duas profundidades por parcela, foram subamostradas a 6 500 leituras e uma delas, 26_ONT, apresenta leituras mais curtas. "
          "Por fim, as amostras de 2025 e de 2026 partilham a designação SJ4 para solos distintos, tendo sido tratadas como amostras independentes. "
          "Além disso, não foram registados a massa de solo colhida, o pH nem o teor de matéria orgânica, e o protocolo laboratorial de 2025 não se encontra documentado em separado."),

    ("h1", "Conclusões"),
    ("p", f"A separação entre floresta e jardim em 2025 mantém-se em {n_best} de {len(com_stat)} testes de parâmetros e após a aparagem das leituras, embora o reduzido número de réplicas de 2025 não permita confirmar significância estatística formal. "
          f"Juntando as {K['n_sem_pseudorep']} amostras independentes de 2025 e 2026, os dois solos separam-se na PERMANOVA (R² = {pt(pm_all['R2'])}; p exato = 0,029), apesar de seis das dez bibliotecas de 2026 terem retido menos de 100 leituras classificadas. "
          "Sob os parâmetros de referência, as comunidades de solo são dominadas por Pseudomonadota, Bacillota e Bacteroidota. "
          "Contudo, o limiar de identidade, a base de dados e o classificador alteram substancialmente a fração classificada e a proporção relativa dos filos, pelo que as abundâncias obtidas não devem ser interpretadas como valores reais da comunidade. "
          "Nos controlos dentro do mesmo solo em Veselovsky, apenas 0,1–2,0 % dos sorteios atingem R² ≥ 0,48, contra 40–76 % entre solos distintos, sugerindo que um R² desta magnitude é pouco provável na ausência de diferença real. "
          "Nos dois solos que funcionaram em 2026, 20 ng de DNA gerou 3,1 a 6,5 vezes mais leituras do que 10 ng, pelo que se recomenda esta quantidade em trabalhos futuros, juntamente com mais amostras independentes por solo e agrupamento equimolar dos barcodes."),

    ("h1", "Agradecimentos"),
    ("p", "À equipa docente de Sequenciação de Genomas e Metagenomas, pelos dados, pelos metadados e pelo guião de análise em R, e ao CIIMAR pela quantificação do DNA."),

    ("h1", "Referências"),
    ("refs",),

    ("h1", "Disponibilidade do código"),
    ("p", "Todo o código, incluindo workflow, *Makefile*, receita do contentor, scripts de Python e R, parâmetros e tabelas, encontra-se no repositório *FCUP-BIOINF-EDNA-16S* em https://github.com/amarcos20/FCUP-BIOINF-EDNA-16S, estando as tabelas completas em *results/python/tables/*. "
          "O caderno *notebooks/comparacao.ipynb* é executado a partir dessas tabelas. As leituras de Veselovsky et al. são públicas sob o código PRJNA1190309 e não se encontram incluídas no repositório."),

    ("h1", "Material suplementar"),
    ("p", "A Tabela 8 reúne a lista completa dos testes de parâmetros realizados nas bibliotecas de solo de 2025."),
    ("table", "Suplementar: lista completa dos testes de parâmetros nas bibliotecas de solo de 2025.",
     ["Teste", "Classif. (%)", "R²", "p exato", "Pseudom. (%)", "Acidob. (%)"],
     [[f"{r.grupo}: {r.opcao}", pt(r.pct_classificadas, 1), "–" if pd.isna(r.R2) else pt(r.R2), "–" if pd.isna(r.p_exato) else pt(r.p_exato, 1),
       "–" if pd.isna(r.pct_Pseudomonadota) else pt(r.pct_Pseudomonadota, 1), "–" if pd.isna(r.pct_Acidobacteriota) else pt(r.pct_Acidobacteriota, 1)] for r in P1.itertuples()],
     "Pseudom.: Pseudomonadota; Acidob.: Acidobacteriota; Classif. (%): percentagem sobre as leituras brutas; Pseudom. (%) e Acidob. (%): abundância relativa sobre as leituras classificadas. Os testes com identidade 99 % e com indels a 99 % deixam bibliotecas sem leituras; os testes em que a identidade ou a base mudam o peso dos filos estão acima. "
     "Em todos o valor de p exato é 0,1 (mínimo possível com 3 contra 3).",
     [4.1, 0.9, 0.7, 0.7, 0.9, 0.9], 8.2),
]

REFERENCES = [
    "Fierer, N. Embracing the unknown: disentangling the complexities of the soil microbiome. *Nat. Rev. Microbiol.* **15**, 579–590 (2017).",
    "Johnson, J. S. *et al.* Evaluation of 16S rRNA gene sequencing for species and strain-level microbiome analysis. *Nat. Commun.* **10**, 5029 (2019).",
    "Callahan, B. J. *et al.* High-throughput amplicon sequencing of the full-length 16S rRNA gene with single-nucleotide resolution. *Nucleic Acids Res.* **47**, e103 (2019).",
    "Oxford Nanopore Technologies. EPI2ME wf-16s, versão 1.6.1. https://github.com/epi2me-labs/wf-16s (2025).",
    "Li, H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* **34**, 3094–3100 (2018).",
    "Schoch, C. L. *et al.* NCBI Taxonomy: a comprehensive update on curation, resources and tools. *Database* **2020**, baaa062 (2020).",
    "Di Tommaso, P. *et al.* Nextflow enables reproducible computational workflows. *Nat. Biotechnol.* **35**, 316–319 (2017).",
    "Quast, C. *et al.* The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. *Nucleic Acids Res.* **41**, D590–D596 (2013).",
    "Curry, K. D. *et al.* Emu: species-level microbial community profiling of full-length 16S rRNA Oxford Nanopore sequencing data. *Nat. Methods* **19**, 845–853 (2022).",
    "Wick, R. R. Porechop. https://github.com/rrwick/Porechop (2018).",
    "De Coster, W. & Rademakers, R. NanoPack2: population-scale evaluation of long-read sequencing data. *Bioinformatics* **39**, btad311 (2023).",
    "Bray, J. R. & Curtis, J. T. An ordination of the upland forest communities of southern Wisconsin. *Ecol. Monogr.* **27**, 325–349 (1957).",
    "Kruskal, J. B. Nonmetric multidimensional scaling: a numerical method. *Psychometrika* **29**, 115–129 (1964).",
    "Oksanen, J. *et al.* vegan: Community Ecology Package. R package, versão 2.7-5 (2025).",
    "McKinney, W. Data structures for statistical computing in Python. *Proc. 9th Python in Science Conf.* 56–61 (2010).",
    "Harris, C. R. *et al.* Array programming with NumPy. *Nature* **585**, 357–362 (2020).",
    "Virtanen, P. *et al.* SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat. Methods* **17**, 261–272 (2020).",
    "Anderson, M. J. A new method for non-parametric multivariate analysis of variance. *Austral Ecol.* **26**, 32–46 (2001).",
    "Anderson, M. J. Distance-based tests for homogeneity of multivariate dispersions. *Biometrics* **62**, 245–253 (2006).",
    "Clarke, K. R. Non-parametric multivariate analyses of changes in community structure. *Aust. J. Ecol.* **18**, 117–143 (1993).",
    "Mantel, N. The detection of disease clustering and a generalized regression approach. *Cancer Res.* **27**, 209–220 (1967).",
    "Benjamini, Y. & Hochberg, Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J. R. Stat. Soc. B* **57**, 289–300 (1995).",
    "Chao, A. Nonparametric estimation of the number of classes in a population. *Scand. J. Stat.* **11**, 265–270 (1984).",
    "Good, I. J. The population frequencies of species and the estimation of population parameters. *Biometrika* **40**, 237–264 (1953).",
    "Weiss, S. *et al.* Normalization and microbiome sampling depth. *Microbiome* **5**, 27 (2017).",
    "Gloor, G. B. *et al.* Microbiome datasets are compositional: and this is not optional. *Front. Microbiol.* **8**, 2224 (2017).",
    "Mann, H. B. & Whitney, D. R. On a test of whether one of two random variables is stochastically larger than the other. *Ann. Math. Stat.* **18**, 50–60 (1947).",
    "Veselovsky, V. *et al.* Comparative evaluation of sequencing platforms: Pacific Biosciences, Oxford Nanopore Technologies, and Illumina for 16S rRNA-based soil microbiome profiling. *Front. Microbiol.* **16**, 1633360 (2025). doi:10.3389/fmicb.2025.1633360. Leituras públicas: BioProject PRJNA1190309 (ENA).",
    "Delgado-Baquerizo, M. *et al.* A global atlas of the dominant bacteria found in soil. *Science* **359**, 320–325 (2018).",
]
