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
AUTHORS = _local.read_text(encoding="utf-8").strip() if _local.exists() else "Marcos, Afonso; Afonso, Pedro"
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

ABSTRACT = (
    "A composição taxonómica obtida por sequenciação nanopore do gene 16S rRNA completo depende dos parâmetros de análise. "
    "Esse efeito foi testado nos solos do Jardim Botânico do Porto, amostrados em 2025 e 2026. "
    f"O limiar de identidade foi decisivo: com um mínimo de 95 %, {pt(ref.pct_classificadas, 0)} % das leituras de solo foram atribuídas a um género, contra {pt(a80.pct_classificadas, 0)} % com 80 %. "
    f"Pseudomonadota representou {pt(ref.pct_Pseudomonadota, 0)} % da comunidade a 95 %, mas {pt(emu.pct_Pseudomonadota, 0)}–{pt(a80.pct_Pseudomonadota, 0)} % com 80 % de identidade, SILVA ou Emu. "
    "Aparar as leituras ou mudar a janela não alterou as conclusões. "
    f"Floresta e Jardim separaram-se (PERMANOVA, R² = {pt(pm['R2'])}), embora, com três amostras por grupo, o menor p possível seja 0,1. "
    f"Em leituras públicas de três solos (Veselovsky et al., 2025), sorteios com o mesmo desenho identificaram a divisão verdadeira como a melhor em {pt(V2e.pct_melhor_particao.min(), 1)}–100 % dos casos, com R² mediano semelhante. "
    f"A diferença entre Floresta e Jardim é, assim, plausível, mas requer mais amostras, até porque {pobres26} das {len(dep26)} bibliotecas de 2026 retiveram menos de 100 leituras. "
    "O limiar de identidade deve ser sempre indicado e justificado."
)
assert V0.solo.nunique() == 3
assert len(ABSTRACT.split()) <= 180, len(ABSTRACT.split())


def lin_sorteios(d):
    return [[r.comparacao.replace(" (divisão arbitrária)", ""), int(r.sorteios), pt(r.pct_melhor_particao, 1), pt(r.R2_mediana), f"{pt(r.R2_p25)}–{pt(r.R2_p75)}",
             pt(r.omega2_mediana), pt(r.pct_sorteios_R2_ge_nossa, 0) if r.tipo == "entre solos" else "–"] for r in d.itertuples()]


BLOCKS = [
    ("h1", "Introdução"),
    ("p", "O solo é um dos ambientes microbianos mais diversos e menos caracterizados.^1^ A sequenciação do gene 16S rRNA completo (~1,5 kb) por nanopore "
          "melhora a resolução taxonómica em relação a regiões curtas,^2,3^ à custa de mais erros por leitura. O workflow EPI2ME wf-16s^4^ alinha as leituras "
          "a uma base de referência com o minimap2^5^ e atribui a taxonomia do NCBI.^6^ O resultado depende de limiares (comprimento, identidade, cobertura) "
          "cuja influência raramente é medida."),
    ("p", "Este trabalho analisa o 16S completo de solos de floresta e de jardim do Jardim Botânico do Porto, sequenciados em 2025 e 2026. "
          "Pergunta-se (i) se os dois solos têm comunidades diferentes, (ii) quanto essa resposta e o perfil taxonómico dependem dos parâmetros de análise "
          "(janela de comprimento, aparagem, identidade, cobertura, filtro de abundância, base de dados e classificador) e (iii) como a separação observada se compara com a de um conjunto público, "
          "o de Veselovsky et al. (2025), reprocessado com os mesmos parâmetros."),

    ("h1", "Material e Métodos"),
    ("h2", "Dados"),
    ("p", "As turmas de 2025 e de 2026 da unidade curricular de Sequenciação de Genomas e Metagenomas colheram o solo e sequenciaram as bibliotecas. "
          "Foram usadas as leituras FASTQ de 2025 (sete amostras de solo, três de floresta, SF1–SF3, e quatro de jardim, SJ1–SJ4, mais uma comunidade simulada) "
          "e de 2026 (cinco solos, SJ4, SJ5, SF4, SF5 e SF6, preparados com 10 e 20 ng de DNA na PCR, 10 bibliotecas). "
          "A amostra SJ2 de 2025 não tem leituras na pasta de dados, por isso a comparação de 2025 usa seis bibliotecas de solo. "
          "As coordenadas de 2026 chegam em formatos mistos e foram uniformizadas. Os barcodes 18–20 de 2025 têm 1–2 leituras e foram tratados como ruído."),
    ("p", "O DNA do solo foi extraído com o **DNeasy PowerSoil Pro Kit** (Qiagen) e quantificado com o **Qubit 1X dsDNA HS Assay Kit** (Thermo Fisher Scientific). "
          "As bibliotecas foram preparadas com o **Rapid Sequencing DNA - 16S Barcoding Kit 24 V14** da Oxford Nanopore Technologies (**SQK-16S114.24**) "
          "e sequenciadas em plataforma MinION/GridION."),
    ("fig", "article/assets/F0_fluxo_trabalho.png",
     "Fluxo experimental e bioinformático. Do solo à extração, quantificação, barcoding e sequenciação Nanopore; as leituras passam pelo wf-16s e a contagem resultante é analisada em Python e R."),
    ("h2", "Parâmetros de referência"),
    ("p", "O wf-16s v1.6.1 foi executado com Nextflow e Apptainer,^8^ com minimap2, a base NCBI 16S/18S do EPI2ME (30 345 sequências), "
          "leituras brutas de 800–2000 pb, identidade ≥ 95 %, cobertura da referência ≥ 90 % e nível de género. "
          "Este conjunto designa-se parâmetros de referência. Só se contou como género o que tem pelo menos 2 leituras numa biblioteca. "
          "Identidade é o número de correspondências sobre correspondências mais substituições; os indels não contam, como no wf-16s."),
    ("h2", "Efeito dos parâmetros"),
    ("p", "As leituras foram alinhadas uma vez com o minimap2 2.28 (*-cx map-ont*, só alinhamento primário) e os géneros reatribuídos em Python a partir dos alinhamentos (PAF). "
          f"Esta reclassificação reproduz o wf-16s (correlação de Spearman média entre as contagens por género: {pt(v_corr)}; diferença de 0,1–0,5 % nas leituras classificadas). "
          "Variou-se um parâmetro de cada vez nas seis bibliotecas de solo de 2025: identidade (80–99 %), cobertura (50–90 %), definição de identidade (com indels), janela de comprimento, "
          "filtro de abundância, base de dados (SILVA 138.2 SSU NR99^24^) e classificador (Emu 3.6.2,^25^ que atribui cada leitura às espécies por máxima verosimilhança, sem limiar de identidade). "
          "Os adaptadores e barcodes foram também removidos com o Porechop^27^ e as leituras filtradas por qualidade (Q ≥ 10) com o Chopper.^26^ "
          "A tabela de todos os testes está no material suplementar. Em todos os testes com estatística mediu-se o R² da PERMANOVA e verificou-se se a divisão Floresta/Jardim é a melhor das 10 partições possíveis. "
          "O denominador das percentagens é o número de leituras brutas."),
    ("h2", "Análise a jusante"),
    ("p", "Calcularam-se riqueza e índice de Shannon, distância de Bray-Curtis^11^ sobre abundâncias relativas, NMDS^12^ (*metaMDS* do vegan^7^) e composição por filo e género, "
          "com pandas, NumPy e SciPy.^9,10^ Os testes estão no módulo *edna.py*: PERMANOVA,^13^ PERMDISP,^14^ ANOSIM,^15^ teste de Mantel,^16^ SIMPER e correção de Benjamini-Hochberg,^17^ "
          "com 4 999–9 999 permutações. As estatísticas da PERMANOVA, do ANOSIM e do PERMDISP foram confirmadas contra o vegan.^7^ "
          "Acrescentaram-se índices de Pielou, Simpson, Chao1^18^ e cobertura de Good,^19^ rarefação a 130 leituras,^20^ quatro distâncias (Bray-Curtis, Jaccard, Hellinger, Aitchison^21^) em cinco níveis taxonómicos, "
          "taxa diferenciais por CLR com Mann-Whitney^22^ e o efeito do ano e da quantidade de DNA. "
          "As duas bibliotecas de uma mesma amostra são réplicas técnicas; para evitar pseudo-replicação, repetiu-se a PERMANOVA com uma biblioteca por amostra (a de maior profundidade)."),
    ("h2", "Conjunto público de Veselovsky et al. (2025)"),
    ("p", f"Reprocessaram-se as leituras públicas de Veselovsky et al. (2025)^23^ (BioProject PRJNA1190309): {n_ves} bibliotecas de {V0.solo.nunique()} tipos de solo. "
          "Cada biblioteca foi subamostrada a 6 500 leituras brutas, com semente fixa, e o mesmo foi feito às seis bibliotecas de solo de 2025. "
          "A unidade independente é a parcela (solo, variante e réplica): as duas profundidades da mesma réplica contam como uma só. "
          "O conjunto completo foi analisado (alfa, NMDS, PERMANOVA, PERMDISP, composição). Para comparar com o desenho de 2025, sortearam-se 3 amostras independentes contra 3 para cada par de solos "
          "(1 000 sorteios, ou todas as combinações quando há menos), nunca com duas bibliotecas da mesma parcela, e repetiu-se com 4, 5 e 6 por grupo. "
          "Em cada sorteio mediram-se o R², o ómega-quadrado (R² corrigido do viés do número de amostras) e se a divisão verdadeira é a melhor das partições possíveis (10 com 3 contra 3). "
          "Como controlo, dividiram-se de forma arbitrária amostras do mesmo solo: o acaso dá 10 %. Os sorteios foram feitos com todas as profundidades e só com a camada superficial (0–10 cm). "
          "Os dados de Veselovsky não foram juntados aos de 2025 em nenhuma análise."),
    ("h2", "Reprodutibilidade"),
    ("p", "Tudo o que se segue ao wf-16s corre com um só comando (*make*) numa imagem Apptainer com versões fixadas (Python 3.14, R 4.5 e vegan 2.7-5). O wf-16s corre fora dessa imagem, com o Nextflow."),

    ("h1", "Resultados"),
    ("h2", "As leituras medem cerca de 1,6 kb e a janela de comprimento quase não conta"),
    ("p", f"As leituras de 2025 têm mediana de {pt(QC.loc['barcode01_2025','len_mediana'], 0)} pb, compatível com o gene completo mais os adaptadores (Fig. 2). "
          f"A janela 800–2000 pb deixa passar 93–97 % das leituras de cada biblioteca de 2025 e classifica {pt(j_ref.pct_classificadas, 1)} % das leituras de solo. "
          f"Estreitar a janela para 1300–1600 pb em leituras brutas reduz a fração classificada para {pt(bruta1316.pct_classificadas, 0)} %, porque só passam cerca de 61 % das leituras, e o R² passa a {pt(bruta1316.R2)}. "
          f"Depois de remover adaptadores e barcodes e de filtrar por qualidade, a janela deixa de importar: R² de {pt(apar.R2.min(), 3)} em todos os testes, fração classificada de {pt(apar.pct_classificadas.min(), 1)} a {pt(apar.pct_classificadas.max(), 1)} %. "
          "Repetido todo o downstream com leituras aparadas e janela de 1300–1600 pb, nenhuma das 13 conclusões comparadas muda."),
    ("fig", "results/python/figures/artigo/F1_comprimentos.png",
     "Comprimento das leituras. Em cima: distribuição por ano (as linhas marcam as janelas de comprimento). Em baixo: percentagem de leituras que passam em cada janela."),
    ("h2", "A identidade mínima, a base e o classificador definem o perfil taxonómico"),
    ("p", f"Com identidade mínima de 95 %, {pt(unc.min(), 0)}–{pt(unc.max(), 0)} % das leituras de solo de 2025 ficam sem género, contra 13 % na comunidade simulada. "
          f"A fração classificada sobe de {pt(b95.pct_classificadas, 0)} % (95 %) para {pt(b90.pct_classificadas, 0)} % (90 %, cobertura 70 %) e {pt(b85.pct_classificadas, 0)} % (85 %), e cai para {pt(b99.pct_classificadas, 0)} % a 99 % (Fig. 3 e 4, Tab. 1). "
          f"A riqueza média passa de {pt(b95.riqueza_media, 0)} para {pt(b85.riqueza_media, 0)} géneros por biblioteca. "
          f"A definição de identidade com indels baixa a fração classificada a 95 % de {pt(b95.pct_classificadas, 0)} para {pt(b95_estrita.pct_classificadas, 0)} %."),
    ("p", f"O peso dos filos acompanha o limiar. Pseudomonadota vale {pt(ref.pct_Pseudomonadota, 0)} % na referência, {pt(a80.pct_Pseudomonadota, 0)} % com identidade 80 %, {pt(silva.pct_Pseudomonadota, 0)} % com a SILVA e {pt(emu.pct_Pseudomonadota, 0)} % com o Emu. "
          f"Acidobacteriota vai de {pt(ref.pct_Acidobacteriota, 1)} % para {pt(silva.pct_Acidobacteriota, 1)} % (SILVA) e {pt(emu.pct_Acidobacteriota, 1)} % (Emu) (Fig. 4). "
          f"Pseudomonadota é o filo dominante nos dois solos em todos os testes com estatística, mas a sua parte varia entre {pt(filo_min, 0)} % e {pt(filo_max, 0)} %."),
    ("fig", "results/python/figures/artigo/F3_varrimento.png",
     "Efeito da identidade mínima e da cobertura da referência (janela 800–2000 pb, bibliotecas de solo de 2025). A linha tracejada marca o limiar de referência (95 %)."),
    ("fig", "results/python/figures/artigo/F8_parametros.png",
     "Em cima: identidade mínima, % classificadas e peso de dois filos (cobertura 90 %). Ao meio: o mesmo para janela e aparagem, SILVA e Emu. Em baixo: R² do solo em cada teste (linha: referência)."),
    ("table", "Varrimento dos parâmetros do upstream (bibliotecas de solo de 2025).",
     ["Identidade", "Cob.", "Janela (pb)", "Classif. (%)", "Gén.", "Riq.", "R² solo"],
     [[f"{int(r.identidade)} %" + (" (com indels)" if r.definicao == "ident_estrita" else ""), f"{int(r.cobertura)} %",
       f"{int(r.len_min)}–{'∞' if r.len_max == float('inf') else int(r.len_max)}",
       pt(r.pct_classificadas, 1), int(r.generos_total), pt(r.riqueza_media, 0), pt(r.R2_solo)] for r in SW.itertuples()
      if (r.definicao == "ident" and r.cobertura == 90 and r.len_min == 800 and r.identidade in (80, 85, 90, 95, 97, 99))
      or (r.definicao == "ident" and r.len_min != 800 and r.identidade == 95)
      or (r.definicao == "ident_estrita" and r.identidade in (85, 95))],
     "Gén.: géneros com pelo menos 2 leituras numa biblioteca; Riq.: riqueza média por biblioteca. R² do solo: PERMANOVA (Bray-Curtis, 999 permutações).",
     [1.7, 0.9, 1.5, 1.3, 1.1, 1.1, 1.0], 5.8),
    ("p", f"A separação Floresta/Jardim aguenta-se nos testes: a divisão verdadeira é a melhor das 10 partições em {n_best} de {len(com_stat)} testes com estatística, "
          f"com R² entre {pt(com_stat.R2.min())} e {pt(com_stat.R2.max())}. "
          f"Em {ROB_SEP[1]} cenários adicionais (distância, nível taxonómico, filtro, identidade e cobertura, janela, definição de identidade), a separação mantém-se em {ROB_SEP[0]}, o filo dominante em {ROB_FILO[0]} de {ROB_FILO[1]} "
          f"e o sentido da diferença de Shannon só em {ROB_SHAN[0]} (Tab. 2). Os cenários partilham as mesmas leituras e não são testes independentes."),
    ("table", "Cenários em que cada conclusão se mantém (solo, 2025).",
     ["Escolha alterada", "Separação", "Shannon", "Filo"],
     [[f.capitalize()] + ["{}/{}".format(*rob(c, f)) for c in ("Floresta/Jardim", "Shannon", "Filo dominante")]
      for f in ("distância", "nível taxonómico", "filtro de abundância", "identidade e cobertura", "janela de comprimento", "definição de identidade")],
     "Referência: parâmetros de referência. Separação: p exato = 0,1; Shannon: mesmo sinal da diferença entre solos.",
     [2.8, 1.3, 1.3, 1.1], 6.2),

    ("h2", "Floresta e Jardim: separação sugestiva, com poder mínimo"),
    ("p", f"Em 2025, a riqueza e o índice de Shannon não diferem entre floresta e jardim (riqueza {X3.iloc[0].Floresta.replace('.', ',')} e {X3.iloc[0].Jardim.replace('.', ',')}; Mann-Whitney p = {pt(X3.iloc[0].p_MW, 1)}). "
          f"A rarefação a 130 leituras iguala a riqueza de 2025 e de 2026 ({pt(K['riqueza_rarefeita130_por_ano']['mean']['2025'], 0)} ± {pt(K['riqueza_rarefeita130_por_ano']['std']['2025'], 0)} e "
          f"{pt(K['riqueza_rarefeita130_por_ano']['mean']['2026'], 0)} ± {pt(K['riqueza_rarefeita130_por_ano']['std']['2026'], 0)}): a menor riqueza de 2026 vem da profundidade (Fig. 5, Tab. 3). "
          f"A composição separa os solos no NMDS (Fig. 6; PERMANOVA R² = {pt(pm['R2'])}, F = {pt(pm['F'])}). "
          f"Com 3 amostras por grupo só há 10 partições dos rótulos, por isso o menor p possível é 0,1 e foi esse o valor obtido ({pt(pm['p'], 2)}). Não é considerado significativo. "
          f"O ANOSIM (R = {pt(K['anosim_solo_2025']['R'])}) e o PERMDISP (F = {pt(K['permdisp_solo_2025']['F'], 1)}; p = {pt(K['permdisp_solo_2025']['p'], 2)}) dão o mesmo valor de p. "
          "A distância média ao centroide é duas vezes maior no jardim (0,29) do que na floresta (0,14), por isso a PERMANOVA pode misturar localização e dispersão. "
          f"Com as {K['n_sem_pseudorep']} amostras independentes de 2025 e 2026, R² = {pt(pm_all['R2'])} e p = {pt(pm_all['p'], 3)}; o ano não tem efeito detetável (R² = {pt(pm_ano['R2'])}; p = {pt(pm_ano['p'], 2)})."),
    ("p", f"A dissimilaridade de Bray-Curtis não se associa à distância geográfica em 2025 (Mantel, ρ = {pt(K['mantel_2025']['r_spearman'])}; p = {pt(K['mantel_2025']['p'])}), "
          f"mas as amostras distam no máximo {pt(K['mantel_2025']['dist_max_m'], 0)} m e o teste só cobre uma escala local. "
          "A cobertura de Good, sem filtro de abundância, é de 0,95–0,98 em 2025 e de 0,77–0,92 nas quatro bibliotecas utilizáveis de 2026."),
    ("table", "Diversidade alfa das bibliotecas com pelo menos 100 leituras classificadas (sem filtro de abundância).",
     ["Ano", "Biblioteca", "Solo", "Leit.", "Gén.", "Chao1", "Shan.", "Piel.", "Good"],
     [[int(r.Ano), r.Biblioteca.replace(" · ", " "), r.Solo, int(r.Leituras), int(r.Riqueza), pt(r.Chao1, 0), pt(r.Shannon), pt(r.Pielou), pt(r.Goods)] for r in XA.itertuples()],
     "Chao1: estimador com correção de viés. Good: cobertura de Good (1 − singletons/leituras).",
     [0.9, 1.5, 1.3, 1.1, 1.0, 1.0, 1.0, 1.0, 0.9], 5.6),
    ("fig", "results/python/figures/artigo/F7_rarefacao.png",
     "Curvas de rarefação (géneros observados). A linha vertical marca as 130 leituras usadas para igualar a profundidade."),
    ("fig", "results/python/figures/artigo/F4_nmds.png",
     f"NMDS (Bray-Curtis, géneros) das bibliotecas de solo. Círculos: 2025; triângulos: 2026. Tensão = {pt(STRESS)}."),
    ("p", f"A distância e o nível taxonómico alteram o R² do solo entre {pt(X2.R2.min())} e {pt(X2.R2.max())} (Tab. 4); Jaccard dá valores mais baixos e o Aitchison dá mais peso a géneros raros. "
          f"Dos {K['x7_n_testados']} géneros testados, nenhum é diferencial após correção para múltiplos testes (menor q = {pt(K['x7_min_q'])}). "
          f"No SIMPER, os que mais contribuem são {', '.join(list(K['simper_top5'])[:4])}; *Massilia* e *Sporosarcina* são mais abundantes no jardim e *Usitatibacter*, *Ferruginibacter* e *Terrimonas* na floresta. "
          "São hipóteses."),
    ("table", "Separação Floresta/Jardim em 2025 (PERMANOVA, R²) por nível taxonómico e distância.",
     ["Nível", "Bray", "Jaccard", "Hellinger", "Aitchison"],
     [[lv] + [pt(X2[(X2.Nivel == lv) & (X2.Metrica == m)].R2.iloc[0]) for m in ("bray", "jaccard", "hellinger", "aitchison")] for lv in ("Filo", "Classe", "Ordem", "Familia", "Genero")],
     "Seis bibliotecas (3 floresta, 3 jardim). O menor p possível é 0,1.",
     [1.5, 1.2, 1.2, 1.4, 1.4], 6.2),
    ("p", "Pseudomonadota, Bacillota e Bacteroidota dominam as bibliotecas (Fig. 7). Em 2026, as duas bibliotecas da amostra SJ4 têm 34 % e 32 % de Bacillota, mais do dobro do máximo de 2025 (17 %, SJ1). "
          f"Na comunidade simulada, três géneros de Yersiniaceae (*Rahnella*, *Ewingella* e *Rouxiella*) somam {pt(K['mock']['top3_pct'], 1)} % das leituras classificadas e {K['mock']['n_generos']} géneros são detetados, três com menos de 0,1 %. "
          f"A réplica técnica SJ4 (10 e 20 ng) tem Bray-Curtis de {pt(K['replica_tecnica_SJ4_bray'])}, abaixo da média entre solos distintos em 2025 ({pt(K['bray_medio_entre_solos_2025'])}; intervalo {pt(K['bray_min_max_entre_solos_2025'][0])}–{pt(K['bray_min_max_entre_solos_2025'][1])})."),
    ("fig", "results/python/figures/artigo/F5_filos.png",
     "Composição por filo (abundância relativa entre géneros classificados)."),
    ("h2", f"{pobres26} de {len(dep26)} bibliotecas de 2026 ficaram quase vazias"),
    ("p", f"Em 2025 cada biblioteca de solo tem 5 500–7 600 leituras. Em 2026, {pobres26} das {len(dep26)} bibliotecas têm menos de 100 leituras retidas (Fig. 8, Tab. 5). "
          f"A falha não se explica pela concentração nem pela pureza do DNA (correlação de Spearman com o máximo de leituras: concentração ρ = {pt(K['dna_vs_leituras_spearman']['DNA_ng_ul'][0])}, A260/230 ρ = {pt(K['dna_vs_leituras_spearman']['A260_230'][0])}, n = 5). "
          "A amostra SF5, com A260/230 de 0,83, falhou nas duas quantidades, mas a SJ4, com 0,77, foi a que mais leituras deu. "
          "Sugere um problema na preparação ou na quantificação da biblioteca, que os dados não permitem confirmar."),
    ("fig", "results/python/figures/artigo/F2_profundidade.png",
     "Leituras por biblioteca: total e classificadas ao nível do género (abundância ≥ 2). Escala symlog."),
    ("table", "Bibliotecas de 2026: qualidade do DNA e leituras obtidas.",
     ["Amostra", "Solo", "ng/µl", "A260/230", "Leituras 10 ng", "Leituras 20 ng"],
     [[r.Amostra, r.Solo, f"{r.DNA_ng_ul:.1f}".replace(".", ","), f"{r.A260_230:.2f}".replace(".", ","), int(r.Leituras_10ng), int(r.Leituras_20ng)] for r in X10.itertuples()],
     "Leituras totais depois do wf-16s (inclui não classificadas). Concentração e razões de absorvância da folha de metadados.",
     [1.4, 1.6, 1.2, 1.4, 1.8, 1.8], 6.2),

    ("h2", "Veselovsky et al. (2025), analisado sozinho"),
    ("p", f"Nas {n_ves} bibliotecas públicas, o solo explica R² = {pt(ves_solo.R2)} da composição (PERMANOVA, p = {pt(ves_solo.p, 4)}); com uma biblioteca por parcela (n = {int(ves_solo_u.n)}), R² = {pt(ves_solo_u.R2)}. "
          f"O PERMDISP também é significativo (F = {pt(ves_disp.F, 1)}), por isso parte da diferença pode ser de dispersão. "
          f"A riqueza não difere entre solos (Kruskal-Wallis p = {pt(ves_ri.p, 2)}), mas o Shannon sim, e é mais baixo no solo Black leached (Fig. 10). "
          f"Com os mesmos parâmetros, {pt(vm.pct_classificadas, 0)} % das leituras recebem género, contra {pt(nm.pct_classificadas, 0)} % nas seis bibliotecas de solo de 2025, e a identidade mediana da melhor correspondência é {pt(vm.ident_mediana, 1)} % e {pt(nm.ident_mediana, 1)} %. "
          "A composição por filo é outra: Bacillota e Actinomycetota pesam mais nos solos de Veselovsky do que nos de 2025. Uma das 48 bibliotecas (26_ONT) tem comprimento médio de 1 151 pb e foi mantida."),
    ("h2", "Comparação: a separação de 2025 e os sorteios de 3 contra 3"),
    ("p", f"Em sorteios de 3 amostras independentes contra 3 entre solos de Veselovsky, a divisão verdadeira é a melhor das 10 partições em {pt(V2e.pct_melhor_particao.min(), 1)}–{pt(V2e.pct_melhor_particao.max(), 1)} % dos sorteios; "
          f"em divisões arbitrárias dentro do mesmo solo, em {pt(V2d.pct_melhor_particao.min(), 1)}–{pt(V2d.pct_melhor_particao.max(), 1)} % (o acaso dá 10 %) (Fig. 9, Tab. 6). "
          f"O R² mediano é {pt(V2e.R2_mediana.min())}–{pt(V2e.R2_mediana.max())}, e o de 2025 é {pt(nossa.nossa_R2)}; o ómega-quadrado mediano é {pt(V2e.omega2_mediana.min())}–{pt(V2e.omega2_mediana.max())}, e o de 2025 {pt(nossa.nossa_omega2)}. "
          f"Entre {pt(V2e.pct_sorteios_R2_ge_nossa.min(), 0)} % e {pt(V2e.pct_sorteios_R2_ge_nossa.max(), 0)} % dos sorteios têm R² igual ou maior do que o de 2025. "
          f"Só com a camada superficial, a divisão verdadeira é a melhor em {pt(V20e.pct_melhor_particao.min(), 1) if V20e.pct_melhor_particao.min() < 99.95 else '100'}{'–100' if V20e.pct_melhor_particao.min() < 99.95 else ''} % dos sorteios e o controlo dá {pt(V20d.pct_melhor_particao.min(), 0)}–{pt(V20d.pct_melhor_particao.max(), 0)} %. "
          "Com 3 contra 3 o p exato mínimo é 0,1, por isso nenhum destes sorteios pode ser significativo, e a palavra não é usada para 2025. "
          "Com 4, 5 e 6 amostras por grupo a divisão verdadeira continua a ser a melhor partição e o controlo desce para o valor esperado ao acaso (Fig. 9)."),
    ("table", "Sorteios de 3 amostras independentes contra 3 em Veselovsky et al. (2025), todas as profundidades.",
     ["Comparação", "Sorteios", "Melhor partição (%)", "R² mediano", "R² (quartis)", "ω² mediano", "R² ≥ 2025 (%)"],
     lin_sorteios(V2e) + lin_sorteios(V2d),
     f"Melhor partição: % de sorteios em que a divisão verdadeira é a de maior pseudo-F das 10 (acaso: 10 %). As três últimas linhas são o controlo, com divisões arbitrárias dentro do mesmo solo. Separação de 2025: R² = {pt(nossa.nossa_R2)}; ω² = {pt(nossa.nossa_omega2)}.",
     [2.3, 0.8, 0.9, 0.8, 1.2, 0.8, 0.9], 7.0),
    ("fig", "results/python/figures/artigo/F9_sorteios.png",
     "Em cima: R² em sorteios de 3 contra 3 entre solos de Veselovsky (a linha tracejada é a separação de 2025). Em baixo: % de sorteios em que a divisão verdadeira é a melhor partição, com 3 a 6 amostras por grupo."),
    ("fig", "results/python/figures/artigo/F10_comparacao.png",
     "Em cima: identidade da melhor correspondência nas leituras de Veselovsky e nas de 2025 (linha: 95 %). Em baixo: composição por filo (V: Veselovsky; JBP: Jardim Botânico do Porto, 2025)."),

    ("h1", "Discussão"),
    ("h2", "O que se mantém e o que depende de escolhas"),
    ("p", f"A separação entre floresta e jardim mantém-se quando se muda a janela, a aparagem, a identidade, a cobertura, o filtro, a base e o classificador (R² entre {pt(com_stat.R2.min(), 2)} e {pt(com_stat.R2.max(), 2)}). "
          "A fração classificada, a riqueza e a lista de géneros dependem do limiar de identidade e da profundidade. "
          f"O sentido da diferença de Shannon entre solos não é estável ({ROB_SHAN[0]} de {ROB_SHAN[1]} cenários) e não é tratado como resultado. "
          "A riqueza compara-se com rarefação e nunca entre bibliotecas de profundidades muito diferentes."),
    ("h2", "O filo dominante e o limiar de identidade"),
    ("p", f"Pseudomonadota é o filo mais abundante em todos os testes, mas os {pt(ref.pct_Pseudomonadota, 0)} % pertencem aos parâmetros de referência e não são uma medida da comunidade. "
          f"Com identidade 80 %, SILVA ou Emu desce para {pt(emu.pct_Pseudomonadota, 0)}–{pt(a80.pct_Pseudomonadota, 0)} % e Acidobacteriota sobe de {pt(ref.pct_Acidobacteriota, 0)} % para 13–15 %. "
          "Uma explicação possível, não testada, é que o limiar de 95 % exclui mais leituras de filos mal representados na base (como Acidobacteriota) e, por isso, aumenta a parte de Pseudomonadota. "
          "As leituras de solo têm identidade modal de 91–93 %, contra cerca de 98 % na comunidade simulada (Fig. 11). Isto sugere que muitos géneros do solo divergem das sequências da base e que o erro de sequenciação não explica sozinho a baixa classificação. "
          "Sem uma comunidade de solo de composição conhecida, não é possível dizer qual dos perfis (referência, SILVA ou Emu) está mais perto da realidade. "
          "A cobertura da referência quase não importa, porque quase todas as leituras alinham em mais de 95 % da referência."),
    ("fig", "results/python/figures/artigo/F6_identidade.png",
     "Identidade (em cima) e cobertura da referência (em baixo) da melhor correspondência. A linha tracejada marca os limiares de referência."),
    ("h2", "Comparação com Veselovsky et al. (2025)"),
    ("p", "A separação medida com 3 amostras contra 3 é do tamanho das que se obtêm ao sortear 3 contra 3 num conjunto onde os solos se separam com folga (R² da PERMANOVA completa 0,41–0,45). "
          "Isto não prova que floresta e jardim sejam diferentes: os solos, a região, a extração e o protocolo de Veselovsky são outros, e com 3 contra 3 o p mínimo é 0,1. "
          "Mostra que um R² como o de 2025 é o que se obtém quando há diferença real, e que o controlo dentro do solo dá o valor esperado ao acaso. Com 4–6 amostras por grupo, a divisão verdadeira é sempre a melhor partição nesse conjunto."),
    ("h2", "Limites"),
    ("p", "Com três amostras por grupo a PERMANOVA não dá p < 0,1 em 2025; é uma propriedade do desenho. Juntar os dois anos aumenta o poder (p ≈ 0,03 com nove amostras independentes), mas só se o ano não tiver efeito. "
          "As cinco amostras de 2026 geraram dez bibliotecas, e só três amostras (SJ4, SF4 e SJ5) têm dados utilizáveis. "
          "A reclassificação em Python usa só o alinhamento primário. O GTDB não foi testado; a SILVA e o Emu foram corridos uma vez, o Emu sobre leituras de 800–2000 pb sem limiar de identidade. "
          "Em Veselovsky, as 48 bibliotecas têm pseudo-replicação (duas profundidades por parcela), as bibliotecas foram subamostradas a 6 500 leituras e uma delas tem leituras mais curtas (26_ONT). "
          "As amostras de 2025 e de 2026 têm o mesmo código para solos distintos (SJ4) e foram tratadas como amostras diferentes."),

    ("h1", "Conclusões"),
    ("p", f"A separação entre floresta e jardim em 2025 mantém-se em {n_best} de {len(com_stat)} testes de parâmetros e com leituras aparadas, mas com 3 amostras por grupo o p exato mínimo é 0,1 e não é considerada significativa. "
          "O limiar de identidade, a base e o classificador mudam a fração classificada e o peso dos filos, e por isso as abundâncias absolutas dos filos não são resultado. "
          "O conjunto de Veselovsky mostra que uma separação do tamanho da de 2025 aparece em sorteios de 3 contra 3 de solos que se separam com folga. "
          "A melhoria mais provável é laboratorial: mais amostras independentes por solo e agrupamento equimolar dos barcodes."),

    ("h1", "Agradecimentos"),
    ("p", "À equipa docente de Sequenciação de Genomas e Metagenomas, pelos dados, pelos metadados e pelo guião de análise em R, e ao CIIMAR pela quantificação do DNA."),

    ("h1", "Disponibilidade do código"),
    ("p", "Todo o código (workflow, *Makefile*, receita do contentor, scripts de Python e R, parâmetros e tabelas) está no repositório *eDna_SGM*, e as tabelas completas em *results/python/tables/*. "
          "O caderno *notebooks/comparacao.ipynb* corre a partir dessas tabelas. As leituras de Veselovsky et al. são públicas (PRJNA1190309) e não estão no repositório."),

    ("h1", "Material suplementar"),
    ("table", "Suplementar: todos os testes de parâmetros (bibliotecas de solo de 2025), incluindo os que não favorecem a leitura proposta.",
     ["Teste", "Classif. (%)", "R²", "p exato", "Pseudom. (%)", "Acidob. (%)"],
     [[f"{r.grupo}: {r.opcao}", pt(r.pct_classificadas, 1), "–" if pd.isna(r.R2) else pt(r.R2), "–" if pd.isna(r.p_exato) else pt(r.p_exato, 1),
       "–" if pd.isna(r.pct_Pseudomonadota) else pt(r.pct_Pseudomonadota, 1), "–" if pd.isna(r.pct_Acidobacteriota) else pt(r.pct_Acidobacteriota, 1)] for r in P1.itertuples()],
     "Pseudom.: Pseudomonadota; Acidob.: Acidobacteriota; percentagens sobre as leituras brutas. Os testes com identidade 99 % e com indels a 99 % deixam bibliotecas sem leituras; os testes em que a identidade ou a base mudam o peso dos filos estão acima. "
     "Em todos o valor de p exato é 0,1 (mínimo possível com 3 contra 3).",
     [4.1, 0.9, 0.7, 0.7, 0.9, 0.9], 8.2),

    ("h1", "Referências"),
    ("refs",),
]

REFERENCES = [
    "Fierer, N. Embracing the unknown: disentangling the complexities of the soil microbiome. *Nat. Rev. Microbiol.* **15**, 579–590 (2017).",
    "Johnson, J. S. *et al.* Evaluation of 16S rRNA gene sequencing for species and strain-level microbiome analysis. *Nat. Commun.* **10**, 5029 (2019).",
    "Callahan, B. J. *et al.* High-throughput amplicon sequencing of the full-length 16S rRNA gene with single-nucleotide resolution. *Nucleic Acids Res.* **47**, e103 (2019).",
    "Oxford Nanopore Technologies. EPI2ME wf-16s, versão 1.6.1. https://github.com/epi2me-labs/wf-16s (2025).",
    "Li, H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* **34**, 3094–3100 (2018).",
    "Schoch, C. L. *et al.* NCBI Taxonomy: a comprehensive update on curation, resources and tools. *Database* **2020**, baaa062 (2020).",
    "Oksanen, J. *et al.* vegan: Community Ecology Package. R package (2022).",
    "Di Tommaso, P. *et al.* Nextflow enables reproducible computational workflows. *Nat. Biotechnol.* **35**, 316–319 (2017).",
    "Harris, C. R. *et al.* Array programming with NumPy. *Nature* **585**, 357–362 (2020).",
    "Virtanen, P. *et al.* SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nat. Methods* **17**, 261–272 (2020).",
    "Bray, J. R. & Curtis, J. T. An ordination of the upland forest communities of southern Wisconsin. *Ecol. Monogr.* **27**, 325–349 (1957).",
    "Kruskal, J. B. Nonmetric multidimensional scaling: a numerical method. *Psychometrika* **29**, 115–129 (1964).",
    "Anderson, M. J. A new method for non-parametric multivariate analysis of variance. *Austral Ecol.* **26**, 32–46 (2001).",
    "Anderson, M. J. Distance-based tests for homogeneity of multivariate dispersions. *Biometrics* **62**, 245–253 (2006).",
    "Clarke, K. R. Non-parametric multivariate analyses of changes in community structure. *Aust. J. Ecol.* **18**, 117–143 (1993).",
    "Mantel, N. The detection of disease clustering and a generalized regression approach. *Cancer Res.* **27**, 209–220 (1967).",
    "Benjamini, Y. & Hochberg, Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J. R. Stat. Soc. B* **57**, 289–300 (1995).",
    "Chao, A. Nonparametric estimation of the number of classes in a population. *Scand. J. Stat.* **11**, 265–270 (1984).",
    "Good, I. J. The population frequencies of species and the estimation of population parameters. *Biometrika* **40**, 237–264 (1953).",
    "Weiss, S. *et al.* Normalization and microbiome sampling depth. *Microbiome* **5**, 27 (2017).",
    "Gloor, G. B., Macklaim, J. M., Pawlowsky-Glahn, V. & Egozcue, J. J. Microbiome datasets are compositional: and this is not optional. *Front. Microbiol.* **8**, 2224 (2017).",
    "Mann, H. B. & Whitney, D. R. On a test of whether one of two random variables is stochastically larger than the other. *Ann. Math. Stat.* **18**, 50–60 (1947).",
    "Veselovsky, A. *et al.* Dados de sequenciação nanopore do gene 16S completo de solos (Frontiers in Microbiology, 2025). doi:10.3389/fmicb.2025.1633360; leituras públicas no BioProject PRJNA1190309 (ENA).",
    "Quast, C. *et al.* The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. *Nucleic Acids Res.* **41**, D590–D596 (2013).",
    "Curry, K. D. *et al.* Emu: species-level microbial community profiling of full-length 16S rRNA Oxford Nanopore sequencing data. *Nat. Methods* **19**, 845–853 (2022).",
    "De Coster, W. & Rademakers, R. NanoPack2: population-scale evaluation of long-read sequencing data. *Bioinformatics* **39**, btad311 (2023).",
    "Wick, R. R. Porechop. https://github.com/rrwick/Porechop (2018).",
]
