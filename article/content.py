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
         "réplica em Python e sensibilidade dos parâmetros")
TITLE_LINE = f"**{TITLE}**"
# Os números de estudante ficam num ficheiro local, fora do git (article/autores.local.txt, uma linha).
_local = Path(__file__).with_name("autores.local.txt")
AUTHORS = _local.read_text(encoding="utf-8").strip() if _local.exists() else "Marcos, Afonso; Afonso, Pedro"
SHORT_AUTHORS = "Marcos & Afonso"
AFFILIATIONS = ["^a^Departamento de Biologia, Faculdade de Ciências da Universidade do Porto (FCUP), Rua do Campo Alegre 1021 1055, 4169-007 Porto, Portugal"]
KEYWORDS = "16S rRNA; nanopore; microbioma do solo; EPI2ME wf-16s; PERMANOVA; reprodutibilidade"

# ---- números usados no texto
n25 = K["n_2025"]
pm = K["permanova_solo_2025_bray_genero"]
pm_all = K["permanova_solo_sem_pseudorep"]
pm_ano = K["permanova_ano_sem_pseudorep"]
b95 = sw(95, 90)
b90 = sw(90, 70)
b85 = sw(85, 70)
b80 = sw(80, 50)
b99 = sw(99, 90)
v_corr = VAL.Spearman_generos.mean()
unc = DEP[(DEP.Ano == 2025) & DEP.Solo.isin(["Floresta", "Jardim"])].Nao_classificadas_pct
j1000 = SW[(SW.len_min == 1000) & (SW.len_max == 1500) & (SW.identidade == 95) & (SW.cobertura == 90)].iloc[0]
b95_estrita = sw(95, 90, defn="ident_estrita")
j_ref = sw(95, 90)

ABSTRACT = (
    "Reanalisámos em Python e R leituras nanopore do gene 16S completo de solo do Jardim Botânico do Porto (2025 e 2026), a partir do workflow EPI2ME wf-16s. "
    f"Com identidade mínima de 95 %, {pt(unc.min(), 0)}–{pt(unc.max(), 0)} % das leituras de solo ficam sem género; a fração classificada vai de {pt(b95.pct_classificadas, 0)} % (95 %) a {pt(b85.pct_classificadas, 0)} % (85 %). "
    "A comunidade simulada tem identidade modal de 98 % e o solo 91–93 %, sugerindo divergência da referência. "
    "A janela 1000–1500 pb elimina mais de 89 % das leituras, que medem cerca de 1,6 kb. "
    f"Floresta e Jardim separam-se (PERMANOVA, R² = {pt(pm['R2'])}), mas com três réplicas por grupo o menor p possível é 0,1; "
    f"com nove amostras independentes, p = {pt(pm_all['p'], 3)}. Em {ROB_SEP[1]} cenários, essa separação mantém-se em {ROB_SEP[0]} e o sentido da diferença de Shannon em {ROB_SHAN[0]}. "
    "Seis de dez bibliotecas de 2026 ficaram com menos de 100 leituras."
)
assert len(ABSTRACT.split()) <= 150, len(ABSTRACT.split())

BLOCKS = [
    ("h1", "Introdução"),
    ("p", "O solo é um dos ambientes microbianos mais diversos e menos caracterizados.^1^ A sequenciação de amplicões do gene 16S rRNA "
          "em plataformas de leituras longas permite cobrir o gene completo (~1,5 kb) e melhorar a resolução taxonómica em relação "
          "a regiões curtas,^2,3^ à custa de uma taxa de erro por leitura mais elevada. O workflow EPI2ME wf-16s^4^ alinha as leituras "
          "a uma base de dados de referência com o minimap2^5^ e atribui a taxonomia do NCBI,^6^ mas o resultado depende de limiares "
          "(comprimento, identidade, cobertura) cuja influência raramente é quantificada."),
    ("p", "Na unidade curricular de Sequenciação de Genomas e Metagenomas, as turmas de 2025 e de 2026 amostraram solo de floresta e de jardim "
          "no Jardim Botânico do Porto e sequenciaram o 16S por nanopore. A análise de referência da aula usa R (vegan).^7^ "
          "Neste trabalho (i) repetimos toda a análise a jusante em Python, (ii) corremos o upstream na linha de comandos, e "
          "(iii) fizemos um varrimento sistemático dos parâmetros e dos filtros, para perceber o que é robusto e o que depende de escolhas, "
          "e (iv) avaliámos criticamente o desenho experimental (réplicas, profundidade, pseudo-replicação)."),

    ("h1", "Material e Métodos"),
    ("h2", "Dados e metadados"),
    ("p", "Usámos as leituras FASTQ de 2025 (sete amostras de solo, três de floresta, SF1–SF3, e quatro de jardim, SJ1–SJ4, mais uma comunidade simulada) "
          "e de 2026 (cinco solos, SJ4, SJ5, SF4, SF5 e SF6, preparados com 10 e 20 ng de DNA na PCR, 10 bibliotecas). "
          "A amostra SJ2 de 2025 não tem leituras na pasta de dados. As coordenadas de 2026 chegam em formatos mistos (graus decimais, "
          "graus-minutos-segundos, vírgula decimal) e foram uniformizadas por uma função equivalente à do guião de R. "
          "Os ficheiros de leituras de 2025 incluem barcodes extra (18–20) com 1–2 leituras, que tratámos como ruído."),
    ("p", "O DNA do solo foi extraído com o **DNeasy PowerSoil Pro Kit** (Qiagen). A concentração foi quantificada com o **Qubit 1X dsDNA HS Assay Kit** (Thermo Fisher Scientific). "
          "As bibliotecas foram preparadas com o **Rapid Sequencing DNA - 16S Barcoding Kit 24 V14** da Oxford Nanopore Technologies (**SQK-16S114.24**) "
          "e sequenciadas em plataforma MinION/GridION."),
    ("fig", "article/assets/F0_fluxo_trabalho.png",
     "Fluxo experimental e bioinformático. Do solo à extração, quantificação, barcoding e sequenciação Nanopore; as leituras passam pelo wf-16s e a contagem resultante é analisada em Python e R."),
    ("h2", "Controlo de qualidade das leituras"),
    ("p", "Contámos leituras, comprimentos e qualidade média (média na escala de probabilidade de erro) por barcode diretamente nos FASTQ (script *01_fastq_qc.py*)."),
    ("h2", "Upstream"),
    ("p", "O wf-16s v1.6.1 foi executado com Nextflow e Apptainer,^8^ com o classificador minimap2, a base NCBI 16S/18S do EPI2ME (30 345 sequências), "
          "comprimento 800–2000 pb, identidade ≥ 95 %, cobertura da referência ≥ 90 % e nível taxonómico de género (parâmetros do repositório, *config/params.sh*). "
          "Para varrer os limiares sem repetir o alinhamento, alinhámos todas as leituras uma vez com o minimap2 2.28 (*-cx map-ont*, só alinhamento primário), "
          "guardámos os PAF e reatribuímos géneros em Python para identidades de 80 a 99 %, coberturas de 50, 70 e 90 % e várias janelas de comprimento. "
          f"A corrida limpa do wf-16s reproduz a tabela de contagens da aula nas 21 colunas, e a reclassificação em Python reproduz o wf-16s (correlação de Spearman média entre as contagens por género: {pt(v_corr)}; diferença de 0,1–0,5 % nas leituras classificadas). "
          "Num ponto fora dos parâmetros por omissão (identidade 90 %, cobertura 70 %) o wf-16s classificou 76,6 % das leituras de solo de 2025 e a reclassificação 76,5 %. "
          "A identidade do wf-16s só reproduz estas contagens se não contar os indels (correspondências sobre correspondências mais substituições)."),
    ("h2", "Análise a jusante em Python e R"),
    ("p", "Replicámos o guião de R com pandas, NumPy e SciPy:^9,10^ filtro de abundância (> 1 leitura por género e biblioteca) "
          "e remoção de leituras não classificadas; riqueza e índice de Shannon; distância de Bray-Curtis^11^ sobre abundâncias relativas e NMDS^12^ "
          "(*metaMDS* do vegan^7^); composição por filo e género. As funções estatísticas em Python estão no módulo *edna.py*, incluindo "
          "PERMANOVA,^13^ PERMDISP,^14^ ANOSIM,^15^ teste de Mantel,^16^ SIMPER e correção de Benjamini-Hochberg,^17^ com permutações de rótulos (4 999–9 999). As estatísticas (R², F e R) da PERMANOVA, do ANOSIM e do PERMDISP foram confirmadas contra o vegan.^7^"),
    ("h2", "Extensões"),
    ("p", "Acrescentámos: índices de Pielou, Simpson, Chao1^18^ e cobertura de Good,^19^ calculados nas contagens sem filtro (com filtro de singletons, Chao1 e a cobertura de Good perdem significado); "
          "rarefação a 130 leituras;^20^ quatro distâncias (Bray-Curtis, Jaccard, Hellinger e Aitchison^21^) em cinco níveis taxonómicos; "
          "sensibilidade ao filtro de abundância (sem filtro a 1 % da biblioteca); teste de Mantel entre a distância geográfica (fórmula de haversine) e Bray-Curtis; "
          "taxa diferenciais por CLR e teste de Mann-Whitney;^22^ e análise do efeito do ano e da quantidade de DNA. "
          "Para tratar a pseudo-replicação (as duas bibliotecas de uma mesma amostra são réplicas técnicas), repetimos a PERMANOVA com uma biblioteca por amostra (a de maior profundidade)."),
    ("h2", "Robustez das conclusões"),
    ("p", f"Para saber que conclusões dependem das escolhas de análise, repetimo-las em {ROB_SEP[1]} cenários alternativos aos parâmetros da aula (distância, nível taxonómico, filtro de abundância, identidade e cobertura, "
          "janela de comprimento e definição de identidade), nas seis bibliotecas de solo de 2025. A separação conta como mantida quando a divisão Floresta/Jardim é a de maior pseudo-F entre todas as partições (p exato = 0,1); "
          "a diferença de Shannon, quando tem o mesmo sinal que com os parâmetros da aula; o filo dominante, quando é o mesmo nos dois solos."),
    ("h2", "Reprodutibilidade"),
    ("p", "A análise que se segue ao wf-16s corre com um só comando (*make*) dentro de uma imagem Apptainer com versões fixadas (Python 3.14, R 4.5 e vegan 2.7-5). O upstream corre fora dessa imagem, com o Nextflow."),

    ("h1", "Resultados"),
    ("h2", "As leituras de 16S completo medem cerca de 1,6 kb"),
    ("p", f"As leituras de 2025 concentram-se num pico estreito (mediana {pt(QC.loc['barcode01_2025','len_mediana'], 0)} pb), compatível com o gene completo mais as sequências adaptadoras (Fig. 2). "
          f"Em 2026 há, além do pico, uma cauda de leituras mais curtas (300–1500 pb). A janela 1000–1500 pb "
          f"deixa passar apenas 4–11 % das leituras de cada biblioteca de 2025, contra 93–97 % na janela 800–2000 pb. "
          f"Com 1000–1500 pb, o upstream classifica {pt(j1000.pct_classificadas, 1)} % das leituras de solo de 2025, contra {pt(j_ref.pct_classificadas, 1)} % com 800–2000 pb: "
          "as poucas leituras que passam são truncadas e não cobrem 90 % da referência. Os parâmetros que reproduzem a tabela da aula são os da janela 800–2000 pb."),
    ("fig", "results/python/figures/artigo/F1_comprimentos.png",
     "Comprimento das leituras. Em cima: distribuição por ano (as linhas marcam as duas janelas de comprimento). Em baixo: percentagem de leituras que passam em cada janela."),
    ("h2", "Seis de dez bibliotecas de 2026 ficaram praticamente vazias"),
    ("p", f"Em 2025 cada biblioteca de solo tem 5 900–7 900 leituras. Em 2026, seis das dez bibliotecas têm 60 leituras ou menos (cinco têm 10 ou menos) e só duas de cada quantidade de DNA "
          f"(10 e 20 ng) ficaram acima de 100 leituras classificadas (Fig. 3, Tab. 1). A falha não se explica pela concentração nem pela pureza do DNA extraído "
          f"(correlação de Spearman com o máximo de leituras: concentração ρ = {pt(K['dna_vs_leituras_spearman']['DNA_ng_ul'][0])}, A260/230 ρ = {pt(K['dna_vs_leituras_spearman']['A260_230'][0])}, "
          f"n = 5); a amostra SF5, com A260/230 de 0,83, falhou em ambas as quantidades, mas a SJ4, com 0,77, foi a que mais leituras deu. "
          f"Isto sugere um problema na preparação ou na quantificação da biblioteca (por exemplo, agrupamento desigual dos barcodes), não no extrato, mas os dados não permitem confirmá-lo."),
    ("fig", "results/python/figures/artigo/F2_profundidade.png",
     "Leituras por biblioteca: total e classificadas ao nível do género (abundância ≥ 2). Escala symlog."),
    ("table", "Bibliotecas de 2026: qualidade do DNA e leituras obtidas.",
     ["Amostra", "Solo", "ng/µl", "A260/230", "Leituras 10 ng", "Leituras 20 ng"],
     [[r.Amostra, r.Solo, f"{r.DNA_ng_ul:.1f}".replace(".", ","), f"{r.A260_230:.2f}".replace(".", ","), int(r.Leituras_10ng), int(r.Leituras_20ng)] for r in X10.itertuples()],
     "Leituras totais depois do wf-16s (inclui não classificadas). Concentração e razões de absorvância da folha de metadados.",
     [1.4, 1.6, 1.2, 1.4, 1.8, 1.8], 6.2),
    ("h2", "A identidade mínima define o perfil"),
    ("p", f"Com os parâmetros do guião (identidade ≥ 95 %, cobertura ≥ 90 %), {pt(unc.min(), 0)}–{pt(unc.max(), 0)} % das leituras de solo de 2025 ficam sem género, "
          f"contra 13 % na comunidade simulada. A fração classificada sobe de {pt(b95.pct_classificadas, 0)} % (95 %) para {pt(b90.pct_classificadas, 0)} % com 90 % de identidade "
          f"(cobertura 70 %) e para {pt(b85.pct_classificadas, 0)} % com 85 %, e cai para {pt(b99.pct_classificadas, 0)} % a 99 % (Fig. 4, Tab. 2). "
          f"A riqueza média em géneros passa de {pt(b95.riqueza_media, 0)} (95 %) para {pt(b85.riqueza_media, 0)} (85 %), mas o R² do solo na PERMANOVA mantém-se numa gama estreita "
          f"({pt(SW[(SW.len_min==800)&(SW.len_max==2000)].R2_solo.min())}–{pt(SW[(SW.len_min==800)&(SW.len_max==2000)].R2_solo.max())}). "
          "A leitura é que os limiares mudam muito a riqueza e pouco a separação entre solos, e que identidades baixas aumentam a classificação mas arriscam atribuições erradas, "
          "o que a base de referência (que inclui 18S) e a divergência típica de géneros de solo não cultivados tornam difícil de separar."),
    ("fig", "results/python/figures/artigo/F3_varrimento.png",
     "Efeito da identidade mínima e da cobertura da referência (janela 800–2000 pb, bibliotecas de solo de 2025). A linha tracejada marca o limiar do guião (95 %)."),
    ("table", "Varrimento dos parâmetros do upstream (bibliotecas de solo de 2025).",
     ["Identidade", "Cob.", "Janela (pb)", "Classif. (%)", "Gén.", "Riq.", "R² solo"],
     [[f"{int(r.identidade)} %" + (" (estrita)" if r.definicao == "ident_estrita" else ""), f"{int(r.cobertura)} %",
       f"{int(r.len_min)}–{'∞' if r.len_max == float('inf') else int(r.len_max)}",
       pt(r.pct_classificadas, 1), int(r.generos_total), pt(r.riqueza_media, 0), pt(r.R2_solo)] for r in SW.itertuples()
      if (r.definicao == "ident" and r.cobertura == 90 and r.len_min == 800 and r.identidade in (80, 85, 90, 95, 97, 99))
      or (r.definicao == "ident" and r.len_min != 800 and r.identidade == 95)
      or (r.definicao == "ident_estrita" and r.identidade in (85, 95))],
     "Gén.: géneros com pelo menos 2 leituras numa biblioteca; Riq.: riqueza média por biblioteca. R² do solo: PERMANOVA (Bray-Curtis, 999 permutações).",
     [1.7, 0.9, 1.5, 1.3, 1.1, 1.1, 1.0], 5.8),
    ("h2", "Floresta e Jardim: separação sugestiva, mas com poder mínimo"),
    ("p", f"Em 2025, a riqueza e o índice de Shannon não diferem entre floresta e jardim (riqueza {X3.iloc[0].Floresta.replace('.', ',')} vs {X3.iloc[0].Jardim.replace('.', ',')}; Mann-Whitney p = {pt(X3.iloc[0].p_MW, 1)}), "
          f"e a rarefação a 130 leituras mostra que a riqueza observada em 2025 e 2026 coincide quando a profundidade é a mesma ({pt(K['riqueza_rarefeita130_por_ano']['mean']['2025'], 0)} ± {pt(K['riqueza_rarefeita130_por_ano']['std']['2025'], 0)} vs "
          f"{pt(K['riqueza_rarefeita130_por_ano']['mean']['2026'], 0)} ± {pt(K['riqueza_rarefeita130_por_ano']['std']['2026'], 0)}), o que indica que a menor riqueza de 2026 é efeito da profundidade (Fig. 5, Tab. 3). "
          f"A composição separa os solos (NMDS, Fig. 6; PERMANOVA R² = {pt(pm['R2'])}, F = {pt(pm['F'])}), mas com 3 réplicas por grupo só existem 10 partições distintas dos rótulos, "
          f"pelo que o menor p possível é 0,1, o que é exatamente o valor obtido ({pt(pm['p'], 2)}), tal como no ANOSIM (R = {pt(K['anosim_solo_2025']['R'])}) e no PERMDISP (F = {pt(K['permdisp_solo_2025']['F'], 1)}; p = {pt(K['permdisp_solo_2025']['p'], 2)}). "
          "A distância média ao centroide é duas vezes maior no jardim (0,29) do que na floresta (0,14), por isso a PERMANOVA pode misturar localização e dispersão. "
          f"Com as {K['n_sem_pseudorep']} amostras independentes de 2025 e 2026 (uma biblioteca por amostra), a PERMANOVA do solo dá R² = {pt(pm_all['R2'])} e p = {pt(pm_all['p'], 3)}, "
          f"e o ano não tem efeito detetável (R² = {pt(pm_ano['R2'])}; p = {pt(pm_ano['p'], 2)})."),
    ("p", f"A dissimilaridade de Bray-Curtis não se associa à distância geográfica entre amostras de 2025 (Mantel, ρ de Spearman = {pt(K['mantel_2025']['r_spearman'])}; p = {pt(K['mantel_2025']['p'])}), "
          f"mas as amostras distam no máximo {pt(K['mantel_2025']['dist_max_m'], 0)} m, pelo que o teste só cobre uma escala muito local. "
          "A cobertura de Good, calculada sem o filtro de abundância, é de 0,95–0,98 em 2025 e de 0,77–0,92 nas quatro bibliotecas utilizáveis de 2026: "
          "as bibliotecas de 2025 estão bem amostradas ao nível do género e as de 2026 não."),
    ("table", "Diversidade alfa das bibliotecas com pelo menos 100 leituras classificadas (sem filtro de abundância).",
     ["Ano", "Biblioteca", "Solo", "Leit.", "Gén.", "Chao1", "Shan.", "Piel.", "Good"],
     [[int(r.Ano), r.Biblioteca.replace(" · ", " "), r.Solo, int(r.Leituras), int(r.Riqueza), pt(r.Chao1, 0), pt(r.Shannon), pt(r.Pielou), pt(r.Goods)] for r in XA.itertuples()],
     "Chao1: estimador com correção de viés. Good: cobertura de Good (1 − singletons/leituras).",
     [0.9, 1.5, 1.3, 1.1, 1.0, 1.0, 1.0, 1.0, 0.9], 5.6),
    ("fig", "results/python/figures/artigo/F7_rarefacao.png",
     "Curvas de rarefação (géneros observados). A linha vertical marca as 130 leituras usadas para igualar a profundidade."),
    ("fig", "results/python/figures/artigo/F4_nmds.png",
     f"NMDS (Bray-Curtis, géneros) das bibliotecas de solo. Círculos: 2025; triângulos: 2026. Tensão = {pt(STRESS)}."),
    ("p", f"A escolha da distância e do nível taxonómico altera o R² do solo entre {pt(X2.R2.min())} e {pt(X2.R2.max())} (Tab. 4), "
          f"com Bray-Curtis e Hellinger a darem valores mais altos do que Jaccard, e Aitchison a dar mais peso a géneros raros. "
          "Em quase todas as combinações o p fica no mínimo possível (≈ 0,1). "
          f"Nos géneros, {K['x7_n_testados']} testados, nenhum é diferencial após correção para múltiplos testes (menor q = {pt(K['x7_min_q'])}). "
          f"Os que mais contribuem para a diferença Bray-Curtis são {', '.join(list(K['simper_top5'])[:4])} (SIMPER); *Massilia* e *Sporosarcina* são mais abundantes no jardim e *Usitatibacter*, *Ferruginibacter* e *Terrimonas* na floresta. "
          "Estas tendências são hipóteses para uma amostra maior."),
    ("table", "Separação Floresta/Jardim em 2025 (PERMANOVA, R²) por nível taxonómico e distância.",
     ["Nível", "Bray", "Jaccard", "Hellinger", "Aitchison"],
     [[lv] + [pt(X2[(X2.Nivel == lv) & (X2.Metrica == m)].R2.iloc[0]) for m in ("bray", "jaccard", "hellinger", "aitchison")] for lv in ("Filo", "Classe", "Ordem", "Familia", "Genero")],
     "Seis bibliotecas (3 floresta, 3 jardim). O menor p possível é 0,1.",
     [1.5, 1.2, 1.2, 1.4, 1.4], 6.2),
    ("h2", "O filo dominante é robusto, o sentido da diversidade não"),
    ("p", f"O filo dominante mantém-se em {ROB_FILO[0]} dos {ROB_FILO[1]} cenários e a separação Floresta/Jardim em {ROB_SEP[0]} (Tab. 5); as exceções são a janela de 1000–1500 pb e a distância de Jaccard ao nível da classe. "
          f"O Shannon médio só é maior na floresta, como com os parâmetros da aula, em {ROB_SHAN[0]} cenários: a diferença de partida é quase nula e o sinal muda com o nível taxonómico, o filtro e a identidade. "
          "Os cenários partilham as mesmas leituras, por isso não são testes independentes."),
    ("table", "Cenários em que cada conclusão se mantém (solo, 2025).",
     ["Escolha alterada", "Separação", "Shannon", "Filo"],
     [[f.capitalize()] + ["{}/{}".format(*rob(c, f)) for c in ("Floresta/Jardim", "Shannon", "Filo dominante")]
      for f in ("distância", "nível taxonómico", "filtro de abundância", "identidade e cobertura", "janela de comprimento", "definição de identidade")],
     "Referência: parâmetros da aula. Separação: p exato = 0,1; Shannon: mesmo sinal da diferença entre solos.",
     [2.8, 1.3, 1.3, 1.1], 6.2),
    ("h2", "Composição e comunidade simulada"),
    ("p", "Pseudomonadota, Bacillota e Bacteroidota dominam todas as amostras (Fig. 7). Em 2026, as duas bibliotecas da amostra SJ4 (10 e 20 ng) têm 34 % e 32 % de Bacillota, mais do dobro do máximo de 2025 (17 %, SJ1). "
          f"Na comunidade simulada, três géneros de Yersiniaceae (*Rahnella*, *Ewingella* e *Rouxiella*) somam {pt(K['mock']['top3_pct'], 1)} % das leituras classificadas e {K['mock']['n_generos']} géneros "
          f"são detetados no total, três deles com menos de 0,1 %, o que indica o nível de ruído de classificação ou de contaminação cruzada. "
          f"A réplica técnica SJ4 (10 vs 20 ng) tem Bray-Curtis de {pt(K['replica_tecnica_SJ4_bray'])}, abaixo da média da distância entre solos distintos em 2025 ({pt(K['bray_medio_entre_solos_2025'])}; intervalo {pt(K['bray_min_max_entre_solos_2025'][0])}–{pt(K['bray_min_max_entre_solos_2025'][1])}) "
          f"e da distância da mesma biblioteca de 20 ng aos outros solos de 2026 ({pt(K['bray_SJ4_20ng_vs_outros_solos_2026'][0])} e {pt(K['bray_SJ4_20ng_vs_outros_solos_2026'][1])})."),
    ("fig", "results/python/figures/artigo/F5_filos.png",
     "Composição por filo (abundância relativa entre géneros classificados)."),

    ("h1", "Discussão"),
    ("h2", "O que é robusto e o que depende de escolhas"),
    ("p", "A separação geral entre solos de floresta e de jardim resiste à mudança de distância, de nível taxonómico, de filtro de abundância e de limiar de identidade (R² entre cerca de 0,3 e 0,6, exceto com a janela truncada de 1000–1500 pb). "
          "Já a riqueza absoluta, a fração classificada e a lista de géneros dependem do limiar de identidade e da profundidade. "
          f"O sentido da diferença de Shannon entre solos também não é estável ({ROB_SHAN[0]} de {ROB_SHAN[1]} cenários), pelo que não o tratamos como resultado. "
          "Por isso a riqueza deve ser comparada com rarefação e nunca entre bibliotecas de profundidades muito diferentes, como 2025 e 2026."),
    ("h2", "Limites do desenho experimental"),
    ("p", "Com três réplicas por grupo, a PERMANOVA não pode dar p < 0,1 em 2025. Isto é uma propriedade do desenho, não da análise. "
          "Juntar os dois anos aumenta o poder (p ≈ 0,03 com nove amostras independentes), mas só é legítimo se o efeito do ano for pequeno e se se evitar a pseudo-replicação, "
          "o que obriga a escolher uma biblioteca por amostra. As cinco amostras de 2026 geraram dez bibliotecas (duas quantidades de DNA por amostra), mas só "
          "três amostras (SJ4, SF4 e SJ5) têm dados utilizáveis. O desbalanceamento entre bibliotecas, que é de mais de duas ordens de grandeza, pesa mais do que qualquer escolha de distância."),
    ("h2", "Classificação e referência"),
    ("p", "A maioria das leituras de solo não passa o limiar de 95 % de identidade. A comunidade simulada permite separar duas explicações: as suas leituras têm identidade modal de cerca de 98 %, "
          "o que dá o teto técnico do alinhamento da nanopore com este método, enquanto as do solo têm modas de 91–93 % e uma segunda de 97 % (Fig. 8). "
          "Isto sugere que muitos géneros do solo divergem das sequências da base e que o erro de sequenciação, por si só, não explica a fraca classificação. "
          f"Uma definição de identidade que conte os indels (estrita) baixa a fração classificada a 95 % de {pt(b95.pct_classificadas, 0)} % para {pt(b95_estrita.pct_classificadas, 0)} %: "
          "o limiar de 95 % do wf-16s refere-se a correspondências sobre correspondências mais substituições, e não à identidade tipo BLAST. "
          "A cobertura da referência quase não importa, porque quase todas as leituras alinham em mais de 95 % da referência (Fig. 8)."),
    ("fig", "results/python/figures/artigo/F6_identidade.png",
     "Identidade (em cima) e cobertura da referência (em baixo) da melhor correspondência. A linha tracejada marca os limiares do guião."),
    ("h2", "Limitações"),
    ("p", "A nossa reclassificação com o minimap2 reproduz a tabela do EPI2ME com diferenças de 0,1–0,5 % nas leituras classificadas por biblioteca, mas usa só o alinhamento primário, o que pode favorecer géneros com muitas cópias na base. "
          "Não temos o protocolo laboratorial completo (primers, extração, reagrupamento de barcodes), por isso as hipóteses sobre a falha das bibliotecas de 2026 ficam por testar. "
          "As amostras de 2025 e de 2026 têm o mesmo código para solos distintos (SJ4), e foram tratadas como amostras diferentes."),

    ("h1", "Conclusões"),
    ("p", "O upstream (tabela de contagens idêntica nas 21 bibliotecas) e a análise a jusante do guião são reproduzíveis na linha de comandos, em Python e R. Há dois pontos críticos: uma janela de comprimento que, com 1000–1500 pb, descarta mais de 89 % das leituras de 2025, "
          "e um limiar de identidade que deixa sem classificar cerca de dois terços das leituras de solo. A separação floresta/jardim é consistente, mas não pode ser confirmada com três réplicas por grupo, "
          "e os dados de 2026 só têm três amostras utilizáveis. A solução mais eficaz é laboratorial (mais réplicas, agrupamento equimolar dos barcodes), não estatística."),

    ("h1", "Agradecimentos"),
    ("p", "À equipa docente de Sequenciação de Genomas e Metagenomas, pelos dados, pelos metadados e pelo guião de R, e ao CIIMAR pela quantificação do DNA."),

    ("h1", "Disponibilidade do código"),
    ("p", "Todo o código (workflow, *Makefile*, receita do contentor, scripts de Python e R, parâmetros e tabelas) está no repositório *eDna_SGM*, e as tabelas completas em *results/python/tables/*."),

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
]
