"""Gera notebooks/comparacao.ipynb (sem dependências além da biblioteca padrão). O notebook lê só tabelas já calculadas
(results/python/tables, results/variantes/...), por isso corre do princípio ao fim em poucos minutos. Nenhum número está escrito à mão:
as respostas são frases com f-strings sobre as tabelas. Executa-se e exporta-se para HTML com python/16_notebook_executar.sh (ou make notebook)."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
cells = []


def md(*linhas):
    cells.append(dict(cell_type="markdown", metadata={}, source="\n".join(linhas).strip("\n").splitlines(True)))


def code(src):
    cells.append(dict(cell_type="code", metadata={}, execution_count=None, outputs=[], source=src.strip("\n").splitlines(True)))


# ------------------------------------------------------------------------------------------------------------------ 0
md("# Solos do Jardim Botânico do Porto por 16S nanopore: efeito dos parâmetros de análise",
   "",
   "Este caderno lê as tabelas que o `make` calcula. Não faz cálculos pesados e não tem números escritos à mão.",
   "Cada secção tem uma pergunta, uma figura ou tabela e uma resposta em frase.")
code('''
import json, warnings
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib.pyplot as plt, seaborn as sns
warnings.filterwarnings("ignore")
sns.set_theme(style="ticks", context="notebook")
plt.rcParams.update({"figure.dpi": 110, "axes.spines.top": False, "axes.spines.right": False})
ROOT = next(p for p in [Path.cwd(), *Path.cwd().parents] if (p / "Makefile").exists())
T = ROOT / "results" / "python" / "tables"
TV = ROOT / "results" / "variantes" / "aparada_1300_1600"
pd.set_option("display.max_columns", 40, "display.width", 200)
pt = lambda x, nd=2: f"{x:.{nd}f}".replace(".", ",")          # número com vírgula decimal
COR = {"Floresta": "#2b7a4b", "Jardim": "#c2791c", "Black leached": "#4c4c4c", "Permafrost meadow black": "#8c564b", "Gray": "#9aa5b1"}
K = json.load(open(T / "chave.json"))
P1 = pd.read_csv(T / "P1_parametros.tsv", sep="\\t")
V0 = pd.read_csv(T / "V0_amostras.tsv", sep="\\t")
V1 = pd.read_csv(T / "V1_subamostragem.tsv", sep="\\t")
V2 = pd.read_csv(T / "V2_resumo.tsv", sep="\\t")
V3 = pd.read_csv(T / "V3_bibliotecas.tsv", sep="\\t")
V4 = pd.read_csv(T / "V4_filos.tsv", sep="\\t", index_col=0)
V5 = pd.read_csv(T / "V5_completo.tsv", sep="\\t")
V6 = pd.read_csv(T / "V6_identidade.tsv", sep="\\t", index_col=0)
V8 = pd.read_csv(T / "V8_nmds_ves.tsv", sep="\\t")
V8s = json.load(open(T / "V8_nmds_ves.json"))["stress"]
ref = P1.iloc[0]
''')

# ------------------------------------------------------------------------------------------------------------------ 1
md("## 1. Pergunta e dados",
   "",
   "**Pergunta.** Os solos de floresta e de jardim do Jardim Botânico do Porto têm comunidades diferentes, e essa conclusão depende dos parâmetros do upstream?")
code('''
dep = pd.read_csv(T / "profundidade.tsv", sep="\\t")
solo = dep[dep.Solo.isin(["Floresta", "Jardim"]) & dep.Total.notna()]
s25, s26 = solo[solo.Ano == 2025], solo[solo.Ano == 2026]
grp = lambda d: ", ".join(f"{k} ({n})" for k, n in d.Solo.value_counts().sort_index().items())
ndna = pd.DataFrame({
    "Conjunto": ["Nosso (2025)", "Nosso (2026)", "Veselovsky et al. (2025)"],
    "Bibliotecas de solo": [len(s25), len(s26), len(V0)],
    "Grupos": [grp(s25), grp(s26), ", ".join(f"{s} ({n})" for s, n in V0.solo.value_counts().items())],
})
display(ndna)
print(f"Em 2025 temos {len(s25)} bibliotecas de solo com leituras e {len(s26)} em 2026; as de 2026 têm entre {int(s26.Total.min())} e {int(s26.Total.max())} leituras. "
      f"Os dados públicos de Veselovsky et al. têm {len(V0)} bibliotecas de {V0.solo.nunique()} solos de Ob, na Rússia, e servem de comparação.")
''')

# ------------------------------------------------------------------------------------------------------------------ 2
md("## 2. A nossa análise",
   "",
   "**Pergunta.** Com os parâmetros de referência, o que mostram os solos de 2025 e 2026?",
   "",
   "Parâmetros de referência: leituras brutas, 800–2000 pb, identidade 95 %, cobertura 90 %, género, pelo menos 2 leituras, minimap2 e base NCBI do wf-16s.")
code('''
al = pd.read_csv(T / "alfa.tsv", sep="\\t", index_col=0)
fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
d = dep[dep.Total.notna()].sort_values(["Ano", "Barcode"])
y = np.arange(len(d))
ax[0].barh(y, d.Total, color="#c8c8c8", label="Total"); ax[0].barh(y, d.Retidas, color="#2b7a4b", label="Retidas (género, >= 2)")
ax[0].set_yticks(y); ax[0].set_yticklabels(d.Barcode.str.replace("barcode", "bc"), fontsize=6); ax[0].set_xscale("symlog"); ax[0].set_xlabel("Leituras"); ax[0].legend(fontsize=7, frameon=False)
for s, g in al.groupby("Solo"):
    ax[1].scatter(g.Riqueza, g.Shannon, color=COR[s], label=s, s=40, marker="o")
ax[1].set_xlabel("Riqueza (géneros)"); ax[1].set_ylabel("Shannon"); ax[1].legend(frameon=False)
nm = pd.read_csv(T / "nmds_vegan.tsv", sep="\\t", index_col=0)
for s, g in nm.groupby("Solo"):
    ax[2].scatter(g.NMDS1, g.NMDS2, color=COR[s], s=45, marker="o", label=s)
for _, r in nm.iterrows():
    ax[2].annotate(str(r.Biblioteca).replace(" · ", " "), (r.NMDS1, r.NMDS2), fontsize=6, xytext=(3, 3), textcoords="offset points")
stress = json.load(open(T / "nmds_vegan.json"))["stress"]
ax[2].set_title(f"NMDS (Bray-Curtis), tensão {pt(stress, 3)}", fontsize=9); ax[2].set_xlabel("NMDS1"); ax[2].set_ylabel("NMDS2")
plt.tight_layout(); plt.show()
''')
code('''
pm, an, pdp = K["permanova_solo_2025_bray_genero"], K["anosim_solo_2025"], K["permdisp_solo_2025"]
tab = pd.DataFrame([
    ["PERMANOVA, 2025 (3 contra 3)", pm["R2"], pm["p"]],
    ["ANOSIM, 2025", an["R"], an["p"]],
    ["PERMDISP, 2025 (F)", pdp["F"], pdp["p"]],
    ["PERMANOVA solo, uma biblioteca por amostra (n = %d)" % K["n_sem_pseudorep"], K["permanova_solo_sem_pseudorep"]["R2"], K["permanova_solo_sem_pseudorep"]["p"]],
    ["Mantel (geografia x Bray)", K["mantel_2025"]["r_spearman"], K["mantel_2025"]["p"]],
], columns=["Teste", "Estatística (R2, R, F ou r)", "p"])
display(tab.round(4))
print(f"Floresta e Jardim separam-se em 2025 (R2 = {pt(pm['R2'])}), mas com 3 contra 3 o menor p possível é 0,1 e foi esse o valor obtido (p = {pt(pm['p'], 2)}). "
      f"Com {K['n_sem_pseudorep']} amostras independentes de 2025 e 2026, p = {pt(K['permanova_solo_sem_pseudorep']['p'], 3)}.")
''')
code('''
comp = pd.read_csv(T / "composicao_filo.tsv", sep="\\t", index_col=0)
meta = pd.read_csv(T / "metadados.tsv", sep="\\t").set_index("Barcode") if (T / "metadados.tsv").exists() else None
fl = comp.drop(index="Outros", errors="ignore")
dom = fl.mean(axis=1).idxmax()
print(f"O filo dominante é {dom}, com {pt(fl.loc[dom].mean(), 1)} % em média das bibliotecas com leituras retidas.")
x7 = pd.read_csv(T / "X7_taxa_diferenciais.tsv", sep="\\t")
print(f"Entre {K['x7_n_testados']} géneros testados, nenhum é diferencial depois da correção para múltiplos testes (menor q = {pt(K['x7_min_q'])}).")
''')

# ------------------------------------------------------------------------------------------------------------------ 3
md("## 3. Efeito dos parâmetros do upstream",
   "",
   "**Pergunta.** Que parâmetros mudam o resultado, quando se muda um de cada vez?",
   "",
   "Seis bibliotecas de solo de 2025. O denominador é o número de leituras brutas.")
code('''
d = P1[P1.grupo == "identidade x cobertura"]
fig, ax = plt.subplots(1, 4, figsize=(15, 3.4))
for cov, c in ((50, "#9ecae1"), (70, "#4292c6"), (90, "#08519c")):
    m = d[d.cobertura == cov]
    ax[0].plot(m.identidade, m.pct_classificadas, "o-", color=c, label=f"cobertura {cov} %")
    ax[1].plot(m.identidade, m.riqueza_media, "o-", color=c)
    ax[2].plot(m.identidade, m.R2, "o-", color=c)
    ax[3].plot(m.identidade, m.pct_Pseudomonadota, "o-", color=c)
for a, t in zip(ax, ["% classificadas", "Riqueza média (géneros)", "R2 do solo (PERMANOVA)", "% Pseudomonadota"]):
    a.set_xlabel("Identidade mínima (%)"); a.set_ylabel(t); a.axvline(95, color="k", ls=":", lw=.8)
ax[0].legend(fontsize=7, frameon=False); plt.tight_layout(); plt.show()
''')
code('''
cols = ["grupo", "opcao", "pct_janela", "pct_classificadas", "riqueza_media", "shannon_medio", "R2", "omega2", "p_exato", "filo_dominante", "pct_Pseudomonadota", "pct_Acidobacteriota"]
display(P1[~P1.grupo.isin(["identidade x cobertura", "definição de identidade"])][cols].round(3).reset_index(drop=True))
''')
code('''
sep = P1.dropna(subset=["R2"])
n_sep = int(sep.melhor_particao.astype(bool).sum())
idn = P1[P1.grupo == "identidade x cobertura"]
a80 = P1[P1.opcao == "identidade 80 %, cobertura 90 %"].iloc[0]
silva = P1[P1.base == "silva"].iloc[0]; emu = P1[P1.classificador == "emu"].iloc[0]
apar = P1[P1.grupo.str.startswith("janela")]
print(f"A divisão Floresta/Jardim é a melhor das 10 partições em {n_sep} dos {len(sep)} testes com estatística. "
      f"Variar a janela de comprimento e aparar as leituras mudam pouco (R2 entre {pt(apar.R2.min(), 3)} e {pt(apar.R2.max(), 3)}). "
      f"A identidade mínima muda muito a fração classificada ({pt(idn.pct_classificadas.min(), 0)}–{pt(idn.pct_classificadas.max(), 0)} %) e o peso dos filos: "
      f"Pseudomonadota vale {pt(ref.pct_Pseudomonadota, 0)} % na referência, {pt(a80.pct_Pseudomonadota, 0)} % com identidade 80 %, {pt(silva.pct_Pseudomonadota, 0)} % com a SILVA e {pt(emu.pct_Pseudomonadota, 0)} % com o Emu. "
      f"O Acidobacteriota passa de {pt(ref.pct_Acidobacteriota, 1)} % para {pt(silva.pct_Acidobacteriota, 1)} % (SILVA) e {pt(emu.pct_Acidobacteriota, 1)} % (Emu).")
''')
md("### Leituras aparadas e janela de 1300–1600 pb: o que muda no downstream completo?")
code('''
cc = pd.read_csv(TV / "comparacao_conclusoes.tsv", sep="\\t")
display(cc)
print(f"{int(cc.muda.sum())} de {len(cc)} conclusões mudam quando o downstream corre sobre as leituras aparadas e a janela de 1300–1600 pb.")
''')

# ------------------------------------------------------------------------------------------------------------------ 4
md("## 4. Veselovsky 2025 analisado sozinho",
   "",
   "**Pergunta.** Nos dados públicos de Veselovsky et al. (2025), com os mesmos parâmetros, os três solos separam-se?",
   "",
   "Reprocessámos as leituras públicas (BioProject PRJNA1190309), subamostradas a 6 500 leituras brutas por biblioteca. Os dados são deles e não os juntamos com os nossos.")
code('''
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for s, g in V8.groupby("solo"):
    ax[0].scatter(g.NMDS1, g.NMDS2, color=COR[s], s=35, label=s)
ax[0].set_title(f"NMDS (Bray-Curtis), tensão {pt(V8s, 3)}", fontsize=9); ax[0].legend(frameon=False, fontsize=7); ax[0].set_xlabel("NMDS1"); ax[0].set_ylabel("NMDS2")
v = V4[[c for c in V4.columns if c.startswith("Veselovsky")]]
top = v.head(8)
bot = (top.T).copy(); bot["Outros"] = 100 - bot.sum(axis=1)
bot.index = [i.replace("Veselovsky: ", "") for i in bot.index]
bot.plot(kind="barh", stacked=True, ax=ax[1], colormap="tab20", width=.8); ax[1].set_xlabel("Abundância relativa (%)"); ax[1].legend(fontsize=6, frameon=False, bbox_to_anchor=(1, 1))
plt.tight_layout(); plt.show()
display(V5.round(4))
''')
code('''
ps = V5[V5.analise.str.startswith("PERMANOVA solo, 48")].iloc[0]; pu = V5[V5.analise.str.contains("uma biblioteca por unidade")].iloc[0]
print(f"Nas 48 bibliotecas de Veselovsky, o solo explica R2 = {pt(ps.R2)} da composição (p = {pt(ps.p, 4)}); com uma biblioteca por parcela independente (n = {int(pu.n)}), R2 = {pt(pu.R2)} (p = {pt(pu.p, 4)}). "
      "As 48 bibliotecas têm pseudo-replicação (a mesma parcela a duas profundidades), por isso o segundo valor é o que conta.")
''')

# ------------------------------------------------------------------------------------------------------------------ 5
md("## 5. Comparação",
   "",
   "**Pergunta.** A nossa separação entre solos (3 contra 3) é maior ou menor do que a que se obtém ao sortear 3 contra 3 amostras independentes de Veselovsky?")
code('''
d = V2[(V2.tipo == "entre solos") & (V2.n == 3) & (V2.modo == "todas as profundidades")]
sub = V1[(V1.tipo == "entre solos") & (V1.n == 3) & (V1.modo == "todas as profundidades")]
nossa = V2.dropna(subset=["nossa_R2"]).iloc[0]
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
for comp, g in sub.groupby("comparacao"):
    sns.kdeplot(g.R2, ax=ax[0], label=comp, bw_adjust=.8)
ax[0].axvline(nossa.nossa_R2, color="k", ls="--", label="a nossa (Floresta/Jardim)"); ax[0].set_xlabel("R2 em sorteios 3 contra 3"); ax[0].legend(fontsize=6, frameon=False)
for comp, g in sub.groupby("comparacao"):
    sns.kdeplot(g.omega2, ax=ax[1], bw_adjust=.8)
ax[1].axvline(nossa.nossa_omega2, color="k", ls="--"); ax[1].set_xlabel("ómega-quadrado em sorteios 3 contra 3")
plt.tight_layout(); plt.show()
display(d[["comparacao", "sorteios", "pct_melhor_particao", "pct_esperado_ao_acaso", "R2_mediana", "omega2_mediana", "pct_sorteios_R2_ge_nossa"]].round(2))
''')
code('''
acertos = d.pct_melhor_particao.mean(); ctrl = V2[(V2.tipo == "dentro do solo") & (V2.n == 3) & (V2.modo == "todas as profundidades")].pct_melhor_particao.mean()
print(f"Nos sorteios 3 contra 3 entre solos de Veselovsky, a divisão verdadeira é a melhor das 10 partições em {pt(acertos, 0)} % dos sorteios, "
      f"contra {pt(ctrl, 0)} % em divisões arbitrárias dentro do mesmo solo (o acaso dá 10 %). "
      f"O R2 mediano é {pt(d.R2_mediana.mean())}, contra {pt(nossa.nossa_R2)} na nossa separação; {pt(d.pct_sorteios_R2_ge_nossa.mean(), 0)} % dos sorteios têm R2 igual ou maior do que o nosso.")
''')
code('''
n_ = V2[(V2.tipo == "entre solos") & (V2.modo == "todas as profundidades")].groupby("n").agg(acertos=("pct_melhor_particao", "mean"), R2=("R2_mediana", "mean"), omega2=("omega2_mediana", "mean"))
c_ = V2[(V2.tipo == "dentro do solo") & (V2.modo == "todas as profundidades")].groupby("n").agg(controlo=("pct_melhor_particao", "mean"), esperado=("pct_esperado_ao_acaso", "mean"))
display(n_.join(c_).round(2))
print(f"Com n = 3 a 6 réplicas por grupo, a divisão verdadeira é a melhor partição em {pt(n_.acertos.min(), 1)}–{pt(n_.acertos.max(), 1)} % dos sorteios entre solos; no controlo, em {pt(c_.controlo.min(), 1)}–{pt(c_.controlo.max(), 1)} % (esperado ao acaso: {pt(c_.esperado.min(), 1)}–{pt(c_.esperado.max(), 1)} %).")
''')
md("### Classificação, identidade e filos, lado a lado")
code('''
res = V3.groupby("conjunto")[["leituras", "pct_janela", "pct_classificadas", "ident_mediana", "pct_alinhadas_ident_ge95", "riqueza", "shannon"]].mean()
display(res.round(2))
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
for c in V6.columns:
    ax[0].step(V6.index, V6[c], where="post", label=c)
ax[0].axvline(95, color="k", ls=":"); ax[0].set_xlabel("Identidade da melhor correspondência (%)"); ax[0].set_ylabel("Fração de leituras"); ax[0].legend(frameon=False, fontsize=8)
top = V4.head(8); o = (100 - top.sum()).rename("Outros"); top = pd.concat([top, o.to_frame().T])
top.T.plot(kind="barh", stacked=True, ax=ax[1], colormap="tab20", width=.8); ax[1].set_xlabel("Abundância relativa (%)"); ax[1].legend(fontsize=6, frameon=False, bbox_to_anchor=(1, 1))
plt.tight_layout(); plt.show()
v, n = res.loc["Veselovsky 2025"], res.loc["nosso 2025"]
print(f"Com os mesmos parâmetros, classificamos {pt(n.pct_classificadas, 0)} % das leituras das nossas bibliotecas e {pt(v.pct_classificadas, 0)} % das de Veselovsky; "
      f"a identidade mediana da melhor correspondência é {pt(n.ident_mediana, 1)} % nas nossas e {pt(v.ident_mediana, 1)} % nas deles.")
''')

# ------------------------------------------------------------------------------------------------------------------ 6
md("## 6. O que concluímos e o que não podemos concluir")
code('''
lin = []
lin.append(f"**Concluímos.** A separação Floresta/Jardim em 2025 é a melhor das 10 partições possíveis em {n_sep} de {len(sep)} testes de parâmetros, e não muda com a aparagem das leituras nem com a janela de 1300–1600 pb.")
lin.append(f"**Concluímos.** Os parâmetros que mais mudam o perfil são o limiar de identidade, a base de dados e o classificador. A percentagem de Pseudomonadota vai de {pt(P1.pct_Pseudomonadota.min(), 0)} % a {pt(P1.pct_Pseudomonadota.max(), 0)} %.")
lin.append(f"**Concluímos.** Em Veselovsky, a separação entre solos em sorteios 3 contra 3 é recuperada em {pt(acertos, 0)} % dos sorteios, contra {pt(ctrl, 0)} % no controlo dentro do solo.")
lin.append(f"**Não podemos concluir** que o p da nossa PERMANOVA seja significativo: com 3 contra 3 o p mínimo é 0,1 e obtivemos p = {pt(pm['p'], 2)}.")
lin.append("**Não podemos concluir** a composição verdadeira dos solos: a fração classificada, o filo dominante e a riqueza dependem do limiar de identidade, da base e do classificador, e não temos uma referência independente para escolher entre eles.")
pobres = int((s26.Retidas < 100).sum())
lin.append(f"**Não podemos concluir** nada firme sobre as bibliotecas de 2026: {pobres} das {len(s26)} têm menos de 100 leituras retidas.")
lin.append("**Não juntámos** os nossos dados com os de Veselovsky: os solos, as regiões e os protocolos são outros.")
from IPython.display import Markdown
Markdown("\\n\\n".join("- " + l for l in lin))
''')

nb = dict(cells=cells, metadata=dict(kernelspec=dict(display_name="Python 3", language="python", name="python3"), language_info=dict(name="python")),
          nbformat=4, nbformat_minor=5)
# identificadores das células (nbformat 4.5)
for i, c in enumerate(cells):
    c["id"] = f"c{i:02d}"
out = ROOT / "notebooks" / "comparacao.ipynb"
out.parent.mkdir(exist_ok=True)
json.dump(nb, open(out, "w"), ensure_ascii=False, indent=1)
print("escrito", out, len(cells), "células")
