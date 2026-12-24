"""Figuras do artigo sobre o efeito dos parâmetros (P1) e a comparação com Veselovsky et al. 2025 (V1-V6).
Saída em results/python/figures/artigo/ (F8_parametros.png, F9_sorteios.png, F10_comparacao.png)."""
import sys
from math import comb
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).parent))
import edna as E

sns.set_theme(style="ticks", context="paper", font_scale=0.85)
W = 3.3
OUT = E.FIG / "artigo"; OUT.mkdir(exist_ok=True)
T = E.TAB
P1 = pd.read_csv(T / "P1_parametros.tsv", sep="\t")
V1 = pd.read_csv(T / "V1_subamostragem.tsv", sep="\t")
V2 = pd.read_csv(T / "V2_resumo.tsv", sep="\t")
V4 = pd.read_csv(T / "V4_filos.tsv", sep="\t", index_col=0)
V6 = pd.read_csv(T / "V6_identidade.tsv", sep="\t", index_col=0)
COR = {"Black leached": "#4c4c4c", "Permafrost meadow black": "#8c564b", "Gray": "#9aa5b1"}

# F8: o que muda quando se muda um parâmetro de cada vez
idn = P1[(P1.grupo == "identidade x cobertura") & (P1.cobertura == 90)]
fig, ax = plt.subplots(3, 1, figsize=(W, 5.6), sharex=False)
ax[0].plot(idn.identidade, idn.pct_classificadas, "o-", ms=3, lw=1, color="#08519c", label="% classificadas")
ax[0].plot(idn.identidade, idn.pct_Pseudomonadota, "s-", ms=3, lw=1, color="#d94801", label="% Pseudomonadota")
ax[0].plot(idn.identidade, idn.pct_Acidobacteriota, "^-", ms=3, lw=1, color="#6a51a3", label="% Acidobacteriota")
ax[0].axvline(95, color="k", ls=":", lw=.7); ax[0].set_xlabel("Identidade mínima (%), cobertura 90 %"); ax[0].set_ylabel("%"); ax[0].legend(frameon=False, fontsize=5.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.18))
sel = P1[P1.opcao.isin(["referência", "aparadas 1300-1600, Q >= 10", "1300-1600", "SILVA 138.2 SSU NR99", "Emu 3.6.2, base NCBI, >= 2 leituras estimadas"])].copy()
nomes = {"referência": "Referência", "aparadas 1300-1600, Q >= 10": "Aparadas\nQ ≥ 10", "1300-1600": "Brutas\n1300–1600", "SILVA 138.2 SSU NR99": "SILVA 138.2", "Emu 3.6.2, base NCBI, >= 2 leituras estimadas": "Emu 3.6.2"}
sel["n"] = sel.opcao.map(nomes); sel = sel.set_index("n").loc[[nomes[k] for k in nomes if nomes[k] in set(sel.opcao.map(nomes))]]
x = np.arange(len(sel)); w = .27
ax[1].bar(x - w, sel.pct_Pseudomonadota, w, color="#d94801", label="Pseudomonadota"); ax[1].bar(x, sel.pct_Acidobacteriota, w, color="#6a51a3", label="Acidobacteriota")
ax[1].bar(x + w, sel.pct_classificadas, w, color="#08519c", label="classificadas")
ax[1].set_xticks(x); ax[1].set_xticklabels(sel.index, fontsize=5.5); ax[1].set_ylabel("%"); ax[1].legend(frameon=False, fontsize=6, ncol=3, loc="upper center", bbox_to_anchor=(.5, 1.18))
ex = P1.dropna(subset=["R2"]).copy()
ex = ex[ex.grupo != "referência"]
ord_ = ["janela, leituras brutas", "janela, leituras aparadas", "identidade x cobertura", "definição de identidade", "filtro de abundância", "base de dados", "classificador"]
nome_g = {"janela, leituras brutas": "janela\n(brutas)", "janela, leituras aparadas": "janela\n(aparadas)", "identidade x cobertura": "ident./\ncobert.", "definição de identidade": "com\nindels",
          "filtro de abundância": "filtro", "base de dados": "base", "classificador": "classif."}
for i, g in enumerate(ord_):
    d = ex[ex.grupo == g]
    ax[2].scatter([i] * len(d), d.R2, s=10, color="#4292c6", alpha=.7, edgecolor="none")
ax[2].axhline(P1.iloc[0].R2, color="k", ls=":", lw=.8); ax[2].set_xticks(range(len(ord_))); ax[2].set_xticklabels([nome_g[g] for g in ord_], fontsize=5.2)
ax[2].set_ylabel("R² do solo (PERMANOVA)")
sns.despine(); plt.tight_layout(); plt.savefig(OUT / "F8_parametros.png", dpi=300); plt.close()

# F9: sorteios 3 contra 3 em Veselovsky face à nossa separação
d3 = V1[(V1.tipo == "entre solos") & (V1.n == 3) & (V1.modo == "todas as profundidades")]
nossa = V2.dropna(subset=["nossa_R2"]).iloc[0]
fig, ax = plt.subplots(2, 1, figsize=(W, 4.6))
for comp, g in d3.groupby("comparacao"):
    ax[0].hist(g.R2, bins=np.linspace(0, 1, 41), histtype="step", lw=1.2, density=True, label=comp.replace(" meadow black", " meadow").replace("Black leached", "Black l."))
ax[0].axvline(nossa.nossa_R2, color="k", ls="--", lw=1, label="2025 (Floresta/Jardim)")
ax[0].set_xlabel("R² em sorteios de 3 contra 3"); ax[0].set_ylabel("Densidade"); ax[0].legend(frameon=False, fontsize=5.2, ncol=2, loc="upper center", bbox_to_anchor=(0.5, 1.24))
e = V2[(V2.tipo == "entre solos") & (V2.modo == "todas as profundidades")].groupby("n").pct_melhor_particao.mean()
c = V2[(V2.tipo == "dentro do solo") & (V2.modo == "todas as profundidades")].groupby("n").pct_melhor_particao.mean()
acaso = pd.Series({n: 100 * 2 / comb(2 * n, n) for n in sorted(V2.n.unique())})
ax[1].plot(e.index, e.values, "o-", ms=4, color="#08519c", label="entre solos")
ax[1].plot(c.index, c.values, "s-", ms=4, color="#d94801", label="dentro do solo (controlo)")
ax[1].plot(acaso.index, acaso.values, "k:", label="esperado ao acaso")
ax[1].set_xlabel("Amostras independentes por grupo"); ax[1].set_ylabel("% de sorteios em que a divisão\nverdadeira é a melhor partição"); ax[1].set_xticks(sorted(V2.n.unique())); ax[1].legend(frameon=False, fontsize=6)
sns.despine(); plt.tight_layout(); plt.savefig(OUT / "F9_sorteios.png", dpi=300); plt.close()

# F10: identidade e filos, 2025 contra Veselovsky
fig, ax = plt.subplots(2, 1, figsize=(W, 4.6))
for c_, cor in zip(V6.columns, ("#c2791c", "#2b7a4b")):
    ax[0].step(V6.index, V6[c_], where="post", color=cor, lw=1.2, label=c_)
ax[0].axvline(95, color="k", ls=":", lw=.8); ax[0].set_xlabel("Identidade da melhor correspondência (%)"); ax[0].set_ylabel("Fração de leituras"); ax[0].legend(frameon=False, fontsize=6)
top = V4.head(7); top = pd.concat([top, (100 - top.sum()).rename("Outros").to_frame().T])
top.T.rename(index=lambda s: s.replace("Veselovsky: ", "V: ").replace("JBP: ", "JBP: ").replace(" meadow black", " meadow")).plot(kind="barh", stacked=True, ax=ax[1], colormap="tab20", width=.8)
ax[1].set_xlabel("Abundância relativa (%)"); ax[1].legend(frameon=False, fontsize=5, bbox_to_anchor=(1, 1), loc="upper left"); ax[1].tick_params(axis="y", labelsize=6)
sns.despine(); plt.tight_layout(); plt.savefig(OUT / "F10_comparacao.png", dpi=300); plt.close()
print("figuras:", sorted(p.name for p in OUT.glob("F*.png")))
