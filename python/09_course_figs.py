"""Figuras e tabelas complementares: diversidade alfa, super-reino, NMDS com os pares
10/20 ng ligados, alfa 10 vs 20 ng e cobertura por ano. O NMDS vem do vegan (analysis/stats.R)."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

sys.path.insert(0, str(Path(__file__).parent))
import edna as E

sns.set_theme(style="ticks", context="paper")
meta = E.load_metadata().set_index("Barcode")
raw = E.load_counts()
filt = E.filter_counts(raw)
c = filt[E.bibliotecas_uteis(raw, meta)]
info = meta.loc[c.columns]
ordem = info.sort_values(["Ano", "Solo"]).index
rotulo = [f"{info.loc[b, 'Ano']} {info.loc[b, 'Biblioteca']}" for b in ordem]


def guardar(nome):
    sns.despine()
    plt.tight_layout()
    plt.savefig(E.FIG / nome, dpi=200)
    plt.close()


# cobertura por ano
todos = meta[meta.Solo.isin(["Floresta", "Jardim"]) & meta.index.isin(raw.columns)]
ret = filt.sum().reindex(todos.index).fillna(0)
cob = todos.assign(com=ret > 0, uteis=ret >= E.MIN_RETIDAS).groupby("Ano").agg(Bibliotecas=("com", "size"), Com_leituras_retidas=("com", "sum"),
                                                                              Usadas_na_analise=("uteis", "sum"))
cob.to_csv(E.TAB / "cobertura_ano.tsv", sep="\t")

# riqueza e Shannon por biblioteca
al = E.alpha_table(c)
fig, ax = plt.subplots(2, 1, figsize=(7, 5), sharex=True)
for a, m, nome in zip(ax, ("Riqueza", "Shannon"), ("Riqueza (géneros)", "Shannon")):
    a.scatter(range(len(ordem)), al.loc[ordem, m].astype(float), c=[E.COL_SOLO[info.loc[b, "Solo"]] for b in ordem])
    a.set_ylabel(nome)
for s in ("Floresta", "Jardim"):
    ax[0].scatter([], [], c=E.COL_SOLO[s], label=s)
ax[0].legend(frameon=False)
ax[1].set_xticks(range(len(ordem)), rotulo, rotation=60, ha="right", fontsize=7)
guardar("10_alfa_bibliotecas.png")

# super-reino
g = (100 * c / c.sum()).groupby([t.split(";")[1] for t in c.index]).sum()
ax = g[ordem].T.plot(kind="bar", stacked=True, figsize=(7, 3.6), width=.85)
ax.set_xticklabels(rotulo, rotation=60, ha="right", fontsize=7)
ax.set_ylabel("Abundância relativa (%)")
ax.legend(bbox_to_anchor=(1, 1), frameon=False, fontsize=7, title="Super-reino")
guardar("11_composicao_superreino.png")
g.to_csv(E.TAB / "composicao_superreino.tsv", sep="\t", float_format="%.3f")

# NMDS do vegan com os pares de 2026 ligados
nm = pd.read_csv(E.TAB / "nmds_vegan.tsv", sep="\t", index_col=0)
stress = json.load(open(E.TAB / "nmds_vegan.json"))["stress"]
fig, ax = plt.subplots(figsize=(6, 4.4))
for _, par in nm[nm.Ano == 2026].join(meta.ID_amostra).groupby("ID_amostra"):
    if len(par) == 2:
        ax.plot(par.NMDS1, par.NMDS2, color="#999999", lw=.8, zorder=1)
for b, r in nm.iterrows():
    ax.scatter(r.NMDS1, r.NMDS2, c=E.COL_SOLO[r.Solo], marker="o" if r.Ano == 2025 else "^", edgecolor="k", zorder=2)
    ax.annotate(r.Biblioteca, (r.NMDS1, r.NMDS2), fontsize=6, xytext=(3, 3), textcoords="offset points")
ax.set_title(f"NMDS (Bray-Curtis, vegan), stress = {stress:.3f}", fontsize=9)
ax.set_xlabel("NMDS1")
ax.set_ylabel("NMDS2")
guardar("12_nmds_vegan.png")

# 2026: 10 vs 20 ng
p = al.join(info[["Ano", "Amostra", "DNA_ng", "Solo"]])
p = p[p.Ano == 2026]
fig, ax = plt.subplots(1, 2, figsize=(7, 3.2))
for a, m in zip(ax, ("Riqueza", "Shannon")):
    for amostra, par in p.groupby("Amostra"):
        par = par.sort_values("DNA_ng")
        a.plot(par.DNA_ng.astype(float), par[m].astype(float), "o-", color=E.COL_SOLO[str(par.Solo.iloc[0])])
        a.annotate(amostra, (float(par.DNA_ng.iloc[-1]), float(par[m].iloc[-1])), fontsize=6, xytext=(4, 0), textcoords="offset points")
    a.set_xticks([10, 20])
    a.set_xlim(8, 23)
    a.set_xlabel("DNA na PCR (ng)")
    a.set_ylabel(m)
guardar("13_alfa_10_20ng.png")

# NMDS numa dimensão (Bray sobre contagens brutas, do vegan) contra a quantidade de DNA, como no sgm_26.Rmd
n1 = pd.read_csv(E.TAB / "nmds1d_2026.tsv", sep="\t")
n1["DNA"] = n1.DNA_ng.astype(int).astype(str) + " ng"
fig, ax = plt.subplots(figsize=(6, 3))
ax.scatter([], [])
ax.set_yticks([0, 1]); ax.set_yticklabels(["10 ng", "20 ng"])
for solo, d in n1.groupby("Solo"):
    ax.scatter(d.NMDS1, d.DNA.map({"10 ng": 0, "20 ng": 1}), color=E.COL_SOLO[solo], label=solo, s=40)
    for _, r in d.iterrows():
        ax.annotate(r.Amostra, (r.NMDS1, {"10 ng": 0, "20 ng": 1}[r.DNA]), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=8)
ax.set_xlabel(f"NMDS (uma dimensão; stress {n1.stress.iloc[0]:.3f})")
ax.set_ylabel("Quantidade de DNA")
ax.legend(frameon=False, fontsize=8)
guardar("14_nmds_1d_dna_2026.png")
