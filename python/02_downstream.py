"""Réplica em Python do guião de R (sgm_25_26.R): metadados, filtragem, profundidade, diversidade alfa e beta,
composição taxonómica. Saídas em results/python/{tables,figures}."""
import sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import edna as E

sns.set_theme(style="ticks", context="paper", font_scale=1.0)
meta = E.load_metadata()
meta.to_csv(E.TAB / "metadados.tsv", sep="\t", index=False)
raw = E.load_counts()

# --- correspondência metadados <-> colunas
cols = [c for c in raw.columns if c.startswith("barcode")]
print("Metadados sem contagens:", sorted(set(meta.Barcode) - set(cols)))
print("Contagens sem metadados:", sorted(set(cols) - set(meta.Barcode)))

# --- profundidade
tot = raw.sum().rename("Total")
ret = E.filter_counts(raw).sum().rename("Retidas")
depth = meta.merge(tot, left_on="Barcode", right_index=True, how="left").merge(ret, left_on="Barcode", right_index=True, how="left")
depth["Retidas"] = depth["Retidas"].fillna(0).where(depth["Total"].notna())
depth["Nao_classificadas_pct"] = 100 * raw.loc[raw.index.str.startswith("Unclassified")].sum().reindex(depth.Barcode).values / depth["Total"]
depth.to_csv(E.TAB / "profundidade.tsv", sep="\t", index=False, float_format="%.2f")
print(depth[["Ano", "Barcode", "Biblioteca", "Solo", "Total", "Retidas", "Nao_classificadas_pct"]].to_string())

# --- bibliotecas de solo com leituras retidas
solos = meta[meta.Solo.isin(["Floresta", "Jardim"]) & meta.Barcode.isin(cols)]
filt = E.filter_counts(raw)
c = filt[[b for b in solos.Barcode if b in filt.columns]]
c = c.loc[:, c.sum() > 0]
sol = solos.set_index("Barcode").loc[c.columns]
print("\nBibliotecas de solo com leituras retidas:", list(c.columns))

# --- alfa
al = E.alpha_table(c).join(sol[["Ano", "Biblioteca", "Solo", "DNA_ng"]])
al.to_csv(E.TAB / "alfa.tsv", sep="\t", float_format="%.3f")
print(al.round(2).to_string())

# --- beta (Bray sobre abundâncias relativas, como vegdist(decostand(total)))
D = E.distance_matrix(c, "bray")
D.to_csv(E.TAB / "bray.tsv", sep="\t", float_format="%.4f")
nm, stress = E.nmds(D)
print("NMDS stress:", round(stress, 3))
nm = nm.join(sol[["Ano", "Biblioteca", "Solo"]])
nm.to_csv(E.TAB / "nmds.tsv", sep="\t", float_format="%.4f")

# --- figuras
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
d = depth[depth.Total.notna()].sort_values(["Ano", "Barcode"])
y = np.arange(len(d))
ax[0].barh(y, d.Total, color="#bdbdbd", label="Total (incl. não classificadas)")
ax[0].barh(y, d.Retidas, color="#2b7a4b", label="Retidas (classificadas, abund. > 1)")
ax[0].set_yticks(y); ax[0].set_yticklabels(d.Barcode, fontsize=7); ax[0].set_xscale("symlog"); ax[0].legend(fontsize=7, frameon=False, loc="lower right")
ax[0].set_xlabel("Leituras (escala symlog)")
ax[1].scatter(nm.NMDS1, nm.NMDS2, c=[E.COL_SOLO[s] for s in nm.Solo], s=[70 if a == 2025 else 70 for a in nm.Ano],
              marker="o", edgecolor="k")
for (b, r) in nm.iterrows():
    ax[1].annotate(("’25 " if r.Ano == 2025 else "’26 ") + r.Biblioteca, (r.NMDS1, r.NMDS2), fontsize=6, xytext=(3, 3), textcoords="offset points")
ax[1].set_title(f"NMDS (Bray), stress = {stress:.3f}", fontsize=9); ax[1].set_xlabel("NMDS1"); ax[1].set_ylabel("NMDS2")
sns.despine(); plt.tight_layout(); plt.savefig(E.FIG / "01_profundidade_nmds.png", dpi=200); plt.close()

# composição
tax = E.split_tax(c.index)
for nivel in ("Filo", "Genero"):
    rel = 100 * c / c.sum()
    g = rel.groupby(tax[nivel].values).sum()
    top = g.mean(1).sort_values(ascending=False).head(10 if nivel == "Filo" else 12).index
    g = pd.concat([g.loc[top], pd.DataFrame(100 - g.loc[top].sum()).T.rename(index={0: "Outros"})])
    order = sol.sort_values(["Ano", "Solo"]).index
    ax = g[order].T.plot(kind="bar", stacked=True, figsize=(9, 3.8), colormap="tab20", width=.85)
    ax.set_xticklabels([f"{sol.loc[b,'Ano']} {sol.loc[b,'Biblioteca']}\n{sol.loc[b,'Solo']}" for b in order], rotation=60, ha="right", fontsize=7)
    ax.set_ylabel("Abundância relativa (%)"); ax.legend(bbox_to_anchor=(1, 1), fontsize=7, frameon=False, title=nivel)
    sns.despine(); plt.tight_layout(); plt.savefig(E.FIG / f"02_composicao_{nivel.lower()}.png", dpi=200); plt.close()
    g.to_csv(E.TAB / f"composicao_{nivel.lower()}.tsv", sep="\t", float_format="%.3f")
