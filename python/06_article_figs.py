"""Figuras do artigo, em largura de coluna (8,4 cm)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
sys.path.insert(0, str(Path(__file__).parent))
import edna as E
sns.set_theme(style="ticks", context="paper", rc={"font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6, "axes.titlesize": 7})
W = 3.3
OUT = E.FIG / "artigo"; OUT.mkdir(exist_ok=True)
meta = E.load_metadata().set_index("Barcode")
L = np.load(E.OUT / "read_lengths.npz")

# F1 comprimentos
fig, ax = plt.subplots(2, 1, figsize=(W, 4.0), gridspec_kw={"height_ratios": [1, 1.1]})
for yr, col in ((2025, "#2b7a4b"), (2026, "#7a3b8f")):
    v = np.concatenate([L[k] for k in L.files if k.endswith(str(yr)) and not k.startswith("unclass")])
    ax[0].hist(v, bins=np.arange(0, 2600, 25), histtype="stepfilled", alpha=.5, color=col, density=True, label=f"{yr} (n = {len(v):,})".replace(",", " "))
for (a, b, ls), lab in zip(((800, 2000, "-"), (1300, 1600, "--")), ("janela 800–2000 pb", "janela 1300–1600 pb")):
    ax[0].axvline(a, color="k", ls=ls, lw=.7, label=lab); ax[0].axvline(b, color="k", ls=ls, lw=.7)
ax[0].set_xlabel("Comprimento da leitura (pb)"); ax[0].set_ylabel("Densidade"); ax[0].legend(frameon=False); ax[0].set_xlim(0, 2500)
r = pd.read_csv(E.TAB / "S2_leituras_por_janela.tsv", sep="\t", index_col=0)
r = r[[c for c in r.index if not c.startswith("unclass")]] if False else r.loc[[i for i in r.index if not i.startswith("unclass")]]
r[["800–2000 pb", "1300–1600 pb"]].plot(kind="bar", ax=ax[1], width=.8, color=["#4292c6", "#d94801"])
ax[1].set_ylabel("% de leituras que passam"); ax[1].set_xticklabels([i.replace("barcode", "bc").replace("_20", "/") for i in r.index], rotation=70, ha="right"); ax[1].set_ylim(0, 118); ax[1].legend(frameon=False, loc="upper center", ncol=2)
sns.despine(); plt.tight_layout(); plt.savefig(OUT / "F1_comprimentos.png", dpi=300); plt.close()

# F2 profundidade
d = pd.read_csv(E.TAB / "profundidade.tsv", sep="\t"); d = d[d.Total.notna()].sort_values(["Ano", "Barcode"])
fig, ax = plt.subplots(figsize=(W, 3.1))
y = np.arange(len(d)); ax.barh(y, d.Total, color="#c8c8c8", label="Total"); ax.barh(y, d.Retidas, color="#2b7a4b", label="Classificadas (género, abund. ≥ 2)")
ax.set_yticks(y); ax.set_yticklabels([f"{b.split('_')[1]} {s}" for b, s in zip(d.Barcode, d.Biblioteca)], fontsize=5.5); ax.set_xscale("symlog"); ax.set_xlabel("Leituras (escala symlog)")
ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(.4, 1), ncol=2); sns.despine(); plt.tight_layout(); plt.savefig(OUT / "F2_profundidade.png", dpi=300); plt.close()

# F3 varrimento de identidade
if (E.TAB / "S1_varrimento_upstream.tsv").exists():
  sw = pd.read_csv(E.TAB / "S1_varrimento_upstream.tsv", sep="\t")
  main = sw[(sw.len_min == 800) & (sw.len_max == 2000) & (sw.definicao == "ident")]
  fig, ax = plt.subplots(3, 1, figsize=(W, 5.0), sharex=True)
  for cov, col in ((50, "#9ecae1"), (70, "#4292c6"), (90, "#08519c")):
      m = main[main.cobertura == cov]
      ax[0].plot(m.identidade, m.pct_classificadas, "o-", ms=3, lw=1, color=col, label=f"cobertura ≥ {cov} %")
      ax[1].plot(m.identidade, m.riqueza_media, "o-", ms=3, lw=1, color=col)
      ax[2].plot(m.identidade, m.R2_solo, "o-", ms=3, lw=1, color=col)
  ax[0].set_ylabel("% classificadas"); ax[1].set_ylabel("Riqueza média\n(géneros)"); ax[2].set_ylabel("R² solo\n(PERMANOVA)"); ax[2].set_xlabel("Identidade mínima (%)")
  for a in ax: a.axvline(95, color="k", ls=":", lw=.7)
  ax[0].legend(frameon=False); sns.despine(); plt.tight_layout(); plt.savefig(OUT / "F3_varrimento.png", dpi=300); plt.close()

# F4 NMDS
nm = pd.read_csv(E.TAB / "nmds_vegan.tsv", sep="\t", index_col=0)
fig, ax = plt.subplots(figsize=(W, 3.0))
for b, r in nm.iterrows():
    ax.scatter(r.NMDS1, r.NMDS2, s=34, c=E.COL_SOLO[r.Solo], marker="o" if r.Ano == 2025 else "^", edgecolor="k", lw=.5)
    ax.annotate(r.Biblioteca.replace(" · ", " ").replace(" ng", "ng"), (r.NMDS1, r.NMDS2), fontsize=5.5, xytext=(3, 3), textcoords="offset points")
ax.scatter([], [], c=E.COL_SOLO["Floresta"], label="Floresta", s=20, edgecolor="k", lw=.5); ax.scatter([], [], c=E.COL_SOLO["Jardim"], label="Jardim", s=20, edgecolor="k", lw=.5)
ax.scatter([], [], c="w", edgecolor="k", marker="o", label="2025", s=20); ax.scatter([], [], c="w", edgecolor="k", marker="^", label="2026", s=20)
ax.legend(frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(.5, 1), columnspacing=1, handletextpad=.2); ax.set_xlabel("NMDS1"); ax.set_ylabel("NMDS2"); sns.despine(); plt.tight_layout(); plt.savefig(OUT / "F4_nmds.png", dpi=300); plt.close()

# F5 composição por filo
g = pd.read_csv(E.TAB / "composicao_filo.tsv", sep="\t", index_col=0)
al = pd.read_csv(E.TAB / "alfa.tsv", sep="\t", index_col=0)
order = [b for b in al.sort_values(["Ano", "Solo"]).index if b in g.columns]
fig, ax = plt.subplots(figsize=(W, 3.1))
g[order].T.plot(kind="bar", stacked=True, ax=ax, colormap="tab20", width=.85, legend=False)
ax.set_xticklabels([f"{al.loc[b,'Ano']} {al.loc[b,'Biblioteca']}" for b in order], rotation=70, ha="right", fontsize=5.5)
ax.set_ylabel("Abundância relativa (%)"); h, l = ax.get_legend_handles_labels(); ax.legend(h, l, frameon=False, fontsize=5.2, bbox_to_anchor=(1, 1), loc="upper left")
sns.despine(); plt.tight_layout(); plt.savefig(OUT / "F5_filos.png", dpi=300); plt.close()
print("figuras:", sorted(p.name for p in OUT.glob("*.png")))

# F6 identidade e cobertura (a partir dos PAF)
import gzip, re
def paf(s):
    rows = []
    with gzip.open(E.OUT / "paf" / f"{s}.paf.gz", "rt") as fh:
        for line in fh:
            p = line.split("\t"); cg = next((x[5:] for x in p[12:] if x.startswith("cg:Z:")), "")
            m = sum(int(n) for n, o in re.findall(r"(\d+)([MID])", cg) if o == "M")
            if m: rows.append((100 * int(p[9]) / m, 100 * (int(p[8]) - int(p[7])) / int(p[6])))
    return np.array(rows)
TEM_PAF = (E.OUT / "paf").exists()
if not TEM_PAF:
    print("F6 não foi refeita: faltam os PAF em results/python/paf (make paf). Fica a figura anterior.")
fig, ax = plt.subplots(2, 1, figsize=(W, 4.2))
for s_, col, lab in (("barcode01_2025", "#2b7a4b", "Floresta SF1 (2025)"), ("barcode06_2025", "#c2791c", "Jardim SJ3 (2025)"), ("barcode08_2025", "#6b6b6b", "Comunidade simulada (2025)")) if TEM_PAF else ():
    a = paf(s_); ax[0].hist(a[:, 0], bins=np.arange(70, 100.5, 1), histtype="step", density=True, color=col, lw=1.2, label=lab)
    ax[1].hist(a[:, 1], bins=np.arange(0, 101, 5), histtype="step", density=True, color=col, lw=1.2)
ax[0].axvline(95, color="k", ls=":", lw=.8); ax[1].axvline(90, color="k", ls=":", lw=.8)
ax[0].set_xlabel("Identidade (%)"); ax[0].set_ylabel("Densidade"); ax[1].set_xlabel("Cobertura da referência (%)"); ax[1].set_ylabel("Densidade"); ax[0].legend(frameon=False, loc="upper left")
sns.despine(); plt.tight_layout()
if TEM_PAF:
    plt.savefig(OUT / "F6_identidade.png", dpi=300)
plt.close()

# F7 rarefação
raw = E.load_counts(); rng = np.random.default_rng(2026)
craw = E.filter_counts(raw, min_abund=1)[E.bibliotecas_uteis(raw, meta)]
fig, ax = plt.subplots(figsize=(W, 2.8))
for b in craw.columns:
    v = craw[b].values.astype(int); N = v.sum(); steps = np.unique(np.linspace(10, N, 18).astype(int)); pool = np.repeat(np.arange(len(v)), v)
    ys = [np.mean([(np.bincount(rng.choice(pool, s, replace=False)) > 0).sum() for _ in range(4)]) for s in steps]
    ax.plot(steps, ys, color=E.COL_SOLO[str(meta.loc[b, "Solo"])], ls="-" if meta.loc[b, "Ano"] == 2025 else "--", lw=1.1)
ax.axvline(craw.sum().min(), color="k", ls=":", lw=.7)      # profundidade da rarefação do artigo (1215)
for lab, c_, ls in (("Floresta", E.COL_SOLO["Floresta"], "-"), ("Jardim", E.COL_SOLO["Jardim"], "-"), ("2025", "k", "-"), ("2026", "k", "--")): ax.plot([], [], color=c_, ls=ls, label=lab)
ax.set_xlabel("Leituras classificadas (subamostradas)"); ax.set_ylabel("Géneros observados"); ax.legend(frameon=False, ncol=2); sns.despine()
plt.tight_layout(); plt.savefig(OUT / "F7_rarefacao.png", dpi=300); plt.close()
