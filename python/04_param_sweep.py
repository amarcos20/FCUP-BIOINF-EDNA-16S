"""Varredura de parâmetros do upstream sem repetir o alinhamento: usa os PAF do minimap2 (scripts/03_minimap_paf.sh),
reatribui géneros com limiares diferentes de identidade, cobertura da referência e janela de comprimento,
e mede o efeito na fração classificada, na riqueza e na separação Floresta/Jardim."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
sys.path.insert(0, str(Path(__file__).parent))
import edna as E

sns.set_theme(style="ticks", context="paper")
QC = pd.read_csv(E.OUT / "fastq_qc.tsv", sep="\t").set_index("amostra")

from paflib import a2g, classify, hits, table
meta = E.load_metadata().set_index("Barcode")

# ------------------------------------------------------------- validação da réplica (parâmetros do guião: 95 / 90 / 800-2000)
course = E.load_counts()
course = course[~course.index.str.startswith("Unclassified")]
course.index = [i.split(";")[-1] for i in course.index]
soil25 = [b for b in ("barcode01_2025", "barcode02_2025", "barcode03_2025", "barcode04_2025", "barcode06_2025", "barcode07_2025", "barcode08_2025")]
mine = table(95, 90, 800, 2000, soil25)
rows = []
for s in soil25:
    tot = QC.loc[s, "n_reads"]; cl = mine[s].sum()
    cc = course[s].astype(float); cc = cc[cc > 0]
    j = pd.concat([mine[s].rename("m"), cc.rename("c")], axis=1).fillna(0)
    rows.append(dict(Barcode=s, Leituras_brutas=tot, Classificadas_minhas=cl, Classificadas_wf=cc.sum(),
                     Pct_classif_minha=100 * cl / tot, Pct_classif_wf=100 * cc.sum() / tot,
                     Spearman_generos=j.corr(method="spearman").iloc[0, 1], Generos_minha=int((j.m > 0).sum()), Generos_wf=int((j.c > 0).sum())))
val = pd.DataFrame(rows); val.to_csv(E.TAB / "S0_validacao_minimap_vs_wf.tsv", sep="\t", index=False, float_format="%.3f"); print(val.round(2).to_string())

# ------------------------------------------------------------- distribuição de identidade (uma figura)
fig, ax = plt.subplots(1, 2, figsize=(8.5, 3.2))
for s, col in (("barcode01_2025", "#2b7a4b"), ("barcode06_2025", "#c2791c"), ("barcode08_2025", "#6b6b6b"), ("barcode06_2026", "#7a3b8f")):
    h = hits[s]; ax[0].hist(h.ident, bins=np.arange(60, 100.5, 1), histtype="step", density=True, label=s, color=col, lw=1.3)
ax[0].axvline(95, color="k", ls=":"); ax[0].set_xlabel("Identidade da melhor correspondência (%)"); ax[0].set_ylabel("Densidade"); ax[0].legend(fontsize=7, frameon=False)
ax[1].hist([h.refcov for h in (hits["barcode01_2025"], hits["barcode06_2025"])], bins=np.arange(0, 101, 4), color=["#2b7a4b", "#c2791c"], label=["barcode01_2025", "barcode06_2025"])
ax[1].axvline(90, color="k", ls=":"); ax[1].set_xlabel("Cobertura da referência (%)"); ax[1].legend(fontsize=7, frameon=False)
sns.despine(); plt.tight_layout(); plt.savefig(E.FIG / "07_identidade_cobertura.png", dpi=200); plt.close()

# ------------------------------------------------------------- varrimento
bcs25 = [b for b in soil25 if b != "barcode08_2025"]
g25 = meta.loc[bcs25, "Solo"].astype(str).values
rows = []
grid = [(i, c, 800, 2000) for i in (80, 85, 90, 92, 95, 97, 99) for c in (50, 70, 90)] + \
       [(95, 90, 1000, 1500), (95, 90, 1200, 1700), (95, 90, 0, 10**6), (90, 70, 1000, 1500), (90, 70, 1200, 1700)]
grid = [(i, c, a, b, "ident") for i, c, a, b in grid] + [(i, 90, 800, 2000, "ident_estrita") for i in (80, 85, 90, 95)]
for ident, cov, lmin, lmax, col in grid:
    t = table(ident, cov, lmin, lmax, bcs25, col)
    kept_tot = sum(QC.loc[s, "n_reads"] for s in bcs25)
    t2 = t.where(t >= 2, 0); t2 = t2.loc[(t2 > 0).any(axis=1)]
    pm = E.permanova(E.distance_matrix(t2, "bray"), g25, 999) if t2.shape[0] > 2 and (t2.sum() > 0).all() else dict(R2=np.nan, p=np.nan)
    sh = E.alpha_table(t2)
    rows.append(dict(definicao=col, identidade=ident, cobertura=cov, len_min=lmin, len_max=lmax if lmax < 10**6 else np.inf,
                     pct_classificadas=100 * t.sum().sum() / kept_tot, generos_total=len(t2), riqueza_media=sh.Riqueza.mean(),
                     shannon_medio=sh.Shannon.mean(), R2_solo=pm["R2"]))
    print(rows[-1])
sw = pd.DataFrame(rows); sw.to_csv(E.TAB / "S1_varrimento_upstream.tsv", sep="\t", index=False, float_format="%.3f")

main = sw[(sw.len_min == 800) & (sw.len_max == 2000) & (sw.definicao == "ident")]
fig, ax = plt.subplots(1, 3, figsize=(10, 3))
for cov, col in ((50, "#9ecae1"), (70, "#4292c6"), (90, "#08519c")):
    m = main[main.cobertura == cov]
    ax[0].plot(m.identidade, m.pct_classificadas, "o-", color=col, label=f"cobertura ≥ {cov} %")
    ax[1].plot(m.identidade, m.riqueza_media, "o-", color=col)
    ax[2].plot(m.identidade, m.R2_solo, "o-", color=col)
ax[0].set_ylabel("% de leituras classificadas"); ax[1].set_ylabel("Riqueza média (géneros, ≥ 2 leituras)"); ax[2].set_ylabel("R² Floresta vs Jardim (PERMANOVA)")
for a in ax: a.set_xlabel("Identidade mínima (%)"); a.axvline(95, color="k", ls=":", lw=.8)
ax[0].legend(fontsize=7, frameon=False); sns.despine(); plt.tight_layout(); plt.savefig(E.FIG / "08_varrimento_identidade.png", dpi=200); plt.close()
print(sw.to_string())
