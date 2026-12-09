"""Figura de comprimentos das leituras e do que cada janela de comprimento deixa passar."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
sys.path.insert(0, str(Path(__file__).parent))
import edna as E
sns.set_theme(style="ticks", context="paper")
L = np.load(E.OUT / "read_lengths.npz")
qc = pd.read_csv(E.OUT / "fastq_qc.tsv", sep="\t").set_index("amostra")
fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
for yr, col in ((2025, "#2b7a4b"), (2026, "#7a3b8f")):
    v = np.concatenate([L[k] for k in L.files if k.endswith(str(yr)) and not k.startswith("unclass")])
    ax[0].hist(v, bins=np.arange(0, 2600, 25), histtype="stepfilled", alpha=.45, color=col, density=True, label=f"{yr} (n = {len(v):,})".replace(",", " "))
for a, b, ls in ((800, 2000, "-"), (1000, 1500, "--")):
    ax[0].axvline(a, color="k", ls=ls, lw=.8); ax[0].axvline(b, color="k", ls=ls, lw=.8)
ax[0].set_xlabel("Comprimento da leitura (pb)"); ax[0].set_ylabel("Densidade"); ax[0].legend(frameon=False, fontsize=7); ax[0].set_xlim(0, 2500)
r = {}
for k in L.files:
    if k.startswith(("barcode18", "barcode19", "barcode20")) or len(L[k]) < 50: continue
    v = L[k]; r[k] = [100 * np.mean((v >= 800) & (v <= 2000)), 100 * np.mean((v >= 1000) & (v <= 1500)), 100 * np.mean((v >= 1200) & (v <= 1700))]
r = pd.DataFrame(r, index=["800–2000 pb", "1000–1500 pb", "1200–1700 pb"]).T
r.plot(kind="bar", ax=ax[1], width=.8, color=["#4292c6", "#d94801", "#6a51a3"])
ax[1].set_ylabel("% das leituras que passam"); ax[1].tick_params(axis="x", labelsize=6, rotation=75); ax[1].legend(frameon=False, fontsize=7)
sns.despine(); plt.tight_layout(); plt.savefig(E.FIG / "09_comprimentos.png", dpi=200); plt.close()
r.to_csv(E.TAB / "S2_leituras_por_janela.tsv", sep="\t", float_format="%.1f"); print(r.round(1).to_string())
