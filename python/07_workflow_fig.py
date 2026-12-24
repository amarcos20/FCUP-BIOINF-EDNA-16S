"""Gera o diagrama do fluxo laboratorial e bioinformático do artigo."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


OUT = Path(__file__).resolve().parents[1] / "article" / "assets" / "F0_fluxo_trabalho.png"
OUT.parent.mkdir(parents=True, exist_ok=True)

fig, ax = plt.subplots(figsize=(6.8, 4.4), dpi=300)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")

colors = {
    "soil": "#DCEFE5",
    "lab": "#DCE6F1",
    "seq": "#EADCF2",
    "bio": "#FCE4D6",
}

def box(x, y, w, h, title, detail="", fill="white", bold=True):
    patch = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.025,rounding_size=0.12",
        linewidth=0.8,
        edgecolor="#555555",
        facecolor=fill,
    )
    ax.add_patch(patch)
    weight = "bold" if bold else "normal"
    ax.text(x + w / 2, y + h * 0.63, title, ha="center", va="center",
            fontsize=8.8, fontweight=weight)
    if detail:
        ax.text(x + w / 2, y + h * 0.27, detail, ha="center", va="center",
                fontsize=7.4, color="#333333")

def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle="-|>",
        mutation_scale=8,
        linewidth=0.8,
        color="#666666",
        connectionstyle="arc3",
    ))

box(0.2, 7.6, 1.8, 1.35, "Solo", "2025 e 2026\nFloresta/Jardim", colors["soil"])
box(2.5, 7.6, 2.0, 1.35, "Extração", "DNeasy\nPowerSoil Pro", colors["lab"])
box(5.0, 7.6, 1.8, 1.35, "Quantificação", "Qubit / CIIMAR\n(2025 / 2026)", colors["lab"])
box(7.3, 7.6, 2.5, 1.35, "PCR + barcoding", "ONT SQK-16S114.24\nbarcodes 24 V14", colors["seq"])

arrow(2.0, 8.275, 2.5, 8.275)
arrow(4.5, 8.275, 5.0, 8.275)
arrow(6.8, 8.275, 7.3, 8.275)

box(7.3, 5.25, 2.5, 1.25, "Sequenciação", "Nanopore\nFASTQ", colors["seq"])
arrow(8.55, 7.6, 8.55, 6.5)

box(4.8, 5.25, 2.0, 1.25, "wf-16s v1.6.1", "minimap2 + NCBI\n800–2000 pb", colors["bio"])
arrow(7.3, 5.875, 6.8, 5.875)

box(2.0, 5.25, 2.25, 1.25, "Tabela de contagens", "género\nNCBI 16S/18S", colors["bio"])
arrow(4.8, 5.875, 4.25, 5.875)

box(0.2, 2.9, 2.5, 1.45, "Controlo QC", "comprimento, qualidade\nprofundidade", colors["bio"])
box(3.35, 2.9, 3.0, 1.45, "Análise a jusante", "alfa/beta, NMDS\nPERMANOVA, Mantel", colors["bio"])
box(6.95, 2.9, 2.85, 1.45, "Sensibilidade", "identidade, cobertura\nfiltros, rarefação", colors["bio"])

arrow(3.125, 5.25, 1.45, 4.35)
arrow(3.125, 5.25, 4.85, 4.35)
arrow(4.25, 5.25, 8.375, 4.35)

ax.text(5.0, 1.75, "Integração dos resultados", ha="center", va="center",
        fontsize=9.2, fontweight="bold", color="#4472C4")
ax.plot([1.45, 4.85, 8.375], [2.9, 2.9, 2.9], linewidth=0.8, color="#4472C4")
ax.plot([4.85, 4.85], [2.9, 2.1], linewidth=0.8, color="#4472C4")
ax.text(5.0, 1.25, "Artigo: reprodução, robustez dos parâmetros e discussão das limitações",
        ha="center", va="center", fontsize=7.6, color="#444444")

plt.tight_layout(pad=0.2)
fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print(OUT)
