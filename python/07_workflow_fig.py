"""Gera o diagrama do fluxo laboratorial e bioinformático do artigo (3 camadas)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


OUT = Path(__file__).resolve().parents[1] / "article" / "assets" / "F0_fluxo_trabalho.png"
OUT.parent.mkdir(parents=True, exist_ok=True)

fig, ax = plt.subplots(figsize=(8.6, 4.3), dpi=300)
ax.set_xlim(0, 10)
ax.set_ylim(0, 10)
ax.axis("off")


def group(x, y, w, h, title, bg, border, title_col):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.05,rounding_size=0.14",
        linewidth=1.0, edgecolor=border, facecolor=bg, zorder=1
    ))
    ax.text(x + 0.16, y + h - 0.24, title, ha="left", va="top",
            fontsize=8.5, fontweight="bold", color=title_col, zorder=3)


def box(x, y, w, h, title, detail, border="#666666", fill="white"):
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.03,rounding_size=0.12",
        linewidth=0.9, edgecolor=border, facecolor=fill, zorder=2
    ))
    ax.text(x + w / 2, y + h * 0.64, title, ha="center", va="center",
            fontsize=7.6, fontweight="bold", color="#111111", zorder=3)
    ax.text(x + w / 2, y + h * 0.27, detail, ha="center", va="center",
            fontsize=6.4, color="#444444", zorder=3)


def arrow(x1, y1, x2, y2, col="#555555"):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=9,
        linewidth=0.9, color=col, connectionstyle="arc3", zorder=4
    ))


# 1 Laboratório (verde)
group(0.15, 7.25, 9.7, 2.5, "1  Laboratório", "#EDF6F0", "#A6D4B8", "#2B7A4B")
bx_w, bx_h, by = 1.72, 1.45, 7.52
xs1 = [0.3, 2.22, 4.14, 6.06, 7.98]
items1 = [
    ("Colheita de solo", "Floresta e jardim\n2025 e 2026"),
    ("Extração de DNA", "DNeasy\nPowerSoil Pro"),
    ("Quantificação", "Qubit 1X dsDNA HS\nCIIMAR (2026)"),
    ("PCR + barcoding", "SQK-16S114.24\n24 barcodes, 25 ciclos"),
    ("Sequenciação", "Nanopore\nFASTQ"),
]
for i, (x, (t, d)) in enumerate(zip(xs1, items1)):
    box(x, by, bx_w, bx_h, t, d, "#78B890")
    if i < len(xs1) - 1:
        arrow(x + bx_w, by + bx_h / 2, xs1[i + 1], by + bx_h / 2, "#2B7A4B")

# 2 Bioinformática (azul)
group(1.4, 4.35, 7.2, 2.35, "2  Bioinformática", "#EDF3FA", "#9EC0E6", "#2B5B84")
box(2.05, 4.62, 2.55, 1.38, "wf-16s v1.6.1", "minimap2 + NCBI\n800–2000 pb", "#6C9ED2")
box(5.40, 4.62, 2.55, 1.38, "Tabela de contagens", "Nível do género\nNCBI 16S/18S", "#6C9ED2")
arrow(4.60, 5.31, 5.40, 5.31, "#2B5B84")
arrow(8.84, 7.52, 3.32, 6.02, "#555555")

# 3 Análise (laranja)
group(0.15, 1.35, 9.7, 2.45, "3  Análise", "#FDF2E9", "#E5B48E", "#A65628")
xs3 = [0.35, 3.55, 6.75]
w3, h3, y3 = 2.9, 1.42, 1.62
items3 = [
    ("Controlo de qualidade", "Comprimento, qualidade,\nprofundidade"),
    ("Análise downstream", "Diversidade alfa e beta, NMDS,\nPERMANOVA, Mantel"),
    ("Análise de sensibilidade", "Identidade, cobertura,\nfiltros, rarefação"),
]
for x, (t, d) in zip(xs3, items3):
    box(x, y3, w3, h3, t, d, "#D99A6C")
    arrow(6.67, 4.62, x + w3 / 2, y3 + h3, "#555555")

# Rodapé: Integração dos resultados
ax.add_patch(FancyBboxPatch(
    (0.15, 0.15), 9.7, 0.85, boxstyle="round,pad=0.03,rounding_size=0.12",
    linewidth=0.8, edgecolor="#222222", facecolor="#2F3437", zorder=2
))
ax.text(5.0, 0.68, "Integração dos resultados", ha="center", va="center",
        fontsize=8.2, fontweight="bold", color="white", zorder=3)
ax.text(5.0, 0.35, "Reprodução, robustez dos parâmetros e discussão das limitações",
        ha="center", va="center", fontsize=6.8, color="#DDDDDD", zorder=3)
for x in xs3:
    arrow(x + w3 / 2, y3, x + w3 / 2, 1.02, "#2F3437")

plt.tight_layout(pad=0.15)
fig.savefig(OUT, dpi=300, bbox_inches="tight", facecolor="white")
plt.close(fig)
print(OUT)
