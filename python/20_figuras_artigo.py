"""Figuras 3 a 8 e S1 a S5 do artigo (v9), em português e em inglês, à largura de uma coluna e com letra de 8 a 9 pt.
Só lê tabelas já calculadas; a Figura 8 lê os PAF (make paf) e a S1 os comprimentos das leituras (python/01_fastq_qc.py).
Saídas: results/python/figures/artigo_v9/{pt,en}/. Uso: python python/20_figuras_artigo.py"""
import gzip
import re
import sys
from math import comb
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter

sys.path.insert(0, str(Path(__file__).parent))
import edna as E

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9,
                     "xtick.labelsize": 8.5, "ytick.labelsize": 8.5, "legend.fontsize": 8.5, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": .8, "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": .03})
W = 3.3
G, J, CZ = E.COL_SOLO["Floresta"], E.COL_SOLO["Jardim"], E.COL_SOLO["Comunidade simulada"]
AZ, LA, RO = "#08519c", "#d94801", "#6a51a3"
T = E.TAB
tsv = lambda f, **k: pd.read_csv(T / f, sep="\t", **k)
meta = E.load_metadata().set_index("Barcode")
raw = E.load_counts()
uteis = E.bibliotecas_uteis(raw, meta)
ordem = list(meta.loc[uteis].sort_values(["Ano", "Solo", "Amostra", "DNA_ng"]).index)
nome = lambda b: meta.Biblioteca[b].replace(" · ", " ")

EN = {"Floresta": "Forest", "Jardim": "Garden", "Outros": "Other", "Abundância relativa (%)": "Relative abundance (%)", "Classificadas": "Classified",
      "Identidade mínima (%), cobertura 90 %": "Minimum identity (%), coverage 90%", "Referência": "Reference", "Aparadas\nQ ≥ 10": "Trimmed\nQ ≥ 10", "Brutas\n1300–1600": "Raw\n1300–1600",
      "Janela (brutas)": "Window (raw)", "Janela (aparadas)": "Window (trimmed)", "Identidade e cobertura": "Identity, coverage", "Identidade com indels": "Identity with indels",
      "Filtro de abundância": "Abundance filter", "Base (SILVA)": "Database (SILVA)", "Classificador (Emu)": "Classifier (Emu)", "R² do solo (PERMANOVA)": "Soil R² (PERMANOVA)",
      "2025 (floresta vs jardim)": "2025 (forest vs garden)", "R² em sorteios de três contra três": "R² in three-versus-three draws", "Densidade": "Density", "Entre solos": "Between soils",
      "Dentro do solo (controlo)": "Within soil (control)", "Esperado ao acaso": "Expected by chance", "Amostras independentes por grupo": "Independent samples per group",
      "Divisão verdadeira é a\nmelhor partição (% sorteios)": "True split is the best\npartition (% of draws)", "Floresta SF1 (2025)": "Forest SF1 (2025)", "Jardim SJ3 (2025)": "Garden SJ3 (2025)",
      "Comunidade simulada (2025)": "Mock community (2025)", "Identidade (%)": "Identity (%)", "Cobertura da referência (%)": "Reference coverage (%)", "janela 800–2000 pb": "800–2000 bp window",
      "janela 1300–1600 pb": "1300–1600 bp window", "Comprimento da leitura (pb)": "Read length (bp)", "Leituras que passam (%)": "Reads passing (%)", "Total": "Total",
      "Retidas (género, ≥ 2 leituras)": "Retained (genus, ≥ 2 reads)", "Leituras (escala symlog)": "Reads (symlog scale)", "Leituras classificadas (subamostradas)": "Classified reads (subsampled)",
      "Géneros observados": "Observed genera", "Classificadas (%)": "Classified (%)", "Riqueza média\n(géneros)": "Mean richness\n(genera)", "R² do solo\n(PERMANOVA)": "Soil R²\n(PERMANOVA)",
      "Identidade mínima (%)": "Minimum identity (%)", "cobertura ≥ 50 %": "coverage ≥ 50%", "cobertura ≥ 70 %": "coverage ≥ 70%", "cobertura ≥ 90 %": "coverage ≥ 90%",
      "Identidade da melhor correspondência (%)": "Best-match identity (%)", "Fração de leituras": "Fraction of reads", "800–2000 pb": "800–2000 bp", "1300–1600 pb": "1300–1600 bp"}


def fazer(lingua):
    t = (lambda s: s) if lingua == "pt" else (lambda s: EN.get(s, s))
    dec = (lambda s: s.replace(".", ",")) if lingua == "pt" else (lambda s: s)
    OUT = E.FIG / "artigo_v9" / lingua
    OUT.mkdir(parents=True, exist_ok=True)
    fmt = lambda n: FuncFormatter(lambda v, _: dec(f"{v:.{n}f}").replace("-", "−"))

    def gravar(fig, n):
        fig.savefig(OUT / f"{n}.png"); plt.close(fig)

    # ---------------------------------------------------------------- Figura 3: NMDS
    nm = tsv("nmds_vegan.tsv", index_col=0)
    fig, ax = plt.subplots(figsize=(W, 3.0))
    for b, r in nm.iterrows():
        ax.scatter(r.NMDS1, r.NMDS2, s=32, c=E.COL_SOLO[r.Solo], marker="o" if r.Ano == 2025 else "^", edgecolor="k", lw=.5)
        ax.annotate(nome(b), (r.NMDS1, r.NMDS2), xytext={"SF4 20 ng": (5, -4), "SJ4 20 ng": (-44, 4), "SF1": (-4, 6)}.get(nome(b), (4, 4)), textcoords="offset points", fontsize=8)
    for c, m, l in ((G, "o", "Floresta"), (J, "o", "Jardim"), ("w", "o", "2025"), ("w", "^", "2026")):
        ax.scatter([], [], c=c, marker=m, edgecolor="k", lw=.5, s=24, label=t(l))
    ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(.48, 1), columnspacing=.9, handletextpad=.1)
    ax.set(xlabel="NMDS1", ylabel="NMDS2", xlim=(-.3, .43), ylim=(-.27, .38))
    ax.xaxis.set_major_formatter(fmt(1)); ax.yaxis.set_major_formatter(fmt(1)); gravar(fig, "fig3")

    # ---------------------------------------------------------------- Figura 4: filos
    g = tsv("composicao_filo.tsv", index_col=0)[ordem]
    cores = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf", "#9edae5"]
    fig, ax = plt.subplots(figsize=(W, 2.75)); base = np.zeros(len(ordem))
    for (k, r), c in zip(g.iterrows(), cores):
        ax.bar(range(len(ordem)), r, bottom=base, color=c, width=.85, edgecolor="white", lw=.4, label=t(k)); base += r.values
    ax.set_xticks(range(len(ordem))); ax.set_xticklabels([f"{meta.Ano[b]} {nome(b)}" for b in ordem], rotation=60, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, 100.5); ax.set_ylabel(t("Abundância relativa (%)"))
    ax.legend(ncol=2, loc="lower center", bbox_to_anchor=(.42, 1.0), handlelength=1, handletextpad=.4, columnspacing=1, labelspacing=.25); gravar(fig, "fig4")

    # ---------------------------------------------------------------- Figura 5: géneros
    g = tsv("composicao_genero.tsv", index_col=0).drop(index="Outros", errors="ignore").head(12)
    fig, axs = plt.subplots(1, 2, figsize=(W, 3.9), gridspec_kw={"wspace": .04})
    for a, s in zip(axs, ("Floresta", "Jardim")):
        bs = [b for b in ordem if meta.Solo[b] == s]; M = g[bs].values
        a.imshow(M, cmap="Blues", vmin=0, vmax=g.values.max(), aspect="auto")
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                a.text(j, i, dec(f"{M[i, j]:.1f}"), ha="center", va="center", fontsize=8, color="white" if M[i, j] > 8.8 else "#222222")
        a.set_xticks(range(len(bs))); a.set_xticklabels([nome(b) + ("*" if meta.Ano[b] == 2026 else "") for b in bs], rotation=90)
        a.tick_params(length=0); a.set_title(t(s)); [x.set_visible(False) for x in a.spines.values()]
    axs[0].set_yticks(range(len(g))); axs[0].set_yticklabels(g.index, style="italic"); axs[1].set_yticks([]); gravar(fig, "fig5")

    # ---------------------------------------------------------------- Figura 6: parâmetros
    P = tsv("P1_parametros.tsv"); q = P[(P.grupo == "identidade x cobertura") & (P.cobertura == 90)].sort_values("identidade")
    C = (("pct_classificadas", AZ, "o", "", "Classificadas"), ("pct_Pseudomonadota", LA, "s", "////", "Pseudomonadota"), ("pct_Acidobacteriota", RO, "^", "....", "Acidobacteriota"))
    fig = plt.figure(figsize=(W, 6.1)); ax = [fig.add_axes(r) for r in ([.14, .75, .84, .2], [.14, .42, .84, .2], [.4, .07, .58, .235])]
    for k, c, m, h, l in C:
        ax[0].plot(q.identidade, q[k], marker=m, ms=4, lw=1.2, color=c, label=t(l))
    ax[0].axvline(95, color="k", ls=":", lw=.8); ax[0].set_xticks([80, 85, 90, 95, 99]); ax[0].set_xlabel(t("Identidade mínima (%), cobertura 90 %"))
    sel = [("referência", "Referência"), ("aparadas 1300-1600, Q >= 10", "Aparadas\nQ ≥ 10"), ("1300-1600", "Brutas\n1300–1600"), ("SILVA 138.2 SSU NR99", "SILVA\n138.2"),
           ("Emu 3.6.2, base NCBI, >= 2 leituras estimadas", "Emu\n3.6.2")]
    S = P.set_index("opcao").loc[[a for a, _ in sel]]
    for i, (k, c, m, h, l) in enumerate(C):
        ax[1].bar(np.arange(5) + (i - 1) * .27, S[k], .27, color=c, hatch=h, edgecolor="white", lw=0, label=t(l))
    ax[1].set_xticks(range(5)); ax[1].set_xticklabels([t(b) for _, b in sel], fontsize=8)
    for a in ax[:2]:
        a.set_ylabel("%"); a.set_ylim(0, 100); a.legend(ncol=3, loc="lower center", bbox_to_anchor=(.43, 1), columnspacing=.6, handletextpad=.3, handlelength=1.1, fontsize=8)
    ax[0].set_ylim(-3, 100)
    gr = [("janela, leituras brutas", "Janela (brutas)"), ("janela, leituras aparadas", "Janela (aparadas)"), ("identidade x cobertura", "Identidade e cobertura"),
          ("definição de identidade", "Identidade com indels"), ("filtro de abundância", "Filtro de abundância"), ("base de dados", "Base (SILVA)"), ("classificador", "Classificador (Emu)")]
    for i, (a, _) in enumerate(gr):
        v = P[(P.grupo == a) & P.R2.notna()].R2; ax[2].scatter(v, [i] * len(v), s=14, color=AZ, alpha=.5, edgecolor="none")
    ax[2].axvline(P.R2.iloc[0], color="k", ls=":", lw=.8); ax[2].set_yticks(range(7)); ax[2].set_yticklabels([t(b) for _, b in gr]); ax[2].set_ylim(6.5, -.5)
    ax[2].set_xlim(.425, .565); ax[2].set_xticks([.44, .48, .52, .56]); ax[2].xaxis.set_major_formatter(fmt(2)); ax[2].set_xlabel(t("R² do solo (PERMANOVA)")); gravar(fig, "fig6")

    # ---------------------------------------------------------------- Figura 7: sorteios em Veselovsky
    V, V2 = tsv("V1_subamostragem.tsv"), tsv("V2_resumo.tsv"); d = V[(V.tipo == "entre solos") & (V.n == 3) & (V.modo == "todas as profundidades")]
    fig, ax = plt.subplots(2, 1, figsize=(W, 4.7))
    for k, (c, ls) in {"Black leached vs Gray": ("#4472b8", "-"), "Black leached vs Permafrost meadow black": (LA, "-."), "Permafrost meadow black vs Gray": (G, "--")}.items():
        ax[0].hist(d[d.comparacao == k].R2, bins=np.linspace(0, 1, 41), histtype="step", lw=1.2, density=True, color=c, ls=ls, label=k.replace(" meadow black", " meadow"))
    ax[0].axvline(V2.nossa_R2.dropna().iloc[0], color="k", ls=(0, (4, 2)), lw=1.1, label=t("2025 (floresta vs jardim)"))
    ax[0].set_xlim(0, 1); ax[0].xaxis.set_major_formatter(fmt(1)); ax[0].set_xlabel(t("R² em sorteios de três contra três")); ax[0].set_ylabel(t("Densidade")); ax[0].legend(loc="lower left", bbox_to_anchor=(0, 1), labelspacing=.25)
    A = V2[V2.modo == "todas as profundidades"]; e, w = (A[A.tipo == k].groupby("n").pct_melhor_particao.mean() for k in ("entre solos", "dentro do solo"))
    ax[1].plot(e.index, e, "o-", ms=5, color=AZ, label=t("Entre solos")); ax[1].plot(w.index, w, "s-", ms=5, color=LA, label=t("Dentro do solo (controlo)"))
    ax[1].plot(e.index, [200 / comb(2 * n, n) for n in e.index], "k:", label=t("Esperado ao acaso")); ax[1].set_xticks([3, 4, 5, 6]); ax[1].set_ylim(-4, 106)
    ax[1].set_xlabel(t("Amostras independentes por grupo")); ax[1].set_ylabel(t("Divisão verdadeira é a\nmelhor partição (% sorteios)")); ax[1].legend(loc="center right"); fig.tight_layout(h_pad=.8); gravar(fig, "fig7")

    # ---------------------------------------------------------------- Figura 8: identidade e cobertura (PAF)
    if (E.OUT / "paf").exists():
        fig, ax = plt.subplots(2, 1, figsize=(W, 4.1))
        for b, c, l in (("barcode01_2025", G, "Floresta SF1 (2025)"), ("barcode06_2025", J, "Jardim SJ3 (2025)"), ("barcode08_2025", CZ, "Comunidade simulada (2025)")):
            a = paf(b)
            ax[0].hist(a[:, 0], bins=np.arange(70, 100.5, 1), histtype="step", density=True, color=c, lw=1.2, label=t(l)); ax[1].hist(a[:, 1], bins=np.arange(0, 101, 5), histtype="step", density=True, color=c, lw=1.2)
        ax[0].axvline(95, color="k", ls=":", lw=.8); ax[1].axvline(90, color="k", ls=":", lw=.8); ax[0].yaxis.set_major_formatter(fmt(1)); ax[1].yaxis.set_major_formatter(fmt(2))
        ax[0].set(xlabel=t("Identidade (%)"), ylabel=t("Densidade")); ax[1].set(xlabel=t("Cobertura da referência (%)"), ylabel=t("Densidade")); ax[0].legend(loc="upper left"); fig.tight_layout(); gravar(fig, "fig8")
    else:
        print("Figura 8 não foi refeita: faltam os PAF em results/python/paf (make paf).")

    # ---------------------------------------------------------------- Figuras S1 a S5
    L = np.load(E.OUT / "read_lengths.npz") if (E.OUT / "read_lengths.npz").exists() else None
    if L is not None:
        fig, ax = plt.subplots(2, 1, figsize=(W, 4.3)); w = tsv("S2_leituras_por_janela.tsv", index_col=0); w = w[~w.index.str.startswith("unclass")]
        for y, c in ((2025, G), (2026, "#7a3b8f")):
            v = np.concatenate([L[k] for k in L.files if k.endswith(str(y)) and not k.startswith("unclass")])
            ax[0].hist(v, bins=np.arange(0, 2600, 25), histtype="stepfilled", alpha=.5, color=c, density=True, label=f"{y} (n = {len(v):,})".replace(",", " " if lingua == "pt" else ","))
        for (a, b, ls), l in zip(((800, 2000, "-"), (1300, 1600, "--")), ("janela 800–2000 pb", "janela 1300–1600 pb")):
            ax[0].axvline(a, color="k", ls=ls, lw=.8, label=t(l)); ax[0].axvline(b, color="k", ls=ls, lw=.8)
        ax[0].set_xlim(0, 2500); ax[0].yaxis.set_major_formatter(fmt(3)); ax[0].set_yticks([0, .005, .01]); ax[0].set_xlabel(t("Comprimento da leitura (pb)")); ax[0].set_ylabel(t("Densidade"))
        ax[0].legend(ncol=2, loc="lower center", bbox_to_anchor=(.4, 1), columnspacing=.8, fontsize=8, handlelength=1.4); x = np.arange(len(w))
        ax[1].bar(x - .2, w.iloc[:, 0], .4, color="#4292c6", label=t("800–2000 pb")); ax[1].bar(x + .2, w.iloc[:, 2], .4, color=LA, label=t("1300–1600 pb"))
        ax[1].set_xticks(x); ax[1].set_xticklabels([i.replace("barcode", "bc").replace("_20", "/") for i in w.index], rotation=90, fontsize=8); ax[1].set_ylabel(t("Leituras que passam (%)")); ax[1].set_ylim(0, 100)
        ax[1].legend(ncol=2, loc="lower center", bbox_to_anchor=(.5, 1)); fig.tight_layout(); gravar(fig, "figS1")
    d = tsv("profundidade.tsv"); d = d[d.Total.notna()].sort_values(["Ano", "Barcode"]); y = np.arange(len(d)); fig, ax = plt.subplots(figsize=(W, 3.7))
    ax.barh(y, d.Total, color="#c8c8c8", label=t("Total")); ax.barh(y, d.Retidas, color=G, label=t("Retidas (género, ≥ 2 leituras)")); ax.set_xscale("symlog"); ax.set_xlim(0, 3e4)
    ax.set_yticks(y); ax.set_yticklabels([f"{a} {b}".replace(" ·", "") for a, b in zip(d.Ano, d.Biblioteca)], fontsize=8); ax.set_xlabel(t("Leituras (escala symlog)"))
    ax.legend(ncol=2, loc="lower center", bbox_to_anchor=(.3, 1), columnspacing=.8); gravar(fig, "figS2")
    c = E.filter_counts(raw, min_abund=1)[uteis]; fig, ax = plt.subplots(figsize=(W, 2.75))
    for b in uteis:
        n = int(c[b].sum()); xs = np.unique(np.linspace(1, n, 120).astype(int))
        ax.plot(xs, [E.riqueza_esperada(c[b], k) for k in xs], color=E.COL_SOLO[meta.Solo[b]], ls="-" if meta.Ano[b] == 2025 else "--", lw=1.2)
    ax.axvline(c.sum().min(), color="k", ls=":", lw=.8)
    for l, k, ls in (("Floresta", G, "-"), ("Jardim", J, "-"), ("2025", "k", "-"), ("2026", "k", "--")):
        ax.plot([], [], color=k, ls=ls, label=t(l))
    ax.set(xlim=(0, 5500), ylim=(0, 350), xlabel=t("Leituras classificadas (subamostradas)"), ylabel=t("Géneros observados")); ax.legend(ncol=2, loc="lower right"); gravar(fig, "figS3")
    s = tsv("S1_varrimento_upstream.tsv"); s = s[(s.len_min == 800) & (s.len_max == 2000) & (s.definicao == "ident")]; fig, ax = plt.subplots(3, 1, figsize=(W, 4.9), sharex=True)
    for cov, k, m in ((50, "#9ecae1", "o"), (70, "#4292c6", "s"), (90, AZ, "^")):
        z = s[s.cobertura == cov].sort_values("identidade")
        for a, col in zip(ax, ("pct_classificadas", "riqueza_media", "R2_solo")):
            a.plot(z.identidade, z[col], marker=m, ms=3.5, lw=1.1, color=k, label=t(f"cobertura ≥ {cov} %"))
    for a, l in zip(ax, ("Classificadas (%)", "Riqueza média\n(géneros)", "R² do solo\n(PERMANOVA)")):
        a.set_ylabel(t(l)); a.axvline(95, color="k", ls=":", lw=.8)
    ax[2].yaxis.set_major_formatter(fmt(2)); ax[0].legend(loc="lower left"); ax[2].set_xlabel(t("Identidade mínima (%)")); fig.tight_layout(); gravar(fig, "figS4")
    V6, V4 = tsv("V6_identidade.tsv", index_col=0), tsv("V4_filos.tsv", index_col=0).head(7); fig, ax = plt.subplots(2, 1, figsize=(W + .1, 4.6))
    for k, col, ls in zip(V6.columns, (J, G), ("--", "-")):
        ax[0].step(V6.index, V6[k], where="post", color=col, lw=1.2, ls=ls, label=k)
    ax[0].axvline(95, color="k", ls=":", lw=.8); ax[0].set_yticks([0, .05, .1]); ax[0].set_ylim(0, .15); ax[0].yaxis.set_major_formatter(fmt(2)); ax[0].set(xlabel=t("Identidade da melhor correspondência (%)"), ylabel=t("Fração de leituras")); ax[0].legend(loc="upper left")
    V4 = pd.concat([V4, (100 - V4.sum()).rename("Outros").to_frame().T]); esq = np.zeros(V4.shape[1])
    for (k, r), col in zip(V4.iterrows(), ("#1f77b4", "#ff7f0e", "#98df8a", "#9467bd", "#c49c94", "#7f7f7f", "#dbdb8d", "#9edae5")):
        ax[1].barh(range(len(esq)), r, left=esq, color=col, height=.8, edgecolor="white", lw=.5, label=t(k)); esq += r.values
    ax[1].set_yticks(range(len(esq))); ax[1].set_yticklabels([x.replace("Veselovsky: ", "V: ").replace(" meadow black", " meadow").replace("Floresta", t("Floresta")).replace("Jardim", t("Jardim")) for x in V4.columns])
    ax[1].set_xlim(0, 100); ax[1].set_xlabel(t("Abundância relativa (%)")); ax[1].legend(ncol=3, loc="upper center", bbox_to_anchor=(.3, -.3), columnspacing=.7, handlelength=.9, fontsize=8); fig.tight_layout(); gravar(fig, "figS5")


def paf(b):
    """Identidade (sem indels) e cobertura da referência de cada leitura, a partir do PAF."""
    r = []
    with gzip.open(E.OUT / "paf" / f"{b}.paf.gz", "rt") as fh:
        for linha in fh:
            p = linha.split("\t"); cg = next((x[5:] for x in p[12:] if x.startswith("cg:Z:")), "")
            m = sum(int(n) for n, o in re.findall(r"(\d+)([MID])", cg) if o == "M")
            if m:
                r.append((100 * int(p[9]) / m, 100 * (int(p[8]) - int(p[7])) / int(p[6])))
    return np.array(r)


for lingua in ("pt", "en"):
    fazer(lingua)
