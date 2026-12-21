"""Teste de uma escolha do upstream: reclassifica a partir de um conjunto de PAF (ou de uma tabela de contagens) e mede
o efeito na fração classificada, na diversidade e na separação Floresta/Jardim de 2025 (3 contra 3).

O denominador é sempre o número de leituras brutas das seis bibliotecas de solo de 2025."""
import gzip
import re
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

import edna as E

REF = E.ROOT / "refs"
UP = E.ROOT / "results" / "upstream"
SOLO25 = ["barcode01_2025", "barcode02_2025", "barcode03_2025", "barcode04_2025", "barcode06_2025", "barcode07_2025"]

# nomes de filo antigos (SILVA anterior a 2024, GTDB antigo) para os atuais do NCBI e da SILVA 138.2
FILO_ATUAL = {"Proteobacteria": "Pseudomonadota", "Acidobacteria": "Acidobacteriota", "Actinobacteria": "Actinomycetota",
              "Actinobacteriota": "Actinomycetota", "Firmicutes": "Bacillota", "Bacteroidetes": "Bacteroidota",
              "Chloroflexi": "Chloroflexota", "Planctomycetes": "Planctomycetota", "Verrucomicrobia": "Verrucomicrobiota",
              "Gemmatimonadetes": "Gemmatimonadota", "Cyanobacteria": "Cyanobacteriota", "Nitrospirae": "Nitrospirota",
              "Deinococcus-Thermus": "Deinococcota", "Spirochaetes": "Spirochaetota", "Euryarchaeota": "Methanobacteriota",
              "Crenarchaeota": "Thermoproteota", "Thaumarchaeota": "Thermoproteota", "Armatimonadetes": "Armatimonadota",
              "Bdellovibrionota": "Bdellovibrionota", "Fusobacteria": "Fusobacteriota", "Tenericutes": "Mycoplasmatota"}


def filo_atual(f):
    return FILO_ATUAL.get(f, f)


# ------------------------------------------------------------------ PAF
def read_paf(path):
    """Identidade 'ident' = correspondências / (correspondências + substituições), sem indels (como o wf-16s);
    'ident_estrita' = correspondências / comprimento do alinhamento, com indels."""
    rows = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            cg = next((x[5:] for x in p[12:] if x.startswith("cg:Z:")), "")
            m = sum(int(n) for n, o in re.findall(r"(\d+)([MID])", cg) if o == "M")
            rows.append((p[0], int(p[1]), p[5], int(p[6]), int(p[7]), int(p[8]), int(p[9]), int(p[10]), m))
    df = pd.DataFrame(rows, columns=["q", "ql", "t", "tl", "ts", "te", "mlen", "blen", "M"])
    df["ident"] = 100 * df.mlen / df.M.where(df.M > 0)
    df["ident_estrita"] = 100 * df.mlen / df.blen
    df["refcov"] = 100 * (df.te - df.ts) / df.tl
    return df


def ler_pafs(pasta, libs=SOLO25):
    out = {}
    for s in libs:
        f = Path(pasta) / f"{s}.paf.gz"
        try:
            out[s] = read_paf(f)
        except pd.errors.EmptyDataError:
            out[s] = pd.DataFrame(columns=["q", "ql", "ident", "ident_estrita", "refcov", "t"])
    return out


def mapa_ncbi():
    m = pd.read_csv(E.OUT / "acc2genus.tsv", sep="\t", dtype=str).set_index("acc")
    return m["Genero"], m["Filo"].map(filo_atual)


def mapa_silva():
    m = pd.read_csv(REF / "silva" / "acc2tax.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("acc")
    m = m[~m.index.duplicated()]
    g = m["Genero"].replace("", np.nan)
    return g, m["Filo"].map(filo_atual)


# ------------------------------------------------------------------ comprimentos
def comprimentos(conjunto):
    """Comprimento de todas as leituras de cada biblioteca (inclui as que não alinham)."""
    if conjunto == "bruto":
        z = np.load(E.OUT / "read_lengths.npz")
        return {s: z[s] for s in SOLO25}
    l = pd.read_csv(UP / conjunto / "lengths.tsv", sep="\t", header=None, names=["s", "id", "len"])
    return {s: g["len"].values for s, g in l.groupby("s") if s in SOLO25}


# ------------------------------------------------------------------ estatística (2025, 3 contra 3)
def pseudo_F(D2, g, n):
    lv = np.unique(g)
    sst = D2[np.triu_indices(n, 1)].sum() / n
    ssw = sum(D2[np.ix_(g == l, g == l)][np.triu_indices((g == l).sum(), 1)].sum() / (g == l).sum() for l in lv)
    a = len(lv)
    return sst, ssw, ((sst - ssw) / (a - 1)) / (ssw / (n - a)) if ssw > 0 else np.inf


def teste_solo(D, grupos):
    """PERMANOVA de um fator com o teste exato (todas as formas de escolher as três bibliotecas de floresta):
    R2, ómega-quadrado (Kelly et al. 2015), p exato e se a divisão verdadeira é a melhor das 10 partições."""
    g = np.asarray(grupos); n = len(g); a = len(np.unique(g))
    D2 = D.values ** 2
    sst, ssw, F = pseudo_F(D2, g, n)
    msw = ssw / (n - a)
    omega2 = ((sst - ssw) - (a - 1) * msw) / (sst + msw)
    todas = []
    for i in combinations(range(n), int((g == "Floresta").sum())):
        gp = np.array(["Jardim"] * n); gp[list(i)] = "Floresta"
        todas.append(pseudo_F(D2, gp, n)[2])
    p = float(np.mean(np.array(todas) >= F - 1e-9))
    return dict(R2=(sst - ssw) / sst, omega2=omega2, p_exato=p, melhor_particao=bool(p <= 0.1 + 1e-9))


def metricas(tab, filo_de, raw_total, n_janela, min_abund=2, min_rel=0.0, meta=None):
    """tab: género x biblioteca (contagens de leituras classificadas, antes do filtro de abundância)."""
    meta = meta if meta is not None else E.load_metadata().set_index("Barcode")
    bcs = [b for b in SOLO25 if b in tab.columns]
    tab = tab[bcs]
    f = E.filter_counts(tab, min_abund=min_abund, min_rel=min_rel, drop_unclass=False)
    r = dict(pct_janela=100 * n_janela / raw_total, pct_classificadas=100 * tab.sum().sum() / raw_total,
             pct_retidas=100 * f.sum().sum() / raw_total, generos_total=len(f))
    if f.empty or (f.sum() == 0).any():
        r.update(riqueza_media=np.nan, shannon_medio=np.nan, R2=np.nan, omega2=np.nan, p_exato=np.nan, melhor_particao=np.nan,
                 filo_dominante="", pct_Pseudomonadota=np.nan, pct_Acidobacteriota=np.nan,
                 filo_dom_floresta="", filo_dom_jardim="")
        return r
    al = E.alpha_table(f)
    g = meta.loc[f.columns, "Solo"].astype(str).values
    r.update(riqueza_media=al.Riqueza.mean(), shannon_medio=al.Shannon.mean())
    r.update(teste_solo(E.distance_matrix(f, "bray"), g))
    rel = 100 * f / f.sum()
    por_filo = rel.groupby(pd.Series(rel.index).map(filo_de).fillna("sem filo").values).sum()
    m = por_filo.mean(axis=1)                          # média das bibliotecas (cada uma pesa o mesmo)
    r.update(filo_dominante=m.idxmax(), pct_Pseudomonadota=m.get("Pseudomonadota", 0.0), pct_Acidobacteriota=m.get("Acidobacteriota", 0.0),
             filo_dom_floresta=por_filo.loc[:, g == "Floresta"].mean(axis=1).idxmax(),
             filo_dom_jardim=por_filo.loc[:, g == "Jardim"].mean(axis=1).idxmax())
    return r


def tabela_paf(hits, mapa_genero, ident, cov, lmin, lmax, col="ident"):
    cols = {}
    for s, h in hits.items():
        h = h[(h.ql >= lmin) & (h.ql <= lmax) & (h[col] >= ident) & (h.refcov >= cov)]
        cols[s] = mapa_genero.reindex(h.t.values).dropna().value_counts()
    return pd.DataFrame(cols).fillna(0)
