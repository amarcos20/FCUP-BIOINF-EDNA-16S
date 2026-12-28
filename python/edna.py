"""Funções partilhadas da análise a jusante em Python."""
import warnings; warnings.filterwarnings("ignore")
import hashlib
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

ROOT = Path(__file__).resolve().parents[1]
COURSE = ROOT.parent / "SGM_26"
OUT = ROOT / "results" / "python"            # entradas partilhadas (PAF, comprimentos, QC)
# EDNA_VARIANTE escolhe outra análise (por exemplo "aparada_1300_1600"): as tabelas e figuras vão para results/variantes/<nome>/
# e as contagens vêm de results/variantes/<nome>/contagens_genero.tsv. Sem a variável, corre a referência (results/python/).
VARIANTE = os.environ.get("EDNA_VARIANTE", "")
SAIDA = ROOT / "results" / "variantes" / VARIANTE if VARIANTE else OUT
FIG = SAIDA / "figures"
TAB = SAIDA / "tables"
for p in (FIG, TAB):
    p.mkdir(parents=True, exist_ok=True)



def parametro(nome):
    """Valor de config/params.sh (NOME=valor), para Python, R e bash usarem o mesmo."""
    m = re.search(rf"^{nome}=(\S+)", (ROOT / "config" / "params.sh").read_text(encoding="utf-8"), re.M)
    if not m:
        sys.exit(f"Falta {nome} em config/params.sh")
    return m.group(1)


MIN_RETIDAS = int(parametro("MIN_RETIDAS"))


def verificar_curso():
    """Para se os dados do SGM_26 não forem os da versão fixada em config/params.sh (hashes em refs/sgm26.sha256)."""
    for linha in (ROOT / "refs" / "sgm26.sha256").read_text().splitlines():
        esperado, nome = linha.split(maxsplit=1)
        f = COURSE / nome
        if not f.exists() or hashlib.sha256(f.read_bytes()).hexdigest() != esperado:
            c = parametro("SGM26_COMMIT")
            sys.exit(f"ERRO: {f} {'não existe' if not f.exists() else 'não é o da versão fixada'} (SGM_26, commit {c[:7]}).\n"
                     f"Corre: git -C {COURSE} checkout {c}\n"
                     "Se quiseres mesmo outra versão dos dados, atualiza config/params.sh e refs/sgm26.sha256 e regenera os intermédios (scripts/10_limpar_2026.sh).")


RANKS = ["Dominio", "SuperReino", "Filo", "Classe", "Ordem", "Familia", "Genero"]
COL_SOLO = {"Floresta": "#2b7a4b", "Jardim": "#c2791c", "Comunidade simulada": "#6b6b6b"}


# ---------------------------------------------------------------- metadados
def graus_decimais(txt, sinal_local):
    """Converte '41°9'12"N', '41,15222°N', '41.15283' em graus decimais (igual à função usada no guião de R do curso)."""
    if txt is None or (isinstance(txt, float) and np.isnan(txt)) or str(txt).strip() in ("", "NA"):
        return np.nan
    t = str(txt).upper().replace(",", ".")
    nums = [float(x) for x in re.findall(r"[0-9]+(?:\.[0-9]+)?", t)]
    if not nums:
        return np.nan
    val = sum(n / d for n, d in zip(nums, (1, 60, 3600)))
    if t.startswith("-") or re.search(r"[SOW]$", t):
        s = -1
    elif t.startswith("+") or re.search(r"[NLE]$", t):
        s = 1
    else:
        s = sinal_local
    return s * val


# Troca de etiquetas nos metadados de 2026 (metadados_26.xlsx do curso, que não se altera): as duas bibliotecas de 20 ng com os
# barcodes 07 e 08 estão trocadas. O barcode 07 é a SJ5 20 ng (jardim) e o 08 é a SF4 20 ng (floresta).
# Motivo: a composição do barcode 08 está mais perto da floresta (Bray-Curtis 0,25-0,32) do que do jardim (0,51-0,58).
# Confirmação: equipa docente [POR CONFIRMAR: nome e data].
# É o único sítio onde a troca se aplica: o R lê os metadados já corrigidos em results/python/tables/metadados.tsv.
# A versão com os rótulos originais só serve para a análise de sensibilidade (python/19_sensibilidade_2026.py).
TROCA_BARCODES_2026 = {"barcode07_2026": "barcode08_2026", "barcode08_2026": "barcode07_2026"}


def load_metadata(rotulos_originais=False):
    """Metadados de 2025 e 2026. rotulos_originais=True devolve os de 2026 sem a correção dos barcodes 07 e 08."""
    verificar_curso()
    m25 = pd.read_csv(COURSE / "metadados_25.csv", dtype=str)
    m25 = pd.DataFrame({
        "Ano": 2025,
        "Amostra": m25["ID"].str.strip(),
        "Grupo": m25["Grupo"].str.strip(),
        "Local": m25["Local"].str.strip(),
        "Solo": m25["Solo"].str.strip().map(
            lambda s: "Floresta" if s.startswith("Solo Floresta") else "Jardim" if s.startswith("Solo Jardim") else "Comunidade simulada"),
        "Lat_orig": m25["Latitude"], "Lon_orig": m25["Longitude"],
        "DNA_ng": np.nan,
        "Barcode": m25["Barcode"].str.strip().str.lower() + "_2025",
    })
    x = pd.read_excel(COURSE / "metadados_26.xlsx", header=None)
    am = x.iloc[4:9, [0, 1, 2, 3, 4, 7]]
    am.columns = ["Grupo", "Local", "Solo", "Lat_orig", "Lon_orig", "Amostra"]
    am = am.assign(Grupo=lambda d: "Grupo " + d["Grupo"].astype(str), Amostra=lambda d: d["Amostra"].astype(str).str.strip())
    pr = x.iloc[16:26, [1, 3]]
    pr.columns = ["Prep", "BC"]
    pr = pr.assign(
        Amostra=pr["Prep"].str.replace(r" [0-9]+\s*ng$", "", regex=True).str.strip(),
        DNA_ng=pr["Prep"].str.extract(r"([0-9]+)\s*ng$")[0].astype(float),
        Barcode=pr["BC"].astype(int).map(lambda n: f"barcode{n:02d}_2026"), Ano=2026)
    if not rotulos_originais:
        pr["Barcode"] = pr["Barcode"].replace(TROCA_BARCODES_2026)
    m26 = pr.merge(am, on="Amostra", how="left").drop(columns=["Prep", "BC"])
    m = pd.concat([m25, m26], ignore_index=True)
    m["Latitude"] = [graus_decimais(v, 1) for v in m["Lat_orig"]]
    m["Longitude"] = [graus_decimais(v, -1) for v in m["Lon_orig"]]
    m["Solo"] = pd.Categorical(m["Solo"], ["Floresta", "Jardim", "Comunidade simulada"])
    m["ID_amostra"] = m["Ano"].astype(str) + "_" + m["Amostra"]
    m["Biblioteca"] = [a if np.isnan(n) else f"{a} · {int(n)} ng" for a, n in zip(m["Amostra"], m["DNA_ng"])]
    return m.sort_values(["Ano", "Barcode"]).reset_index(drop=True)


# ----------------------------------------------------------------- contagens
def load_counts(path=None):
    """Tabela género x biblioteca (índice = linhagem completa)."""
    verificar_curso()
    path = path or (SAIDA / "contagens_genero.tsv" if VARIANTE else COURSE / "epi2me_results" / "abundance_table_genus_25_26.tsv")
    a = pd.read_csv(path, sep="\t", index_col=0)
    return a.drop(columns=[c for c in ("total",) if c in a.columns])


def split_tax(index):
    t = pd.DataFrame([s.split(";") for s in index], index=index, columns=RANKS)
    return t


def filter_counts(a, min_abund=2, min_rel=0.0, drop_unclass=True):
    """Filtro de referência: Abundance > 1 (isto é, >= 2) por táxon e biblioteca; remove 'Unclassified'.
    min_rel: fração mínima (0-1) da biblioteca (aplicada depois de retirar não classificados)."""
    b = a.copy()
    if drop_unclass:
        b = b[~b.index.str.startswith("Unclassified")]
    b = b.where(b >= min_abund, 0)
    if min_rel > 0:
        rel = b / b.sum().replace(0, np.nan)
        b = b.where(rel.fillna(0) >= min_rel, 0)
    return b.loc[(b > 0).any(axis=1)]


def bibliotecas_uteis(raw, meta, minimo=None):
    """Barcodes de solo com pelo menos MIN_RETIDAS leituras retidas pelo filtro de referência.
    meta: metadados com o Barcode no índice. As outras bibliotecas só entram nas tabelas e figuras de profundidade."""
    ret = filter_counts(raw).sum()
    solo = meta.index[meta["Solo"].isin(["Floresta", "Jardim"])]
    return [b for b in raw.columns if b in solo and ret[b] >= (MIN_RETIDAS if minimo is None else minimo)]


def collapse(a, rank):
    """Agrega contagens num nível taxonómico (usa a linhagem até esse nível)."""
    k = RANKS.index(rank) + 1
    keys = [";".join(s.split(";")[:k]) for s in a.index]
    return a.groupby(keys).sum()


# ----------------------------------------------------------------- diversidade alfa
def hill(p, q):
    p = p[p > 0]
    if q == 0:
        return float(len(p))
    if q == 1:
        return float(np.exp(-(p * np.log(p)).sum()))
    return float((p ** q).sum() ** (1 / (1 - q)))


def alpha_table(c):
    """c: DataFrame táxons x bibliotecas (contagens inteiras)."""
    rows = {}
    for s in c.columns:
        n = c[s].values.astype(float)
        N = n.sum()
        if N == 0:
            rows[s] = dict(Leituras=0, Riqueza=0, Shannon=np.nan, Simpson=np.nan, Pielou=np.nan, Chao1=np.nan, Goods=np.nan)
            continue
        p = n[n > 0] / N
        S = len(p)
        sh = -(p * np.log(p)).sum()
        F1, F2 = (n == 1).sum(), (n == 2).sum()
        chao = S + (F1 * (F1 - 1) / (2 * (F2 + 1)))   # forma bias-corrected
        rows[s] = dict(Leituras=N, Riqueza=S, Shannon=sh, Simpson=1 - (p ** 2).sum(),
                       Pielou=sh / np.log(S) if S > 1 else np.nan, Chao1=chao,
                       Goods=1 - F1 / N, Hill1=hill(p, 1), Hill2=hill(p, 2))
    return pd.DataFrame(rows).T


def rarefy(vec, depth, rng):
    """Subamostragem sem reposição de um vetor de contagens."""
    vec = np.asarray(vec, dtype=int)
    if vec.sum() < depth:
        return None
    idx = np.repeat(np.arange(len(vec)), vec)
    pick = rng.choice(idx, size=depth, replace=False)
    return np.bincount(pick, minlength=len(vec))


def riqueza_esperada(vec, depth):
    """Riqueza esperada a uma dada profundidade (rarefação de Hurlbert), sem sorteio."""
    from scipy.special import gammaln
    v = np.asarray(vec, dtype=float)
    v = v[v > 0]
    n = v.sum()
    if n < depth:
        return np.nan
    lc = lambda a, b: gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1)
    p0 = np.zeros(len(v))
    ok = n - v >= depth
    p0[ok] = np.exp(lc(n - v[ok], depth) - lc(n, depth))
    return float((1 - p0).sum())


# ----------------------------------------------------------------- diversidade beta
def distance_matrix(c, metric="bray", pseudo=0.5):
    """c: táxons x bibliotecas. Devolve DataFrame de distâncias entre bibliotecas."""
    X = c.T.values.astype(float)
    if metric == "bray":
        X = X / X.sum(1, keepdims=True)
        D = pdist(X, "braycurtis")
    elif metric == "jaccard":
        D = pdist(X > 0, "jaccard")
    elif metric == "hellinger":
        X = np.sqrt(X / X.sum(1, keepdims=True))
        D = pdist(X, "euclidean")
    elif metric == "aitchison":
        X = X + pseudo
        L = np.log(X)
        L = L - L.mean(1, keepdims=True)         # CLR
        D = pdist(L, "euclidean")
    else:
        raise ValueError(metric)
    return pd.DataFrame(squareform(D), index=c.columns, columns=c.columns)


def pcoa(D, k=2):
    n = len(D)
    A = -0.5 * D.values ** 2
    J = np.eye(n) - np.ones((n, n)) / n
    B = J @ A @ J
    w, v = np.linalg.eigh(B)
    o = np.argsort(w)[::-1]
    w, v = w[o], v[:, o]
    pos = w > 1e-12
    coords = v[:, :k] * np.sqrt(np.maximum(w[:k], 0))
    expl = w[:k] / w[pos].sum()
    return pd.DataFrame(coords, index=D.index, columns=[f"PCo{i+1}" for i in range(k)]), expl


def permanova(D, groups, n_perm=9999, seed=2026):
    """PERMANOVA de um fator (Anderson 2001). Devolve F, R2, p."""
    g = np.asarray(groups)
    n = len(g)
    d2 = D.values ** 2
    lv = np.unique(g)
    if len(lv) < 2 or n <= len(lv):
        return dict(F=np.nan, R2=np.nan, p=np.nan, n=n)
    sst = d2[np.triu_indices(n, 1)].sum() / n

    def ssw(gg):
        s = 0.0
        for l in lv:
            i = np.where(gg == l)[0]
            if len(i) > 1:
                s += d2[np.ix_(i, i)][np.triu_indices(len(i), 1)].sum() / len(i)
        return s
    sw = ssw(g)
    a = len(lv)
    F = ((sst - sw) / (a - 1)) / (sw / (n - a)) if sw > 0 else np.inf
    rng = np.random.default_rng(seed)
    cnt = 1
    # nº de permutações distintas pode ser pequeno: usa-se enumeração Monte Carlo
    for _ in range(n_perm):
        gp = rng.permutation(g)
        swp = ssw(gp)
        Fp = ((sst - swp) / (a - 1)) / (swp / (n - a)) if swp > 0 else np.inf
        cnt += Fp >= F - 1e-12
    return dict(F=F, R2=(sst - sw) / sst, p=cnt / (n_perm + 1), n=n)


def permdisp(D, groups, n_perm=9999, seed=2026):
    """Homogeneidade das dispersões (Anderson 2006): distâncias ao centroide de cada grupo, ANOVA por permutação.
    Calculadas a partir das distâncias, o que inclui os eixos de valor próprio negativo (como o betadisper do vegan)."""
    g = np.asarray(groups)
    n = len(g)
    d2 = D.values ** 2
    dist = np.zeros(n)
    for l in np.unique(g):
        i = np.where(g == l)[0]
        bloco = d2[np.ix_(i, i)]
        dist[i] = np.sqrt(np.abs(bloco.mean(1) - bloco.mean() / 2))

    def F_of(gg):
        lv = np.unique(gg)
        grand = dist.mean()
        ssb = sum((gg == l).sum() * (dist[gg == l].mean() - grand) ** 2 for l in lv)
        ssw = sum(((dist[gg == l] - dist[gg == l].mean()) ** 2).sum() for l in lv)
        return (ssb / (len(lv) - 1)) / (ssw / (n - len(lv))) if ssw > 0 else np.inf
    F = F_of(g)
    rng = np.random.default_rng(seed)
    cnt = 1 + sum(F_of(rng.permutation(g)) >= F - 1e-12 for _ in range(n_perm))
    return dict(F=F, p=cnt / (n_perm + 1), dist_centroide={str(l): float(dist[g == l].mean()) for l in np.unique(g)})


def anosim(D, groups, n_perm=9999, seed=2026):
    g = np.asarray(groups)
    n = len(g)
    iu = np.triu_indices(n, 1)
    d = D.values[iu]
    r = pd.Series(d).rank().values

    def R(gg):
        same = (gg[:, None] == gg[None, :])[iu]
        rb, rw = r[~same].mean(), r[same].mean()
        return (rb - rw) / (n * (n - 1) / 4)
    R0 = R(g)
    rng = np.random.default_rng(seed)
    cnt = 1 + sum(R(rng.permutation(g)) >= R0 - 1e-12 for _ in range(n_perm))
    return dict(R=R0, p=cnt / (n_perm + 1))


def mantel(D1, D2, n_perm=9999, seed=2026):
    from scipy.stats import spearmanr
    iu = np.triu_indices(len(D1), 1)
    a, b = D1.values[iu], D2.values[iu]
    r0 = spearmanr(a, b)[0]
    rng = np.random.default_rng(seed)
    n = len(D1)
    cnt = 1
    for _ in range(n_perm):
        p = rng.permutation(n)
        cnt += spearmanr(a, D2.values[np.ix_(p, p)][iu])[0] >= r0
    return r0, cnt / (n_perm + 1)


def haversine_matrix(lat, lon, index):
    la, lo = np.radians(np.asarray(lat)), np.radians(np.asarray(lon))
    dla, dlo = la[:, None] - la[None, :], lo[:, None] - lo[None, :]
    a = np.sin(dla / 2) ** 2 + np.cos(la)[:, None] * np.cos(la)[None, :] * np.sin(dlo / 2) ** 2
    return pd.DataFrame(2 * 6371000 * np.arcsin(np.sqrt(a)), index=index, columns=index)


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.empty_like(p)
    n = len(p)
    q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.minimum(q, 1)
