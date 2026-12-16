"""Leitura dos PAF do minimap2 e reatribuição de géneros com outros limiares (usado por 04 e 08)."""
import gzip
import re

import pandas as pd

import edna as E

REF = E.ROOT / "refs"
PAFD = E.OUT / "paf"

# ------------------------------------------------------------- acessão -> género/filo (a partir da taxonomia NCBI)
cache = E.OUT / "acc2genus.tsv"
if not cache.exists():
    a2t = pd.read_csv(REF / "ref2taxid.targloci.tsv", sep="\t", header=None, names=["acc", "taxid"], dtype=str)
    need = set(a2t.taxid)
    parent, rank = {}, {}
    with open(REF / "taxonomy" / "nodes.dmp") as f:
        for l in f:
            p = l.split("\t|\t"); parent[p[0]] = p[1]; rank[p[0]] = p[2]
    def up(t):
        out = {}
        while t in parent and parent[t] != t:
            r = rank[t]
            if r in ("genus", "phylum", "family"): out.setdefault(r, t)
            t = parent[t]
        return out
    lin = {t: up(t) for t in need}
    ids = {v for d in lin.values() for v in d.values()}
    names = {}
    with open(REF / "taxonomy" / "names.dmp") as f:
        for l in f:
            p = l.split("\t|\t")
            if p[0] in ids and "scientific name" in l: names[p[0]] = p[1]
    a2t["Genero"] = [names.get(lin[t].get("genus")) for t in a2t.taxid]
    a2t["Familia"] = [names.get(lin[t].get("family")) for t in a2t.taxid]
    a2t["Filo"] = [names.get(lin[t].get("phylum")) for t in a2t.taxid]
    a2t.to_csv(cache, sep="\t", index=False)
a2g = pd.read_csv(cache, sep="\t", dtype=str).set_index("acc")

# ------------------------------------------------------------- ler PAF
def read_paf(path):
    """Lê o PAF. Identidade 'wf' = correspondências / (correspondências + substituições), sem contar indels
    (é o que reproduz as contagens do wf-16s); identidade 'estrita' = correspondências / comprimento do alinhamento com indels."""
    rows = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            cg = next((x[5:] for x in p[12:] if x.startswith("cg:Z:")), "")
            m = sum(int(n) for n, o in re.findall(r"(\d+)([MID])", cg) if o == "M")
            rows.append((p[0], int(p[1]), p[5], int(p[6]), int(p[7]), int(p[8]), int(p[9]), int(p[10]), m))
    df = pd.DataFrame(rows, columns=["q", "ql", "t", "tl", "ts", "te", "mlen", "blen", "M"])
    df["ident"] = 100 * df.mlen / df.M.where(df.M > 0)           # como o wf-16s
    df["ident_estrita"] = 100 * df.mlen / df.blen                # com indels
    df["refcov"] = 100 * (df.te - df.ts) / df.tl
    return df

hits = {}
for f in sorted(PAFD.glob("*.paf.gz")):
    s = f.name.replace(".paf.gz", "")
    try: hits[s] = read_paf(f)
    except pd.errors.EmptyDataError: hits[s] = pd.DataFrame(columns=["q", "ql", "ident", "ident_estrita", "refcov", "t"])
print("bibliotecas com PAF:", len(hits))

def classify(s, ident, cov, lmin, lmax, col="ident"):
    h = hits[s]
    h = h[(h.ql >= lmin) & (h.ql <= lmax) & (h[col] >= ident) & (h.refcov >= cov)]
    g = a2g.reindex(h.t.values)["Genero"].dropna()
    return g.value_counts()

def table(ident, cov, lmin, lmax, samples, col="ident"):
    cols = {}
    for s in samples:
        cols[s] = classify(s, ident, cov, lmin, lmax, col)
    return pd.DataFrame(cols).fillna(0)
