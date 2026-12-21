"""Linhagem de sete níveis (domínio, super-reino, filo, classe, ordem, família, género) de cada acessão da base NCBI do wf-16s,
a partir do taxdump em refs/taxonomy. É o formato da tabela de contagens do wf-16s (primeiro campo "Bacteria", segundo "Pseudomonadati")."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import edna as E

NIVEIS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus"]
CACHE = E.OUT / "acc2linhagem.tsv"


def construir():
    R = E.ROOT / "refs"
    parent, rank = {}, {}
    for l in open(R / "taxonomy" / "nodes.dmp"):
        p = l.split("\t|\t")
        parent[p[0]] = p[1]; rank[p[0]] = p[2]
    a = pd.read_csv(R / "ref2taxid.targloci.tsv", sep="\t", header=None, names=["acc", "taxid"], dtype=str)
    merged = {l.split("\t|\t")[0]: l.split("\t|\t")[1].split("\t")[0] for l in open(R / "taxonomy" / "merged.dmp")}
    ids = {}
    cache = {}

    def sobe(t):
        if t in cache:
            return cache[t]
        t0, out = t, {}
        t = merged.get(t, t)
        while t in parent:
            r = rank[t]
            if r in NIVEIS:
                out.setdefault(r, t)
            if parent[t] == t:
                break
            t = parent[t]
        cache[t0] = out
        return out
    lin = {t: sobe(t) for t in set(a.taxid)}
    precisa = {v for d in lin.values() for v in d.values()}
    nomes = {}
    for l in open(R / "taxonomy" / "names.dmp"):
        p = l.split("\t|\t")
        if p[0] in precisa and "scientific name" in l:
            nomes[p[0]] = p[1]
    def linhagem(d):
        """Nível em falta = nome do nível acima + "_Incertae_sedis", como o wf-16s."""
        out = []
        for n in NIVEIS:
            nome = nomes.get(d.get(n))
            out.append(nome if nome else f"{out[-1].removesuffix('_Incertae_sedis')}_Incertae_sedis")
        return ";".join(out)
    a["Linhagem"] = [linhagem(lin[t]) if "genus" in lin[t] else None for t in a.taxid]
    a[["acc", "Linhagem"]].to_csv(CACHE, sep="\t", index=False)


def carregar():
    if not CACHE.exists():
        construir()
    return pd.read_csv(CACHE, sep="\t", dtype=str).dropna().drop_duplicates("acc").set_index("acc")["Linhagem"]


if __name__ == "__main__":
    # verificação contra a tabela do wf-16s: as linhagens dos géneros comuns têm de ser iguais
    L = carregar()
    wf = [i for i in E.load_counts(E.COURSE / "epi2me_results" / "abundance_table_genus_25_26.tsv").index if not i.startswith("Unclassified")]
    por_genero = {}
    for l in L.unique():
        por_genero.setdefault(l.split(";")[-1], set()).add(l)
    iguais = sum(i in por_genero.get(i.split(";")[-1], ()) for i in wf)
    print(f"linhagens do wf-16s reproduzidas pelo taxdump: {iguais} de {len(wf)}")
    for i in wf:
        if i not in por_genero.get(i.split(";")[-1], ()):
            print("  wf:", i, "| taxdump:", por_genero.get(i.split(";")[-1]))
