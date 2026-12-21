"""Prepara a base NCBI do wf-16s para o Emu: atualiza taxids fundidos (merged.dmp) e retira os apagados (delnodes.dmp)."""
import sys
from pathlib import Path

R = Path(sys.argv[1]); O = Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
merged = dict(l.split("\t|\t")[0:2] for l in open(R / "taxonomy/merged.dmp"))
merged = {k: v.split("\t")[0] for k, v in merged.items()}
nodes, rank, parent = set(), {}, {}
for l in open(R / "taxonomy/nodes.dmp"):
    p = l.split("\t|\t")
    nodes.add(p[0]); parent[p[0]] = p[1]; rank[p[0]] = p[2]
OK = {"species", "genus", "family", "order", "class", "phylum", "clade", "superkingdom"}


def para_rank_aceite(t):
    """Sobe de estirpes, subespécies, 'no rank' etc. até ao primeiro nível que o Emu aceita (como ele exige)."""
    while t in rank and rank[t] not in OK and parent[t] != t:
        t = parent[t]
    return t if rank.get(t) in OK else None
n = fundidos = perdidos = 0
keep = {}
with open(R / "ref2taxid.targloci.tsv") as f:
    for l in f:
        acc, tid = l.rstrip("\n").split("\t")[:2]
        n += 1
        if tid not in nodes and tid in merged:
            tid = merged[tid]; fundidos += 1
        tid = para_rank_aceite(tid) if tid in nodes else None
        if tid is None:
            perdidos += 1; continue
        keep[acc] = tid
with open(O / "seq2tax.tsv", "w") as o:
    for a, t in keep.items():
        o.write(f"{a}\t{t}\n")
with open(R / "ncbi_targeted_loci_16s_18s.fna") as f, open(O / "ref.fna", "w") as o:
    ok = False
    for l in f:
        if l.startswith(">"):
            ok = l[1:].split()[0] in keep
        if ok:
            o.write(l)
print(f"sequências {n}; taxids fundidos {fundidos}; sem taxid {perdidos}; mantidas {len(keep)}")
