"""Gera uma tabela de contagens por cada escolha de análise, para o R testar quais das conclusões se mantêm.
Saída: results/python/tables/cenarios.tsv.gz (formato longo)."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import edna as E
from paflib import a2g, hits, table

meta = E.load_metadata().set_index("Barcode")
raw = E.load_counts()
soil = [b for b in meta.index if str(meta.loc[b, "Solo"]) in ("Floresta", "Jardim")]
out = []


def add(c, familia, cenario, nivel, filo_de):
    """c: táxons x bibliotecas; filo_de: função que dá o filo de um táxon."""
    c = c[[b for b in soil if b in c.columns]]
    long = c.rename_axis("taxon").reset_index().melt("taxon", var_name="barcode", value_name="n")
    long = long[long.n > 0]
    out.append(long.assign(familia=familia, cenario=cenario, nivel=nivel, filo=[filo_de(t) for t in long.taxon]))


def filo_linhagem(t):
    return t.split(";")[2]


# referência: parâmetros da aula
add(E.filter_counts(raw), "referencia", "parâmetros da aula", "Genero", filo_linhagem)

for nome, kw in {"sem filtro": dict(min_abund=1), "≥5 leituras": dict(min_abund=5), "≥10 leituras": dict(min_abund=10),
                 "≥0,1 % da biblioteca": dict(min_abund=1, min_rel=0.001), "≥1 % da biblioteca": dict(min_abund=1, min_rel=0.01)}.items():
    add(E.filter_counts(raw, **kw), "filtro de abundância", nome, "Genero", filo_linhagem)

for nivel in ("Filo", "Classe", "Ordem", "Familia"):
    add(E.collapse(E.filter_counts(raw), nivel), "nível taxonómico", nivel, nivel, filo_linhagem)

# upstream com outros limiares, a partir dos PAF
filos = a2g.dropna(subset=["Genero"]).drop_duplicates("Genero").set_index("Genero")["Filo"].fillna("?").to_dict()
grelha = [("identidade e cobertura", f"identidade {i} %, cobertura {c} %", i, c, 800, 2000, "ident")
          for i in (80, 85, 90, 92, 95, 97, 99) for c in (50, 70, 90)]
grelha += [("janela de comprimento", f"{a}-{b} pb", 95, 90, a, b, "ident") for a, b in ((1000, 1500), (1200, 1700), (0, 10**6))]
grelha += [("definição de identidade", f"com indels, {i} %", i, 90, 800, 2000, "ident_estrita") for i in (80, 85, 90, 95)]
amostras = [b for b in soil if b in hits]
if not amostras:
    sys.exit("Faltam os PAF em results/python/paf. Corre 'make paf'.")
for familia, nome, ident, cov, lmin, lmax, col in grelha:
    t = table(ident, cov, lmin, lmax, amostras, col)
    add(t.where(t >= 2, 0), familia, nome, "Genero", lambda g: filos.get(g, "?"))

df = pd.concat(out, ignore_index=True)[["familia", "cenario", "nivel", "barcode", "taxon", "filo", "n"]]
df.to_csv(E.TAB / "cenarios.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
print(df.groupby("familia").cenario.nunique().to_string())
