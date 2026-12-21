"""Tabela de contagens por género para a variante "leituras aparadas, janela 1300-1600 pb" (Fase 2).
Mesmo formato da tabela do wf-16s (linhagem de sete níveis x biblioteca, linha "Unclassified"), para correr o downstream atual sem o alterar.
Parâmetros iguais aos de referência, exceto as leituras (aparadas com o Porechop) e a janela: identidade 95 %, cobertura 90 %,
minimap2, base NCBI do wf-16s. As leituras sem alinhamento aceite entram em "Unclassified".
Saída: results/variantes/<nome>/contagens_genero.tsv"""
import os
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
os.environ.setdefault("EDNA_VARIANTE", "aparada_1300_1600")
import edna as E
import lineage
import upstream as U

LMIN, LMAX, IDENT, COV = 1300, 1600, 95, 90
ref = E.load_counts(E.COURSE / "epi2me_results" / "abundance_table_genus_25_26.tsv")
libs = list(ref.columns)
lin = lineage.carregar()
lens = pd.read_csv(E.ROOT / "results" / "upstream" / "aparado" / "lengths.tsv", sep="\t", header=None, names=["s", "id", "len"])
cols = {}
for s in libs:
    h = U.read_paf(E.OUT / "paf_aparado" / f"{s}.paf.gz")
    h = h[(h.ql >= LMIN) & (h.ql <= LMAX) & (h.ident >= IDENT) & (h.refcov >= COV)]
    c = lin.reindex(h.t.values).dropna().value_counts()
    n_janela = int(((lens[lens.s == s]["len"] >= LMIN) & (lens[lens.s == s]["len"] <= LMAX)).sum())
    c["Unclassified;Unknown;Unknown;Unknown;Unknown;Unknown;Unknown"] = max(n_janela - int(c.sum()), 0)
    cols[s] = c
t = pd.DataFrame(cols).fillna(0).astype(int)
t.index.name = "tax"
t.to_csv(E.SAIDA / "contagens_genero.tsv", sep="\t")
print(f"{t.shape[0]} linhas, {t.shape[1]} bibliotecas; total de leituras na janela: {int(t.sum().sum())}")
print(t.sum().rename("leituras").to_frame().T.to_string())
