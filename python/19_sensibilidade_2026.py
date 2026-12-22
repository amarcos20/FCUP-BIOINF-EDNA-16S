"""Sensibilidade das bibliotecas de 2026 (não altera a análise principal nem os metadados).

1. Possível troca dos barcodes 07 e 08: a biblioteca 08 (SJ5 20 ng, Jardim) tem composição próxima das de floresta. Repete-se a
   PERMANOVA do solo com os rótulos originais e com os dois barcodes trocados. A hipótese nasceu destes mesmos dados, por isso o p
   com rótulos trocados NÃO serve de prova: só o registo de laboratório a confirma.
2. Exclusões do guião do curso (exclusoes_qc.R: barcodes 02, 04, 05 e 07 de 2026) em vez do mínimo de MIN_RETIDAS leituras.

Saídas: sensibilidade_bc07_bc08.tsv e sensibilidade_exclusoes_curso.tsv."""
import itertools
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import edna as E

B7, B8 = "barcode07_2026", "barcode08_2026"
meta = E.load_metadata().set_index("Barcode")
raw = E.load_counts()
filt = E.filter_counts(raw)


def permanova_exata(D, g):
    """PERMANOVA com todas as atribuições possíveis dos rótulos (dois grupos): p exato e lugar da divisão verdadeira."""
    g = np.asarray(g)
    n, n1 = len(g), int((g == "Floresta").sum())
    d2 = D.values ** 2
    sst = d2.sum() / 2 / n

    def ssw(m):
        return sum(d2[np.ix_(i, i)].sum() / 2 / len(i) for i in (np.where(m)[0], np.where(~m)[0]))
    s0 = ssw(g == "Floresta")
    todas = np.array([ssw(np.isin(np.arange(n), i)) for i in itertools.combinations(range(n), n1)])
    return dict(n=n, Floresta=n1, Jardim=n - n1, R2=1 - s0 / sst, F=(sst - s0) / (s0 / (n - 2)), p_exato=float((todas <= s0 + 1e-12).mean()),
                atribuicoes_melhores=int((todas < s0 - 1e-12).sum()), atribuicoes=len(todas))


def linhas(rotulos, m, bcs):
    m = m.loc[bcs]
    D = E.distance_matrix(filt[bcs], "bray")
    ident = m.Ano.astype(str) + "_" + m.Amostra
    ret = filt[bcs].sum()
    melhor = list(ret.groupby(ident).idxmax())          # uma por amostra: a de maior profundidade
    return [dict(rotulos=rotulos, conjunto=nome, **permanova_exata(D.loc[b, b], m.loc[b, "Solo"].astype(str)))
            for nome, b in (("todas as bibliotecas", bcs), ("uma biblioteca por amostra", melhor))]


uteis = E.bibliotecas_uteis(raw, meta)
trocado = meta.copy()
trocado["Solo"] = trocado["Solo"].astype(str)
cols = ["Amostra", "Solo", "Biblioteca"]
trocado.loc[[B7, B8], cols] = trocado.loc[[B8, B7], cols].values
res = pd.DataFrame(linhas("originais", meta, uteis) + linhas("07 e 08 trocados", trocado, uteis))
res.insert(0, "tipo", "PERMANOVA solo")
D = E.distance_matrix(filt[uteis], "bray")[B8].drop(B8).sort_values()
dist = pd.DataFrame(dict(tipo=f"Bray-Curtis a {B8}", barcode=D.index, biblioteca=[f"{meta.Ano[b]} {meta.Biblioteca[b]}" for b in D.index],
                         solo=[str(meta.Solo[b]) for b in D.index], bray=D.values))
t = pd.concat([res, dist], ignore_index=True)
for c in ("n", "Floresta", "Jardim", "atribuicoes_melhores", "atribuicoes"):
    t[c] = t[c].astype("Int64")
t.to_csv(E.TAB / "sensibilidade_bc07_bc08.tsv", sep="\t", index=False, float_format="%.4f")
print(res.round(4).to_string(), "\n", dist.round(3).to_string())

# ---- exclusões do curso
excl = re.findall(r'"(barcode\d+_\d{4})"', (E.COURSE / "exclusoes_qc.R").read_text(encoding="utf-8"))
curso = [b for b in E.bibliotecas_uteis(raw, meta, minimo=1) if b not in excl]
s = pd.DataFrame([dict(regra=r, **x) for r, b in ((f">= {E.MIN_RETIDAS} leituras retidas", uteis), ("exclusoes_qc.R do curso", curso)) for x in linhas("originais", meta, b)])
s.drop(columns="rotulos").assign(bibliotecas_2026=[", ".join(x[7:9] for x in b if x.endswith("2026")) for b in (uteis, uteis, curso, curso)]) \
    .to_csv(E.TAB / "sensibilidade_exclusoes_curso.tsv", sep="\t", index=False, float_format="%.4f")
print("\n", s.round(4).to_string())
