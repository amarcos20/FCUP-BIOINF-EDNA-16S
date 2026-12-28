"""Sensibilidade das bibliotecas de 2026 (não altera a análise principal nem os metadados).

1. Barcodes 07 e 08. A análise principal usa os rótulos corrigidos (07 = SJ5 20 ng, jardim; 08 = SF4 20 ng, floresta; ver
   TROCA_BARCODES_2026 em edna.py). Aqui repete-se a PERMANOVA com os rótulos originais do curso, para ver se a conclusão depende
   da correção. A suspeita nasceu destes mesmos dados, por isso o p com os rótulos corrigidos não serve de prova da troca.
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

B8 = "barcode08_2026"
meta = E.load_metadata().set_index("Barcode")                                  # corrigidos: a análise principal
originais = E.load_metadata(rotulos_originais=True).set_index("Barcode")       # como no ficheiro do curso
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


def ano_exato(m, bcs):
    """PERMANOVA do ano com uma biblioteca por amostra, por enumeração de todas as divisões possíveis."""
    g = np.where(m.loc[bcs, "Ano"] == 2026, "Floresta", "Jardim")      # a função só precisa de dois grupos
    x = permanova_exata(E.distance_matrix(filt[bcs], "bray").loc[bcs, bcs], g)
    return dict(n=x["n"], R2=x["R2"], F=x["F"], p_exato=x["p_exato"], atribuicoes_melhores=x["atribuicoes_melhores"], atribuicoes=x["atribuicoes"])


def permdisp_exato(m, bcs):
    """PERMDISP com todas as atribuições dos rótulos (as distâncias ao centroide ficam fixas, como em edna.permdisp)."""
    d2 = E.distance_matrix(filt[bcs], "bray").loc[bcs, bcs].values ** 2
    g = (m.loc[bcs, "Solo"].astype(str) == "Floresta").values
    n = len(g); dist = np.zeros(n)
    for k in (True, False):
        i = np.where(g == k)[0]; b = d2[np.ix_(i, i)]
        dist[i] = np.sqrt(np.abs(b.mean(1) - b.mean() / 2))

    def F(x):
        a, b = dist[x], dist[~x]
        ssw = ((a - a.mean()) ** 2).sum() + ((b - b.mean()) ** 2).sum()
        return (len(a) * (a.mean() - dist.mean()) ** 2 + len(b) * (b.mean() - dist.mean()) ** 2) / (ssw / (n - 2))
    f0 = F(g)
    p = np.mean([F(np.isin(np.arange(n), i)) >= f0 - 1e-12 for i in itertools.combinations(range(n), int(g.sum()))])
    return dict(n=n, F=f0, p_exato=float(p), centroide_floresta=dist[g].mean(), centroide_jardim=dist[~g].mean())


def linhas(rotulos, m, bcs):
    m = m.loc[bcs]
    D = E.distance_matrix(filt[bcs], "bray")
    ident = m.Ano.astype(str) + "_" + m.Amostra
    ret = filt[bcs].sum()
    melhor = list(ret.groupby(ident).idxmax())          # uma por amostra: a de maior profundidade
    return [dict(rotulos=rotulos, conjunto=nome, **permanova_exata(D.loc[b, b], m.loc[b, "Solo"].astype(str)))
            for nome, b in (("todas as bibliotecas", bcs), ("uma biblioteca por amostra", melhor))]


uteis = E.bibliotecas_uteis(raw, meta)
res = pd.DataFrame(linhas("corrigidos (análise principal)", meta, uteis) + linhas("originais (sensibilidade)", originais, uteis))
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
s = pd.DataFrame([dict(regra=r, **x) for r, b in ((f">= {E.MIN_RETIDAS} leituras retidas", uteis), ("exclusoes_qc.R do curso", curso)) for x in linhas("corrigidos", meta, b)])
s.drop(columns="rotulos").assign(bibliotecas_2026=[", ".join(x[7:9] for x in b if x.endswith("2026")) for b in (uteis, uteis, curso, curso)]) \
    .to_csv(E.TAB / "sensibilidade_exclusoes_curso.tsv", sep="\t", index=False, float_format="%.4f")
print("\n", s.round(4).to_string())

# ---- quadro da análise principal (Tabela 1 do artigo): PERMANOVA e PERMDISP exatos, uma biblioteca por amostra
ret = filt[uteis].sum()
melhor = list(ret.groupby(meta.loc[uteis, "ID_amostra"]).idxmax())
so25 = [b for b in melhor if meta.Ano[b] == 2025]
q = [dict(conjunto=nome, teste="PERMANOVA solo", **permanova_exata(E.distance_matrix(filt[b], "bray").loc[b, b], meta.loc[b, "Solo"].astype(str)))
     for nome, b in (("2025", so25), ("2025 + 2026", melhor))]
q += [dict(conjunto=nome, teste="PERMDISP solo", **permdisp_exato(meta, b)) for nome, b in (("2025", so25), ("2025 + 2026", melhor))]
q += [dict(conjunto="2025 + 2026", teste="PERMANOVA ano", **ano_exato(meta, melhor))]
q = pd.DataFrame(q)
for c in ("Floresta", "Jardim", "atribuicoes_melhores", "atribuicoes"):
    q[c] = q[c].astype("Int64")
q.to_csv(E.TAB / "tabela1_testes_exatos.tsv", sep="\t", index=False, float_format="%.4f")
print("\n", q.round(4).to_string())
