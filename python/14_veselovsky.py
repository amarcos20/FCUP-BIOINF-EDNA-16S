"""Fase 3, passos 3-6: dados de Veselovsky et al. 2025 (PRJNA1190309) reprocessados com os parâmetros de referência
(leituras brutas, 800-2000 pb, identidade 95 %, cobertura 90 %, género, >= 2 leituras, minimap2, base NCBI do wf-16s),
sobre 6 500 leituras brutas por biblioteca (python/13_veselovsky_subamostra.py), e comparados com as nossas seis bibliotecas de solo de 2025.
Nunca se juntam as amostras deles e as nossas numa mesma PERMANOVA.

Saídas em results/python/tables/:
  V1_subamostragem.tsv  uma linha por sorteio (3 contra 3, 4 contra 4, ...)
  V2_resumo.tsv         resumo dos sorteios e comparação com a nossa separação
  V3_bibliotecas.tsv    por biblioteca: leituras, % na janela, % classificadas, identidade, riqueza, Shannon
  V4_filos.tsv          composição por filo, por solo
  V5_completo.tsv       análise dos dados deles completos (PERMANOVA, PERMDISP, alfa)
  V6_identidade.tsv     histograma da identidade da melhor correspondência
  V7_contagens_ves.tsv  contagens por género (para o NMDS em R: analysis/veselovsky.R)"""
import gzip
import sys
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial.distance import pdist, squareform

sys.path.insert(0, str(Path(__file__).parent))
import edna as E
import upstream as U

N = 6500
NSORT = 1000
SEMENTE = 2026
LMIN, LMAX, IDENT, COV, MINABUND = 800, 2000, 95, 90, 2
VES = E.ROOT / "results" / "veselovsky" / f"sub{N}"
NOSSAS = E.ROOT / "results" / "upstream" / f"sub{N}"

amostras = pd.read_csv(E.TAB / "V0_amostras.tsv", sep="\t").set_index("alias")
ALIAS = list(amostras.index)
g_ncbi, f_ncbi = U.mapa_ncbi()
filo_de = pd.DataFrame({"g": g_ncbi, "f": f_ncbi}).dropna().drop_duplicates("g").set_index("g")["f"].to_dict()
meta = E.load_metadata().set_index("Barcode")


def comprimentos(pasta, libs):
    out = {}
    for s in libs:
        with gzip.open(pasta / f"{s}.fastq.gz", "rt") as h:
            out[s] = np.array([len(l.rstrip("\n")) for i, l in enumerate(h) if i % 4 == 1])
    return out


def processar(pasta_fastq, pasta_paf, libs):
    """Devolve (contagens género x biblioteca antes do filtro, métricas por biblioteca, hits)."""
    hits = U.ler_pafs(pasta_paf, libs)
    comp = comprimentos(pasta_fastq, libs)
    tab = U.tabela_paf(hits, g_ncbi, IDENT, COV, LMIN, LMAX)
    linhas = []
    for s in libs:
        v = comp[s]
        h = hits[s]
        h = h[(h.ql >= LMIN) & (h.ql <= LMAX)]
        f = E.filter_counts(tab[[s]], MINABUND, 0.0, False)
        al = E.alpha_table(f[s].to_frame()) if f[s].sum() > 0 else None
        linhas.append(dict(biblioteca=s, leituras=len(v), pct_janela=100 * ((v >= LMIN) & (v <= LMAX)).mean(),
                           pct_classificadas=100 * tab[s].sum() / len(v), ident_mediana=float(h.ident.median()) if len(h) else np.nan,
                           pct_alinhadas_ident_ge95=100 * float((h.ident >= IDENT).mean()) if len(h) else np.nan,
                           generos=int((f[s] > 0).sum()), riqueza=float(al.Riqueza.iloc[0]) if al is not None else np.nan,
                           shannon=float(al.Shannon.iloc[0]) if al is not None else np.nan))
    return tab, pd.DataFrame(linhas).set_index("biblioteca"), hits


# ------------------------------------------------------------------ dados
tab_v, met_v, hits_v = processar(VES, E.OUT / f"paf_ves{N}", ALIAS)
tab_n, met_n, hits_n = processar(NOSSAS, E.OUT / f"paf_nossas{N}", U.SOLO25)
met_v = met_v.join(amostras[["solo", "variante", "profundidade", "unidade", "replica"]])
met_v.insert(0, "conjunto", "Veselovsky 2025")
met_n = met_n.join(meta.loc[U.SOLO25, ["Solo", "Amostra"]].rename(columns={"Solo": "solo", "Amostra": "variante"}).astype(str))
met_n.insert(0, "conjunto", "nosso 2025")
pd.concat([met_v, met_n]).to_csv(E.TAB / "V3_bibliotecas.tsv", sep="\t", float_format="%.3f")

fv = E.filter_counts(tab_v, MINABUND, 0.0, False)
fn = E.filter_counts(tab_n, MINABUND, 0.0, False)
fv.to_csv(E.TAB / "V7_contagens_ves.tsv", sep="\t")
assert (fv.sum() > 0).all(), "há bibliotecas deles sem leituras retidas"
P_v = (fv / fv.sum()).T                      # bibliotecas x géneros (proporções)

# identidade da melhor correspondência (alinhamentos dentro da janela)
bins = np.arange(60, 100.5, 1)
hist = {}
for nome, hs in (("Veselovsky 2025", hits_v), ("nosso 2025", hits_n)):
    v = pd.concat([h[(h.ql >= LMIN) & (h.ql <= LMAX)].ident for h in hs.values()])
    hist[nome] = np.histogram(v.dropna(), bins=bins)[0] / v.notna().sum()
pd.DataFrame(hist, index=bins[:-1]).rename_axis("identidade_min").to_csv(E.TAB / "V6_identidade.tsv", sep="\t", float_format="%.5f")

# composição por filo e solo
rel_v = 100 * fv / fv.sum()
filo_v = rel_v.groupby(pd.Series(rel_v.index).map(filo_de).fillna("sem filo").values).sum()
rel_n = 100 * fn / fn.sum()
filo_n = rel_n.groupby(pd.Series(rel_n.index).map(filo_de).fillna("sem filo").values).sum()
comp = {}
for solo, d in amostras.groupby("solo"):
    comp[f"Veselovsky: {solo}"] = filo_v[d.index].mean(axis=1)
for solo in ("Floresta", "Jardim"):
    cols = [b for b in U.SOLO25 if str(meta.loc[b, "Solo"]) == solo]
    comp[f"nosso: {solo}"] = filo_n[cols].mean(axis=1)
comp = pd.DataFrame(comp).fillna(0)
comp = comp.loc[comp.mean(axis=1).sort_values(ascending=False).index]
comp.rename_axis("filo").to_csv(E.TAB / "V4_filos.tsv", sep="\t", float_format="%.3f")


# ------------------------------------------------------------------ teste exato para n contra n
_Z = {}


def indicadores(n):
    """Todas as formas de escolher as n bibliotecas do primeiro grupo entre 2n; a primeira linha é a divisão verdadeira (0..n-1)."""
    if n not in _Z:
        idx = np.array(list(combinations(range(2 * n), n)))
        Z = np.zeros((len(idx), 2 * n))
        Z[np.arange(len(idx))[:, None], idx] = 1
        _Z[n] = Z
    return _Z[n]


def teste_nn(D2, n):
    """PERMANOVA de um fator, dois grupos de n; teste exato sobre as C(2n, n) atribuições (cada partição conta duas vezes).
    Devolve R2, ómega-quadrado, F, p exato e se a divisão verdadeira é a melhor partição."""
    Z = indicadores(n); W = 1 - Z
    sst = D2.sum() / 2 / (2 * n)
    ssw = (np.einsum("mi,ij,mj->m", Z, D2, Z) + np.einsum("mi,ij,mj->m", W, D2, W)) / 2 / n
    F = (sst - ssw) / (ssw / (2 * n - 2))
    msw = ssw[0] / (2 * n - 2)
    return dict(R2=(sst - ssw[0]) / sst, omega2=((sst - ssw[0]) - msw) / (sst + msw), F=F[0],
                p_exato=float((F >= F[0] - 1e-9).mean()), melhor_particao=bool(F[0] >= F.max() - 1e-9))


def d2_de(P, libs):
    return squareform(pdist(P.loc[libs].values, "braycurtis")) ** 2


# ------------------------------------------------------------------ nossa separação (2025, 3 contra 3)
cols_f = [b for b in U.SOLO25 if str(meta.loc[b, "Solo"]) == "Floresta"]
cols_j = [b for b in U.SOLO25 if str(meta.loc[b, "Solo"]) == "Jardim"]
P_n = (fn / fn.sum()).T
nossa = teste_nn(d2_de(P_n, cols_f + cols_j), 3)
print("nossa separação (subamostra de 6 500 leituras):", {k: round(v, 3) if isinstance(v, float) else v for k, v in nossa.items()})

# ------------------------------------------------------------------ sorteios
rng = np.random.default_rng(SEMENTE)
SOLOS = ["Black leached", "Permafrost meadow black", "Gray"]
raso = lambda d: d[d.profundidade.isin(["0-10 cm", "0-25 cm"])]
rows = []


def unidades(solo, modo):
    d = amostras[amostras.solo == solo]
    if modo == "0-10 cm":
        d = raso(d)
    return {u: list(g.index) for u, g in d.groupby("unidade")}


def sortear(tipo, comp_nome, solo_a, solo_b, n, modo):
    """NSORT sorteios (ou todos, se forem menos) de n unidades independentes por grupo; uma biblioteca por unidade."""
    ua, ub = unidades(solo_a, modo), unidades(solo_b, modo)
    if tipo == "dentro do solo":
        if len(ua) < 2 * n:
            return
        total = comb(len(ua), 2 * n) * comb(2 * n, n) // 2
    else:
        if len(ua) < n or len(ub) < n:
            return
        total = comb(len(ua), n) * comb(len(ub), n)
    for k in range(min(NSORT, total)):
        if tipo == "dentro do solo":
            esc = rng.choice(list(ua), 2 * n, replace=False)
            ga, gb = list(esc[:n]), list(esc[n:])           # divisão arbitrária de unidades do mesmo solo
            libs_a = [rng.choice(ua[u]) for u in ga]; libs_b = [rng.choice(ua[u]) for u in gb]
        else:
            ga = rng.choice(list(ua), n, replace=False); gb = rng.choice(list(ub), n, replace=False)
            libs_a = [rng.choice(ua[u]) for u in ga]; libs_b = [rng.choice(ub[u]) for u in gb]
        r = teste_nn(d2_de(P_v, libs_a + libs_b), n)
        rows.append(dict(tipo=tipo, comparacao=comp_nome, solo_a=solo_a, solo_b=solo_b, n=n, modo=modo, sorteio=k,
                         bibliotecas_a=",".join(x.replace("_ONT", "") for x in libs_a), bibliotecas_b=",".join(x.replace("_ONT", "") for x in libs_b), **r))


for modo in ("todas as profundidades", "0-10 cm"):
    for n in (3, 4, 5, 6):
        for a, b in combinations(SOLOS, 2):
            sortear("entre solos", f"{a} vs {b}", a, b, n, modo)
        for s in SOLOS:
            sortear("dentro do solo", f"{s} (divisão arbitrária)", s, s, n, modo)
V1 = pd.DataFrame(rows)
V1.to_csv(E.TAB / "V1_subamostragem.tsv", sep="\t", index=False, float_format="%.5f")

# ------------------------------------------------------------------ resumo
res = []
for chave, d in V1.groupby(["tipo", "comparacao", "n", "modo"]):
    tipo, comp_nome, n, modo = chave
    res.append(dict(tipo=tipo, comparacao=comp_nome, n=n, modo=modo, sorteios=len(d),
                    pct_melhor_particao=100 * d.melhor_particao.mean(), pct_esperado_ao_acaso=100 * 2 / comb(2 * n, n),
                    R2_mediana=d.R2.median(), R2_p25=d.R2.quantile(.25), R2_p75=d.R2.quantile(.75),
                    omega2_mediana=d.omega2.median(), omega2_p25=d.omega2.quantile(.25), omega2_p75=d.omega2.quantile(.75),
                    p_exato_mediano=d.p_exato.median(),
                    pct_sorteios_R2_ge_nossa=100 * (d.R2 >= nossa["R2"] - 1e-9).mean() if n == 3 else np.nan,
                    pct_sorteios_omega2_ge_nossa=100 * (d.omega2 >= nossa["omega2"] - 1e-9).mean() if n == 3 else np.nan,
                    nossa_R2=nossa["R2"] if n == 3 else np.nan, nossa_omega2=nossa["omega2"] if n == 3 else np.nan))
V2 = pd.DataFrame(res)
V2.to_csv(E.TAB / "V2_resumo.tsv", sep="\t", index=False, float_format="%.4f")

# ------------------------------------------------------------------ dados deles completos
rows = []
D = E.distance_matrix(fv, "bray")
for fator, nome in (("solo", "solo"), ("profundidade", "profundidade")):
    g = amostras.loc[D.index, fator].values
    pm = E.permanova(D, g, 4999)
    rows.append(dict(analise=f"PERMANOVA {nome}, 48 bibliotecas (há pseudo-replicação)", R2=pm["R2"], F=pm["F"], p=pm["p"], n=pm["n"]))
um = amostras.reset_index().sort_values("profundidade").drop_duplicates("unidade")   # uma biblioteca por unidade independente (a mais superficial)
Du = D.loc[um.alias, um.alias]
pm = E.permanova(Du, um.solo.values, 4999)
rows.append(dict(analise="PERMANOVA solo, uma biblioteca por unidade independente", R2=pm["R2"], F=pm["F"], p=pm["p"], n=pm["n"]))
pd_ = E.permdisp(D, amostras.loc[D.index, "solo"].values, 4999)
rows.append(dict(analise="PERMDISP solo, 48 bibliotecas", F=pd_["F"], p=pd_["p"], n=len(D)))
for a, b in combinations(SOLOS, 2):
    ids = [i for i in D.index if amostras.loc[i, "solo"] in (a, b)]
    pm = E.permanova(D.loc[ids, ids], amostras.loc[ids, "solo"].values, 4999)
    rows.append(dict(analise=f"PERMANOVA {a} vs {b}, todas as bibliotecas", R2=pm["R2"], F=pm["F"], p=pm["p"], n=pm["n"]))
alfa = E.alpha_table(fv).join(amostras[["solo", "profundidade"]])
for m in ("Riqueza", "Shannon"):
    grupos = [alfa[alfa.solo == s][m].astype(float).values for s in SOLOS]
    kw = stats.kruskal(*grupos)
    rows.append(dict(analise=f"alfa {m}, Kruskal-Wallis entre solos ({'; '.join(f'{s}: {np.mean(g):.2f}' for s, g in zip(SOLOS, grupos))})", F=kw.statistic, p=kw.pvalue, n=len(alfa)))
pd.DataFrame(rows).to_csv(E.TAB / "V5_completo.tsv", sep="\t", index=False, float_format="%.5f")

pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 80)
print("\nBIBLIOTECAS (médias): ")
print(pd.concat([met_v, met_n]).groupby("conjunto")[["leituras", "pct_janela", "pct_classificadas", "ident_mediana", "pct_alinhadas_ident_ge95", "generos", "shannon"]].mean().round(2).to_string())
print("\nDADOS COMPLETOS DELES:\n", pd.DataFrame(rows).round(4).to_string())
print("\nRESUMO (n = 3, todas as profundidades):\n", V2[(V2.n == 3) & (V2.modo == "todas as profundidades")][["tipo", "comparacao", "sorteios", "pct_melhor_particao", "pct_esperado_ao_acaso", "R2_mediana", "omega2_mediana", "pct_sorteios_R2_ge_nossa"]].round(3).to_string())
