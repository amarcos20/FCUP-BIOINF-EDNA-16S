"""Fase 2: compara o downstream de referência (results/python/tables) com o da variante aparada, janela 1300-1600 pb
(results/variantes/aparada_1300_1600/tables). Escreve a tabela de estatísticas lado a lado e a das conclusões
(se mudam ou não), em results/variantes/aparada_1300_1600/.
Cuidado: a referência usa a tabela de contagens do wf-16s e a variante usa a reclassificação a partir dos PAF; as duas diferem em 0,1-0,5 %
(S0_validacao_minimap_vs_wf.tsv), por isso diferenças dessa ordem não são efeito da janela."""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
NOME = os.environ.get("EDNA_VARIANTE", "aparada_1300_1600")
R = ROOT / "results" / "python" / "tables"
V = ROOT / "results" / "variantes" / NOME / "tables"
out = ROOT / "results" / "variantes" / NOME

kr, kv = json.load(open(R / "chave.json")), json.load(open(V / "chave.json"))
tsv = lambda d, f, **k: pd.read_csv(d / f, sep="\t", **k)
rows = []


def par(nome, a, b, grupo):
    rows.append(dict(grupo=grupo, estatistica=nome, referencia=a, aparada_1300_1600=b,
                     diferenca=(b - a) if isinstance(a, (int, float)) and isinstance(b, (int, float)) else np.nan))


# ---- testes de hipóteses e distâncias (chave.json)
for k, nome in (("permanova_solo_2025_bray_genero", "PERMANOVA solo, 2025 (n = 6)"), ("permanova_solo_todas", "PERMANOVA solo, 10 bibliotecas"),
                ("permanova_ano_todas", "PERMANOVA ano, 10 bibliotecas"), ("permanova_solo_sem_pseudorep", f"PERMANOVA solo, uma biblioteca por amostra (n = {kr['n_sem_pseudorep']})"),
                ("permanova_ano_sem_pseudorep", f"PERMANOVA ano, uma biblioteca por amostra (n = {kr['n_sem_pseudorep']})")):
    par(f"{nome}: R2", kr[k]["R2"], kv[k]["R2"], "PERMANOVA"); par(f"{nome}: p", kr[k]["p"], kv[k]["p"], "PERMANOVA")
par("ANOSIM solo 2025: R", kr["anosim_solo_2025"]["R"], kv["anosim_solo_2025"]["R"], "ANOSIM")
par("ANOSIM solo 2025: p", kr["anosim_solo_2025"]["p"], kv["anosim_solo_2025"]["p"], "ANOSIM")
par("PERMDISP solo 2025: F", kr["permdisp_solo_2025"]["F"], kv["permdisp_solo_2025"]["F"], "PERMDISP")
par("PERMDISP solo 2025: p", kr["permdisp_solo_2025"]["p"], kv["permdisp_solo_2025"]["p"], "PERMDISP")
for k in ("mantel_2025",):
    par("Mantel (geografia x Bray): r", kr[k]["r_spearman"], kv[k]["r_spearman"], "Mantel"); par("Mantel: p", kr[k]["p"], kv[k]["p"], "Mantel")
for k in ("bray_intra_ano", "bray_entre_anos", "bray_medio_entre_solos_2025", "replica_tecnica_SJ4_bray", "jaccard_generos_entre_anos"):
    par(k, kr[k], kv[k], "distâncias")
for k in ("generos_2025", "generos_2026", "generos_partilhados", "x7_n_testados", "x7_min_q", "n_bibliotecas_modelo_conjunto"):
    par(k, kr[k], kv[k], "géneros e taxa diferenciais")
for k in ("total", "nao_classif_pct", "top3_pct", "n_generos"):
    par(f"comunidade simulada: {k}", kr["mock"][k], kv["mock"][k], "comunidade simulada")
for a in ("2025", "2026"):
    par(f"riqueza rarefeita a 130 leituras, {a}", kr["riqueza_rarefeita130_por_ano"]["mean"][a], kv["riqueza_rarefeita130_por_ano"]["mean"][a], "rarefação")

# ---- diversidade alfa Floresta vs Jardim (2025)
xr, xv = tsv(R, "X3_alfa_solo.tsv").set_index("Metrica"), tsv(V, "X3_alfa_solo.tsv").set_index("Metrica")
for m in xr.index:
    par(f"alfa {m}: p exato Floresta vs Jardim", float(xr.loc[m, "p_perm_exata"]), float(xv.loc[m, "p_perm_exata"]), "diversidade alfa")
# ---- profundidade e bibliotecas utilizáveis
pr, pv = tsv(R, "profundidade.tsv"), tsv(V, "profundidade.tsv")
par("bibliotecas com leituras retidas (todas)", int((pr.Retidas > 0).sum()), int((pv.Retidas > 0).sum()), "profundidade")
par("leituras retidas, soma", float(pr.Retidas.sum()), float(pv.Retidas.sum()), "profundidade")
par("bibliotecas de 2026 com >= 100 leituras retidas", int(((pr.Ano == 2026) & (pr.Retidas >= 100)).sum()), int(((pv.Ano == 2026) & (pv.Retidas >= 100)).sum()), "profundidade")
# ---- R2 por métrica e nível (X2)
x2r, x2v = tsv(R, "X2_metrica_nivel.tsv"), tsv(V, "X2_metrica_nivel.tsv")
m = x2r.merge(x2v, on=["Nivel", "Metrica"], suffixes=("_r", "_v"))
for _, r in m.iterrows():
    par(f"R2 {r.Nivel}, {r.Metrica}", r.R2_r, r.R2_v, "R2 por nível e distância")

comp = pd.DataFrame(rows)
comp.to_csv(out / "comparacao_estatisticas.tsv", sep="\t", index=False, float_format="%.4f")

# ---- conclusões: mudam ou não?
conc = []


def c(nome, a, b, muda):
    conc.append(dict(conclusao=nome, referencia=a, aparada_1300_1600=b, muda=bool(muda)))


comp_i = comp.set_index("estatistica")
fr = lambda x: f"{x:.3f}"
p_r, p_v = kr["permanova_solo_2025_bray_genero"]["p"], kv["permanova_solo_2025_bray_genero"]["p"]
c("Floresta e Jardim separam-se em 2025 (PERMANOVA; p mínimo possível 0,1)", f"R2 {fr(kr['permanova_solo_2025_bray_genero']['R2'])}, p {p_r}",
  f"R2 {fr(kv['permanova_solo_2025_bray_genero']['R2'])}, p {p_v}", (p_r <= 0.1005) != (p_v <= 0.1005))
c("Com 10 bibliotecas, o solo separa-se (p < 0,05)", f"p {kr['permanova_solo_todas']['p']}", f"p {kv['permanova_solo_todas']['p']}",
  (kr["permanova_solo_todas"]["p"] < 0.05) != (kv["permanova_solo_todas"]["p"] < 0.05))
c(f"Com uma biblioteca por amostra (n = {kr['n_sem_pseudorep']}), o solo separa-se (p < 0,05)", f"p {kr['permanova_solo_sem_pseudorep']['p']}", f"p {kv['permanova_solo_sem_pseudorep']['p']}",
  (kr["permanova_solo_sem_pseudorep"]["p"] < 0.05) != (kv["permanova_solo_sem_pseudorep"]["p"] < 0.05))
c("O ano (2025/2026) não explica a composição (p > 0,05)", f"p {kr['permanova_ano_todas']['p']}", f"p {kv['permanova_ano_todas']['p']}",
  (kr["permanova_ano_todas"]["p"] > 0.05) != (kv["permanova_ano_todas"]["p"] > 0.05))
c("Dispersão dos grupos (PERMDISP) não é homogénea (p <= 0,1)", f"p {kr['permdisp_solo_2025']['p']}", f"p {kv['permdisp_solo_2025']['p']}",
  (kr["permdisp_solo_2025"]["p"] <= 0.1005) != (kv["permdisp_solo_2025"]["p"] <= 0.1005))
c("Mantel: a distância geográfica não explica o Bray (p > 0,05)", f"r {fr(kr['mantel_2025']['r_spearman'])}, p {kr['mantel_2025']['p']}",
  f"r {fr(kv['mantel_2025']['r_spearman'])}, p {kv['mantel_2025']['p']}", (kr["mantel_2025"]["p"] > 0.05) != (kv["mantel_2025"]["p"] > 0.05))
c("Os cinco géneros que mais contribuem para a diferença (SIMPER)", ", ".join(kr["simper_top5"]), ", ".join(kv["simper_top5"]),
  list(kr["simper_top5"]) != list(kv["simper_top5"]))
c("Nenhum género diferencial resiste à correção de BH (q < 0,05)", f"q mínimo {fr(kr['x7_min_q'])}", f"q mínimo {fr(kv['x7_min_q'])}",
  (kr["x7_min_q"] < 0.05) != (kv["x7_min_q"] < 0.05))
sr = tsv(R, "alfa.tsv", index_col=0); sv = tsv(V, "alfa.tsv", index_col=0)
sd = lambda a: (a[(a.Ano == 2025) & (a.Solo == "Floresta")].Shannon.mean() > a[(a.Ano == 2025) & (a.Solo == "Jardim")].Shannon.mean())
c("Shannon maior na floresta do que no jardim (2025)", "sim" if sd(sr) else "não", "sim" if sd(sv) else "não", sd(sr) != sd(sv))
fr_, fv_ = tsv(R, "composicao_filo.tsv", index_col=0), tsv(V, "composicao_filo.tsv", index_col=0)
dom = lambda f: f.drop(index="Outros", errors="ignore").mean(axis=1).idxmax()
c("Filo dominante", dom(fr_), dom(fv_), dom(fr_) != dom(fv_))
pse = lambda f: float(f.loc["Pseudomonadota"].mean())
c("Pseudomonadota, % média das bibliotecas usadas na análise", f"{pse(fr_):.1f} %", f"{pse(fv_):.1f} %", abs(pse(fr_) - pse(fv_)) > 2)
c("Seis das dez bibliotecas de 2026 têm menos de 100 leituras retidas",
  f"{int(((pr.Ano == 2026) & (pr.Retidas < 100)).sum())} de {int((pr.Ano == 2026).sum())}", f"{int(((pv.Ano == 2026) & (pv.Retidas < 100)).sum())} de {int((pv.Ano == 2026).sum())}",
  ((pr.Ano == 2026) & (pr.Retidas < 100)).sum() != ((pv.Ano == 2026) & (pv.Retidas < 100)).sum())
mr, mv = kr["mock"], kv["mock"]
c("Comunidade simulada: três géneros de Yersiniaceae somam > 95 % das classificadas", f"{mr['top3_pct']:.1f} %", f"{mv['top3_pct']:.1f} %",
  (mr["top3_pct"] > 95) != (mv["top3_pct"] > 95))
conc = pd.DataFrame(conc)
conc.to_csv(out / "comparacao_conclusoes.tsv", sep="\t", index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 90)
print(conc.to_string())
print(f"\n{int(conc.muda.sum())} de {len(conc)} conclusões mudam.")
big = comp.assign(rel=lambda d: (d.diferenca.abs() / d.referencia.abs().replace(0, np.nan))).sort_values("rel", ascending=False).head(8)
print("\nMaiores diferenças relativas:\n", big[["grupo", "estatistica", "referencia", "aparada_1300_1600", "rel"]].round(3).to_string())
