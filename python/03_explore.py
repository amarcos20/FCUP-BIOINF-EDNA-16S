"""Análise complementar: sensibilidade a filtros, métricas de distância, testes de hipóteses
(PERMANOVA/ANOSIM/PERMDISP), rarefação, efeito de lote 2025 vs 2026, quantidade de DNA, Mantel geográfico,
taxa diferenciais Floresta vs Jardim e comunidade simulada. Resultados chave em results/python/tables/chave.json."""
import json, sys, itertools
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
from scipy import stats
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import edna as E

sns.set_theme(style="ticks", context="paper")
meta = E.load_metadata().set_index("Barcode")
raw = E.load_counts()
key = {}
solo_bc = E.bibliotecas_uteis(raw, meta)          # só as que têm MIN_RETIDAS leituras (config/params.sh)
NPERM = 4999

def sub(c, bcs):
    c = c[[b for b in bcs if b in c.columns]]
    # sem táxons ausentes de todo o subconjunto: os zeros a mais alteram o CLR (distância de Aitchison)
    return c.loc[(c > 0).any(axis=1), c.sum() > 0]

# =========================================================== X1. sensibilidade ao filtro de abundância
rows = []
for name, kw in {"sem filtro": dict(min_abund=1), "≥2 leituras (referência)": dict(min_abund=2), "≥5 leituras": dict(min_abund=5),
                 "≥10 leituras": dict(min_abund=10), "≥0,1 % da biblioteca": dict(min_abund=1, min_rel=0.001),
                 "≥1 % da biblioteca": dict(min_abund=1, min_rel=0.01)}.items():
    c = sub(E.filter_counts(raw, **kw), solo_bc)
    c = c.loc[:, [b for b in c.columns if meta.loc[b, "Ano"] == 2025]]  # 2025: desenho completo
    c = c.loc[(c > 0).any(axis=1)]                                     # sem os géneros que só aparecem em 2026
    if c.shape[1] < 4: continue
    g = meta.loc[c.columns, "Solo"].astype(str).values
    D = E.distance_matrix(c, "bray")
    pm = E.permanova(D, g, NPERM)
    al = E.alpha_table(c)
    rows.append(dict(Filtro=name, Taxa=len(c), Leituras_med=al.Leituras.mean(), Riqueza_med=al.Riqueza.mean(),
                     R2_solo=pm["R2"], p_solo=pm["p"]))
x1 = pd.DataFrame(rows); x1.to_csv(E.TAB / "X1_filtro_abundancia.tsv", sep="\t", index=False, float_format="%.4f"); print(x1.round(3).to_string())

# =========================================================== X2. métrica de distância × nível taxonómico (2025)
c0 = sub(E.filter_counts(raw), [b for b in solo_bc if meta.loc[b, "Ano"] == 2025])
g25 = meta.loc[c0.columns, "Solo"].astype(str).values
rows = []
for rank in ["Filo", "Classe", "Ordem", "Familia", "Genero"]:
    cc = E.collapse(c0, rank)
    for metric in ["bray", "jaccard", "hellinger", "aitchison"]:
        D = E.distance_matrix(cc, metric)
        pm = E.permanova(D, g25, NPERM); an = E.anosim(D, g25, NPERM)
        rows.append(dict(Nivel=rank, Metrica=metric, Taxa=len(cc), R2=pm["R2"], F=pm["F"], p_PERMANOVA=pm["p"], R_ANOSIM=an["R"], p_ANOSIM=an["p"]))
x2 = pd.DataFrame(rows); x2.to_csv(E.TAB / "X2_metrica_nivel.tsv", sep="\t", index=False, float_format="%.4f"); print(x2.round(3).to_string())
piv = x2.pivot(index="Nivel", columns="Metrica", values="R2").loc[["Filo", "Classe", "Ordem", "Familia", "Genero"]]
fig, ax = plt.subplots(figsize=(4.6, 3)); sns.heatmap(piv, annot=True, fmt=".2f", cmap="YlGnBu", cbar_kws={"label": "R² (PERMANOVA)"}, ax=ax)
ax.set_xlabel(""); ax.set_ylabel(""); plt.tight_layout(); plt.savefig(E.FIG / "03_r2_metrica_nivel.png", dpi=200); plt.close()

# =========================================================== X3. teste Floresta vs Jardim (2025, género, Bray)
D = E.distance_matrix(c0, "bray")
key["permanova_solo_2025_bray_genero"] = E.permanova(D, g25, 9999)
key["anosim_solo_2025"] = E.anosim(D, g25, 9999)
key["permdisp_solo_2025"] = E.permdisp(D, g25, 9999)          # inclui a distância média ao centroide de cada solo
key["n_2025"] = dict(zip(*np.unique(g25, return_counts=True)))
key["n_2025"] = {k: int(v) for k, v in key["n_2025"].items()}
# número de permutações distintas possíveis (n=6, 3 vs 3 → C(6,3)/2)
from math import comb
key["perm_distintas_min_p"] = 1 / (comb(len(g25), int((g25 == "Floresta").sum())))
print(key)

# alfa: Floresta vs Jardim (2025), Mann–Whitney + permutação exata
al = E.alpha_table(c0).join(meta[["Solo", "Biblioteca"]])
rows = []
for m in ["Riqueza", "Shannon", "Simpson", "Pielou", "Hill1", "Hill2"]:
    a, b = al[al.Solo == "Floresta"][m].astype(float), al[al.Solo == "Jardim"][m].astype(float)
    u = stats.mannwhitneyu(a, b, alternative="two-sided")
    allv = np.r_[a, b]; obs = abs(a.mean() - b.mean()); n1 = len(a); cnt = tot = 0
    for idx in itertools.combinations(range(len(allv)), n1):
        mk = np.zeros(len(allv), bool); mk[list(idx)] = True
        tot += 1; cnt += abs(allv[mk].mean() - allv[~mk].mean()) >= obs - 1e-12
    rows.append(dict(Metrica=m, Floresta=f"{a.mean():.2f} ± {a.std():.2f}", Jardim=f"{b.mean():.2f} ± {b.std():.2f}", U=u.statistic, p_MW=u.pvalue, p_perm_exata=cnt / tot))
x3 = pd.DataFrame(rows); x3.to_csv(E.TAB / "X3_alfa_solo.tsv", sep="\t", index=False, float_format="%.4f"); print(x3.to_string())

# =========================================================== X4. rarefação e diversidade com profundidade igual
rng = np.random.default_rng(2026)
craw = sub(E.filter_counts(raw, min_abund=1), solo_bc)          # sem filtro de singletons: permite Chao1/Good reais
alr = E.alpha_table(craw).join(meta[["Ano", "Biblioteca", "Solo"]])
alr.to_csv(E.TAB / "X4_alfa_sem_filtro.tsv", sep="\t", float_format="%.3f"); print(alr.round(2).to_string())
fig, ax = plt.subplots(figsize=(5.2, 3.6))
for b in craw.columns:
    v = craw[b].values.astype(int); N = v.sum()
    if N < 30: continue
    steps = np.unique(np.linspace(10, N, 20).astype(int))
    ys = [np.mean([ (np.bincount(rng.choice(np.repeat(np.arange(len(v)), v), s, replace=False)) > 0).sum() for _ in range(5)]) for s in steps]
    ax.plot(steps, ys, color=E.COL_SOLO[str(meta.loc[b, "Solo"])], ls="-" if meta.loc[b, "Ano"] == 2025 else "--", lw=1.3)
ax.plot([], [], color=E.COL_SOLO["Floresta"], label="Floresta"); ax.plot([], [], color=E.COL_SOLO["Jardim"], label="Jardim")
ax.plot([], [], "k-", label="2025"); ax.plot([], [], "k--", label="2026")
ax.set_xlabel("Leituras classificadas (subamostradas)"); ax.set_ylabel("Géneros observados"); ax.legend(frameon=False, fontsize=7); sns.despine()
plt.tight_layout(); plt.savefig(E.FIG / "04_rarefacao.png", dpi=200); plt.close()
# rarefazer a 130 leituras: profundidade comum, escolhida com a versão anterior dos dados de 2026 e mantida para comparar
depth = 130
rar = {}
for b in craw.columns:
    r = E.rarefy(craw[b].values, depth, rng)
    if r is not None: rar[b] = r
rar = pd.DataFrame(rar, index=craw.index)
rr = E.alpha_table(rar).join(meta[["Ano", "Biblioteca", "Solo"]]); rr.to_csv(E.TAB / "X4_alfa_rarefeita130.tsv", sep="\t", float_format="%.3f"); print(rr.round(2).to_string())
r_by_year = rr.groupby("Ano")["Riqueza"].agg(["mean", "std", "count"]); print(r_by_year)
key["riqueza_rarefeita130_por_ano"] = r_by_year.round(2).to_dict()

# rarefação usada no artigo: a menor profundidade (leituras classificadas) das bibliotecas analisadas
minimo = int(craw.sum().min())
rm = pd.DataFrame({"Leituras": craw.sum(), "Riqueza_esperada": [E.riqueza_esperada(craw[b], minimo) for b in craw.columns]}, index=craw.columns)
rm = rm.join(meta[["Ano", "Biblioteca", "Solo"]]); rm.to_csv(E.TAB / "X4_riqueza_rarefeita_min.tsv", sep="\t", float_format="%.2f"); print(rm.round(1).to_string())
key["rarefacao_min"] = dict(profundidade=minimo, perda_pct=float(100 * (1 - minimo * craw.shape[1] / craw.values.sum())),
                            por_ano=rm.groupby("Ano")["Riqueza_esperada"].agg(["mean", "std", "count"]).round(2).to_dict())

# =========================================================== X5. efeito de lote 2025 vs 2026 e quantidade de DNA
cm = sub(E.filter_counts(raw), solo_bc)
meta_sel = meta.loc[cm.columns]
D = E.distance_matrix(cm, "bray")
key["permanova_ano_todas"] = E.permanova(D, meta_sel["Ano"].astype(str).values, 9999)
key["permanova_solo_todas"] = E.permanova(D, meta_sel["Solo"].astype(str).values, 9999)
key["n_bibliotecas_modelo_conjunto"] = int(len(cm.columns))
sh = {}
for yr in (2025, 2026):
    s = set(cm.index[(cm[meta_sel.index[meta_sel.Ano == yr]] > 0).any(axis=1)])
    sh[yr] = s
key["generos_2025"] = len(sh[2025]); key["generos_2026"] = len(sh[2026]); key["generos_partilhados"] = len(sh[2025] & sh[2026])
key["jaccard_generos_entre_anos"] = len(sh[2025] & sh[2026]) / len(sh[2025] | sh[2026])
# dissimilaridade intra-ano vs entre-anos
iu = np.triu_indices(len(D), 1); same = (meta_sel.Ano.values[:, None] == meta_sel.Ano.values[None, :])[iu]
key["bray_intra_ano"] = float(D.values[iu][same].mean()); key["bray_entre_anos"] = float(D.values[iu][~same].mean())
# 2026: 10 vs 20 ng
p = meta[(meta.Ano == 2026)].copy()
p["Retidas"] = E.filter_counts(raw).sum().reindex(p.index).values; p["Total"] = raw.sum().reindex(p.index).values
p["Util"] = p.Retidas >= E.MIN_RETIDAS
tab = p.reset_index()[["Barcode", "Amostra", "DNA_ng", "Total", "Retidas", "Util"]]
tab.to_csv(E.TAB / "X5_dna_ng_2026.tsv", sep="\t", index=False); print(tab.to_string())
key["2026_leituras_por_ng"] = {int(k): v for k, v in p.groupby("DNA_ng")["Total"].agg(["median"])["median"].items()}
key["2026_utilizaveis_por_ng"] = {int(k): int(v) for k, v in p.groupby("DNA_ng")["Util"].sum().items()}
# pares 10 vs 20 ng
fig, ax = plt.subplots(figsize=(4.2, 3.4))
pairs = p.pivot_table(index="Amostra", columns="DNA_ng", values="Total")
for s, r in pairs.iterrows(): ax.plot([10, 20], [r[10], r[20]], "o-", label=s)
ax.set_yscale("log"); ax.set_xticks([10, 20]); ax.set_xlabel("DNA na PCR (ng)"); ax.set_ylabel("Leituras (log)"); ax.legend(fontsize=7, frameon=False); sns.despine()
plt.tight_layout(); plt.savefig(E.FIG / "05_dna_ng_2026.png", dpi=200); plt.close()


# =========================================================== X5b. réplicas técnicas (SJ4 2026: 10 vs 20 ng) e pseudo-replicação
Dm = E.distance_matrix(cm, "bray")
rep = Dm.loc["barcode01_2026", "barcode06_2026"]
others26 = [b for b in cm.columns if meta.loc[b, "Ano"] == 2026 and b not in ("barcode01_2026", "barcode06_2026")]
d_other26 = [Dm.loc["barcode06_2026", b] for b in others26]
iu25 = [(i, j) for i, j in itertools.combinations([b for b in cm.columns if meta.loc[b, "Ano"] == 2025], 2)]
d_25 = [Dm.loc[i, j] for i, j in iu25]
# distâncias rarefeitas a 130 leituras (iguala a profundidade)
rar_c = pd.DataFrame({b: E.rarefy(E.filter_counts(raw, min_abund=1)[b].values.astype(int), 130, np.random.default_rng(7)) for b in cm.columns
                      if E.filter_counts(raw, min_abund=1)[b].sum() >= 130}, index=E.filter_counts(raw, min_abund=1).index)
Dr = E.distance_matrix(rar_c, "bray")
key["replica_tecnica_SJ4_bray"] = float(rep)
key["replica_tecnica_SJ4_bray_rarefeita130"] = float(Dr.loc["barcode01_2026", "barcode06_2026"]) if "barcode01_2026" in Dr and "barcode06_2026" in Dr else None
key["bray_SJ4_20ng_vs_outros_solos_2026"] = [round(float(x), 3) for x in d_other26]
key["bray_medio_entre_solos_2025"] = float(np.mean(d_25)); key["bray_min_max_entre_solos_2025"] = [float(np.min(d_25)), float(np.max(d_25))]
# PERMANOVA só com uma biblioteca por amostra biológica (a de maior profundidade)
mm = meta.loc[cm.columns].copy(); mm["Retidas"] = cm.sum()
mm["ID"] = mm.ID_amostra
best = mm.sort_values("Retidas", ascending=False).drop_duplicates("ID").index
Db = E.distance_matrix(cm[best], "bray")
key["permanova_solo_sem_pseudorep"] = E.permanova(Db, meta.loc[best, "Solo"].astype(str).values, 9999)
key["n_sem_pseudorep"] = int(len(best))
key["permanova_ano_sem_pseudorep"] = E.permanova(Db, meta.loc[best, "Ano"].astype(str).values, 9999)
print("réplica técnica", rep, "vs outros", d_other26)
# pares de 10 e 20 ng da mesma amostra (2026): semelhança por filo e por género, riqueza e Shannon depois do filtro
cf = E.collapse(cm, "Filo"); Df = E.distance_matrix(cf, "bray"); alp = E.alpha_table(cm)
linhas_pares = []
for amostra, par in meta.loc[cm.columns].query("Ano == 2026").groupby("Amostra"):
    if len(par) != 2: continue
    b10, b20 = par.sort_values("DNA_ng").index
    linhas_pares.append(dict(Amostra=amostra, bray_filo=Df.loc[b10, b20], bray_genero=Dm.loc[b10, b20], retidas_10=int(cm[b10].sum()), retidas_20=int(cm[b20].sum()),
                             riqueza_10=int(alp.Riqueza[b10]), riqueza_20=int(alp.Riqueza[b20]), shannon_10=alp.Shannon[b10], shannon_20=alp.Shannon[b20]))
pares = pd.DataFrame(linhas_pares); pares.to_csv(E.TAB / "X5b_pares_10_20ng.tsv", sep="\t", index=False, float_format="%.4f"); print(pares.round(3).to_string())
# diferenças entre anos: média das abundâncias relativas, com uma biblioteca por amostra
rl = 100 * cm[best] / cm[best].sum(); an = meta.loc[best, "Ano"]
fl_ = E.collapse(rl, "Filo"); fl_.index = [i.split(";")[2] for i in fl_.index]
gn_ = rl.copy(); gn_.index = [i.split(";")[-1] for i in gn_.index]
anos = pd.concat([fl_.loc[["Pseudomonadota", "Bacillota", "Bacteroidota"]], gn_.loc[["Tumebacillus"]]]).T.groupby(an).mean().T
anos.columns = [f"media_{c}" for c in anos.columns]; anos.to_csv(E.TAB / "X5c_medias_por_ano.tsv", sep="\t", index_label="Taxon", float_format="%.3f"); print(anos.round(2))


# =========================================================== X10. qualidade do DNA (2026) vs leituras obtidas
import pandas as _pd
xx = _pd.read_excel(E.COURSE / "metadados_26.xlsx", header=None)
q = xx.iloc[4:9, [7, 10, 11, 12]]; q.columns = ["Amostra", "DNA_ng_ul", "A260_230", "A260_280"]
q["DNA_ng_ul"] = _pd.to_numeric(q["DNA_ng_ul"], errors="coerce")
for c_ in ("A260_230", "A260_280"): q[c_] = _pd.to_numeric(q[c_], errors="coerce")
q = q.set_index("Amostra")
tot26 = meta[meta.Ano == 2026].reset_index().pivot_table(index="Amostra", columns="DNA_ng", values="Barcode", aggfunc="first")
for ng in (10.0, 20.0):
    q[f"Leituras_{int(ng)}ng"] = [raw[tot26.loc[a, ng]].sum() for a in q.index]
q["Solo"] = [str(meta[(meta.Ano == 2026) & (meta.Amostra == a)].Solo.iloc[0]) for a in q.index]
q.to_csv(E.TAB / "X10_qualidade_dna_2026.tsv", sep="\t", float_format="%.2f"); print(q.to_string())
from scipy.stats import spearmanr
q["Leituras_max"] = q[["Leituras_10ng", "Leituras_20ng"]].max(axis=1)
key["dna_vs_leituras_spearman"] = {k: [float(x) for x in spearmanr(q[k].astype(float), q["Leituras_max"])] for k in ("DNA_ng_ul", "A260_230", "A260_280")}

# =========================================================== X6. Mantel: distância geográfica × Bray (2025)
m25 = meta.loc[c0.columns]
G = E.haversine_matrix(m25.Latitude.values, m25.Longitude.values, c0.columns)
D25 = E.distance_matrix(c0, "bray")
r, pv = E.mantel(D25, G, 9999)
key["mantel_2025"] = dict(r_spearman=r, p=pv, dist_max_m=float(G.values.max()), dist_media_m=float(G.values[np.triu_indices(len(G), 1)].mean()))
print(key["mantel_2025"])

# =========================================================== X7. taxa diferenciais Floresta vs Jardim (2025, géneros prevalentes)
rel = c0 / c0.sum()
prev = (c0 > 0).sum(1)
cand = c0.index[prev >= 3]
clr = np.log(c0.loc[cand] + 0.5); clr = clr - clr.mean()
rows = []
for t in cand:
    a, b = clr.loc[t, g25 == "Floresta"], clr.loc[t, g25 == "Jardim"]
    u = stats.mannwhitneyu(a, b, alternative="two-sided")
    rows.append(dict(Taxon=t.split(";")[-1], Filo=t.split(";")[2], Floresta_pct=100 * rel.loc[t, g25 == "Floresta"].mean(),
                     Jardim_pct=100 * rel.loc[t, g25 == "Jardim"].mean(), log2FC_CLR=(a.mean() - b.mean()) / np.log(2), p=u.pvalue, prevalencia=int(prev[t])))
x7 = pd.DataFrame(rows); x7["q_BH"] = E.bh(x7.p.values); x7 = x7.sort_values("p")
x7.to_csv(E.TAB / "X7_taxa_diferenciais.tsv", sep="\t", index=False, float_format="%.4g"); print(x7.head(12).round(3).to_string())
key["x7_n_testados"] = int(len(x7)); key["x7_min_q"] = float(x7.q_BH.min()); key["x7_n_p_menor_0.05"] = int((x7.p < .05).sum())
# SIMPER (contribuição para Bray)
rel2 = (c0 / c0.sum()).T
fl, ja = rel2[g25 == "Floresta"].values, rel2[g25 == "Jardim"].values
contrib = np.zeros(rel2.shape[1])
for i in fl:
    for j in ja: contrib += np.abs(i - j) / 2
contrib /= (len(fl) * len(ja))
sim = pd.Series(contrib, index=[t.split(";")[-1] for t in rel2.columns]).sort_values(ascending=False)
sim.head(15).to_csv(E.TAB / "X7_simper_top15.tsv", sep="\t", header=["contrib_Bray"], float_format="%.4f")
key["simper_top5"] = {k: round(float(v), 4) for k, v in sim.head(5).items()}; key["simper_bray_medio_entre_solos"] = float(sim.sum())
fig, ax = plt.subplots(figsize=(5, 3.8)); top = sim.head(12)[::-1]; ax.barh(top.index, 100 * top.values, color="#2b7a4b"); ax.set_xlabel("Contribuição para a dissimilaridade Bray Floresta–Jardim (pontos percentuais)")
ax.tick_params(axis="y", labelsize=7); ax.xaxis.label.set_size(7); sns.despine(); plt.tight_layout(); plt.savefig(E.FIG / "06_simper.png", dpi=200); plt.close()

# =========================================================== X8. comunidade simulada (barcode08_2025)
mk = raw["barcode08_2025"]; mk = mk[mk > 0].sort_values(ascending=False)
tot_mk = mk.sum(); cl = mk[~mk.index.str.startswith("Unclassified")]
mdf = pd.DataFrame({"Genero": [t.split(";")[-1] for t in cl.index], "Familia": [t.split(";")[5] for t in cl.index], "Leituras": cl.values, "Pct_classificadas": 100 * cl.values / cl.sum()})
mdf.to_csv(E.TAB / "X8_mock.tsv", sep="\t", index=False, float_format="%.3f"); print(mdf.to_string())
key["mock"] = dict(total=int(tot_mk), nao_classif_pct=float(100 * (tot_mk - cl.sum()) / tot_mk), top3_pct=float(mdf.Pct_classificadas.head(3).sum()),
                   n_generos=int(len(mdf)), n_generos_ge1pct=int((mdf.Pct_classificadas >= 1).sum()))
# fração de géneros "ruído" (<0,1 %) – contaminação / erros de classificação
key["mock"]["n_generos_lt_0.1pct"] = int((mdf.Pct_classificadas < 0.1).sum())

# =========================================================== X9. controlo negativo/ barcodes parasitas
print(raw[["barcode18_2025", "barcode20_2025"]].loc[(raw[["barcode18_2025", "barcode20_2025"]] > 0).any(axis=1)])

json.dump(key, open(E.TAB / "chave.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o), ensure_ascii=False)
print("\nCHAVE:", json.dumps(key, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o), ensure_ascii=False))
