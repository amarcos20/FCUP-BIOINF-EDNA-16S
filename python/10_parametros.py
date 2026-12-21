"""Fase 1: efeito de cada parâmetro do upstream, um de cada vez, sobre as seis bibliotecas de solo de 2025 (3 contra 3).
Referência: leituras brutas, 800-2000 pb, identidade 95 % (sem indels), cobertura 90 %, género, >= 2 leituras, minimap2, base NCBI.
Saída: results/python/tables/P1_parametros.tsv (uma linha por teste)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import edna as E
import upstream as U

meta = E.load_metadata().set_index("Barcode")
QC = pd.read_csv(E.OUT / "fastq_qc.tsv", sep="\t").set_index("amostra")
RAW_TOTAL = int(QC.loc[U.SOLO25, "n_reads"].sum())

g_ncbi, f_ncbi = U.mapa_ncbi()
g_silva, f_silva = U.mapa_silva()
filo_ncbi = pd.DataFrame({"g": g_ncbi, "f": f_ncbi}).dropna().drop_duplicates("g").set_index("g")["f"].to_dict()
filo_silva = pd.DataFrame({"g": g_silva, "f": f_silva}).dropna().drop_duplicates("g").set_index("g")["f"].to_dict()

PAF = {("ncbi", "bruto"): U.ler_pafs(E.OUT / "paf"),
       ("ncbi", "aparado"): U.ler_pafs(E.OUT / "paf_aparado"),
       ("ncbi", "aparado_q10"): U.ler_pafs(E.OUT / "paf_aparado_q10"),
       ("silva", "bruto"): U.ler_pafs(E.OUT / "paf_silva")}
COMP = {c: U.comprimentos(c) for c in ("bruto", "aparado", "aparado_q10")}
MAPA = {"ncbi": (g_ncbi, filo_ncbi), "silva": (g_silva, filo_silva)}
rows = []


def n_janela(conj, lmin, lmax):
    return sum(int(((v >= lmin) & (v <= lmax)).sum()) for v in COMP[conj].values())


def teste(grupo, opcao, base="ncbi", conj="bruto", ident=95, cov=90, lmin=800, lmax=2000, col="ident", min_abund=2, min_rel=0.0,
          classificador="minimap2"):
    mg, filo = MAPA[base]
    t = U.tabela_paf(PAF[(base, conj)], mg, ident, cov, lmin, lmax, col)
    r = U.metricas(t, filo, RAW_TOTAL, n_janela(conj, lmin, lmax), min_abund, min_rel, meta)
    rows.append(dict(grupo=grupo, opcao=opcao, classificador=classificador, base=base, leituras=conj, len_min=lmin, len_max=lmax,
                     identidade=ident, definicao_identidade=col, cobertura=cov, min_leituras=min_abund, min_rel=min_rel, **r))


INF = 10 ** 6
# referência
teste("referência", "referência")
# janela, leituras brutas
for a, b, nome in ((1000, 2000, "1000-2000"), (1200, 1700, "1200-1700"), (1300, 1600, "1300-1600"), (0, INF, "sem limite")):
    teste("janela, leituras brutas", nome, lmin=a, lmax=b)
# janela, leituras aparadas
teste("janela, leituras aparadas", "aparadas 800-2000", conj="aparado")
teste("janela, leituras aparadas", "aparadas 1300-1600", conj="aparado", lmin=1300, lmax=1600)
teste("janela, leituras aparadas", "aparadas 1300-1600, Q >= 10", conj="aparado_q10", lmin=1300, lmax=1600)
# identidade x cobertura
for i in (80, 85, 90, 92, 95, 97, 99):
    for c in (50, 70, 90):
        teste("identidade x cobertura", f"identidade {i} %, cobertura {c} %", ident=i, cov=c)
# definição de identidade (cobertura 90 %)
for i in (80, 85, 90, 92, 95, 97, 99):
    teste("definição de identidade", f"com indels, identidade {i} %", ident=i, col="ident_estrita")
# filtro de abundância
for nome, kw in {"sem filtro": dict(min_abund=1), ">= 2 leituras (referência)": dict(min_abund=2), ">= 5 leituras": dict(min_abund=5),
                 ">= 10 leituras": dict(min_abund=10), ">= 0,1 % da biblioteca": dict(min_abund=1, min_rel=0.001),
                 ">= 1 % da biblioteca": dict(min_abund=1, min_rel=0.01)}.items():
    teste("filtro de abundância", nome, **kw)
# base de dados
teste("base de dados", "SILVA 138.2 SSU NR99", base="silva")

# classificador: Emu com a mesma base NCBI (tabelas feitas por scripts/07_emu.sh e python/emu_tabela.py)
emu = E.OUT / "tables" / "emu_generos.tsv"
if emu.exists():
    t = pd.read_csv(emu, sep="\t", index_col=0)
    for nome, ma in (("Emu 3.6.2, base NCBI, >= 2 leituras estimadas", 2), ("Emu 3.6.2, base NCBI, sem filtro", 1)):
        r = U.metricas(t, filo_ncbi, RAW_TOTAL, n_janela("bruto", 800, 2000), ma, 0.0, meta)
        rows.append(dict(grupo="classificador", opcao=nome, classificador="emu", base="ncbi", leituras="bruto", len_min=800, len_max=2000,
                         identidade=np.nan, definicao_identidade="", cobertura=np.nan, min_leituras=ma, min_rel=0.0, **r))

df = pd.DataFrame(rows)
NOTAS = {"classificador": "O Emu não usa o limiar de 95 % de identidade nem o de 90 % de cobertura: atribui cada leitura mapeada às espécies por máxima verosimilhança. Contagens estimadas (fracionárias), agregadas por género.",
         "base de dados": "Género = 6.º nível da linhagem SILVA (linhagem completa, para não juntar 'uncultured' de famílias diferentes). Nomes de filos harmonizados com os do NCBI."}
df["nota"] = df.grupo.map(NOTAS).fillna("")
df.loc[df.R2.isna(), "nota"] = "Há bibliotecas sem leituras depois do filtro: sem estatística."
df.to_csv(E.TAB / "P1_parametros.tsv", sep="\t", index=False, float_format="%.4f")
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200)
print(df[["grupo", "opcao", "pct_janela", "pct_classificadas", "generos_total", "riqueza_media", "shannon_medio", "R2", "omega2",
          "p_exato", "filo_dominante", "pct_Pseudomonadota", "pct_Acidobacteriota"]].round(3).to_string())

# controlo: a referência tem de dar 34,201 % classificadas, 308 géneros e R2 = 0,475
ref = df.iloc[0]
ok = abs(ref.pct_classificadas - 34.201) < 0.0006 and ref.generos_total == 308 and abs(ref.R2 - 0.475) < 0.0006
print(f"\nCONTROLO: {ref.pct_classificadas:.3f} % classificadas, {int(ref.generos_total)} géneros, R2 = {ref.R2:.3f} ->", "OK" if ok else "FALHOU")
if not ok:
    sys.exit(1)
