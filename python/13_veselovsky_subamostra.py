"""Fase 3, passos 1-2. Dados públicos de Veselovsky et al. 2025 (doi 10.3389/fmicb.2025.1633360, BioProject PRJNA1190309).
1. Tabela de amostras (solo, variante, profundidade, réplica) a partir do Suplemento S1 (veselovsky/Table_S1.xlsx, de terceiros, fora do git)
   e das corridas do ENA (veselovsky/ena_runs_PRJNA1190309.tsv). Escreve results/python/tables/V0_amostras.tsv.
2. Subamostra de N leituras brutas por biblioteca, com semente fixa: lê cada FASTQ em fluxo (nada fica no disco além da subamostra).
   Usa todas as leituras quando há menos de N. A mesma função trata as nossas seis bibliotecas de solo de 2025.
Saídas: results/veselovsky/sub<N>/<alias>.fastq.gz e results/upstream/sub<N>/<biblioteca>.fastq.gz"""
import gzip
import random
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import edna as E
import upstream as U

N = 6500
SEMENTE = 2026
VES = E.ROOT / "veselovsky"
OUT_V = E.ROOT / "results" / "veselovsky" / f"sub{N}"
OUT_N = E.ROOT / "results" / "upstream" / f"sub{N}"


def amostras():
    s1 = pd.read_excel(VES / "Table_S1.xlsx", header=None, skiprows=2)
    t = s1[[0, 1, 2, 3, 4, 12]].copy()
    t.columns = ["alias", "repeticao", "solo", "variante", "profundidade", "leituras_brutas_S1"]
    t = t[t.alias.astype(str).str.endswith("_ONT") & ~t.alias.astype(str).str.startswith("Zymo")].copy()
    runs = pd.read_csv(VES / "ena_runs_PRJNA1190309.tsv", sep="\t")[["run_accession", "sample_alias", "read_count", "fastq_bytes", "fastq_ftp"]]
    t = t.merge(runs, left_on="alias", right_on="sample_alias", how="left").drop(columns="sample_alias")
    assert t.run_accession.notna().all() and len(t) == 48
    assert (t.leituras_brutas_S1.astype(int) == t.read_count).all(), "a S1 e o ENA não coincidem nas leituras"
    t["solo"] = t.solo.map({"Black soil leached": "Black leached", "Permafrost meadow black soil": "Permafrost meadow black", "Gray": "Gray"})
    t["grupo"] = t.repeticao.str.split("_").str[0].astype(int)          # variante x profundidade
    t["replica"] = t.repeticao.str.split("_").str[1].astype(int)
    # unidade independente: a mesma variante e réplica a 0-10 e a 10-25 cm vêm da mesma parcela e contam como uma amostra
    t["unidade"] = t.solo + "|" + t.variante + "|" + t.replica.astype(str)
    return t.drop(columns=["repeticao"])


def reservoir(handle, n, rng):
    """Amostragem de reservatório sobre registos FASTQ (4 linhas). Devolve até n registos pela ordem do ficheiro."""
    keep, total = [], 0
    while True:
        rec = [handle.readline() for _ in range(4)]
        if not rec[0]:
            break
        total += 1
        if len(keep) < n:
            keep.append((total, rec))
        else:
            j = rng.randrange(total)
            if j < n:
                keep[j] = (total, rec)
    keep.sort(key=lambda x: x[0])
    return [r for _, r in keep], total


def subamostrar(nome, abrir, destino, esperado=None, tentativas=6):
    """Até `tentativas` leituras do ficheiro (as ligações caem). Se `esperado` for dado, o nº de leituras lidas tem de coincidir."""
    destino.parent.mkdir(parents=True, exist_ok=True)
    if destino.exists() and destino.stat().st_size > 0:
        return nome, None, None
    for t in range(tentativas):
        try:
            rng = random.Random(f"{SEMENTE}-{nome}")
            with abrir() as h:
                recs, total = reservoir(h, N, rng)
            if esperado is not None and total != esperado:
                raise RuntimeError(f"{nome}: {total} leituras lidas, esperadas {esperado}")
            break
        except RuntimeError as e:
            print(f"{nome}: tentativa {t + 1} falhou ({e})", flush=True)
            if t == tentativas - 1:
                raise
    with gzip.open(destino, "wt") as o:
        for r in recs:
            o.writelines(r)
    return nome, len(recs), total


def de_url(url):
    """Lê o FASTQ de uma URL em fluxo, descomprimido."""
    class Fluxo:
        def __enter__(self):
            self.p = subprocess.Popen(f"curl -sS --retry 5 --retry-delay 5 -L '{url}' | gzip -dc", shell=True, stdout=subprocess.PIPE, text=True)
            return self.p.stdout

        def __exit__(self, *a):
            self.p.stdout.close()
            if self.p.wait() != 0:
                raise RuntimeError(f"falhou a leitura de {url}")
    return Fluxo


if __name__ == "__main__":
    t = amostras()
    t.to_csv(E.TAB / "V0_amostras.tsv", sep="\t", index=False)
    print(t.groupby(["solo", "variante", "profundidade"]).size().to_string())
    print(f"{len(t)} bibliotecas; {t.fastq_bytes.sum() / 1e9:.2f} GB de FASTQ comprimido; {t.read_count.sum():,} leituras")
    if "--so-tabela" in sys.argv:
        sys.exit()
    tarefas = [(r.alias, de_url("http://" + r.fastq_ftp), OUT_V / f"{r.alias}.fastq.gz", int(r.read_count)) for r in t.itertuples()]
    with ThreadPoolExecutor(4) as ex:
        for nome, n, tot in ex.map(lambda a: subamostrar(*a), tarefas):
            print(f"{nome}: {'já feita' if n is None else f'{n} de {tot} leituras'}", flush=True)
    # as nossas seis bibliotecas de solo de 2025, com a mesma função e a mesma semente
    for s in U.SOLO25:
        nome, n, tot = subamostrar(s, lambda s=s: gzip.open(E.ROOT / "results" / "upstream" / "bruto" / f"{s}.fastq.gz", "rt"), OUT_N / f"{s}.fastq.gz")
        print(f"{nome}: {'já feita' if n is None else f'{n} de {tot} leituras'}", flush=True)
