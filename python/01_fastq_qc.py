"""QC das leituras brutas: nº de leituras, distribuição de comprimentos e qualidade média por barcode.
Serve para ver quantas leituras passam cada janela de comprimento e porque é que algumas bibliotecas de 2026 ficam quase vazias."""
import gzip, glob, os, sys
import numpy as np, pandas as pd

RAW = "../SGM_26/all_samples"
OUT = "results/python"
rows, lens_all = [], {}
for d in sorted(glob.glob(f"{RAW}/*")):
    name = os.path.basename(d)
    L, Q = [], []
    for f in sorted(glob.glob(f"{d}/*.fastq.gz")):
        with gzip.open(f, "rt") as fh:
            while True:
                h = fh.readline()
                if not h: break
                s = fh.readline().strip(); fh.readline(); q = fh.readline().strip()
                L.append(len(s))
                a = np.frombuffer(q.encode(), dtype=np.uint8).astype(float) - 33
                # qualidade média correta (média em probabilidade de erro), como o ONT faz
                Q.append(-10 * np.log10(np.mean(10 ** (-a / 10))))
    L, Q = np.array(L), np.array(Q)
    lens_all[name] = L
    rows.append(dict(amostra=name, n_reads=len(L), bases_Mb=L.sum()/1e6, len_mediana=np.median(L) if len(L) else np.nan,
                     len_p10=np.percentile(L,10) if len(L) else np.nan, len_p90=np.percentile(L,90) if len(L) else np.nan,
                     q_medio=Q.mean() if len(L) else np.nan,
                     frac_1300_1600=np.mean((L>=1300)&(L<=1600)) if len(L) else np.nan,
                     frac_1200_1600=np.mean((L>=1200)&(L<=1600)) if len(L) else np.nan,
                     frac_300_700=np.mean((L>=300)&(L<=700)) if len(L) else np.nan))
    print(name, len(L), file=sys.stderr)
df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/fastq_qc.tsv", sep="\t", index=False, float_format="%.3f")
np.savez_compressed(f"{OUT}/read_lengths.npz", **lens_all)
print(df.round(2).to_string())
