"""Junta as saídas do Emu (results/upstream/emu) numa tabela género x biblioteca de contagens estimadas.
Nomes de género vazios (espécies sem género no NCBI) ficam com o nome da espécie. A linha 'mapped_unclassified' sai."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import edna as E
import upstream as U

cols = {}
for s in U.SOLO25:
    d = pd.read_csv(E.ROOT / "results" / "upstream" / "emu" / f"{s}_rel-abundance.tsv", sep="\t", dtype={"tax_id": str})
    d = d[d.tax_id != "mapped_unclassified"]
    d["g"] = d["genus"].fillna(d["species"]).fillna(d["tax_id"])
    cols[s] = d.groupby("g")["estimated counts"].sum()
t = pd.DataFrame(cols).fillna(0)
t.to_csv(E.TAB / "emu_generos.tsv", sep="\t", float_format="%.3f")
print(t.shape, t.sum().round(0).to_dict())
