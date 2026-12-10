"""
exclude_transfer_anions.py - Excludes the PA and ETE of six allylic C-H sites whose anion lost the O-H proton.

Problem: for six allylic C-H sites of cannabinoids, the proton of a phenolic O-H moved to the carbanion during the
xTB optimization of the anion. The species left is the phenoxide, so the PA and ETE obtained are those of the
phenol and not those of the C-H site. This was checked in the optimized geometries
(data/orca_jobs/*/<id>/anion_CH_alilico_*/x.xtbopt.xyz): in the six cases one oxygen loses its H, and in none of the
other 39 allylic anions does this happen. BDE, IP and PDE of these sites do not use the anion and do not change.

What it does:
  1. Reads the descriptors of all sites (collect_descriptors.py) and the per-molecule table (analyze_mechanisms.py).
  2. Checks that the six sites have an anomalously low PA (< PA_MAX), as a control of the exclusion list.
  3. Sets PA and ETE to empty in those six sites and adds a `nota` column with the reason.
  4. Recomputes the per-molecule fields that depend on the lowest PA (sitio_PAmin, PA_min, PA_relevante,
     sitio_PA_relevante) with the same logic as analyze_mechanisms.py (checked: without the exclusion it reproduces
     the original values).

Usage:
    python exclude_transfer_anions.py --sitios <descriptores_por_sitio.csv> --moleculas <mecanismos_por_molecula.csv> \
        --out <output folder>
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

EXCLUIDOS = [("CBD", "rad_CH_alilico_3"), ("CBDV", "rad_CH_alilico_2"), ("CBDV", "rad_CH_alilico_3"),
             ("CBG", "rad_CH_alilico_13"), ("THCV", "rad_CH_alilico_16"), ("THCV", "rad_CH_alilico_18")]
NOTA = "PA y ETE excluidas: durante la optimizacion del anion el proton de un O-H se transfirio al carbanion (queda el fenoxido)"
PA_MAX = 65.0   # control: the PA of these sites is that of a phenol (about 50-60 kcal/mol with the constants used here)


def por_molecula(sitios, m_ref):
    """Recomputes sitio_PAmin, PA_min, PA_relevante and sitio_PA_relevante (same logic as analyze_mechanisms.py)."""
    con_pa = sitios.dropna(subset=["PA"])
    pamin = con_pa.loc[con_pa.groupby("id").PA.idxmin()][["id", "sitio", "PA"]]
    pamin = pamin.rename(columns={"sitio": "sitio_PAmin", "PA": "PA_min"})
    m = m_ref.drop(columns=["sitio_PAmin", "PA_min", "PA_relevante", "sitio_PA_relevante"]).merge(pamin, on="id", how="left")
    m["PA_relevante"] = m.PA_donante.fillna(m.PA_min)
    m["sitio_PA_relevante"] = m.sitio_SPLET.fillna(m.sitio_PAmin)
    return m[m_ref.columns]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sitios", required=True)
    ap.add_argument("--moleculas", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    sitios0 = pd.read_csv(a.sitios)
    mol0 = pd.read_csv(a.moleculas)

    # control: without excluding anything, the recomputation reproduces the original fields
    rec = por_molecula(sitios0, mol0).set_index("id")
    ref = mol0.set_index("id").loc[rec.index]
    for c in ("PA_min", "PA_relevante"):
        assert np.allclose(rec[c], ref[c], equal_nan=True), f"the recomputation of {c} does not reproduce the original"
    for c in ("sitio_PAmin", "sitio_PA_relevante"):
        assert (rec[c].fillna("") == ref[c].fillna("")).all(), f"the recomputation of {c} does not reproduce the original"

    sitios = sitios0.copy()
    sitios["nota"] = ""
    for i, e in EXCLUIDOS:
        fila = (sitios.id == i) & (sitios.especie == e)
        assert fila.sum() == 1 and sitios.loc[fila, "sitio"].iloc[0] == "CH_alilico", (i, e)
        assert sitios.loc[fila, "PA"].iloc[0] < PA_MAX, f"{i} {e}: the PA is not anomalous"
        sitios.loc[fila, ["PA", "ETE"]] = np.nan
        sitios.loc[fila, "nota"] = NOTA
    mol = por_molecula(sitios, mol0)

    sitios.to_csv(out / "descriptores_por_sitio.csv", index=False)
    mol.to_csv(out / "mecanismos_por_molecula.csv", index=False)

    print(f"Sites with PA and ETE: {sitios0.PA.notna().sum()} -> {sitios.PA.notna().sum()} of {len(sitios)}")
    al = sitios[(sitios.sitio == "CH_alilico") & sitios.PA.notna()]
    fen = sitios[(sitios.sitio == "OH_fenolico") & sitios.PA.notna()]
    print(f"Allylic C-H with anion: n = {len(al)}; mean PA {al.PA.mean():.2f}; mean ETE {al.ETE.mean():.2f}")
    print(f"Phenolic O-H: n = {len(fen)}; mean PA {fen.PA.mean():.2f}")
    print(f"Written to {out}")


if __name__ == "__main__":
    main()
