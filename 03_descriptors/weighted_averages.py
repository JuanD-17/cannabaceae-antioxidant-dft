"""
weighted_averages.py - DFT descriptors weighted by the relative composition of each Cannabis sativa sample (Table 1).

For each sample, the detected analytes are expressed as a percentage of the sum of the detected analytes of that
sample, and the weighted mean of each descriptor is calculated (eq. 8 of the manuscript):
    mean = sum(w_i * x_i) / sum(w_i)
where the sum runs over the analytes that have a value for that descriptor. The `cobertura_*_pct` columns give the
percentage of the composition that has a value (for example, terpenoids have no donor O-H). Analytes below the
method detection limit (empty cells in the composition files) are not included. The table is descriptive.

Only the relative composition within each sample is used. Only the Cannabis sativa samples (CANN-01 to CANN-03) are
weighted; the Humulus lupulus sample (LUP-01) is listed in Table S4 but is not part of this calculation.

Descriptors (from mecanismos_por_molecula.csv, kcal/mol, electronic energy in ethanol):
  BDE_min      HAT, lowest BDE of any site (O-H or C-H)
  BDE_HAT_OH   HAT, lowest BDE among the donor O-H (empty for terpenoids)
  PA_relevante SPLET, lowest PA of the donor O-H (if there is none, the lowest PA of any site)
  IP           SET-PT, property of the molecule

Usage:
    python weighted_averages.py --moleculas <mecanismos_por_molecula.csv> --composicion ../data/input --out <folder>
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

DESC = ["BDE_min", "BDE_HAT_OH", "PA_relevante", "IP"]
MUESTRAS = ["CANN-01", "CANN-02", "CANN-03"]


def ponderar(comp, muestras, mec, fraccion):
    filas, detalle = [], []
    for m in muestras:
        c = comp.dropna(subset=[m])
        tot = c[m].sum()
        rel = {r.id: 100 * r[m] / tot for _, r in c.iterrows()}
        fila = {"fraccion": fraccion, "muestra": m, "n_analitos": len(rel)}
        for d in DESC:
            val = {a: mec.loc[a, d] if a in mec.index else np.nan for a in rel}
            ok = {a: w for a, w in rel.items() if pd.notna(val[a])}
            cob = sum(ok.values())
            fila[d] = sum(w * val[a] for a, w in ok.items()) / cob if cob else np.nan
            fila[f"cobertura_{d}_pct"] = cob
        filas.append(fila)
        for a, w in rel.items():
            detalle.append({"fraccion": fraccion, "muestra": m, "analito": a, "pct_relativo": round(w, 2),
                            **{d: (mec.loc[a, d] if a in mec.index else np.nan) for d in DESC}})
    return filas, detalle


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--moleculas", required=True)
    ap.add_argument("--composicion", required=True, help="folder with the two composition CSV files")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    comp_dir, out = Path(a.composicion), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    mec = pd.read_csv(a.moleculas).set_index("id")
    can = pd.read_csv(comp_dir / "composition_cannabinoids_mg_per_g.csv")
    ter = pd.read_csv(comp_dir / "composition_terpenes_ug_per_g.csv")
    f1, d1 = ponderar(can, MUESTRAS, mec, "cannabinoides")
    f2, d2 = ponderar(ter, MUESTRAS, mec, "terpenos")
    tabla = pd.DataFrame(f1 + f2)
    det = pd.DataFrame(d1 + d2)
    tabla.round(2).to_csv(out / "descriptores_ponderados_por_muestra.csv", index=False)
    det.round(2).to_csv(out / "composicion_relativa_y_descriptores.csv", index=False)
    pd.set_option("display.width", 200)
    cols = ["fraccion", "muestra", "n_analitos"] + DESC
    print(tabla[cols].round(2).to_string(index=False))
    print("\nCoverage (% of the composition with a value):")
    print(tabla[["fraccion", "muestra"] + [f"cobertura_{d}_pct" for d in DESC]].round(1).to_string(index=False))
    print(f"\nTables in {out}/")


if __name__ == "__main__":
    main()
