"""
validation_ch.py - Compares the calculated C-H BDEs of propene, toluene and 1,4-cyclohexadiene with the reference values.

Reads the BDE of the three hydrocarbons (descriptors collected from data/orca_jobs/dft_jobs_valch with
collect_descriptors.py) and the reference values and sources of data/input/referencias_CH.csv (only the rows that
have a reference value are used), and writes validacion_CH.csv (read by Figure 1, Figure S1 and Table S1):
    BDE_calculada_kcal, BDE_exp_kcal, error = calculated - reference, short source.

Usage:
    python validation_ch.py --sitios <descriptores_por_sitio.csv of the dft_jobs_valch run> \
        --referencias ../data/input/referencias_CH.csv --out <folder>
"""
import argparse
from pathlib import Path

import pandas as pd

ORDEN = ["ref-propeno", "ref-tolueno", "ref-1-4-ciclohexadieno"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sitios", required=True)
    ap.add_argument("--referencias", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    calc = pd.read_csv(a.sitios).set_index("id")
    ref = pd.read_csv(a.referencias).dropna(subset=["bde_lit"]).set_index("id")
    assert sorted(ref.index) == sorted(ORDEN), f"unexpected reference compounds: {list(ref.index)}"
    filas = []
    for i in ORDEN:
        c, r = calc.loc[i, "BDE"], ref.loc[i, "bde_lit"]
        filas.append({"id": i, "BDE_calculada_kcal": round(c, 2), "BDE_exp_kcal": r, "error": round(c - r, 2),
                      "fuente": str(ref.loc[i, "fuente"]).split(",")[0]})
    t = pd.DataFrame(filas)
    t.to_csv(out / "validacion_CH.csv", index=False)
    print(t.to_string(index=False))
    print(f"MAE = {t.error.abs().mean():.2f}; mean error = {t.error.mean():+.2f} kcal/mol (n = {len(t)})")


if __name__ == "__main__":
    main()
