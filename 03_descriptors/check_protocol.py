"""
check_protocol.py - Checks that every species used in the results was calculated with the reported protocol.

It rebuilds the list of species used by collect_descriptors.py (same folders, same replacement rules) and reads the
ORCA input and output of each one:
  - r2SCAN-3c, SMD with ethanol (orca.inp);
  - unrestricted Kohn-Sham (UKS) for the open-shell species (radicals, radical cations, the H atom);
  - normal termination of ORCA (orca.out) and a final single-point energy.
Species of the folders that are replaced by a later one (for example methanol runs superseded by the ethanol runs of
dft_jobs_etanol130) are not used and are not checked.

Usage (from the repository root):
    python 03_descriptors/check_protocol.py
"""
import re
import sys
from pathlib import Path

import pandas as pd

JOBS = Path(__file__).resolve().parents[1] / "data" / "orca_jobs"
CARPETAS = ["dft_jobs", "dft_jobs_etanol130", "dft_jobs_recalc", "dft_jobs_recalc2", "dft_jobs_ch", "dft_jobs_cbda"]
SUSTITUIR = {"dft_jobs_recalc", "dft_jobs_recalc2"}
CONSERVAR = {"dft_jobs_ch", "dft_jobs_cbda"}


def indice(carpetas, sustituir, conservar):
    """Same species list as collect_descriptors.py (--jobs, --sustituir, --conservar)."""
    idx = pd.concat([pd.read_csv(JOBS / c / "indice_jobs.csv").assign(_carpeta=c) for c in carpetas], ignore_index=True)
    ids_nuevos = set(idx.loc[idx._carpeta.isin(sustituir), "id"]) - {"_atomo_H"}
    quitar = idx.id.isin(ids_nuevos) & ~idx._carpeta.isin(sustituir | conservar)
    idx = idx[~quitar]
    return idx.drop_duplicates(subset=["id", "especie"], keep="last").reset_index(drop=True)


def main():
    idx = indice(CARPETAS, SUSTITUIR, CONSERVAR)
    problemas = []
    for r in idx.itertuples():
        d = JOBS / Path(str(r.ruta).replace("\\", "/"))
        inp, out = d / "orca.inp", d / "orca.out"
        if not inp.exists() or not out.exists():
            problemas.append(f"{r.id}/{r.especie}: orca.inp or orca.out missing")
            continue
        t = inp.read_text(errors="ignore")
        o = out.read_text(errors="ignore")
        if "r2SCAN-3c" not in t:
            problemas.append(f"{r.id}/{r.especie}: not r2SCAN-3c")
        if not re.search(r'SMDsolvent\s+"ethanol"', t, flags=re.I):
            problemas.append(f"{r.id}/{r.especie}: SMD solvent is not ethanol")
        if r.mult > 1 and "UKS" not in t.upper():
            problemas.append(f"{r.id}/{r.especie}: open-shell species without UKS")
        if "ORCA TERMINATED NORMALLY" not in o or "FINAL SINGLE POINT ENERGY" not in o:
            problemas.append(f"{r.id}/{r.especie}: ORCA did not terminate normally")
    print(f"Species used: {len(idx)} (including the H atom); open shell: {int((idx.mult > 1).sum())}")
    if problemas:
        print(f"{len(problemas)} PROBLEM(S):")
        print("\n".join(" - " + p for p in problemas))
        sys.exit(1)
    print("All species: r2SCAN-3c, SMD ethanol, UKS for open-shell species, normal termination.")


if __name__ == "__main__":
    main()
