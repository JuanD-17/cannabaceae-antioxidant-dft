"""
check_numbers.py - Checks that the numbers quoted in the manuscript are reproduced by the results/ folder.

Run at the end of run_analysis.sh. It stops with an error (and lists what failed) if any number differs.
Tolerance: 0.006 kcal/mol (the manuscript gives two decimals).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "results"
TOL = 0.006
fallos, n_ok = [], 0


def comprobar(nombre, obtenido, esperado, tol=TOL):
    global n_ok
    if abs(float(obtenido) - float(esperado)) <= tol:
        n_ok += 1
    else:
        fallos.append(f"{nombre}: obtained {float(obtenido):.4f}, expected {esperado}")


def igual(nombre, obtenido, esperado):
    global n_ok
    if obtenido == esperado:
        n_ok += 1
    else:
        fallos.append(f"{nombre}: obtained {obtenido}, expected {esperado}")


sitios = pd.read_csv(R / "figure_inputs" / "descriptores_por_sitio.csv")
crudo = pd.read_csv(R / "intermediate" / "descriptors" / "descriptores_por_sitio.csv")
mol = pd.read_csv(R / "figure_inputs" / "mecanismos_por_molecula.csv").set_index("id")

# --- counts (Methods, Figure 1) ---
igual("compounds", sitios.id.nunique(), 36)
igual("sites", len(sitios), 181)
igual("anions before exclusion", int(crudo.PA.notna().sum()), 114)
igual("sites with PA and ETE", int(sitios.PA.notna().sum()), 108)
igual("structures (36 neutral + 36 cation + 181 radicals + 114 anions)",
      sitios.id.nunique() * 2 + len(sitios) + int(crudo.PA.notna().sum()), 367)
igual("sites by type", sitios.sitio.value_counts().to_dict(),
      {"CH_alilico": 95, "OH_fenolico": 45, "CH_bencilico": 17, "OH_alifatico": 16, "OH_carboxilo": 6, "OH_enol": 2})

# --- thermodynamic cycle: PA + ETE = BDE + constant (Methods) ---
k = (sitios.PA + sitios.ETE - sitios.BDE).dropna()
comprobar("PA + ETE - BDE (constant of the cycle)", k.mean(), 42.54, tol=0.01)
comprobar("PA + ETE - BDE (spread)", k.max() - k.min(), 0.0, tol=0.01)

# --- validation (Figure 1, Figure S1, Table S1) ---
oh = pd.read_csv(R / "figure_inputs" / "control_validacion.csv")
err = oh.BDE_min - oh.bde_lit
comprobar("O-H MAE", err.abs().mean(), 2.17)
comprobar("O-H mean error", err.mean(), 2.17)
comprobar("O-H r", np.corrcoef(oh.BDE_min, oh.bde_lit)[0, 1], 0.977, tol=0.0006)
ch = pd.read_csv(R / "figure_inputs" / "validacion_CH.csv").set_index("id")
comprobar("C-H MAE", ch.error.abs().mean(), 1.67)
comprobar("C-H mean error", ch.error.mean(), 1.16)
for i, v in {"ref-propeno": 89.65, "ref-tolueno": 93.19, "ref-1-4-ciclohexadieno": 76.13}.items():
    comprobar(f"calculated BDE {i}", ch.loc[i, "BDE_calculada_kcal"], v, tol=0.0001)
for i, v in {"Fenol": 91.88, "p-Cresol": 88.66, "4-Metoxifenol": 84.53, "Hidroquinona": 84.72, "Catecol": 83.96}.items():
    comprobar(f"calculated BDE {i}", oh.set_index("id").loc[i, "BDE_min"], v)

# --- Table 1: composition-weighted descriptors ---
pond = pd.read_csv(R / "weighted_averages" / "descriptores_ponderados_por_muestra.csv").set_index(["fraccion", "muestra"])
esperado = {
    ("cannabinoides", "CANN-01"): (75.27, 90.48, 51.93, 110.60), ("cannabinoides", "CANN-02"): (75.50, 90.94, 51.48, 111.09),
    ("cannabinoides", "CANN-03"): (76.35, 91.49, 50.82, 110.83), ("terpenos", "CANN-01"): (84.21, None, 88.94, 110.51),
    ("terpenos", "CANN-02"): (84.60, None, 85.63, 110.42), ("terpenos", "CANN-03"): (84.07, None, 89.04, 109.81)}
for clave, vals in esperado.items():
    for col, v in zip(["BDE_min", "BDE_HAT_OH", "PA_relevante", "IP"], vals):
        if v is not None:
            comprobar(f"Table 1 {clave} {col}", pond.loc[clave, col], v)

# --- individual compounds quoted in the text ---
comprobar("THCA weakest bond BDE", mol.loc["THCA", "BDE_min"], 75.28)

# --- Table S2 ---
t2 = sitios.groupby("sitio").agg(n=("BDE", "size"), con_anion=("PA", "count"))
igual("Table S2 sites with anion", t2.con_anion.to_dict(),
      {"CH_alilico": 39, "CH_bencilico": 0, "OH_alifatico": 16, "OH_carboxilo": 6, "OH_enol": 2, "OH_fenolico": 45})

# --- statistics: 4 extracts -> 6 contrasts x 2 dilutions ---
pw = pd.read_csv(R / "statistics" / "pairwise_antioxidant_comparisons.csv", sep=";")
igual("pairwise contrasts (6 per dilution x 2)", len(pw), 12)

if fallos:
    print(f"{len(fallos)} CHECK(S) FAILED ({n_ok} passed):")
    print("\n".join(" - " + f for f in fallos))
    sys.exit(1)
print(f"All {n_ok} checks passed: the numbers quoted in the manuscript are reproduced.")
