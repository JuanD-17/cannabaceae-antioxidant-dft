"""
04_Table_S1_BDE_validation.py - Table S1 (suplementario): BDE calculadas y de referencia usadas para evaluar el protocolo.

Una fila por compuesto (5 fenoles O-H y 3 hidrocarburos C-H) mas dos filas de resumen (MAE, error medio, r). Mismos
valores que la Figure S1 (leen los mismos CSV). Error = calculado - referencia. La BDE de referencia de los fenoles
sustituidos es la del fenol mas el incremento recomendado del sustituyente (Borges dos Santos & Martinho Simoes 1998);
las incertidumbres se combinan en cuadratura. BHT se calculo pero no tiene valor recomendado: se declara en la nota.

Entradas : results/figure_inputs/{control_validacion,referencias_OH,validacion_CH}.csv
Salidas  : results/supplementary/tablas/Table_S1_BDE_validation.csv  (para Excel / Word)
           results/supplementary/tablas/Table_S1_BDE_validation.md   (vista de lectura)
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
import _estilo_figuras as E  # noqa: E402

SALIDA = E.OUT_SI / "tablas"
KJ = 4.184
INCERT_CH = {"ref-propeno": 0.4, "ref-tolueno": 0.6, "ref-1-4-ciclohexadieno": 2.9 / KJ}
ENLACE = {"ref-propeno": "C–H (allylic)", "ref-tolueno": "C–H (benzylic)", "ref-1-4-ciclohexadieno": "C–H (bis-allylic)"}
# numero de la referencia en la lista del Supporting Information (por orden de primera cita: Figure S1 -> 1, 2, 3);
# coincide con el pie de la Figure S1. Si Notes S1-S2 citan otras referencias antes, estos numeros se corren.
REF_N = {"OH": "1", "ref-propeno": "2", "ref-tolueno": "2", "ref-1-4-ciclohexadieno": "3"}
NOTAS = [
    "*n*, number of compounds; MAE, mean absolute error; mean error, mean of the signed errors; *r*, Pearson correlation coefficient. "
    "Error = calculated BDE − reference BDE. "
    "The uncertainty of each O–H reference value is the square root of the sum of the squares of the uncertainties of the phenol BDE and of the substituent increment. "
    "The reference value for 1,4-cyclohexadiene (321.7 ± 2.9 kJ/mol) was converted to kcal/mol.",
]
ORDEN_OH = ["Fenol", "p-Cresol", "4-Metoxifenol", "Hidroquinona", "Catecol"]      # BDE de referencia decreciente


def fila(comp, enlace, calc, ref, inc, n_ref):
    return {"Compound": comp, "Bond": enlace, "Calculated BDE (kcal/mol)": f"{calc:.2f}",
            "Reference BDE (kcal/mol)": f"{ref:.2f} ± {inc:.2f}" if enlace == "O–H" else f"{ref:.1f} ± {inc:.1f}",
            "Error (kcal/mol)": f"{calc - ref:+.2f}".replace("-", "−"), "Reference": n_ref}


def resumen(etq, extra, calc, ref, con_r):
    """Fila de resumen: n en la etiqueta y los estadisticos en una sola celda (columna 2; en Word se combinan las celdas 2 a 6)."""
    err = np.asarray(calc) - np.asarray(ref)
    r = f"; r = {np.corrcoef(calc, ref)[0, 1]:.3f}" if con_r else ""
    texto = f"MAE = {np.abs(err).mean():.2f}; mean error = {err.mean():+.2f}{r}".replace("-", "−")
    return {"Compound": f"{etq} ({extra}n = {len(err)})", "Bond": texto, "Calculated BDE (kcal/mol)": "",
            "Reference BDE (kcal/mol)": "", "Error (kcal/mol)": "", "Reference": ""}


def main():
    ctl = pd.read_csv(E.DATOS / "control_validacion.csv")
    ref = pd.read_csv(E.DATOS / "referencias_OH.csv").dropna(subset=["bde_lit_kcal"])
    a = ctl.merge(ref[["id", "bde_lit_kcal", "incertidumbre_kcal"]], on="id").set_index("id").loc[ORDEN_OH].reset_index()
    assert (abs(a.bde_lit - a.bde_lit_kcal) < 0.01).all(), "bde_lit de control_validacion no coincide con referencias_OH"
    # incertidumbre de la referencia O-H = cuadratura de la del fenol (2.3 kJ/mol) y la del incremento (Borges, Tabla 5), sin redondear antes
    incr_kj = {"Fenol": 0, "p-Cresol": 4, "4-Metoxifenol": 4, "Hidroquinona": 10, "Catecol": 8}
    esperado = a.id.map(lambda i: np.hypot(2.3, incr_kj[i]) / KJ)
    assert (abs(esperado - a.incertidumbre_kcal) < 0.006).all(), f"incertidumbre de referencias_OH no coincide con Borges: {list(zip(a.id, esperado.round(3), a.incertidumbre_kcal))}"
    b = pd.read_csv(E.DATOS / "validacion_CH.csv")
    b["inc"] = b.id.map(INCERT_CH)
    b = b.sort_values("BDE_exp_kcal", ascending=False)

    filas = [fila(E.nombre(r.id), "O–H", r.BDE_min, r.bde_lit_kcal, r.incertidumbre_kcal, REF_N["OH"]) for r in a.itertuples()]
    filas.append(resumen("O–H summary", "", a.BDE_min.to_numpy(), a.bde_lit_kcal.to_numpy(), True))
    filas += [fila(E.nombre(r.id), ENLACE[r.id], r.BDE_calculada_kcal, r.BDE_exp_kcal, r.inc, REF_N[r.id]) for r in b.itertuples()]
    filas.append(resumen("C–H summary", "spot check, ", b.BDE_calculada_kcal.to_numpy(), b.BDE_exp_kcal.to_numpy(), False))
    tabla = pd.DataFrame(filas)

    SALIDA.mkdir(parents=True, exist_ok=True)
    tabla.to_csv(SALIDA / "Table_S1_BDE_validation.csv", index=False, encoding="utf-8-sig")
    columnas = list(tabla.columns)
    md = ["| " + " | ".join(columnas) + " |", "|" + "|".join("---" for _ in columnas) + "|"]
    cursiva = lambda t: re.sub(r"\br = ", "*r* = ", re.sub(r"\bn = ", "*n* = ", t)).replace("p-Cresol", "*p*-Cresol")      # n, r y la p de p-cresol en cursiva (solo en el .md)
    md += ["| " + " | ".join(cursiva(str(f[c])) for c in columnas) + " |" for f in filas]
    md += [""] + [n + "  " for n in NOTAS]          # notas de la tabla (solo en el .md; el CSV queda como tabla de datos)
    (SALIDA / "Table_S1_BDE_validation.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    print(f"\nEscrito: {SALIDA / 'Table_S1_BDE_validation.csv'} y .md")


if __name__ == "__main__":
    main()
