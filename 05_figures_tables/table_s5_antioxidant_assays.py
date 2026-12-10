"""
07_Table_S5_antioxidant_assays.py - Table S5 (suplementario): ABTS y DPPH por extracto y dilucion (media +- DE, n = 3).

Se calcula desde las lecturas por replica del laboratorio (datos_abts_dpph.csv, 72 filas; copia de
qsar/ABTS_DPPH_Analysis/data/processed/, identica al xlsx original). Solo los 4 extractos del articulo (Trema micrantha no se usa).
Corrige la tabla Word anterior: (1) en ABTS el cono ('fruto') y la hoja de H. lupulus estaban intercambiados; (2) la ultima fila
(Fruit, dilucion 10) era Trema micrantha 'flor'; (3) varios decimales difieren en 0.01 por redondeo manual.
DE = desviacion estandar muestral (n - 1). Unidades: DPPH mmol TE/L; ABTS (T-AOC) mmol TE/L (patron Trolox).

Entrada : results/figure_inputs/datos_abts_dpph.csv
Salidas : results/supplementary/tablas/Table_S5_antioxidant_assays.csv / .md
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
import _estilo_figuras as E  # noqa: E402

BASE = E.OUT_SI
EXTRACTOS = [("Cannabis sativa (citrica)", "*C. sativa* \"citrus\"", "Flower"),
             ("Cannabis sativa (oscura)", "*C. sativa* \"dark\"", "Flower"),
             ("Humulus lupulus (fruto)", "*H. lupulus*", "Cone"),
             ("Humulus lupulus (Hoja)", "*H. lupulus*", "Leaf")]
TITULO = ("**Table S5.** Experimental antioxidant capacity of Cannabaceae plant extracts measured by DPPH and ABTS assays "
          "at different dilution levels.")


def main():
    d = pd.read_csv(E.DATOS / "datos_abts_dpph.csv")
    assert len(d) == 72 and (d.groupby(["variedad", "dilucion", "metodo"]).size() == 3).all()
    filas = []
    for var, nombre, parte in EXTRACTOS:
        for dil in (10, 50):
            f = {"Extract": nombre, "Part": parte, "Dilution": f"1:{dil}"}
            for met, col in (("DPPH", "DPPH (mmol TE/L)"), ("ABTS", "ABTS (mmol TE/L)")):
                x = d[(d.variedad == var) & (d.dilucion == dil) & (d.metodo == met)].resultado
                f[col] = f"{x.mean():.2f} ± {x.std():.2f}"
            filas.append(f)
    t = pd.DataFrame(filas)
    t.to_csv(BASE / "tablas" / "Table_S5_antioxidant_assays.csv", index=False, encoding="utf-8-sig")
    cab = "| " + " | ".join(t.columns) + " |\n|" + "---|" * len(t.columns) + "\n"
    cuerpo = "".join("| " + " | ".join(r) + " |\n" for r in t.astype(str).values)
    md = TITULO + "\n\n" + cab + cuerpo
    (BASE / "tablas" / "Table_S5_antioxidant_assays.md").write_text(md, encoding="utf-8")
    print(md)


if __name__ == "__main__":
    main()
