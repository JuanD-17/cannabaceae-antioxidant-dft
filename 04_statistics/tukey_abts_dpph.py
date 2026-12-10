"""
02_Tukey_ABTS_DPPH.py - ANOVA de una via y prueba de Tukey HSD entre los cuatro extractos del articulo, por ensayo y dilucion.

Extractos: Cannabis sativa "citrica" y "oscura", Humulus lupulus fruto (cono) y hoja. Trema micrantha NO entra (no se reporta).
Datos: datos_entrada/datos_abts_dpph.csv (lecturas por replica del laboratorio; 3 replicas por extracto, ensayo y dilucion).
Para cada combinacion de ensayo (ABTS, DPPH) y dilucion (10, 50): ANOVA de una via entre los 4 extractos y Tukey HSD de las
6 comparaciones por pares (scipy.stats.tukey_hsd). La estimacion es la diferencia de medias (primer extracto - segundo).

Salidas: resultados/pairwise_antioxidant_comparisons.csv (mismo formato que usa 03_Figure_3_...: dilution;comparison;
         ABTS_estimate;ABTS_pvalue;DPPH_estimate;DPPH_pvalue) y resultados/anova_ABTS_DPPH.csv
Uso:     python 02_Tukey_ABTS_DPPH.py
"""
from pathlib import Path

import pandas as pd
from scipy.stats import f_oneway, tukey_hsd

BASE = Path(__file__).resolve().parents[1]
DATOS = BASE / "data" / "input" / "abts_dpph_replicates.csv"
SALIDA = BASE / "results" / "statistics"

# nombre en el archivo de datos -> nombre en la salida (el que lee la figura)
EXTRACTOS = {"Cannabis sativa (citrica)": "Cannabis_sativa_(citrica)",
             "Cannabis sativa (oscura)": "Cannabis_sativa_(oscura)",
             "Humulus lupulus (fruto)": "Humulus_lupulus_(fruto)",
             "Humulus lupulus (Hoja)": "Humulus_lupulus_(Hoja)"}
# orden de las comparaciones (primero - segundo), el mismo del archivo original
PARES = [("Cannabis sativa (oscura)", "Cannabis sativa (citrica)"),
         ("Humulus lupulus (fruto)", "Cannabis sativa (citrica)"),
         ("Humulus lupulus (Hoja)", "Cannabis sativa (citrica)"),
         ("Humulus lupulus (fruto)", "Cannabis sativa (oscura)"),
         ("Humulus lupulus (Hoja)", "Cannabis sativa (oscura)"),
         ("Humulus lupulus (Hoja)", "Humulus lupulus (fruto)")]
METODOS = ("ABTS", "DPPH")
DILUCIONES = (10, 50)


def main():
    d = pd.read_csv(DATOS)
    d = d[d.variedad.isin(EXTRACTOS)]
    assert len(d) == 48 and (d.groupby(["variedad", "dilucion", "metodo"]).size() == 3).all()
    nombres = list(EXTRACTOS)
    filas, anova = [], []
    for dil in DILUCIONES:
        fila = {pa: {"dilution": dil, "comparison": f"{EXTRACTOS[pa[0]]}-{EXTRACTOS[pa[1]]}"} for pa in PARES}
        for met in METODOS:
            x = d[(d.metodo == met) & (d.dilucion == dil)]
            grupos = [x[x.variedad == v].resultado.to_numpy() for v in nombres]
            f = f_oneway(*grupos)
            anova.append({"assay": met, "dilution": dil, "F": f.statistic, "df_between": len(nombres) - 1,
                          "df_within": len(x) - len(nombres), "p": f.pvalue})
            t = tukey_hsd(*grupos)
            for pa in PARES:
                i, j = nombres.index(pa[0]), nombres.index(pa[1])
                fila[pa][f"{met}_estimate"] = grupos[i].mean() - grupos[j].mean()
                fila[pa][f"{met}_pvalue"] = t.pvalue[i, j]
        filas += list(fila.values())
    SALIDA.mkdir(parents=True, exist_ok=True)
    out = pd.DataFrame(filas)[["dilution", "comparison", "ABTS_estimate", "ABTS_pvalue", "DPPH_estimate", "DPPH_pvalue"]]
    out.to_csv(SALIDA / "pairwise_antioxidant_comparisons.csv", sep=";", index=False, encoding="utf-8-sig",
               float_format="%.8g")
    pd.DataFrame(anova).to_csv(SALIDA / "anova_ABTS_DPPH.csv", index=False, float_format="%.6g")
    print(pd.DataFrame(anova).to_string(index=False))
    print()
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
