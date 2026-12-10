"""
06_Data_S1_compounds.py - Data S1, hoja "Compounds": descriptores del enlace mas debil y del O-H donante de cada compuesto.

Una fila por compuesto (36), dos decimales, celdas VACIAS donde no aplica (los terpenoides no tienen O-H donante; un campo
vacio mantiene la columna numerica en Excel). El O-H donante para SPLET es el O-H fenolico o enolico de MENOR PA (no de menor BDE;
ver 07_analisis_mecanismos.py), con su ETE; los carboxilos y los O-H alifaticos nunca cuentan como donantes.
Sustituye a la antigua Table S3 (36 filas x 9 columnas, demasiado larga para el PDF): se entrega como segunda hoja del Excel
Data S1 (la primera es Data_S1_all_sites.csv, hoja "Sites"). Orden: clase y BDE minima creciente.

Entrada : results/figure_inputs/mecanismos_por_molecula.csv
Salida  : results/supplementary/datos/Data_S1_compounds.csv
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
import _estilo_figuras as E  # noqa: E402

SALIDA = E.OUT_SI / "datos"


def main():
    m = pd.read_csv(E.DATOS / "mecanismos_por_molecula.csv")
    assert len(m) == 36 and m.PA_donante.notna().sum() == 24, "conteos distintos de lo esperado"
    m["orden_clase"] = m.clase.map({c: i for i, c in enumerate(E.CLASES)})
    m = m.sort_values(["orden_clase", "BDE_min"]).reset_index(drop=True)
    t = pd.DataFrame({"Compound": [E.nombre(i) for i in m.id], "Class": m.clase.map(E.NOMBRE_CLASE),
                      "Weakest bond": m.sitio_HAT.map(E.NOMBRE_SITIO),
                      "BDE of weakest bond (kcal/mol)": m.BDE_min.round(2),
                      "Lowest O–H BDE (kcal/mol)": m.BDE_HAT_OH.round(2),
                      "IP (kcal/mol)": m.IP.round(2),
                      "PA of donor O–H (kcal/mol)": m.PA_donante.round(2),
                      "ETE of donor O–H (kcal/mol)": m.ETE_donante.round(2),
                      "Lowest PA of any site (kcal/mol)": m.PA_min.round(2)})
    SALIDA.mkdir(parents=True, exist_ok=True)
    t.to_csv(SALIDA / "Data_S1_compounds.csv", index=False, encoding="utf-8-sig")
    print(f"{len(t)} compuestos, {t.shape[1]} columnas")
    print(f"Escrito: {SALIDA / 'Data_S1_compounds.csv'}")


if __name__ == "__main__":
    main()
