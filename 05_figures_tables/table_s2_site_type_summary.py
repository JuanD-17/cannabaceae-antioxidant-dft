"""
05_Table_S2_site_type_summary.py - Table S2 (suplementario) y archivo de datos con los 181 sitios.

Table S2 (en el documento): descriptores medios por tipo de sitio (media +- desviacion estandar muestral, n - 1), con el numero
de sitios y de sitios con anion. Apoya las cifras de 3.2 (carboxilicos, fenolicos, C-H alilicos).
Data S1 (archivo aparte, CSV): los 181 sitios completos, un decimal mas (dos decimales), con celdas vacias donde no hay PA/ETE.
Reemplaza a la tabla de 181 filas que se planteo primero (demasiado larga para el documento).

Entrada : results/figure_inputs/descriptores_por_sitio.csv
Salidas : results/supplementary/tablas/Table_S2_site_type_summary.csv / .md   (Table S2, para Word)
          results/supplementary/datos/Data_S1_all_sites.csv                    (181 sitios, archivo de apoyo)
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
import _estilo_figuras as E  # noqa: E402

BASE = E.OUT_SI
ORDEN = ["OH_fenolico", "OH_enol", "OH_carboxilo", "OH_alifatico", "CH_alilico", "CH_bencilico"]
TITULO = ("**Table S2.** Mean ± standard deviation of the descriptors by site type (kcal/mol). PA and ETE are averaged "
          "over the sites with a calculated anion; the 181 individual sites are listed in Data S1.")
NOTA_DATA = "PA and ETE excluded (proton transfer in the anion)"
NOTA = None                      # no note below the table: the description is in the title


def media_sd(x):
    x = x.dropna()
    if len(x) == 0:
        return "–"
    return f"{x.mean():.1f} ± {x.std():.1f}".replace("-", "−") if len(x) > 2 else f"{x.mean():.1f}".replace("-", "−")


def main():
    d = pd.read_csv(E.DATOS / "descriptores_por_sitio.csv")
    con_anion = d.dropna(subset=["PA", "ETE"])
    k = con_anion.PA + con_anion.ETE - con_anion.BDE
    assert len(d) == 181 and len(con_anion) == 108 and k.std() < 1e-6, "conteos o ciclo termodinamico distintos de lo esperado"

    filas = []
    for s in ORDEN:
        g = d[d.sitio == s]
        a = g.dropna(subset=["PA", "ETE"])
        filas.append({"Site type": E.NOMBRE_SITIO[s], "Sites (n)": len(g), "Sites with anion": len(a),
                      "BDE": media_sd(g.BDE), "PDE": media_sd(g.PDE), "PA": media_sd(a.PA), "ETE": media_sd(a.ETE)})
    t = pd.DataFrame(filas)
    assert t["Sites (n)"].sum() == 181 and t["Sites with anion"].sum() == 108
    (BASE / "tablas").mkdir(parents=True, exist_ok=True)
    t.to_csv(BASE / "tablas" / "Table_S2_site_type_summary.csv", index=False, encoding="utf-8-sig")
    cols = list(t.columns)
    md = [TITULO, "", "| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    md += ["| " + " | ".join(str(v) for v in fila) + " |" for fila in t.itertuples(index=False)]
    if NOTA:
        md += ["", NOTA]
    (BASE / "tablas" / "Table_S2_site_type_summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")

    # Data S1: los 181 sitios, un renglon por sitio, dos decimales, vacio donde no hay valor
    d["Atom"] = d.especie.str.extract(r"_(\d+)$")[0].astype(int)
    d["orden_clase"] = d.clase.map({c: i for i, c in enumerate(E.CLASES)})
    d = d.sort_values(["orden_clase", "id", "Atom"]).reset_index(drop=True)
    datos = pd.DataFrame({"Compound": [E.nombre(i) for i in d.id], "Class": d.clase.map(E.NOMBRE_CLASE),
                          "Site type": d.sitio.map(E.NOMBRE_SITIO), "Atom": d.Atom,
                          "BDE (kcal/mol)": d.BDE.round(2), "IP (kcal/mol)": d.IP.round(2), "PDE (kcal/mol)": d.PDE.round(2),
                          "PA (kcal/mol)": d.PA.round(2), "ETE (kcal/mol)": d.ETE.round(2),
                          "Note": d.nota.fillna("").map(lambda t: NOTA_DATA if t else "")})
    (BASE / "datos").mkdir(parents=True, exist_ok=True)
    datos.to_csv(BASE / "datos" / "Data_S1_all_sites.csv", index=False, encoding="utf-8-sig")
    print(t.to_string(index=False))
    print(f"\nData S1: {len(datos)} filas, {datos['PA (kcal/mol)'].notna().sum()} con PA y ETE")
    print(f"Escrito: {BASE / 'tablas' / 'Table_S2_site_type_summary.csv'}, .md y {BASE / 'datos' / 'Data_S1_all_sites.csv'}")


if __name__ == "__main__":
    main()
