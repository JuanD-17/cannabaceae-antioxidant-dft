"""
07_analisis_mecanismos.py — Analisis por mecanismo, no por BDE global

Por que hace falta: el colector elige el sitio de menor BDE de cada molecula.
Esa regla esta sesgada hacia HAT y oculta el comportamiento real en solvente
polar protico. En metanol y etanol (el medio del ensayo es el que se indica con --solvente), la reaccion de fenoles con DPPH transcurre
mayoritariamente por SPLET, cuyo primer paso es la desprotonacion y esta
gobernado por la afinidad protonica, no por la BDE.

Este script selecciona el sitio relevante PARA CADA MECANISMO (definiciones que se
declaran en Metodos; los carboxilos NUNCA cuentan como sitio donante: se desprotonan
con facilidad pero el carboxilato no cede electrones):
  HAT      BDE_min      sitio de menor BDE de la molecula, de cualquier tipo (O-H o C-H)
           BDE_HAT_OH   sitio de menor BDE entre los O-H donantes (fenolico o enolico)
  SPLET    PA_donante   sitio de menor PA entre los O-H donantes (fenolico o enolico), con su ETE
           PA_relevante = PA_donante si la molecula tiene sitio donante; si no (terpenoides), la menor
                          PA de cualquiera de sus sitios (alifatico o C-H)
           PA_min       diagnostico: menor PA de cualquier sitio, carboxilos incluidos
  SET-PT   gobernado por el IP, que es propiedad de la molecula

y separa ademas los sitios O-H de los C-H, porque son quimicamente distintos
aunque su BDE coincida.

Uso:
    python 07_analisis_mecanismos.py --sitios resultados_dft/descriptores_por_sitio.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ORDEN = ["referencia", "validacion", "cannabinoide", "terpeno"]
COLOR = {"referencia": "#55A868", "validacion": "#8172B2",
         "cannabinoide": "#4C72B0", "terpeno": "#C44E52"}


DONANTES = {"OH_fenolico", "OH_enol"}


def resumen(df, col, etiqueta, log):
    log(f"\n--- {etiqueta} ---")
    t = (df.groupby("clase")[col]
           .agg(n="count", media="mean", de="std", minimo="min", maximo="max")
           .reindex([c for c in ORDEN if c in df.clase.unique()]))
    log(t.to_string(float_format=lambda x: f"{x:8.2f}"))

    # separacion entre polifenoles de referencia y terpenos
    a = df.loc[df.clase == "referencia", col].dropna()
    b = df.loc[df.clase == "terpeno", col].dropna()
    if len(a) > 1 and len(b) > 1:
        s = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) /
                    (len(a) + len(b) - 2))
        d = (b.mean() - a.mean()) / s if s else np.nan
        log(f"\n  referencia vs terpeno:  diferencia {b.mean() - a.mean():+6.1f} kcal/mol"
            f"   d de Cohen {d:5.2f}")
        if abs(d) > 2:
            log("  separacion grande: este descriptor discrimina entre clases")
        elif abs(d) > 0.8:
            log("  separacion moderada")
        else:
            log("  sin separacion util")
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sitios", default="resultados_dft/descriptores_por_sitio.csv")
    ap.add_argument("--out", default="resultados_dft")
    ap.add_argument("--metabolitos", default="metabolitos.csv",
                    help="lista completa de compuestos (para contar los que no tienen ningun sitio)")
    args = ap.parse_args()

    out = Path(args.out); out.mkdir(exist_ok=True)
    rep = open(out / "analisis_mecanismos.txt", "w", encoding="utf-8")

    def log(m=""):
        print(m); rep.write(str(m) + "\n")

    df = pd.read_csv(args.sitios)
    df["tipo"] = np.where(df.sitio.str.startswith("OH"), "O-H", "C-H")

    log("ANALISIS POR MECANISMO")
    log(f"sitios: {len(df)}   moleculas: {df.id.nunique()}")
    log(f"sitios O-H: {(df.tipo == 'O-H').sum()}   sitios C-H: {(df.tipo == 'C-H').sum()}")

    # --- compuestos del conjunto frente a compuestos con algun sitio ---
    try:
        todos = pd.read_csv(args.metabolitos)[["id", "clase"]]
        sin_sitio = sorted(set(todos.id) - set(df.id))
        log(f"compuestos del conjunto: {len(todos)}   con al menos un sitio de abstraccion: {df.id.nunique()}")
        if sin_sitio:
            log("  sin ningun sitio enumerado (no entran en los descriptores): " + ", ".join(sin_sitio))
        log("  por clase en el conjunto:  " + str(todos.clase.value_counts().to_dict()))
        log("  por clase con sitios:      " + str(df.groupby("clase").id.nunique().to_dict()))
    except FileNotFoundError:
        log("(no se encontro metabolitos.csv: no se cuentan los compuestos sin sitio)")

    # --- seleccion por mecanismo ---
    hat = df.loc[df.groupby("id").BDE.idxmin()][["id", "clase", "sitio", "BDE"]]
    hat = hat.rename(columns={"sitio": "sitio_HAT", "BDE": "BDE_min"})

    don = df[df.sitio.isin(DONANTES)].dropna(subset=["PA"])
    hat_oh = don.loc[don.groupby("id").BDE.idxmin()][["id", "sitio", "BDE"]]
    hat_oh = hat_oh.rename(columns={"sitio": "sitio_HAT_OH", "BDE": "BDE_HAT_OH"})
    splet = don.loc[don.groupby("id").PA.idxmin()][["id", "sitio", "PA", "ETE"]]
    splet = splet.rename(columns={"sitio": "sitio_SPLET", "PA": "PA_donante", "ETE": "ETE_donante"})

    con_pa = df.dropna(subset=["PA"])
    pamin = con_pa.loc[con_pa.groupby("id").PA.idxmin()][["id", "sitio", "PA"]]
    pamin = pamin.rename(columns={"sitio": "sitio_PAmin", "PA": "PA_min"})

    ip = df.groupby("id").IP.first().rename("IP")

    m = (hat.merge(hat_oh, on="id", how="left").merge(splet, on="id", how="left")
            .merge(pamin, on="id", how="left").merge(ip, on="id", how="left"))
    m["PA_relevante"] = m.PA_donante.fillna(m.PA_min)
    m["sitio_PA_relevante"] = m.sitio_SPLET.fillna(m.sitio_PAmin)
    ref = m.loc[m.id == "Trolox"]
    if len(ref):
        for c in ("BDE_min", "BDE_HAT_OH", "PA_donante", "ETE_donante", "IP"):
            m[c + "_rel_Trolox"] = m[c] - ref[c].iloc[0]
    m = m.sort_values("PA_relevante")

    log("\n" + "=" * 92)
    log("SITIO RELEVANTE POR MECANISMO")
    log("=" * 92)
    log(m.to_string(index=False, float_format=lambda x: f"{x:8.2f}"))

    log("\n" + "=" * 92)
    log("CAPACIDAD DE DISCRIMINAR DE CADA DESCRIPTOR")
    log("=" * 92)
    resumen(m, "BDE_min", "HAT: BDE del sitio mas debil (cualquier tipo, O-H o C-H)", log)
    resumen(m.dropna(subset=["BDE_HAT_OH"]), "BDE_HAT_OH",
            "HAT: BDE minima entre los O-H donantes (fenolico o enolico); los terpenoides no tienen", log)
    resumen(m, "PA_relevante",
            "SPLET: PA del sitio donante (terpenoides: menor PA de cualquier sitio, que NO es donante)", log)
    resumen(m, "PA_min", "DIAGNOSTICO: PA minima sin excluir carboxilos (sobrestima a Trolox, clorogenico, CBDA, CBGA, THCA)", log)
    resumen(m, "IP", "SET-PT: potencial de ionizacion", log)

    log("\n" + "=" * 92)
    log("BDE POR TIPO DE SITIO")
    log("=" * 92)
    log(df.groupby(["clase", "tipo"]).BDE
          .agg(n="count", media="mean", minimo="min")
          .to_string(float_format=lambda x: f"{x:8.2f}"))

    m.to_csv(out / "mecanismos_por_molecula.csv", index=False)

    # --- figura ---
    try:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 3, figsize=(15, 5))
        for k, (col, titulo, xlab) in enumerate([
                ("BDE_min", "HAT", "BDE minima (kcal/mol)"),
                ("PA_relevante", "SPLET", "PA del sitio donante (kcal/mol)"),
                ("IP", "SET-PT", "Potencial de ionizacion (kcal/mol)")]):
            clases = [c for c in ORDEN if c in m.clase.unique()]
            datos = [m.loc[m.clase == c, col].dropna() for c in clases]
            etiquetas = [c for c, d in zip(clases, datos) if len(d)]
            visibles = [d for d in datos if len(d)]
            try:
                bp = ax[k].boxplot(visibles, orientation="horizontal",
                                   patch_artist=True, tick_labels=etiquetas)
            except TypeError:                      # matplotlib < 3.10
                bp = ax[k].boxplot(visibles, vert=False, patch_artist=True,
                                   tick_labels=etiquetas)
            for parche, c in zip(bp["boxes"], [c for c, d in zip(clases, datos) if len(d)]):
                parche.set_facecolor(COLOR.get(c, "gray")); parche.set_alpha(.45)
            for i, d in enumerate([d for d in datos if len(d)]):
                ax[k].scatter(d, np.random.default_rng(0).normal(i + 1, .06, len(d)), s=24,
                              color=COLOR.get(clases[i], "gray"), zorder=3)
            ax[k].set_title(titulo); ax[k].set_xlabel(xlab)
            ax[k].grid(axis="x", alpha=.25)
        plt.tight_layout()
        plt.savefig(out / "mecanismos_por_clase.png", dpi=150)
        plt.close()
        log(f"\nFigura: {out}/mecanismos_por_clase.png")
    except Exception as e:
        log(f"\n(sin figura: {e})")

    log(f"Tabla:  {out}/mecanismos_por_molecula.csv")
    log(f"Reporte: {out}/analisis_mecanismos.txt")
    rep.close()


if __name__ == "__main__":
    main()
