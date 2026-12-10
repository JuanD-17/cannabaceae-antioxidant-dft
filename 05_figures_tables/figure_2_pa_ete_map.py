"""
02_Figure_2_PA_ETE_map.py - Figure 2 (manuscrito): mapa PA-ETE de todos los sitios de abstraccion.

Que muestra: proton affinity (PA) frente a electron transfer enthalpy (ETE) de cada sitio O-H / C-H para el que se
calcularon ambos descriptores (108 sitios de 36 compuestos; se excluyen 6 con transferencia de proton, ver 00_excluir_aniones_con_transferencia.py). Como PA + ETE = BDE + constante (52.34 kcal/mol), las lineas
de BDE constante son antidiagonales: sitios sobre la misma linea tienen la misma BDE (HAT) y reparten esa energia de forma
distinta entre el primer y el segundo paso del SPLET.
Marcadores = tipo de sitio; colores = clase de compuesto; etiquetas grises = zonas que cita el texto (3.2, parrafo 4).
Leyendas fuera del grafico, debajo del eje x (no tapan puntos ni lineas).

Entrada : results/figure_inputs/descriptores_por_sitio.csv   (copia de resultados_etanol_v3)
Salida  : results/main/Figure_2_600dpi.tiff, Figure_2_1200dpi.tiff
Uso     : python 02_Figure_2_PA_ETE_map.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
import _estilo_figuras as E  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

SALIDA = E.OUT_MAIN
BDE_LINEAS = range(80, 111, 10)          # kcal/mol; los 108 sitios tienen BDE de 72.8 a 111.3 (no hay puntos hasta 60 ni desde 120)
# etiquetas de zona: texto -> posicion (PA, ETE) en coordenadas de datos, y alineacion
BDE_ETIQUETA_EN = {}      # linea -> valor de PA donde va su etiqueta (cuando en el borde taparia puntos)
ZONAS = {}                       # no labels inside the plot
FONT = 8.5                       # tamano de texto de esta figura (pt); el minimo de la guia de estilo es 7


def main():
    E.aplicar_estilo()
    plt.rcParams.update({"font.size": FONT, "axes.labelsize": FONT + 0.5, "xtick.labelsize": FONT,
                         "ytick.labelsize": FONT, "legend.fontsize": FONT})
    todos = pd.read_csv(E.DATOS / "descriptores_por_sitio.csv")
    df = todos.dropna(subset=["PA", "ETE"]).copy()

    # comprobacion del ciclo termodinamico: PA + ETE - BDE debe ser constante
    k = df.PA + df.ETE - df.BDE
    assert k.std() < 1e-6, f"PA + ETE - BDE no es constante (sd = {k.std():.4f})"
    k = float(k.iloc[0])
    print(f"sitios con PA y ETE: {len(df)} de {len(todos)}; moleculas: {df.id.nunique()}; PA+ETE-BDE = {k:.2f}")

    fig, ax = plt.subplots(figsize=(E.FIG_W, 5.0))
    pa_lim = (df.PA.min() - 5, df.PA.max() + 5)
    ete_lim = (df.ETE.min() - 6, df.ETE.max() + 8)

    etiquetas_bde = []
    # antidiagonales de BDE constante (lineas grises)
    for bde in BDE_LINEAS:
        x = np.array(pa_lim)
        ax.plot(x, bde + k - x, color="0.80", lw=0.7, zorder=0)
        if bde in BDE_ETIQUETA_EN:             # etiqueta dentro del grafico, en una zona sin puntos
            xe = BDE_ETIQUETA_EN[bde]
            etiquetas_bde.append(ax.annotate(f"BDE {bde}", (xe, bde + k - xe), fontsize=FONT - 0.5, color="0.45",
                                             rotation=-42, va="bottom", ha="center", xytext=(0, 2),
                                             textcoords="offset points", zorder=0, rotation_mode="anchor"))
            continue
        y_right = bde + k - pa_lim[1]         # cruce con el borde derecho (las etiquetas van abajo a la derecha)
        if ete_lim[0] + 2 < y_right < ete_lim[1] - 2:
            etiquetas_bde.append(ax.annotate(f"BDE {bde}", (pa_lim[1], y_right), fontsize=FONT - 0.5, color="0.45", rotation=-42,
                        va="bottom", ha="right", xytext=(-2, 2), textcoords="offset points", zorder=0, rotation_mode="anchor"))
        else:
            x_bottom = bde + k - ete_lim[0]       # cruce con el borde inferior
            if pa_lim[0] + 2 < x_bottom < pa_lim[1] - 2:
                etiquetas_bde.append(ax.annotate(f"BDE {bde}", (x_bottom, ete_lim[0]), fontsize=FONT - 0.5, color="0.45",
                            rotation=-42, va="bottom", ha="right", xytext=(-1, 3), textcoords="offset points",
                            zorder=0, rotation_mode="anchor"))

    for clase in E.CLASES:
        for sitio, g in df[df.clase == clase].groupby("sitio"):
            ax.scatter(g.PA, g.ETE, s=36, marker=E.MARCADOR.get(sitio, "o"), facecolor=E.COLOR[clase],
                       edgecolor="white", linewidth=0.6, alpha=0.92, zorder=3)

    for texto, d in ZONAS.items():             # etiquetas directas de zona (vacio: el tipo de sitio va solo en la leyenda)
        ax.text(*d["xy"], texto, ha=d["ha"], va="center", fontsize=FONT, color="0.25", style="italic",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.8), zorder=4)

    ax.set_xlim(*pa_lim)
    ax.set_ylim(*ete_lim)
    ax.set_xlabel("Proton affinity, PA (kcal/mol)")
    ax.set_ylabel("Electron transfer enthalpy, ETE (kcal/mol)")
    ax.grid(alpha=0.18, lw=0.4, zorder=0)
    ax.tick_params(width=0.6, length=3)

    clases = [Line2D([], [], marker="o", ls="", markersize=6.5, markerfacecolor=E.COLOR[c],
                     markeredgecolor="white", label=E.NOMBRE_CLASE[c]) for c in E.CLASES if (df.clase == c).any()]
    sitios = [Line2D([], [], marker=E.MARCADOR[s], ls="", markersize=6.5, markerfacecolor="0.45",
                     markeredgecolor="white", label=E.NOMBRE_SITIO[s]) for s in E.MARCADOR if (df.sitio == s).any()]
    l1 = ax.legend(handles=clases, loc="upper center", bbox_to_anchor=(0.5, -0.155), ncol=len(clases),
                   frameon=False, columnspacing=1.6, handletextpad=0.3, borderaxespad=0)
    ax.add_artist(l1)
    ax.legend(handles=sitios, loc="upper center", bbox_to_anchor=(0.5, -0.235), ncol=len(sitios),
              frameon=False, columnspacing=1.4, handletextpad=0.3, borderaxespad=0)

    fig.tight_layout()
    # angulo real de las antidiagonales en pantalla (depende de las escalas de los ejes): las etiquetas siguen la linea
    caja = ax.get_window_extent()
    px_x = caja.width / (pa_lim[1] - pa_lim[0])
    px_y = caja.height / (ete_lim[1] - ete_lim[0])
    angulo = float(np.degrees(np.arctan2(-px_y, px_x)))
    for t in etiquetas_bde:
        t.set_rotation(angulo)
    E.guardar_tiff(fig, SALIDA, "2")


if __name__ == "__main__":
    main()
