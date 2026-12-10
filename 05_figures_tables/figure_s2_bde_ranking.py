"""
02_Figure_S2_BDE_ranking.py - Figure S2 (suplementario): BDE minima de cada una de las 36 moleculas, por clase.

Diseno (v3: un panel por clase):
cuatro paneles apilados con el MISMO eje x (BDE minima), uno por clase de compuesto, sin titulos de panel (los explica el pie):
  A antioxidantes de referencia (8)   B fenoles de validacion (6)   C cannabinoides (10)   D terpenoides (12)
Dentro de cada panel los compuestos van ordenados de menor a mayor BDE minima. Un punto por compuesto = su enlace mas debil:
  punto relleno = el enlace mas debil es un O-H; punto hueco = es un C-H. Un solo color por panel (el de la clase, igual que
  en las Figures 2 y S3). La altura de cada panel es proporcional al numero de compuestos. El nombre de la clase va dentro de cada panel (arriba a la derecha) y en el pie. Sin valores numericos (estan en el
  Data S1, hoja Compounds). Prefijos cis-, trans- y p- en cursiva.

Entrada : results/figure_inputs/mecanismos_por_molecula.csv   (BDE_min, sitio_HAT)
Salida  : results/supplementary/Figure_S2_600dpi.tiff, Figure_S2_1200dpi.tiff
Numeracion por orden de primera cita: S2 = esta (parrafo 2 de 3.2); la figura de IP y PA por clase es la S3.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
import _estilo_figuras as E  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

SALIDA = E.OUT_SI
XLIM = (70, 93)
ORDEN_CLASES = ["referencia", "validacion", "cannabinoide", "terpeno"]


def etiqueta(nombre):
    """Prefijos cis-, trans- y p- en cursiva."""
    for pref in ("trans", "cis", "p"):
        if nombre.startswith(pref + "-"):
            return rf"$\mathit{{{pref}}}$" + nombre[len(pref):]
    return nombre


def main():
    E.aplicar_estilo()
    m = pd.read_csv(E.DATOS / "mecanismos_por_molecula.csv")
    n = [int((m.clase == c).sum()) for c in ORDEN_CLASES]
    print(dict(zip(ORDEN_CLASES, n)), "total", sum(n))

    fig, axes = plt.subplots(4, 1, figsize=(E.FIG_W, 6.4), sharex=True,
                             gridspec_kw={"height_ratios": [k + 1.2 for k in n], "hspace": 0.12})
    for ax, clase, letra in zip(axes, ORDEN_CLASES, "ABCD"):
        g = m[m.clase == clase].sort_values("BDE_min").reset_index(drop=True)
        c = E.COLOR[clase]
        y = np.arange(len(g))
        ax.hlines(y, XLIM[0], g.BDE_min, color="0.86", lw=0.6, zorder=1)
        for i, r in g.iterrows():
            relleno = c if not r.sitio_HAT.startswith("CH") else "white"
            ax.scatter(r.BDE_min, i, s=38, marker="o", facecolor=relleno, edgecolor=c, linewidth=1.5, zorder=3)
        ax.set_yticks(y)
        ax.set_yticklabels([etiqueta(E.nombre(i)) for i in g.id], fontsize=E.FONT_MIN)
        ax.set_ylim(len(g) - 0.4, -0.7)
        ax.set_xlim(*XLIM)
        ax.grid(axis="x", alpha=0.25, lw=0.4, zorder=0)
        ax.tick_params(width=0.6, length=3)
        ax.tick_params(axis="y", length=0)
        for lado in ("top", "right", "left"):
            ax.spines[lado].set_visible(False)
        E.letra_panel(ax, letra, -0.30, 0.98)
        ax.text(0.99, 0.93, E.NOMBRE_CLASE[clase], transform=ax.transAxes, ha="right", va="top", color=c,
                fontsize=E.FONT_MIN + 1, fontweight="bold")      # nombre de la clase dentro del panel
    axes[-1].set_xlabel("Lowest BDE of the molecule (kcal/mol)")
    enlace = [Line2D([], [], marker="o", ls="", markersize=6, markerfacecolor="0.4", markeredgecolor="0.4",
                     label="Weakest bond is O–H"),
              Line2D([], [], marker="o", ls="", markersize=6, markerfacecolor="white", markeredgecolor="0.4",
                     markeredgewidth=1.5, label="Weakest bond is C–H")]
    axes[-1].legend(handles=enlace, loc="upper center", bbox_to_anchor=(0.45, -0.27), ncol=2, frameon=False,
                    columnspacing=1.8, handletextpad=0.2, borderaxespad=0)
    fig.subplots_adjust(left=0.27, right=0.97, top=0.99, bottom=0.075)
    E.guardar_tiff(fig, SALIDA, "S2")


if __name__ == "__main__":
    main()
