"""
03_Figure_S3_descriptors_by_class.py - Figure S3 (suplementario): IP y PA por clase de compuesto.

Dos paneles, sin titulos de panel (lo explica el pie de figura):
  A  IP, primer paso de SET-PT (propiedad de la molecula)
  B  PA, primer paso de SPLET: PA del O-H donante (el fenolico o enolico de menor PA); para los terpenoides, que no tienen
     O-H donante, se usa la menor PA de cualquier sitio, que NO es un sitio donante (decirlo en el pie de figura)
Diseno (v2: alternativa a las cajas): un punto por compuesto, una marca vertical negra con la
mediana de cada clase y una linea gris fina de minimo a maximo. Se prefirio a la caja porque con 6-12 compuestos por clase
mostrar cada compuesto es mas fiel, y porque la PA de los terpenoides tiene dos grupos separados (~61 y 83-93) que una caja une.
La BDE minima por clase ya esta en la Figure S2 (cuatro paneles por clase), por eso aqui no se repite.
Numeracion por orden de primera cita en el texto: S2 = BDE por molecula (parrafo 2 de 3.2), S3 = esta (parrafo 3).

Entrada : results/figure_inputs/mecanismos_por_molecula.csv
Salida  : results/supplementary/Figure_S3_600dpi.tiff, Figure_S3_1200dpi.tiff
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
import _estilo_figuras as E  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

SALIDA = E.OUT_SI
PANELES = [("IP", "Ionization potential, IP (kcal/mol)"),
           ("PA_relevante", "Proton affinity, PA (kcal/mol)")]


def main():
    E.aplicar_estilo()
    m = pd.read_csv(E.DATOS / "mecanismos_por_molecula.csv")
    clases = [c for c in E.CLASES if (m.clase == c).any()]
    print(m.groupby("clase")[[p[0] for p in PANELES]].agg(["count", "median", "min", "max"]).round(2).to_string())

    fig, axes = plt.subplots(1, 2, figsize=(E.FIG_W, 2.9), sharey=True)
    rng = np.random.default_rng(3)
    for ax, (col, xlab), letra in zip(axes, PANELES, "AB"):
        for i, c in enumerate(clases, start=1):
            d = m.loc[m.clase == c, col].dropna().to_numpy()
            ax.hlines(i, d.min(), d.max(), color="0.88", lw=0.6, zorder=1)                    # rango (minimo-maximo)
            ax.scatter(d, i + rng.uniform(-0.17, 0.17, len(d)), s=26, color=E.COLOR[c], edgecolor="white",
                       linewidth=0.5, zorder=3)                                                 # un punto por compuesto
            ax.vlines(np.median(d), i - 0.3, i + 0.3, color="0.15", lw=1.6, zorder=4)           # mediana de la clase
        ax.set_yticks(range(1, len(clases) + 1))
        ax.set_yticklabels([E.NOMBRE_CLASE[c] for c in clases])
        ax.set_ylim(len(clases) + 0.6, 0.4)
        ax.set_xlabel(xlab)
        ax.grid(axis="x", alpha=0.25, lw=0.4)
        ax.tick_params(width=0.6, length=3)
        E.letra_panel(ax, letra, -0.62 if letra == "A" else -0.08, 1.04)
    fig.tight_layout()
    E.guardar_tiff(fig, SALIDA, "S3")


if __name__ == "__main__":
    main()
