"""
01_Figure_S1_BDE_validation.py - Figure S1 (suplementario): validacion del protocolo contra BDE de referencia.

Paneles (sin titulos: lo que muestra cada panel va en el pie de figura y en las etiquetas de los ejes):
  A  Paridad O-H: BDE calculada frente a la de referencia, 5 fenoles (Borges dos Santos & Martinho Simoes 1998).
     Recta y = x discontinua; cuadro con n, MAE, error medio y r.
  B  Paridad C-H: propeno y tolueno (Blanksby & Ellison 2003) y 1,4-ciclohexadieno (Gao et al. 2009), n = 3.
     No se da r (n = 3); n y r van en cursiva (simbolos estadisticos); que es una comprobacion puntual se dice en el pie de figura, no en el grafico.
  C  Error (calculado - referencia) de los 8 compuestos, agrupados por tipo de enlace, con la incertidumbre de la
     referencia como barra y el error medio de cada grupo como linea discontinua (el valor del error medio esta en los
     recuadros de A y B; la definicion, error = calculado - referencia, va en el pie de figura).

Un solo color para los datos (el tipo de enlace ya lo dan el panel y el marcador: circulo O-H, cuadrado C-H). Las barras
de incertidumbre de la referencia se muestran solo en el panel C para no saturar los paneles A y B.
Regla de las etiquetas en A y B: los puntos por encima de la diagonal (calculado > referencia) llevan la etiqueta a la
izquierda y los de debajo a la derecha, de modo que el texto nunca cae sobre la diagonal.

BHT se calculo pero no entra (la compilacion de Borges no da valor recomendado). Los valores calculados son energias
electronicas en etanol (SMD) sin ZPE ni correcciones termicas; los de referencia son entalpias a 298 K en fase gas
(declararlo en el pie de figura y en la nota de la Table S1).

Entradas : results/figure_inputs/{control_validacion,referencias_OH,validacion_CH}.csv
Salida   : results/supplementary/Figure_S1_600dpi.tiff, Figure_S1_1200dpi.tiff
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
import _estilo_figuras as E  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

SALIDA = E.OUT_SI
KJ = 4.184
# Incertidumbres de las referencias C-H (referencias_CH.csv): propeno +-0.4 y tolueno +-0.6 kcal/mol (Blanksby & Ellison 2003);
# 1,4-ciclohexadieno 321.7 +- 2.9 kJ/mol (Gao et al. 2009)
INCERT_CH = {"ref-propeno": 0.4, "ref-tolueno": 0.6, "ref-1-4-ciclohexadieno": 2.9 / KJ}
COLOR = "#1F3A8A"                    # azul oscuro (el mismo de los mapas de calor de ABTS/DPPH)
MARCA_OH, MARCA_CH = "o", "s"
# desplazamiento (puntos) de la etiqueta respecto a su punto; por defecto (0, 7) encima del punto si calc > ref (la diagonal
# queda debajo) y (7, 0) a la derecha si calc < ref. Excepciones: los tres fenoles que quedan juntos y los puntos C-H casi sobre la diagonal (etiqueta a la izquierda).
OFFSET = {"4-Methoxyphenol": (7, -8), "Catechol": (-6, -5), "Hydroquinone": (-6, 5), "Propene": (-7, 0), "Toluene": (-7, 0)}


def etq(i):
    """Nombre para mostrar; la p de p-cresol va en cursiva (nomenclatura quimica)."""
    nombre = E.nombre(i)
    return r"$\mathit{p}$-Cresol" if nombre == "p-Cresol" else nombre


def estadisticos(calc, ref):
    err = calc - ref
    return {"n": len(err), "MAE": float(np.abs(err).mean()), "bias": float(err.mean()),
            "r": float(np.corrcoef(calc, ref)[0, 1]) if len(err) > 2 else float("nan")}


def cuadro(ax, filas):
    """Estadisticos en un recuadro blanco con borde fino: nombres a la izquierda y valores (negrita) a la derecha."""
    paso, y0 = 0.062, 0.965
    alto = len(filas) * paso + 0.022
    ax.add_patch(Rectangle((0.025, y0 + 0.012 - alto), 0.45, alto, transform=ax.transAxes, facecolor="white",
                           edgecolor="0.75", linewidth=0.6, zorder=2.5))
    for k, (etq, val) in enumerate(filas):
        y = y0 - k * paso
        ax.text(0.05, y, etq, transform=ax.transAxes, ha="left", va="top", fontsize=E.FONT_MIN, zorder=3)
        ax.text(0.45, y, val, transform=ax.transAxes, ha="right", va="top", fontsize=E.FONT_MIN, fontweight="bold",
                zorder=3)


def paridad(ax, ref, calc, nombres, marca, tipo, lim, paso, filas):
    ax.plot(lim, lim, color="0.5", lw=0.8, ls="--", zorder=1)
    ax.scatter(ref, calc, s=34, color=COLOR, marker=marca, edgecolor="white", linewidth=0.7, zorder=3)
    for x, y, t in zip(ref, calc, nombres):
        dx, dy = OFFSET.get(t, (0, 7) if y > x else (7, 0))
        ax.annotate(t, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=E.FONT_MIN,
                    ha="left" if dx > 0 else ("right" if dx < 0 else "center"),
                    va="center" if abs(dy) <= 5 else ("top" if dy < 0 else "bottom"))
    ax.set_xlim(*lim); ax.set_ylim(*lim)
    ticks = np.arange(lim[0], lim[1] + 1e-9, paso)
    ax.set_xticks(ticks); ax.set_yticks(ticks)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(f"Reference {tipo} BDE (kcal/mol)")
    ax.set_ylabel(f"Calculated {tipo} BDE (kcal/mol)")
    cuadro(ax, filas)
    ax.grid(alpha=0.2, lw=0.4)
    ax.tick_params(width=0.6, length=3)


def panel_errores(ax, a, b, sa, sb):
    """Errores de los 8 compuestos (O-H y C-H), ordenados por BDE de referencia decreciente dentro de cada grupo."""
    a = a.sort_values("ref", ascending=False).reset_index(drop=True)
    b = b.sort_values("ref", ascending=False).reset_index(drop=True)
    xa = np.arange(len(a))
    xb = np.arange(len(b)) + len(a) + 0.9
    ax.axhline(0, color="0.3", lw=0.8, zorder=1)
    for x, d, marca, s in ((xa, a, MARCA_OH, sa), (xb, b, MARCA_CH, sb)):
        ax.errorbar(x, d.err, yerr=d.inc, fmt="none", ecolor="0.35", elinewidth=0.7, capsize=2, zorder=2)
        ax.scatter(x, d.err, s=34, color=COLOR, marker=marca, edgecolor="white", linewidth=0.7, zorder=3)
        ax.hlines(s["bias"], x[0] - 0.4, x[-1] + 0.4, color=COLOR, ls="--", lw=1.1, zorder=2)
    ax.set_xticks(np.concatenate([xa, xb]))
    ax.set_xticklabels([etq(i) for i in list(a.id) + list(b.id)], rotation=30, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.8, xb[-1] + 0.8)
    ax.set_ylim(-2.2, 5.0)
    ax.set_yticks(np.arange(-2, 5, 1))
    ax.set_ylabel("Error (kcal/mol)")
    ax.grid(axis="y", alpha=0.2, lw=0.4)
    ax.tick_params(width=0.6, length=3)
    tr = ax.get_xaxis_transform()
    for x, texto in ((xa, f"O–H ($\\mathbfit{{n}}$ = {len(a)})"), (xb, f"C–H ($\\mathbfit{{n}}$ = {len(b)})")):
        ax.text((x[0] + x[-1]) / 2, 1.04, texto, transform=tr, ha="center", va="bottom", fontsize=E.FONT_MIN,
                fontweight="bold")


def main():
    E.aplicar_estilo()
    # --- O-H ---
    ctl = pd.read_csv(E.DATOS / "control_validacion.csv")
    ref = pd.read_csv(E.DATOS / "referencias_OH.csv").dropna(subset=["bde_lit_kcal"])
    a = ctl.merge(ref[["id", "bde_lit_kcal", "incertidumbre_kcal"]], on="id")
    assert (abs(a.bde_lit - a.bde_lit_kcal) < 0.01).all(), "bde_lit de control_validacion no coincide con referencias_OH"
    a = a.rename(columns={"BDE_min": "calc", "bde_lit_kcal": "ref", "incertidumbre_kcal": "inc"})
    a["err"] = a.calc - a.ref
    # --- C-H ---
    b = pd.read_csv(E.DATOS / "validacion_CH.csv").rename(columns={"BDE_calculada_kcal": "calc", "BDE_exp_kcal": "ref"})
    b["inc"] = b.id.map(INCERT_CH)
    b["err"] = b.calc - b.ref
    sa, sb = estadisticos(a.calc.to_numpy(), a.ref.to_numpy()), estadisticos(b.calc.to_numpy(), b.ref.to_numpy())
    print(f"O-H: n={sa['n']}  MAE={sa['MAE']:.2f}  error medio={sa['bias']:+.2f}  r={sa['r']:.3f}")
    print(f"C-H: n={sb['n']}  MAE={sb['MAE']:.2f}  error medio={sb['bias']:+.2f}")

    fig = plt.figure(figsize=(E.FIG_W, 5.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.55, 1], hspace=0.62, wspace=0.30)
    ax1, ax2, ax3 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    paridad(ax1, a.ref.to_numpy(), a.calc.to_numpy(), [etq(i) for i in a.id], MARCA_OH, "O–H", (74, 94), 4,
            [(r"$\mathit{n}$", f"{sa['n']}"), ("MAE", f"{sa['MAE']:.2f}"), ("Mean error", f"{sa['bias']:+.2f}"), (r"$\mathit{r}$", f"{sa['r']:.3f}")])
    paridad(ax2, b.ref.to_numpy(), b.calc.to_numpy(), [etq(i) for i in b.id], MARCA_CH, "C–H", (70, 95), 5,
            [(r"$\mathit{n}$", f"{sb['n']}"), ("MAE", f"{sb['MAE']:.2f}"), ("Mean error", f"{sb['bias']:+.2f}")])
    panel_errores(ax3, a, b, sa, sb)
    for ax in (ax1, ax2):
        ax.apply_aspect()                       # fija la posicion real de los paneles de paridad (aspecto igual)
    p1, p2, p3 = ax1.get_position(), ax2.get_position(), ax3.get_position()
    ax3.set_position([p1.x0, p3.y0, p2.x1 - p1.x0, p3.height])      # C de borde a borde de A + B
    E.letra_panel(ax1, "A", -0.20, 1.03)
    E.letra_panel(ax2, "B", -0.20, 1.03)
    E.letra_panel(ax3, "C", -0.10, 1.16)
    E.guardar_tiff(fig, SALIDA, "S1")


if __name__ == "__main__":
    main()
