#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
figure_1_workflow.py - Figure 1: horizontal scheme of the computational workflow.

Formato tomado de qsar_workflow_v4.py: cinco columnas de fase (encabezado, titulo, icono vectorial, cifra principal,
tres lineas y una etiqueta de salida) y una cinta inferior con la cifra clave de cada etapa. Todo se dibuja con
primitivas de matplotlib (figura vectorial; no hace falta ningun archivo de imagen) y el texto se ajusta solo a partir
de anchos medidos: para cambiar el contenido basta con editar el bloque CONTENT.

The key figures are those of the final results (checked against results/ by check_numbers.py):
  36 compuestos (10 cannabinoides, 12 terpenoides, 8 polifenoles de referencia, 6 fenoles de validacion)
  181 sitios O-H / C-H; 108 con PA y ETE (se excluyeron 6 aniones con transferencia de proton); 370 especies calculadas (367 de los 36 compuestos + atomo de H + 2 del eucaliptol), todas en etanol
  validacion O-H: MAE 2.17 kcal/mol, r = 0.977 (n = 5); C-H: MAE 1.67 kcal/mol (n = 3)
  3 muestras de C. sativa (composicion relativa; solo descriptivo)

Salida : results/main/Figure_1_600dpi.tiff, Figure_1_1200dpi.tiff
Usage  : python figure_1_workflow.py

Marcado de texto:  *...*  cursiva (especies);  $^{2}$  superindice;  $_{2}$  subindice
"""
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import (Circle, Ellipse, FancyArrow, FancyBboxPatch, Polygon, Rectangle)

sys.path.insert(0, str(Path(__file__).resolve().parents[0]))
import _estilo_figuras as E  # noqa: E402

SALIDA = E.OUT_MAIN

# ======================================================================
# 1. PALETA  --  un tono apagado por fase (profundo / medio / tinte)
# ======================================================================
INK, BODY, MUTED, HAIR, PAPER = "#22303C", "#4C5863", "#8A949E", "#D8DEE4", "#FFFFFF"
PH = [
    dict(deep="#1D5B8F", mid="#3E82B8", tint="#EAF2F9"),   # 1 azul
    dict(deep="#1F6F63", mid="#3E9385", tint="#E8F3F0"),   # 2 verde azulado
    dict(deep="#4E4587", mid="#7268AD", tint="#EEECF6"),   # 3 violeta
    dict(deep="#9A6516", mid="#C08A33", tint="#FAF2E4"),   # 4 ambar
    dict(deep="#8C3A46", mid="#B05F68", tint="#F8EBEC"),   # 5 granate
]
FAMILY = ["Helvetica Neue", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"]
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": FAMILY,
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold", "mathtext.cal": "Arial:italic", "mathtext.sf": "Arial", "mathtext.tt": "Arial",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
FS_PH, FS_TITLE, FS_HEAD, FS_UNIT, FS_BUL, FS_CHIP, FS_BAND = 6.2, 7.3, 9.5, 5.8, 6.1, 6.2, 6.2

# ======================================================================
# 2. CONTENT  --  editar solo este bloque; el texto se reajusta solo
# ======================================================================
PHASES = [
    dict(kicker="COMPOUNDS", title="Compounds & Sites", icon="compounds",
         head="36", unit="Compounds studied",
         bullets=["10 cannabinoids", "12 terpenoids", "8 reference antioxidants", "6 validation phenols"],
         chip=["181 O–H / C–H sites", "108 with PA and ETE"]),

    dict(kicker="GEOMETRY", title="Geometry Optimization", icon="geometry",
         head="GFN2-xTB", unit="Implicit methanol (ALPB)",
         bullets=["RDKit (ETKDGv3) + MMFF94 starting structures", "Neutral, radical, anion and radical cation forms",
                  "One conformer per structure"],
         chip=["367 structures", "optimized"]),

    dict(kicker="ENERGIES", title="Single-Point DFT Energies", icon="cycle",
         head="r$^{2}$SCAN-3c", unit="ORCA 6.1.1, SMD ethanol",
         bullets=["Unrestricted Kohn–Sham for radicals",
                  "Electronic energies, no thermal terms",
                  "Thermodynamic cycle: PA + ETE = BDE + constant"],
         chip=["HAT: BDE", "SET-PT: IP, PDE", "SPLET: PA, ETE"]),

    dict(kicker="VALIDATION", title="Validation Against Reference BDEs", icon="parity",
         head="2.17", unit="MAE (kcal/mol), O–H (n = 5)",
         bullets=["O–H: 5 of 6 phenols (BHT excluded)",
                  "C–H: propene, toluene, 1,4-cyclohexadiene",
                  "Gas-phase references, ethanol calculations"],
         chip=["O–H: r = 0.977 (n = 5)", "C–H: MAE 1.67 (n = 3)"]),

    dict(kicker="ANALYSIS", title="Mechanistic Analysis", icon="map",
         head="3", unit="Mechanisms compared",
         bullets=["HAT, SET-PT and SPLET descriptors",
                  "Weighted by relative composition",
                  "3 *C. sativa* samples, descriptive"],
         chip=["PA–ETE map (108 sites)", "Weighted averages"]),
]

# cinta inferior: (etiqueta, valor), de izquierda a derecha
FUNNEL = [("Compounds", "36"), ("O–H / C–H sites", "181"), ("Structures optimized", "367"),
          ("Reference BDEs", "8"), ("*C. sativa* samples", "3")]
RIBBON_NOTE = None            # sin nota bajo la cinta (las etiquetas ya se explican solas)

# ======================================================================
# 3. LIENZO + MOTOR DE TEXTO
# ======================================================================
W = 7.00
M_L, M_R, M_T, M_B = 0.16, 0.16, 0.15, 0.15
NCOL, COL_GAP = 5, 0.085
COL_W = (W - M_L - M_R - COL_GAP * (NCOL - 1)) / NCOL
H_KICK, LH_TITLE, LH_BUL, BUL_SEP, LH_CHIP = 0.260, 0.138, 0.130, 0.030, 0.132
PAD_T, PAD_B = 0.085, 0.080
BAND_H, BAND_GAP = 0.400, 0.165
TW_TITLE, TW_UNIT, TW_BUL, TW_CHIP = COL_W - 0.21, COL_W - 0.14, COL_W - 0.220, COL_W - 0.17

fig = plt.figure(figsize=(W, 4.0))
fig.patch.set_facecolor(PAPER)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_aspect("equal")
ax.axis("off")
rend = fig.canvas.get_renderer()
warn = []


def tw(s, fs, weight="normal", style="normal"):
    t = ax.text(0, 0, s, fontsize=fs, fontweight=weight, fontstyle=style)
    w = t.get_window_extent(renderer=rend).width / fig.dpi
    t.remove()
    return w


def runs(s):
    return [(c, "italic" if i % 2 else "normal") for i, c in enumerate(s.split("*")) if c]


def rich_w(s, fs, weight="normal"):
    return sum(tw(c, fs, weight, st) for c, st in runs(s))


def _words(s):
    words, cur = [], []
    for text, st in runs(s):
        for k, part in enumerate(text.split(" ")):
            if k > 0:
                if cur:
                    words.append(cur)
                cur = []
            if part:
                cur.append((part, st))
    if cur:
        words.append(cur)
    return words


def _word_str(word):
    return "".join(("*" + t + "*") if st == "italic" else t for t, st in word)


def wrap(s, fs, max_w, weight="normal"):
    out, cur = [], []
    for word in _words(s):
        trial = cur + [word]
        line = " ".join(_word_str(w) for w in trial)
        if rich_w(line, fs, weight) <= max_w or not cur:
            cur = trial
        else:
            out.append(" ".join(_word_str(w) for w in cur))
            cur = [word]
    if cur:
        out.append(" ".join(_word_str(w) for w in cur))
    for ln in out:
        if rich_w(ln, fs, weight) > max_w:
            warn.append(f"unbreakable: {ln[:40]}")
    return out


def lab(x, y, s, fs, color, weight="normal", ha="left", z=5, style="normal"):
    ax.text(x, y, s, ha=ha, va="center", fontsize=fs, fontweight=weight, color=color, fontstyle=style, zorder=z)


def rich(x, y, s, fs, color, weight="normal", ha="left", z=5):
    total = rich_w(s, fs, weight)
    cx = x - total / 2 if ha == "center" else x
    for chunk, st in runs(s):
        ax.text(cx, y, chunk, ha="left", va="center", fontsize=fs, fontweight=weight, fontstyle=st,
                color=color, zorder=z)
        cx += tw(chunk, fs, weight, st)
    return total


def box(x, y_top, w, h, ec, fc, lw=0.7, r=0.045, z=2):
    ax.add_patch(FancyBboxPatch((x, y_top - h), w, h, boxstyle=f"round,pad=0,rounding_size={r}",
                                linewidth=lw, edgecolor=ec, facecolor=fc, zorder=z))


LAY = [dict(title=wrap(p["title"], FS_TITLE, TW_TITLE, "bold"), unit=wrap(p["unit"], FS_UNIT, TW_UNIT),
            bullets=[wrap(b, FS_BUL, TW_BUL) for b in p["bullets"]],
            chip=[wrap(c, FS_CHIP, TW_CHIP, "bold") for c in p["chip"]]) for p in PHASES]
N_TITLE = max(len(l["title"]) for l in LAY)
N_UNIT = max(len(l["unit"]) for l in LAY)
N_BUL = max(sum(len(b) for b in l["bullets"]) for l in LAY)
N_CHIP = max(sum(len(c) for c in l["chip"]) for l in LAY)

ART_H = 0.420
CAP_H = LH_CHIP * N_UNIT
H_TITLE = LH_TITLE * N_TITLE + 0.055
H_ICON = 0.055 + CAP_H + 0.045 + 0.130 + 0.090 + ART_H + 0.055
H_BULS = LH_BUL * N_BUL + BUL_SEP * 3 + 0.050
H_CHIP = LH_CHIP * N_CHIP + 0.110
CARD_H = PAD_T + H_KICK + H_TITLE + H_ICON + H_BULS + H_CHIP + PAD_B
H = M_T + CARD_H + BAND_GAP + BAND_H + M_B
fig.set_size_inches(W, H)
ax.set_xlim(0, W)
ax.set_ylim(0, H)
rend = fig.canvas.get_renderer()


# ======================================================================
# 4. ICONOS  --  cada uno se dibuja en una caja normalizada
# ======================================================================
def arrow(x, y, w, color):
    ax.add_patch(FancyArrow(x, y, w, 0, width=0.008, head_width=0.030, head_length=0.028,
                            length_includes_head=True, color=color, zorder=5))


def icon_compounds(bx, by, bw, bh, c):
    """Anillo fenolico con sus sitios (O-H y C-H) -> las cuatro clases de compuestos."""
    deep, mid, tint = c["deep"], c["mid"], c["tint"]
    hx, hy, r = bx + bw * 0.27, by + bh * 0.54, bh * 0.28
    pts = [(hx + r * math.cos(math.radians(60 * k + 30)), hy + r * math.sin(math.radians(60 * k + 30)))
           for k in range(6)]
    ax.add_patch(Polygon(pts, closed=True, facecolor=PAPER, edgecolor=deep, lw=0.9, zorder=5))
    ax.add_patch(Circle((hx, hy), r * 0.52, facecolor="none", edgecolor=mid, lw=0.7, zorder=5))
    x0, y0 = hx + r * 0.87 * math.cos(math.radians(150)), hy + r * 0.87 * math.sin(math.radians(150))
    x1, y1 = hx + r * 1.45 * math.cos(math.radians(150)), hy + r * 1.45 * math.sin(math.radians(150))
    ax.add_line(Line2D([x0, x1], [y0, y1], color=deep, lw=0.8, zorder=5))
    lab(x1 - bh * 0.03, y1, "OH", 5.2, deep, weight="bold", ha="right", z=6)
    xm, ym = hx + r * 0.87 * math.cos(math.radians(30)), hy + r * 0.87 * math.sin(math.radians(30))
    xs, ys = hx + r * 1.50 * math.cos(math.radians(30)), hy + r * 1.50 * math.sin(math.radians(30))
    ax.add_line(Line2D([xm, xs], [ym, ys], color=deep, lw=0.8, zorder=5))          # cadena lateral
    for yy in (0.02, -0.07):
        ax.add_patch(Circle((xs + bh * 0.02, ys + bh * yy * 1.2), bh * 0.035, facecolor=mid,
                            edgecolor="none", zorder=6))                           # sitios C-H marcados
    arrow(bx + bw * 0.52, by + bh * 0.52, bw * 0.09, mid)
    for k in range(4):                                                             # cuatro clases
        yy = by + bh * (0.88 - k * 0.235)
        ax.add_patch(Rectangle((bx + bw * 0.68, yy - bh * 0.17), bw * 0.28, bh * 0.17, facecolor=mid,
                               alpha=0.25 + 0.2 * k, edgecolor=deep, lw=0.55, zorder=5))


def icon_geometry(bx, by, bw, bh, c):
    """Superficie de energia: de la estructura inicial al minimo (optimizacion)."""
    deep, mid, tint = c["deep"], c["mid"], c["tint"]
    x0, y0 = bx + bw * 0.08, by + bh * 0.10
    ax.add_line(Line2D([x0, x0], [y0, by + bh * 0.95], color=BODY, lw=0.7, zorder=4))
    ax.add_line(Line2D([x0, bx + bw * 0.95], [y0, y0], color=BODY, lw=0.7, zorder=4))
    xs = [bx + bw * (0.14 + 0.78 * t / 40) for t in range(41)]
    ys = [by + bh * (0.26 + 0.62 * ((t / 40 - 0.62) ** 2) / 0.384 + 0.10 * math.sin(7 * t / 40) * (1 - t / 40))
          for t in range(41)]
    ax.add_line(Line2D(xs, ys, color=deep, lw=1.0, zorder=5))
    ax.add_patch(Circle((xs[2], ys[2]), bh * 0.060, facecolor=PAPER, edgecolor=deep, lw=0.8, zorder=6))
    ax.add_patch(Circle((xs[25], ys[25]), bh * 0.060, facecolor=mid, edgecolor=deep, lw=0.8, zorder=6))
    ax.add_line(Line2D([xs[25], xs[25]], [y0, ys[25]], color=mid, lw=0.6, zorder=4, linestyle=(0, (1.5, 1.2))))


def icon_cycle(bx, by, bw, bh, c):
    """Ciclo termodinamico: AH -> A. (BDE), AH -> A- (PA), A- -> A. (ETE)."""
    deep, mid, tint = c["deep"], c["mid"], c["tint"]
    n = {"AH": (bx + bw * 0.16, by + bh * 0.76), "A•": (bx + bw * 0.84, by + bh * 0.76),
         "A$^{-}$": (bx + bw * 0.50, by + bh * 0.20)}
    r = bh * 0.155
    nodos = list(n.items())

    def borde(p, q):
        d = math.hypot(q[0] - p[0], q[1] - p[1])
        return (p[0] + (q[0] - p[0]) * r / d, p[1] + (q[1] - p[1]) * r / d), \
               (q[0] - (q[0] - p[0]) * r / d, q[1] - (q[1] - p[1]) * r / d)

    for (a, b), (txt, dx, dy) in zip((("AH", "A•"), ("AH", "A$^{-}$"), ("A$^{-}$", "A•")),
                                     (("BDE", 0.0, 0.10), ("PA", -0.12, 0.0), ("ETE", 0.13, 0.0))):
        p, q = borde(n[a], n[b])
        ax.add_patch(FancyArrow(p[0], p[1], q[0] - p[0], q[1] - p[1], width=0.006, head_width=0.030,
                                head_length=0.030, length_includes_head=True, color=mid, zorder=4))
        lab((p[0] + q[0]) / 2 + bw * dx, (p[1] + q[1]) / 2 + bh * dy, txt, 5.4, deep, weight="bold",
            ha="center", z=6)
    for txt, (x, y) in nodos:
        ax.add_patch(Circle((x, y), r, facecolor=tint, edgecolor=deep, lw=0.8, zorder=5))
        if "^{-}" in txt:                            # anion: "A" + signo menos como texto normal de 4.6 pt
            lab(x - 0.013, y, "A", 5.0, deep, weight="bold", ha="center", z=6)   # (un superindice de mathtext sale a ~3.5 pt)
            lab(x + 0.020, y + 0.022, "\u2212", 4.6, deep, weight="bold", ha="center", z=6)
        else:
            lab(x, y, txt, 5.0, deep, weight="bold", ha="center", z=6)


def icon_parity(bx, by, bw, bh, c):
    """Diagrama de paridad con los DATOS REALES (los mismos de la Figure S1): BDE calculada frente a la de referencia.
    Rellenos = 5 fenoles O-H; vacios = 3 hidrocarburos C-H. Miniatura sin escala numerica (ver Figure S1)."""
    deep, mid = c["deep"], c["mid"]
    oh = pd.read_csv(E.DATOS / "control_validacion.csv")
    ch = pd.read_csv(E.DATOS / "validacion_CH.csv")
    lo, hi = 74.0, 94.0
    x0, y0 = bx + bw * 0.22, by + bh * 0.18          # esquina inferior izquierda del area de datos
    x1, y1 = bx + bw * 0.90, by + bh * 0.96

    def pos(ref, calc):
        return x0 + (x1 - x0) * (ref - lo) / (hi - lo), y0 + (y1 - y0) * (calc - lo) / (hi - lo)

    ax.add_line(Line2D([x0, x0], [y0, y1], color=BODY, lw=0.7, zorder=4))
    ax.add_line(Line2D([x0, x1], [y0, y0], color=BODY, lw=0.7, zorder=4))
    ax.add_line(Line2D(*zip(pos(lo, lo), pos(hi, hi)), color=MUTED, lw=0.7, zorder=4, linestyle=(0, (2, 1.5))))
    for ref, calc in zip(oh.bde_lit, oh.BDE_min):                        # O-H (n = 5)
        ax.add_patch(Circle(pos(ref, calc), bh * 0.050, facecolor=mid, edgecolor=deep, lw=0.6, zorder=6))
    for ref, calc in zip(ch.BDE_exp_kcal, ch.BDE_calculada_kcal):        # C-H (n = 3)
        ax.add_patch(Circle(pos(ref, calc), bh * 0.050, facecolor=PAPER, edgecolor=deep, lw=0.8, zorder=6))
    lab((x0 + x1) / 2, by + bh * 0.04, "Reference", 5.0, BODY, ha="center", z=6)
    ax.text(bx + bw * 0.10, (y0 + y1) / 2, "Calculated", rotation=90, ha="center", va="center", fontsize=5.0,
            color=BODY, zorder=6)


def icon_map(bx, by, bw, bh, c):
    """Mapa PA-ETE con los DATOS REALES (los mismos de la Figure 2): 108 sitios con PA y ETE, coloreados por clase.
    Las antidiagonales son BDE constante (PA + ETE = BDE + k, with k calculated from the data). Miniatura sin escala numerica."""
    d = pd.read_csv(E.DATOS / "descriptores_por_sitio.csv").dropna(subset=["PA", "ETE"])
    assert len(d) == 108, len(d)
    k = (d.PA + d.ETE - d.BDE).mean()
    xl, yl = (d.PA.min() - 6, d.PA.max() + 6), (d.ETE.min() - 6, d.ETE.max() + 6)
    x0, y0 = bx + bw * 0.14, by + bh * 0.20
    x1, y1 = bx + bw * 0.93, by + bh * 0.96

    def pos(pa, ete):
        return x0 + (x1 - x0) * (pa - xl[0]) / (xl[1] - xl[0]), y0 + (y1 - y0) * (ete - yl[0]) / (yl[1] - yl[0])

    ax.add_line(Line2D([x0, x0], [y0, y1], color=BODY, lw=0.7, zorder=4))
    ax.add_line(Line2D([x0, x1], [y0, y0], color=BODY, lw=0.7, zorder=4))
    for bde in (70, 85, 100):                        # lineas PA + ETE = BDE + k, recortadas al cuadro de datos
        s_ = bde + k
        pts = []
        for pa in xl:                                # cortes con los bordes izquierdo y derecho
            ete = s_ - pa
            if yl[0] <= ete <= yl[1]:
                pts.append((pa, ete))
        for ete in yl:                               # cortes con los bordes inferior y superior
            pa = s_ - ete
            if xl[0] <= pa <= xl[1]:
                pts.append((pa, ete))
        if len(pts) >= 2:
            ax.add_line(Line2D(*zip(pos(*pts[0]), pos(*pts[1])), color=HAIR, lw=0.7, zorder=3))
    for pa, ete in zip(d.PA, d.ETE):                 # un solo tono (esquema del flujo); las clases estan en la Figure 2
        ax.add_patch(Circle(pos(pa, ete), bh * 0.018, facecolor=c["mid"], edgecolor=c["deep"], lw=0.25, zorder=6))
    lab((x0 + x1) / 2, by + bh * 0.05, "PA", 5.0, BODY, ha="center", z=6)
    ax.text(bx + bw * 0.06, (y0 + y1) / 2, "ETE", rotation=90, ha="center", va="center", fontsize=5.0,
            color=BODY, zorder=6)


ICONS = dict(compounds=icon_compounds, geometry=icon_geometry, cycle=icon_cycle, parity=icon_parity, map=icon_map)

# ======================================================================
# 5. COLUMNAS DE FASE
# ======================================================================
top = H - M_T
centres = []
for i, p in enumerate(PHASES):
    c, L = PH[i], LAY[i]
    x = M_L + i * (COL_W + COL_GAP)
    centres.append(x + COL_W / 2)
    box(x, top, COL_W, CARD_H, ec=HAIR, fc=PAPER, lw=0.7, r=0.050, z=2)
    ax.add_patch(FancyBboxPatch((x, top - H_KICK), COL_W, H_KICK, boxstyle="round,pad=0,rounding_size=0.050",
                                linewidth=0, facecolor=c["deep"], zorder=3))
    ax.add_patch(Rectangle((x, top - H_KICK), COL_W, H_KICK * 0.52, facecolor=c["deep"], edgecolor="none",
                           zorder=3))
    hy = top - H_KICK / 2
    r_dot, gap = 0.079, 0.058
    grp = r_dot * 2 + gap + tw(p["kicker"], FS_PH, "bold")
    gx0 = x + COL_W / 2 - grp / 2
    ax.add_patch(Circle((gx0 + r_dot, hy), r_dot, facecolor=PAPER, edgecolor="none", zorder=4))
    lab(gx0 + r_dot, hy - 0.004, str(i + 1), 6.6, c["deep"], weight="bold", ha="center", z=5)
    lab(gx0 + r_dot * 2 + gap, hy, p["kicker"], FS_PH, PAPER, weight="bold", z=5)

    ty = top - H_KICK - PAD_T - LH_TITLE * 0.5
    for ln in L["title"]:
        lab(x + COL_W / 2, ty, ln, FS_TITLE, INK, weight="bold", ha="center")
        ty -= LH_TITLE

    pan_top = top - H_KICK - PAD_T - H_TITLE
    pan_bot = pan_top - H_ICON
    box(x + 0.065, pan_top, COL_W - 0.130, H_ICON, ec=c["mid"], fc=c["tint"], lw=0.6, r=0.040, z=3)
    art_bot = pan_bot + 0.055 + CAP_H + 0.045 + 0.130 + 0.090
    ICONS[p["icon"]](x + 0.100, art_bot, COL_W - 0.200, ART_H, c)

    hx = x + COL_W / 2
    lab(hx, pan_bot + 0.055 + CAP_H + 0.045 + 0.065, p["head"], FS_HEAD, c["deep"], weight="bold",
        ha="center", z=6)
    uy = pan_bot + 0.055 + CAP_H - LH_CHIP * 0.5
    for ln in L["unit"]:
        rich(hx, uy, ln, FS_UNIT, BODY, ha="center", z=6)
        uy -= LH_CHIP

    by_ = pan_bot - 0.040
    for j, lines in enumerate(L["bullets"]):
        if i == 0 and j == 0:                          # cannabinoids + terpenoids = analytes of the targeted metabolomics
            h_box = LH_BUL * 2 + BUL_SEP + LH_BUL * 2 + 0.045
            by_ -= 0.040                               # air between the icon panel and the group box
            box(x + 0.065, by_ + 0.018, COL_W - 0.130, h_box, ec=c["deep"], fc=c["tint"], lw=0.8, r=0.038, z=4)
        if i == 0 and j == 2:
            lab(x + COL_W / 2, by_ - LH_BUL * 0.45, "Targeted metabolomics", FS_BUL, c["deep"], weight="bold", ha="center", z=6)
            lab(x + COL_W / 2, by_ - LH_BUL * 1.40, "(HPLC-DAD, HS-GC-FID)", FS_UNIT, c["deep"], ha="center", z=6)
            by_ -= LH_BUL * 2 + 0.085
        for k, ln in enumerate(lines):
            yy = by_ - LH_BUL * 0.5
            if k == 0:
                ax.add_patch(Circle((x + 0.108, yy), 0.0155, facecolor=c["mid"], edgecolor="none", zorder=5))
            rich(x + 0.150, yy, ln, FS_BUL, BODY, z=5)
            by_ -= LH_BUL
        by_ -= BUL_SEP

    cy = top - CARD_H + PAD_B + H_CHIP
    box(x + 0.065, cy, COL_W - 0.130, H_CHIP - 0.045, ec=c["deep"], fc=PAPER, lw=0.9, r=0.038, z=4)
    chip_lines = [ln for lines in L["chip"] for ln in lines]          # texto centrado en la caja (horizontal y vertical)
    ly = cy - (H_CHIP - 0.045) / 2 + (len(chip_lines) - 1) * LH_CHIP / 2
    for ln in chip_lines:
        lab(x + COL_W / 2, ly, ln, FS_CHIP, c["deep"], weight="bold", ha="center", z=6)
        ly -= LH_CHIP

    if i < NCOL - 1:
        ay = pan_top - H_ICON * 0.42
        ax.add_patch(FancyArrow(x + COL_W + 0.010, ay, COL_GAP - 0.020, 0, width=0.015, head_width=0.052,
                                head_length=0.038, length_includes_head=True, color=PH[i + 1]["mid"], zorder=6))

# ======================================================================
# 6. CINTA INFERIOR
# ======================================================================
band_top = top - CARD_H - BAND_GAP
box(M_L, band_top, W - M_L - M_R, BAND_H, ec=HAIR, fc="#FAFBFC", lw=0.7, r=0.045, z=2)
for i, (lbl, val) in enumerate(FUNNEL):
    c, cx = PH[i], centres[i]
    lab(cx, band_top - 0.155, val, 8.0, c["deep"], weight="bold", ha="center", z=5)
    for k, ln in enumerate(wrap(lbl, FS_BAND, COL_W - 0.05)):
        rich(cx, band_top - 0.280 - k * 0.102, ln, FS_BAND, MUTED, ha="center", z=5)
    if i < len(FUNNEL) - 1:
        ya, xa, xb = band_top - 0.215, cx + COL_W * 0.42, centres[i + 1] - COL_W * 0.42
        ax.add_line(Line2D([xa, xb], [ya, ya], color=HAIR, lw=0.8, zorder=3))
        ax.add_patch(Polygon([(xb, ya), (xb - 0.042, ya + 0.028), (xb - 0.042, ya - 0.028)], closed=True,
                             facecolor=c["mid"], edgecolor="none", zorder=4))
if RIBBON_NOTE:
    lab(W / 2, band_top - BAND_H + 0.075, RIBBON_NOTE, 5.3, MUTED, style="italic", ha="center", z=5)

# ======================================================================
# 7. EXPORTACION (TIFF 600 y 1200 dpi)
# ======================================================================
print(f"Figure: {W:.2f} x {H:.2f} in   (column {COL_W:.2f} in)")
print("overflow:", warn if warn else "none")
E.guardar_tiff(fig, SALIDA, "1")
