"""
figure_3_abts_dpph_heatmap.py - Figure 3: pairwise comparisons of ABTS and DPPH capacity among the four extracts.

Reads results/statistics/pairwise_antioxidant_comparisons.csv (Tukey HSD post hoc comparisons written by
04_statistics/tukey_abts_dpph.py: columns dilution, comparison, ABTS_estimate/pvalue, DPPH_estimate/pvalue) for the
extracts of Cannabis sativa ("dark", "citrus") and Humulus lupulus (cone, leaf). The panel shows dilution 50, with
the title used in the manuscript. Colour = estimated difference between the first and the second extract;
symbols = significance of the Tukey test.

Output: results/main/Figure_3_600dpi.tiff and Figure_3_1200dpi.tiff
"""
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.cm import ScalarMappable
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import AutoMinorLocator
from PIL import Image

BASE = Path(__file__).resolve().parents[1]                          # repository root
INPUT_CSV = BASE / "results" / "statistics" / "pairwise_antioxidant_comparisons.csv"   # output of 04_statistics/tukey_abts_dpph.py (4 extracts)
OUTPUT_DIR = BASE / "results" / "main"
OUTPUTS = {"Figure_3_600dpi.tiff": 600, "Figure_3_1200dpi.tiff": 1200}

DILUTION = 50
FIG_SIZE = (7.0, 3.9)  # same width and type scale as the other main figures
FONT_MIN = 6.5

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": FONT_MIN,
        "axes.labelsize": FONT_MIN + 0.5,
        "axes.titlesize": 8,
        "xtick.labelsize": FONT_MIN,
        "ytick.labelsize": FONT_MIN,
        "axes.linewidth": 0.7,
        "mathtext.fontset": "custom",
        "mathtext.it": "sans:italic",
        "mathtext.rm": "sans",
        "mathtext.bf": "sans:bold",
    }
)

TEXT_COLOR = "#1F2430"
CONTEXT_EN = {"hoja": "leaf", "fruto": "cone", "oscura": "dark", "citrica": "citrus"}   # "fruto" del archivo = cono de lupulo (confirmado 2026-12-02)


def clean_numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series.astype(str).str.replace(",", ".", regex=False), errors="coerce")


def format_taxon_block(block: str) -> str:
    """'Cannabis_sativa_(oscura)' -> 'C. sativa (dark)'."""
    core, suffix = (block.split("_(", 1) + [""])[:2] if "_(" in block else (block, "")
    suffix = suffix.rstrip(")")
    parts = [p for p in core.split("_") if p]
    short = f"{parts[0][0]}. {parts[1]}" if len(parts) >= 2 else core.replace("_", " ")
    suffix_en = CONTEXT_EN.get(suffix.lower(), suffix)
    return f"{short} ({suffix_en})" if suffix_en else short


def format_comparison(comp: str) -> list[tuple[str, bool]]:
    """Label as (text, italic) segments: species names in italics, the rest in regular type."""
    left, right = comp.strip().split("-", 1)
    label = f"{format_taxon_block(left)} vs {format_taxon_block(right)}"
    segments, pos = [], 0
    for m in re.finditer(r"C\. sativa|H\. lupulus", label):
        if m.start() > pos:
            segments.append((label[pos:m.start()], False))
        segments.append((m.group(0), True))
        pos = m.end()
    if pos < len(label):
        segments.append((label[pos:], False))
    return segments


def draw_row_labels(fig, ax, labels, pad_pt: float = 4.0) -> None:
    """Right-aligned row labels placed word by word (species names in italics, no mathtext), with a regular word space."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    space_pt = 0.278 * FONT_MIN  # advance width of the space in Arial

    def width_pt(word: str, italic: bool) -> float:
        t = ax.text(0, 0, word, fontsize=FONT_MIN, style="italic" if italic else "normal")
        w = t.get_window_extent(renderer).width
        t.remove()
        return w * 72.0 / fig.dpi

    for i, segments in enumerate(labels):
        words = [(w, italic) for text, italic in segments for w in text.split()]
        x = pad_pt
        for word, italic in reversed(words):
            x += width_pt(word, italic)
            ax.annotate(word, xy=(0, i + 0.5), xycoords=ax.get_yaxis_transform(), xytext=(-x, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=FONT_MIN, style="italic" if italic else "normal", color="black",
                        annotation_clip=False)
            x += space_pt


def p_to_stars(p: float) -> str:
    if pd.isna(p):
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def text_color(cmap, norm, value: float) -> str:
    r, g, b, _ = cmap(norm(value))
    return "white" if 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.52 else "#333333"


def load_data(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep=";", dtype=str, encoding="utf-8-sig")
    df.columns = [c.strip() for c in df.columns]
    required = ["dilution", "comparison", "ABTS_estimate", "ABTS_pvalue", "DPPH_estimate", "DPPH_pvalue"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns in input CSV: {missing}")
    df["dilution"] = clean_numeric(df["dilution"]).astype("Int64")
    for col in ["ABTS_estimate", "ABTS_pvalue", "DPPH_estimate", "DPPH_pvalue"]:
        df[col] = clean_numeric(df[col])
    df["comparison"] = df["comparison"].str.strip()
    return df


def draw_figure(df: pd.DataFrame):
    panel = df[df["dilution"] == DILUTION].reset_index(drop=True)
    if panel.empty:
        raise ValueError(f"Dilution {DILUTION} is not present in the CSV.")
    labels = [format_comparison(c) for c in panel["comparison"]]
    est = panel[["ABTS_estimate", "DPPH_estimate"]].to_numpy(dtype=float)
    pvals = panel[["ABTS_pvalue", "DPPH_pvalue"]].to_numpy(dtype=float)

    cmap = plt.get_cmap("RdBu_r")
    norm = TwoSlopeNorm(vmin=-30.0, vcenter=0.0, vmax=30.0)
    n_rows, n_cols = est.shape

    fig, ax = plt.subplots(figsize=FIG_SIZE, facecolor="white")
    ax.pcolormesh(np.arange(n_cols + 1), np.arange(n_rows + 1), est, cmap=cmap, norm=norm,
                  edgecolors="#D9D9D9", linewidth=0.4)
    ax.set_xlim(0, n_cols)
    ax.set_ylim(n_rows, 0)
    ax.set_xticks(np.arange(n_cols) + 0.5, ["ABTS", "DPPH"])
    ax.set_yticks(np.arange(n_rows) + 0.5, [""] * n_rows)

    ax.set_title("10 mg/mL extract", pad=6, fontsize=8, fontweight="bold", color=TEXT_COLOR)
    ax.set_xlabel("Assay", fontweight="bold", fontsize=FONT_MIN + 0.5)
    ax.tick_params(axis="x", rotation=0, length=0)
    ax.tick_params(axis="y", rotation=0, length=0, labelsize=FONT_MIN)
    for side in ("left", "right", "top", "bottom"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_linewidth(0.7)
        ax.spines[side].set_color("black")

    draw_row_labels(fig, ax, labels)

    mappable = ScalarMappable(norm=norm, cmap=cmap)
    mappable.set_array([])
    cbar_ax = fig.add_axes([0.925, 0.17, 0.020, 0.66])
    cbar = fig.colorbar(mappable, cax=cbar_ax, orientation="vertical")
    cbar.set_label("Estimate", fontsize=FONT_MIN + 0.5, fontweight="bold")
    cbar.ax.tick_params(labelsize=FONT_MIN, width=0.6, length=3)
    cbar.ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    cbar.ax.tick_params(which="minor", length=2, width=0.5)

    for i in range(n_rows):
        for j in range(n_cols):
            if np.isfinite(est[i, j]):
                ax.text(j + 0.5, i + 0.5, p_to_stars(pvals[i, j]), ha="center", va="center",
                        fontsize=FONT_MIN + 0.5, fontweight="bold", color=text_color(cmap, norm, est[i, j]))

    fig.subplots_adjust(left=0.37, right=0.89, top=0.90, bottom=0.14)
    return fig


def save_tiff(fig, out_path: Path, dpi: int) -> None:
    fig.savefig(out_path, dpi=dpi, format="tiff", facecolor="white",
                bbox_inches="tight", pad_inches=0.15, pil_kwargs={"compression": "tiff_lzw"})
    with Image.open(out_path) as im:
        info_dpi = im.info.get("dpi", (dpi, dpi))
        rgb = im.convert("RGB")
    rgb.save(out_path, format="TIFF", compression="tiff_lzw", dpi=info_dpi)
    print(f"Saved: {out_path}")


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig = draw_figure(load_data(INPUT_CSV))
    for name, dpi in OUTPUTS.items():
        save_tiff(fig, OUTPUT_DIR / name, dpi)
    plt.close(fig)


if __name__ == "__main__":
    main()
