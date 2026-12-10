"""
_estilo_figuras.py - Estilo y utilidades compartidas por todos los scripts de figuras.

El estilo replica el de las figuras del proyecto QSAR (QSAR_Cannabaceae_Publication/02_Scripts/Figures):
  * Arial (o Helvetica / DejaVu Sans si no esta), tamano minimo de texto 7 pt, ancho de pagina 7.0 in
  * sin bordes superior y derecho, grosor de ejes 0.7
  * letras de panel (A, B, C...) en negrita, fuera del eje, arriba a la izquierda
  * salida SOLO en TIFF (RGB, compresion LZW) a 600 y 1200 dpi: Figure_<N>_600dpi.tiff / Figure_<N>_1200dpi.tiff

Los scripts leen SOLO de results/figure_inputs/ (copias de los resultados finales ya calculados);
ninguna figura lanza calculos ni modifica los resultados.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

RAIZ = Path(__file__).resolve().parents[1]          # repository root
DATOS = RAIZ / "results" / "figure_inputs"
OUT_MAIN = RAIZ / "results" / "main"
OUT_SI = RAIZ / "results" / "supplementary"

FIG_W = 7.0          # ancho de dos columnas (in)
FONT_MIN = 7.0       # tamano minimo de texto (pt)
DPIS = (600, 1200)

# Paleta Okabe-Ito (la misma de 08_mapa_mecanistico.py): distinguible con daltonismo
CLASES = ["referencia", "validacion", "cannabinoide", "terpeno"]
COLOR = {"referencia": "#009E73", "validacion": "#E69F00", "cannabinoide": "#0072B2", "terpeno": "#D55E00"}
NOMBRE_CLASE = {"referencia": "Reference antioxidants", "validacion": "Validation phenols",
                "cannabinoide": "Cannabinoids", "terpeno": "Terpenoids"}

NOMBRE_SITIO = {"OH_fenolico": "Phenolic O–H", "OH_enol": "Enolic O–H", "OH_carboxilo": "Carboxylic O–H",
                "OH_alifatico": "Aliphatic O–H", "CH_alilico": "Allylic C–H", "CH_bencilico": "Benzylic C–H"}
MARCADOR = {"OH_fenolico": "o", "OH_enol": "D", "OH_carboxilo": "s", "OH_alifatico": "^",
            "CH_alilico": "X", "CH_bencilico": "P"}

# Nombres para mostrar (los id del proyecto estan en espanol / abreviados)
NOMBRES = {
    "Acido-ascorbico": "Ascorbic acid", "Acido-clorogenico": "Chlorogenic acid", "Acido-galico": "Gallic acid",
    "Xantohumol": "Xanthohumol", "Catequina": "Catechin", "Quercetina": "Quercetin", "Rutina": "Rutin",
    "Catecol": "Catechol", "Fenol": "Phenol", "p-Cresol": "p-Cresol", "4-Metoxifenol": "4-Methoxyphenol",
    "Hidroquinona": "Hydroquinone", "cis-Nerolidol": "cis-Nerolidol", "trans-Nerolidol": "trans-Nerolidol",
    "Linalol": "Linalool", "trans-Ocimeno": "trans-Ocimene", "Geraniol": "Geraniol",
    "a-Humuleno": "α-Humulene", "b-Pineno": "β-Pinene", "a-Pineno": "α-Pinene",
    "Oxido-cariofileno": "Caryophyllene oxide", "d-Limoneno": "D-Limonene", "b-Mirceno": "β-Myrcene",
    "b-Cariofileno": "β-Caryophyllene",
    "ref-propeno": "Propene", "ref-tolueno": "Toluene", "ref-1-4-ciclohexadieno": "1,4-Cyclohexadiene",
}


def nombre(i: str) -> str:
    return NOMBRES.get(i, i)


def aplicar_estilo() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": FONT_MIN,
        "axes.labelsize": FONT_MIN + 0.5,
        "xtick.labelsize": FONT_MIN,
        "ytick.labelsize": FONT_MIN,
        "legend.fontsize": FONT_MIN,
        "axes.linewidth": 0.7,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "mathtext.fontset": "custom",
        "mathtext.rm": "sans",
        "mathtext.it": "sans:italic",
        "mathtext.bf": "sans:bold",
    })


def letra_panel(ax, letra: str, x: float = -0.14, y: float = 1.04) -> None:
    ax.text(x, y, letra, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def guardar_tiff(fig, carpeta: Path, numero: str) -> None:
    """Guarda Figure_<numero>_600dpi.tiff y Figure_<numero>_1200dpi.tiff (RGB, LZW, dpi en los metadatos)."""
    carpeta.mkdir(parents=True, exist_ok=True)
    for dpi in DPIS:
        ruta = carpeta / f"Figure_{numero}_{dpi}dpi.tiff"
        fig.savefig(ruta, dpi=dpi, format="tiff", facecolor="white", bbox_inches="tight", pad_inches=0.15,
                    pil_kwargs={"compression": "tiff_lzw"})
        with Image.open(ruta) as im:           # RGB (sin canal alfa) + dpi explicito
            rgb = im.convert("RGB")
        rgb.save(ruta, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
        with Image.open(ruta) as im:
            print(f"  {ruta.name}: {im.mode}, {im.size[0]}x{im.size[1]} px, "
                  f"{im.info.get('compression')}, {ruta.stat().st_size / 1e6:.1f} MB")
    plt.close(fig)
