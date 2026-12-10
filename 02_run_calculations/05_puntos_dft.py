"""
05_puntos_dft.py — Energias DFT de punto unico sobre las geometrias de xTB

Por que: GFN2-xTB optimiza bien las geometrias, pero no esta parametrizado para
energias de disociacion de enlace ni para especies de capa abierta, asi que sus
BDE no son usables. Las geometrias si lo son. Este script las reutiliza y solo
recalcula la energia con un funcional que describe radicales correctamente.

Un punto unico es varias veces mas barato que una optimizacion completa, asi que
esto corre en un portatil de noche.

Uso:
    python 05_puntos_dft.py --jobs dft_jobs --teoria wb97x --nproc 8
    python correr_calculos.py --motor orca --orca-bin "C:\\orca\\orca.exe"
    python 04_collect_dft.py --motor orca --out resultados_dft
"""
import argparse
from pathlib import Path

import pandas as pd

# Funcionales ordenados por idoneidad para termoquimica de radicales.
# wB97X-D4 y M06-2X son los estandar para BDE; B3LYP subestima sistematicamente
# las energias de disociacion y no conviene aqui.
TEORIAS = {
    "wb97x":    "wB97X-D4 def2-TZVP RIJCOSX def2/J",
    "m062x":    "M062X def2-TZVP RIJCOSX def2/J",
    "r2scan3c": "r2SCAN-3c",
    "b3lyp":    "B3LYP def2-TZVP D3BJ RIJCOSX def2/J",
}

PLANTILLA = """! {metodo} CPCM {extra} SP
%pal nprocs {nproc} end
%maxcore {maxcore}
%cpcm
  smd true
  SMDsolvent "{solvente}"
end
* xyz {carga} {mult}
{coords}*
"""


def geometria_optimizada(d: Path):
    """Devuelve las coordenadas optimizadas por xTB, o las iniciales si no hay."""
    for nombre in ("x.xtbopt.xyz", "xtbopt.xyz"):
        f = d / nombre
        if f.exists():
            lineas = f.read_text().splitlines()
            if len(lineas) > 2:
                return "\n".join(lineas[2:]) + "\n", True
    f = d / "mol.xyz"
    if f.exists():
        lineas = f.read_text().splitlines()
        return "\n".join(lineas[2:]) + "\n", False
    return None, False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", default="dft_jobs")
    ap.add_argument("--teoria", choices=list(TEORIAS), default="wb97x")
    ap.add_argument("--solvente", default="ethanol",
                    help="medio del ensayo; las energias de este estudio son SMD en ethanol")
    ap.add_argument("--lista", default=None, metavar="CSV",
                    help="CSV con columnas id,especie: escribe entrada solo para esas especies")
    ap.add_argument("--solo-pendientes", action="store_true",
                    help="no reescribir la entrada de las carpetas que ya tienen orca.out")
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--maxcore", type=int, default=2500)
    args = ap.parse_args()

    raiz = Path(args.jobs)
    idx = pd.read_csv(raiz / "indice_jobs.csv")
    metodo = TEORIAS[args.teoria]

    permitidas = None
    if args.lista:
        permitidas = set(map(tuple, pd.read_csv(args.lista)[["id", "especie"]].values.tolist()))

    escritos = sin_optimizar = faltantes = 0
    for _, r in idx.iterrows():
        if permitidas is not None and (r.id, r.especie) not in permitidas:
            continue
        d = Path(str(r.ruta).replace("\\", "/"))
        if args.solo_pendientes and (d / "orca.out").exists() and (d / "orca.out").stat().st_size > 0:
            continue
        coords, optimizada = geometria_optimizada(d)
        if coords is None:
            faltantes += 1
            continue
        if not optimizada:
            sin_optimizar += 1
        (d / "orca.inp").write_text(PLANTILLA.format(
            metodo=metodo, extra="UKS" if r.mult > 1 else "",
            nproc=args.nproc, maxcore=args.maxcore, solvente=args.solvente,
            carga=r.carga, mult=r.mult, coords=coords))
        escritos += 1

    print(f"Entradas ORCA escritas:        {escritos}")
    print(f"  sobre geometria de xTB:      {escritos - sin_optimizar}")
    if sin_optimizar:
        print(f"  sobre geometria inicial:     {sin_optimizar}  (xTB no dejo xtbopt.xyz)")
    if faltantes:
        print(f"  sin geometria, omitidas:     {faltantes}")
    print(f"Nivel de teoria:               {metodo}")
    print(f"Solvente:                      {args.solvente}")
    print(f"\nPara lanzarlos:\n"
          f'    python correr_calculos.py --motor orca --orca-bin "<ruta a orca>"')


if __name__ == "__main__":
    main()
