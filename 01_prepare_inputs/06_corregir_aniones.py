"""
06_corregir_aniones.py — Corrige las especies anionicas para la via SPLET

El problema: las carpetas "anion" originales se construyeron como la molecula
entera con carga -1 y multiplicidad 1. Eso es imposible. Si la molecula neutra
tiene un numero par de electrones, anadir uno da un numero impar y la
multiplicidad tiene que ser 2. ORCA rechaza la entrada en decimas de segundo.

Ademas la especie estaba mal planteada quimicamente. Para la afinidad protonica
el anion que se necesita es la molecula DESPROTONADA en un sitio concreto:

    PA(sitio)  = H(A-)   + H(H+) - H(AH)
    ETE(sitio) = H(A.)   + H(e-) - H(A-)

donde A- y A. comparten esqueleto y difieren en un electron. Es decir: un anion
por cada sitio de abstraccion, con la geometria del radical, carga -1 y
multiplicidad 1.

Este script NO borra ni recalcula nada de lo ya hecho. Solo:
  1. elimina las carpetas "anion" mal construidas
  2. crea una carpeta "anion_<sitio>_<idx>" por cada radical existente
  3. reescribe indice_jobs.csv

Uso:
    python 06_corregir_aniones.py
    python correr_calculos.py --motor xtb --solvente methanol      # optimiza solo lo nuevo
    python 05_puntos_dft.py --teoria r2scan3c --nproc 8 --maxcore 3000
    python correr_calculos.py --motor orca --orca-bin "C:\\ORCA_6.1.1\\orca.exe"
"""
import argparse
import shutil
from pathlib import Path

import pandas as pd


def geometria(d: Path):
    """Geometria optimizada por xTB si existe; si no, la inicial."""
    for nombre in ("x.xtbopt.xyz", "xtbopt.xyz", "mol.xyz"):
        f = d / nombre
        if f.exists():
            lineas = f.read_text().splitlines()
            if len(lineas) > 2:
                return "\n".join(lineas[2:]) + "\n"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", default="dft_jobs")
    ap.add_argument("--conservar-viejos", action="store_true",
                    help="no borrar las carpetas anion mal construidas")
    args = ap.parse_args()

    raiz = Path(args.jobs)
    idx_path = raiz / "indice_jobs.csv"
    idx = pd.read_csv(idx_path)

    # 1) fuera los aniones mal construidos
    viejos = idx[idx.especie == "anion"]
    if not args.conservar_viejos:
        for r in viejos.ruta:
            shutil.rmtree(r, ignore_errors=True)
    idx = idx[idx.especie != "anion"].copy()
    print(f"Aniones mal construidos retirados:  {len(viejos)}")

    # 2) un anion por cada radical, con su geometria
    radicales = idx[idx.especie.str.startswith("rad_", na=False)]
    nuevos, sin_geometria = [], 0

    for _, r in radicales.iterrows():
        drad = Path(r.ruta)
        coords = geometria(drad)
        if coords is None:
            sin_geometria += 1
            continue

        nombre = r.especie.replace("rad_", "anion_", 1)
        dan = drad.parent / nombre
        dan.mkdir(exist_ok=True)
        n = coords.strip().count("\n") + 1
        (dan / "mol.xyz").write_text(f"{n}\n{r.id} {nombre}\n{coords}")
        (dan / "carga_uhf.txt").write_text("-1 0\n")   # carga -1, capa cerrada

        nuevos.append(dict(id=r.id, clase=r.clase, especie=nombre, sitio=r.sitio,
                           carga=-1, mult=1, ruta=str(dan)))

    idx = pd.concat([idx, pd.DataFrame(nuevos)], ignore_index=True)
    idx.to_csv(idx_path, index=False)

    print(f"Aniones creados (uno por sitio):    {len(nuevos)}")
    if sin_geometria:
        print(f"Radicales sin geometria, omitidos:  {sin_geometria}")
    print(f"Total de especies en el indice:     {len(idx)}")
    print(f"\nSiguiente paso, en este orden:")
    print(f"    python correr_calculos.py --motor xtb --solvente methanol")
    print(f"    python 05_puntos_dft.py --teoria r2scan3c --nproc 8 --maxcore 3000")
    print(f'    python correr_calculos.py --motor orca --orca-bin "C:\\ORCA_6.1.1\\orca.exe"')
    print("\nNada de lo ya calculado se repite: el lanzador salta lo que tiene salida.")


if __name__ == "__main__":
    main()
