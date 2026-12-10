"""
11_ch_completo.py - Enumeracion COMPLETA de C-H alilicos y bencilicos sobre el conjunto FINAL (resultados_etanol_v2).

Por que: 03_prepare_dft.py solo calculaba los dos primeros C-H alilicos de cada molecula (por orden de indice
atomico) y ningun bencilico. En THC, THCV, CBD, CBDV y CBDA quedaba sin calcular el C-H a la vez bencilico y alilico,
que es el mas activado, asi que su BDE minima era una cota superior (ver CORRECCIONES_2026-11-18.md, seccion 6).

Que hace (solo prepara; los calculos se lanzan con correr_calculos.py y correr_orca.sh):
  preparar   crea dft_jobs_ch/ con un radical por cada C-H que aun no esta calculado en el conjunto final.
             Parte de la geometria xTB del NEUTRO que esta en el conjunto final (para las 6 moleculas corregidas,
             la de dft_jobs_recalc / dft_jobs_recalc2), con el mismo conformero que el neutro.
  rehacer    CBDA rad_OH_fenolico_25: en la optimizacion xTB el radical se reorganizo (se formo un enlace O-C con
             el alqueno). Se rehace restringiendo esa distancia, para obtener el fenoxilo y no el producto ciclado.

Uso (desde la carpeta del proyecto):
    python 11_ch_completo.py preparar
    python correr_calculos.py --jobs dft_jobs_ch --motor xtb --solvente methanol --xtb-bin <xtb>
    python 05_puntos_dft.py --jobs dft_jobs_ch --teoria r2scan3c --solvente ethanol --nproc 8 --maxcore 1500
"""
import argparse
import importlib.util
import shutil
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem

JOBS_FINAL = ["dft_jobs", "dft_jobs_etanol130", "dft_jobs_recalc", "dft_jobs_recalc2"]
SUSTITUYEN = {"dft_jobs_recalc", "dft_jobs_recalc2"}
CLASES = ("terpeno", "cannabinoide", "referencia")


def cargar(nombre, archivo):
    spec = importlib.util.spec_from_file_location(nombre, archivo)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def indice_final():
    """El mismo indice que arma 04_collect_dft.py con --sustituir dft_jobs_recalc dft_jobs_recalc2."""
    partes = [pd.read_csv(Path(j) / "indice_jobs.csv").assign(_c=j) for j in JOBS_FINAL]
    idx = pd.concat(partes, ignore_index=True)
    nuevos = set(idx.loc[idx._c.isin(SUSTITUYEN), "id"]) - {"_atomo_H"}
    idx = idx[~(idx.id.isin(nuevos) & ~idx._c.isin(SUSTITUYEN))]
    return idx.drop_duplicates(subset=["id", "especie"], keep="last").reset_index(drop=True)


def preparar(out):
    p10 = cargar("p10", "10_preparar_cierre.py")
    met = pd.read_csv("metabolitos.csv")
    idx = indice_final()
    hechos = set(zip(idx.id, idx.especie))
    ruta_neutro = {r.id: Path(str(r.ruta).replace("\\", "/")) for r in idx.itertuples() if r.especie == "neutro"}
    filas, resumen = [], []
    for r in met.itertuples():
        if r.clase not in CLASES:
            continue
        mol = Chem.MolFromSmiles(r.smiles)
        geom = next((ruta_neutro[r.id] / n for n in ("x.xtbopt.xyz", "xtbopt.xyz", "mol.xyz")
                     if (ruta_neutro[r.id] / n).exists()), None)
        if geom is None:
            sys.exit(f"sin geometria del neutro de {r.id}")
        atomos = p10.leer_xyz(geom)
        todos = p10.sitios_ch_completos(mol)
        nuevos = 0
        for et, idx_at in todos:
            esp = f"rad_{et}_{idx_at}"
            if (r.id, esp) in hechos:
                continue
            d = Path(out) / r.id / esp
            p10.escribir_job(d, r.id, esp, p10.quitar_H(r.id, r.smiles, idx_at, atomos), 0, 1)
            filas.append(p10.fila(r.id, r.clase, esp, et, 0, 2, d))
            nuevos += 1
        resumen.append((r.id, len(todos), len(todos) - nuevos, nuevos))
    df = p10.guardar_indice(Path(out), filas)
    print(f"{'molecula':<18}{'C-H totales':>12}{'ya calculados':>15}{'nuevos':>8}")
    for m, t, h, n in resumen:
        print(f"{m:<18}{t:>12}{h:>15}{n:>8}")
    print(f"\nradicales nuevos: {len(df)} en {df.id.nunique()} moleculas -> {out}/indice_jobs.csv")
    print(df.groupby(["clase", "sitio"]).size().to_string())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("etapa", choices=["preparar"])
    ap.add_argument("--out", default="dft_jobs_ch")
    a = ap.parse_args()
    if Path(a.out).exists():
        sys.exit(f"{a.out} ya existe: usa otra carpeta con --out o borrala a mano si de verdad quieres rehacerla")
    preparar(a.out)


if __name__ == "__main__":
    main()
