"""
10_preparar_cierre.py - Prepara los calculos que cierran los huecos del analisis ORCA/xTB.
NO toca dft_jobs: crea carpetas nuevas y reutiliza los scripts 04, 05 y correr_calculos.py.

Huecos que cierra (ver REVISION_RESULTADOS_ORCA.md):
  termico   (09_termoquimica_xtb.py)  entalpias en vez de energias electronicas
  ch        enumeracion COMPLETA de C-H alilicos y bencilicos (antes: solo los dos primeros alilicos)
  valch     validacion de BDE de C-H con compuestos de referencia (referencias_CH.csv)
  geomet    sensibilidad a la geometria: reoptimizar en etanol (ALPB) un subconjunto y recalcular
  conf      sensibilidad conformacional: 3 mejores conformeros por especie en 7 moleculas clave
  freq      entalpias a NIVEL DFT (ORCA OPT FREQ, r2SCAN-3c, SMD etanol) para los 6 fenoles de validacion, Trolox, CBD y
            trans-ocimeno: decide si la correccion termica de xTB (que hoy sobrecorrige) se puede usar o se reportan
            energias electronicas. Requiere ORCA.

Todas las etapas siguen el mismo patron (xTB en cualquier portatil; ORCA solo donde se indica):
    python 10_preparar_cierre.py ch --paso preparar          # crea dft_jobs_cierre/ (sin ORCA)
    python correr_calculos.py --jobs dft_jobs_cierre --motor xtb --solvente methanol --xtb-bin <xtb>
    python 10_preparar_cierre.py ch --paso seleccionar       # elige que sitios van a ORCA
    python 05_puntos_dft.py --jobs dft_jobs_cierre --lista dft_jobs_cierre/seleccion_orca.csv --teoria r2scan3c --solvente ethanol --nproc 8 --maxcore 3000
    python correr_calculos.py --jobs dft_jobs_cierre --motor orca --orca-bin <orca>      # aqui hace falta ORCA 6.1.1
    python 04_collect_dft.py --jobs dft_jobs dft_jobs_cierre --motor orca --out resultados_etanol_cierre

Las geometrias xTB de los sitios nuevos parten de la geometria OPTIMIZADA de la molecula neutra (mismo confórmero),
no de una nueva incrustacion RDKit: asi neutro y radical comparten conformero.
"""
import argparse
import importlib.util
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

ORIG = Path("dft_jobs")
CLASES_C_H = ("terpeno", "cannabinoide", "referencia")
SM_ALIL = "[CX4;H1,H2,H3][CX3]=[CX3]"
SM_BENC = "[CX4;H1,H2,H3]c"
DONANTES = {"OH_fenolico", "OH_enol"}


def cargar_03():
    spec = importlib.util.spec_from_file_location("prep03", "03_prepare_dft.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def ruta(r):
    return Path(str(r).replace("\\", "/"))


def leer_xyz(p: Path):
    lin = p.read_text().splitlines()
    n = int(lin[0])
    return [l.split()[:4] for l in lin[2:2 + n]]


def escribir_job(d: Path, id_, especie, atomos, carga, uhf):
    d.mkdir(parents=True, exist_ok=True)
    xyz = "\n".join(f"{a[0]:<3}{float(a[1]):14.8f}{float(a[2]):14.8f}{float(a[3]):14.8f}" for a in atomos) + "\n"
    (d / "mol.xyz").write_text(f"{len(atomos)}\n{id_} {especie}\n{xyz}")
    (d / "carga_uhf.txt").write_text(f"{carga} {uhf}\n")


def fila(id_, clase, especie, sitio, carga, mult, d):
    return dict(id=id_, clase=clase, especie=especie, sitio=sitio, carga=carga, mult=mult,
                ruta=str(d).replace("\\", "/"))


def geom_neutro(id_):
    for n in ("x.xtbopt.xyz", "xtbopt.xyz", "mol.xyz"):
        f = ORIG / id_ / "neutro" / n
        if f.exists():
            return leer_xyz(f)
    raise FileNotFoundError(f"sin geometria del neutro de {id_}")


def quitar_H(id_, smiles, idx_pesado, atomos):
    """Quita de `atomos` (orden RDKit con H) un H unido al atomo pesado idx_pesado."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    sim = [a.GetSymbol() for a in mol.GetAtoms()]
    if sim != [a[0] for a in atomos]:
        raise ValueError(f"{id_}: el orden de atomos de la geometria no coincide con el SMILES")
    h = next(v.GetIdx() for v in mol.GetAtomWithIdx(idx_pesado).GetNeighbors() if v.GetSymbol() == "H")
    return [a for i, a in enumerate(atomos) if i != h]


def sitios_ch_completos(mol):
    out, vistos = [], set()
    for et, sma in (("CH_alilico", SM_ALIL), ("CH_bencilico", SM_BENC)):
        for h in mol.GetSubstructMatches(Chem.MolFromSmarts(sma)):
            if h[0] not in vistos:
                vistos.add(h[0])
                out.append((et, h[0]))
    return out


def guardar_indice(out: Path, filas, extra=None):
    df = pd.DataFrame(filas)
    if extra is not None:
        df = pd.concat([df, extra], ignore_index=True)
    out.mkdir(exist_ok=True)
    df.to_csv(out / "indice_jobs.csv", index=False)
    return df


# --------------------------------------------------------------------------------------- ch
def etapa_ch(a):
    out = Path(a.out)
    if a.paso == "preparar":
        met = pd.read_csv("metabolitos.csv")
        viejo = pd.read_csv(ORIG / "indice_jobs.csv")
        hechos = set(zip(viejo.id, viejo.especie))
        filas = []
        for r in met.itertuples():
            if r.clase not in CLASES_C_H:
                continue
            mol = Chem.MolFromSmiles(r.smiles)
            for et, idx in sitios_ch_completos(mol):
                esp = f"rad_{et}_{idx}"
                if (r.id, esp) in hechos:
                    continue
                d = out / r.id / esp
                escribir_job(d, r.id, esp, quitar_H(r.id, r.smiles, idx, geom_neutro(r.id)), 0, 1)
                filas.append(fila(r.id, r.clase, esp, et, 0, 2, d))
        df = guardar_indice(out, filas)
        print(f"sitios C-H nuevos: {len(df)} radicales en {df.id.nunique()} moleculas")
        print(df.groupby(["clase", "sitio"]).size().to_string())
        print(f"\nsiguiente: python correr_calculos.py --jobs {out} --motor xtb --solvente methanol --xtb-bin <xtb>")
    else:                                   # seleccionar
        # BDE a nivel xTB de TODOS los sitios C-H (viejos y nuevos): se calcula con el colector
        #   python 04_collect_dft.py --jobs dft_jobs dft_jobs_cierre --motor xtb --out resultados_xtb_ch
        f = Path(a.xtb_resultados) / "descriptores_por_sitio.csv"
        s = pd.read_csv(f)
        ch = s[s.sitio.str.startswith("CH")].copy()
        ch["rango_xtb"] = ch.groupby("id").BDE.rank(method="first")
        sel = ch[ch.rango_xtb <= a.k]
        nuevos = pd.read_csv(out / "indice_jobs.csv")[["id", "especie"]]
        lista = sel.merge(nuevos, on=["id", "especie"])[["id", "especie", "sitio", "BDE", "rango_xtb"]]
        lista.rename(columns={"BDE": "BDE_xtb"}).to_csv(out / "seleccion_orca.csv", index=False)
        ya = sel.merge(nuevos, on=["id", "especie"], how="left", indicator=True)
        print(f"por molecula se toman los {a.k} C-H de menor BDE xTB (viejos + nuevos)")
        print(f"  ya calculados con ORCA entre ellos: {(ya._merge == 'left_only').sum()}")
        print(f"  nuevos que van a ORCA:             {len(lista)}  -> {out}/seleccion_orca.csv")
        print("  mas bajos por molecula, ya incluyendo los nuevos (BDE xTB):")
        print(ch.loc[ch.groupby('id').BDE.idxmin()][["id", "especie", "BDE"]].round(1).to_string(index=False))


# ------------------------------------------------------------------------------------ valch
def etapa_valch(a):
    P = cargar_03()
    out = Path(a.out)
    ref = pd.read_csv("referencias_CH.csv")
    filas = []
    for r in ref.itertuples():
        mol = Chem.MolFromSmiles(r.smiles)
        hit = mol.GetSubstructMatches(Chem.MolFromSmarts(r.sitio_smarts))
        if not hit:
            sys.exit(f"{r.id}: el SMARTS {r.sitio_smarts} no coincide")
        idx = hit[0][0]
        coords, molH = P.xyz_de_mol(mol)
        rad = P.quitar_H_de(molH, idx)
        nombre = f"rad_CH_ref_{idx}"
        for esp, carga, mult, xyz, sitio in (("neutro", 0, 1, coords, "-"), (nombre, 0, 2, P.xyz_desde_mol3d(rad), "CH_ref")):
            d = out / r.id / esp
            d.mkdir(parents=True, exist_ok=True)
            (d / "mol.xyz").write_text(f"{xyz.count(chr(10))}\n{r.id} {esp}\n{xyz}")
            (d / "carga_uhf.txt").write_text(f"{carga} {mult - 1}\n")
            filas.append(fila(r.id, r.clase, esp, sitio, carga, mult, d))
    h = ORIG / "_atomo_H"
    dH = out / "_atomo_H"
    if h.exists():
        shutil.copytree(h, dH, dirs_exist_ok=True)       # el atomo de H (y su orca.out) se reutiliza
    filas.append(fila("_atomo_H", "referencia_interna", "neutro", "-", 0, 2, dH))
    df = guardar_indice(out, filas)
    print(f"{len(df)} especies ({len(ref)} compuestos de referencia de C-H) en {out}")
    if ref.bde_lit.isna().any():
        print("\nAVISO: referencias_CH.csv tiene bde_lit vacio. Complete los valores experimentales desde una compilacion\n"
              "citable y anote la fuente; sin ellos el colector no puede calcular el error de validacion.")


# ---------------------------------------------------------------------------------- geomet
def sitios_clave():
    """(id -> [especies]) del subconjunto de sensibilidad: validacion, Trolox y los tres cannabinoides acidos."""
    s = pd.read_csv("resultados_etanol/descriptores_por_sitio.csv")
    don = s[s.sitio.isin(DONANTES)]
    sp = don.loc[don.groupby("id").PA.idxmin()].set_index("id")
    ht = don.loc[don.groupby("id").BDE.idxmin()].set_index("id")
    return sp, ht


def etapa_geomet(a):
    out = Path(a.out)
    viejo = pd.read_csv(ORIG / "indice_jobs.csv")
    sp, ht = sitios_clave()
    ids = ["Fenol", "p-Cresol", "4-Metoxifenol", "Catecol", "Hidroquinona", "BHT", "Trolox", "THCA", "CBDA", "CBGA"]
    filas = []
    for i in ids:
        esp = ["neutro", ht.loc[i, "especie"]]                                  # BDE: neutro + radical del sitio HAT
        if i in ("Trolox", "THCA", "CBDA", "CBGA"):                             # PA/ETE/IP: anion y radical del sitio SPLET, y cation
            esp += [sp.loc[i, "especie"], sp.loc[i, "especie"].replace("rad_", "anion_", 1)]
        if i == "Trolox":
            esp += ["cation"]
        for e in dict.fromkeys(esp):
            r = viejo[(viejo.id == i) & (viejo.especie == e)].iloc[0]
            src = ruta(r.ruta)
            g = next(src / n for n in ("x.xtbopt.xyz", "xtbopt.xyz", "mol.xyz") if (src / n).exists())
            d = out / i / e
            escribir_job(d, i, e, leer_xyz(g), r.carga, r.mult - 1)
            filas.append(fila(i, r.clase, e, r.sitio, r.carga, r.mult, d))
    dH = out / "_atomo_H"
    shutil.copytree(ORIG / "_atomo_H", dH, dirs_exist_ok=True)
    filas.append(fila("_atomo_H", "referencia_interna", "neutro", "-", 0, 2, dH))
    df = guardar_indice(out, filas)
    print(f"{len(df) - 1} especies de {len(ids)} moleculas en {out} (partiendo de la geometria xTB-metanol)")
    print(f"siguiente: python correr_calculos.py --jobs {out} --motor xtb --solvente ethanol --xtb-bin <xtb> --rehacer")


# ------------------------------------------------------------------------------------ conf
MOL_CONF = ["THCA", "CBDA", "CBGA", "CBD", "CBG", "Trolox", "Xantohumol"]


def etapa_conf(a):
    P = cargar_03()
    out = Path(a.out)
    if a.paso == "preparar":
        met = pd.read_csv("metabolitos.csv").set_index("id")
        sp, ht = sitios_clave()
        filas = []
        rng = np.random.default_rng(2026)
        for i in MOL_CONF:
            smi = met.loc[i, "smiles"]
            mol = Chem.AddHs(Chem.MolFromSmiles(smi))
            ps = AllChem.ETKDGv3()
            ps.randomSeed = int(rng.integers(1, 10**6))
            ps.pruneRmsThresh = 0.5
            cids = list(AllChem.EmbedMultipleConfs(mol, a.n_conf, ps))
            res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
            e = np.array([x[1] for x in res])
            orden = [cids[k] for k in np.argsort(e)[:a.n_xtb]]
            pesados = {x.GetIdx(): x.GetSymbol() for x in mol.GetAtoms()}
            ids_h = {}
            for etq, idx_row in (("HAT", ht.loc[i]), ("SPLET", sp.loc[i])):
                idx_at = int(str(idx_row.especie).rsplit("_", 1)[1])
                ids_h[etq] = (idx_at, idx_row.especie)
            especies = {"neutro": (0, 0, None), ids_h["HAT"][1]: (0, 1, ids_h["HAT"][0]),
                        ids_h["SPLET"][1].replace("rad_", "anion_", 1): (-1, 0, ids_h["SPLET"][0])}
            for n, cid in enumerate(orden, 1):
                conf = mol.GetConformer(cid)
                atomos = [[a_.GetSymbol(), *conf.GetAtomPosition(a_.GetIdx())] for a_ in mol.GetAtoms()]
                for esp, (carga, uhf, idx_at) in especies.items():
                    at = atomos
                    if idx_at is not None:
                        h = next(v.GetIdx() for v in mol.GetAtomWithIdx(idx_at).GetNeighbors() if v.GetSymbol() == "H")
                        at = [x for k, x in enumerate(atomos) if k != h]
                    nombre = f"{esp}__c{n}"
                    d = out / i / nombre
                    escribir_job(d, i, nombre, at, carga, uhf)
                    filas.append(fila(i, "conformeros", nombre, "-", carga, uhf + 1, d))
        df = guardar_indice(out, filas)
        print(f"{len(df)} optimizaciones xTB (conformeros) en {out}")
        print(f"siguiente: python correr_calculos.py --jobs {out} --motor xtb --solvente methanol --xtb-bin <xtb>")
    else:                                   # seleccionar: los 3 de menor energia xTB por especie base
        import re
        idx = pd.read_csv(out / "indice_jobs.csv")
        E = []
        for r in idx.itertuples():
            f = ruta(r.ruta) / "xtb.out"
            t = f.read_text(errors="ignore") if f.exists() else ""
            m = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", t)
            E.append(float(m[-1]) if m else np.nan)
        idx["E_xtb"] = E
        idx["base"] = idx.especie.str.replace(r"__c\d+$", "", regex=True)
        idx["rango"] = idx.groupby(["id", "base"]).E_xtb.rank(method="first")
        sel = idx[idx.rango <= a.k]
        sel[["id", "especie"]].to_csv(out / "seleccion_orca.csv", index=False)
        print(f"{len(sel)} conformeros a ORCA ({a.k} por especie) -> {out}/seleccion_orca.csv")


# ----------------------------------------------------------------------------------- freq
ORCA_FREQ = """! r2SCAN-3c CPCM {extra} OPT FREQ
%pal nprocs {nproc} end
%maxcore {maxcore}
%cpcm
  smd true
  SMDsolvent "ethanol"
end
* xyz {carga} {mult}
{coords}*
"""


def etapa_freq(a):
    out = Path(a.out)
    viejo = pd.read_csv(ORIG / "indice_jobs.csv")
    s = pd.read_csv("resultados_etanol/descriptores_por_sitio.csv")
    ids = ["Fenol", "p-Cresol", "4-Metoxifenol", "Catecol", "Hidroquinona", "BHT", "Trolox", "CBD", "trans-Ocimeno"]
    filas = []
    for i in ids:
        esp = ["neutro", s[s.id == i].sort_values("BDE").iloc[0].especie]       # neutro + radical de menor BDE
        for e in esp:
            r = viejo[(viejo.id == i) & (viejo.especie == e)].iloc[0]
            src = ruta(r.ruta)
            g = next(src / n for n in ("x.xtbopt.xyz", "xtbopt.xyz", "mol.xyz") if (src / n).exists())
            d = out / i / e
            atomos = leer_xyz(g)
            escribir_job(d, i, e, atomos, r.carga, r.mult - 1)
            coords = "".join(f"{x[0]:<3}{float(x[1]):16.9f}{float(x[2]):16.9f}{float(x[3]):16.9f}\n" for x in atomos)
            (d / "orca.inp").write_text(ORCA_FREQ.format(extra="UKS" if r.mult > 1 else "", nproc=a.nproc,
                                                         maxcore=a.maxcore, carga=r.carga, mult=r.mult, coords=coords))
            filas.append(fila(i, r.clase, e, r.sitio, r.carga, r.mult, d))
    dH = out / "_atomo_H"
    shutil.copytree(ORIG / "_atomo_H", dH, dirs_exist_ok=True)       # SP del atomo de H (el colector suma 5/2 RT con --entalpia)
    filas.append(fila("_atomo_H", "referencia_interna", "neutro", "-", 0, 2, dH))
    df = guardar_indice(out, filas)
    print(f"{len(df) - 1} trabajos ORCA OPT FREQ de {len(ids)} moleculas en {out} (nproc={a.nproc}, maxcore={a.maxcore})")
    print(f"siguiente (ORCA): python correr_calculos.py --jobs {out} --motor orca --orca-bin <orca>")
    print(f"luego:            python 04_collect_dft.py --jobs {out} --motor orca --entalpia --out resultados_freq")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("etapa", choices=["ch", "valch", "geomet", "conf", "freq"])
    ap.add_argument("--paso", choices=["preparar", "seleccionar"], default="preparar")
    ap.add_argument("--out", default=None, help="carpeta de trabajos (por defecto una por etapa)")
    ap.add_argument("--nproc", type=int, default=8, help="freq: nucleos para ORCA")
    ap.add_argument("--maxcore", type=int, default=3000, help="freq: MB por nucleo")
    ap.add_argument("--k", type=int, default=3, help="ch: C-H por molecula a ORCA; conf: conformeros por especie")
    ap.add_argument("--xtb-resultados", default="resultados_xtb_ch",
                    help="ch/seleccionar: salida del colector xTB con las dos carpetas de trabajos")
    ap.add_argument("--n-conf", type=int, default=60, help="conf: conformeros RDKit generados por molecula")
    ap.add_argument("--n-xtb", type=int, default=12, help="conf: los de menor energia MMFF que se optimizan con xTB")
    a = ap.parse_args()
    a.out = a.out or {"ch": "dft_jobs_cierre", "valch": "dft_jobs_valch",
                      "geomet": "dft_jobs_geom_etanol", "conf": "dft_jobs_conf", "freq": "dft_jobs_freq"}[a.etapa]
    {"ch": etapa_ch, "valch": etapa_valch, "geomet": etapa_geomet, "conf": etapa_conf, "freq": etapa_freq}[a.etapa](a)


if __name__ == "__main__":
    main()
