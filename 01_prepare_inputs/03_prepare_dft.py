"""
03_prepare_dft.py — Prepara los calculos DFT de descriptores antioxidantes

Genera, para cada metabolito:
  - la especie neutra
  - un radical por cada sitio de abstraccion de H (O-H fenolico, O-H alifatico,
    y C-H alilico/bencilico en los terpenos, que carecen de OH fenolico)
  - el cation radical (para IP)
  - el anion (para PA)

Con esas energias se obtienen los descriptores de los tres mecanismos:
  HAT     BDE = H(radical) + H(H.) - H(neutro)
  SET-PT  IP  = H(cation.) + H(e-) - H(neutro)      PDE = H(radical) + H(H+) - H(cation.)
  SPLET   PA  = H(anion) + H(H+) - H(neutro)        ETE = H(radical) + H(e-) - H(anion)

Uso:
    python 03_prepare_dft.py --nivel xtb     # nivel 1: rapido, para ver si separa
    python 03_prepare_dft.py --nivel dft     # nivel 2: ORCA, numeros publicables
"""
import argparse, os, shutil, sys
from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

# Sitios de abstraccion de hidrogeno
SITIOS = {
    "OH_fenolico":  "[OX2H][c]",
    "OH_enol":      "[OX2H][CX3]=[CX3]",           # sitio activo del acido ascorbico
    "OH_alifatico": "[OX2H][CX4]",
    "OH_carboxilo": "[OX2H][CX3]=[OX1]",           # BDE alta, se incluye por completitud
    "CH_alilico":   "[CX4;H1,H2,H3][CX3]=[CX3]",   # unica via posible en terpenos
}
MAX_CH_ALILICO = 2   # limita el costo en terpenos muy insaturados

# Niveles de teoria disponibles. r2SCAN-3c es un metodo compuesto de ORCA
# disenado para termoquimica precisa a bajo costo: es el nivel realista en un
# portatil y es plenamente publicable. B3LYP/def2-TZVP solo si tienes cluster.
NIVELES = {
    "r2scan3c": "r2SCAN-3c",
    "b97-3c":   "B97-3c",
    "b3lyp":    "B3LYP def2-TZVP D3BJ RIJCOSX def2/J",
    "wb97x":    "wB97X-D4 def2-TZVP RIJCOSX def2/J",
}

ORCA_TPL = """! {metodo} CPCM {extra} {tarea}
%pal nprocs {nproc} end
%maxcore {maxcore}
%cpcm
  smd true
  SMDsolvent "{solvente}"
end
* xyz {carga} {mult}
{coords}*
"""

def sitios_abstraccion(mol):
    """Un sitio por atomo: si varios patrones coinciden, gana el primero declarado."""
    vistos, out = set(), []
    for etiqueta, sma in SITIOS.items():
        patt = Chem.MolFromSmarts(sma)
        hits = [h for h in mol.GetSubstructMatches(patt) if h[0] not in vistos]
        if etiqueta == "CH_alilico":
            hits = hits[:MAX_CH_ALILICO]
        for h in hits:
            vistos.add(h[0])                 # el primer atomo del SMARTS pierde el H
            out.append((etiqueta, h[0]))
    return out

def xyz_de_mol(mol, semilla=0xC0FFEE):
    m = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3(); ps.randomSeed = semilla
    if AllChem.EmbedMolecule(m, ps) != 0:
        ps.useRandomCoords = True
        if AllChem.EmbedMolecule(m, ps) != 0:
            return None, None
    try: AllChem.MMFFOptimizeMolecule(m, maxIters=2000)
    except Exception: AllChem.UFFOptimizeMolecule(m, maxIters=2000)
    conf = m.GetConformer()
    lineas = []
    for a in m.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        lineas.append(f"{a.GetSymbol():<3}{p.x:14.8f}{p.y:14.8f}{p.z:14.8f}")
    return "\n".join(lineas) + "\n", m

def quitar_H_de(mol_conH, idx_pesado):
    """Devuelve el molblock del radical tras quitar un H del atomo indicado."""
    em = Chem.RWMol(mol_conH)
    objetivo = None
    for vec in em.GetAtomWithIdx(idx_pesado).GetNeighbors():
        if vec.GetSymbol() == "H":
            objetivo = vec.GetIdx(); break
    if objetivo is None: return None
    em.RemoveAtom(objetivo)
    a = em.GetAtomWithIdx(idx_pesado)
    a.SetNumRadicalElectrons(1); a.SetNoImplicit(True)
    return em.GetMol()

def xyz_desde_mol3d(m):
    conf = m.GetConformer(); lineas = []
    for a in m.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        lineas.append(f"{a.GetSymbol():<3}{p.x:14.8f}{p.y:14.8f}{p.z:14.8f}")
    return "\n".join(lineas) + "\n"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default="metabolitos.csv")
    ap.add_argument("--out", default="dft_jobs")
    ap.add_argument("--nivel", choices=["xtb", "orca"], default="xtb")
    ap.add_argument("--teoria", choices=list(NIVELES), default="r2scan3c",
                    help="nivel de teoria para ORCA (por defecto r2SCAN-3c)")
    ap.add_argument("--solo-sitio-debil", metavar="CSV",
                    help="CSV de resultados xTB: calcula solo el sitio de menor BDE "
                         "de cada molecula, en vez de todos. Reduce el costo ~3 veces")
    ap.add_argument("--solvente", default="methanol",
                    help="solvente del ensayo DPPH (methanol o ethanol)")
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--maxcore", type=int, default=3000)
    ap.add_argument("--sobrescribir", action="store_true",
                    help="BORRA la carpeta --out si existe (con 4 GB de calculos, no usar por descuido)")
    ap.add_argument("--freq", action="store_true",
                    help="anadir calculo de frecuencias (entalpias reales, mas caro)")
    args = ap.parse_args()

    out = Path(args.out)
    if out.exists():
        if not args.sobrescribir:
            sys.exit(f"{out} ya existe y contiene calculos. Este script la borra al empezar: "
                     f"usa otra carpeta con --out o agrega --sobrescribir si de verdad quieres rehacerla.")
        shutil.rmtree(out)
    out.mkdir(parents=True)

    df = pd.read_csv(args.csv)
    tarea = "OPT FREQ" if args.freq else "OPT"
    metodo = NIVELES[args.teoria]

    sitios_permitidos = None
    if args.solo_sitio_debil:
        prev = pd.read_csv(args.solo_sitio_debil)
        col = "especie" if "especie" in prev else None
        if col is None:
            sys.exit("El CSV debe ser descriptores_por_molecula.csv del paso xTB")
        sitios_permitidos = set(zip(prev.id, prev[col]))
        print(f"Modo sitio-debil: {len(sitios_permitidos)} radicales en vez de todos")
    registro, n_jobs = [], 0

    for _, r in df.iterrows():
        mol = Chem.MolFromSmiles(r.smiles)
        coords, molH = xyz_de_mol(mol)
        if coords is None:
            print(f"  !! no se pudo generar 3D: {r.id}"); continue

        d = out / r.id; d.mkdir()
        especies = [("neutro", 0, 1, coords, "-")]

        for etiqueta, idx in sitios_abstraccion(mol):
            nombre_esp = f"rad_{etiqueta}_{idx}"
            if sitios_permitidos is not None and (r.id, nombre_esp) not in sitios_permitidos:
                continue
            rad = quitar_H_de(molH, idx)
            if rad is None: continue
            especies.append((nombre_esp, 0, 2, xyz_desde_mol3d(rad), etiqueta))

        especies.append(("cation", 1, 2, coords, "-"))   # para IP
        especies.append(("anion", -1, 1, coords, "-"))   # para PA

        for nombre, carga, mult, xyz, etiqueta in especies:
            sd = d / nombre; sd.mkdir()
            (sd / "mol.xyz").write_text(f"{xyz.count(chr(10))}\n{r.id} {nombre}\n{xyz}")
            (sd / "carga_uhf.txt").write_text(f"{carga} {mult-1}\n")
            if args.nivel == "orca":
                extra = "UKS" if mult > 1 else ""
                (sd / "orca.inp").write_text(ORCA_TPL.format(
                    metodo=metodo, extra=extra, tarea=tarea,
                    nproc=args.nproc, maxcore=args.maxcore, solvente=args.solvente,
                    carga=carga, mult=mult, coords=xyz))
            registro.append(dict(id=r.id, clase=r.clase, especie=nombre, sitio=etiqueta,
                                 carga=carga, mult=mult, ruta=str(sd)))
            n_jobs += 1

    # --- atomo de H al mismo nivel de teoria: indispensable para una BDE rigurosa ---
    dH = out / "_atomo_H"; dH.mkdir()
    (dH / "mol.xyz").write_text("1\natomo H\nH    0.00000000    0.00000000    0.00000000\n")
    (dH / "carga_uhf.txt").write_text("0 1\n")
    if args.nivel == "orca":
        (dH / "orca.inp").write_text(ORCA_TPL.format(
            metodo=metodo, extra="UKS", tarea="SP",
            nproc=args.nproc, maxcore=args.maxcore, solvente=args.solvente,
            carga=0, mult=2, coords="H    0.00000000    0.00000000    0.00000000\n"))
    registro.append(dict(id="_atomo_H", clase="referencia_interna", especie="neutro",
                         sitio="-", carga=0, mult=2, ruta=str(dH)))
    n_jobs += 1

    pd.DataFrame(registro).to_csv(out / "indice_jobs.csv", index=False)

    # --- scripts de ejecucion ---


    print(f"Moleculas:            {len(df)}")
    print(f"Especies a calcular:  {n_jobs}")
    print(f"Nivel:                {args.nivel}" + (f" ({metodo})" if args.nivel=="orca" else ""))
    print(f"Indice:               {out}/indice_jobs.csv")
    motor = "xtb" if args.nivel == "xtb" else "orca"
    print(f"\nPara lanzarlos:\n    python correr_calculos.py --motor {motor} "
          f"--solvente {args.solvente}")
    res = pd.DataFrame(registro)
    print("\nEspecies por clase:")
    print(res.groupby('clase').size().to_string())
    print("\nSitios de abstraccion encontrados:")
    print(res[res.sitio != '-'].groupby(['clase','sitio']).size().to_string())

if __name__ == "__main__":
    main()
