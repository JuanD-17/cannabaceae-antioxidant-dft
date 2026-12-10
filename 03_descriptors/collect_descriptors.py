"""
collect_descriptors.py - Reads the ORCA energies and computes BDE, IP, PDE, PA and ETE (kcal/mol).

Command used for the manuscript (run from data/orca_jobs/, see ../run_analysis.sh):
    python ../../03_descriptors/collect_descriptors.py --motor orca \
        --jobs dft_jobs dft_jobs_etanol130 dft_jobs_recalc dft_jobs_recalc2 dft_jobs_ch dft_jobs_cbda \
        --sustituir dft_jobs_recalc dft_jobs_recalc2 --conservar dft_jobs_ch dft_jobs_cbda \
        --metabolitos ../input/metabolitos.csv --out <output folder>

The values are r2SCAN-3c electronic energies with SMD (ethanol) solvation, without zero-point or thermal
corrections of the molecules; the only thermal terms are the 5/2 RT of the proton and of the electron.
  BDE = E(A.) + E(H.) - E(AH)                        HAT
  IP  = E(AH.+) - E(AH) + H(e-)                      first step of SET-PT
  PDE = E(A.) - E(AH.+) + H(H+)                      second step of SET-PT
  PA  = E(A-) - E(AH) + H(H+)                        first step of SPLET
  ETE = E(A.) - E(A-) + H(e-)                        second step of SPLET
with H(H+) = 5/2 RT + solvation enthalpy of the proton and H(e-) = 5/2 RT + solvation enthalpy of the electron.
(The thermal-correction option --termico and the --entalpia option were not used; they are kept as sensitivity
analyses only.) The messages printed by this script are in Spanish, as in the original working folder.
"""
import argparse, re
from pathlib import Path
import numpy as np
import pandas as pd

HARTREE_KCAL = 627.5094740631

# Solvation enthalpies (kcal/mol) used for the proton and the electron: fixed conventions, not results of the
# calculation. H+ = -250.5 kcal/mol (-1048 kJ/mol; Rottmannova et al. 2013, doi:10.2478/acs-2013-0011) and
# e- = -21.7 kcal/mol (-91 kJ/mol; Skorna et al. 2014, doi:10.2478/acs-2014-0006), both B3LYP/aug-cc-pVQZ IEF-PCM for
# ethanol. They shift IP, PDE, PA and ETE by a constant common to all molecules. The BDE uses no solvation term for
# the H atom: E(H.) is the r2SCAN-3c/SMD(ethanol) energy of the H atom, which already includes the solvent (a
# separate H. solvation term, -0.5 kcal/mol in an earlier version of this workflow, would count it twice).
# The values used are written to constantes_usadas.json next to the results.
DH_SOLV = {"H+": -250.5, "e-": -21.7, "H.": 0.0}

# 5/2 RT a 298.15 K, en kcal/mol: entalpia traslacional del gas ideal
RT52 = 1.4809

def ruta(r):
    """Las rutas del indice pueden venir con \\ (Windows): se normalizan."""
    return Path(str(r).replace("\\", "/"))

def energia_xtb(d: Path):
    f = d / "xtb.out"
    if not f.exists(): return None
    txt = f.read_text(errors="ignore")
    m = re.findall(r"TOTAL ENTHALPY\s+(-?\d+\.\d+)", txt)
    if m: return float(m[-1])
    m = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)", txt)
    return float(m[-1]) if m else None

def energia_orca(d: Path):
    f = d / "orca.out"
    if not f.exists(): return None
    txt = f.read_text(errors="ignore")
    m = re.findall(r"Total Enthalpy\s+\.+\s+(-?\d+\.\d+)", txt)
    if m: return float(m[-1])
    m = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", txt)
    return float(m[-1]) if m else None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", nargs="+", default=["dft_jobs"],
                    help="una o varias carpetas con indice_jobs.csv (se concatenan)")
    ap.add_argument("--motor", choices=["xtb", "orca"], default="xtb")
    ap.add_argument("--out", default="resultados_dft")
    ap.add_argument("--metabolitos", default="metabolitos.csv",
                    help="para comparar el set de validacion con la literatura")
    ap.add_argument("--dh-proton", type=float, default=DH_SOLV["H+"])
    ap.add_argument("--dh-electron", type=float, default=DH_SOLV["e-"])
    ap.add_argument("--dh-H", type=float, default=DH_SOLV["H."])
    ap.add_argument("--sin-solv-H", action="store_true",
                    help="no sumar la solvatacion convencional del H. (ya esta en la energia SMD)")
    ap.add_argument("--entalpia", action="store_true",
                    help="las salidas de ORCA son OPT FREQ (traen 'Total Enthalpy'): al atomo de H, que es un SP, se le suma 5/2 RT")
    ap.add_argument("--conservar", nargs="+", default=[], metavar="CARPETA",
                    help="carpetas de --jobs que --sustituir NO debe descartar aunque contengan ids reemplazados "
                         "(p. ej. radicales C-H nuevos de las moleculas corregidas, calculados sobre la estructura nueva)")
    ap.add_argument("--termico", default=None, metavar="CSV",
                    help="SOLO ANALISIS DE SENSIBILIDAD, no se reporta (sobrecorrige el sesgo, ver el encabezado). "
                         "Correcciones termicas (kcal/mol) por especie: columnas id,especie,dH_term. "
                         "Si se da, las energias pasan de electronicas a entalpias a 298 K")
    ap.add_argument("--sustituir", nargs="+", default=None, metavar="CARPETA",
                    help="una o varias de las carpetas de --jobs: los compuestos que contienen REEMPLAZAN por completo a los "
                         "del mismo id en las demas carpetas (para recalcular moleculas con la estructura corregida; "
                         "sin esto las especies viejas con otro indice de atomo se mezclarian con las nuevas)")
    args = ap.parse_args()
    dh = {"H+": args.dh_proton, "e-": args.dh_electron, "H.": 0.0 if args.sin_solv_H else args.dh_H}
    H_PROTON = RT52 + dh["H+"]
    H_ELECTRON = RT52 + dh["e-"]

    out = Path(args.out); out.mkdir(exist_ok=True)
    partes = []
    for j in args.jobs:
        t = pd.read_csv(Path(j) / "indice_jobs.csv")
        t["_carpeta"] = str(Path(j))
        partes.append(t)
    idx = pd.concat(partes, ignore_index=True)
    if args.sustituir:
        nuevas = {str(Path(s)) for s in args.sustituir}
        faltan_c = nuevas - set(idx._carpeta)
        if faltan_c:
            raise SystemExit(f"--sustituir {sorted(faltan_c)}: no estan entre las carpetas de --jobs {args.jobs}")
        ids_nuevos = set(idx.loc[idx._carpeta.isin(nuevas), "id"]) - {"_atomo_H"}
        conservar = {str(Path(s)) for s in args.conservar}
        quitar = idx.id.isin(ids_nuevos) & ~idx._carpeta.isin(nuevas | conservar)
        print(f"--sustituir {sorted(nuevas)}: {len(ids_nuevos)} compuestos reemplazados ({', '.join(sorted(ids_nuevos))}); "
              f"se descartan {int(quitar.sum())} especies de las otras carpetas")
        idx = idx[~quitar]
    idx = idx.drop(columns="_carpeta")
    idx = idx.drop_duplicates(subset=["id", "especie"], keep="last").reset_index(drop=True)
    leer = energia_xtb if args.motor == "xtb" else energia_orca

    idx["E"] = [leer(ruta(r)) for r in idx.ruta]
    nivel = "energia electronica (+ solvatacion SMD)"
    if args.termico:
        t = pd.read_csv(args.termico)[["id", "especie", "dH_term"]]
        idx = idx.merge(t, on=["id", "especie"], how="left")
        # sin correccion termica la especie no es comparable: se descarta, no se mezcla
        sin_term = idx[(idx.id != "_atomo_H") & idx.dH_term.isna() & idx.E.notna()]
        if len(sin_term):
            print(f"AVISO: {len(sin_term)} especies sin correccion termica; se omiten:")
            print(sin_term[["id", "especie"]].to_string(index=False))
        es_H = idx.id == "_atomo_H"
        idx.loc[es_H, "dH_term"] = RT52          # H atomico: solo traslacion, 5/2 RT
        idx["E"] = idx.E + idx.dH_term / HARTREE_KCAL   # sin correccion -> NaN
        nivel = "entalpia a 298 K (E SMD + correccion termica xTB RRHO)"
    if args.entalpia and not args.termico:
        es_H = idx.id == "_atomo_H"
        f_H = ruta(idx.loc[es_H, "ruta"].iloc[0]) / "orca.out"
        if "Total Enthalpy" not in f_H.read_text(errors="ignore"):
            idx.loc[es_H, "E"] = idx.loc[es_H, "E"] + RT52 / HARTREE_KCAL
        nivel = "entalpia a 298 K (ORCA OPT FREQ, r2SCAN-3c, SMD etanol)"
    print(f"Nivel de los valores: {nivel}")
    faltan = idx.E.isna().sum()
    print(f"Especies leidas: {idx.E.notna().sum()} de {len(idx)}   (sin energia: {faltan})")
    if faltan:
        print("\nNo convergieron o no se corrieron:")
        print(idx[idx.E.isna()][["id","especie"]].to_string(index=False))

    EH = idx.loc[idx.id == "_atomo_H", "E"]
    if EH.empty or pd.isna(EH.iloc[0]):
        print("\nFALTA el atomo de H (_atomo_H). Sin el no hay BDE. Corre ese trabajo.")
        return
    E_H = EH.iloc[0]
    print(f"Atomo de H: {E_H:.6f} Eh")

    idx = idx[idx.id != "_atomo_H"]
    filas = []
    for mid, g in idx.groupby("id"):
        clase = g.clase.iloc[0]

        def E(esp):
            x = g.loc[g.especie == esp, "E"]
            return x.iloc[0] if len(x) and pd.notna(x.iloc[0]) else np.nan

        En, Ec = E("neutro"), E("cation")
        if pd.isna(En):
            continue

        # IP es una propiedad de la molecula, no del sitio
        ip = (Ec - En) * HARTREE_KCAL + H_ELECTRON if pd.notna(Ec) else np.nan

        rads = g[g.especie.str.startswith("rad_", na=False) & g.E.notna()]
        for _, r in rads.iterrows():
            Er = r.E
            Ea = E(r.especie.replace("rad_", "anion_", 1))   # anion del mismo sitio

            bde = (Er + E_H - En) * HARTREE_KCAL + dh["H."]
            pde = ((Er - Ec) * HARTREE_KCAL + H_PROTON) if pd.notna(Ec) else np.nan
            pa = ((Ea - En) * HARTREE_KCAL + H_PROTON) if pd.notna(Ea) else np.nan
            ete = ((Er - Ea) * HARTREE_KCAL + H_ELECTRON) if pd.notna(Ea) else np.nan

            filas.append(dict(id=mid, clase=clase, sitio=r.sitio, especie=r.especie,
                              BDE=bde, IP=ip, PDE=pde, PA=pa, ETE=ete))

    if not filas:
        print("No hay radicales con energia. Revisa que los trabajos corrieran."); return

    df = pd.DataFrame(filas)
    df.to_csv(out / "descriptores_por_sitio.csv", index=False)
    import json
    (out / "constantes_usadas.json").write_text(json.dumps(
        {"nivel_de_los_valores": nivel, "dh_solvatacion_kcal_mol": dh, "RT52_kcal_mol": RT52,
         "correccion_termica": args.termico, "carpetas_jobs": args.jobs, "sustituir": args.sustituir,
         "nota": "H+ y e-: valores de convencion para etanol (Rottmannova 2013; Skorna 2014); la BDE no incluye termino de solvatacion del H."},
        indent=2, ensure_ascii=False), encoding="utf-8")

    # The weakest site governs the reactivity of the molecule. The whole row of the site with the lowest BDE is taken
    # (PA and ETE are empty if that site has no anion), so that PA and ETE never come from another site. The analyses
    # by mechanism (analyze_mechanisms.py) read descriptores_por_sitio.csv and are not affected.
    best = (df.sort_values("BDE").groupby("id", sort=False).head(1).reset_index(drop=True)
              .rename(columns={"BDE": "BDE_min", "sitio": "sitio_mas_debil"}))
    ref = best.loc[best.id == "Trolox", "BDE_min"]
    if len(ref):
        best["BDE_rel_Trolox"] = best.BDE_min - ref.iloc[0]
    best = best.sort_values("BDE_min")
    best.to_csv(out / "descriptores_por_molecula.csv", index=False)

    print("\n" + "=" * 78)
    print("BDE del sitio mas debil por molecula (kcal/mol)")
    print("=" * 78)
    cols = [c for c in ["id","clase","sitio_mas_debil","BDE_min","BDE_rel_Trolox",
                        "IP","PDE","PA","ETE"] if c in best]
    print(best[cols].to_string(index=False, float_format=lambda x: f"{x:8.2f}"))

    # --- control de calidad contra la literatura ---
    try:
        lit = pd.read_csv(args.metabolitos)[["id", "bde_lit"]].dropna()
        val = best.merge(lit, on="id")
        if len(val) >= 3:
            val = val.dropna(subset=["BDE_min"])
            err = val.BDE_min - val.bde_lit
            r = np.corrcoef(val.BDE_min, val.bde_lit)[0, 1]
            print("\n" + "=" * 78)
            print("CONTROL DE CALIDAD: set de validacion contra BDE experimental")
            print("=" * 78)
            print(val[["id", "BDE_min", "bde_lit"]].assign(error=err)
                    .to_string(index=False, float_format=lambda x: f"{x:8.2f}"))
            print(f"\n  sesgo medio      {err.mean():+7.2f} kcal/mol")
            print(f"  error absoluto   {err.abs().mean():7.2f} kcal/mol")
            print(f"  correlacion r    {r:7.3f}")
            if err.abs().mean() > 8 or r < 0.7:
                print("\n  ATENCION: el protocolo NO reproduce la literatura.")
                print("  No uses estos valores. Revisa el nivel de teoria antes de seguir.")
            else:
                print("\n  El protocolo reproduce la literatura: los valores son utilizables.")
                print("  Cita estas cifras en metodos como validacion del protocolo.")
            val.to_csv(out / "control_validacion.csv", index=False)
    except Exception as e:
        print(f"\n(sin control de validacion: {e})")

    print("\n" + "=" * 78)
    print("Resumen por clase: es la tabla que sostiene el argumento del articulo")
    print("=" * 78)
    print(best.groupby("clase")["BDE_min"].describe()[["count","mean","std","min","max"]]
            .to_string(float_format=lambda x: f"{x:8.2f}"))

    # figura
    try:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(13, 5.5))
        orden = ["terpeno", "cannabinoide", "referencia"]
        datos = [best.loc[best.clase == c, "BDE_min"].dropna() for c in orden]
        etiquetas = [c for c, d in zip(orden, datos) if len(d)]
        try:
            ax[0].boxplot([d for d in datos if len(d)], tick_labels=etiquetas)
        except TypeError:                      # matplotlib < 3.9
            ax[0].boxplot([d for d in datos if len(d)], labels=etiquetas)
        for i, d in enumerate([d for d in datos if len(d)]):
            ax[0].scatter(np.random.normal(i + 1, .05, len(d)), d, s=22, alpha=.7, zorder=3)
        ax[0].set_ylabel("BDE del O–H / C–H mas debil (kcal/mol)")
        ax[0].set_title("Capacidad de donar hidrogeno por clase")
        b = best.dropna(subset=["BDE_min"]).sort_values("BDE_min")
        col = {"terpeno": "#C44E52", "cannabinoide": "#4C72B0", "referencia": "#55A868"}
        ax[1].barh(b.id, b.BDE_min, color=[col.get(c, "gray") for c in b.clase])
        ax[1].set_xlabel("BDE (kcal/mol)"); ax[1].invert_yaxis()
        ax[1].tick_params(labelsize=7); ax[1].set_title("Menor BDE = mejor donador de H")
        plt.tight_layout(); plt.savefig(out / "bde_por_clase.png", dpi=150); plt.close()
        print(f"\nFigura: {out}/bde_por_clase.png")
    except Exception as e:
        print(f"(sin figura: {e})")

    print(f"Tablas:  {out}/descriptores_por_molecula.csv")
    print(f"         {out}/descriptores_por_sitio.csv")

if __name__ == "__main__":
    main()
