"""
correr_calculos.py — Lanza los calculos preparados por 03_prepare_dft.py

Funciona igual en cmd de Windows, PowerShell, WSL y Linux.

Uso:
    python correr_calculos.py --motor xtb  --solvente methanol
    python correr_calculos.py --motor orca --orca-bin "C:\\orca\\orca.exe"

Reanuda solo. Si se interrumpe, vuelve a lanzarlo y continua donde iba;
con --rehacer recalcula todo desde cero.
"""
import argparse
import subprocess
import sys
import time
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", default="dft_jobs", help="carpeta creada por 03_prepare_dft.py")
    ap.add_argument("--motor", choices=["xtb", "orca"], required=True)
    ap.add_argument("--solvente", default="methanol", help="solo para xtb")
    ap.add_argument("--orca-bin", default="orca", help="ruta al ejecutable de ORCA")
    ap.add_argument("--xtb-bin", default="xtb", help="ruta al ejecutable de xtb (6.7.1)")
    ap.add_argument("--rehacer", action="store_true", help="recalcular lo ya terminado")
    args = ap.parse_args()

    raiz = Path(args.jobs)
    if not raiz.exists():
        sys.exit(f"No existe la carpeta {raiz}. Corre antes 03_prepare_dft.py")

    tareas = sorted(p.parent for p in raiz.rglob("mol.xyz"))
    salida_nombre = "xtb.out" if args.motor == "xtb" else "orca.out"
    print(f"{len(tareas)} especies por calcular con {args.motor}\n")

    def terminado(salida):
        """MODIFICADO en la copia ~/orca_recalc (2026-11-18): en ORCA, un orca.out que existe pero NO termino
        con normalidad (p. ej. fallo de arranque de MPI) no cuenta como hecho, y se vuelve a calcular."""
        if not (salida.exists() and salida.stat().st_size > 0):
            return False
        if args.motor == "orca":
            return "ORCA TERMINATED NORMALLY" in salida.read_text(errors="ignore")
        return True

    hechas = fallidas = saltadas = 0
    t0 = time.time()

    for i, d in enumerate(tareas, 1):
        salida = d / salida_nombre
        if terminado(salida) and not args.rehacer:
            saltadas += 1
            continue

        if args.motor == "orca" and not (d / "orca.inp").exists():
            saltadas += 1            # esta especie no tiene entrada ORCA (no se selecciono): no se lanza
            continue
        carga, uhf = (d / "carga_uhf.txt").read_text().split()
        etiqueta = f"{d.parent.name}/{d.name}"
        print(f"[{i:>4}/{len(tareas)}] {etiqueta:<46}", end="", flush=True)

        if args.motor == "xtb":
            cmd = [args.xtb_bin, "mol.xyz", "--opt", "--chrg", carga, "--uhf", uhf,
                   "--alpb", args.solvente, "--namespace", "x"]
        else:
            cmd = [args.orca_bin, "orca.inp"]

        t = time.time()
        try:
            with open(salida, "w") as fh:
                r = subprocess.run(cmd, cwd=str(d), stdout=fh,
                                   stderr=subprocess.STDOUT)
            # ORCA puede salir con codigo 0 aunque el calculo haya fallado: se exige la terminacion normal
            ok = r.returncode == 0 and (args.motor != "orca" or terminado(salida))
        except FileNotFoundError:
            print(f"\n\nNo se encontro el ejecutable '{cmd[0]}'.")
            print("xtb:  conda install -c conda-forge xtb")
            print("orca: pasa la ruta completa con --orca-bin")
            sys.exit(1)
        except KeyboardInterrupt:
            print("\n\nInterrumpido. Vuelve a lanzarlo y continua donde iba.")
            sys.exit(130)

        print(f"  {'ok' if ok else 'FALLO':<6}{time.time() - t:7.1f} s")
        hechas += ok
        fallidas += (not ok)

    print(f"\nterminadas {hechas}   fallidas {fallidas}   ya estaban {saltadas}")
    print(f"tiempo total {(time.time() - t0) / 60:.1f} min")
    if fallidas:
        print("\nCada fallida deja su salida escrita: abrela para ver el motivo.")
        print("Volver a lanzar este script reintenta solo lo que falte.")


if __name__ == "__main__":
    main()
