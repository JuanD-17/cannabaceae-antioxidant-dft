#!/bin/bash
# Lanza los trabajos de ORCA de una carpeta de trabajos, con OpenMPI 4.1.8 (instalado en ~/openmpi-4.1.8-fortran, compilado CON Fortran).
# Reanuda solo: lo que ya tiene orca.out se salta. Si se interrumpe, vuelve a lanzarlo.
#
#   cd ~/orca_recalc
#   ./correr_orca.sh dft_jobs_calibracion     # 1) PRIMERO: 11 trabajos para medir la diferencia de plataforma
#   ./correr_orca.sh dft_jobs_recalc          # 2) luego: las 4 moleculas corregidas (34 trabajos)
#
# Si ORCA esta en otra carpeta:  ORCA_DIR=/ruta/a/orca ./correr_orca.sh dft_jobs_recalc
JOBS="${1:-dft_jobs_recalc}"
ORCA_DIR="${ORCA_DIR:-$HOME/Downloads/orca_6_1_1_macosx_arm64_openmpi411}"
OMPI="$HOME/openmpi-4.1.8-fortran"

[ -x "$ORCA_DIR/orca" ] || { echo "No se encuentra $ORCA_DIR/orca"; exit 1; }
[ -x "$OMPI/bin/mpirun" ] || { echo "No se encuentra $OMPI/bin/mpirun"; exit 1; }

export PATH="$OMPI/bin:$ORCA_DIR:$PATH"
export DYLD_LIBRARY_PATH="$OMPI/lib:$ORCA_DIR${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
export TMPDIR=/tmp        # Open MPI en macOS falla con rutas temporales largas

cd "$(dirname "$0")"
[ -d "$JOBS" ] || { echo "No existe la carpeta $JOBS"; exit 1; }

# macOS no deja que ORCA encuentre libmpi.40.dylib por variables de entorno (se pierden al pasar por /bin/sh) ni por ~/lib.
# La unica ruta que dyld prueba y controlamos es la carpeta de cada trabajo: se enlaza la biblioteca alli.
n=0
for d in $(find "$JOBS" -name orca.inp -exec dirname {} \;); do
  ln -sf "$OMPI/lib/libmpi.40.dylib" "$d/libmpi.40.dylib"; n=$((n+1))
done
echo "enlaces a libmpi.40.dylib creados: $n"
echo "ORCA:    $ORCA_DIR/orca"
echo "mpirun:  $(mpirun --version 2>&1 | head -1)"
echo "jobs:    $JOBS"
echo
exec caffeinate -i /opt/miniconda3/envs/qsar-cannabaceae-v2/bin/python correr_calculos.py \
     --jobs "$JOBS" --motor orca --orca-bin "$ORCA_DIR/orca"
