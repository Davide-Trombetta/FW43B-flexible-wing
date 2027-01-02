#!/bin/bash
#------------------------------------------------------------------------------
#  OpenFOAMJob_continue.sh -- continues a finished or stopped run of
#  OpenFOAMJob_simple.sh from its latest time (Allrun -continue), e.g. when
#  the convergence monitor stopped it while Cd or Cl were still drifting.
#
#  Variables (qsub -v):
#    ANGLE      flap angle, as for OpenFOAMJob_simple.sh           (required)
#    SPEED      44 or 86 m/s                                       (required)
#    KIND       rigid or deformed                          (default deformed)
#    A1, MESH   as for OpenFOAMJob_simple.sh              (default 0.35, M)
#    MINSTABLE  minStableIterations of constant/caseSettings for this run:
#               the stable part must be at least this long before the
#               monitor stops the run                  (default: unchanged)
#
#  The case keeps its decomposition: ask for the same number of cores as the
#  run being continued (-pe smp 16).
#
#     qsub -N C86_f0 -pe smp 16 -v ANGLE=0,SPEED=86,MINSTABLE=1500 OpenFOAMJob_continue.sh
#------------------------------------------------------------------------------
#$ -S /bin/bash
#$ -N FW43B_CONTINUE
#$ -q all.q
#$ -pe smp 16
#$ -l h_rt=24:00:00
#$ -cwd
#$ -j y

source /etc/profile
module use /software/spack/spack/share/spack/modules/linux-rocky8-sandybridge/
module load openfoam/2306-gcc-13.2.0-tnytlfv
set -eo pipefail

ANGLE="${ANGLE:?Specificare ANGLE}"
SPEED="${SPEED:?Specificare SPEED}"
KIND="${KIND:-deformed}"
A1="${A1:-0.35}"
MESH="${MESH:-M}"
case "$KIND" in rigid|deformed) ;; *) echo "KIND non valido: $KIND"; exit 1 ;; esac

BASE="/global-scratch/$(id -un)"
REPO="$BASE/FW43B-flexible-wing"
URANS="$REPO/cfd/rearWingURANS"
CASE_DIR="$BASE/results/simple_a1${A1}_${MESH}/U${SPEED}/flap${ANGLE}/$KIND"
[ -d "$CASE_DIR/processor0" ] || { echo "Caso decomposto non trovato: $CASE_DIR"; exit 1; }
cd "$CASE_DIR"

NPROC=$(ls -d processor* | wc -l)
LAST=$(ls -d processor0/[0-9]* | sed 's|.*/||' | sort -g | tail -1)
echo "Nodo: $(hostname)   Core assegnati: $NSLOTS   Processori del caso: $NPROC   Ultimo tempo: $LAST"
[ "$NSLOTS" = "$NPROC" ] || { echo "Core assegnati ($NSLOTS) diversi dai processori del caso ($NPROC): usare -pe smp $NPROC"; exit 1; }
[ -n "$LAST" ] && [ "$LAST" != 0 ] || { echo "Nessuna soluzione da continuare in $CASE_DIR"; exit 1; }

if [ -n "${MINSTABLE:-}" ]; then
    echo "$MINSTABLE" | grep -qE '^[0-9]+$' || { echo "MINSTABLE non valido: $MINSTABLE"; exit 1; }
    F=constant/caseSettings
    if grep -qE '^[[:space:]]*minStableIterations[[:space:]]' "$F"; then
        sed -i "s|^\([[:space:]]*minStableIterations[[:space:]]\{1,\}\)[^;]*;|\1$MINSTABLE;|" "$F"
    else
        echo "minStableIterations $MINSTABLE;" >> "$F"
    fi
    echo "minStableIterations: $(foamDictionary -entry minStableIterations -value "$F")"
fi

./Allrun -continue
echo "Simulazione continuata: $CASE_DIR"

bash "$URANS/pack_rigid.sh" -mesh "$CASE_DIR"
cp "$SGE_STDOUT_PATH" "$(dirname "$CASE_DIR")/" 2>/dev/null || true
