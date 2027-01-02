#!/bin/bash
#------------------------------------------------------------------------------
#  OpenFOAMJob_simple.sh -- Grid Engine job: STEADY CFD (simpleFoam) of one
#  case, rigid or deformed wing, k-omega SST with the a1 of the validation (A1),
#  on CALIMERO.
#
#  Same as OpenFOAMJob.sh (URANS), but:
#    - source case  cfd/rearWing          (steady, simpleFoam, stopped by
#                                          scripts/convergenceMonitor)
#    - results in   results/simple_a1<A1>_<MESH>/U<speed>/flap<angle>/rigid
#      (one tree per a1 and mesh, with the same structure as results/), or
#      .../deformed with DISP: the mesh of Allrun.pre is generated and then
#      deformed by Allrun.morph with the displacements of Ansys
#    - a1 set in constant/turbulenceProperties of the copy (the URANS file is
#      taken if the steady case has no kOmegaSSTCoeffs), checked before the run
#
#  Variables (qsub -v):
#    ANGLE  flap angle -12, -10, -8, -4, -2, 0, +2, +4          (required)
#    SPEED  44 or 86 m/s                          (required)
#    A1     k-omega SST a1                        (default 0.35, from the validation)
#    MESH   XS, S, M or L                         (default S)
#    DISP   wing_disp.csv of Ansys for this angle and speed: deformed wing
#           (absolute path, or relative to the repository)   (default: rigid)
#    FEM    shell mesh of the same Ansys model     (default
#           rw_shell_medium_apdl.inp in the folder of DISP)
#
#  Usage (from the folder of this script):
#     qsub -N S86_f0 -v ANGLE=0,SPEED=86 OpenFOAMJob_simple.sh
#     qsub -N S86_f0_M -pe smp 16 -v ANGLE=0,SPEED=86,A1=0.35,MESH=M OpenFOAMJob_simple.sh
#     qsub -N D86_f0_M -pe smp 16 -v ANGLE=0,SPEED=86,MESH=M,DISP=structure/flap_0deg/ansys/U86/wing_disp.csv OpenFOAMJob_simple.sh
#  The deformed run must use the same MESH and number of cores (-pe smp) as the
#  rigid one, so that the mesh before the deformation is the same.
#------------------------------------------------------------------------------
#$ -S /bin/bash
#$ -N FW43B_SIMPLE
#$ -q all.q
#$ -pe smp 8
#$ -l h_rt=24:00:00
#$ -cwd
#$ -j y

source /etc/profile
module use /software/spack/spack/share/spack/modules/linux-rocky8-sandybridge/
module load openfoam/2306-gcc-13.2.0-tnytlfv
set -eo pipefail

ANGLE="${ANGLE:?Specificare ANGLE}"
SPEED="${SPEED:?Specificare SPEED}"
case "$ANGLE" in -12|-10|-8|-4|-2|0|+2|+4|+8) ;; *) echo "Angolo non valido: $ANGLE"; exit 1 ;; esac
case "$SPEED" in 44|86) ;; *) echo "Velocita non valida: $SPEED"; exit 1 ;; esac
A1="${A1:-0.35}"
MESH="${MESH:-S}"
echo "$A1" | grep -qE '^[0-9]+([.][0-9]*)?$' || { echo "a1 non valido: $A1"; exit 1; }
case "$MESH" in XS|S|M|L) ;; *) echo "Mesh non valida: $MESH"; exit 1 ;; esac

BASE="/global-scratch/$(id -un)"
REPO="$BASE/FW43B-flexible-wing"
SOURCE="$REPO/cfd/rearWing"
URANS="$REPO/cfd/rearWingURANS"
export GEOMETRY_DIR="$REPO/geometry"
KIND=rigid
if [ -n "${DISP:-}" ]; then
    KIND=deformed
    case "$DISP" in /*) ;; *) DISP="$REPO/$DISP" ;; esac
    FEM="${FEM:-$(dirname "$DISP")/rw_shell_medium_apdl.inp}"
    case "$FEM" in /*) ;; *) FEM="$REPO/$FEM" ;; esac
    [ -f "$DISP" ] || { echo "File degli spostamenti non trovato: $DISP"; exit 1; }
    [ -f "$FEM" ] || { echo "Mesh FEM non trovata: $FEM"; exit 1; }
fi
CASE_DIR="$BASE/results/simple_a1${A1}_${MESH}/U${SPEED}/flap${ANGLE}/$KIND"

[ -d "$SOURCE" ] || { echo "Caso sorgente non trovato: $SOURCE"; exit 1; }
[ -f "$GEOMETRY_DIR/FW43B_rearWing_flap_${ANGLE}deg.stl" ] || { echo "Geometria STL non trovata"; exit 1; }
if ls -d "$SOURCE"/processor* "$SOURCE"/constant/polyMesh "$SOURCE"/tools/stlInfo/build > /dev/null 2>&1; then
    echo "Il caso sorgente non e' pulito (mesh o build presenti): $SOURCE"; exit 1
fi

mkdir -p "$(dirname "$CASE_DIR")"
mkdir "$CASE_DIR" || { echo "La cartella del caso esiste gia: $CASE_DIR"; exit 1; }
cp -a "$SOURCE/." "$CASE_DIR/"
cd "$CASE_DIR"

# --- a1 of this run (k-omega SST)
TP=constant/turbulenceProperties
if ! foamDictionary "$TP" -entry RAS/kOmegaSSTCoeffs -keywords > /dev/null 2>&1; then
    echo "kOmegaSSTCoeffs non presente in $TP del caso stazionario: copio quello del caso URANS"
    cp "$URANS/$TP" "$TP"
fi
foamDictionary "$TP" -entry RAS/kOmegaSSTCoeffs/a1 -set "$A1" > /dev/null 2>&1 ||
    foamDictionary "$TP" -entry RAS/kOmegaSSTCoeffs/a1 -add "$A1" > /dev/null
A1CHECK=$(foamDictionary "$TP" -entry RAS/kOmegaSSTCoeffs/a1 -value 2>/dev/null || true)
echo "a1 = ${A1CHECK:-(non trovato)}"
awk -v a="$A1" -v b="$A1CHECK" 'BEGIN { exit !(b != "" && a + 0 == b + 0) }' ||
    { echo "a1 non impostato correttamente in $TP"; exit 1; }

echo "Nodo: $(hostname)   Core assegnati: $NSLOTS   Angolo: $ANGLE   Velocita: $SPEED m/s   a1: $A1   Mesh: $MESH   Ala: $KIND"
echo "Solutore: $(foamDictionary system/controlDict -entry application -value)"

if [ "$KIND" = deformed ]; then
    echo "Spostamenti: $DISP"
    echo "Mesh FEM:    $FEM"
    ./Allrun.morph -angle "$ANGLE" -mesh "$MESH" -cores "$NSLOTS" -disp "$DISP" -fem "$FEM" ${MAXSKEW:+-maxSkew $MAXSKEW}
else
    ./Allrun.pre -angle "$ANGLE" -mesh "$MESH" -cores "$NSLOTS"
fi
# INIT=rigid: initial field from the rigid run of the same angle, speed, a1 and
# mesh (Allrun -init), instead of potentialFoam: the deformed wing starts from
# the flow state of the rigid one
INIT_CASE=""
if [ "${INIT:-}" = rigid ]; then
    INIT_CASE="$BASE/results/simple_a1${A1}_${MESH}/U${SPEED}/flap${ANGLE}/rigid"
    [ -d "$INIT_CASE/processor0" ] || { echo "INIT=rigid: no decomposed rigid run in $INIT_CASE"; exit 1; }
    echo "Campo iniziale dalla run rigida: $INIT_CASE"
fi
./Allrun -speed "$SPEED" ${INIT_CASE:+-init "$INIT_CASE"}
echo "Simulazione completata: $CASE_DIR"

bash "$URANS/pack_rigid.sh" -mesh "$CASE_DIR"
cp "$SGE_STDOUT_PATH" "$(dirname "$CASE_DIR")/" 2>/dev/null || true
