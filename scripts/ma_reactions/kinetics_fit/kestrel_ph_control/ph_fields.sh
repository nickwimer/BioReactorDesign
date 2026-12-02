#!/bin/bash
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/nwimer/agent/accelerate/runs/%x-%j.out
# ph_fields.sh NAME [TIMES]   pH field check of a live pH control run in
# runs/NAME: reconstruct alpha.liquid, pH, NH3.liquid, NH4.liquid and Hcell at
# TIMES, write cell centres and volumes at the last of TIMES, then run
# ph_field_check.py. Output: runs/NAME/ph_fields.txt, ph_fields_<t>.npz and
# ph_mesh.npz. Same steps as runs/rx_fields.sh does for O2.
set -uo pipefail
source /scratch/nwimer/agent/accelerate/runs/env.sh
NAME=${1:?name}
TIMES=${2:-61,62,63,64,65,70,75,80,85,90,95,100}
LAST=${TIMES##*,}
cd "$ROOT/runs/$NAME" || exit 2
reconstructPar -fileHandler collated -time "$TIMES" \
    -fields '(alpha.liquid pH NH3.liquid NH4.liquid Hcell)' > log.reconstructPar.ph 2>&1 \
    || { tail -8 log.reconstructPar.ph; exit 2; }
( postProcess -func writeCellCentres -time "$LAST" > log.writeCellCentres 2>&1 \
    && postProcess -func writeCellVolumes -time "$LAST" > log.writeCellVolumes 2>&1 ) \
    || { tail -8 log.writeCellCentres log.writeCellVolumes; exit 2; }
ls "$LAST"
python3 "$ROOT/ph-control/ph_field_check.py" "$NAME" "$TIMES" ${3:+"$3"} > ph_fields.txt || { tail -5 ph_fields.txt; exit 3; }
cat ph_fields.txt
du -sh . | sed 's/^/case size: /'
