#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=104
#SBATCH --cpus-per-task=1
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/nwimer/agent/accelerate/runs/%x-%j.out
# run_batch.sh NAME END   run (or continue) runs/NAME to END on one node, as
# runs/run_case_batch.sh does, but with the ph-control build of putidaFoam
# (ph-control/bin). The case's Allrun takes the solver from BIRD_SOLVER.
set -uo pipefail
export BIRD_SOLVER=/scratch/nwimer/agent/accelerate/ph-control/bin/putidaFoam
[ -x "$BIRD_SOLVER" ] || { echo "no solver at $BIRD_SOLVER"; exit 2; }
"/scratch/nwimer/agent/accelerate/runs/stage1.sh" "${1:?name}" run "${2:?end time}" 104
