#!/bin/bash
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/nwimer/agent/accelerate/runs/%x-%j.out
# check_batch.sh CASE [TIMES]   End-of-run check of the reacting case
# runs/CASE with runs/rx_fields.sh, as done for the set F and G runs:
# reconstruct alpha.liquid and O2.liquid at TIMES, write cell centres and
# volumes at the last of TIMES, then runs/rx_check.py (window means of the
# monitors, DO at the end in % of saturation, applied uptake, low-O2 share).
# Output: runs/rx_check_CASE.txt.
set -uo pipefail
bash /scratch/nwimer/agent/accelerate/runs/rx_fields.sh "${2:-65,70,75,80,85,90,95,100}" "${1:?case}"
