#!/bin/bash
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/scratch/nwimer/agent/accelerate/runs/%x-%j.out
# collect.sh NAME   pull the pH control history out of runs/NAME/log.solver
# (too large to read whole) into runs/NAME/ph_control.txt:
#   the start-up line, the pH-holding dose of each bio update, and one row
#   per pH update: time, pH at the probe, base flow (m3/s), share of
#   base_flowrate (%), flow that balances the acid (m3/s), base added (mol).
set -uo pipefail
C=/scratch/nwimer/agent/accelerate/runs/${1:?name}
cd "$C" || exit 2
out=ph_control.txt
{
    grep -a -m1 "Live pH control: set point" log.solver
    grep -a "pH-holding base dose" log.solver
    echo "# time pH_probe base_flow_m3s share_pct balance_flow_m3s base_added_mol"
    awk '/^Time = /{t=$3}
         /Live pH control: pH at the probe/{
             gsub(",", "", $0)
             for (i = 1; i <= NF; i++) {
                 if ($i == "probe") p = $(i+1)
                 if ($i == "flow" && $(i-1) == "base") f = $(i+1)
                 if ($i ~ /^\(/) s = substr($i, 2)
                 if ($i == "acid") b = $(i+1)
                 if ($i == "far") m = $(i+1)
             }
             print t, p, f, s, b, m
         }' log.solver
} > "$out"
echo "$out: $(wc -l < "$out") lines"
head -4 "$out" | cut -c1-300
tail -3 "$out"
echo "--- log: last time $(grep -a '^Time = ' log.solver | tail -1), $(grep -a -c 'FOAM FATAL' log.solver) fatal, $(grep -a -c 'bounding' log.solver) bounding"
echo "--- written times: $(ls processors104 | tr '\n' ' ' | cut -c1-300)"
