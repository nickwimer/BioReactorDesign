#!/bin/bash
# run_case.sh NAME [STEP_TIME=0.012]
#   Run o2-coupling/cases/NAME with the o2-coupling build of putidaFoam on
#   104 tasks for STEP_TIME seconds past its start time (some 25 steps; the
#   biology update comes on the second), then print what the solver read
#   and what the update did.
set -uo pipefail
source /scratch/nwimer/agent/accelerate/runs/env.sh
O2C=$ROOT/o2-coupling
NAME=${1:?name}; MORE=${2:-0.012}
export PATH=$O2C/bin:$PATH
[ "$(command -v putidaFoam)" = "$O2C/bin/putidaFoam" ] \
    || { echo "wrong solver: $(command -v putidaFoam)"; exit 2; }
cd "$O2C/cases/$NAME" || exit 2
T=$(ls processors104 | grep -E '^[0-9.]+$' | sort -g | head -1)
END=$(python3 -c "print($T + $MORE)")
foamDictionary system/controlDict -entry endTime -set "$END" > /dev/null
t0=$SECONDS
NPROCS=104 SRUN_ARGS="-c 1" ./Allrun; rc=$?
echo "=== $NAME: $T -> $END s, Allrun exit $rc after $((SECONDS - t0)) s"
grep -a -m1 '^Exec' log.solver
grep -a -E "FOAM FATAL|FOAM Warning|Floating point|srun: error|Killed" log.solver | sort | uniq -c | head -5
if [ $rc -ne 0 ] || grep -a -q "FOAM FATAL" log.solver; then
    grep -a -m1 -B2 -A14 "FOAM FATAL" log.solver | cut -c1-200
    tail -5 log.solver | cut -c1-200
fi
echo "--- what the solver read"
grep -a -m1 "Use ML for bio kinetics" log.solver
grep -a -m1 -A12 "MM parameters are" log.solver | tr '\n' ' '; echo
echo "--- bio update: X, O2, G, M (kg/m3, mol/m3) and the mean of the OUR before and after"
grep -a -m1 "Avg quantities after reaction" log.solver
echo "--- timehist.dat (reaction time, O2, X, G, M before the update, then pH)"
head -c 400 timehist.dat; echo
echo "--- liquidBio monitor: header, first row, second row (after the update), last row"
f=$(ls postProcessing/liquidBio/*/volFieldValue.dat 2>/dev/null | head -1)
if [ -n "$f" ]; then
    grep '^#' "$f" | tail -1 | cut -c1-500
    grep -v '^#' "$f" | sed -n '1p;2p;$p' | cut -c1-500
fi
echo "--- steps: $(grep -a -c '^Time = ' log.solver), last $(grep -a '^Time = ' log.solver | tail -1)"
exit $rc
