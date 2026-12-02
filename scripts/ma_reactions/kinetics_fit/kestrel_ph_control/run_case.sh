#!/bin/bash
# run_case.sh NAME [END=60.25]
#   Run ph-control/cases/NAME with the ph-control build of putidaFoam on 104
#   tasks to END (the bio update comes on the second step, pH updates every
#   0.1 s), then print what the pH changes did.
set -uo pipefail
source /scratch/nwimer/agent/accelerate/runs/env.sh
PHC=$ROOT/ph-control
NAME=${1:?name}; END=${2:-60.25}
export PATH=$PHC/bin:$PATH
[ "$(command -v putidaFoam)" = "$PHC/bin/putidaFoam" ] \
    || { echo "wrong solver: $(command -v putidaFoam)"; exit 2; }
cd "$PHC/cases/$NAME" || exit 2
foamDictionary system/controlDict -entry endTime -set "$END" > /dev/null
t0=$SECONDS
NPROCS=104 SRUN_ARGS="-c 1" ./Allrun; rc=$?
echo "$NAME: Allrun exit $rc after $((SECONDS - t0)) s"
grep -a -m1 '^Exec' log.solver
grep -a -E "FOAM FATAL|FOAM Warning|Floating point|srun: error|Killed" log.solver | sort | uniq -c | head -5
if [ $rc -ne 0 ] || grep -a -q "FOAM FATAL" log.solver; then
    grep -a -m1 -B2 -A14 "FOAM FATAL" log.solver | cut -c1-200
    tail -5 log.solver | cut -c1-200
fi
echo "--- start-up"
grep -a -m1 "Live pH control: set point" log.solver
echo "--- bio update"
grep -a -m1 "Avg quantities before and after mixing window" log.solver
grep -a -m1 "pH-holding base dose" log.solver
grep -a -m1 "Avg quantities after reaction" log.solver
echo "--- live pH control lines: $(grep -a -c 'Live pH control: pH at the probe' log.solver)"
grep -a "Live pH control: pH at the probe" log.solver | head -3
grep -a "Live pH control: pH at the probe" log.solver | tail -2
echo "--- timehist.dat (reaction time, O2, X, G, M before the update, then the liquid-mean pH of each pH update)"
cat timehist.dat; echo
echo "--- liquidBio monitor, first and last rows"
f=$(ls postProcessing/liquidBio/*/volFieldValue.dat 2>/dev/null | head -1)
if [ -n "$f" ]; then grep '^#' "$f" | tail -1 | cut -c1-400; grep -v '^#' "$f" | sed -n '1p;$p' | cut -c1-400; fi
echo "--- steps: $(grep -a -c '^Time = ' log.solver), last $(grep -a '^Time = ' log.solver | tail -1)"
echo "--- written times: $(ls processors104 | tr '\n' ' ')"
last=$(ls processors104 | grep -E '^[0-9.]+$' | sort -g | tail -1)
echo "--- fields at $last: $(ls processors104/$last | tr '\n' ' ' | cut -c1-400)"
exit $rc
