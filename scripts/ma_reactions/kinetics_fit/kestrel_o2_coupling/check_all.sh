#!/bin/bash
# check_all.sh: set up and run the six one-update cases, one after another.
#   sat_F, sat_Ftrue, sat_H: the tank saturated (first update of the runs)
#   low_F, low_Ffalse, low_H: the tank short of oxygen (100 s of rx_meml_setF)
# A case that exists already is run as it is.
set -uo pipefail
HERE=/scratch/nwimer/agent/accelerate/o2-coupling
for spec in "sat F" "sat Ftrue" "sat H" "low F" "low Ffalse" "low H"; do
    set -- $spec
    name=$1_$2
    [ -e "$HERE/cases/$name" ] || bash "$HERE/setup_case.sh" "$name" "$1" "$2" || exit 2
    if [ -e "$HERE/cases/$name/log.solver" ]; then
        echo "=== $name: log.solver exists, not run again"
        continue
    fi
    bash "$HERE/run_case.sh" "$name" || echo "$name FAILED"
done
