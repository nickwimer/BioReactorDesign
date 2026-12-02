#!/bin/bash
# build.sh: build putidaFoam with the pH-holding base dose and the live pH
# control into ph-control/bin. The source is a copy of capn-check/src (the
# workspace checkout plus the cap_n change) with port_ph.py applied. It
# links the run libraries in build/two-phase-reset/lib and rebuilds none of
# them. The workspace checkout, build/two-phase-reset/bin and capn-check are
# only read.
set -uo pipefail
source /scratch/nwimer/agent/accelerate/runs/env.sh
PHC=$ROOT/ph-control
CAP=$ROOT/capn-check
SRC=$PHC/src/birdmultiphaseEulerFoam
BASE=$CAP/src/birdmultiphaseEulerFoam/putidaFoam
ORIG=$REPO/OFsolvers/birdmultiphaseEulerFoam
SIBLINGS="include phaseSystems interfacialModels interfacialCompositionModels"
N=${SLURM_CPUS_PER_TASK:-${SLURM_CPUS_ON_NODE:-8}}
mkdir -p "$PHC/bin" "$SRC" || exit 2
before=$(sha256sum "$BUILD/bin/putidaFoam" "$CAP/bin/putidaFoam" | cut -c1-16 | tr '\n' ' ')

if [ ! -d "$SRC/putidaFoam" ]; then
    mkdir "$SRC/putidaFoam" || exit 2
    # the source files only: no build products
    for f in "$BASE"/*; do
        case $(basename "$f") in
            lnInclude) ;;
            Make) mkdir "$SRC/putidaFoam/Make" \
                  && cp "$f/files" "$f/options" "$SRC/putidaFoam/Make/" || exit 2 ;;
            *) cp -rP "$f" "$SRC/putidaFoam/" || exit 2 ;;
        esac
    done
    # putidaFoam's Make/options reaches its sibling directories with ../
    # paths: point them at the workspace checkout, which is only read.
    for d in $SIBLINGS; do ln -s "$ORIG/$d" "$SRC/$d" || exit 2; done
    python3 "$PHC/port_ph.py" "$SRC/putidaFoam" || { echo "port failed"; rm -rf "$SRC/putidaFoam"; exit 2; }
fi
echo "source: capn-check/src ($(git -C "$REPO" log -1 --format='%h') + cap_n) + port_ph.py"
echo "--- change against capn-check/src, lines added and removed per file"
for f in "$SRC"/putidaFoam/*.[CH]; do
    b=$BASE/$(basename "$f")
    if [ ! -e "$b" ]; then echo "    $(basename "$f"): new, $(wc -l < "$f") lines"; continue; fi
    cmp -s "$f" "$b" && continue
    echo "    $(basename "$f"): +$(diff "$b" "$f" | grep -c '^>') -$(diff "$b" "$f" | grep -c '^<')"
done

export FOAM_USER_APPBIN=$PHC/bin
cd "$SRC" || exit 2
wclean putidaFoam > /dev/null 2>&1
log=$PHC/log.wmake; start=$SECONDS
echo "--- build with $N jobs, FOAM_USER_LIBBIN=$FOAM_USER_LIBBIN"
wmake -j "$N" putidaFoam > "$log" 2>&1; rc=$?
echo "wmake exit $rc after $((SECONDS-start)) s, $(grep -c -E ' error' "$log") error line(s), $(grep -ci 'warning' "$log") warning line(s)"
echo "compiler messages naming the change: $(grep -c -E 'pH_hold|pH_live|pHControl|hRate|baseFraction|pHOfTotals|ammoniaForPH|base_cells|pH_probe|base_point' "$log")"
grep -n -E 'pH_hold|pH_live|pHControl|hRate|baseFraction|pHOfTotals|ammoniaForPH|base_cells|pH_probe|base_point' "$log" | cut -c1-240 | head -12
if [ $rc -ne 0 ]; then
    echo "--- first errors"
    grep -n -m10 -A6 -E ' error' "$log" | cut -c1-240
    echo "--- end of the log"
    tail -12 "$log" | cut -c1-240
else
    ls -la "$PHC/bin/putidaFoam"
    ldd "$PHC/bin/putidaFoam" | grep -E 'bird|torch|c10|not found' | sed 's/^/    /'
    "$PHC/bin/putidaFoam" -help > "$PHC/log.help" 2>&1
    echo "-help exit $?: $(head -1 "$PHC/log.help")"
fi
after=$(sha256sum "$BUILD/bin/putidaFoam" "$CAP/bin/putidaFoam" | cut -c1-16 | tr '\n' ' ')
echo "--- the other solvers (workspace build, capn-check), sha256 before/after: $before/ $after"
exit $rc
