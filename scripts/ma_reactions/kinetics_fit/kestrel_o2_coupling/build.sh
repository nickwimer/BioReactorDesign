#!/bin/bash
# build.sh: build putidaFoam with the o2_limits_glucose option into
# o2-coupling/bin. The source is a copy of ph-control/src (the workspace
# checkout plus the cap_n and pH changes) with port_o2.py applied. It links
# the run libraries in build/two-phase-reset/lib and rebuilds none of them.
# The workspace checkout and the other builds are only read.
set -uo pipefail
source /scratch/nwimer/agent/accelerate/runs/env.sh
O2C=$ROOT/o2-coupling
PHC=$ROOT/ph-control
CAP=$ROOT/capn-check
SRC=$O2C/src/birdmultiphaseEulerFoam
BASE=$PHC/src/birdmultiphaseEulerFoam/putidaFoam
ORIG=$REPO/OFsolvers/birdmultiphaseEulerFoam
SIBLINGS="include phaseSystems interfacialModels interfacialCompositionModels"
NAMES='o2_limits_glucose|glucose_range_at|glucose_uptake_in_range|in_range'
N=${SLURM_CPUS_PER_TASK:-${SLURM_CPUS_ON_NODE:-8}}
others() { sha256sum "$BUILD/bin/putidaFoam" "$CAP/bin/putidaFoam" "$PHC/bin/putidaFoam" | cut -c1-16 | tr '\n' ' '; }
mkdir -p "$O2C/bin" "$SRC" || exit 2
before=$(others)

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
    python3 "$O2C/port_o2.py" "$SRC/putidaFoam" || { echo "port failed"; rm -rf "$SRC/putidaFoam"; exit 2; }
fi
echo "source: ph-control/src ($(git -C "$REPO" log -1 --format='%h') + cap_n + pH) + port_o2.py"
echo "--- change against ph-control/src, lines added and removed per file"
for f in "$SRC"/putidaFoam/*.[CH]; do
    b=$BASE/$(basename "$f")
    if [ ! -e "$b" ]; then echo "    $(basename "$f"): new, $(wc -l < "$f") lines"; continue; fi
    cmp -s "$f" "$b" && continue
    echo "    $(basename "$f"): +$(diff "$b" "$f" | grep -c '^>') -$(diff "$b" "$f" | grep -c '^<')"
done

export FOAM_USER_APPBIN=$O2C/bin
cd "$SRC" || exit 2
wclean putidaFoam > /dev/null 2>&1
log=$O2C/log.wmake; start=$SECONDS
echo "--- build with $N jobs, FOAM_USER_LIBBIN=$FOAM_USER_LIBBIN"
wmake -j "$N" putidaFoam > "$log" 2>&1; rc=$?
echo "wmake exit $rc after $((SECONDS-start)) s, $(grep -c -E ' error' "$log") error line(s), $(grep -ci 'warning' "$log") warning line(s)"
echo "compiler messages naming the change: $(grep -c -E "$NAMES" "$log")"
grep -n -E "$NAMES" "$log" | cut -c1-240 | head -12
if [ $rc -ne 0 ]; then
    echo "--- first errors"
    grep -n -m10 -A6 -E ' error' "$log" | cut -c1-240
    echo "--- end of the log"
    tail -12 "$log" | cut -c1-240
else
    ls -la "$O2C/bin/putidaFoam"
    ldd "$O2C/bin/putidaFoam" | grep -E 'bird|torch|c10|not found' | sed 's/^/    /'
    "$O2C/bin/putidaFoam" -help > "$O2C/log.help" 2>&1
    echo "-help exit $?: $(head -1 "$O2C/log.help")"
fi
echo "--- the other solvers (workspace build, capn-check, ph-control), sha256 before/after: $before/ $(others)"
exit $rc
