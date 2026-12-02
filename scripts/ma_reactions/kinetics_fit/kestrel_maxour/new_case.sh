#!/bin/bash
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/scratch/nwimer/agent/accelerate/runs/%x-%j.out
# new_case.sh NAME OUR [KO2=3.125e-3] [SINK=limit]
#   The max OUR reaction model: a fixed oxygen demand of OUR mol/m3/h
#   everywhere in the liquid, limited only by the local dissolved O2, with no
#   biology update. To set beside the EMM and MEML runs that start from the
#   same non-reacting state (runs/spin0 at 60 s).
#   1. runs/rx_setup.sh NAME emm spin0 60 KO2: the reacting branch, exactly
#      as runs/rx_emm was made (species, base feed, monitors, and the O2 sink
#      S = our*C/(C + KO2) taken from the our field; KO2 in mol/m3, 3.125e-3
#      = 0.1 mg/L as in the EMM and MEML runs).
#   2. 60/our: uniform OUR. The solver reads the field at the start
#      (READ_IF_PRESENT) and changes it only in a biology update.
#   3. fluid_update_time 1e9: no biology update (as runs/rx_exp_apply.py
#      does), so our stays at OUR and the species stay as they start.
#   SINK monod: the sink as the earlier max OUR production runs had it,
#      S = our_max*C/(C + ko), an explicit source with our_max and ko written
#      in the sink's code (the same code block, useMonadSink true). OUR and
#      KO2 must then be the code's our_max and ko (80 and 0.113 mol/m3 =
#      3.6 mg/L). The our field and oxygenLimitK are still written, so that
#      the monitors and runs/rx_check.py report this demand and constant;
#      the sink does not read them in this mode.
#   The case is serial; its Allrun decomposes it on the first run. Run it
#   with capn-check/run_new_batch.sh, the binary of the set F and G runs
#   (without a biology update its biomass cap is never evaluated).
#   runs/spin0, runs/rx_emm and runs/rx_emm_setG are only read.
set -uo pipefail
source /scratch/nwimer/agent/accelerate/runs/env.sh
NAME=${1:?name}; OUR=${2:?demand in mol/m3/h}; KO2=${3:-3.125e-3}; SINK=${4:-limit}
case $SINK in limit|monod) ;; *) echo "SINK must be limit or monod"; exit 2 ;; esac
C=$ROOT/runs/$NAME
[ -e "$C" ] && { echo "$C exists"; exit 2; }
# rx_setup.sh reconstructs spin0 at 60 s when its serial fields are missing.
# spin0 is not ours to write to: stop instead.
[ -f "$ROOT/runs/spin0/60/alpha.liquid" ] || { echo "runs/spin0/60 is not reconstructed"; exit 2; }
t0=$SECONDS
bash "$ROOT/runs/rx_setup.sh" "$NAME" emm spin0 60 "$KO2" || { echo "rx_setup.sh failed"; exit 2; }
cd "$C" || exit 2

python3 - "$OUR" "$KO2" "$SINK" <<'EOF' || exit 2
import re
import sys

our, ko2, sink = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
assert 0 < our < 1000, our
# mol/m3/h by the solver's convention: the sink divides the field by 3600.
open("60/our", "w").write(f"""FoamFile
{{
    format      ascii;
    class       volScalarField;
    object      our;
}}

dimensions      [0 -3 -1 0 1 0 0];

internalField   uniform {our:g};

boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"

    outlet
    {{
        type            calculated;
        value           uniform {our:g};
    }}
    "(walls|propeller)"
    {{
        type            calculated;
        value           uniform {our:g};
    }}
}}
""")
p = "constant/microbeUpdateProperties"
t = open(p).read()
pat = r"^fluid_update_time\s+(\[[^\]]*\])\s*([-+0-9.eE]+)\s*;[^\n]*$"
t, n = re.subn(pat, lambda m: f"fluid_update_time {m.group(1)} 1e9; // max OUR model: no bio update; "
               "the O2 demand is the uniform our field of 60/our (maxour/new_case.sh).", t, flags=re.M)
assert n == 1, n
open(p, "w").write(t)

if sink == "monod":
    p = "constant/fvModels"
    t = open(p).read()
    i = re.search(r"^O2sink\s*$", t, flags=re.M).start()
    blk = t[i:]
    code_our = float(re.search(r"const scalar our_max = ([0-9.eE+-]+);", blk).group(1))
    code_ko = float(re.search(r"const scalar ko = ([0-9.eE+-]+);", blk).group(1))
    assert abs(code_our - our) < 1e-9 * our, f"the sink's code has our_max {code_our:g}, not {our:g}"
    assert abs(code_ko - ko2) < 1e-9 * ko2, f"the sink's code has ko {code_ko:g}, not {ko2:g}"
    blk, n = re.subn(r"(\n\s*useMonadSink\s+)false;", r"\1true;", blk)
    assert n == 1, n
    open(p, "w").write(t[:i] + blk)
    print(f"O2sink: useMonadSink true, the code's our_max {code_our:g} mol/m3/h and ko {code_ko:g} mol/m3")
EOF
if [ "$SINK" = monod ]; then
    what="O2sink in its Monod mode (useMonadSink true): our_max $OUR mol/m3/h and ko $KO2 mol/m3 from the sink's code, as the earlier max OUR production runs"
else
    what="O2sink oxygenLimitK $KO2 mol/m3"
fi
echo "max OUR model: uniform O2 demand $OUR mol/m3/h (60/our), no bio update (fluid_update_time 1e9), $what; run with capn-check/bin/putidaFoam (maxour/new_case.sh); set $(date '+%F %T')" >> rx_source.txt

echo "=== $NAME: rx_source.txt"; cat rx_source.txt
echo "--- 60/our"
foamDictionary 60/our -entry dimensions -value
foamDictionary 60/our -entry internalField -value
foamDictionary 60/our -entry boundaryField -value | tr -s ' \n' ' '; echo
echo "--- microbeUpdateProperties"
grep -n -E "^(fluid_update_time|reaction_update_time|ph_update_time|use_ml)" constant/microbeUpdateProperties
echo "--- O2 sink"
echo "oxygenLimitK $(foamDictionary constant/fvModels -entry O2sink/oxygenLimitK -value), useMonadSink $(foamDictionary constant/fvModels -entry O2sink/useMonadSink -value)"
grep -n -E "const scalar (our_max|ko) =" constant/fvModels
echo "--- controlDict"; grep -E "^(application|startFrom|endTime|writeInterval|purgeWrite|maxCo|maxDeltaT)" system/controlDict
echo "--- decomposeParDict"; grep -E "^(numberOfSubdomains|method)" system/decomposeParDict

# The same flow set-up and sink as the EMM run of set G (a decomposed copy of
# runs/rx_emm at 60 s with the 0.1 mg/L O2 limit)?
REF=$ROOT/runs/rx_emm_setG
echo "--- constant and system against runs/rx_emm_setG (mesh files left out)"
for f in $(find constant system -type f -not -path 'constant/polyMesh/*' | sort); do
    if [ ! -f "$REF/$f" ]; then
        echo "only here: $f"
    elif ! cmp -s "$f" "$REF/$f"; then
        echo "differs: $f"
        diff "$REF/$f" "$f" | grep -E '^[<>]' | cut -c1-160 | head -14
    fi
done
( cd "$REF" && find constant system -type f -not -path 'constant/polyMesh/*' | sort ) | while read -r f; do
    [ -f "$f" ] || echo "only in rx_emm_setG: $f"
done
for f in points faces owner neighbour boundary; do
    cmp -s "constant/polyMesh/$f" "$ROOT/runs/rx_emm/constant/polyMesh/$f" || echo "MESH DIFFERS from rx_emm: $f"
done
echo "mesh compared with runs/rx_emm (points faces owner neighbour boundary)"

# The same starting fields as runs/rx_emm had (its serial 60 s directory)?
REF0=$ROOT/runs/rx_emm/60
echo "--- 60 s fields against runs/rx_emm/60"
same=0; other=0
for f in $(find 60 -maxdepth 1 -type f | sort); do
    b=$(basename "$f")
    if [ ! -f "$REF0/$b" ]; then
        echo "only here: $b"
    elif cmp -s "$f" "$REF0/$b"; then
        same=$((same + 1))
    else
        other=$((other + 1)); echo "differs: $b"
    fi
done
for f in "$REF0"/*; do [ -d "$f" ] || [ -f "60/$(basename "$f")" ] || echo "only in rx_emm/60: $(basename "$f")"; done
echo "$same field file(s) identical, $other differ"
echo "--- size: $(du -sh . | cut -f1); set up in $((SECONDS - t0)) s"
