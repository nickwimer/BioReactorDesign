#!/bin/bash
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=/scratch/nwimer/agent/accelerate/runs/%x-%j.out
# new_run.sh NAME PROBE [SETPOINT=7.3] [BAND]
#   A standard reacting MEML run with live pH control, to set beside
#   runs/rx_meml_setF (same flow, same biology, fixed base).
#   PROBE is the point where the pH is read, "x y z" in the mesh frame (y
#   up): the tip of the tank's pH probe.
#   BAND, when given, is written as pH_band: the width of the proportional
#   band in pH (solver default 0.05); 0 makes the base valve on/off.
#   1. runs/rx_variant.sh rx_meml NAME 60 3.125e-3: reacting case rx_meml at
#      60 s (before its first bio update) with the 0.1 mg/L oxygen floor on
#      the sink, exactly as rx_meml_setF was made.
#   2. Biology: the dictionary of runs/rx_meml_setF (set F, bio update on the
#      first step after 60 s).
#   3. pH: pH_hold SETPOINT, with pH_probe at PROBE and base_point at the
#      base point of the case. The solver reads the cell that holds PROBE.
#   4. The fixed base source is taken out of constant/fvModels: the live pH
#      control adds the base at base_point.
#   The case needs the ph-control build of putidaFoam: run it with
#   ph-control/run_batch.sh.
set -uo pipefail
source /scratch/nwimer/agent/accelerate/runs/env.sh
PHC=$ROOT/ph-control
NAME=${1:?name}; PROBE=${2:?probe point "x y z"}; SET=${3:-7.3}; BAND=${4:-}
[ "$(echo $PROBE | wc -w)" -eq 3 ] || { echo "PROBE needs three numbers: $PROBE"; exit 2; }
SETF=$ROOT/runs/rx_meml_setF/constant/microbeUpdateProperties
C=$ROOT/runs/$NAME
[ -e "$C" ] && { echo "$C exists"; exit 2; }
[ -f "$SETF" ] || { echo "no $SETF"; exit 2; }
bash "$ROOT/runs/rx_variant.sh" rx_meml "$NAME" 60 3.125e-3 || { echo "rx_variant.sh failed"; exit 2; }

D=$C/constant/microbeUpdateProperties
cp "$SETF" "$D" || exit 2
grep -q "^fluid_update_time .* 60.0001;" "$D" || { echo "unexpected fluid_update_time in $SETF"; exit 2; }
{
    echo "pH_hold         $SET;"
    if [ -n "$BAND" ]; then echo "pH_band         $BAND;"; fi
    echo "pH_probe        ($PROBE);"
    echo "base_point      (-0.42 0 0);"
} >> "$D"
python3 - "$C/constant/fvModels" <<'EOF' || exit 2
import sys
p = sys.argv[1]
t = open(p).read()
i = t.index("\nbaseSource\n{")
j = t.index("\n}\n", i) + 3
open(p, "w").write(t[:i] + "\n// baseSource taken out: the live pH control adds the base (pH_probe)\n" + t[j:])
EOF
echo "kinetics: set F as runs/rx_meml_setF; live pH control (ph-control/README.txt): pH_hold $SET${BAND:+, pH_band $BAND}, pH probe at ($PROBE), base at the case's base point, baseSource removed; needs ph-control/bin/putidaFoam; set $(date '+%F %T')" >> "$C/rx_source.txt"
echo "--- $NAME: rx_source.txt"; cat "$C/rx_source.txt"
echo "--- entries of microbeUpdateProperties"
sed -n '/^reaction_update_time/,$p' "$D" | grep -v '^$' | grep -v '^//'
echo "--- differences from runs/rx_meml_setF's dictionary"
diff "$SETF" "$D" | grep -E '^[<>]' | cut -c1-120
echo "--- fvModels against runs/rx_meml_setF"
diff "$ROOT/runs/rx_meml_setF/constant/fvModels" "$C/constant/fvModels" | grep -E '^[<>]' | cut -c1-110 | head -30
echo "--- O2 sink"; grep -n -E "oxygenLimitK" "$C/constant/fvModels" | head -3
echo "--- controlDict"; grep -E "^(startFrom|endTime|writeInterval|purgeWrite)" "$C/system/controlDict"
echo "--- times: $(ls "$C/processors104" | tr '\n' ' ')"
