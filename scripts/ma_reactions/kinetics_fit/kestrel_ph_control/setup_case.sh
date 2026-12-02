#!/bin/bash
# setup_case.sh NAME MODE
#   Make ph-control/cases/NAME: reacting case rx_meml at 60 s (before its
#   first bio update) with the biology of runs/rx_meml_setF (set F, bio
#   update on the first step) and
#     hold  pH_hold 7.3: the bio update adds the pH-holding base dose; the
#           fixed base source of fvModels stays
#     live  pH_hold 7.3 with pH_probe and base_point: live pH control in the
#           flow solve; the fixed base source is taken out of fvModels
#   The case files come from capn-check/cases/F, the 60 s fields from
#   runs/rx_meml. Both are only read.
set -uo pipefail
source /scratch/nwimer/agent/accelerate/runs/env.sh
PHC=$ROOT/ph-control
CAP=$ROOT/capn-check
SRC=$CAP/cases/F
T60=$ROOT/runs/rx_meml/processors104/60
SETF=$ROOT/runs/rx_meml_setF/constant/microbeUpdateProperties
NAME=${1:?name}; MODE=${2:?hold|live}
C=$PHC/cases/$NAME
[ -e "$C" ] && { echo "$C exists"; exit 2; }
[ -d "$T60" ] || { echo "no $T60"; exit 2; }
[ -d "$CAP/cases/mesh104" ] || { echo "no $CAP/cases/mesh104"; exit 2; }
t0=$SECONDS
mkdir -p "$C/processors104" || exit 2
cp -rP "$SRC/0" "$SRC/system" "$SRC/Allrun" "$SRC/constant" "$C/" || exit 2
[ -d "$SRC/dynamicCode" ] && cp -rP "$SRC/dynamicCode" "$C/"
cp "$SRC"/scaler_*.txt "$SRC"/tri_*.txt "$SRC"/scripted_model_biomass_h_muconate.pt "$C/" || exit 2
cp -r "$T60" "$C/processors104/" || exit 2
ln -s "$CAP/cases/mesh104" "$C/processors104/constant" || exit 2

D=$C/constant/microbeUpdateProperties
cp "$SETF" "$D" || exit 2
grep -q "^fluid_update_time .* 60.0001;" "$D" || { echo "unexpected fluid_update_time in $SETF"; exit 2; }
echo "pH_hold         7.3;" >> "$D"
case $MODE in
hold)
    ;;
live)
    echo "pH_probe        (0.30 0.02 0.30);" >> "$D"
    echo "base_point      (-0.42 0 0);" >> "$D"
    python3 - "$C/constant/fvModels" <<'EOF' || exit 2
import sys
p = sys.argv[1]
t = open(p).read()
i = t.index("\nbaseSource\n{")
j = t.index("\n}\n", i) + 3
open(p, "w").write(t[:i] + "\n// baseSource taken out: the live pH control adds the base (pH_probe)\n" + t[j:])
EOF
    ;;
*)
    echo "unknown mode: $MODE"; exit 2
    ;;
esac
echo "$MODE: set F biology on runs/rx_meml at 60 s, built $(date '+%F %T')" > "$C/ph_source.txt"
echo "--- $NAME ($MODE): entries after the header"
sed -n '/^reaction_update_time/,$p' "$D" | grep -v '^$' | grep -v '^//'
echo "--- base source in fvModels: $(grep -c '^baseSource' "$C/constant/fvModels") block(s)"
grep -n -E "baseSource|oxygenLimitK" "$C/constant/fvModels" | cut -c1-120 | head -5
echo "--- polyMesh: $(ls -ld "$C/constant/polyMesh" | cut -c1-200)"
echo "--- sizes"; du -sh "$C" | sed 's/^/    /'
echo "set up in $((SECONDS - t0)) s"
