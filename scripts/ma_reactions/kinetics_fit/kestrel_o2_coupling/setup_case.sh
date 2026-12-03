#!/bin/bash
# setup_case.sh NAME STATE BIO
#   Make o2-coupling/cases/NAME: a reacting MEML case one step before a
#   biology update.
#     STATE  sat  runs/rx_meml at 60 s, before its first update: the tank is
#                 saturated with oxygen
#            low  runs/rx_meml_setF at 100 s, 40 s after its first update:
#                 the tank is short of oxygen and the oxygen is not uniform
#     BIO    F       set F as runs/rx_meml_setF has it, no o2_limits_glucose
#            Ftrue   set F with o2_limits_glucose true
#            Ffalse  set F with o2_limits_glucose false
#            H       the set refitted with the option, o2_limits_glucose false
#   fluid_update_time is set just above the start time, which puts the
#   biology update on the second step. The source runs are only read.
set -uo pipefail
source /scratch/nwimer/agent/accelerate/runs/env.sh
O2C=$ROOT/o2-coupling
CAP=$ROOT/capn-check
SETF=$ROOT/runs/rx_meml_setF
NAME=${1:?name}; STATE=${2:?sat|low}; BIO=${3:?F|Ftrue|Ffalse|H}
C=$O2C/cases/$NAME
[ -e "$C" ] && { echo "$C exists"; exit 2; }
case $STATE in
sat) FILES=$CAP/cases/F; T=60
     FIELDS=$ROOT/runs/rx_meml/processors104/$T; MESH=$CAP/cases/mesh104 ;;
low) FILES=$SETF; T=100
     FIELDS=$SETF/processors104/$T; MESH=$SETF/processors104/constant ;;
*)   echo "unknown state: $STATE"; exit 2 ;;
esac
[ -d "$FIELDS" ] || { echo "no $FIELDS"; exit 2; }
[ -d "$MESH" ] || { echo "no $MESH"; exit 2; }
t0=$SECONDS
mkdir -p "$C/processors104" "$C/constant" || exit 2
cp -rP "$FILES/0" "$FILES/system" "$FILES/Allrun" "$C/" || exit 2
# constant/ without the undecomposed mesh, which a parallel run does not
# read; Allrun only checks that constant/polyMesh is there.
for f in "$FILES"/constant/*; do
    [ "$(basename "$f")" = polyMesh ] || cp -rP "$f" "$C/constant/" || exit 2
done
ln -s "$(readlink -f "$FILES/constant/polyMesh")" "$C/constant/polyMesh" || exit 2
[ -d "$FILES/dynamicCode" ] && cp -rP "$FILES/dynamicCode" "$C/"
cp "$FILES"/scaler_*.txt "$FILES"/tri_*.txt "$FILES"/scripted_model_biomass_h_muconate.pt "$C/" || exit 2
cp -r "$FIELDS" "$C/processors104/" || exit 2
ln -s "$MESH" "$C/processors104/constant" || exit 2

D=$C/constant/microbeUpdateProperties
cp "$SETF/constant/microbeUpdateProperties" "$D" || exit 2
setv()  # setv ENTRY VALUE: replace the entry's line
{
    grep -q "^$1 " "$D" || { echo "no entry $1"; exit 2; }
    sed -i "s|^$1 .*|$1 $2;|" "$D"
    grep -qF "$1 $2;" "$D" || { echo "could not set $1"; exit 2; }
}
setv fluid_update_time "[ 0 0 1 0 0 0 0 ] $T.0001"
case $BIO in
F)      ;;
Ftrue)  echo "o2_limits_glucose true;" >> "$D" ;;
Ffalse) echo "o2_limits_glucose false;" >> "$D" ;;
H)
    setv y_os "[ 0 0 0 0 0 0 0 ] 2.7169"
    setv x_max "[ -1 0 0 0 1 0 0 ] 7.8601"
    setv q_max "[ -1 0 -1 0 1 0 0 ] 4.3252"
    setv K_s "[ 0 -3 0 0 1 0 0 ] 13.547"
    setv cap_n "4.2922"
    echo "o2_limits_glucose false;" >> "$D"
    ;;
*)  echo "unknown biology: $BIO"; exit 2 ;;
esac
echo "$BIO biology on the $STATE state ($FIELDS), built $(date '+%F %T')" > "$C/o2_source.txt"
echo "--- $NAME ($STATE, $BIO): entries that differ from runs/rx_meml_setF"
diff "$SETF/constant/microbeUpdateProperties" "$D" | grep -E '^[<>]' | cut -c1-110
echo "--- start time $(ls "$C/processors104" | grep -E '^[0-9.]+$' | tr '\n' ' '), size $(du -sh "$C" | cut -f1), set up in $((SECONDS - t0)) s"
