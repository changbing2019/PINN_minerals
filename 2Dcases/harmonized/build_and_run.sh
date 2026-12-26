#!/usr/bin/env bash
# =============================================================================
# Harmonized 2-D kinetic CORE2D decks
# =============================================================================
# Each kinetic deck here is the corresponding 2-D EQUILIBRIUM deck
# (2Dcases/Equ/caseN/...) with only these changes:
#
#   1. caso_CHE.inp  mineral flag  0 (equilibrium) -> 1 (kinetic)
#   2. kinetics.dat  rate constant (K1 Da sweep only; K2/K3 keep the deck value)
#   3. test2d.inp    OUTPUT CONTROL only:
#        - time-series nodes 211/421/741 (x=2,4,7 at y=0,0,1: outside the plume)
#          -> 221/431/746 (x=2,4,7 on the plume centreline y=2), which is what
#          the 2-D kinetic PINN scripts compare against;
#        - Case 3: NWMIN 1 -> 2 so OUTmit/OUTmix report CB as well as AB.
#
# So Kn and En share waters, K, mesh, flow field and the 300-d / 3000-step
# time discretisation.  All 2-D equilibrium waters are at Omega = 1; the
# reaction in the kinetic runs is therefore driven purely by transverse mixing
# of the plume and ambient waters (the kinetic analogue of De Simoni 2005/07).
#
# E1_ref/E2_ref/E3_ref are the equilibrium decks with change 3 only, so the
# equilibrium twins have time series at the same nodes.  check_runs.py verifies
# that they reproduce the original equilibrium OUTspx/OUTmix field exactly.
#
# The original 2-D kinetic decks in 2Dcases/kin/CaseN/ are left untouched;
# they used different waters (undersaturated initial water / plume) and, for
# Case 2, log K = -1.0 instead of -2.30103.
#
# Usage (Git Bash, from anywhere):
#   bash 2Dcases/harmonized/build_and_run.sh
# =============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
EQU="$HERE/../Equ"

INPUTS=(MASTER25.DAT Masterte.DAT caso_CHE.inp caso_het.inp core2dv4.exe kinetics.dat test2d.inp)

build() {   # name  src_dir  mode(equ|kin)  nwmin  [AB_rate  [CB_rate]]
    local name="$1" src="$2" mode="$3" nwmin="$4" ab_rate="${5:-}" cb_rate="${6:-}"
    local dst="$HERE/$name"
    rm -rf "$dst"; mkdir -p "$dst"
    for f in "${INPUTS[@]}"; do cp "$src/$f" "$dst/"; done

    # 3. output control (keep CR line endings: sed -b)
    sed -b -E -i "/^pointer of nodes for writing in time/{n;s/211  421  741/221  431  746/}" "$dst/test2d.inp"
    sed -b -E -i "s/^(   50    2    5   3    3    )1(    0)/\1$nwmin\2/" "$dst/test2d.inp"
    grep -aq "  221  431  746" "$dst/test2d.inp" || { echo "ERROR: $name node edit failed" >&2; exit 1; }
    grep -aqE "^   50    2    5   3    3    $nwmin    0" "$dst/test2d.inp" || { echo "ERROR: $name NWMIN edit failed" >&2; exit 1; }

    if [[ "$mode" == kin ]]; then
        # 1. equilibrium -> kinetic
        sed -b -E -i "s/^('(AB|CB|A2B)'[[:space:]]+)0([[:space:]]*)$/\11\3/" "$dst/caso_CHE.inp"
        if grep -qaE "^'(AB|CB|A2B)'[[:space:]]+0[[:space:]]*$" "$dst/caso_CHE.inp"; then
            echo "ERROR: $name still has an equilibrium mineral flag" >&2; exit 1
        fi
        # 2. rate constants: the value is on the line after the mineral header
        if [[ -n "$ab_rate" ]]; then
            sed -b -E -i "/^'(AB|A2B)' 1 15\.0/{n;s/[0-9.]+d-0[0-9]/$ab_rate/}" "$dst/kinetics.dat"
        fi
        if [[ -n "$cb_rate" ]]; then
            sed -b -E -i "/^'CB' 1 15\.0/{n;s/[0-9.]+d-0[0-9]/$cb_rate/}" "$dst/kinetics.dat"
        fi
    fi
    echo "built $name"
}

run() {     # name
    local dst="$HERE/$1"
    ( cd "$dst" && printf 'test2d.inp\ntest2d.out\n' | timeout 3600 ./core2dv4.exe > console.log 2>&1 )
    if grep -aq "Normal exit" "$dst/console.log"; then
        echo "ran   $1  ($(grep -aoE '[0-9.]+ seconds' "$dst/console.log" | tail -1))"
    else
        echo "FAILED $1 -- see $dst/console.log" >&2; tail -5 "$dst/console.log" >&2; exit 1
    fi
}

E1="$EQU/case1/CORE2D"; E2="$EQU/case2/CORE2D"; E3="$EQU/case3/core2d"

case_def() {  # name -> build arguments
    case "$1" in
        #           name       source  mode  NWMIN  AB/A2B rate   CB rate
        E1_ref)   build E1_ref   "$E1"   equ   1 ;;
        E2_ref)   build E2_ref   "$E2"   equ   1 ;;
        E3_ref)   build E3_ref   "$E3"   equ   2 ;;
        K1_k1e-3) build K1_k1e-3 "$E1"   kin   1      1.15741d-05 ;;
        K1_k1e-2) build K1_k1e-2 "$E1"   kin   1      1.15741d-04 ;;
        K1_k1e-1) build K1_k1e-1 "$E1"   kin   1      1.15741d-03 ;;
        K2_k1e-3) build K2_k1e-3 "$E2"   kin   1      1.15741d-05 ;;
        K3_k1e-3) build K3_k1e-3 "$E3"   kin   2      1.15741d-05   2.31482d-05 ;;
        *) echo "unknown run $1" >&2; exit 1 ;;
    esac
}

ALL=(E1_ref E2_ref E3_ref K1_k1e-3 K1_k1e-2 K1_k1e-1 K2_k1e-3 K3_k1e-3)
# No arguments: build and run everything.  Otherwise only the named runs.
for r in "${@:-${ALL[@]}}"; do case_def "$r"; run "$r"; done
