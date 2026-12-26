#!/usr/bin/env bash
# Show every line the build changed relative to the source equilibrium deck,
# and confirm CRLF line endings were preserved.
cd "$(dirname "${BASH_SOURCE[0]}")"
CR=$(printf '\r')
chk() {
    local r=$1 src=$2 f d
    for f in caso_CHE.inp kinetics.dat test2d.inp MASTER25.DAT caso_het.inp; do
        d=$(diff "$src/$f" "$r/$f" | grep -c '^>')
        echo "$r $f: $d line(s) changed; CR lines $(grep -c "$CR" "$src/$f") -> $(grep -c "$CR" "$r/$f")"
        diff "$src/$f" "$r/$f" | grep '^[<>]' | tr -d '\r' | sed 's/^/      /'
    done
}
for r in E1_ref E2_ref E3_ref K1_k1e-3 K1_k1e-2 K1_k1e-1 K2_k1e-3 K3_k1e-3; do
    case $r in
        *1_*) src=../Equ/case1/CORE2D ;;
        *2_*) src=../Equ/case2/CORE2D ;;
        *)    src=../Equ/case3/core2d ;;
    esac
    chk "$r" "$src"
done
