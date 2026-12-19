#!/usr/bin/env bash
# Lean 4.37.1 (including leanchecker) and Python 3. No project build needed.
set -euo pipefail
export PATH="$PATH:${ELAN_HOME:-$HOME/.elan}/bin"
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
cd "$(dirname "$0")"
lean_dir=../lean
build=$(mktemp -d)
trap 'rm -rf -- "$build"' EXIT
modules=(ParticleZooTheorems ShellCheck FanGeometry CarrierOperators)
for mod in "${modules[@]}"; do
    cp "$lean_dir/$mod.lean" "$build/"
done
(
    cd "$build"
    export LEAN_PATH=.
    lean --version
    for mod in "${modules[@]}"; do
        lean -o "$mod.olean" "$mod.lean" | tee "$mod.log"
        if grep -q 'sorryAx\|declaration uses.*sorry' "$mod.log"; then
            echo "Unfinished proof in $mod" >&2
            exit 1
        fi
        leanchecker -v "$mod"
    done
)
python3 -B fan_geometry.py
python3 -B p0_experiments_and_proofs.py
python3 -B furey_bridge_calculations.py
