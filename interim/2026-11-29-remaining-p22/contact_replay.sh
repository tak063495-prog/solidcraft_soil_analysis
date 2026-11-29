#!/usr/bin/env bash
# In the pinned repository environment. Each replay uses the archived p21 controls.
set -euo pipefail
w=$(realpath "${1:?scratch directory}")
p=${P22_RESULTS:-interim/2026-11-29-remaining-p22}
p21=interim/2026-11-29-remaining-p21
python "$p21/tangent.py" prepare "$w/operators.npz"
one() {
    local route=$1 n=$2
    python interim/2026-11-25-remaining-p4/profile.py python "$p21/contact_run.py" "$w" "$route" "$n" > "$p/checks/$route-$n.log" 2>&1 &&
        cp "$w/$route-$n/audit.json" "$p/checks/$route-$n-audit.json"
}
export -f one
export w p p21
printf '%s\n' 'original 1024' 'outer 1024' 'middle 1024' 'outer 512' 'middle 512' 'outer 256' 'middle 256' |
    xargs -n 2 -P 4 bash -c 'one "$@"' _
