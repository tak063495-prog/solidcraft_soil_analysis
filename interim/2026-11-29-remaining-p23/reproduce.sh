#!/usr/bin/env bash
# From the repository root in the pinned environment. The scratch destination must be new.
set -euo pipefail
w=$(realpath -m "${1:?fresh scratch directory}")
mkdir "$w"
export P23_RESULTS="$w/results"
mkdir -p "$P23_RESULTS"/{c01/{original,alternate},c02,checks,nc}
p=interim/2026-11-29-remaining-p23
prev=interim/2026-11-29-remaining-p21
profile=interim/2026-11-25-remaining-p4/profile.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
run() {
    local log=$1
    shift
    timeout 24h python "$profile" "$@" > "$P23_RESULTS/checks/$log.log" 2>&1
}
run build bash "$p/prepare.sh" "$w"
run negative python "$p/minus_support.py" "$w"
run recert-minus python "$p/recertify_minus.py" "$w/recert-minus"
run positive-256 python "$p/plus_bounds.py" 256
run positive-1024 python "$p/plus_bounds.py" 1024
run origins python "$p/return_sign.py"
run forecast python "$p/band9.py" predict "$w"
run scoring python "$p/band9.py" score
for route in outer middle; do
    run "$route" python "$prev/contact_run.py" "$w" "$route" 1024
    cp "$w/$route-1024/audit.json" "$P23_RESULTS/checks/$route-audit.json"
done
run rotation python "$p/jump_velocity.py" "$w"
run inventory python "$p/nc_inputs.py"
python "$p/verify.py" > "$P23_RESULTS/checks/p23-evidence.log" 2>&1
