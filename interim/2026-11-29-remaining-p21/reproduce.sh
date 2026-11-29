#!/usr/bin/env bash
# Run from the repository root in its pinned numerical environment, with a fresh scratch path.
set -euo pipefail
w=$(realpath -m "${1:?fresh scratch path}")
mkdir "$w"
out="$w/results"
p=interim/2026-11-29-remaining-p21
prof=interim/2026-11-25-remaining-p4/profile.py
mkdir -p "$out"/{checks,c02,c01/{original,alternate},nc}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash "$p/prepare.sh" "$w" > "$out/checks/probe-build.log" 2>&1
python "$p/tangent.py" prepare "$w/operators.npz"
for mode in both radius directions; do
    case "$mode" in
        both) opts=(--radius --directions) ;;
        radius) opts=(--radius) ;;
        directions) opts=(--directions) ;;
    esac
    for sign in minus plus; do
        python "$prof" python "$p/face.py" "$sign" "$out/c02/$mode" "${opts[@]}" > "$out/checks/face-$sign-$mode.log" 2>&1
    done
done
for mode in 834-tight 834-original-radius; do
    opts=(--radius --directions --audit-834)
    if [[ $mode == 834-tight ]]; then opts+=(--tighter-833); fi
    python "$prof" python "$p/face.py" plus "$out/c02/$mode" "${opts[@]}" > "$out/checks/face-plus-$mode.log" 2>&1
done
python "$p/face_score.py" "$out/c02"
for route in original outer middle; do
    for n in 256 512 1024; do
        python "$prof" python "$p/contact_run.py" "$w" "$route" "$n" > "$out/checks/$route-$n.log" 2>&1
        cp "$w/$route-$n/audit.json" "$out/checks/$route-$n-audit.json"
    done
done
python "$p/point_slip.py" "$w" "$out/c01/original"
python "$p/forecast_score.py" "$w" "$out/c01/original"
python "$p/friction.py" "$w" "$out/c01/alternate"
python "$p/nc_intervals.py" "$out/nc"
P21_RESULTS="$out" python "$p/verify.py"
python interim/2026-11-28-remaining-p20/verify.py
cargo test --release --locked --test joint_law --test joint_path_error --test mcc_midpoint
