#!/usr/bin/env bash
# Run from the repository root in the pinned numerical environment.
set -euo pipefail
w=$(realpath -m "${1:?fresh scratch directory}")
mkdir "$w"
export P22_RESULTS="$w/results"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=interim/2026-11-29-remaining-p22
mkdir -p "$P22_RESULTS"/{checks,c02,c01/{original,alternate},nc}
bash "$p/prepare.sh" "$w" > "$P22_RESULTS/checks/build.log" 2>&1
timeout 24h python interim/2026-11-25-remaining-p4/profile.py python "$p/face_axes.py" "$w/face" > "$P22_RESULTS/checks/face.log" 2>&1
python "$p/face_score.py" "$w/face"
python "$p/return_origins.py"
python "$p/nc_inventory.py"
bash "$p/contact_replay.sh" "$w"
python "$p/forecast.py" "$w"
python "$p/rotation.py" "$w"
python "$p/replay_audit.py" "$w"
python "$p/verify.py"
