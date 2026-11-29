#!/usr/bin/env bash
# Build the archived read-only probe in a fresh scratch directory.
set -euo pipefail
w=$(realpath "${1:?scratch directory}")
p=interim/2026-11-29-remaining-p22
sed '/^bash "\$w\/prepare-probe.sh"/d' "$p/prepare.sh" > "$w/p22-generate.sh"
bash "$w/p22-generate.sh" "$w"
sed -i '/^[(]cd .*cargo build/i python interim/2026-11-29-remaining-p23/record_u.py "$w/probe"' "$w/prepare-probe.sh"
bash "$w/prepare-probe.sh" "$w"
