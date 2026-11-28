#!/usr/bin/env bash
set -euo pipefail
w=$(realpath "${1:?fresh scratch directory}")
p=interim/2026-11-28-remaining-p20
sed '/^bash "\$w\/prepare-probe.sh"/d' "$p/prepare.sh" > "$w/p20-generate.sh"
bash "$w/p20-generate.sh" "$w"
sed -i '/^[(]cd .*cargo build/i python interim/2026-11-29-remaining-p21/instrument.py "$w/probe"' "$w/prepare-probe.sh"
bash "$w/prepare-probe.sh" "$w"
