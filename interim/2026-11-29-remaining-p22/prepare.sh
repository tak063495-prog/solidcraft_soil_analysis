#!/usr/bin/env bash
set -euo pipefail
w=$(realpath "${1:?scratch directory}")
sed '/^bash "\$w\/prepare-probe.sh"/d' interim/2026-11-29-remaining-p21/prepare.sh > "$w/p21-generate.sh"
bash "$w/p21-generate.sh" "$w"
sed -i '/^[(]cd .*cargo build/i python interim/2026-11-29-remaining-p22/instrument.py "$w/probe"\ncp interim/2026-11-29-remaining-p22/local_path.rs "$w/probe/examples/local_path.rs"' "$w/prepare-probe.sh"
sed -i 's/--example c01_methods .*)/--example c01_methods --example local_path)/' "$w/prepare-probe.sh"
bash "$w/prepare-probe.sh" "$w"
