"""Archive equilibrium displacements in the existing opt-in alternate sampler."""
from pathlib import Path
import sys

path = Path(sys.argv[1])/"src/stages_joint_path_error.rs"
src = path.read_text()
old = 'serde_json::json!({"points":[&pts[21], &pts[25]]})'
assert src.count(old) == 1
path.write_text(src.replace(old, old.replace('{"points"', '{"u":s.displacement_m,"traction":pts.iter().map(|p| p.traction_kpa).collect::<Vec<_>>(),"points"')))
