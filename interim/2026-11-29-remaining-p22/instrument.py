"""Restrict the p21 read-only sampler in the disposable probe to the requested windows."""
from pathlib import Path
import sys

p = Path(sys.argv[1]) / "src/stages_joint_path_error.rs"
s = p.read_text()
begin = s.index('        if let Some(path) = std::env::var_os("P21_SAMPLE")')
end = s.index('        let trial = if control.resolve_slip_path', begin)
p.write_text(s[:begin] + '''        if let Some(path) = std::env::var_os("P21_SAMPLE")
            && coarse.state.stage_index == 5
            && ((std::env::var_os("P19_CONTROL").is_some() && (0.605..0.613).contains(&start))
                || (std::env::var_os("P19_CONTROL").is_none() && !audit.reject
                    && start < 0.9794921875 && fine.state.stage_progress > 0.9765625)) {
            use std::io::Write;
            let original = std::env::var_os("P19_CONTROL").is_some();
            let sample = |s: &Committed| {
                let pts = &s.joints.as_ref().unwrap().points;
                if original {
                    serde_json::json!({"points":pts, "u":s.displacement_m})
                } else {
                    serde_json::json!({"points":[&pts[21], &pts[25]]})
                }
            };
            let mut f = std::fs::OpenOptions::new().append(true).create(true).open(path).unwrap();
            writeln!(f,"{}",serde_json::json!({"span":[start,midpoint_progress,fine.state.stage_progress],
                "left":sample(old),"mid":sample(&half.state),"fine":sample(&fine.state),
                "coarse":if original {Some(sample(&coarse.state))} else {None}})).unwrap();
        }
''' + s[end:])
