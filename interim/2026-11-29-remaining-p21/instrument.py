"""Read-only observers in the disposable p20 probe."""
from pathlib import Path
import sys

root = Path(sys.argv[1])
p = root/"src/stages_joint_path_error.rs"
s = p.read_text()
key = "        let trial = if control.resolve_slip_path"
assert s.count(key) == 1
p.write_text(s.replace(key, '''        if let Some(path) = std::env::var_os("P21_SAMPLE")
            && control.resolve_slip_path && !audit.reject
            && (coarse.state.stage_index == 6 ||
                (coarse.state.stage_index == 5 && start <= 0.978515625 && fine.state.stage_progress >= 0.9765625)) {
            use std::io::Write;
            let sample = |s: &Committed| {
                let pts = &s.joints.as_ref().unwrap().points;
                pts.iter().map(|p| (&p.status, p.plastic_slip_m,p.accumulated_plastic_slip_m,
                                     p.traction_kpa,p.jump_m)).collect::<Vec<_>>()
                    .into_iter().map(|r| serde_json::json!(r)).collect::<Vec<_>>()
            };
            let mut f = std::fs::OpenOptions::new().append(true).create(true).open(path).unwrap();
            writeln!(f,"{}",serde_json::json!({"stage":coarse.state.stage_index,
                "span":[start,midpoint_progress,fine.state.stage_progress],
                "left": if start == 0. || coarse.state.stage_index == 5 {Some(sample(old))} else {None},
                "mid":sample(&half.state),"right":sample(&fine.state)})).unwrap();
        }
''' + key))
p = root/"src/stages.rs"
s = p.read_text()
key = "                let ratio = (next-progress)/(progress-previous);"
assert s.count(key) == 1
s = s.replace(key, '''                if let Some(script) = std::env::var_os("P21_TANGENT") {
                    use std::io::Write;
                    use std::process::{Command,Stdio};
                    let pts = &committed.joints.as_ref().unwrap().points;
                    let mut child = Command::new("python").arg(script).arg("predict")
                        .stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().unwrap();
                    let inputs = pts.iter().map(|p| (&p.status,p.normal,p.traction_kpa)).collect::<Vec<_>>();
                    write!(child.stdin.take().unwrap(),"{}",serde_json::json!(inputs)).unwrap();
                    let out = child.wait_with_output().unwrap();
                    assert!(out.status.success());
                    let (rates,du,rel):(Vec<[f64;3]>,Vec<f64>,f64) = serde_json::from_slice(&out.stdout).unwrap();
                    let mut error = Vec::new();
                    for (p,rate) in pts.iter().zip(&rates) {
                        let delta = Vector3::from(*rate)*(next-progress);
                        let start = Vector3::from(p.jump_m);
                        let local = |old: &crate::joint_law::PointState, target| {
                            let n = mat.partition(old,target,system.maximum_increment_m)?;
                            mat.integrate_partition(old,target,n.max(control.minimum_contact_substeps.unwrap_or(1)))
                        };
                        let end = (start+delta).into();
                        let coarse = local(p,end)?;
                        let half = local(p,(start+delta*0.5).into())?;
                        let fine = local(&half,end)?;
                        error.push(std::array::from_fn::<_,3,_>(|i|
                            coarse.plastic_slip_m[i]-fine.plastic_slip_m[i]));
                    }
                    let mut f = std::fs::OpenOptions::new().append(true).create(true)
                        .open(std::env::var_os("P21_FORECAST").unwrap()).unwrap();
                    writeln!(f,"{}",serde_json::json!({"attempt":count,"from":progress,"to":next,
                        "du_dprogress":du,"u_parent":committed.displacement_m,
                        "jump_rate_m":rates,"linear_relative_residual":rel,"error_m":error,
                        "budget_m":stage.step(&case.settings).powi(2)*control.slip_scale_m})).unwrap();
                }
''' + key)
p.write_text(s)
