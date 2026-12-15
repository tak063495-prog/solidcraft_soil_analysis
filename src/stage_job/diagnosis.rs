//! Read-only checks for a staged job. Never infer an equilibrium from a trial target.
use super::*;
use crate::stages::{Attempt, Run};

#[derive(Debug, Serialize)]
pub struct SupportGap {
    pub node_set: String,
    pub node_count: usize,
    pub affected_exterior_faces: usize,
    pub missing_midside_nodes: Vec<usize>,
}

// Inspect the named constraint sets as entered. A missing midpoint may have a
// separate constraint or may be intentionally free. Do not complete the set.
fn gaps(mesh: &Mesh, case: &StageCase) -> Result<Vec<SupportGap>> {
    let Some(boundary) = &case.boundary else {
        return Ok(vec![]);
    };
    if mesh.tetrahedra10.is_empty() || boundary.constraints.is_empty() {
        return Ok(vec![]);
    }
    let mut owner = BTreeMap::new();
    for (i, tet) in mesh.tetrahedra.iter().enumerate() {
        for local in crate::elements::FACES {
            let mut face = local.map(|k| tet[k]);
            face.sort_unstable();
            owner
                .entry(face)
                .and_modify(|v| *v = None)
                .or_insert(Some(i));
        }
    }
    let exterior: Vec<_> = owner
        .into_iter()
        .filter_map(|(f, id)| id.map(|i| (f, i)))
        .collect();
    let names = boundary
        .constraints
        .iter()
        .map(|c| &c.node_set)
        .collect::<BTreeSet<_>>();
    let mut results = vec![];
    for name in names {
        let nodes = mesh
            .node_sets
            .get(name)
            .ok_or_else(|| Error::Input(format!("unknown constraint set {name}")))?;
        if nodes.len() < 3 {
            continue;
        }
        let members: BTreeSet<usize> = nodes.iter().copied().collect();
        let mut absent = BTreeSet::new();
        let mut faces = 0;
        for (key, i) in &exterior {
            if !key.iter().all(|n| members.contains(n)) {
                continue;
            }
            let nodes = mesh.face_nodes(*i, key)?;
            let mut gap = false;
            for n in &nodes[3..] {
                if !members.contains(n) {
                    gap = true;
                    absent.insert(*n);
                }
            }
            if gap {
                faces += 1;
            }
        }
        if faces > 0 {
            results.push(SupportGap {
                node_set: name.clone(),
                node_count: nodes.len(),
                affected_exterior_faces: faces,
                missing_midside_nodes: absent.into_iter().collect(),
            });
        }
    }
    Ok(results)
}

#[derive(Debug, Serialize)]
pub struct StageProgress {
    pub name: String,
    pub accepted: usize,
    pub rejected: usize,
    pub accepted_progress: Option<f64>,
    pub accepted_force_residual: Option<f64>,
    pub last_rejected_target: Option<f64>,
    pub last_rejection: Option<String>,
    pub rejection_state_preserved: Option<bool>,
    pub split_solves_in_accepted_steps: usize,
}

fn summary(name: &str, attempts: &[Attempt]) -> StageProgress {
    let mut row = StageProgress {
        name: name.into(),
        accepted: 0,
        rejected: 0,
        accepted_progress: None,
        accepted_force_residual: None,
        last_rejected_target: None,
        last_rejection: None,
        rejection_state_preserved: None,
        split_solves_in_accepted_steps: 0,
    };
    for attempt in attempts.iter().filter(|a| a.stage == name) {
        if attempt.accepted {
            row.accepted += 1;
            row.accepted_progress = Some(attempt.progress_to);
            row.accepted_force_residual = attempt.relative_force_residual;
            row.split_solves_in_accepted_steps += attempt
                .linear_solves
                .iter()
                .filter(|r| r.method == "split_lu")
                .count();
        } else {
            row.rejected += 1;
            row.last_rejected_target = Some(attempt.progress_to);
            row.last_rejection = Some(attempt.reason.clone());
            row.rejection_state_preserved = Some(
                row.rejection_state_preserved.unwrap_or(true)
                    && attempt.committed_state_unchanged_on_rejection,
            );
        }
    }
    row
}

#[derive(Debug, Serialize)]
pub struct Diagnosis {
    pub schema: &'static str,
    pub job_id: String,
    pub state: State,
    pub reason: Option<String>,
    pub artifact_sha256: Option<String>,
    pub constraint_set_gaps: Vec<SupportGap>,
    pub stages: Vec<StageProgress>,
    pub excavation_release_norm_kn: Option<f64>,
    pub last_target_event: Option<Progress>,
}

fn artifact(folder: &Path, s: &Status, identity: &Identity) -> Result<Option<Run>> {
    let name = match (s.state, s.artifact.as_deref()) {
        (State::Checkpointed, Some("checkpoint.json")) => "checkpoint.json",
        (State::Succeeded, Some("result.json")) => "result.json",
        (State::Failed, Some("incomplete.json")) => "incomplete.json",
        (State::Prepared | State::Running | State::Failed, None) if s.artifact_sha256.is_none() => {
            return Ok(None);
        }
        _ => return Err(Error::Input("unexpected job result name for status".into())),
    };
    let path = folder.join(name);
    if s.artifact_sha256.as_ref() != Some(&checkpoint::hash_file(&path)?) {
        return Err(Error::Input("job result checksum mismatch".into()));
    }
    // Diagnosis can read a previous binary's result. Never resume it here.
    let run: Run = if s.state == State::Checkpointed {
        let saved: Checkpoint = read(&path)?;
        if saved.schema != "soil-fem-checkpoint/1"
            || &saved.identity != identity
            || checkpoint::hash_json(&saved.run)? != saved.run_sha256
        {
            return Err(Error::Input(
                "checkpoint identity or history mismatch".into(),
            ));
        }
        saved.run
    } else {
        read(&path)?
    };
    if &run.provenance != identity
        || run.complete != (s.state == State::Succeeded)
        || checkpoint::hash_json(&run.case)? != identity.case_sha256
        || checkpoint::hash_json(&run.ground)? != identity.ground_sha256
        || (s.state == State::Failed && run.failure_reason != s.reason)
    {
        return Err(Error::Input("result and staged job do not match".into()));
    }
    Ok(Some(run))
}

pub fn diagnose(folder: &Path) -> Result<Diagnosis> {
    let (manifest, mesh, _, case) = load(folder)?;
    let s = status(folder)?;
    if manifest.job_id != s.job_id {
        return Err(Error::Input("job changed while checking status".into()));
    }
    if mesh.tetrahedra10.len() != mesh.tetrahedra.len() && !mesh.tetrahedra10.is_empty() {
        return Err(Error::Input("invalid quadratic cell inventory".into()));
    }
    let constraint_set_gaps = gaps(&mesh, &case)?;
    let run = artifact(folder, &s, &manifest.binding.identity)?;
    let mut stages = vec![];
    let mut excavation_release_norm_kn = None;
    if let Some(run) = run {
        if let Some(report) = &run.geostatic
            && let Some(first) = report.attempts.first()
        {
            stages.push(summary(&first.stage, &report.attempts));
        }
        for stage in &case.stages {
            stages.push(summary(stage.name(), &run.attempts));
        }
        if !run.excavation_audits.is_empty() {
            excavation_release_norm_kn = Some(
                run.last_committed
                    .excavation_release_load_kn
                    .iter()
                    .fold(0_f64, |total, x| total.hypot(*x)),
            );
        }
    }
    Ok(Diagnosis {
        schema: "soil-fem-stages-diagnosis/1",
        job_id: s.job_id,
        state: s.state,
        reason: s.reason,
        artifact_sha256: s.artifact_sha256,
        constraint_set_gaps,
        stages,
        excavation_release_norm_kn,
        last_target_event: s.last_progress,
    })
}
