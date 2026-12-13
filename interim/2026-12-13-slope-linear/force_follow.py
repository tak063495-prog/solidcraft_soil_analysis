"""Let only a successful zero-iteration trial advance a temporary material history."""

import argparse
from pathlib import Path

import force_native
import partition_limit
from column_probe import inject

MODE = "force_follow"


def code():
    data = force_native.code()
    driver = inject(data["src/stages/trial.rs"].decode(), force_native.MODE, MODE)
    stages = data["src/stages.rs"].decode()
    marker = "        for id in 0..=512 {"
    stages = inject(
        stages,
        marker,
        """        let mut previous: Option<Committed> = None;
        let mut previous_g = 4068. / 4096.;
        for id in 0..=512 {
            let old = previous.as_ref().unwrap_or(old);
            let mut advance: Option<Committed> = None;
            let mut strain = None;
            let from = previous_g;""",
    )
    marker = "                Some(result.residual)"
    stages = inject(
        stages,
        marker,
        """                assert!(g > previous_g);
                let value = self.maximum_physical_strain_from_seed(&result.state)?;
                let limit = self.ground.initialization.geostatic.as_ref().unwrap()
                    .maximum_initial_engineering_strain;
                assert_eq!(limit, 0.05);
                assert!(value <= limit);
                strain = Some(value);
                advance = Some(result.state);
"""
        + marker,
    )
    stages = inject(
        stages, '"trial_zero":trial,', '"trial_zero":trial,"from":from,"strain":strain,'
    )
    marker = "            output.flush().unwrap();"
    stages = inject(
        stages,
        marker,
        marker
        + """
            if let Some(state) = advance {
                previous = Some(state);
                previous_g = g;
            }""",
    )
    return {"src/stages/trial.rs": driver.encode(), "src/stages.rs": stages.encode()}


def check(folder):
    return partition_limit.check(folder, code)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("job", type=Path)
    cli.add_argument("work", type=Path)
    args = cli.parse_args()
    force_native.build(
        args.job.resolve(), args.work.resolve(), source=code, verify=check
    )
