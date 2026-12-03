#!/usr/bin/env python3
"""Compare one RHMC trajectory from the same thermalized configuration."""

import argparse
import hashlib
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
FIXTURE = Path(__file__).resolve().parent / "ref"
GENERATOR = ROOT / "build_cuda_opt/bin/generate"
WALLTIME_SECONDS = 1800
DEFAULT_STEPS = (20, 40, 80, 160, 320)
ACTION_PATTERN = re.compile(r"^(Quark_action|Gluon_action|Mom_action):\s*(\S+)", re.M)
DELTA_PATTERN = re.compile(r"^Diff action:\s*([^,]+),", re.M)


def input_with_settings(template: str, values: dict[str, int | str]) -> str:
    for name, value in values.items():
        pattern = re.compile(rf"(?m)^([ \t]*{name}[ \t]*=[ \t]*)[^ \t\r\n/]+")
        template, count = pattern.subn(lambda match: match.group(1) + str(value), template)
        if count != 1:
            raise ValueError(f"Expected exactly one {name} setting, found {count}")
    return template


def read_result(directory: Path, expected_trajectory: int) -> tuple[tuple[float, ...], float, tuple[float, float]]:
    log = (directory / "run.log").read_text()
    if "Ciao!" not in log or f"Performed 1 trajectories" not in log:
        raise ValueError(f"Expected one completed trajectory in {directory / 'run.log'}")

    matches = ACTION_PATTERN.findall(log)
    expected_order = ["Quark_action", "Gluon_action", "Mom_action"] * 2
    if [name for name, _ in matches] != expected_order:
        raise ValueError(f"Missing initial or final actions in {directory / 'run.log'}")
    actions = tuple(float(value) for _, value in matches)
    deltas = DELTA_PATTERN.findall(log)
    if len(deltas) != 1:
        raise ValueError(f"Expected one Hamiltonian difference in {directory / 'run.log'}")
    delta = float(deltas[0])

    lines = (directory / "gauge_obs").read_text().splitlines()
    if len(lines) != 1:
        raise ValueError(f"Expected one gauge observation in {directory / 'gauge_obs'}")
    columns = lines[0].split()
    if len(columns) != 4 or int(columns[0]) != expected_trajectory or int(columns[1]) != 1:
        raise ValueError(f"Unexpected trajectory or acceptance flag: {lines[0]}")
    plaquettes = (float(columns[2]), float(columns[3]))
    if not all(math.isfinite(value) for value in (*actions, delta, *plaquettes)):
        raise ValueError(f"Nonfinite result in {directory}")

    return actions, delta, plaquettes


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("steps", nargs="*", type=int, default=DEFAULT_STEPS)
    parser.add_argument("--output", type=Path, help="New directory for all runs and summary")
    parser.add_argument("--md-residue", type=float, help="Squared MD inversion residue; default comes from ref/input")
    arguments = parser.parse_args()
    steps = list(arguments.steps)
    if not steps or any(step <= 0 for step in steps) or steps != sorted(set(steps)):
        parser.error("steps must be positive, distinct and increasing")
    if arguments.md_residue is not None and (not math.isfinite(arguments.md_residue) or arguments.md_residue <= 0):
        parser.error("--md-residue must be positive and finite")

    source_conf = FIXTURE / "thermalized_conf"
    source_observation = FIXTURE / "thermalized_gauge_obs"
    source_input = FIXTURE / "input"
    source_settings = FIXTURE.parent / "nissa_config"
    for path in (source_conf, source_observation, source_input, source_settings, GENERATOR):
        if not path.is_file():
            parser.error(f"Missing {path}")

    reference_columns = source_observation.read_text().split()
    if len(reference_columns) != 4:
        parser.error(f"Expected four columns in {source_observation}")
    reference_trajectory = int(reference_columns[0])
    target_trajectory = reference_trajectory + 1
    reference_plaquettes = (float(reference_columns[2]), float(reference_columns[3]))

    output = arguments.output or Path(tempfile.mkdtemp(prefix="nissa-generate-convergence-"))
    if arguments.output:
        output.mkdir(parents=True, exist_ok=False)
    output = output.resolve()
    print(f"Results: {output}", flush=True)
    print(f"Reference trajectory: {reference_trajectory}; comparing trajectory {target_trajectory}", flush=True)
    digest = hashlib.sha256(source_conf.read_bytes()).hexdigest()
    (output / "reference.txt").write_text(
        f"configuration={source_conf}\nsha256={digest}\n"
        f"input_template={source_input}\nreference_observation={source_observation}\n"
        f"generator={GENERATOR}\nwalltime_seconds={WALLTIME_SECONDS}\n"
        f"md_residue={arguments.md_residue if arguments.md_residue is not None else 'from input template'}\n"
    )

    template = source_input.read_text()
    initial_actions = None
    rows = ["steps\tdelta_H\tplaquette_1\tplaquette_2\tchange_1\tchange_2\tlog"]
    previous_plaquettes = reference_plaquettes
    cache = None
    for step in steps:
        directory = output / f"steps_{step}"
        directory.mkdir()
        shutil.copy2(source_conf, directory / "conf")
        shutil.copy2(source_settings, directory / "nissa_config")
        if cache is not None:
            shutil.copy2(cache, directory / "autoTunedKernelInfo.snf")
        settings = {
            "NTrajTot": target_trajectory,
            "SkipMetro": target_trajectory,
            "NSteps": step,
            "Walltime": WALLTIME_SECONDS,
            "StoreEach": 0,
            "StoreRunning": 1,
        }
        if arguments.md_residue is not None:
            settings["MdResidue"] = format(arguments.md_residue, ".17g")
        (directory / "input").write_text(input_with_settings(template, settings))
        print(f"Running {step} steps", flush=True)
        with (directory / "run.log").open("w") as log:
            completed = subprocess.run(
                ["mpirun", "-np", "1", str(GENERATOR), "input"],
                cwd=directory,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=False,
            )
        if completed.returncode != 0:
            raise RuntimeError(f"{step} steps failed with exit status {completed.returncode}; see {directory / 'run.log'}")
        actions, delta, plaquettes = read_result(directory, target_trajectory)
        if initial_actions is None:
            initial_actions = actions[:3]
        elif any(not math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-8)
                 for a, b in zip(initial_actions, actions[:3])):
            raise RuntimeError(f"Initial actions differ at {step} steps; see {directory / 'run.log'}")
        changes = tuple(current - previous for current, previous in zip(plaquettes, previous_plaquettes))
        rows.append(
            f"{step}\t{delta:.12g}\t{plaquettes[0]:.16g}\t{plaquettes[1]:.16g}"
            f"\t{changes[0]:+.9g}\t{changes[1]:+.9g}\t{directory / 'run.log'}"
        )
        (output / "summary.tsv").write_text("\n".join(rows) + "\n")
        print(rows[-1], flush=True)
        previous_plaquettes = plaquettes
        candidate = directory / "autoTunedKernelInfo.snf"
        if candidate.is_file():
            cache = candidate

    print(f"Completed {len(steps)} trajectories; summary: {output / 'summary.tsv'}", flush=True)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, RuntimeError) as error:
        print(f"compare_steps: {error}", file=sys.stderr)
        sys.exit(1)
