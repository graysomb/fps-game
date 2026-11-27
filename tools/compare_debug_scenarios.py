#!/usr/bin/env python3
"""Compare debug scenarios and paired physics timings for two game builds."""

import argparse
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
SCENARIO = re.compile(r'^\s*\{ "([\w-]+)", "[^"]*", debug_setup_\w+, (\d+), \d+ \}', re.M)
STEP_OVERRIDES = {
    "dynamic-freefall": 120,
    "falling-pillar-sleep": 1250,
    "three-leg-cut-platform": 1100,
    "pillar-impact-drift": 360,
    "sleep-snap-no-rebuild": 1100,
}
OUTCOMES = ("unverified", "regression", "changed failure", "improved", "same failure", "passed")


def registry(source):
    scenario_file = (source / "debug_harness.inc").read_text()
    return {name: STEP_OVERRIDES.get(name, int(steps))
            for name, steps in SCENARIO.findall(scenario_file)}


def read_report(directory, scenario, backend, steps):
    path = directory / "report.json"
    try:
        report = json.loads(path.read_text())
        if (report["scenario"], report["requestedBackend"], report["steps"]) != (scenario, backend, steps):
            raise ValueError("unexpected scenario, requested backend, or step count")
        if report["activeBackend"] != backend:
            raise ValueError(f"backend fallback to {report['activeBackend']}")
        if type(report["passed"]) is not bool or type(report["failures"]) is not list:
            raise ValueError("invalid outcome fields")
    except (OSError, ValueError, KeyError, TypeError) as error:
        return None, f"{path}: {error}"
    return report, None


def run(source, binary, directory, scenario, backend, steps, cube, pbf, timeout, stress=False):
    directory.mkdir()
    args = [str(binary), f"--physics={backend}", f"--debug-scenario={scenario}",
            f"--debug-output={directory}"]
    # Defaults below 60 can be selected by the registry only.
    if steps >= 60:
        args.append(f"--debug-steps={steps}")
    if scenario == "pbf-scaling":
        args.extend((f"--debug-pbf-side={pbf}", "--debug-capture-steps=0"))
    if stress and scenario == "cube-stress":
        args.append("--debug-capture-steps=15,30,45,60")
    if stress and backend.startswith("gpu"):
        args.append("--gpu-transfer-stats")
    env = {**os.environ, "FPS_CUBE_SIZE": str(cube)}
    started = time.monotonic()
    with (directory / "run.log").open("w") as log:
        log.write(f"cwd={source} FPS_CUBE_SIZE={cube} {args!r}\n")
        log.flush()
        try:
            result = subprocess.run(args, cwd=source, env=env, stdout=log,
                                    stderr=subprocess.STDOUT, timeout=timeout)
        except (OSError, subprocess.TimeoutExpired) as error:
            return None, str(error), None
    wall_ms = (time.monotonic() - started) * 1000
    report, error = read_report(directory, scenario, backend, steps)
    if report and (result.returncode == 0) != report["passed"]:
        return None, f"exit code {result.returncode} contradicts the report", wall_ms
    return report, error, wall_ms


def outcome(baseline, candidate):
    if baseline is None or candidate is None:
        return "unverified"
    if baseline["passed"]:
        return "passed" if candidate["passed"] else "regression"
    if candidate["passed"]:
        return "improved"
    if baseline["failures"] == candidate["failures"]:
        return "same failure"
    return "changed failure"


def compare_suite(args, scenarios):
    rows = []
    for name, steps in scenarios.items():
        if args.baseline_artifacts:
            baseline, baseline_error = read_report(args.baseline_artifacts / name, name,
                                                   args.backend, steps)
        else:
            baseline, baseline_error, _ = run(
                args.baseline_source, args.baseline_binary, args.output / f"{name}-baseline",
                name, args.backend, steps, args.cube, args.pbf, args.timeout)
        candidate, candidate_error, _ = run(
            args.candidate_source, args.candidate_binary, args.output / name,
            name, args.backend, steps, args.cube, args.pbf, args.timeout)
        status = outcome(baseline, candidate)
        changed_checks = {
            key: [baseline[key], candidate[key]]
            for key in baseline.keys() & candidate.keys()
            if type(baseline[key]) is bool and type(candidate[key]) is bool
            and baseline[key] != candidate[key]
        } if baseline and candidate else {}
        rows.append({
            "scenario": name, "steps": steps, "status": status,
            "baselineFailures": baseline["failures"] if baseline else None,
            "candidateFailures": candidate["failures"] if candidate else None,
            "baselineError": baseline_error, "candidateError": candidate_error,
            "changedChecks": changed_checks,
        })
        print(f"{name:32} {status}", flush=True)
    totals = {status: sum(row["status"] == status for row in rows) for status in OUTCOMES}
    print("  ".join(f"{status}={total}" for status, total in totals.items()))
    return {"totals": totals, "scenarios": rows}, any(totals[status] for status in OUTCOMES[:3])


def measured_work(report, scenario, size):
    if scenario == "cube-stress":
        samples = [sample for sample in report["samples"] if sample["step"] in (15, 30, 45, 60)]
        if ([sample["step"] for sample in samples] != [15, 30, 45, 60] or
                any(sample["taggedDynamic"] != size ** 3 or sample["simParticles"] <= 0
                    for sample in samples)):
            raise ValueError("cube samples missed expected step or workload")
        return {
            "physicsMs": statistics.median(sample["physicsStepMs"] for sample in samples),
            "simParticles": [sample["simParticles"] for sample in samples],
            "stepSamples": samples,
        }
    benchmark = report["benchmark"]
    if (not benchmark["enabled"] or benchmark["measuredSteps"] <= 0 or
            benchmark["fluidParticles"] != 8 * size ** 3):
        raise ValueError("PBF benchmark missed expected workload")
    return {"physicsMs": benchmark["averagePhysicsMs"],
            "frameMs": benchmark["averageFrameMs"], "benchmark": benchmark}


def stats(numbers):
    return {"median": statistics.median(numbers), "min": min(numbers), "max": max(numbers)}


def compare_stress(args):
    results = {}
    target = (args.baseline_source, args.baseline_binary)
    candidate = (args.candidate_source, args.candidate_binary)
    stress_cases = [("cube-stress", side) for side in args.cube_sides] + [
        ("pbf-scaling", side) for side in args.pbf_sides]
    incomplete = False
    for scenario, size in stress_cases:
        name = f"{scenario}-{size}"
        runs = {"baseline": [], "candidate": []}
        for repetition in range(1, args.runs + 1):
            order = (("baseline", target), ("candidate", candidate))
            if repetition % 2 == 0:
                order = tuple(reversed(order))
            for side, (source, binary) in order:
                label = f"{name}-{repetition}-{side}"
                report, error, wall_ms = run(
                    source, binary, args.output / label, scenario, args.backend,
                    60 if scenario == "cube-stress" else 120, size, size, args.timeout, stress=True)
                row = {"run": repetition, "wallMs": wall_ms, "error": error}
                if report and args.backend.startswith("gpu"):
                    row["gpuTransfer"] = [
                        line for line in (args.output / label / "run.log").read_text().splitlines()
                        if line.startswith("gpu-transfer ")
                    ]
                if report and report["passed"]:
                    try:
                        work = measured_work(report, scenario, size)
                        if not math.isfinite(work["physicsMs"]) or work["physicsMs"] <= 0:
                            raise ValueError("missing positive physics timing")
                        row.update(work)
                    except (KeyError, ValueError, TypeError) as error:
                        row["error"] = str(error)
                elif report:
                    row["error"] = report["failures"]
                runs[side].append(row)
                print(f"{label:36} {row.get('physicsMs', row['error'])}", flush=True)
        summary = {}
        if all(row["error"] is None and "physicsMs" in row for rows in runs.values() for row in rows):
            for side, rows in runs.items():
                summary[side] = {key: stats([row[key] for row in rows])
                                 for key in ("physicsMs", "frameMs", "wallMs") if key in rows[0]}
            baseline_ms = summary["baseline"]["physicsMs"]["median"]
            candidate_ms = summary["candidate"]["physicsMs"]["median"]
            delta = 100 * (candidate_ms / baseline_ms - 1)
            summary["physicsChangePercent"] = delta
            if args.max_regression_percent is not None:
                summary["withinBudget"] = delta <= args.max_regression_percent
                incomplete |= not summary["withinBudget"]
            print(f"{name} median physics ms {baseline_ms:.3f} to {candidate_ms:.3f} "
                  f"({delta:+.1f}%)", flush=True)
        else:
            incomplete = True
        results[name] = {"summary": summary, "runs": runs}
    return {"stress": results}, incomplete


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("suite", "stress"))
    parser.add_argument("--baseline-source", type=Path, required=True)
    parser.add_argument("--baseline-binary", type=Path)
    parser.add_argument("--baseline-artifacts", type=Path, help="Reuse suite reports in scenario-named subdirectories")
    parser.add_argument("--candidate-source", type=Path, default=ROOT)
    parser.add_argument("--candidate-binary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="New directory for reports and summary.json")
    parser.add_argument("--backend", default="gpu-metal")
    parser.add_argument("--scenario", action="append", help="Limit the suite to selected baseline scenarios")
    parser.add_argument("--timeout", type=int, default=1200, help="Seconds allowed per game process")
    parser.add_argument("--cube", type=int, choices=range(2, 51), metavar="2..50", default=16)
    parser.add_argument("--pbf", type=int, choices=range(1, 26), metavar="1..25", default=8)
    parser.add_argument("--runs", type=int, default=5, help="Repetitions per build and stress size")
    parser.add_argument("--cube-sides", type=int, nargs="*", default=[16, 24])
    parser.add_argument("--pbf-sides", type=int, nargs="*", default=[8, 12])
    parser.add_argument("--max-regression-percent", type=float,
                        help="Fail stress runs if a fixture's median physics time exceeds this increase")
    args = parser.parse_args()
    if args.max_regression_percent is not None and (
            args.mode != "stress" or not math.isfinite(args.max_regression_percent)
            or args.max_regression_percent < 0):
        parser.error("--max-regression-percent requires stress mode and a finite nonnegative value")
    if args.timeout < 1 or args.runs < 1:
        parser.error("--timeout and --runs must be positive")
    if any(not 2 <= side <= 50 for side in args.cube_sides) or any(
        not 1 <= side <= 25 for side in args.pbf_sides
    ):
        parser.error("cube sides must be 2..50 and PBF sides must be 1..25")
    if len(set(args.cube_sides)) != len(args.cube_sides) or len(set(args.pbf_sides)) != len(args.pbf_sides):
        parser.error("stress sizes must be unique")
    if args.mode == "stress" and not (args.cube_sides or args.pbf_sides):
        parser.error("at least one stress size is required")
    if not args.baseline_binary and (args.mode == "stress" or not args.baseline_artifacts):
        parser.error("--baseline-binary is required without reusable suite reports")
    for name in ("baseline_source", "candidate_source", "baseline_binary", "candidate_binary",
                 "baseline_artifacts", "output"):
        path = getattr(args, name)
        if path:
            setattr(args, name, path.resolve())

    if args.mode == "suite":
        scenarios = registry(args.baseline_source)
        if not scenarios:
            parser.error("no scenarios found in the baseline registry")
        if args.scenario:
            unknown = set(args.scenario) - scenarios.keys()
            if unknown:
                parser.error(f"unknown baseline scenarios {', '.join(sorted(unknown))}")
            scenarios = {name: scenarios[name] for name in args.scenario}
    args.output.mkdir(parents=True)
    load_start = os.getloadavg() if hasattr(os, "getloadavg") else None
    result, failed = compare_suite(args, scenarios) if args.mode == "suite" else compare_stress(args)
    (args.output / "summary.json").write_text(json.dumps({
        "backend": args.backend, "cpuCount": os.cpu_count(), "initialLoadAverage": load_start, **result,
    }, indent=2) + "\n")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
