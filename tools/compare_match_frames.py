"""Compare recorded gameplay frame times for the same scripted match on two engines."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys


def frame_times(transcript, prefix, log):
    samples = [float(x) for x in re.findall(rf"^{prefix}\s+([0-9.eE+-]+)\s*$",
                                            transcript, re.MULTILINE)]
    if len(samples) < 120 or not all(math.isfinite(x) and x > 0 for x in samples):
        raise ValueError(f"invalid {prefix} samples in {log} (count {len(samples)})")
    return {"frames": len(samples), "median": statistics.median(samples),
            "p95": sorted(samples)[math.ceil(len(samples) * .95) - 1]}


def run(side, engine, binary, log):
    lan = binary.name == "lan"
    with log.open("w") as output:
        result = subprocess.run([str(binary), "pair" if lan else "--physics=auto"], cwd=engine,
                                env={**os.environ, "FPS_FIREFIGHT_SAVE": ""},
                                stdout=output, stderr=subprocess.STDOUT, timeout=600)
    if result.returncode not in (0, 3):
        raise RuntimeError(f"{binary.name} exited with {result.returncode}, see {log}")
    transcript = log.read_text()
    marker = "REFERENCE classic="
    if side == "candidate":
        marker = "AMR result=PASS" if result.returncode == 0 else "AMR result=FAIL"
    if marker not in transcript or (side == "baseline" and result.returncode != 0):
        raise RuntimeError(f"missing expected {side} physics result in {log}")
    prefixes = {"lan-host": "LAN_FRAME_MS host", "lan-client": "LAN_FRAME_MS client"} if lan else {binary.name: "FRAME_MS"}
    return {key: {"coverPassed": result.returncode == 0, **frame_times(transcript, prefix, log)}
            for key, prefix in prefixes.items()}


def summarize(trials):
    if len({r["frames"] for rows in trials.values() for r in rows}) != 1:
        raise ValueError("unequal frame counts between runs")
    metrics = {}
    for key in ("median", "p95"):
        baseline, candidate = (statistics.median(r[key] for r in trials[side]) for side in ("baseline", "candidate"))
        metrics[key] = {"baselineMs": baseline, "candidateMs": candidate,
                        "changePercent": 100 * (candidate / baseline - 1)}
    return {"trials": trials, "metrics": metrics,
            "withinBudget": all(m["changePercent"] <= 10.0 for m in metrics.values())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for side in ("baseline", "candidate"):
        parser.add_argument("--" + side + "-root", required=True, type=Path)
        parser.add_argument("--" + side + "-bin", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--pairs", default=5, type=int)
    parser.add_argument("--mode", nargs="+", choices=("firefight", "versus", "lan"),
                        default=("firefight", "versus", "lan"))
    args = parser.parse_args()
    if args.pairs < 1:
        parser.error("--pairs must be positive")
    args.output.mkdir(parents=True)
    engines = {side: (getattr(args, side + "_root").resolve(), getattr(args, side + "_bin").resolve())
               for side in ("baseline", "candidate")}
    matches = {}
    passed = True
    for mode in args.mode:
        trials = {}
        for i in range(args.pairs):
            for side in (list(engines) if i % 2 == 0 else list(reversed(engines))):
                root, binaries = engines[side]
                rows = run(side, root, binaries / mode, args.output / f"{mode}-{i+1}-{side}.log")
                for key, row in rows.items():
                    trials.setdefault(key, {"baseline": [], "candidate": []})[side].append(row)
                    print(key, i + 1, side, row, flush=True)
                    passed &= row["coverPassed"]
        for key, sides in trials.items():
            matches[key] = summarize(sides)
            passed &= matches[key]["withinBudget"]
        (args.output / "summary.json").write_text(json.dumps(matches, indent=2) + "\n")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
