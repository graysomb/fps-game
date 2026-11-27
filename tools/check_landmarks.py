#!/usr/bin/env python3
"""Run the ten playable landmark stability scenarios and retain their evidence."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
LANDMARKS = "castle bridge skyscraper house dome pantheon aqueduct spire colossus pyramid".split()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="Game executable with the debug harness")
    parser.add_argument("--backend", default="gpu-metal", choices=["gpu-metal", "cpu-st", "cpu-mt", "gpu-gl43"])
    parser.add_argument("--output", type=Path, default=ROOT / ".build" / "landmarks")
    parser.add_argument("--only", choices=LANDMARKS, nargs="+", help="Rerun individual designs")
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    args.output.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix="stability-", dir=args.output.resolve()))
    print(f"Reports and captures in {run}", flush=True)
    results = {}
    for name in args.only or LANDMARKS:
        scene = f"landmark-{name}"
        folder = run / name
        folder.mkdir()
        command = [str(binary), f"--physics={args.backend}", f"--debug-scenario={scene}",
                   "--debug-steps=600", "--debug-capture-steps=0,600", f"--debug-output={folder}"]
        with (folder / "run.log").open("w") as log:
            status = subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
        try:
            report = json.loads((folder / "report.json").read_text())
            m = report["landmark"]
            intact = (m["authoredCells"] == m["activatedCells"] > 0 and m["initialGlueFaces"] > 0
                      and m["awakeFrames"] > 0 and m["routeM"] > 0
                      and all(m[key] == 0 for key in ("leafBreaks", "parentBreaks", "glueBreaks"))
                      and (name != "bridge" or m["deckCrossingM"] > 0))
            ok = (intact and status.returncode == 0 and report["scenario"] == scene and report["passed"] is True
                  and report["activeBackend"] == args.backend and report["steps"] == 600
                  and abs(report["steps"] * report["fixedDt"] - 10.0) < 0.0001
                  and not report["fallback"] and not report["failures"])
            results[name] = dict(passed=ok, measurements=m, failures=report["failures"])
        except (OSError, KeyError, ValueError) as error:
            results[name] = dict(passed=False, error=str(error), exitCode=status.returncode)
        print(f"{name:12} {'PASS' if results[name]['passed'] else 'FAIL'}", flush=True)
    (run / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    return int(any(not result["passed"] for result in results.values()))


if __name__ == "__main__":
    sys.exit(main())
