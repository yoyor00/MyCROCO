#!/usr/bin/env python3
"""Fail if the focused MPI GPU job did not build, run and compare its cases.

BENCH's contains_false() only notices a step whose status is False, so it exits
successfully when an expected entry is absent (skipped) or a step is still None
(e.g. a reference-variant check, or check_outputs: []).  This script therefore
requires every expected CPU/GPU step to be present and True.  It also requires
-acc=gpu to appear on a real compile line in jobcomp.log, which nothing else
checks.  A missing status_report.json is an error: without it coverage cannot
be proven.
"""

import argparse
import json
from pathlib import Path
import re
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("case")
    parser.add_argument("ranks", type=int)
    args = parser.parse_args()

    report_file = args.results / "status_report.json"
    try:
        report = json.loads(report_file.read_text())
    except (OSError, ValueError) as exc:
        print(f"ERROR: cannot read {report_file}: {exc}", file=sys.stderr)
        return 1

    failures = []
    for variant, steps in (
        (f"mpi-nvfortran-{args.ranks}", ("build", "run")),
        (f"mpi-nvfortran-gpu-{args.ranks}", ("build", "run", "check")),
    ):
        key = f"{args.case}-{variant}"
        entry = report.get(key, {})
        if entry.get("case") != args.case or entry.get("variant") != variant:
            failures.append(f"missing expected case/variant {key}")
            continue
        for step in steps:
            status = entry.get("status", {}).get(step, {}).get("status")
            if status is not True:
                failures.append(f"{key} {step}: expected True, got {status!r}")

    gpu_log = args.results / args.case / f"mpi-nvfortran-gpu-{args.ranks}" / "jobcomp.log"
    try:
        compiler_output = gpu_log.read_text(errors="replace")
        if not re.search(
            r"^\S*(?:mpif90|nvfortran)\s+[^\n]*(?<!\S)-c(?:\s|$)"
            r"[^\n]*(?<!\S)-acc=gpu(?:\s|$)",
            compiler_output,
            re.MULTILINE,
        ):
            failures.append(f"no GPU compiler command with -acc=gpu in {gpu_log}")
    except OSError as exc:
        failures.append(f"cannot read GPU build log {gpu_log}: {exc}")

    if failures:
        for failure in failures:
            print(f"ERROR: {failure}", file=sys.stderr)
        return 1
    print(f"Verified MPI CPU/GPU build, run and comparison for {args.case} ({args.ranks} ranks)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
