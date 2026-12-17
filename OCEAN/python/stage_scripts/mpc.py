#!/usr/bin/env python3
"""Run the CROCO mpc preprocessor as a build stage.

The input is read fully before mpc is launched so that ``-i`` and ``-o`` may
name the same file and the byte stream matches the former stdin-to-stdout
pipeline.  The executable defaults to ``./mpc`` in the build directory and
can be overridden with the ``CROCO_MPC`` environment variable.

Usage::

    python3 mpc.py [--fixed-form] -i INPUT -o OUTPUT
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path


def run_mpc(input_path: Path, output_path: Path) -> int:
    try:
        data = input_path.read_bytes()
    except OSError as exc:
        print(f"mpc.py: cannot read {input_path}: {exc}", file=sys.stderr)
        return 1

    executable = os.environ.get("CROCO_MPC") or "./mpc"
    try:
        result = subprocess.run(
            [executable],
            input=data,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
    except OSError as exc:
        print(f"mpc.py: cannot run {executable}: {exc}", file=sys.stderr)
        return 1

    if result.stderr:
        sys.stderr.buffer.write(result.stderr)
        sys.stderr.flush()

    if result.returncode != 0:
        if result.returncode < 0:
            signal_number = -result.returncode
            print(
                f"mpc.py: {executable} terminated by signal {signal_number}",
                file=sys.stderr,
            )
            return 128 + signal_number
        print(
            f"mpc.py: {executable} failed with exit status {result.returncode}",
            file=sys.stderr,
        )
        return result.returncode

    try:
        output_path.write_bytes(result.stdout)
    except OSError as exc:
        print(f"mpc.py: cannot write {output_path}: {exc}", file=sys.stderr)
        return 1
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run mpc on a Fortran source file."
    )
    parser.add_argument("--fixed-form", action="store_true",
                        help="accepted for the common stage-script convention")
    parser.add_argument("-i", dest="input", type=Path, required=True, metavar="INPUT")
    parser.add_argument("-o", dest="output", type=Path, required=True, metavar="OUTPUT")
    args = parser.parse_args(argv)
    return run_mpc(args.input, args.output)


if __name__ == "__main__":
    raise SystemExit(main())
