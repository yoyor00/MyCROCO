#!/usr/bin/env python3
"""Run stage scripts in order on one preprocessed Fortran file.

Usage:
  compile_stages.py [--fixed-form] [--no-clean] --stage-script NAME ... -i INPUT -o OUTPUT

NAME is a script in stage_scripts/ next to this file, or a path if it
contains '/'.  Scripts run in order as NAME [--fixed-form] -i IN -o OUT.
Without --stage-script, INPUT is copied to OUTPUT.  After success, INPUT is
removed unless it is OUTPUT or --no-clean is given.
"""

import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

STAGE_DIR = Path(__file__).resolve().parent / "stage_scripts"


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--fixed-form", action="store_true")
    parser.add_argument(
        "--stage-script", action="append", default=[], metavar="NAME",
        help="stage script in stage_scripts/, repeat in run order",
    )
    parser.add_argument(
        "--no-clean", action="store_true", help="keep INPUT after a successful run",
    )
    parser.add_argument("-i", dest="input", type=Path, required=True, metavar="INPUT")
    parser.add_argument("-o", dest="output", type=Path, required=True, metavar="OUTPUT")
    args = parser.parse_args(argv)

    scripts = []
    for name in args.stage_script:
        path = Path(name) if "/" in name else STAGE_DIR / name
        if not path.is_file():
            raise SystemExit("compile_stages.py: no stage script {0}".format(path))
        scripts.append(path)

    if not scripts:
        if args.input.resolve() != args.output.resolve():
            shutil.copyfile(str(args.input), str(args.output))
    else:
        # Each stage reads the previous output and writes the next file.
        with tempfile.TemporaryDirectory(dir=str(args.output.resolve().parent)) as tmp:
            current = args.input
            for index, path in enumerate(scripts):
                last = index == len(scripts) - 1
                out = args.output if last else Path(tmp) / str(index)
                command = [sys.executable, str(path)]
                if args.fixed_form:
                    command.append("--fixed-form")
                command += ["-i", str(current), "-o", str(out)]
                result = subprocess.run(command)
                if result.returncode != 0:
                    return result.returncode
                current = out

    if not args.no_clean and args.input.resolve() != args.output.resolve():
        try:
            args.input.unlink()
        except FileNotFoundError:
            pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
