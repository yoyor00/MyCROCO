#!/usr/bin/env python3
"""Run stage scripts in order on one preprocessed Fortran file.

Makedefs calls this once per file, after cpp (and before mpc, which drops
comments):

  compile_stages.py [--fixed-form] --stage-script NAME ... INPUT [OUTPUT]

NAME is a script in the stage_scripts/ directory next to this file; the
scripts run in the order given.  A stage script defines
apply(text, fixed_form=False, source="<input>") -> text.

--fixed-form marks fixed-form source.  Without --stage-script the file is
copied.  OUTPUT defaults to INPUT.
"""

import argparse
import importlib.util
import sys
from pathlib import Path

STAGE_DIR = Path(__file__).resolve().parent / "stage_scripts"


def load_stage(name):
    path = STAGE_DIR / name
    if not path.is_file():
        raise SystemExit("compile_stages.py: no stage script {0}".format(path))
    spec = importlib.util.spec_from_file_location(path.stem, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--fixed-form", action="store_true")
    parser.add_argument(
        "--stage-script", action="append", default=[], metavar="NAME",
        help="stage script in stage_scripts/, repeat in run order",
    )
    parser.add_argument("input", type=Path, metavar="INPUT")
    parser.add_argument("output", type=Path, nargs="?", metavar="OUTPUT")
    args = parser.parse_args(argv)

    # surrogateescape keeps bytes that are not UTF-8 unchanged
    text = args.input.read_text(encoding="utf-8", errors="surrogateescape")
    for name in args.stage_script:
        stage = load_stage(name)
        try:
            text = stage.apply(text, fixed_form=args.fixed_form, source=str(args.input))
        except Exception as exc:
            print("compile_stages.py: {0}: {1}".format(name, exc), file=sys.stderr)
            return 1
    (args.output or args.input).write_text(text, encoding="utf-8", errors="surrogateescape")
    return 0


if __name__ == "__main__":
    sys.exit(main())
