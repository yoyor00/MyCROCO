#!/usr/bin/env python3
"""Run the Python compile stages on one preprocessed Fortran file.

Makedefs calls this once per file, after cpp.  The selected stages always
run in this order:

  --math     insert 'use math_bit_identical' (inject_math_bit_identical.py,
             which jobcomp --bit-identical-run copies next to this script)
  --timings  convert '!$croco timings' annotations (timings_convert.py)
  --loops    rewrite DOLOOP2D/DOEXTEND loops for OpenACC (change_loops_gpu.py)

--fixed-form marks fixed-form source (for --math).  Without a stage the
file is copied.  OUTPUT defaults to INPUT.
"""

import argparse
import sys
from pathlib import Path

import change_loops_gpu
import timings_convert


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    for option in ("--fixed-form", "--math", "--timings", "--loops"):
        parser.add_argument(option, action="store_true")
    parser.add_argument("input", type=Path, metavar="INPUT")
    parser.add_argument("output", type=Path, nargs="?", metavar="OUTPUT")
    args = parser.parse_args(argv)

    # surrogateescape keeps bytes that are not UTF-8 unchanged
    text = args.input.read_text(encoding="utf-8", errors="surrogateescape")
    # Order matters: --loops adds '!$acc loop' lines, which --math would
    # take for device code.
    if args.math:
        import inject_math_bit_identical

        text = inject_math_bit_identical.inject_text(text, fixed_form=args.fixed_form)[0]
    if args.timings:
        try:
            text = timings_convert.convert_text(text, source=str(args.input))
        except timings_convert.ConversionError as exc:
            print("compile_stages.py: {0}".format(exc), file=sys.stderr)
            return 1
    if args.loops:
        text = change_loops_gpu.change_loops(text)
    (args.output or args.input).write_text(text, encoding="utf-8", errors="surrogateescape")
    return 0


if __name__ == "__main__":
    sys.exit(main())
