#!/usr/bin/env python3
"""Inject ``use math_bit_identical`` into Fortran program units.

The pure-Fortran math module in ``OCEAN/math_bit_identical.F90`` exports
``sin``, ``cos``, ..., ``pow`` as module procedures.  A program unit only picks
them up (instead of the compiler intrinsics) when it carries

    use math_bit_identical

This tool inserts that statement directly after every ``subroutine`` and
``function`` statement -- and after every ``program`` statement -- even when
the unit does not call any transcendental function.  Inserting it everywhere
keeps the sources uniform: adding a ``sin`` call later needs no extra edit.

Rules
-----
* The statement is placed immediately after the unit statement, so it is
  always in the specification part and before any ``implicit none``.
* A unit that already has ``use math_bit_identical`` is left untouched
  (the tool is idempotent).
* ``interface`` / ``abstract interface`` bodies are skipped: they only
  declare procedures, they have no specification part of their own.
* The file defining the library module is skipped, so the library never uses
  itself or creates a circular module dependency.
* Continuation lines are honoured; the statement is inserted after the last
  line of a continued unit statement.
* Function statements carrying a type specification (``REAL(KIND=rsh)
  FUNCTION f()``, ``INTEGER*4 FUNCTION``, ``CHARACTER(len=*) FUNCTION``,
  ``TYPE(t) FUNCTION``, in any order with ``pure``/``elemental``/...) are
  recognised like plain ones.
* A bare ``end`` closes a unit as well (common in fixed-form sources);
  ``end if``/``end do``/``end type``/... do not.

Usage
-----
    ./inject_math_bit_identical.py SRC [SRC ...]
    ./inject_math_bit_identical.py --fixed-form SRC [SRC ...]
    ./inject_math_bit_identical.py --check SRC [SRC ...]
    ./inject_math_bit_identical.py --dry-run SRC [SRC ...]

``SRC`` may be a file or a directory (searched recursively for Fortran
sources).  ``--check`` exits non-zero if any file would change, which makes
it usable as a CI gate.
"""

from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

USE_STMT = "use math_bit_identical"
LIBRARY_MODULES = {"math_bit_identical"}

FORTRAN_SUFFIXES = {".f", ".for", ".f77", ".f90", ".f95", ".f03", ".f08",
                    ".F", ".FOR", ".F77", ".F90", ".F95", ".F03", ".F08"}

# A function statement may carry a type specification, in any order with the
# attribute keywords: 'REAL(KIND=rsh) FUNCTION f()', 'INTEGER*4 FUNCTION g()',
# 'CHARACTER(len=*) FUNCTION h()', 'TYPE(t) FUNCTION i()', 'PURE REAL
# FUNCTION j()'.  Missing these left the unit without its 'use' statement
# (and made the 'end function' below close the enclosing unit too early).
_TYPE_SPEC = (
    r"(?:double\s+precision|real|integer|logical|complex|character"
    r"|type\s*\([^)]*\)|class\s*\([^)]*\))"
    r"(?:\s*\([^)]*\)|\s*\*\s*(?:[0-9]+|\([^)]*\)))?"
)
_PREFIX_ITEM = (
    r"(?:(?:pure|impure|elemental|recursive|non_recursive|module)\b|"
    + _TYPE_SPEC
    + r")"
)
PREFIXES = r"(?:" + _PREFIX_ITEM + r"\s+)*"
UNIT_START_RE = re.compile(
    r"^(?P<indent>\s*)" + PREFIXES + r"(?P<kind>subroutine|function|program)\b",
    re.IGNORECASE,
)
END_UNIT_RE = re.compile(
    r"^\s*end\s*(?:subroutine|function|program)?\s*(?:\w+)?\s*$",
    re.IGNORECASE,
)
# 'end' on its own also closes a unit (common in fixed-form sources), but
# 'end if'/'end do'/'end type'/... must not: only a bare 'end' or one followed
# by a unit kind is accepted.
END_NAMED_RE = re.compile(
    r"^\s*end\s*(?:(?P<kind>subroutine|function|program)\b|$)", re.IGNORECASE
)
INTERFACE_START_RE = re.compile(
    r"^\s*(?:abstract\s+)?interface\b", re.IGNORECASE
)
INTERFACE_END_RE = re.compile(r"^\s*end\s*interface\b", re.IGNORECASE)
MODULE_STMT_RE = re.compile(
    r"^\s*module\s+(?P<name>\w+)\s*$", re.IGNORECASE
)
CONTINUATION_RE = re.compile(r"&\s*$")


def strip_comment(line: str) -> str:
    """Return the code part of a Fortran line (comments removed)."""
    in_string = None
    out = []
    i = 0
    while i < len(line):
        ch = line[i]
        if in_string:
            out.append(ch)
            if ch == in_string:
                in_string = None
        elif ch in ("'", '"'):
            in_string = ch
            out.append(ch)
        elif ch == "!":
            break
        else:
            out.append(ch)
        i += 1
    return "".join(out)


def is_preprocessor(line: str) -> bool:
    return line.lstrip().startswith("#")


def find_matching_end(lines: list[str], start: int) -> int:
    """Index of the ``end`` line that closes the unit starting at *start*."""
    depth = 0
    for i in range(start, len(lines)):
        code = strip_comment(lines[i])
        if is_preprocessor(code) or not code.strip():
            continue
        if UNIT_START_RE.match(code):
            depth += 1
        elif END_NAMED_RE.match(code):
            depth -= 1
            if depth == 0:
                return i
    return len(lines) - 1


def _fixed_form_comment(line: str) -> bool:
    """True for a fixed-form whole-line comment or a blank line."""
    return not line.strip() or line[0] in "cC*!"


def statement_end(lines: list[str], start: int, fixed_form: bool = False) -> int:
    """Index of the last physical line of the statement starting at *start*.

    Free-form continuations are marked by a trailing ``&``.  Fixed-form
    sources use a non-blank, non-zero character in column 6 instead, and
    comments may be interspersed between the continuation lines.  The build
    system passes ``--fixed-form`` for ``.F`` sources so both styles are
    handled correctly (without it, ``use`` would be inserted in the middle of
    a continued ``subroutine`` statement).
    """
    i = start
    while i < len(lines) - 1:
        if fixed_form:
            # Find the next non-comment, non-blank line.  In fixed form a
            # comment line may sit between two physical lines of one
            # statement.
            j = i + 1
            while j < len(lines) and _fixed_form_comment(lines[j]):
                j += 1
            if j >= len(lines):
                break
            nxt = lines[j]
            if is_preprocessor(nxt):
                break
            continued = len(nxt) > 5 and nxt[5] not in " 0"
            # Accept the trailing-& extension too; some .F files use it.
            if not continued:
                continued = bool(CONTINUATION_RE.search(strip_comment(lines[i]).rstrip()))
            if not continued:
                break
            i = j
        else:
            code = strip_comment(lines[i]).rstrip()
            if not CONTINUATION_RE.search(code):
                break
            i += 1
    return i


def defines_library_module(lines: list[str]) -> bool:
    """Avoid injecting into the math module or one of its dependencies."""
    for line in lines:
        m = MODULE_STMT_RE.match(strip_comment(line))
        if m and m.group("name").lower() in LIBRARY_MODULES:
            return True
    return False


def inject_text(text: str, fixed_form: bool = False) -> tuple[str, list[int]]:
    """Return (new_text, inserted_line_numbers)."""
    lines = text.splitlines(keepends=True)
    newline = "\r\n" if lines and lines[0].endswith("\r\n") else "\n"

    if defines_library_module(lines):
        return text, []

    insertions: dict[int, str] = {}
    interface_depth = 0
    i = 0
    while i < len(lines):
        code = strip_comment(lines[i])
        stripped = code.strip()

        if INTERFACE_START_RE.match(code):
            interface_depth += 1
            i += 1
            continue
        if INTERFACE_END_RE.match(code):
            interface_depth = max(0, interface_depth - 1)
            i += 1
            continue

        if interface_depth == 0 and UNIT_START_RE.match(code):
            last = statement_end(lines, i, fixed_form=fixed_form)
            end = find_matching_end(lines, i)
            body = "\n".join(
                strip_comment(l).strip().lower() for l in lines[i:end]
            )
            already = USE_STMT in body
            if not already:
                if fixed_form:
                    # Fixed-form statements start in column 7; anything in
                    # columns 1-6 would be read as a label/continuation field.
                    # A continuation may be indented differently from its first
                    # line, so never copy that indentation.
                    insertions[last] = f"      {USE_STMT}{newline}"
                else:
                    indent = UNIT_START_RE.match(code).group("indent")
                    insertions[last] = f"{indent}  {USE_STMT}{newline}"
            i = last + 1
            continue
        i += 1

    if not insertions:
        return text, []

    out: list[str] = []
    inserted_at: list[int] = []
    # Number of statements already emitted, so the reported line numbers refer
    # to the *output* file (they are printed by --dry-run).
    shift = 0
    for idx, line in enumerate(lines):
        out.append(line)
        if idx in insertions:
            if not line.endswith(("\n", "\r")):
                out[-1] = line + newline
            out.append(insertions[idx])
            inserted_at.append(idx + 2 + shift)
            shift += 1
    return "".join(out), inserted_at


def collect_files(paths: list[str]) -> list[Path]:
    files: list[Path] = []
    for raw in paths:
        p = Path(raw)
        if p.is_dir():
            for root, dirs, names in os.walk(p):
                dirs[:] = sorted(d for d in dirs if d != ".git")
                for name in sorted(names):
                    if Path(name).suffix in FORTRAN_SUFFIXES:
                        files.append(Path(root) / name)
        elif p.is_file():
            files.append(p)
        else:
            print(f"warning: {p}: no such file or directory", file=sys.stderr)
    return files


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Inject 'use math_bit_identical' into Fortran units."
    )
    parser.add_argument("paths", nargs="+", help="Fortran file or directory")
    parser.add_argument("--check", action="store_true",
                        help="do not write; exit 1 if any file would change")
    parser.add_argument("--dry-run", action="store_true",
                        help="print the changes without writing them")
    parser.add_argument("--fixed-form", action="store_true",
                        help="honour fixed-form column-6 continuation lines "
                        "(use for .F sources)")
    parser.add_argument("-q", "--quiet", action="store_true",
                        help="only report modified files")
    args = parser.parse_args(argv)

    files = collect_files(args.paths)
    if not files:
        print("error: no Fortran sources found", file=sys.stderr)
        return 2

    changed = 0
    for path in files:
        # Some CROCO sources are Latin-1/ASCII rather than UTF-8 (a degree
        # sign in PISCES/SED, for example).  Preserve every byte.
        text = path.read_text(encoding="utf-8", errors="surrogateescape")
        new_text, inserted = inject_text(text, fixed_form=args.fixed_form)
        if new_text == text:
            if not args.quiet:
                print(f"unchanged: {path}")
            continue
        changed += 1
        print(f"modified: {path} ({len(inserted)} statement(s))")
        if args.dry_run:
            for lineno in inserted:
                print(f"  +{lineno}: {USE_STMT}")
        elif not args.check:
            path.write_text(new_text, encoding="utf-8", errors="surrogateescape")

    if args.check and changed:
        print(f"error: {changed} file(s) need '{USE_STMT}'", file=sys.stderr)
        return 1
    if args.dry_run:
        print(f"{changed} file(s) would change")
    else:
        print(f"{changed} file(s) changed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
