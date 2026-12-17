#!/usr/bin/env python3
"""Inject ``use math_bit_identical`` into Fortran program units.

The module exports sin/cos/.../pow as module procedures; a unit only picks
them up when it carries ``use math_bit_identical``, inserted directly after
every subroutine/function/program statement.  Idempotent; interface bodies and
the library module itself are skipped.

* Real-exponent ``**`` is rewritten to ``pow(base, exponent)`` inside device
  code only (``!$acc parallel|kernels|data`` blocks, ``!$acc loop`` bodies and
  ``!$acc routine`` units): on the device nvfortran's own math differs from the
  host by a few ULP, so both sides need the same code.  The host keeps the
  compiler's strength-reduced ``**``.
* Integer exponents (``x**2``) are left alone; ``x**2.gt.y`` is not ``2.``.
* Rewritten fixed-form lines are re-wrapped at column 72 with continuations.

Usage:
    ./inject_math_bit_identical.py SRC [SRC ...]
    ./inject_math_bit_identical.py --fixed-form SRC [SRC ...]
    ./inject_math_bit_identical.py --check SRC [SRC ...]
    ./inject_math_bit_identical.py --dry-run SRC [SRC ...]

``SRC`` may be a file or a directory.  ``--check`` exits non-zero if any file
would change, which makes it usable as a CI gate.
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

# Type specifications (REAL(KIND=rsh), INTEGER*4, CHARACTER(len=*), TYPE(t))
# may precede FUNCTION; missing them broke the end-function pairing.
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
# A bare 'end' closes a unit; 'end if'/'end do'/'end type' do not.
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
            # A fixed-form comment may sit between physical lines.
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


# ---------------------------------------------------------------------------
# '**' -> pow(): a real exponent is an operator, so it cannot resolve to the
# module procedure and the device would use nvfortran's math.  Device code
# only; the host keeps the faster strength-reduced '**'.  Integer exponents
# are already identical and 'x**2.gt.y' is not the real literal '2.'.
# ---------------------------------------------------------------------------

ACC_END_RE = re.compile(
    r"^\s*!\$\s*acc\s+end\s+(?:parallel|kernels|data)\b", re.IGNORECASE
)
ACC_LOOP_RE = re.compile(
    r"^\s*!\$\s*acc\s+(?:(?:parallel|kernels)\s+)?loop\b", re.IGNORECASE
)
ACC_COMPUTE_RE = re.compile(
    r"^\s*!\$\s*acc\s+(?:parallel|kernels|data)\b", re.IGNORECASE
)
ACC_ROUTINE_RE = re.compile(r"^\s*!\$\s*acc\s+routine\b", re.IGNORECASE)
DO_START_RE = re.compile(r"^\s*(?:\d+\s+)?do\b", re.IGNORECASE)
DO_END_RE = re.compile(r"^\s*(?:end\s*do|enddo)\b", re.IGNORECASE)

FIXED_LINE_LIMIT = 72
FREE_LINE_LIMIT = 132
FIXED_CONT_PREFIX = "     &"


def split_comment(line: str) -> tuple[str, str]:
    """Split a Fortran line into (code, comment), quote-aware."""
    in_string = None
    for i, ch in enumerate(line):
        if in_string:
            if ch == in_string:
                in_string = None
        elif ch in ("'", '"'):
            in_string = ch
        elif ch == "!":
            return line[:i], line[i:]
    return line, ""


_DECL_RE = re.compile(
    r"^\s*(?:\d+\s+)?"
    r"(double\s+precision|real|integer|logical|complex|character)"
    r"\s*(?:\([^)]*\)|\*\s*[A-Za-z0-9_]+)?"
    r"(?:\s*,[^:]*)?"
    r"(?:::)?\s*(.*)$",
    re.IGNORECASE,
)


def _entity_names(text: str) -> list[str]:
    """Leading identifiers of a declaration's entity list."""
    names: list[str] = []
    depth = 0
    current: list[str] = []
    parts: list[str] = []
    for ch in text:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth = max(0, depth - 1)
        if ch == "," and depth == 0:
            parts.append("".join(current))
            current = []
        else:
            current.append(ch)
    parts.append("".join(current))
    for part in parts:
        m = re.match(r"\s*([A-Za-z_]\w*)", part)
        if m:
            names.append(m.group(1).lower())
    return names


def declared_types(lines: list[str]) -> tuple[set[str], set[str]]:
    """Names declared REAL/DOUBLE PRECISION and INTEGER anywhere in the file.

    The injector runs after the preprocessor, so declarations coming from
    '#include'd headers are visible here.  A name declared integer anywhere is
    never treated as a real exponent (conservative: it would change semantics).
    """
    real: set[str] = set()
    integer: set[str] = set()
    for line in lines:
        code = split_comment(line)[0]
        m = _DECL_RE.match(code)
        if not m:
            continue
        kind = m.group(1).lower()
        names = _entity_names(m.group(2))
        if kind in ("real", "double precision"):
            real.update(names)
        elif kind == "integer":
            integer.update(names)
    return real, integer


def _is_real_expr(expr: str, real_names: set[str], int_names: set[str]) -> bool:
    """True when an exponent expression is real-valued by construction."""
    if re.search(r"(?:\d+\.\d*|\.\d+|\d+[eEdD][-+]?\d+)", expr):
        return True
    for m in re.finditer(r"[A-Za-z_]\w*", expr):
        key = m.group(0).lower()
        if key in real_names and key not in int_names:
            return True
    return False


def _parse_exponent(
    text: str, pos: int, real_names: set[str], int_names: set[str]
) -> tuple[int, str] | None:
    """Return (end, exponent text) when the exponent is real, else None."""
    n = len(text)
    i = pos
    while i < n and text[i] in " \t":
        i += 1
    if i >= n:
        return None
    ch = text[i]

    if ch == "(":
        depth = 0
        j = i
        while j < n:
            if text[j] == "(":
                depth += 1
            elif text[j] == ")":
                depth -= 1
                if depth == 0:
                    break
            j += 1
        if j >= n:
            return None
        if _is_real_expr(text[i + 1 : j], real_names, int_names):
            return j + 1, text[i : j + 1]
        return None

    if ch.isdigit() or ch == ".":
        m = re.match(r"(?:\d+\.\d*|\.\d+|\d+)(?:[eEdD][-+]?\d+)?(?:_\w+)?", text[i:])
        if not m:
            return None
        literal = m.group(0)
        end = i + len(literal)
        # 'x**2.gt.y': the literal is the integer 2 and '.gt.' is a comparison.
        if re.fullmatch(r"\d+\.", literal) and end < n and text[end].isalpha():
            return None
        if "." in literal or re.search(r"[eEdD]", literal):
            return end, literal
        return None

    if ch.isalpha() or ch == "_":
        m = re.match(r"[A-Za-z_]\w*", text[i:])
        if not m:
            return None
        name = m.group(0)
        key = name.lower()
        if key in real_names and key not in int_names:
            return i + len(name), name
        return None

    return None


# Tokenize the base from left to right: scanning backwards from a final digit
# confuses names such as cm0 with literals and splits 1.0e-3 at the minus sign.
_BASE_TOKEN_RE = re.compile(
    r"(?P<space>\s+)"
    r"|(?P<string>'(?:''|[^'])*'|\"(?:\"\"|[^\"])*\")"
    r"|(?P<number>(?:(?:\d+\.\d*|\.\d+)(?:[eEdDqQ][+-]?\d+)?"
    r"|\d+[eEdDqQ][+-]?\d+|\d+)(?:_(?:[A-Za-z]\w*|\d+))?)"
    r"|(?P<name>[A-Za-z_]\w*)"
    r"|(?P<other>.)"
)


def _base_start(text: str, star: int) -> int | None:
    """Start index of the operand that '**' raises to a power, or None."""
    tokens = [m for m in _BASE_TOKEN_RE.finditer(text, 0, star)
              if m.lastgroup != "space"]

    def primary(end: int) -> int | None:
        if end < 0:
            return None
        token = tokens[end]
        if token.lastgroup in ("name", "number"):
            start = end
        elif token.group() == ")":
            depth = 1
            start = end - 1
            while start >= 0 and depth:
                value = tokens[start].group()
                if value == ")":
                    depth += 1
                elif value == "(":
                    depth -= 1
                start -= 1
            if depth:
                return None
            start += 1
            # A name before '(' denotes an array reference or function call.
            if start > 0 and tokens[start - 1].lastgroup == "name":
                start -= 1
        else:
            return None

        # Include the parent designator, including indexed derived types:
        # state(i)%component0 must be one operand, not just component0.
        while start > 0 and tokens[start - 1].group() == "%":
            parent = primary(start - 2)
            if parent is None:
                return None
            start = parent
        return start

    start = primary(len(tokens) - 1)
    return tokens[start].start() if start is not None else None


def _power_positions(code: str) -> list[int]:
    """Positions of '**' operators outside Fortran character literals."""
    positions = []
    quote = None
    i = 0
    while i < len(code):
        ch = code[i]
        if quote:
            if ch == quote:
                if i + 1 < len(code) and code[i + 1] == quote:
                    i += 2
                    continue
                quote = None
        elif ch in ("'", '"'):
            quote = ch
        elif code[i : i + 2] == "**":
            positions.append(i)
            i += 2
            continue
        i += 1
    return positions


def rewrite_powers_in_code(
    code: str, real_names: set[str], int_names: set[str]
) -> tuple[str, int]:
    """Rewrite every real-exponent '**' in one statement fragment."""
    out = code
    count = 0
    pos = len(out)
    while True:
        stars = [i for i in _power_positions(out) if i < pos]
        if not stars:
            return out, count
        star = stars[-1]
        pos = star
        exponent = _parse_exponent(out, star + 2, real_names, int_names)
        if exponent is None:
            continue
        end, exp_text = exponent
        start = _base_start(out, star)
        if start is None:
            continue
        base = out[start:star].rstrip()
        out = out[:start] + f"pow({base}, {exp_text})" + out[end:]
        count += 1
        pos = start


def _find_cut(text: str, avail: int) -> int | None:
    """Rightmost position <= avail where a fixed-form line may be broken."""
    for p in range(min(avail, len(text) - 1), 0, -1):
        if text[p] == "*" and text[p - 1] == "*":
            continue
        if text[p] in " */" or text[p - 1] == ",":
            return p
    return None


def _wrap_fixed_line(line: str, newline: str) -> list[str]:
    """Re-wrap a fixed-form line so it stays within 72 columns."""
    body = line
    if body.endswith("\r\n"):
        body = body[:-2]
    elif body.endswith("\n"):
        body = body[:-1]
    code, comment = split_comment(body)
    prefix, rest = code[:6], code[6:]
    out: list[str] = []
    cur_prefix, cur = prefix, rest
    while len(cur_prefix) + len(cur) > FIXED_LINE_LIMIT:
        cut = _find_cut(cur, FIXED_LINE_LIMIT - len(cur_prefix))
        if cut is None:
            break
        out.append((cur_prefix + cur[:cut]).rstrip() + newline)
        cur = cur[cut:].lstrip()
        cur_prefix = FIXED_CONT_PREFIX
    out.append(cur_prefix + cur + comment + newline)
    return out


class DeviceTracker:
    """Track whether the current line belongs to OpenACC device code."""

    def __init__(self) -> None:
        self.acc_depth = 0
        self.do_depth = 0
        self.device_do: int | None = None
        self.pending_loop = False
        self.routine = False

    def feed(self, line: str) -> bool:
        """Update with one raw line; return True if it is device code."""
        if ACC_END_RE.match(line):
            self.acc_depth = max(0, self.acc_depth - 1)
            return False
        if ACC_LOOP_RE.match(line):
            self.pending_loop = True
            return False
        if ACC_COMPUTE_RE.match(line):
            self.acc_depth += 1
            return False
        if ACC_ROUTINE_RE.match(line):
            self.routine = True
            return False

        code = split_comment(line)[0]
        in_device = (
            self.acc_depth > 0 or self.device_do is not None or self.routine
        )
        if DO_START_RE.match(code):
            if self.pending_loop:
                self.device_do = self.do_depth + 1
                self.pending_loop = False
            self.do_depth += 1
        elif DO_END_RE.match(code):
            self.do_depth = max(0, self.do_depth - 1)
            if self.device_do is not None and self.do_depth < self.device_do:
                self.device_do = None
        return in_device


def unit_body_ranges(lines: list[str], fixed_form: bool) -> list[tuple[int, int]]:
    """(start, end) line ranges of every program unit body."""
    ranges: list[tuple[int, int]] = []
    interface_depth = 0
    i = 0
    while i < len(lines):
        code = strip_comment(lines[i])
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
            ranges.append((last + 1, end))
            i = end + 1
            continue
        i += 1
    return ranges


def rewrite_powers(text: str, fixed_form: bool = False) -> tuple[str, int]:
    """Rewrite real-exponent '**' to pow() inside device code."""
    lines = text.splitlines(keepends=True)
    newline = "\r\n" if lines and lines[0].endswith("\r\n") else "\n"
    if defines_library_module(lines):
        return text, 0

    real_names, int_names = declared_types(lines)
    ranges = unit_body_ranges(lines, fixed_form)
    if not ranges:
        return text, 0

    body_of: dict[int, int] = {}
    for start, end in ranges:
        for idx in range(start, end):
            body_of[idx] = start

    out: list[str] = []
    count = 0
    tracker: DeviceTracker | None = None
    for idx, line in enumerate(lines):
        start = body_of.get(idx)
        if start is None:
            out.append(line)
            continue
        if idx == start:
            tracker = DeviceTracker()
            # '!$acc routine' is written just before the unit statement.
            for back in range(max(0, start - 6), start):
                if ACC_ROUTINE_RE.match(lines[back]):
                    tracker.routine = True
                    break
        assert tracker is not None
        device = tracker.feed(line)
        if device and "**" in line:
            code, comment = split_comment(line)
            new_code, found = rewrite_powers_in_code(code, real_names, int_names)
            if found:
                count += found
                line = new_code + comment
                if fixed_form and len(line.rstrip("\r\n")) > FIXED_LINE_LIMIT:
                    out.extend(_wrap_fixed_line(line, newline))
                    continue
        out.append(line)
    return "".join(out), count


def transform(
    text: str, fixed_form: bool = False
) -> tuple[str, list[int], int]:
    """Apply both rewrites; return (new_text, use_lines, power_count)."""
    text, power_count = rewrite_powers(text, fixed_form=fixed_form)
    text, use_lines = inject_uses(text, fixed_form=fixed_form)
    return text, use_lines, power_count


def inject_text(text: str, fixed_form: bool = False) -> tuple[str, list[int]]:
    """Return (new_text, inserted_line_numbers)."""
    text, use_lines, _ = transform(text, fixed_form=fixed_form)
    return text, use_lines


def inject_uses(text: str, fixed_form: bool = False) -> tuple[str, list[int]]:
    """Insert 'use math_bit_identical'; return (new_text, line_numbers)."""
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


def apply(text: str, fixed_form: bool = False, source: str = "<input>") -> str:
    """compile_stages.py stage entry point."""
    return transform(text, fixed_form=fixed_form)[0]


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
