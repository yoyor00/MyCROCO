#!/usr/bin/env python3
"""Native CROCO mpc preprocessor.

This is a Python implementation of the former ``OCEAN/mpc.F`` program.  It
supports both command-line forms:

* Legacy mode: ``mpc.py [INPUT [OUTPUT]]`` (0, 1 or 2 positional arguments,
  reading stdin / writing stdout when omitted).
* Stage mode: ``mpc.py [--fixed-form] -i INPUT -o OUTPUT``.  ``--fixed-form``
  is accepted as a no-op.

Input is read completely before output is written, so ``-i`` and ``-o`` may
name the same file and a read failure never truncates an existing output.
Records are fixed-form 120-column lines; line endings are normalized to LF.

Implemented transforms (matching the Fortran implementation):

* drop blank and ordinary comment lines.  ``C$...`` directives are kept and
  processed; ``!$...`` directives are dropped (e.g. ``!$OMP``) except
  ``C$A...``/``!$A...`` (AGRIF/OpenACC) lines, which are copied unchanged;
* copy lines starting with ``!$pos`` or ``!$POS`` unchanged, without
  truncation, folding or state changes (not part of the Fortran original);
* strip unquoted inline ``!`` comments and report unmatched single quotes;
* convert default ``INTEGER`` declarations to ``INTEGER*4``;
* convert real constants to double precision (``1.`` -> ``1.D0``,
  ``.1`` -> ``.1D0``, ``1.2e+14`` -> ``1.2D+14``, ``1.0_r8`` -> ``1.0D0``,
  ``2.4_e8+3`` -> ``2.4D+3``), leaving format descriptors and ``_4`` kinds;
* rewrite ``do tile=my_...`` loops in alternating zig-zag directions;
* extend ``LOCAL``/``PRIVATE``/``SHARED`` directive lists and split long
  directives;
* turn ``do tile=0,NSUB_X*NSUB_E-1`` parallel loops into nested thread/tile
  loops and matching ``enddo`` pairs;
* fold lines longer than 72 columns with ``&`` continuations.
"""

from __future__ import annotations

import sys
from pathlib import Path

MAX_LENGTH = 120
SYMBOL_SIZE = 1025
QUOTE = "'"
# Line prefixes copied unchanged (extension over the Fortran original).
VERBATIM_PREFIXES = ("!$pos", "!$POS")


class CliError(Exception):
    pass


class MpcProcessor:
    def __init__(self) -> None:
        self.symbol = [" "] * SYMBOL_SIZE
        self.line_no = 0
        self.dir_switch = False
        self.par_region = False
        self.lnest = False
        self.k = 0
        self.out: list[str] = []

    def get(self, index: int) -> str:
        if 0 <= index < len(self.symbol):
            return self.symbol[index]
        return " "

    def set(self, index: int, value: str) -> None:
        # Legacy shift loops can address negative indices when a split line
        # or directive overflows; skip those writes deterministically.
        if index >= len(self.symbol):
            self.symbol.extend([" "] * (index + 1 - len(self.symbol)))
        if index >= 0:
            self.symbol[index] = value

    def emit_items(self, count: int) -> None:
        """Mimic a Fortran write with ``(72A1)`` and ``1..count`` items."""
        if count <= 0:
            self.out.append("\n")
            return
        start = 1
        while start <= count:
            end = min(start + 71, count)
            self.out.append(
                "".join(self.get(i) for i in range(start, end + 1)) + "\n"
            )
            start = end + 1

    def process_line(self, raw_line: str) -> None:
        self.line_no += 1
        if raw_line.startswith(VERBATIM_PREFIXES):
            self.out.append(raw_line + "\n")
            return
        # The Fortran program clears only the first 120 columns each line.
        for idx in range(1, MAX_LENGTH + 1):
            self.symbol[idx] = " "
        for idx, ch in enumerate(raw_line[:MAX_LENGTH], start=1):
            self.symbol[idx] = ch

        k = self.k
        length = 0
        directive = False

        # Comment / compiler-directive classification.
        first = self.get(1)
        if first in ("C", "c", "!"):
            has_dollar = any(self.get(p) == "$" for p in (2, 3, 4, 5))
            if has_dollar:
                if self.get(2) == "$" and self.get(3) in ("A", "a"):
                    # AGRIF / OpenACC special directive: copy verbatim.
                    length = 0
                    for idx in range(1, MAX_LENGTH + 1):
                        if self.get(idx) != " ":
                            length = idx
                    self.emit_items(length)
                    self.k = k
                    return
                directive = True
            else:
                self.k = k
                return

        # Inline comment removal and unmatched single-quote check.
        lswtch = False
        length = 0
        for idx in range(1, MAX_LENGTH + 1):
            ch = self.get(idx)
            if ch == QUOTE:
                lswtch = not lswtch
            elif ch == "!" and not lswtch:
                break
            if ch != " ":
                length = idx
        if lswtch:
            self.out.append(
                "\n      ERROR: unmatched quote on line{0:4d} in .i file.\n\n".format(
                    self.line_no
                )
            )

        if length != 0:
            while length > 1 and self.get(length) == " ":
                length -= 1

        istrt = 7
        while istrt < length and self.get(istrt) == " ":
            istrt += 1

        # Default INTEGER -> INTEGER*4.
        i = istrt
        type_name = " "
        word = "".join(self.get(i + off).lower() for off in range(7))
        if word == "integer":
            i += 6
            type_name = "4"
        if type_name != " ":
            j = i + 1
            while j < length and self.get(j) == " ":
                j += 1
            ch = self.get(j)
            if ch == "*":
                pass
            elif ch != "(" and (ch == " " or j > i + 1 or ch == ","):
                if type_name == "4":
                    isft = 2
                    # do k=length,j,-1
                    if length >= j:
                        for kv in range(length, j - 1, -1):
                            self.set(kv + isft, self.get(kv))
                            k = kv
                        k = j - 1
                    else:
                        k = length
                    # do k=j,j+isft-1
                    for kv in range(j, j + isft):
                        self.set(kv, " ")
                        k = kv
                    k = j + isft
                    length += isft
                    self.set(i + 1, "*")
                    self.set(i + 2, type_name)

        # Real constant conversion, right to left.
        ndots = 0
        indx = [0] * (MAX_LENGTH + 2)
        lswtch = True
        for idx in range(7, length + 1):
            ch = self.get(idx)
            if ch == QUOTE:
                lswtch = not lswtch
            elif ch == "." and lswtch:
                ndots += 1
                indx[ndots] = idx
        for jj in range(ndots, 0, -1):
            m = indx[jj]
            is_ = indx[jj]
            lswtch = True
            while lswtch and m > 7:
                m -= 1
                k = ord(self.get(m))
                if 48 <= k <= 57:
                    is_ = m
                elif self.get(m) != " ":
                    lswtch = False

            if lswtch or k < 65 or (90 < k < 97) or k > 122:
                m = indx[jj]
                ie = indx[jj]
                lswtch = True
                while lswtch and m < length:
                    m += 1
                    k = ord(self.get(m))
                    if 48 <= k <= 57:
                        ie = m
                    elif self.get(m) != " ":
                        lswtch = False
                if lswtch:
                    m += 1

                if is_ < ie:
                    k = ord(self.get(m))
                    ch = self.get(m)
                    if ch in ("e", "E", "d", "D"):
                        ii = m + 1
                        while self.get(ii) == " " and ii < length:
                            ii += 1
                        k = ord(self.get(ii))
                        if k in (43, 45) or (48 <= k <= 57):
                            self.set(m, "D")
                    elif ch == "_":
                        if self.get(m + 2) == "8":
                            if self.get(m + 1) == "r":
                                self.set(m, "D")
                                self.set(m + 1, "0")
                                length -= 1
                                for ii in range(m + 2, length + 1):
                                    self.set(ii, self.get(ii + 1))
                            elif self.get(m + 1) == "e":
                                self.set(m, "D")
                                length -= 2
                                for ii in range(m + 1, length + 1):
                                    self.set(ii, self.get(ii + 2))
                    elif k < 65 or (90 < k < 97) or k > 122:
                        while self.get(m - 1) == " ":
                            m -= 1
                        for ii in range(length, m - 1, -1):
                            self.set(ii + 2, self.get(ii))
                        self.set(m, "D")
                        self.set(m + 1, "0")
                        length += 2

        # Zig-zag rewrite of do tile=my_* loops.
        i = istrt
        if self.get(i) == "d" and self.get(i + 1) == "o":
            i += 2
            while self.get(i) == " " and i < length:
                i += 1
            if (
                self.get(i) == "t"
                and self.get(i + 1) == "i"
                and self.get(i + 2) == "l"
                and self.get(i + 3) == "e"
            ):
                i += 4
                while self.get(i) == " " and i < length:
                    i += 1
                if self.get(i) == "=":
                    i += 1
                    while self.get(i) == " " and i < length:
                        i += 1
                    if (
                        self.get(i) == "m"
                        and self.get(i + 1) == "y"
                        and self.get(i + 2) == "_"
                    ):
                        self.dir_switch = not self.dir_switch
                        if self.dir_switch:
                            scratch = "my_first,my_last,+1"
                        else:
                            scratch = "my_last,my_first,-1"
                        for jj in range(1, 20):
                            self.set(i + jj - 1, scratch[jj - 1])
                        length = i + 18

        # Directive list rewriting.
        if directive:
            ip1 = 0
            ip2 = 0
            is1 = 0
            is2 = 0
            i = 1
            while i < length:
                ch = self.get(i)
                if (
                    ch in ("L", "l")
                    and self.get(i + 1) in ("O", "o")
                    and self.get(i + 2) in ("C", "c")
                    and self.get(i + 3) in ("A", "a")
                    and self.get(i + 4) in ("L", "l")
                ):
                    i += 5
                    while self.get(i) != "(" and i < length:
                        i += 1
                    if self.get(i) == "(":
                        ip1 = i + 1
                        while self.get(i) != ")" and i < length:
                            i += 1
                        if self.get(i) == ")":
                            ip2 = i - 1
                elif (
                    ch in ("P", "p")
                    and self.get(i + 1) in ("R", "r")
                    and self.get(i + 2) in ("I", "i")
                    and self.get(i + 3) in ("V", "v")
                    and self.get(i + 4) in ("A", "a")
                    and self.get(i + 5) in ("T", "t")
                    and self.get(i + 6) in ("E", "e")
                ):
                    i += 5
                    while self.get(i) != "(" and i < length:
                        i += 1
                    if self.get(i) == "(":
                        ip1 = i + 1
                        while self.get(i) != ")" and i < length:
                            i += 1
                        if self.get(i) == ")":
                            ip2 = i - 1
                elif (
                    ch in ("S", "s")
                    and self.get(i + 1) in ("H", "h")
                    and self.get(i + 2) in ("A", "a")
                    and self.get(i + 3) in ("R", "r")
                    and self.get(i + 4) in ("E", "e")
                ):
                    i += 5
                    while self.get(i) != "(" and i < length:
                        i += 1
                    if self.get(i) == "(":
                        is1 = i + 1
                        while self.get(i) != ")" and i < length:
                            i += 1
                        if self.get(i) == ")":
                            is2 = i - 1
                i += 1
                while self.get(i) not in (" ", ","):
                    i += 1
                while self.get(i) == " " and i < length:
                    i += 1

            if ip1 > 0 and ip2 == 0:
                self.out.append(
                    "### ERROR: No closing bracket in local/private list.\n"
                )
            if is1 > 0 and is2 == 0:
                self.out.append(
                    "### ERROR: No closing bracket in shared list.\n"
                )

            if ip1 > 0 and ip2 > 0:
                buffr = [" "] * max(MAX_LENGTH + 1, length + 1)
                for idx in range(1, length + 1):
                    buffr[idx] = self.get(idx)

                if ip1 > is2 and is2 >= is1 and is1 > 0:
                    scratch = "numthreads, "
                    for ii in range(1, 13):
                        self.set(is1 + ii - 1, scratch[ii - 1])
                    for ii in range(is1, ip1):
                        self.set(ii + 12, buffr[ii])
                    scratch = "trd,subs, "
                    for ii in range(1, 11):
                        self.set(ip1 + ii + 11, scratch[ii - 1])
                    for ii in range(ip1, length + 1):
                        self.set(ii + 22, buffr[ii])
                    length += 22
                else:
                    scratch = "trd,subs, "
                    for ii in range(1, 11):
                        self.set(ip1 + ii - 1, scratch[ii - 1])
                    if is1 > 0 and is2 > 0:
                        for ii in range(ip1, is1):
                            self.set(ii + 10, buffr[ii])
                        scratch = "numthreads, "
                        for ii in range(1, 13):
                            self.set(is1 + ii + 9, scratch[ii - 1])
                        for ii in range(is1, length + 1):
                            self.set(ii + 22, buffr[ii])
                        length += 22
                    else:
                        for ii in range(ip1, ip2 + 2):
                            self.set(ii + 10, buffr[ii])
                        scratch = ", SHARED(numthreads)"
                        for ii in range(1, 21):
                            self.set(ip2 + ii + 11, scratch[ii - 1])
                        for ii in range(ip2 + 2, length + 1):
                            self.set(ii + 30, buffr[ii])
                        length += 30

                if length <= 72:
                    self.emit_items(length)
                else:
                    ks1 = 72
                    while self.get(ks1) != " " and ks1 > 0:
                        ks1 -= 1
                    ks2 = 72
                    while self.get(ks2) != "," and ks2 > 0:
                        ks2 -= 1
                    if ks1 > 54:
                        k = ks1
                    elif ks2 > 6:
                        k = ks2
                    else:
                        self.out.append(" MPC ERROR: Cannot split directive.\n")
                    self.emit_items(k)
                    m = 3
                    self.set(m, "&")
                    for ii in range(m + 1, k + 1):
                        self.set(ii, " ")
                    m = length - k
                    for ii in range(k + 1, length + 1):
                        self.set(ii - m, self.get(ii))
                    self.emit_items(k)

                self.par_region = True
                self.k = k
                return

        # Parallel region loop rewriting.
        if self.par_region:
            is_ = 7
            while self.get(is_) == " " and is_ < length:
                is_ += 1
            if self.get(is_) == "d" and self.get(is_ + 1) == "o":
                is_ += 2
                while self.get(is_) == " " and is_ < length:
                    is_ += 1
                if (
                    self.get(is_) == "t"
                    and self.get(is_ + 1) == "i"
                    and self.get(is_ + 2) == "l"
                    and self.get(is_ + 3) == "e"
                    and self.get(is_ + 4) == "="
                ):
                    scratch = "0,NSUB_X*NSUB_E-1"
                    lswtch = True
                    for ii in range(1, 18):
                        if self.get(is_ + 4 + ii) != scratch[ii - 1]:
                            lswtch = False
                    if lswtch:
                        self.lnest = True
                        self.out.append("       do trd=0,numthreads-1\n")
                        self.out.append(
                            "        subs=NSUB_X*NSUB_E/numthreads\n"
                        )
                        self.dir_switch = not self.dir_switch
                        if self.dir_switch:
                            self.out.append(
                                "         do tile=subs*trd,subs*(trd+1)-1,+1\n"
                            )
                        else:
                            self.out.append(
                                "         do tile=subs*(trd+1)-1,subs*trd,-1\n"
                            )
                        self.k = k
                        return
            elif self.lnest:
                if (
                    self.get(is_) == "e"
                    and self.get(is_ + 1) == "n"
                    and self.get(is_ + 2) == "d"
                    and self.get(is_ + 3) == "d"
                    and self.get(is_ + 4) == "o"
                ):
                    self.lnest = False
                    self.par_region = False
                    self.out.append("         enddo\n")
                    self.out.append("       enddo\n")
                    self.k = k
                    return

        # Emit the line, folding it if it exceeds 72 columns.
        if 6 < length <= 72:
            self.emit_items(length)
        elif length > 72:
            ks1 = 0
            ks2 = 0
            ks3 = 0
            ks4 = 0
            ks5 = 0
            for kv in range(7, 73):
                k = kv
                ch = self.get(k)
                if ch == " ":
                    ks1 = k
                elif ch == ",":
                    ks2 = k
                elif ch == "=":
                    ks3 = k
                elif ch == "/":
                    ks4 = k
                elif ch == "+" or ch == "-" or ch != "*":
                    ks5 = k
            k = 73
            if length - ks1 > 66:
                ks1 = 0
            if length - ks2 > 66:
                ks2 = 0
            if length - ks3 > 66:
                ks3 = 0
            if length - ks4 > 66:
                ks4 = 0
            if length - ks5 > 66:
                ks5 = 0
            if ks1 > 34:
                k = ks1
            elif ks4 > 6:
                k = ks4 - 1
            elif ks2 > 54:
                k = ks2
            elif ks3 > 60:
                k = ks3
            elif ks5 > 6:
                k = ks5 - 1
            else:
                self.out.append(" MPC ERROR: Cannot split line\n")
            self.emit_items(k)
            for ii in range(1, k + 1):
                self.set(ii, " ")
            self.set(6, "&")
            m = length - 72
            for ii in range(k + 1, length + 1):
                self.set(ii - m, self.get(ii))
            self.out.append(
                "".join(self.get(ii) for ii in range(1, 73)) + "\n"
            )

        self.k = k


def transform_bytes(data: bytes) -> bytes:
    text = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n").decode("latin-1")
    processor = MpcProcessor()
    for line in text.split("\n"):
        processor.process_line(line)
    return "".join(processor.out).encode("latin-1")


def parse_args(argv: list[str]) -> tuple[bool, str | None, str | None, list[str]]:
    fixed_form = False
    input_opt = None
    output_opt = None
    positional: list[str] = []
    idx = 0
    while idx < len(argv):
        arg = argv[idx]
        if arg == "--fixed-form":
            fixed_form = True
            idx += 1
        elif arg == "-i":
            if idx + 1 >= len(argv):
                raise CliError("mpc.py: -i requires an input file")
            input_opt = argv[idx + 1]
            idx += 2
        elif arg == "-o":
            if idx + 1 >= len(argv):
                raise CliError("mpc.py: -o requires an output file")
            output_opt = argv[idx + 1]
            idx += 2
        elif arg.startswith("-") and arg != "-":
            raise CliError("mpc.py: unknown option {0}".format(arg))
        else:
            positional.append(arg)
            idx += 1
    return fixed_form, input_opt, output_opt, positional


def main(argv: list[str] | None = None) -> int:
    if argv is None:
        argv = sys.argv[1:]

    try:
        _fixed_form, input_opt, output_opt, positional = parse_args(argv)
    except CliError as exc:
        print(str(exc), file=sys.stderr)
        return 2

    stage_mode = input_opt is not None or output_opt is not None
    if stage_mode:
        if input_opt is None or output_opt is None:
            print("mpc.py: -i and -o must be supplied together", file=sys.stderr)
            return 2
        if positional:
            print(
                "mpc.py: positional arguments cannot be combined with -i/-o",
                file=sys.stderr,
            )
            return 2
    elif len(positional) > 2:
        print("mpc.py: expected at most two file arguments", file=sys.stderr)
        return 2

    try:
        if stage_mode:
            input_path = Path(input_opt)
            output_path = Path(output_opt)
            try:
                data = input_path.read_bytes()
            except OSError as exc:
                print(
                    "mpc.py: cannot read {0}: {1}".format(input_path, exc),
                    file=sys.stderr,
                )
                return 1
            result = transform_bytes(data)
            try:
                output_path.write_bytes(result)
            except OSError as exc:
                print(
                    "mpc.py: cannot write {0}: {1}".format(output_path, exc),
                    file=sys.stderr,
                )
                return 1
            return 0

        if len(positional) == 0:
            data = sys.stdin.buffer.read()
        else:
            input_path = Path(positional[0])
            try:
                data = input_path.read_bytes()
            except OSError as exc:
                print(
                    "mpc.py: cannot read {0}: {1}".format(input_path, exc),
                    file=sys.stderr,
                )
                return 1

        result = transform_bytes(data)
        if len(positional) == 2:
            output_path = Path(positional[1])
            try:
                output_path.write_bytes(result)
            except OSError as exc:
                print(
                    "mpc.py: cannot write {0}: {1}".format(output_path, exc),
                    file=sys.stderr,
                )
                return 1
        else:
            try:
                sys.stdout.buffer.write(result)
                sys.stdout.buffer.flush()
            except OSError as exc:
                print(
                    "mpc.py: cannot write stdout: {0}".format(exc),
                    file=sys.stderr,
                )
                return 1
        return 0
    except OSError as exc:
        print("mpc.py: I/O error: {0}".format(exc), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
