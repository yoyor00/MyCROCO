"""Tests for OCEAN/inject_math_bit_identical.py.

The injector is part of the build: it runs after preprocessing and inserts
``use math_bit_identical`` after every program unit, in both build modes.  The
tests below pin the behaviour that matters for CROCO sources:

* free-form continuation lines (``&`` at the end of the line);
* fixed-form column-6 continuation lines, which is why the build passes
  ``--fixed-form`` for ``.F`` files;
* idempotency, interface skipping and the library module;
* non-UTF-8 sources (some PISCES files are Latin-1).

They use only the standard library, because the OCEAN test job runs
``python3 -m unittest discover -s OCEAN/tests``.
"""

import importlib.util
import tempfile
import unittest
from pathlib import Path

INJECTOR = Path(__file__).resolve().parents[1] / "inject_math_bit_identical.py"

spec = importlib.util.spec_from_file_location("inject_math_bit_identical", INJECTOR)
inject = importlib.util.module_from_spec(spec)
spec.loader.exec_module(inject)


def injected(text, fixed_form=False):
    return inject.inject_text(text, fixed_form=fixed_form)


class TestInjection(unittest.TestCase):
    def test_free_form_unit_gets_the_use_statement(self):
        src = "subroutine foo(a)\n  real :: a\n  a = sin(a)\nend subroutine foo\n"
        out, lines = injected(src)
        self.assertEqual(lines, [2])
        self.assertEqual(
            out,
            "subroutine foo(a)\n"
            "  use math_bit_identical\n"
            "  real :: a\n"
            "  a = sin(a)\n"
            "end subroutine foo\n",
        )

    def test_free_form_continuation_is_honoured(self):
        src = (
            "subroutine foo(a, &\n"
            "                b)\n"
            "  real :: a, b\n"
            "end subroutine foo\n"
        )
        out, _ = injected(src)
        self.assertTrue(
            out.startswith(
                "subroutine foo(a, &\n"
                "                b)\n"
                "  use math_bit_identical\n"
            )
        )

    def test_fixed_form_column6_continuation_is_honoured(self):
        # Without --fixed-form the statement would look finished on line 1 and
        # the 'use' would land in the middle of the argument list.
        src = (
            "      subroutine foo(a,\n"
            "     &                b)\n"
            "      real a, b\n"
            "      end\n"
        )
        out, _ = injected(src, fixed_form=True)
        self.assertTrue(
            out.startswith(
                "      subroutine foo(a,\n"
                "     &                b)\n"
                "      use math_bit_identical\n"
            )
        )

    def test_fixed_form_comment_between_continuation_lines(self):
        src = (
            "      subroutine foo(a,\n"
            "!     a comment\n"
            "     &                b)\n"
            "      real a, b\n"
            "      end\n"
        )
        out, _ = injected(src, fixed_form=True)
        self.assertIn("     &                b)\n      use math_bit_identical\n", out)

    def test_idempotent(self):
        src = "subroutine foo\n  use math_bit_identical\nend subroutine foo\n"
        out, lines = injected(src)
        self.assertEqual(out, src)
        self.assertEqual(lines, [])

    def test_interfaces_are_skipped(self):
        src = (
            "module m\n"
            "  interface\n"
            "    subroutine foo()\n"
            "    end subroutine foo\n"
            "  end interface\n"
            "end module m\n"
        )
        out, lines = injected(src)
        self.assertEqual(lines, [])
        self.assertEqual(out, src)

    def test_library_module_is_not_injected(self):
        src = (
            "module math_bit_identical\n"
            "contains\n"
            "  function sin(x) result(y)\n"
            "    real :: x, y\n"
            "  end function sin\n"
            "end module\n"
        )
        out, lines = injected(src)
        self.assertEqual(out, src)
        self.assertEqual(lines, [])

    def test_typed_function_is_covered(self):
        # 'REAL(KIND=rsh) FUNCTION f()' is a function statement, not a
        # declaration: it must receive the 'use' like any other unit.
        for header in (
            "REAL(KIND=rsh) FUNCTION f(x)",
            "REAL*8 FUNCTION f(x)",
            "INTEGER FUNCTION f(x)",
            "CHARACTER(len=*) FUNCTION f(x)",
            "TYPE(foo) FUNCTION f(x)",
            "PURE REAL FUNCTION f(x)",
            "REAL(KIND=rsh) ELEMENTAL FUNCTION f(x)",
        ):
            with self.subTest(header=header):
                src = f"{header}\n  real :: x\nend function f\n"
                out, lines = injected(src)
                self.assertEqual(lines, [2], header)
                self.assertIn("use math_bit_identical", out.splitlines()[1])

    def test_bare_end_closes_the_unit(self):
        # Fixed-form sources often end a unit with a bare 'end'.  The next
        # unit must still be seen as a separate unit (and get its own 'use'),
        # and 'end if'/'end do' must not be mistaken for a unit end.
        src = (
            "      subroutine a()\n"
            "      end\n"
            "      subroutine b()\n"
            "      if (.true.) then\n"
            "      end if\n"
            "      end\n"
        )
        out, lines = injected(src, fixed_form=True)
        self.assertEqual(len(lines), 2)
        body = out.splitlines()
        self.assertEqual(body[1].strip(), "use math_bit_identical")
        self.assertEqual(body[4].strip(), "use math_bit_identical")

    def test_program_statement_is_covered(self):
        out, lines = injected("program main\n  print *, sin(1.0)\nend program main\n")
        self.assertEqual(lines, [2])
        self.assertIn("  use math_bit_identical\n", out)

    def test_round_trips_non_utf8_bytes(self):
        # A Latin-1 degree sign, as found in PISCES/SED sources.
        original = b"subroutine foo\n! 33\xb0\nend subroutine foo\n"
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "latin1.F90"
            source.write_bytes(original)
            text = source.read_text(encoding="utf-8", errors="surrogateescape")
            new, _ = injected(text)
            source.write_text(new, encoding="utf-8", errors="surrogateescape")
            written = source.read_bytes()
        self.assertIn(b"! 33\xb0\n", written)
        self.assertIn(b"use math_bit_identical", written)


class TestRealCrocoSource(unittest.TestCase):
    def test_fixed_form_source_is_handled(self):
        """The injector must place the statement outside a continued signature."""
        sample = INJECTOR.parent / "rhs3d.F"
        if not sample.is_file():
            self.skipTest("rhs3d.F not available")
        text = sample.read_text(encoding="utf-8", errors="surrogateescape")
        new, lines = inject.inject_text(text, fixed_form=True)
        self.assertTrue(lines, "rhs3d.F should receive at least one statement")
        out_lines = new.splitlines()
        for lineno in lines:
            # the inserted line must be a whole 'use' statement ...
            self.assertEqual(out_lines[lineno - 1].strip(), "use math_bit_identical")
            # ... starting in column 7, so it is not read as a continuation ...
            self.assertEqual(out_lines[lineno - 1][:6].strip(), "")
            # ... and must not sit between two physical lines of one statement:
            # the line that follows it must not be a continuation line.  A
            # preprocessor directive is not a fixed-form statement, its '#' is
            # in column 1 rather than a label field.
            following = out_lines[lineno]
            if not following.lstrip().startswith("#"):
                self.assertFalse(
                    len(following) > 5 and following[5] not in " 0",
                    f"line {lineno + 1} is a continuation line: {following!r}",
                )


if __name__ == "__main__":
    unittest.main()
