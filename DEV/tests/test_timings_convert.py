"""Tests for OCEAN/python/stage_scripts/timings_convert.py."""

import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

OCEAN = Path(__file__).resolve().parents[2] / "OCEAN"
sys.path.insert(0, str(OCEAN / "python" / "stage_scripts"))
import timings_convert as tc  # noqa: E402

SCRIPT = OCEAN / "python" / "stage_scripts" / "timings_convert.py"


def convert(line):
    return tc.convert_line(line, where="t.F:1")


class TestConvertLine(unittest.TestCase):
    def test_keywords(self):
        cases = (
            ("!$croco timings use", "use timings"),
            ("!$croco timings include", "use timings"),
            ("!$croco timings init", "call timings_init()"),
            ("!$croco timings finalize", "call timings_finalize()"),
            ("!$croco timings start step2d", "call timings_start('step2d', -1)"),
            ("!$croco timings stop step2d", "call timings_stop('step2d', -1)"),
            ("!$croco timings stop 3", "call timings_stop('', 3)"),
            ("!$CROCO Timings START x", "call timings_start('x', -1)"),
            ("!$ croco  timings\tstart x ! comment", "call timings_start('x', -1)"),
        )
        for line, call in cases:
            with self.subTest(line=line):
                self.assertEqual(convert(line), "      " + call + "\n")

    def test_quoted_names(self):
        self.assertEqual(
            convert("!$croco timings start 'my region'"),
            "      call timings_start('my region', -1)\n",
        )
        self.assertEqual(
            convert('!$croco timings stop "it\'s"'),
            "      call timings_stop('it''s', -1)\n",
        )

    def test_indentation_suits_fixed_form(self):
        # statements start in column 7 or later
        self.assertEqual(convert("  !$croco timings init"), "      call timings_init()\n")
        self.assertEqual(
            convert("          !$croco timings init"), "          call timings_init()\n"
        )
        self.assertEqual(convert("\t!$croco timings init"), "        call timings_init()\n")

    def test_other_lines_are_unchanged(self):
        for line in ("      x = 1", "! comment", "!$acc parallel", "C$OMP PARALLEL", ""):
            with self.subTest(line=line):
                self.assertEqual(convert(line), line)

    def test_errors(self):
        for line in (
            "!$croco timings useful",  # unknown keyword
            "!$croco timings start",  # missing name
            "!$croco timings start a b",  # blank in an unquoted name
            "!$croco timings start 'open",  # unterminated quote
            "!$croco timings stop",  # missing name or id
            "!croco timings start x",  # unsupported prefix
            "! pragma croco timings start x",  # unsupported prefix
        ):
            with self.subTest(line=line):
                with self.assertRaises(tc.ConversionError):
                    convert(line)


class TestCommandLine(unittest.TestCase):
    def run_script(self, text, *options):
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp) / "in.F90"
            dst = Path(tmp) / "out.F90"
            src.write_text(text)
            result = subprocess.run(
                [sys.executable, str(SCRIPT), *options,
                 "-i", str(src), "-o", str(dst)],
                capture_output=True, text=True,
            )
            return result, dst.read_text() if dst.exists() else None

    def test_converts_the_annotations_only(self):
        result, out = self.run_script(
            "      program p\n"
            "!$croco timings use\n"
            "      implicit none\n"
            "!$croco timings start main\n"
            "      x = 1\n"
            "!$croco timings stop main\n"
            "      end\n"
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        # compared without blank lines, which do not change the program
        self.assertEqual(
            [line for line in out.splitlines() if line.strip()],
            [
                "      program p",
                "      use timings",
                "      implicit none",
                "      call timings_start('main', -1)",
                "      x = 1",
                "      call timings_stop('main', -1)",
                "      end",
            ],
        )

    def test_fixed_form_option_is_accepted(self):
        result, out = self.run_script(
            "      program p\n!$croco timings start main\n", "--fixed-form")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("call timings_start('main', -1)", out)

    def test_reports_the_line_of_a_bad_annotation(self):
        result, _ = self.run_script("      x = 1\n!$croco timings stopp\n")
        self.assertEqual(result.returncode, 1)
        self.assertIn("in.F90:2:", result.stderr)


class TestOceanAnnotations(unittest.TestCase):
    def test_annotated_sources_convert_with_paired_regions(self):
        paths = sorted(OCEAN.glob("*.F")) + sorted(OCEAN.glob("*.F90")) + sorted(OCEAN.glob("*.h"))
        checked = 0
        for path in paths:
            text = path.read_text(encoding="latin-1")
            if "$croco timings" not in text.lower():
                continue
            with self.subTest(source=path.name):
                converted = tc.convert_text(text, source=path.name)
                starts = re.findall(r"call timings_start\('([^']*)'", converted)
                stops = re.findall(r"call timings_stop\('([^']*)'", converted)
                self.assertEqual(sorted(starts), sorted(stops))
                checked += 1
        self.assertGreater(checked, 0)


if __name__ == "__main__":
    unittest.main()
