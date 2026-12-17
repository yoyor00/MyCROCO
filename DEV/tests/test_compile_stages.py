"""Tests for OCEAN/python/compile_stages.py, the one call Makedefs makes."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "OCEAN" / "python" / "compile_stages.py"
DEV = ROOT / "DEV"

LOOPS_SRC = (
    "      subroutine s\n"
    "      DOLOOP2D(Istr,Iend,Jstr,Jend)\n"
    "        do i=Istr,Iend\n"
    "          FC(i,k)=b(i,j)**2.0\n"
    "        enddo\n"
    "      ENDDOLOOP2D\n"
    "      end\n"
)
ANNOTATED = "      program p\n!$croco timings start main\n      x = 1\n"


class TestCompileStages(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)

    def run_stages(self, text, *options, output=True):
        src = self.tmp / "in.F"
        dst = self.tmp / "out.F"
        src.write_bytes(text.encode("latin-1"))
        args = [sys.executable, str(SCRIPT), *options]
        args += [str(src), str(dst)] if output else [str(src)]
        env = dict(os.environ, PYTHONPATH=str(DEV))
        result = subprocess.run(args, env=env, capture_output=True, text=True)
        out = dst if output else src
        return result, out.read_bytes().decode("latin-1") if out.exists() else None

    def test_without_a_stage_the_file_is_copied(self):
        text = "C caf\xe9\n      subroutine s\n      end\n"
        result, out = self.run_stages(text)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(out, text)

    def test_output_defaults_to_in_place(self):
        result, out = self.run_stages(ANNOTATED, "--timings", output=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("call timings_start('main', -1)", out)

    def test_timings(self):
        result, out = self.run_stages(ANNOTATED, "--timings")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("call timings_start('main', -1)", out)

    def test_loops(self):
        result, out = self.run_stages(LOOPS_SRC, "--loops")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("!$acc loop private(FC1D) vector", out)
        self.assertIn("DO j=Jstr,Jend", out)

    def test_math_with_fixed_form(self):
        text = "      subroutine s\n      end\n"
        result, out = self.run_stages(text, "--math", "--fixed-form")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("\n      use math_bit_identical\n", out)

    def test_math_runs_before_loops(self):
        # --loops adds '!$acc loop', which --math would take for device code
        result, out = self.run_stages(LOOPS_SRC, "--math", "--loops", "--fixed-form")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("FC1D(k)=b(i,j)**2.0", out)
        self.assertNotIn("pow(", out)
        self.assertIn("use math_bit_identical", out)

    def test_timings_error(self):
        result, out = self.run_stages("!$croco timings stopp\n", "--timings")
        self.assertEqual(result.returncode, 1)
        self.assertIn("in.F:1:", result.stderr)
        self.assertIsNone(out)


if __name__ == "__main__":
    unittest.main()
