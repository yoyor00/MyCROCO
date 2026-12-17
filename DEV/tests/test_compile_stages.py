"""Tests for OCEAN/python/compile_stages.py, the one call Makedefs makes."""

import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = ROOT / "OCEAN" / "python"
STAGE_DIR = PYTHON_DIR / "stage_scripts"
INJECTOR = ROOT / "DEV" / "inject_math_bit_identical.py"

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
        # the layout jobcomp builds in Compile/python/
        ignore = shutil.ignore_patterns("__pycache__")
        python_dir = self.tmp / "python"
        shutil.copytree(str(STAGE_DIR), str(python_dir / "stage_scripts"), ignore=ignore)
        shutil.copyfile(str(PYTHON_DIR / "compile_stages.py"),
                        str(python_dir / "compile_stages.py"))
        shutil.copyfile(str(INJECTOR),
                        str(python_dir / "stage_scripts" / "inject_math_bit_identical.py"))
        self.script = python_dir / "compile_stages.py"

    def run_stages(self, text, *options, output=True, cwd=None):
        src = self.tmp / "in.F"
        dst = self.tmp / "out.F"
        src.write_bytes(text.encode("utf-8"))
        args = [sys.executable, str(self.script), *options,
                "-i", str(src), "-o", str(dst if output else src)]
        result = subprocess.run(args, capture_output=True, text=True, cwd=cwd)
        out = dst if output else src
        return result, out.read_bytes().decode("utf-8") if out.exists() else None

    def test_without_a_stage_script_the_file_is_copied(self):
        text = "C comment\n      subroutine s\n      end\n"
        result, out = self.run_stages(text)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(out, text)

    def test_input_and_output_are_required(self):
        result = subprocess.run(
            [sys.executable, str(self.script), "-i", str(self.tmp / "in.F")],
            capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)

    def test_same_input_and_output_is_in_place(self):
        result, out = self.run_stages(
            ANNOTATED, "--stage-script", "timings_convert.py", output=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("call timings_start('main', -1)", out)

    def test_timings(self):
        result, out = self.run_stages(ANNOTATED, "--stage-script", "timings_convert.py")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("call timings_start('main', -1)", out)

    def test_loops(self):
        result, out = self.run_stages(LOOPS_SRC, "--stage-script", "change_loops_gpu.py")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("!$acc loop private(FC1D) vector", out)
        self.assertIn("DO j=Jstr,Jend", out)

    def test_math_with_fixed_form(self):
        text = "      subroutine s\n      end\n"
        result, out = self.run_stages(
            text, "--stage-script", "inject_math_bit_identical.py", "--fixed-form")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("\n      use math_bit_identical\n", out)

    def test_stage_order_follows_the_command_line(self):
        # Makedefs runs math before loops: '!$acc loop' would make --math treat
        # the loop as device code and rewrite '**2.0' to pow().
        result, out = self.run_stages(
            LOOPS_SRC,
            "--stage-script", "inject_math_bit_identical.py",
            "--stage-script", "change_loops_gpu.py", "--fixed-form")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("FC1D(k)=b(i,j)**2.0", out)
        self.assertNotIn("pow(", out)

        result, out = self.run_stages(
            LOOPS_SRC,
            "--stage-script", "change_loops_gpu.py",
            "--stage-script", "inject_math_bit_identical.py", "--fixed-form")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("pow(", out)

    def test_stage_error(self):
        result, out = self.run_stages(
            "!$croco timings stopp\n", "--stage-script", "timings_convert.py")
        self.assertEqual(result.returncode, 1)
        self.assertIn("timings_convert.py", result.stderr)
        self.assertIn("in.F:1:", result.stderr)
        self.assertIsNone(out)
        self.assertTrue((self.tmp / "in.F").exists())

    def test_input_is_removed_by_default(self):
        cases = (
            ("      subroutine s\n      end\n", ()),
            (ANNOTATED, ("--stage-script", "timings_convert.py")),
        )
        for text, options in cases:
            with self.subTest(options=options):
                src = self.tmp / "in.F"
                dst = self.tmp / "out.F"
                if dst.exists():
                    dst.unlink()
                src.write_text(text)
                result = subprocess.run(
                    [sys.executable, str(self.script), *options,
                     "-i", str(src), "-o", str(dst)],
                    capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertTrue(dst.exists())
                self.assertFalse(src.exists())

    def test_no_clean_keeps_input(self):
        cases = (
            ("      subroutine s\n      end\n", ()),
            (ANNOTATED, ("--stage-script", "timings_convert.py")),
        )
        for text, options in cases:
            with self.subTest(options=options):
                src = self.tmp / "in.F"
                dst = self.tmp / "out.F"
                if dst.exists():
                    dst.unlink()
                src.write_text(text)
                result = subprocess.run(
                    [sys.executable, str(self.script), "--no-clean", *options,
                     "-i", str(src), "-o", str(dst)],
                    capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertTrue(dst.exists())
                self.assertTrue(src.exists())

    def test_failed_stage_keeps_input(self):
        src = self.tmp / "in.F"
        dst = self.tmp / "out.F"
        src.write_text("!$croco timings stopp\n")
        result = subprocess.run(
            [sys.executable, str(self.script),
             "--stage-script", "timings_convert.py",
             "-i", str(src), "-o", str(dst)],
            capture_output=True, text=True)
        self.assertEqual(result.returncode, 1)
        self.assertFalse(dst.exists())
        self.assertTrue(src.exists())

    def test_missing_stage_script(self):
        for name in ("nope.py", "nope/missing.py"):
            with self.subTest(name=name):
                result, out = self.run_stages(ANNOTATED, "--stage-script", name)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("no stage script", result.stderr)
                self.assertIsNone(out)

    def test_stage_script_with_absolute_path(self):
        path = str(STAGE_DIR / "change_loops_gpu.py")
        result, out = self.run_stages(LOOPS_SRC, "--stage-script", path)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("!$acc loop private(FC1D) vector", out)

    def test_stage_script_with_relative_path(self):
        result, out = self.run_stages(
            LOOPS_SRC, "--stage-script", "python/stage_scripts/change_loops_gpu.py",
            cwd=self.tmp)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("!$acc loop private(FC1D) vector", out)


if __name__ == "__main__":
    unittest.main()
