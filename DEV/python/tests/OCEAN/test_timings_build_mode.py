"""Timing annotations are converted exactly when CPPFLAGS has -DCROCO_TIMINGS."""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


OCEAN = Path(__file__).resolve().parents[4] / "OCEAN"
MAKE = shutil.which("gmake") or shutil.which("make")
FLAG = "-DCROCO_TIMINGS"
STAGE = "--script timings_convert.py"
MPC = "--script mpc.py"


@unittest.skipUnless(MAKE, "GNU make not available")
class TestTimingsBuildMode(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        for name in ("fixed.F", "free.F90", "step.F", "timings.F90", "mpc.F"):
            (self.tmp / name).touch()

    def make(self, makefile, *args):
        # CPPFLAGS1 is the value jobcomp writes into Makedefs, so these runs
        # are what a later plain `make` in Compile/ does.
        return subprocess.run(
            [MAKE, "-n", "-f", str(makefile), *args, "CPP1=cpp", "CFT1=gfortran"],
            cwd=self.tmp, text=True, capture_output=True,
        )

    def test_converter_follows_the_cpp_flag(self):
        cases = (
            ("CPPFLAGS1=", False),
            ("CPPFLAGS1=" + FLAG, True),
            ("CPPFLAGS1=" + FLAG + "=1", True),
            ("CPPFLAGS1=-DCROCO_TIMINGS_X", False),
            # the former make variable alone no longer selects the mode
            ("CROCO_TIMINGS=1", False),
        )
        for target in ("fixed.o", "free.o"):
            for arg, enabled in cases:
                with self.subTest(target=target, arg=arg):
                    result = self.make(OCEAN / "Makedefs.generic", target, arg)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(STAGE in result.stdout, enabled)

    def test_timings_module_is_built_first_only_when_enabled(self):
        # make depend scans the sources, where the annotations are comments
        for template in ("Makedefs.generic", "Makedefs.generic.AGRIF"):
            shutil.copyfile(OCEAN / template, self.tmp / "Makedefs")
            shutil.copyfile(OCEAN / "Makedefs.stages", self.tmp / "Makedefs.stages")
            for flags, enabled in (("", False), (FLAG, True)):
                with self.subTest(template=template, flags=flags):
                    result = self.make(OCEAN / "Makefile", "step.o", "CPPFLAGS1=" + flags)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual("timings.F90" in result.stdout, enabled)

    def test_generic_mpc_is_a_post_stage_only_for_fixed_form(self):
        for target in ("fixed.o", "fixed.f", "free.o", "free.f90"):
            with self.subTest(target=target):
                result = self.make(OCEAN / "Makedefs.generic", target)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertNotIn("| ./mpc", result.stdout)
                self.assertNotRegex(result.stdout, r"cat .*mpc")
                if target.startswith("fixed"):
                    self.assertIn(MPC, result.stdout)
                else:
                    self.assertNotIn(MPC, result.stdout)
                    self.assertNotIn("./mpc", result.stdout)

        for target in ("fixed.o", "fixed.f"):
            with self.subTest(target=target, openacc=True):
                result = self.make(
                    OCEAN / "Makedefs.generic", target,
                    "CPPFLAGS1=-DCROCO_OPENACC",
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                loops = result.stdout.find("--script change_loops_gpu.py")
                mpc = result.stdout.find(MPC)
                self.assertNotEqual(loops, -1, result.stdout)
                self.assertNotEqual(mpc, -1, result.stdout)
                self.assertLess(loops, mpc)

    def test_agrif_converts_timings_before_mpc_and_conv(self):
        for target in ("fixed.o", "fixed.f", "free.o", "free.f90"):
            fixed = target.startswith("fixed")
            for flags, enabled in (
                ("", False),
                (FLAG, True),
                (FLAG + "=1", True),
                ("-DCROCO_TIMINGS_X", False),
            ):
                with self.subTest(target=target, flags=flags):
                    result = self.make(
                        OCEAN / "Makedefs.generic.AGRIF", target, "CPPFLAGS1=" + flags
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertNotIn("| ./mpc", result.stdout)
                    self.assertNotRegex(result.stdout, r"cat .*mpc")
                    self.assertEqual(STAGE in result.stdout, enabled)
                    if fixed:
                        mpc = result.stdout.find(MPC)
                        conv = result.stdout.find("./conv")
                        self.assertNotEqual(mpc, -1, result.stdout)
                        self.assertNotEqual(conv, -1, result.stdout)
                        self.assertLess(mpc, conv)
                        if enabled:
                            stage = result.stdout.find(STAGE)
                            self.assertLess(stage, mpc)
                    else:
                        self.assertNotIn(MPC, result.stdout)
                        self.assertNotIn("./mpc", result.stdout)
                        if enabled:
                            stage = result.stdout.find(STAGE)
                            conv = result.stdout.find("./conv")
                            self.assertNotEqual(stage, -1, result.stdout)
                            self.assertNotEqual(conv, -1, result.stdout)
                            self.assertLess(stage, conv)

    def test_agrif_math_stage_runs_after_conv(self):
        math = "--script inject_math_bit_identical.py"
        for target in ("fixed.o", "free.o"):
            with self.subTest(target=target):
                result = self.make(
                    OCEAN / "Makedefs.generic.AGRIF", target,
                    "CPPFLAGS1=" + FLAG + " -DCROCO_BIT_IDENTICAL_RUN",
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                timings = result.stdout.find(STAGE)
                conv = result.stdout.find("./conv")
                inject = result.stdout.find(math)
                self.assertNotIn(-1, (timings, conv, inject), result.stdout)
                self.assertLess(timings, conv)
                self.assertLess(conv, inject)
                if target.startswith("fixed"):
                    mpc = result.stdout.find(MPC)
                    self.assertNotEqual(mpc, -1, result.stdout)
                    self.assertLess(mpc, conv)

    def test_agrif_timings_module_uses_own_rule(self):
        result = self.make(
            OCEAN / "Makedefs.generic.AGRIF", "timings.o", "CPPFLAGS1=" + FLAG
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("timings.F90", result.stdout)
        self.assertIn("timings_preproc.f90", result.stdout)
        self.assertIn("gfortran -c", result.stdout)
        self.assertNotIn("./conv", result.stdout)
        self.assertNotIn("compile_croco_stages.py", result.stdout)


if __name__ == "__main__":
    unittest.main()
