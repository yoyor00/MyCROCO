"""Timing annotations are converted exactly when CPPFLAGS has -DCROCO_TIMINGS."""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


OCEAN = Path(__file__).resolve().parents[2] / "OCEAN"
MAKE = shutil.which("gmake") or shutil.which("make")
FLAG = "-DCROCO_TIMINGS"
STAGE = "--stage-script timings_convert.py"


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
        shutil.copyfile(OCEAN / "Makedefs.generic", self.tmp / "Makedefs")
        for flags, enabled in (("", False), (FLAG, True)):
            with self.subTest(flags=flags):
                result = self.make(OCEAN / "Makefile", "step.o", "CPPFLAGS1=" + flags)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual("timings.F90" in result.stdout, enabled)

    def test_agrif_build_refuses_timings(self):
        result = self.make(OCEAN / "Makedefs.generic.AGRIF", "free.o", "CPPFLAGS1=")
        self.assertEqual(result.returncode, 0, result.stderr)
        for flags in (FLAG, FLAG + "=1"):
            with self.subTest(flags=flags):
                result = self.make(
                    OCEAN / "Makedefs.generic.AGRIF", "free.o", "CPPFLAGS1=" + flags
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("not supported with AGRIF", result.stderr)


if __name__ == "__main__":
    unittest.main()
