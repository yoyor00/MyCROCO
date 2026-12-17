"""The deterministic math injector and module are strictly opt-in."""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


OCEAN = Path(__file__).resolve().parents[4] / "OCEAN"
MAKE = shutil.which("gmake") or shutil.which("make")
FLAG = "-DCROCO_BIT_IDENTICAL_RUN"


@unittest.skipUnless(MAKE, "GNU make not available")
class TestMathBuildMode(unittest.TestCase):
    def test_injector_runs_only_for_enabled_fixed_and_free_form_builds(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "fixed.F").touch()
            (tmp / "free.F90").touch()
            for template in ("Makedefs.generic", "Makedefs.generic.AGRIF"):
                for target in ("fixed.o", "free.o"):
                    for flags, enabled in (("", False), (FLAG, True), (FLAG + "=1", True)):
                        with self.subTest(template=template, target=target, flags=flags):
                            result = subprocess.run(
                                [MAKE, "-n", "-f", str(OCEAN / template), target,
                                 "CPP1=cpp", "CFT1=gfortran", "CPPFLAGS=" + flags],
                                cwd=tmp, check=True, text=True, capture_output=True,
                            )
                            self.assertEqual(
                                "--script inject_math_bit_identical.py"
                                in result.stdout,
                                enabled,
                            )

    def test_stages_run_in_order_math_timings_loops(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "fixed.F").touch()
            result = subprocess.run(
                [MAKE, "-n", "-f", str(OCEAN / "Makedefs.generic"), "fixed.o",
                 "CPP1=cpp", "CFT1=gfortran",
                 "CPPFLAGS=" + FLAG + " -DCROCO_TIMINGS -DCROCO_OPENACC"],
                cwd=tmp, check=True, text=True, capture_output=True,
            )
            stages = [
                "--script inject_math_bit_identical.py",
                "--script timings_convert.py",
                "--script change_loops_gpu.py",
            ]
            positions = [result.stdout.find(stage) for stage in stages]
            self.assertNotIn(-1, positions, result.stdout)
            self.assertEqual(positions, sorted(positions))

    def test_loops_stage_only_with_croco_openacc(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "fixed.F").touch()
            (tmp / "free.F90").touch()
            for target in ("fixed.o", "free.o"):
                for flags, enabled in (
                    ("", False),
                    ("-DCROCO_OPENACC", True),
                    ("-DCROCO_OPENACC=1", True),
                    ("-DCROCO_OPENACC_X", False),
                ):
                    if target == "free.o":
                        enabled = False
                    with self.subTest(target=target, flags=flags):
                        result = subprocess.run(
                            [MAKE, "-n", "-f", str(OCEAN / "Makedefs.generic"), target,
                             "CPP1=cpp", "CFT1=gfortran", "CPPFLAGS=" + flags],
                            cwd=tmp, check=True, text=True, capture_output=True,
                        )
                        self.assertEqual(
                            "--script change_loops_gpu.py" in result.stdout, enabled)

    def test_module_is_only_in_the_enabled_object_list(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for template in ("Makedefs.generic", "Makedefs.generic.AGRIF"):
                shutil.copyfile(OCEAN / template, tmp / "Makedefs")
                shutil.copyfile(OCEAN / "Makedefs.stages", tmp / "Makedefs.stages")
                for flags, enabled in (("", False), (FLAG, True), (FLAG + "=1", True)):
                    with self.subTest(template=template, flags=flags):
                        result = subprocess.run(
                            [MAKE, "-s", "-f", str(OCEAN / "Makefile"),
                             "--eval=probe:;@echo $(SRCS90)", "probe", "CPPFLAGS=" + flags],
                            cwd=tmp, check=True, text=True, capture_output=True,
                        )
                        self.assertEqual("math_bit_identical.F90" in result.stdout, enabled)


if __name__ == "__main__":
    unittest.main()
