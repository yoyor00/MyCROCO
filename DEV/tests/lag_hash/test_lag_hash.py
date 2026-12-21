"""Regression tests for LAGRANGIAN/lagr_trajectools.F90:lag_hash_unit.

The original SplitMix64 implementation relied on signed 64-bit overflow,
which is undefined in Fortran and gets miscompiled by optimized gfortran
and ifx builds.  These tests compile the function extracted from the real
source file at several optimization levels and with every available
compiler, and check that it produces the same reproducible values.
"""

import hashlib
import shutil
import struct
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / "LAGRANGIAN" / "lagr_trajectools.F90"

# SHA-256 of the driver output for the overflow-safe implementation.
NEW_OUTPUT_SHA256 = (
    "88bdc4d830ef0978932557f0d691531b7d14464b6b14d4bf354f310cc74eed4f"
)
# SHA-256 of the driver output for the original SplitMix64 implementation
# (compiled at -O0 with ORIGINAL_LAGRANGIAN_HASH defined).
OLD_OUTPUT_SHA256 = (
    "7817705724fcde2af6b22b2e003961310085a6345c0b5c3e8695723d2bc44ffb"
)

DRIVER = """\
program lag_hash_driver
  use lag_hash_test_mod, only: lag_hash_unit
  implicit none
  integer :: num, iic, draw_id
  integer(kind=8) :: bits
  real(kind=8) :: u

  do num = 0, 12
    do iic = 0, 3
      do draw_id = 1, 4
        u = lag_hash_unit(num, iic, draw_id)
        bits = transfer(u, 0_8)
        write(*, '(I0,1X,I0,1X,I0,1X,Z16.16)') num, iic, draw_id, bits
      end do
    end do
  end do
end program lag_hash_driver
"""


def available_compilers():
    return [
        (name, shutil.which(name))
        for name in ("gfortran", "ifx", "nvfortran")
        if shutil.which(name)
    ]


def extract_lag_hash_unit():
    lines = SOURCE.read_text().splitlines()
    start = None
    end = None
    for i, line in enumerate(lines):
        stripped = line.strip().lower()
        if start is None and stripped.startswith("pure function lag_hash_unit"):
            start = i
        elif start is not None and stripped == "end function lag_hash_unit":
            end = i
            break
    if start is None or end is None:
        raise AssertionError("lag_hash_unit not found in {0}".format(SOURCE))
    return "\n".join(lines[start:end + 1])


def module_source():
    return (
        "module lag_hash_test_mod\n"
        "  implicit none\n"
        "  integer, parameter :: rsh = 8\n"
        "contains\n"
        "{0}\n"
        "end module lag_hash_test_mod\n"
    ).format(extract_lag_hash_unit())


def compile_and_run(compiler, flags=(), defines=()):
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        mod_file = tmp / "lag_hash_test_mod.F90"
        driver_file = tmp / "driver.F90"
        exe = tmp / "driver"
        mod_file.write_text(module_source())
        driver_file.write_text(DRIVER)
        cmd = [compiler, *flags, *["-D" + d for d in defines],
               str(mod_file), str(driver_file), "-o", str(exe)]
        result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(tmp))
        if result.returncode != 0:
            raise AssertionError(
                "compilation failed ({0}):\n{1}\n{2}".format(
                    " ".join(cmd), result.stdout, result.stderr
                )
            )
        run = subprocess.run([str(exe)], capture_output=True, text=True, cwd=str(tmp))
        if run.returncode != 0:
            raise AssertionError(
                "run failed ({0}):\n{1}\n{2}".format(
                    " ".join(cmd), run.stdout, run.stderr
                )
            )
        return run.stdout


class TestLagHashUnit(unittest.TestCase):
    def test_same_values_across_gfortran_optimization_levels(self):
        gfortran = shutil.which("gfortran")
        if not gfortran:
            self.skipTest("gfortran not available")
        flag_sets = [
            ("-O0",),
            ("-O1",),
            ("-O2",),
            ("-O2", "-march=native"),
            ("-O3",),
        ]
        outputs = {}
        for flags in flag_sets:
            with self.subTest(flags=flags):
                outputs[flags] = compile_and_run(gfortran, flags)
        reference = outputs[("-O0",)]
        self.assertEqual(
            hashlib.sha256(reference.encode()).hexdigest(), NEW_OUTPUT_SHA256
        )
        for flags, output in outputs.items():
            self.assertEqual(output, reference, flags)

    def test_same_values_across_available_compilers(self):
        compilers = available_compilers()
        if not compilers:
            self.skipTest("no Fortran compiler available")
        for name, path in compilers:
            with self.subTest(compiler=name):
                output = compile_and_run(path, ("-O2",))
                self.assertEqual(
                    hashlib.sha256(output.encode()).hexdigest(),
                    NEW_OUTPUT_SHA256,
                )

    def test_values_are_varied_and_in_unit_interval(self):
        compilers = available_compilers()
        if not compilers:
            self.skipTest("no Fortran compiler available")
        output = compile_and_run(compilers[0][1], ("-O2",))
        values = [int(line.split()[3], 16) for line in output.splitlines()]
        self.assertGreater(len(values), 100)
        self.assertEqual(len(set(values)), len(values))
        floats = [struct.unpack(">d", struct.pack(">Q", v))[0] for v in values]
        self.assertTrue(all(0.0 <= v < 1.0 for v in floats))

    def test_original_macro_selects_splitmix64_implementation(self):
        compilers = available_compilers()
        if not compilers:
            self.skipTest("no Fortran compiler available")
        output = compile_and_run(
            compilers[0][1], ("-O0",), defines=("ORIGINAL_LAGRANGIAN_HASH",)
        )
        self.assertEqual(
            hashlib.sha256(output.encode()).hexdigest(), OLD_OUTPUT_SHA256
        )

    def test_box_muller_rejection_loop_terminates(self):
        compilers = available_compilers()
        if not compilers:
            self.skipTest("no Fortran compiler available")
        compiler = compilers[0][1]
        program = """\
program box_muller_check
  use lag_hash_test_mod, only: lag_hash_unit
  implicit none
  integer :: num, iic, draw_id, iter
  real(kind=8) :: v1, v2, rsq
  do num = 1, 2500
    do iic = 0, 2
      draw_id = 0
      do iter = 1, 100
        draw_id = draw_id + 1
        v1 = 2.0_8*lag_hash_unit(num, iic, draw_id) - 1.0_8
        draw_id = draw_id + 1
        v2 = 2.0_8*lag_hash_unit(num, iic, draw_id) - 1.0_8
        rsq = v1*v1 + v2*v2
        if (rsq > 0.0_8 .and. rsq < 1.0_8) exit
      end do
      if (iter > 100) then
        write(*, *) 'FAILED', num, iic
        stop 1
      end if
    end do
  end do
  write(*, *) 'OK'
end program box_muller_check
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            mod_file = tmp / "lag_hash_test_mod.F90"
            prog_file = tmp / "box_muller_check.F90"
            exe = tmp / "check"
            mod_file.write_text(module_source())
            prog_file.write_text(program)
            result = subprocess.run(
                [compiler, "-O2", str(mod_file), str(prog_file), "-o", str(exe)],
                capture_output=True, text=True, cwd=str(tmp),
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            run = subprocess.run(
                [str(exe)], capture_output=True, text=True, cwd=str(tmp)
            )
            self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
            self.assertIn("OK", run.stdout)


if __name__ == "__main__":
    unittest.main()
