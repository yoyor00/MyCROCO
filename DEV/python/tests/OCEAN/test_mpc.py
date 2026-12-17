"""Tests for OCEAN/python/stage_scripts/mpc.py."""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
OCEAN = ROOT / "OCEAN"
PYTHON_DIR = OCEAN / "python"
MPC = PYTHON_DIR / "stage_scripts" / "mpc.py"
COMPILE_STAGES = PYTHON_DIR / "compile_croco_stages.py"
GOLDEN = Path(__file__).resolve().parent / "data" / "mpc"
MAKE = shutil.which("gmake") or shutil.which("make")


class TestMpcNative(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.src = self.tmp / "in.F"
        self.dst = self.tmp / "out.F"

    def run_legacy(self, *args, data=None, cwd=None):
        return subprocess.run(
            [sys.executable, str(MPC), *args],
            input=data,
            capture_output=True,
            cwd=cwd or self.tmp,
        )

    def run_stage(self, *options, input_path=None, output_path=None):
        return subprocess.run(
            [sys.executable, str(MPC), *options,
             "-i", str(input_path or self.src),
             "-o", str(output_path or self.dst)],
            capture_output=True,
            cwd=self.tmp,
        )

    def assert_transform(self, data, expected):
        result = self.run_legacy(data=data.encode("latin-1"))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.decode("latin-1"), expected)

    # --- CLI -------------------------------------------------------------

    def test_script_is_executable(self):
        self.assertTrue(os.access(MPC, os.X_OK))

    def test_legacy_stdin_stdout(self):
        result = self.run_legacy(data=b"      x=1.\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, b"      x=1.D0\n")

    def test_legacy_one_argument_reads_file_to_stdout(self):
        self.src.write_bytes(b"      x=1.\n")
        result = self.run_legacy(str(self.src))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, b"      x=1.D0\n")

    def test_legacy_two_arguments_read_and_write_files(self):
        self.src.write_bytes(b"      x=1.\n")
        result = self.run_legacy(str(self.src), str(self.dst))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, b"")
        self.assertEqual(self.dst.read_bytes(), b"      x=1.D0\n")

    def test_stage_mode_and_fixed_form(self):
        self.src.write_bytes(b"      x=1.\n")
        for options in ((), ("--fixed-form",)):
            with self.subTest(options=options):
                self.dst.unlink(missing_ok=True)
                result = self.run_stage(*options)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(self.dst.read_bytes(), b"      x=1.D0\n")

    def test_in_place_stage_mode(self):
        self.src.write_bytes(b"      x=1.\n")
        result = self.run_stage(input_path=self.src, output_path=self.src)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.src.read_bytes(), b"      x=1.D0\n")

    def test_stdin_stdout_preserves_bytes_and_normalizes_newlines(self):
        data = b"      s='\xe9'\r\n      x=1.\r\n"
        result = self.run_legacy(data=data)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, b"      s='\xe9'\n      x=1.D0\n")

    def test_missing_input_fails_without_touching_output(self):
        self.dst.write_bytes(b"previous\n")
        result = self.run_stage(input_path=self.tmp / "missing.F")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("cannot read", result.stderr.decode())
        self.assertEqual(self.dst.read_bytes(), b"previous\n")

    @unittest.skipIf(
        hasattr(os, "geteuid") and os.geteuid() == 0,
        "root can read mode 0 files",
    )
    def test_unreadable_input_fails_without_touching_output(self):
        self.src.write_text("hidden\n")
        self.src.chmod(0)
        self.addCleanup(self.src.chmod, 0o600)
        result = self.run_stage()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("cannot read", result.stderr.decode())
        self.assertFalse(self.dst.exists())

    def test_output_write_error_fails(self):
        self.src.write_bytes(b"      x=1.\n")
        missing_dir = self.tmp / "missing" / "out.F"
        result = self.run_stage(output_path=missing_dir)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("cannot write", result.stderr.decode())

    def test_cli_errors(self):
        cases = (
            ("-i", str(self.src)),
            ("-o", str(self.dst)),
            ("-i", str(self.src), "-o", str(self.dst), "extra"),
            ("--bogus",),
            (str(self.src), str(self.dst), "third"),
        )
        for args in cases:
            with self.subTest(args=args):
                result = self.run_legacy(*args)
                self.assertNotEqual(result.returncode, 0)
                self.assertTrue(result.stderr)

    # --- transforms ------------------------------------------------------

    def test_comments_and_directives(self):
        data = (
            "C comment\n"
            "c comment\n"
            "! comment\n"
            "      \n"
            "      ! inline only\n"
            "      x = 1 ! trailing\n"
            "!$AGRIF_DO_NOT_TREAT\n"
            "C$A something\n"
            "!$acc parallel loop\n"
            "!$OMP PARALLEL DO\n"
            "C$OMP BARRIER\n"
            "      program p\n"
            "      end\n"
        )
        # !$ directives other than !$A... are dropped, as in mpc.F.
        expected = (
            "      x = 1\n"
            "!$AGRIF_DO_NOT_TREAT\n"
            "C$A something\n"
            "!$acc parallel loop\n"
            "C$OMP BARRIER\n"
            "      program p\n"
            "      end\n"
        )
        self.assert_transform(data, expected)

    def test_pos_directives_are_copied_unchanged(self):
        long_pos = "!$pos " + "x" * 130 + " 1. 'a"
        data = (
            "!$pos region a1=1. ! not a comment  \n"
            "!$POS END\n"
            + long_pos + "\n"
            "!$Pos mixed case is not matched\n"
            "C$pos is a normal C$ directive\n"
            "      x=1.\n"
        )
        expected = (
            "!$pos region a1=1. ! not a comment  \n"
            "!$POS END\n"
            + long_pos + "\n"
            "C$pos is a normal C$ directive\n"
            "      x=1.D0\n"
        )
        self.assert_transform(data, expected)

    def test_pos_directives_do_not_change_state(self):
        # A !$pos line between a parallel directive and its tile loop
        # must not disturb the loop rewrite or the zig-zag direction.
        data = (
            "C$OMP PARALLEL PRIVATE(tile)\n"
            "!$pos here\n"
            "      do tile=0,NSUB_X*NSUB_E-1\n"
            "      enddo\n"
        )
        expected = (
            "C$OMP PARALLEL PRIVATE(trd,subs, tile), SHARED(numthreads)\n"
            "!$pos here\n"
            "       do trd=0,numthreads-1\n"
            "        subs=NSUB_X*NSUB_E/numthreads\n"
            "         do tile=subs*trd,subs*(trd+1)-1,+1\n"
            "         enddo\n"
            "       enddo\n"
        )
        self.assert_transform(data, expected)

    def test_inline_comments_and_single_quotes(self):
        data = (
            "      print *, 'a!b'\n"
            '      print *, "a!b"\n'
            "      print *, 'it''s'\n"
        )
        expected = (
            "      print *, 'a!b'\n"
            '      print *, "a\n'
            "      print *, 'it''s'\n"
        )
        self.assert_transform(data, expected)

    def test_unmatched_quote_diagnostic(self):
        data = "      print *, 'unclosed\n      x=1.\n"
        expected = (
            "\n"
            "      ERROR: unmatched quote on line   1 in .i file.\n"
            "\n"
            "      print *, 'unclosed\n"
            "      x=1.D0\n"
        )
        self.assert_transform(data, expected)

    def test_integer_declarations(self):
        data = (
            "      INTEGER I\n"
            "      integer*8 J\n"
            "      INTEGER(4) K\n"
            "      integer*2 L\n"
            "      integer :: M\n"
            "      integer N, O\n"
            "      integer\n"
        )
        expected = (
            "      INTEGER*4 I\n"
            "      integer*8 J\n"
            "      INTEGER(4) K\n"
            "      integer*2 L\n"
            "      integer*4 :: M\n"
            "      integer*4 N, O\n"
            "      integer*4\n"
        )
        self.assert_transform(data, expected)

    def test_real_constants(self):
        data = (
            "      x=1.\n"
            "      y=.1\n"
            "      z=1.2e+14\n"
            "      a=1.0_r8\n"
            "      b=2.4_e8+3\n"
            "      c=1.0_4\n"
            "      d=9.81\n"
            "      e=1.eq.i\n"
            "      write(*,10) F8.4, e12.5\n"
            "      f=.5e-8\n"
            "      g=1.2d+3\n"
            "      h=1.2D+3\n"
        )
        expected = (
            "      x=1.D0\n"
            "      y=.1D0\n"
            "      z=1.2D+14\n"
            "      a=1.0D0\n"
            "      b=2.4D+3\n"
            "      c=1.0_4\n"
            "      d=9.81D0\n"
            "      e=1.eq.i\n"
            "      write(*,10) F8.4, e12.5\n"
            "      f=.5D-8\n"
            "      g=1.2D+3\n"
            "      h=1.2D+3\n"
        )
        self.assert_transform(data, expected)

    def test_zigzag_tile_loops(self):
        data = (
            "      do tile=my_first,my_last\n"
            "      x=1\n"
            "      enddo\n"
            "      do tile = my_tile_range\n"
            "      y=2\n"
            "      enddo\n"
        )
        expected = (
            "      do tile=my_first,my_last,+1\n"
            "      x=1\n"
            "      enddo\n"
            "      do tile = my_last,my_first,-1\n"
            "      y=2\n"
            "      enddo\n"
        )
        self.assert_transform(data, expected)

    def test_directive_list_rewrites(self):
        cases = (
            (
                "C$OMP PARALLEL SHARED(a,b) PRIVATE(tile)\n",
                "C$OMP PARALLEL SHARED(numthreads, a,b) "
                "PRIVATE(trd,subs, tile)\n",
            ),
            (
                "C$OMP PARALLEL PRIVATE(tile)\n",
                "C$OMP PARALLEL PRIVATE(trd,subs, tile), "
                "SHARED(numthreads)\n",
            ),
            (
                "C$OMP PARALLEL LOCAL(tile)\n",
                "C$OMP PARALLEL LOCAL(trd,subs, tile), "
                "SHARED(numthreads)\n",
            ),
        )
        for data, expected in cases:
            with self.subTest(data=data):
                self.assert_transform(data, expected)

    def test_directive_missing_brackets(self):
        data = (
            "C$OMP PARALLEL LOCAL(tile\n"
            "C$OMP PARALLEL SHARED(a\n"
        )
        expected = (
            "### ERROR: No closing bracket in local/private list.\n"
            "C$OMP PARALLEL LOCAL(tile\n"
            "### ERROR: No closing bracket in shared list.\n"
            "C$OMP PARALLEL SHARED(a\n"
        )
        self.assert_transform(data, expected)

    def test_long_directive_split(self):
        data = (
            "C$OMP PARALLEL PRIVATE(tile) SHARED("
            + ",".join("v%03d" % i for i in range(8))
            + ")\n"
        )
        expected = (
            "C$OMP PARALLEL PRIVATE(trd,subs, tile) SHARED(numthreads, \n"
            "C$&               v000,v001,v002,v003,v004,v005,v006,v007)\n"
        )
        self.assert_transform(data, expected)

    def test_long_directive_split_skips_negative_index_writes(self):
        # Legacy out-of-bounds shift: the first character is dropped
        # deterministically when its destination index is negative.
        data = (
            "C$OMP PARALLEL PRIVATE(tile) SHARED("
            + ",".join("v%03d" % i for i in range(12))
            + ")\n"
        )
        expected = (
            "C$OMP PARALLEL PRIVATE(trd,subs, tile) SHARED(numthreads, \n"
            "00,v001,v002,v003,v004,v005,v006,v007,v008,v009,v010,v011)\n"
        )
        self.assert_transform(data, expected)

    def test_nested_parallel_tile_loops(self):
        data = (
            "C$OMP PARALLEL PRIVATE(tile)\n"
            "      do tile=0,NSUB_X*NSUB_E-1\n"
            "      x=1.\n"
            "      enddo\n"
            "C$OMP PARALLEL PRIVATE(tile)\n"
            "      do tile=0,NSUB_X*NSUB_E-1\n"
            "      x=2.\n"
            "      enddo\n"
        )
        expected = (
            "C$OMP PARALLEL PRIVATE(trd,subs, tile), SHARED(numthreads)\n"
            "       do trd=0,numthreads-1\n"
            "        subs=NSUB_X*NSUB_E/numthreads\n"
            "         do tile=subs*trd,subs*(trd+1)-1,+1\n"
            "      x=1.D0\n"
            "         enddo\n"
            "       enddo\n"
            "C$OMP PARALLEL PRIVATE(trd,subs, tile), SHARED(numthreads)\n"
            "       do trd=0,numthreads-1\n"
            "        subs=NSUB_X*NSUB_E/numthreads\n"
            "         do tile=subs*(trd+1)-1,subs*trd,-1\n"
            "      x=2.D0\n"
            "         enddo\n"
            "       enddo\n"
        )
        self.assert_transform(data, expected)

    def test_line_folding_and_long_line_truncation(self):
        data = "      x = " + "a" * 130 + "\n"
        expected = (
            "      x = " + "a" * 61 + "\n"
            "     &" + " " * 17 + "a" * 49 + "\n"
        )
        self.assert_transform(data, expected)

        truncated = "      x=1" + " " * 116 + "TAIL\n"
        self.assert_transform(truncated, "      x=1\n")

    def test_short_lines_are_dropped(self):
        self.assert_transform("123456\n      x\n", "      x\n")

    def test_mpc_error_cases(self):
        split_line = "      " + " " * 28 + "*" * 80 + "x\n"
        expected_line = (
            " MPC ERROR: Cannot split line\n"
            + " " * 34 + "*" * 38 + "\n"
            + "*\n"
            + "     &" + " " * 24 + "*" * 41 + "x\n"
        )
        self.assert_transform(split_line, expected_line)

        split_directive = "C$" + "X" * 70 + " LOCAL(tile)\n"
        self.assert_transform(
            split_directive, " MPC ERROR: Cannot split directive.\n\n\n"
        )
        self.assert_transform(
            "      x=1.\n" + split_directive,
            "      x=1.D0\n"
            " MPC ERROR: Cannot split directive.\n"
            "C$XXXXXXXXXXXXXXXXXXXXXXXXXXXXXX\n"
            ",subs, tile), SHARED(numthreads)\n",
        )

    # --- parity with the original Fortran mpc ----------------------------

    def test_golden_files_match_fortran_mpc(self):
        inputs = sorted(GOLDEN.glob("*.in.f"))
        self.assertTrue(inputs, GOLDEN)
        for src in inputs:
            with self.subTest(case=src.name):
                expected = src.with_name(src.name[: -len(".in.f")] + ".out.f")
                result = self.run_stage("--fixed-form", input_path=src)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(self.dst.read_bytes(), expected.read_bytes())

    # --- integration -----------------------------------------------------

    def test_compile_stages_integration(self):
        src = self.tmp / "stage_in.F"
        dst = self.tmp / "stage_out.F"
        src.write_text("      INTEGER I\n      x=1.\n")
        result = subprocess.run(
            [sys.executable, str(COMPILE_STAGES), "--script", "mpc.py",
             "--fixed-form", "-i", str(src), "-o", str(dst)],
            cwd=self.tmp, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(dst.read_text(), "      INTEGER*4 I\n      x=1.D0\n")
        self.assertFalse(src.exists())

        # Failure leaves the input in place and does not create the output.
        src.write_text("      x=1.\n")
        bad_dst = self.tmp / "missing" / "out.F"
        result = subprocess.run(
            [sys.executable, str(COMPILE_STAGES), "--script", "mpc.py",
             "--fixed-form", "-i", str(src), "-o", str(bad_dst)],
            cwd=self.tmp, capture_output=True, text=True,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue(src.exists())
        self.assertFalse(bad_dst.exists())

    @unittest.skipUnless(MAKE, "GNU make not available")
    def test_makefile_uses_python_mpc_for_tools(self):
        build = self.tmp / "build"
        build.mkdir()
        shutil.copyfile(OCEAN / "Makefile", build / "Makefile")
        shutil.copyfile(OCEAN / "Makedefs.generic", build / "Makedefs")
        shutil.copyfile(OCEAN / "Makedefs.stages", build / "Makedefs.stages")
        mpc_dst = build / "python" / "stage_scripts" / "mpc.py"
        mpc_dst.parent.mkdir(parents=True)
        shutil.copyfile(MPC, mpc_dst)
        for name in ("ncjoin.F", "ncrename.F", "lenstr.o"):
            (build / name).touch()
        result = subprocess.run(
            [MAKE, "-n", "-f", str(build / "Makefile"), "ncjoin", "ncrename",
             "CPP1=cpp", "CFT1=gfortran"],
            cwd=build, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("./python/stage_scripts/mpc.py", result.stdout)
        self.assertNotIn("./mpc ", result.stdout)
        self.assertNotIn("mpc.F", result.stdout)
        self.assertNotIn("mpc: mpc.F", result.stdout)
        self.assertNotRegex(result.stdout, r"(^|\s)mpc(\s|$)")


if __name__ == "__main__":
    unittest.main()
