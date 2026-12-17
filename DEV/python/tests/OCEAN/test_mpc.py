"""Tests for OCEAN/python/stage_scripts/mpc.py."""

import os
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[4]
PYTHON_DIR = ROOT / "OCEAN" / "python"
MPC = PYTHON_DIR / "stage_scripts" / "mpc.py"
COMPILE_STAGES = PYTHON_DIR / "compile_croco_stages.py"


def write_exe(path: Path, body: str) -> None:
    path.write_text("#!/bin/sh\n" + body)
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


class TestMpcStage(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.src = self.tmp / "in.F"
        self.dst = self.tmp / "out.F"

    def run_mpc(self, *options, env=None, cwd=None,
                input_path=None, output_path=None):
        full_env = os.environ.copy()
        full_env.pop("CROCO_MPC", None)
        if env:
            full_env.update(env)
        return subprocess.run(
            [sys.executable, str(MPC), *options,
             "-i", str(input_path or self.src),
             "-o", str(output_path or self.dst)],
            capture_output=True, text=True, env=full_env, cwd=cwd or self.tmp,
        )

    def test_default_executable_uses_stdin_and_stdout_without_arguments(self):
        write_exe(
            self.tmp / "mpc",
            'printf "%s" "$#" > args.txt\n'
            'for arg in "$@"; do printf " %s" "$arg" >> args.txt; done\n'
            "cat\n",
        )
        self.src.write_bytes(b"      program p\n      end\n")
        result = self.run_mpc()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.tmp / "args.txt").read_text(), "0")
        self.assertEqual(self.dst.read_bytes(), b"      program p\n      end\n")

    def test_croco_mpc_override_is_used(self):
        write_exe(self.tmp / "mpc", "printf DEFAULT\n")
        alt = self.tmp / "alt_mpc"
        write_exe(alt, "printf OVERRIDE\n")
        self.src.write_text("input\n")
        result = self.run_mpc(env={"CROCO_MPC": str(alt)})
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.dst.read_text(), "OVERRIDE")

    def test_empty_croco_mpc_falls_back_to_default(self):
        write_exe(self.tmp / "mpc", "printf DEFAULT\n")
        self.src.write_text("input\n")
        result = self.run_mpc(env={"CROCO_MPC": ""})
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.dst.read_text(), "DEFAULT")

    def test_fixed_form_is_accepted(self):
        write_exe(self.tmp / "mpc", "cat\n")
        self.src.write_text("input\n")
        for options in ((), ("--fixed-form",)):
            with self.subTest(options=options):
                self.dst.unlink(missing_ok=True)
                result = self.run_mpc(*options)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(self.dst.read_text(), "input\n")

    def test_input_is_preserved(self):
        write_exe(self.tmp / "mpc", "cat\n")
        self.src.write_text("keep me\n")
        result = self.run_mpc()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.src.read_text(), "keep me\n")

    def test_in_place_input_and_output(self):
        write_exe(self.tmp / "mpc", "cat\n")
        self.src.write_text("in place\n")
        result = self.run_mpc(input_path=self.src, output_path=self.src)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.src.read_text(), "in place\n")

    def test_missing_input_fails_without_touching_output(self):
        result = self.run_mpc(input_path=self.tmp / "missing.F")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("cannot read", result.stderr)
        self.assertFalse(self.dst.exists())

    @unittest.skipIf(
        hasattr(os, "geteuid") and os.geteuid() == 0,
        "root can read mode 0 files",
    )
    def test_unreadable_input_fails_without_touching_output(self):
        self.src.write_text("hidden\n")
        self.src.chmod(0)
        self.addCleanup(self.src.chmod, 0o600)
        result = self.run_mpc()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("cannot read", result.stderr)
        self.assertFalse(self.dst.exists())

    def test_stderr_on_success_is_forwarded(self):
        write_exe(self.tmp / "mpc", 'cat\nprintf "note\\n" >&2\n')
        self.src.write_text("input\n")
        result = self.run_mpc()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("note", result.stderr)
        self.assertEqual(self.dst.read_text(), "input\n")

    def test_signal_failure_maps_to_shell_status(self):
        write_exe(self.tmp / "mpc", "kill -TERM $$\n")
        self.src.write_text("input\n")
        result = self.run_mpc()
        self.assertEqual(result.returncode, 143)
        self.assertIn("signal 15", result.stderr)
        self.assertFalse(self.dst.exists())

    def test_failure_propagates_without_touching_output(self):
        write_exe(self.tmp / "mpc", 'printf BAD\nprintf "boom\\n" >&2\nexit 7\n')
        self.src.write_text("keep me\n")
        result = self.run_mpc()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("boom", result.stderr)
        self.assertFalse(self.dst.exists())
        self.assertEqual(self.src.read_text(), "keep me\n")

        self.dst.write_text("previous\n")
        result = self.run_mpc()
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(self.dst.read_text(), "previous\n")
        self.assertEqual(self.src.read_text(), "keep me\n")

    def test_missing_executable_fails_cleanly(self):
        self.src.write_text("keep me\n")
        result = self.run_mpc(
            env={"CROCO_MPC": str(self.tmp / "does_not_exist")}
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("mpc.py", result.stderr)
        self.assertFalse(self.dst.exists())
        self.assertEqual(self.src.read_text(), "keep me\n")

    def test_compile_stages_cleans_input_only_on_success(self):
        write_exe(self.tmp / "mpc", "cat\n")
        src = self.tmp / "stage_in.F"
        dst = self.tmp / "stage_out.F"
        src.write_text("stage input\n")
        result = subprocess.run(
            [sys.executable, str(COMPILE_STAGES), "--script", "mpc.py",
             "-i", str(src), "-o", str(dst)],
            cwd=self.tmp, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(dst.read_text(), "stage input\n")
        self.assertFalse(src.exists())

        write_exe(self.tmp / "mpc", "exit 3\n")
        src.write_text("stage input\n")
        dst.unlink()
        result = subprocess.run(
            [sys.executable, str(COMPILE_STAGES), "--script", "mpc.py",
             "-i", str(src), "-o", str(dst)],
            cwd=self.tmp, capture_output=True, text=True,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue(src.exists())
        self.assertFalse(dst.exists())


if __name__ == "__main__":
    unittest.main()
