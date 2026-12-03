import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import gen_cppdefs_info as gi

SCRIPT = Path(__file__).resolve().parent.parent / "gen_cppdefs_info.py"


class TempDirTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)

    def write(self, name, text):
        path = self.tmp / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def run_cli(self, *args):
        return subprocess.run(
            [sys.executable, str(SCRIPT), *map(str, args)],
            cwd=self.tmp,
            capture_output=True,
            text=True,
        )

    def emit(self, cppdefs, dev):
        """Run the generator on the given headers, return the module text."""
        out = self.tmp / "cppdefs_info.F90"
        res = self.run_cli("--cppdefs", cppdefs, "--dev", dev, "-o", out.name)
        self.assertEqual(res.returncode, 0, res.stderr)
        return out.read_text()

    @staticmethod
    def active_keys(module_text):
        keys = []
        for line in module_text.splitlines():
            if "active_keys(" in line and " = '" in line:
                keys.append(line.split(" = '", 1)[1].rstrip("'"))
        return keys


class TestHeaderParsing(TempDirTest):
    def test_declarations_are_classified(self):
        # value-less defines are toggles even with a trailing C comment,
        # a body naming another identifier is an alias, everything else
        # is a value, and NAME(...) is a function-like macro.
        hdr = self.write(
            "cppdefs_dev.h",
            "#define TRACERS            /* Compute at least one tracer */\n"
            "#define HZR Hz\n"
            "#define WJ_GRADP 0.125\n"
            "#define DOLOOP2D(i,j) for (i)\n"
            "#ifndef NTRA_T3DMIX\n"
            "# define NTRA_T3DMIX 2\n"
            "#endif\n"
            "#ifdef PGF_BASIC_JACOBIAN\n"
            "# define WJ_GRADP 0.125\n"
            "#endif\n",
        )
        whitelist, kinds = gi.read_whitelist([str(hdr)])
        self.assertIn("TRACERS", whitelist)
        self.assertEqual(kinds["TRACERS"], "toggle")
        self.assertEqual(kinds["HZR"], "alias")
        self.assertEqual(kinds["WJ_GRADP"], "value")
        self.assertEqual(kinds["DOLOOP2D"], "function")
        self.assertEqual(kinds["NTRA_T3DMIX"], "value")

    def test_missing_header_warns_but_keeps_going(self):
        hdr = self.write("cppdefs_dev.h", "#define FOO\n")
        whitelist, kinds = gi.read_whitelist([str(self.tmp / "nope.h"), str(hdr)])
        self.assertIn("FOO", whitelist)
        self.assertEqual(kinds["FOO"], "toggle")


class TestFormatting(unittest.TestCase):
    def test_toggle_value_alias_and_function(self):
        self.assertEqual(gi.format_key("TRACERS", "", "toggle"), "TRACERS")
        self.assertEqual(gi.format_key("WJ_GRADP", "0.125", "value"), "WJ_GRADP=0.125")
        self.assertIsNone(gi.format_key("HZR", "Hz", "alias"))
        self.assertIsNone(gi.format_key("DOLOOP2D", "x", "function"))
        # known only from a -D option: no declaration, but a value
        self.assertEqual(gi.format_key("EXTRA", "3", None), "EXTRA=3")
        self.assertEqual(gi.format_key("EXTRA", "", None), "EXTRA")

    def test_local_files_are_chunked(self):
        text = " ".join(f"file{i:02d}.F(md5)" for i in range(8))
        fill = gi.format_string_fill("local_files", text)
        pieces = []
        for line in fill.splitlines():
            self.assertLessEqual(len(line), 80)
            pieces.append(line.split("'")[1])
        self.assertEqual("".join(pieces), text)

    def test_key_quotes_are_doubled(self):
        text = gi.format_keys_list(["A", "B='x'"])
        self.assertIn("B=''x''", text)


class TestLocalFiles(TempDirTest):
    def test_absent_list_is_unknown(self):
        self.assertEqual(gi.get_local_files(""), "unknown")
        self.assertEqual(gi.get_local_files(str(self.tmp / "nope")), "unknown")

    def test_empty_list_is_none(self):
        lst = self.write("local_files.txt", "")
        self.assertEqual(gi.get_local_files(str(lst)), "none")

    def test_configuration_files_are_not_listed(self):
        import hashlib

        body = "      x = 1\n"
        self.write("step.F", body)
        self.write("cppdefs.h", "#define FOO\n")
        self.write("param.h", "      integer nx\n")
        lst = self.write("local_files.txt", "cppdefs.h param.h step.F\n")
        digest = hashlib.md5(body.encode()).hexdigest()[:8]
        self.assertEqual(gi.get_local_files(str(lst)), f"step.F({digest})")


class TestGenerator(TempDirTest):
    DEV = (
        "#define TRACERS   /* at least one tracer */\n"
        "#define HZR Hz\n"
        "#define MPI_COMM_WORLD ocean_grid_comm\n"
        "#define DOLOOP2D(i,j) for (i)\n"
        "#define SINGLE NSUB_X*NSUB_E,NSUB_X*NSUB_E\n"
        "#ifndef NTRA_T3DMIX\n"
        "# define NTRA_T3DMIX 2\n"
        "#endif\n"
    )

    def headers(self, cppdefs):
        self.write("cppdefs_dev.h", self.DEV)
        self.write("cppdefs.h", cppdefs + '#include "cppdefs_dev.h"\n')

    def test_valued_keys_keep_their_value(self):
        # a weight selected by defining WJ_GRADP must reach CPP-options,
        # while aliases and function-like macros are left out
        self.headers("#define WJ_GRADP 0.5\n#define PGF_BASIC_JACOBIAN\n")
        keys = self.active_keys(self.emit("cppdefs.h", "cppdefs_dev.h"))
        self.assertIn("WJ_GRADP=0.5", keys)
        self.assertIn("PGF_BASIC_JACOBIAN", keys)
        self.assertIn("TRACERS", keys)
        self.assertIn("NTRA_T3DMIX=2", keys)
        self.assertIn("SINGLE=NSUB_X*NSUB_E,NSUB_X*NSUB_E", keys)
        self.assertNotIn("HZR", keys)
        self.assertNotIn("MPI_COMM_WORLD", keys)
        self.assertNotIn("DOLOOP2D", keys)

    def test_key_named_only_in_ifndef_is_kept(self):
        self.headers("")
        keys = self.active_keys(self.emit("cppdefs.h", "cppdefs_dev.h"))
        self.assertIn("NTRA_T3DMIX=2", keys)

    def test_output_is_reproducible(self):
        # no build timestamp: two runs on the same inputs are identical
        self.headers("#define WJ_GRADP 0.5\n")
        first = self.emit("cppdefs.h", "cppdefs_dev.h")
        second = self.emit("cppdefs.h", "cppdefs_dev.h")
        self.assertEqual(first, second)
        self.assertNotIn("Build stamp", first)

    def test_dash_I_does_not_touch_cppdefs(self):
        # regression: -I DIR used to append a bare DIR, which cpp read
        # as its output file and truncated cppdefs.h
        self.headers("")
        self.write("inc/extra.h", "/* nothing */\n")
        before = (self.tmp / "cppdefs.h").read_text()
        res = self.run_cli(
            "--cppdefs",
            "cppdefs.h",
            "--dev",
            "cppdefs_dev.h",
            "-I",
            "inc",
            "-o",
            "out.F90",
        )
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertEqual((self.tmp / "cppdefs.h").read_text(), before)

    def test_missing_cppdefs_fails(self):
        self.write("cppdefs_dev.h", self.DEV)
        res = self.run_cli(
            "--cppdefs", "missing.h", "--dev", "cppdefs_dev.h", "-o", "out.F90"
        )
        self.assertNotEqual(res.returncode, 0)

    def test_cpp_failure_fails(self):
        self.headers("")
        res = self.run_cli(
            "--cppdefs",
            "cppdefs.h",
            "--dev",
            "cppdefs_dev.h",
            "--cpp",
            "no-such-cpp",
            "-o",
            "out.F90",
        )
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("cannot run cpp", res.stderr)


if __name__ == "__main__":
    unittest.main()
