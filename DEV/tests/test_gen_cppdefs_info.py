import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "OCEAN"))
import gen_cppdefs_info as gi

SCRIPT = Path(__file__).resolve().parents[2] / "OCEAN" / "gen_cppdefs_info.py"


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
    def test_names_are_collected_outside_comments(self):
        hdr = self.write(
            "cppdefs_dev.h",
            "#define TRACERS            /* Compute at least one tracer */\n"
            "#ifndef NTRA_T3DMIX\n"
            "# define NTRA_T3DMIX 2\n"
            "#endif\n"
            "#if defined(WJ_GRADP) && defined PGF_BASIC_JACOBIAN\n"
            "#endif\n"
            "/* #define COMMENTED_OUT */\n"
            "// #define ALSO_COMMENTED\n"
            "#ifdef __GNUC__\n"
            "#endif\n"
            "#define HZR Hz   /* alias, despite the comment */\n"
            "#define DOLOOP2D(i,j) do j\n",
        )
        whitelist, aliases = gi.read_whitelist([str(hdr)])
        self.assertEqual(
            whitelist,
            {"TRACERS", "NTRA_T3DMIX", "WJ_GRADP", "PGF_BASIC_JACOBIAN", "HZR", "DOLOOP2D"},
        )
        self.assertEqual(aliases, {"HZR"})

    def test_missing_header_warns_but_keeps_going(self):
        hdr = self.write("cppdefs_dev.h", "#define FOO\n")
        whitelist, _ = gi.read_whitelist([str(self.tmp / "nope.h"), str(hdr)])
        self.assertIn("FOO", whitelist)


class TestFormatting(unittest.TestCase):
    def test_toggle_value_and_alias(self):
        self.assertEqual(gi.format_key("TRACERS", ""), "TRACERS")
        self.assertEqual(gi.format_key("WJ_GRADP", "0.125"), "WJ_GRADP=0.125")
        self.assertEqual(
            gi.format_key("SINGLE", "NSUB_X*NSUB_E,NSUB_X*NSUB_E"),
            "SINGLE=NSUB_X*NSUB_E,NSUB_X*NSUB_E",
        )
        self.assertIsNone(gi.format_key("HZR", "Hz"))
        self.assertIsNone(gi.format_key("NTRA_T3DMIX", "NT"))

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

    def test_configuration_files_are_listed(self):
        import hashlib

        bodies = {
            "cppdefs.h": "#define FOO\n",
            "param.h": "      integer nx\n",
            "step.F": "      x = 1\n",
        }
        for name, body in bodies.items():
            self.write(name, body)
        lst = self.write("local_files.txt", "step.F cppdefs.h param.h\n")
        expected = " ".join(
            f"{name}({hashlib.md5(body.encode()).hexdigest()[:8]})"
            for name, body in sorted(bodies.items())
        )
        self.assertEqual(gi.get_local_files(str(lst)), expected)


class TestGenerator(TempDirTest):
    DEV = (
        "#define TRACERS   /* at least one tracer */\n"
        "#define HZR Hz\n"
        "#define MPI_COMM_WORLD ocean_grid_comm\n"
        "#define DOLOOP2D(i,j) for (i)\n"
        "#define SINGLE NSUB_X*NSUB_E,NSUB_X*NSUB_E\n"
        "#ifndef NTRA_T3DMIX\n"
        "# ifdef ACTIVE_TRACERS_ONLY\n"
        "#  define NTRA_T3DMIX 2\n"
        "# else\n"
        "#  define NTRA_T3DMIX NT\n"
        "# endif\n"
        "#endif\n"
    )

    def headers(self, cppdefs):
        # the non-MPI placeholder lives outside the scanned headers, as
        # in set_global_definitions.h
        self.write("cppdefs_dev.h", self.DEV + '#include "globdefs.h"\n')
        self.write("globdefs.h", "#undef MPI_COMM_WORLD\n#define MPI_COMM_WORLD 0\n")
        self.write("cppdefs.h", cppdefs + '#include "cppdefs_dev.h"\n')

    def test_valued_keys_keep_their_value(self):
        # a weight selected by defining WJ_GRADP must reach CPP-options,
        # while aliases and function-like macros are left out
        self.headers(
            "#define WJ_GRADP 0.5\n#define PGF_BASIC_JACOBIAN\n"
            "#define ACTIVE_TRACERS_ONLY\n"
        )
        keys = self.active_keys(self.emit("cppdefs.h", "cppdefs_dev.h"))
        self.assertIn("WJ_GRADP=0.5", keys)
        self.assertIn("PGF_BASIC_JACOBIAN", keys)
        self.assertIn("TRACERS", keys)
        self.assertIn("SINGLE=NSUB_X*NSUB_E,NSUB_X*NSUB_E", keys)
        self.assertNotIn("HZR", keys)
        self.assertFalse([k for k in keys if k.startswith(("MPI_COMM_WORLD", "NTRA_T3DMIX"))], keys)
        self.assertNotIn("DOLOOP2D", keys)

    def test_key_named_only_in_ifndef_is_kept(self):
        self.write("cppdefs_dev.h", "#ifndef ONLY_TESTED\n#endif\n")
        self.write("cppdefs.h", '#define ONLY_TESTED\n#include "cppdefs_dev.h"\n')
        keys = self.active_keys(self.emit("cppdefs.h", "cppdefs_dev.h"))
        self.assertIn("ONLY_TESTED", keys)

    def test_name_declared_as_alias_is_dropped_in_every_branch(self):
        # regression: NTRA_T3DMIX is declared 'NT' in one branch and '2'
        # in another, and was reported as NTRA_T3DMIX=NT; MPI_COMM_WORLD
        # gets a placeholder value 0 outside the scanned headers
        for cppdefs in ("", "#define ACTIVE_TRACERS_ONLY\n"):
            self.headers(cppdefs)
            keys = self.active_keys(self.emit("cppdefs.h", "cppdefs_dev.h"))
            self.assertIn("TRACERS", keys)
            self.assertFalse(
                [k for k in keys if k.startswith(("NTRA_T3DMIX", "MPI_COMM_WORLD"))], keys
            )

    def test_output_is_reproducible(self):
        # no build timestamp: two runs on the same inputs are identical
        self.headers("#define WJ_GRADP 0.5\n")
        first = self.emit("cppdefs.h", "cppdefs_dev.h")
        second = self.emit("cppdefs.h", "cppdefs_dev.h")
        self.assertEqual(first, second)
        self.assertNotIn("Build stamp", first)

    def test_unchanged_output_keeps_its_timestamp(self):
        # make runs the generator on every build: an unchanged module
        # must not be rewritten, or everything using it recompiles
        self.headers("#define WJ_GRADP 0.5\n")
        self.emit("cppdefs.h", "cppdefs_dev.h")
        out = self.tmp / "cppdefs_info.F90"
        os.utime(out, ns=(1_000_000_000, 1_000_000_000))
        self.emit("cppdefs.h", "cppdefs_dev.h")
        self.assertEqual(out.stat().st_mtime_ns, 1_000_000_000)
        self.headers("#define WJ_GRADP 0.25\n")
        self.assertIn("WJ_GRADP=0.25", self.emit("cppdefs.h", "cppdefs_dev.h"))
        self.assertNotEqual(out.stat().st_mtime_ns, 1_000_000_000)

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
