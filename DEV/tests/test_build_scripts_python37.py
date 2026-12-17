"""The Python scripts run by `make` must work with Python 3.7.

OCEAN/Makefile and the OCEAN/Makedefs.generic* templates run them with
$(PYTHON), and Python 3.7 is the oldest supported interpreter.  The checks
are static, so they run on any newer interpreter.  They are best effort:
dict union (3.9) or parenthesized context managers (3.10), for instance,
are not seen.
"""

import ast
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
import tokenize
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OCEAN = ROOT / "OCEAN"
MAKEFILES = ("Makefile", "Makedefs.generic", "Makedefs.generic.AGRIF")
# jobcomp copies OCEAN/*.py and OCEAN/python/ into Compile/, and
# DEV/inject_math_bit_identical.py into Compile/python/stage_scripts/ for
# --bit-identical-run.
SCRIPT_DIRS = (OCEAN, OCEAN / "python", OCEAN / "python" / "stage_scripts",
               ROOT / "DEV")
MINIMUM = (3, 7)
MAKE = shutil.which("gmake") or shutil.which("make")

SCRIPT_NAME = re.compile(r"(?:[\w-]+/)*[\w-]+\.py\b")
PYTHON_DEFINITION = re.compile(r"^\s*PYTHON\s*\??=")

# Standard library additions after Python 3.7 (best effort).
TOO_NEW_MODULES = {
    "graphlib": "3.9",
    "importlib.metadata": "3.8",
    "tomllib": "3.11",
    "zoneinfo": "3.9",
}
TOO_NEW_NAMES = {
    "argparse": {"BooleanOptionalAction": "3.9"},
    "contextlib": {"aclosing": "3.10", "chdir": "3.11"},
    "functools": {"cache": "3.9", "cached_property": "3.8",
                  "singledispatchmethod": "3.8"},
    "itertools": {"batched": "3.12", "pairwise": "3.10"},
    "math": {"comb": "3.8", "dist": "3.8", "isqrt": "3.8", "lcm": "3.9",
             "nextafter": "3.9", "perm": "3.8", "prod": "3.8", "ulp": "3.9"},
    "shlex": {"join": "3.8"},
    "typing": {"Annotated": "3.9", "Final": "3.8", "Literal": "3.8",
               "ParamSpec": "3.10", "Protocol": "3.8", "Self": "3.11",
               "TypeAlias": "3.10", "TypedDict": "3.8"},
}
# Methods of str, Path or int, whatever the object, and keyword arguments.
TOO_NEW_METHODS = {"bit_count": "3.10", "hardlink_to": "3.10",
                   "is_relative_to": "3.9", "removeprefix": "3.9",
                   "removesuffix": "3.9", "with_stem": "3.9"}
TOO_NEW_KEYWORDS = {"dirs_exist_ok": "3.8", "missing_ok": "3.8"}
# Subscripting these at run time (list[int]) needs Python 3.9.
BUILTIN_GENERICS = {"dict", "frozenset", "list", "set", "tuple", "type"}


def make_lines():
    """Yield (place, line) for the make file lines, comments excepted."""
    for name in MAKEFILES:
        text = (OCEAN / name).read_text()
        for number, line in enumerate(text.splitlines(), start=1):
            if not line.lstrip().startswith("#"):
                yield "{0}:{1}".format(name, number), line


def script_names():
    """(entry, stage) names in the make files.

    Entry scripts run as $(PYTHON) ./NAME; stage scripts are the names
    passed to compile_stages.py as --stage-script arguments.
    """
    entry, stage = set(), set()
    for _, line in make_lines():
        for match in SCRIPT_NAME.finditer(line):
            if line[:match.start()].endswith("$(PYTHON) ./"):
                entry.add(match.group())
            else:
                stage.add(match.group())
    return entry, stage


def script_path(name):
    for directory in SCRIPT_DIRS:
        if (directory / name).is_file():
            return directory / name
    raise AssertionError("{0} is named by make but not found".format(name))


def entry_scripts():
    return [script_path(name) for name in sorted(script_names()[0])]


def build_scripts():
    """Entry and stage scripts, plus the local modules they import."""
    entry, stage = script_names()
    paths = [script_path(name) for name in sorted(entry | stage)]
    index = 0
    while index < len(paths):
        tree = ast.parse(paths[index].read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                modules = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                modules = [node.module]
            else:
                continue
            for module in modules:
                path = next((d / (module + ".py") for d in SCRIPT_DIRS
                             if (d / (module + ".py")).is_file()), None)
                if path is not None and path not in paths:
                    paths.append(path)
        index += 1
    return paths


def parse(source, filename="<string>"):
    """Syntax tree of source, parsed with the Python 3.7 grammar."""
    if sys.version_info >= (3, 8):
        return ast.parse(source, filename, feature_version=MINIMUM)
    return ast.parse(source, filename)


def fstring_problems(source, tree):
    """f-string syntax newer than 3.7: {x=} (3.8), PEP 701 quoting (3.12).

    Needs the tokenizer of Python 3.12 or newer, which splits f-strings;
    older interpreters cannot parse the 3.12 forms anyway.
    """
    if not hasattr(tokenize, "FSTRING_START"):
        return
    tokens = list(tokenize.generate_tokens(io.StringIO(source).readline))
    quotes = []  # opening quote of each enclosing f-string
    for index, token in enumerate(tokens):
        line = token.start[0]
        if token.type == tokenize.FSTRING_END:
            quotes.pop()
            continue
        if quotes and token.type in (tokenize.FSTRING_START, tokenize.STRING):
            single = {quote for quote in quotes if len(quote) == 1}
            if token.string.lstrip("bBfFrRuU")[:1] in single:
                yield line, "f-string reusing its quote needs Python 3.12"
            if token.type == tokenize.STRING and "\\" in token.string:
                yield line, "backslash in an f-string expression needs Python 3.12"
        if token.type == tokenize.FSTRING_START:
            quotes.append(token.string.lstrip("bBfFrRuU"))
        elif quotes and token.type == tokenize.COMMENT:
            yield line, "comment in an f-string needs Python 3.12"
        elif (quotes and token.type == tokenize.OP and token.string == "="
              and tokens[index + 1].string in ("}", "!", ":")):
            yield line, "f-string '=' specifier needs Python 3.8"


def annotations_of(tree):
    """Yield every annotation expression of the tree."""
    for node in ast.walk(tree):
        if isinstance(node, ast.arg) and node.annotation is not None:
            yield node.annotation
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            if node.returns is not None:
                yield node.returns
        elif isinstance(node, ast.AnnAssign):
            yield node.annotation


def is_generic(node):
    return (isinstance(node, ast.Subscript) and isinstance(node.value, ast.Name)
            and node.value.id in BUILTIN_GENERICS)


def annotation_problems(source, tree):
    """list[int] (3.9) and X | Y (3.10) where Python 3.7 evaluates them.

    Annotations are evaluated unless the module starts with
    `from __future__ import annotations`; local variable annotations never
    are, but are held to the same rule for simplicity.
    """
    lazy = any(isinstance(node, ast.ImportFrom) and node.module == "__future__"
               and any(alias.name == "annotations" for alias in node.names)
               for node in tree.body)
    in_annotation = set()
    for annotation in annotations_of(tree):
        for node in ast.walk(annotation):
            in_annotation.add(id(node))
            if lazy:
                continue
            if is_generic(node):
                yield node.lineno, (
                    "{0}[...] annotation needs Python 3.9 or "
                    "'from __future__ import annotations'".format(node.value.id))
            elif isinstance(node, ast.BinOp) and isinstance(node.op, ast.BitOr):
                yield node.lineno, (
                    "X | Y annotation needs Python 3.10 or "
                    "'from __future__ import annotations'")
    for node in ast.walk(tree):
        if id(node) not in in_annotation and is_generic(node):
            yield node.lineno, "{0}[...] needs Python 3.9".format(node.value.id)


def library_problems(source, tree):
    """Standard library modules, functions and arguments newer than 3.7."""
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name in TOO_NEW_MODULES:
                    yield node.lineno, "{0} needs Python {1}".format(
                        alias.name, TOO_NEW_MODULES[alias.name])
        elif isinstance(node, ast.ImportFrom) and node.module:
            for alias in node.names:
                full = node.module + "." + alias.name
                version = (TOO_NEW_MODULES.get(node.module)
                           or TOO_NEW_MODULES.get(full)
                           or TOO_NEW_NAMES.get(node.module, {}).get(alias.name))
                if version:
                    yield node.lineno, "{0} needs Python {1}".format(full, version)
        elif isinstance(node, ast.Attribute):
            if isinstance(node.value, ast.Name):
                version = TOO_NEW_NAMES.get(node.value.id, {}).get(node.attr)
                if version:
                    yield node.lineno, "{0}.{1} needs Python {2}".format(
                        node.value.id, node.attr, version)
            if node.attr in TOO_NEW_METHODS:
                yield node.lineno, ".{0}() needs Python {1}".format(
                    node.attr, TOO_NEW_METHODS[node.attr])
        elif isinstance(node, ast.Call):
            for keyword in node.keywords:
                if keyword.arg in TOO_NEW_KEYWORDS:
                    yield node.lineno, "{0}= needs Python {1}".format(
                        keyword.arg, TOO_NEW_KEYWORDS[keyword.arg])
                if (keyword.arg == "strict" and isinstance(node.func, ast.Name)
                        and node.func.id == "zip"):
                    yield node.lineno, "zip(strict=) needs Python 3.10"


class TestBuildScriptsPython37(unittest.TestCase):
    def problems(self, finder):
        found = []
        for path in build_scripts():
            source = path.read_text(encoding="utf-8")
            for line, message in finder(source, parse(source, str(path))):
                found.append("{0}:{1}: {2}".format(path.name, line, message))
        return found

    def test_make_runs_every_script_with_PYTHON(self):
        entry, stage = script_names()
        for place, line in make_lines():
            for match in SCRIPT_NAME.finditer(line):
                if not line[:match.start()].endswith("$(PYTHON) ./"):
                    self.assertIn(
                        match.group(), stage,
                        "{0}: run {1} as $(PYTHON) ./{1}".format(place, match.group()))
            if not PYTHON_DEFINITION.match(line):
                self.assertNotRegex(
                    line, r"(?<![\w/.$-])python3?(?![\w/])", place)
        self.assertEqual(entry, {"gen_cppdefs_info.py", "make_depend.py",
                                 "python/compile_stages.py"})
        self.assertEqual(stage, {"inject_math_bit_identical.py",
                                 "timings_convert.py", "change_loops_gpu.py"})
        logical, pending = [], ""
        for _, line in make_lines():
            pending += line
            if pending.rstrip().endswith("\\"):
                pending = pending.rstrip()[:-1]
                continue
            logical.append(pending)
            pending = ""
        stage_lines = [line for line in logical
                       if "--stage-script" in line or "STAGE_SCRIPTS" in line]
        for name in stage:
            self.assertTrue(any(name in line for line in stage_lines), name)

    def test_grammar(self):
        for path in build_scripts():
            try:
                parse(path.read_text(encoding="utf-8"), str(path))
            except SyntaxError as exc:
                self.fail("{0}:{1}: {2} (Python 3.7 grammar)".format(
                    path.name, exc.lineno, exc.msg))

    def test_fstrings(self):
        self.assertEqual(self.problems(fstring_problems), [])

    def test_annotations(self):
        self.assertEqual(self.problems(annotation_problems), [])

    def test_standard_library(self):
        self.assertEqual(self.problems(library_problems), [])

    def test_checks_see_newer_python(self):
        # guard against checks that silently stop finding anything
        def found(finder, source):
            return [message for _, message in finder(source, ast.parse(source))]

        self.assertEqual(len(found(annotation_problems,
                                   "def f(a: list[int]) -> int | None: pass\n")), 2)
        self.assertEqual(found(annotation_problems,
                               "from __future__ import annotations\n"
                               "def f(a: list[int]) -> int | None: pass\n"), [])
        self.assertEqual(len(found(library_problems,
                                   "import math\nmath.prod([])\n"
                                   "'a'.removeprefix('b')\np.unlink(missing_ok=1)\n")), 3)
        if sys.version_info >= (3, 8):
            with self.assertRaises(SyntaxError):
                parse("if (n := 1):\n    pass\n")
        if hasattr(tokenize, "FSTRING_START"):
            self.assertEqual(len(found(fstring_problems,
                                       "x = 1\na = f'{x=}'\nb = f'{x!r:>{x}}'\n")), 1)
            self.assertEqual(len(found(fstring_problems,
                                       "d = {}\na = f\"{d[\"k\"]}\"\n")), 1)


@unittest.skipUnless(MAKE, "GNU make not available")
class TestPythonVariable(unittest.TestCase):
    """$(PYTHON) runs every build script and can be set like CC."""

    def script_commands(self, *args, environment=None):
        env = dict(os.environ)
        env.pop("PYTHON", None)
        env.update(environment or {})
        commands = []
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for name in ("fixed.F", "free.F90"):
                (tmp / name).touch()
            for template, flags in (
                ("Makedefs.generic", "-DCROCO_TIMINGS -DCROCO_BIT_IDENTICAL_RUN"),
                ("Makedefs.generic.AGRIF", "-DCROCO_BIT_IDENTICAL_RUN"),
            ):
                shutil.copyfile(OCEAN / template, tmp / "Makedefs")
                result = subprocess.run(
                    [MAKE, "-n", "-f", str(OCEAN / "Makefile"), "depend",
                     "fixed.o", "free.o", "CPP1=cpp", "CFT1=gfortran",
                     "CPPFLAGS1=" + flags] + list(args),
                    cwd=tmp, env=env, check=True, capture_output=True, text=True,
                )
                commands += [line.strip() for line in result.stdout.splitlines()
                             if SCRIPT_NAME.search(line)]
        return commands

    def assert_interpreter(self, commands, python):
        self.assertEqual(
            {SCRIPT_NAME.search(c).group() for c in commands},
            {path.relative_to(OCEAN).as_posix() for path in entry_scripts()
             if OCEAN in path.parents})
        for command in commands:
            self.assertTrue(command.startswith(python + " ./"), command)

    def test_default_is_python3(self):
        self.assert_interpreter(self.script_commands(), "python3")

    def test_environment_selects_the_interpreter(self):
        commands = self.script_commands(environment={"PYTHON": "/env/python3.7"})
        self.assert_interpreter(commands, "/env/python3.7")

    def test_command_line_wins_over_the_environment(self):
        commands = self.script_commands(
            "PYTHON=/cli/python3.7", environment={"PYTHON": "/env/python3.7"})
        self.assert_interpreter(commands, "/cli/python3.7")


if __name__ == "__main__":
    unittest.main()
