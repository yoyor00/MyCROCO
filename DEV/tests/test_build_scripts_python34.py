"""Check that the scripts run by `make` use nothing newer than Python 3.4.

The checks are static so that they run without a 3.4 interpreter.
"""

import ast
import unittest
from pathlib import Path

OCEAN = Path(__file__).resolve().parents[2] / "OCEAN"
BUILD_SCRIPTS = ["gen_cppdefs_info.py", "make_depend.py"]

# modules that do not exist, or gained the used member later, in 3.4
TOO_NEW_IMPORTS = {"dataclasses": "3.7", "typing": "3.5"}
# subprocess.run (3.5) and keywords of run/check_output added later
TOO_NEW_SUBPROCESS = {"run": "3.5"}
TOO_NEW_KEYWORDS = {"text": "3.7", "capture_output": "3.7", "encoding": "3.6"}
# Path.read_text and Path.write_text arrived in 3.5
TOO_NEW_PATH_METHODS = {"read_text": "3.5", "write_text": "3.5"}


def trees():
    """Yield (file name, syntax tree) for every build script."""
    for name in BUILD_SCRIPTS:
        path = OCEAN / name
        yield path.name, ast.parse(path.read_text(), filename=str(path))


class TestBuildScriptsPython34(unittest.TestCase):
    def where(self, name, node):
        return "{0}:{1}".format(name, getattr(node, "lineno", "?"))

    def test_no_fstring(self):
        for name, tree in trees():
            for node in ast.walk(tree):
                if isinstance(node, ast.JoinedStr):
                    self.fail(
                        "{0}: f-string needs Python 3.6, use str.format".format(
                            self.where(name, node)
                        )
                    )

    def test_no_annotations(self):
        for name, tree in trees():
            for node in ast.walk(tree):
                if isinstance(node, ast.AnnAssign):
                    what = "variable annotation"
                elif isinstance(node, ast.arg) and node.annotation is not None:
                    what = "argument annotation"
                elif getattr(node, "returns", None) is not None:
                    what = "return annotation"
                else:
                    continue
                self.fail(
                    "{0}: {1} needs Python 3.6".format(self.where(name, node), what)
                )

    def test_no_module_newer_than_34(self):
        for name, tree in trees():
            for node in ast.walk(tree):
                if isinstance(node, ast.ImportFrom):
                    modules = [node.module or ""]
                elif isinstance(node, ast.Import):
                    modules = [alias.name for alias in node.names]
                else:
                    continue
                for module in modules:
                    if module in TOO_NEW_IMPORTS:
                        self.fail(
                            "{0}: {1} needs Python {2}".format(
                                self.where(name, node), module, TOO_NEW_IMPORTS[module]
                            )
                        )
                    if module == "__future__" and any(
                        alias.name == "annotations" for alias in node.names
                    ):
                        self.fail(
                            "{0}: from __future__ import annotations needs "
                            "Python 3.7".format(self.where(name, node))
                        )
                    if module == "enum" and any(
                        alias.name == "auto" for alias in node.names
                    ):
                        self.fail(
                            "{0}: enum.auto needs Python 3.6, give the values".format(
                                self.where(name, node)
                            )
                        )

    def test_no_call_newer_than_34(self):
        for name, tree in trees():
            for node in ast.walk(tree):
                if not isinstance(node, ast.Call):
                    continue
                func = node.func
                if (
                    isinstance(func, ast.Attribute)
                    and isinstance(func.value, ast.Name)
                    and func.value.id == "subprocess"
                ):
                    if func.attr in TOO_NEW_SUBPROCESS:
                        self.fail(
                            "{0}: subprocess.{1} needs Python {2}".format(
                                self.where(name, node),
                                func.attr,
                                TOO_NEW_SUBPROCESS[func.attr],
                            )
                        )
                    for keyword in node.keywords:
                        if keyword.arg in TOO_NEW_KEYWORDS:
                            self.fail(
                                "{0}: subprocess {1}= needs Python {2}".format(
                                    self.where(name, node),
                                    keyword.arg,
                                    TOO_NEW_KEYWORDS[keyword.arg],
                                )
                            )
                if (
                    isinstance(func, ast.Attribute)
                    and func.attr in TOO_NEW_PATH_METHODS
                ):
                    self.fail(
                        "{0}: Path.{1} needs Python {2}, use Path.open".format(
                            self.where(name, node),
                            func.attr,
                            TOO_NEW_PATH_METHODS[func.attr],
                        )
                    )


if __name__ == "__main__":
    unittest.main()
