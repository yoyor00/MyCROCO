"""Regression tests for per-case, compiler-scoped debug FFLAGS."""

from types import SimpleNamespace
from unittest.mock import Mock

from libs.croco import Croco


def _make_croco(tuning_familly, debug, case_debug_fflags):
    croco = Croco.__new__(Croco)
    croco.config = SimpleNamespace(
        croco_source_dir="/src",
        debug=debug,
        capture=True,
        host={
            "tuning": {
                tuning_familly: {
                    "debug": "-O0 -ftrapv",
                    "standard": "-O2",
                    "extra": "",
                }
            }
        },
    )
    croco.case = {
        "case": "BASIN",
        "cppkeys": {},
        "debug_fflags": case_debug_fflags,
    }
    croco.variant = {
        "tuning_familly": tuning_familly,
        "configure": "",
        "cppkeys": {},
    }
    croco.croco_cppdefsfile = None
    croco.croco_paramfile = None
    croco.croco_agrif_fixedgrids_file = None
    croco.manage_dir_and_paths = Mock()
    croco.copy_case_files = Mock()
    croco.croco_build = Mock()
    croco.croco_build.cppdef_h_is_defined.return_value = False
    return croco


def _configure_command(croco):
    croco.configure()
    return croco.croco_build.configure.call_args.args[0]


def test_case_debug_fflags_appended_for_matching_family():
    croco = _make_croco("gnu", True, {"gnu": "-fwrapv"})
    command = _configure_command(croco)
    assert "-ftrapv -fwrapv" in command


def test_case_debug_fflags_not_used_for_other_family():
    croco = _make_croco("intel", True, {"gnu": "-fwrapv"})
    command = _configure_command(croco)
    assert "-fwrapv" not in command


def test_case_debug_fflags_not_used_in_standard_build():
    croco = _make_croco("gnu", False, {"gnu": "-fwrapv"})
    command = _configure_command(croco)
    assert "-fwrapv" not in command
