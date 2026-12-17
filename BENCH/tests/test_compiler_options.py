"""Regression tests for compiler-neutral debug options catalog."""

import re
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from libs.configfile import ConfigFile
from libs.croco import Croco


CATALOG = {
    "test_signed_overflow": {"gnu": "-ftrapv", "intel": "", "nvfortran": ""},
    "test_out_of_bounds": {
        "gnu": "-fbounds-check",
        "intel": "-check bounds",
        "nvfortran": "",
    },
}


def _make_croco(family="gnu", debug=True, case_options=None):
    croco = Croco.__new__(Croco)
    croco.case_name = "TEST_CASE"
    croco.config = SimpleNamespace(
        croco_source_dir="/src",
        debug=debug,
        capture=True,
        config={"compiler_options": CATALOG},
        host={
            "tuning": {
                family: {"debug": "-O0 -g", "standard": "-O2", "extra": ""}
            }
        },
    )
    croco.case = {"case": "BASIN", "cppkeys": {}}
    if case_options is not None:
        croco.case["compiler_options"] = case_options
    croco.variant = {"tuning_familly": family, "configure": "", "cppkeys": {}}
    for attr in ("croco_cppdefsfile", "croco_paramfile", "croco_agrif_fixedgrids_file"):
        setattr(croco, attr, None)
    croco.manage_dir_and_paths = Mock()
    croco.copy_case_files = Mock()
    croco.croco_build = Mock()
    croco.croco_build.cppdef_h_is_defined.return_value = False
    return croco


def _configure_command(croco):
    croco.configure()
    return croco.croco_build.configure.call_args.args[0]


def test_debug_default_options_applied_once_gnu():
    command = _configure_command(_make_croco())
    assert command.count("-ftrapv") == 1
    assert command.count("-fbounds-check") == 1


@pytest.mark.parametrize(
    "case_options, present, absent",
    [
        (["-test_signed_overflow"], ["-fbounds-check"], ["-ftrapv"]),
        (["-test_out_of_bounds"], ["-ftrapv"], ["-fbounds-check"]),
        (
            ["-test_signed_overflow", "test_signed_overflow"],
            ["-ftrapv", "-fbounds-check"],
            [],
        ),
    ],
)
def test_case_options_override_defaults(case_options, present, absent):
    command = _configure_command(_make_croco(case_options=case_options))
    for flag in present:
        assert flag in command
    for flag in absent:
        assert flag not in command


@pytest.mark.parametrize(
    "family, expected, unexpected",
    [
        ("gnu", ["-ftrapv", "-fbounds-check"], ["-check bounds"]),
        ("intel", ["-check bounds"], ["-ftrapv", "-fbounds-check"]),
        ("nvfortran", [], ["-ftrapv", "-fbounds-check", "-check bounds"]),
    ],
)
def test_compiler_specific_mapping(family, expected, unexpected):
    command = _configure_command(_make_croco(family))
    for flag in expected:
        assert flag in command
    for flag in unexpected:
        assert flag not in command


def test_standard_build_ignores_compiler_options():
    croco = _make_croco(debug=False, case_options=["-test_signed_overflow"])
    command = _configure_command(croco)
    assert "-O2" in command
    assert "-ftrapv" not in command
    assert "-fbounds-check" not in command


def test_unknown_option_rejected_in_case_and_config():
    croco = _make_croco(case_options=["-does_not_exist"])
    with pytest.raises(ValueError, match="does_not_exist"):
        croco.resolve_compiler_options("gnu")

    config = {
        "compiler_options": CATALOG,
        "cases": {"TEST_CASE": {"compiler_options": ["-does_not_exist"]}},
    }
    with pytest.raises(ValueError, match="does_not_exist"):
        ConfigFile._validate_compiler_options(config)


def test_catalog_order_and_missing_catalog():
    croco = _make_croco(case_options=["-test_signed_overflow"])
    assert croco.resolve_compiler_options("gnu") == ["-fbounds-check"]
    croco = _make_croco()
    croco.config.config = {}
    assert croco.resolve_compiler_options("gnu") == []


def test_host_debug_strings_do_not_duplicate_catalog_flags():
    bench_dir = Path(__file__).resolve().parent.parent
    host_files = [
        bench_dir / "config.jsonc",
        bench_dir / "config.d/hosts/host_ci.jsonc",
        bench_dir / "config.d/hosts/bigfoot.jsonc",
    ]
    forbidden = ("-fbounds-check", "-ftrapv", "-check bounds", "-fwrapv")
    for path in host_files:
        debug_strings = re.findall(r'"debug"\s*:\s*"([^"]*)"', path.read_text())
        assert debug_strings, path
        for debug_flags in debug_strings:
            for flag in forbidden:
                assert flag not in debug_flags, (path, debug_flags)
