"""Regression tests for compiler-neutral debug options catalog."""

from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from libs.configfile import ConfigFile
from libs.croco import Croco


CATALOG = {
    "test_signed_overflow": {
        "gnu": "-ftrapv",
        "intel": "",
        "nvfortran": "",
    },
    "test_out_of_bounds": {
        "gnu": "-fbounds-check",
        "intel": "-check bounds",
        "nvfortran": "",
    },
}


def _make_croco(
    tuning_familly,
    debug,
    case_options=None,
    catalog=None,
    debug_flags="-O0 -g",
):
    if catalog is None:
        catalog = CATALOG
    croco = Croco.__new__(Croco)
    croco.case_name = "TEST_CASE"
    croco.config = SimpleNamespace(
        croco_source_dir="/src",
        debug=debug,
        capture=True,
        config={"compiler_options": catalog},
        host={
            "tuning": {
                tuning_familly: {
                    "debug": debug_flags,
                    "standard": "-O2",
                    "extra": "",
                }
            }
        },
    )
    croco.case = {
        "case": "BASIN",
        "cppkeys": {},
    }
    if case_options is not None:
        croco.case["compiler_options"] = case_options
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


def test_debug_default_options_applied_once_gnu():
    croco = _make_croco("gnu", True)
    command = _configure_command(croco)
    assert command.count("-ftrapv") == 1
    assert command.count("-fbounds-check") == 1


def test_case_can_disable_signed_overflow_option():
    croco = _make_croco("gnu", True, case_options=["-test_signed_overflow"])
    command = _configure_command(croco)
    assert "-fbounds-check" in command
    assert "-ftrapv" not in command


def test_positive_case_option_explicitly_enabled():
    croco = _make_croco(
        "gnu",
        True,
        case_options=["-test_signed_overflow", "test_signed_overflow"],
    )
    command = _configure_command(croco)
    assert "-ftrapv" in command
    assert "-fbounds-check" in command


def test_intel_uses_compiler_specific_mapping():
    croco = _make_croco("intel", True)
    command = _configure_command(croco)
    assert "-check bounds" in command
    assert "-ftrapv" not in command
    assert "-fbounds-check" not in command


def test_intel_case_can_disable_out_of_bounds_option():
    croco = _make_croco("intel", True, case_options=["-test_out_of_bounds"])
    command = _configure_command(croco)
    assert "-check bounds" not in command


def test_case_can_disable_out_of_bounds_option():
    croco = _make_croco("gnu", True, case_options=["-test_out_of_bounds"])
    command = _configure_command(croco)
    assert "-ftrapv" in command
    assert "-fbounds-check" not in command


def test_catalog_order_is_preserved():
    croco = _make_croco(
        "gnu",
        True,
        case_options=["-test_signed_overflow"],
    )
    assert croco.resolve_compiler_options("gnu") == ["-fbounds-check"]


def test_nvfortran_empty_mapping_adds_no_catalog_flags():
    croco = _make_croco("nvfortran", True)
    command = _configure_command(croco)
    assert "-ftrapv" not in command
    assert "-fbounds-check" not in command
    assert "-check bounds" not in command


def test_standard_build_ignores_compiler_options():
    croco = _make_croco(
        "gnu", False, case_options=["-test_signed_overflow"]
    )
    command = _configure_command(croco)
    assert "-O2" in command
    assert "-ftrapv" not in command
    assert "-fbounds-check" not in command


def test_unknown_option_raises_clear_error():
    croco = _make_croco("gnu", True, case_options=["-does_not_exist"])
    with pytest.raises(ValueError, match="does_not_exist"):
        croco.resolve_compiler_options("gnu")


def test_config_validation_rejects_unknown_case_option():
    config = {
        "compiler_options": CATALOG,
        "cases": {
            "TEST_CASE": {
                "compiler_options": ["-does_not_exist"],
            }
        },
    }
    with pytest.raises(ValueError, match="does_not_exist"):
        ConfigFile._validate_compiler_options(config)


def test_config_validation_accepts_known_case_options():
    config = {
        "compiler_options": CATALOG,
        "cases": {
            "TEST_CASE": {
                "compiler_options": [
                    "-test_signed_overflow",
                    "test_out_of_bounds",
                ],
            }
        },
    }
    ConfigFile._validate_compiler_options(config)


def test_missing_catalog_defaults_to_empty():
    croco = _make_croco("gnu", True)
    croco.config.config = {}
    assert croco.resolve_compiler_options("gnu") == []


def test_host_debug_strings_do_not_duplicate_catalog_flags():
    import os
    import re

    bench_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    host_files = [
        os.path.join(bench_dir, "config.jsonc"),
        os.path.join(bench_dir, "config.d", "hosts", "host_ci.jsonc"),
        os.path.join(bench_dir, "config.d", "hosts", "bigfoot.jsonc"),
    ]
    for path in host_files:
        with open(path) as f:
            text = f.read()
        debug_strings = re.findall(r'"debug"\s*:\s*"([^"]*)"', text)
        assert debug_strings, path
        for debug_flags in debug_strings:
            assert "-fbounds-check" not in debug_flags, (path, debug_flags)
            assert "-ftrapv" not in debug_flags, (path, debug_flags)
            assert "-check bounds" not in debug_flags, (path, debug_flags)
            assert "-fwrapv" not in debug_flags, (path, debug_flags)
