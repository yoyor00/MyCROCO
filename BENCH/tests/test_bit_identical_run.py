"""Regression tests for the BENCH wiring of the bit-identical run option.

The option is passed through three layers:

  * ``Croco.configure`` builds the ``<src>/configure ...`` command from the
    variant's ``configure`` string;
  * ``JobcompCrocoSetup.emulate_cmd_line_parse_args`` turns the bare
    ``--with-bit-identical-run`` flag into an argparse option (a bare flag must
    not be mistaken for a ``VAR=value`` definition, otherwise argparse stops
    collecting the following ``FC=...``);
  * ``JobcompCrocoSetup.make`` forwards it to ``OCEAN/jobcomp`` as
    ``--bit-identical-run``.

These tests pin each hop without invoking a compiler.
"""

import shlex
from types import SimpleNamespace
from unittest.mock import Mock, patch

from libs.crocosetup.jobcomp import JobcompCrocoSetup


def make_setup():
    config = SimpleNamespace(croco_source_dir="/src", capture=True)
    return JobcompCrocoSetup(config, "/build", "nvfortran")


def test_bare_flag_is_an_option_not_a_variable():
    setup = make_setup()
    options = setup.emulate_cmd_line_parse_args(
        "/src/configure --with-case=BASIN --with-bit-identical-run FC=nvfortran"
    )
    assert options.with_bit_identical_run is True
    # FC must still be collected as a variable, after the bare flag.
    assert options.VARS == ["FC=nvfortran"]


def test_flag_can_come_last():
    setup = make_setup()
    options = setup.emulate_cmd_line_parse_args(
        "/src/configure --with-case=BASIN FC=nvfortran --with-bit-identical-run"
    )
    assert options.with_bit_identical_run is True
    assert options.VARS == ["FC=nvfortran"]


def test_legacy_alias_is_accepted():
    setup = make_setup()
    options = setup.emulate_cmd_line_parse_args(
        "/src/configure --with-case=BASIN --with-bit-identical-math FC=nvfortran"
    )
    assert options.with_bit_identical_run is True


def test_option_defaults_to_off():
    setup = make_setup()
    options = setup.emulate_cmd_line_parse_args(
        "/src/configure --with-case=BASIN FC=nvfortran"
    )
    assert options.with_bit_identical_run is False


def test_make_forwards_the_flag_only_when_enabled():
    for enabled, expected in [(False, False), (True, True)]:
        setup = make_setup()
        setup.fc = "nvfortran"
        setup.mpif90 = "mpif90"
        setup.fflags = ""
        setup.xios_dir = ""
        setup.bit_identical_run = enabled
        with patch(
            "libs.crocosetup.jobcomp.run_shell_command"
        ) as run_shell_command, patch("libs.crocosetup.jobcomp.move_in_dir"):
            setup.make(4)
        command = run_shell_command.call_args.args[0]
        assert ("--bit-identical-run" in command) is expected
        # The command is still a well-formed jobcomp invocation.
        assert "--fc nvfortran" in command
        assert shlex.split(command)[0] == "./jobcomp"
