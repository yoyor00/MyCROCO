import shlex
from types import SimpleNamespace
from unittest.mock import Mock

from libs.croco import Croco


def configure_command(case_keys, variant_keys):
    croco = Croco.__new__(Croco)
    croco.config = SimpleNamespace(
        croco_source_dir="/src",
        debug=False,
        host={"tuning": {"nvfortran": {"standard": "-O2", "extra": ""}}},
    )
    croco.case = {"case": "EXAMPLE", "cppkeys": case_keys}
    croco.variant = {
        "tuning_familly": "nvfortran",
        "configure": "--with-optim=mpi FC=nvfortran FFLAGS=-acc=gpu",
        "cppkeys": variant_keys,
    }
    croco.croco_cppdefsfile = "cppdefs.h"
    croco.croco_paramfile = "param.h"
    croco.manage_dir_and_paths = Mock()
    croco.croco_build = Mock()
    croco.croco_build.cppdef_h_is_defined.return_value = False
    croco.configure()
    return shlex.split(croco.croco_build.configure.call_args.args[0])


def test_variant_gpu_key_is_merged_with_case_keys():
    command = configure_command({"NBQ": True, "SOMETHING": False}, {"OPENACC": True})
    options = [arg for arg in command if arg.startswith("--with-keys=")]
    assert len(options) == 1
    assert set(options[0].split("=", 1)[1].split(",")) == {"+NBQ", "-SOMETHING", "+OPENACC"}
    assert "FFLAGS=-acc=gpu" in command


def test_variant_key_takes_precedence():
    command = configure_command({"OPENACC": False, "NBQ": True}, {"OPENACC": True})
    options = [arg for arg in command if arg.startswith("--with-keys=")]
    assert len(options) == 1
    assert set(options[0].split("=", 1)[1].split(",")) == {"+OPENACC", "+NBQ"}


def test_case_keys_without_variant_overrides():
    command = configure_command({"DISABLED": False, "NBQ": True}, {})
    assert "--with-keys=-DISABLED,+NBQ" in command


def test_no_keys_produces_no_option():
    assert not any(arg.startswith("--with-keys=") for arg in configure_command({}, {}))
