"""Tests for canonical NetCDF reference hashes and --hash-ref integration."""

import fnmatch
import importlib.util
import json
import os
import re
import stat
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from netCDF4 import Dataset

from libs import hashref
from libs.check import compare_netcdf_files

ROOT = Path(__file__).resolve().parents[2]
REFS_ROOT = ROOT / "DEV" / "references"
REFS = REFS_ROOT / "data"
HASH = REFS_ROOT / "hash_netcdf.py"
UPDATE = REFS_ROOT / "update_hashes.py"
CTX = "gfortran/debug/bit_identical_math=false"


def load_module(name, path):
    """Import a Python file by path under an explicit module name.

    Args:
        name: Module name to register.
        path: Path to the Python file.

    Returns:
        Imported module object.
    """
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


hash_netcdf = load_module("test_hash_netcdf_module", HASH)
update_hashes = load_module("test_update_hashes_module", UPDATE)


def _arr(dims, shape, offset=0):
    """Build a 4-byte float array entry for ``write_nc``.

    Args:
        dims: Dimension names for the variable.
        shape: Array shape.
        offset: Constant added to the generated values.

    Returns:
        Tuple ``(dims, array)``.
    """
    return dims, np.arange(int(np.prod(shape)), dtype="f4").reshape(shape) + offset


def build_arrays():
    """Build deterministic test variables covering all hash ranks.

    Returns:
        Mapping of variable name to ``(dims, array)``.
    """
    return {
        "spherical": _arr(("lat", "lon"), (6, 6)),
        "hc": _arr(("depth", "lat", "lon"), (4, 6, 6)),
        "time_step": (("time",), np.arange(2, dtype="f4")),
        "v0": ((), np.float32(42.0)),
        "v1": (("lon",), np.arange(6, dtype="f4")),
        "v2": _arr(("lat", "lon"), (6, 6), 100),
        "v3": _arr(("depth", "lat", "lon"), (4, 6, 6), 200),
        "v4": _arr(("time", "depth", "lat", "lon"), (2, 4, 6, 6), 300),
        "v5": _arr(("time", "depth", "d5", "lat", "lon"), (2, 4, 2, 6, 6), 400),
    }


def write_nc(path, arrays, metadata=False, endian="native", var_attrs=False):
    """Write a NetCDF4 test file from ``arrays``.

    Args:
        path: Destination file path.
        arrays: Mapping of variable name to ``(dims, array)``.
        metadata: If true, add global attributes that must be ignored.
        endian: Endianness passed to ``createVariable``.
        var_attrs: If true, add variable attributes that must be ignored.
    """
    with Dataset(str(path), "w", format="NETCDF4") as ds:
        for dim, size in (("time", 2), ("depth", 4), ("d5", 2), ("lat", 6), ("lon", 6)):
            ds.createDimension(dim, size)
        if metadata:
            ds.title = "metadata test"
            ds.history = "created at some time"
            ds.timestamp = "2020-01-01T00:00:00"
        for name in sorted(arrays):
            dims, arr = arrays[name]
            var = ds.createVariable(name, "f4", dims, endian=endian)
            if var_attrs:
                var.units = "m"
                var.long_name = "some long name"
            var[...] = arr


def mutate_array(arrays, name, index, delta=1.0):
    """Return a mutated copy of one array entry in ``arrays``.

    Args:
        arrays: Mapping of variable name to ``(dims, array)``.
        name: Variable name to mutate.
        index: Index to perturb, or ``None`` to perturb the whole array.
        delta: Value added at the selected index.
    """
    dims, arr = arrays[name]
    arr = arr.copy()
    if index is None:
        arr += np.float32(delta)
    else:
        arr[index] += np.float32(delta)
    arrays[name] = dims, arr


def mutate_file(path, varname, index):
    """Perturb one element of a variable in an existing NetCDF file.

    Args:
        path: NetCDF file path.
        varname: Variable name to modify.
        index: Index of the element to increment by one.
    """
    with Dataset(str(path), "r+") as ds:
        arr = ds.variables[varname][:]
        arr[index] += np.float32(1.0)
        ds.variables[varname][:] = arr


def write_build_meta(directory, compiler="gfortran", debug=True, math_bit_identical=False):
    """Write a minimal ``bench_build.json`` metadata file.

    Args:
        directory: Run directory to write into.
        compiler: Compiler name to record.
        debug: Debug build flag to record.
        math_bit_identical: Math-bit-identical flag to record.
    """
    directory.mkdir(parents=True, exist_ok=True)
    meta = {"compiler": compiler, "debug": debug, "math_bit_identical": math_bit_identical}
    (directory / "bench_build.json").write_text(json.dumps(meta), encoding="utf-8")


def write_hash_json(path, context=CTX):
    """Write a dummy reference hash JSON file.

    Args:
        path: Destination JSON path.
        context: Context key to populate.

    Returns:
        The written data mapping.
    """
    data = {
        "contexts": {
            context: {
                "files": {"out.nc": "a" * 64},
                "restart_files": {"croco_restart.nc": "c" * 64},
            }
        }
    }
    path.write_text(json.dumps(data), encoding="utf-8")
    return data


def run_update(cmd, *args):
    """Run ``update_hashes.py`` as a subprocess.

    Args:
        cmd: Subcommand name (``compute``, ``update`` or ``verify``).
        *args: Subcommand arguments; for non-compute commands these are
            compiler, rundir, cases, refs_dir and optional extra flags.

    Returns:
        Completed subprocess result.
    """
    if cmd == "compute":
        argv = [sys.executable, str(UPDATE), cmd, *args]
    else:
        argv = [
            sys.executable, str(UPDATE), cmd,
            "--compiler", args[0],
            "--rundir", str(args[1]),
            "--cases", args[2],
            "--refs-dir", str(args[3]),
            *args[4:],
        ]
    return subprocess.run(argv, cwd=str(ROOT), capture_output=True, text=True)


def test_hash_rules(tmp_path):
    """Verify canonical hashing rules and comparison behaviour.

    Args:
        tmp_path: Pytest temporary directory fixture.
    """
    arrays = build_arrays()
    base = tmp_path / "base.nc"
    write_nc(base, arrays)
    base_hash = hash_netcdf.compute_hash(str(base))
    assert re.fullmatch(r"[0-9a-f]{64}", base_hash)
    assert hash_netcdf.compute_hash(str(base)) == base_hash
    assert hashref.compute_hash(str(base), str(ROOT)) == base_hash

    meta = tmp_path / "meta.nc"
    write_nc(meta, arrays, metadata=True, var_attrs=True)
    assert hash_netcdf.compute_hash(str(meta)) == base_hash

    ignored = build_arrays()
    for name, index in (
        ("spherical", (3, 3)),
        ("hc", (1, 3, 3)),
        ("time_step", (1,)),
        ("v2", (0, 0)),
        ("v3", (0, 0, 0)),
        ("v4", (0, 0, 0, 0)),
    ):
        mutate_array(ignored, name, index)
    ignored_path = tmp_path / "ignored.nc"
    write_nc(ignored_path, ignored)
    assert hash_netcdf.compute_hash(str(ignored_path)) == base_hash
    compare_netcdf_files(str(base), str(ignored_path))

    for name, index in (
        ("v2", (3, 3)), ("v3", (1, 3, 3)), ("v4", (0, 1, 3, 3)),
        ("v5", (0, 1, 1, 3, 3)), ("v1", (3,)), ("v0", None),
    ):
        mutated = build_arrays()
        mutate_array(mutated, name, index)
        path = tmp_path / f"mut_{name}.nc"
        write_nc(path, mutated)
        assert hash_netcdf.compute_hash(str(path)) != base_hash, name

    extra = build_arrays()
    extra["extra_var"] = (("lat", "lon"), np.ones((6, 6), dtype="f4"))
    extra_path = tmp_path / "extra.nc"
    write_nc(extra_path, extra)
    assert hash_netcdf.compute_hash(str(extra_path)) != base_hash

    little, big = tmp_path / "little.nc", tmp_path / "big.nc"
    write_nc(little, arrays, endian="little")
    write_nc(big, arrays, endian="big")
    assert hash_netcdf.compute_hash(str(little)) == hash_netcdf.compute_hash(str(big))

    mutated = build_arrays()
    mutate_array(mutated, "v2", (3, 3))
    interior = tmp_path / "interior.nc"
    write_nc(interior, mutated)
    with pytest.raises(Exception):
        compare_netcdf_files(str(base), str(interior))


def test_cli_compute(tmp_path):
    """Verify the ``compute`` CLI subcommand output and error.

    Args:
        tmp_path: Pytest temporary directory fixture.
    """
    path = tmp_path / "cli.nc"
    write_nc(path, build_arrays())
    res = subprocess.run([sys.executable, str(UPDATE), "compute", str(path)],
                         capture_output=True, text=True, check=True)
    assert res.stdout.strip() == hash_netcdf.compute_hash(str(path))
    bad = run_update("compute", str(tmp_path / "missing.nc"))
    assert bad.returncode != 0 and "not found" in bad.stderr.lower()


class DummyConfig:
    """Minimal config object exposing only ``debug``."""
    def __init__(self, debug=True):
        """Store the debug flag.

        Args:
            debug: Whether debug mode is enabled.
        """
        self.debug = debug


def test_hash_context_derivation():
    """Verify hash context derivation for supported and unsupported variants."""
    variants = [
        ({"tuning_familly": "gnu", "configure": ""}, "gfortran/debug/bit_identical_math=false"),
        ({"tuning_familly": "intel", "configure": "FC=ifx"}, "ifx/debug/bit_identical_math=false"),
        ({"tuning_familly": "intel", "configure": "FC=ifort"}, "ifort/debug/bit_identical_math=false"),
        ({"tuning_familly": "nvfortran", "configure": "--with-bit-identical-run FC=nvfortran"},
         "nvfortran/debug/bit_identical_math=true"),
        ({"tuning_familly": "nvfortran",
          "configure": "--with-optim=openacc-native --with-bit-identical-run FC=nvfortran"},
         "nvfortran/debug/bit_identical_math=true"),
    ]
    for variant, expected in variants:
        assert hashref.hash_context(DummyConfig(True), variant) == expected
    assert hashref.hash_context(DummyConfig(False), variants[0][0]) is None
    for variant in (
        {"tuning_familly": "gnu", "configure": "FFLAGS=-fsanitize=address CFLAGS=-fsanitize=address"},
        {"tuning_familly": "gnu", "configure": "--with-optim=poseidon"},
    ):
        with pytest.raises(Exception):
            hashref.hash_context(DummyConfig(True), variant)


def test_json_lookup_and_errors(tmp_path):
    """Verify reference JSON loading, digest lookup and error handling.

    Args:
        tmp_path: Pytest temporary directory fixture.
    """
    refs = tmp_path / "refs"
    refs.mkdir()
    write_hash_json(refs / "TEST.json")
    data = hashref.load_case_hashes(str(refs), "TEST", str(ROOT))
    assert hashref.resolve_expected_digest(data, CTX, False, "out.nc") == "a" * 64
    assert hashref.resolve_expected_digest(data, CTX, True, "out.nc") == "a" * 64
    assert hashref.resolve_expected_digest(data, CTX, True, "croco_restart.nc") == "c" * 64

    with pytest.raises(Exception, match="not found"):
        hashref.load_case_hashes(str(refs), "MISSING", str(ROOT))
    with pytest.raises(Exception, match="No reference hash context"):
        hashref.resolve_expected_digest(data, "ifx/debug/bit_identical_math=false", False, "out.nc")
    with pytest.raises(Exception, match="No reference digest"):
        hashref.resolve_expected_digest(data, CTX, False, "other.nc")

    base = json.loads((refs / "TEST.json").read_text())
    bad_cases = []
    for key in ("schema", "algorithm", "canonicalization"):
        bad = json.loads(json.dumps(base))
        bad[key] = 2
        bad_cases.append((bad, None))
    bad = json.loads(json.dumps(base))
    bad["contexts"][CTX]["extra"] = {"compiler": "gfortran"}
    bad_cases.append((bad, "unexpected keys"))
    bad = json.loads(json.dumps(base))
    bad["contexts"][CTX]["files"]["out.nc"] = "not-a-digest"
    bad_cases.append((bad, "bad digest"))
    for bad, match in bad_cases:
        (refs / "BAD.json").write_text(json.dumps(bad))
        with pytest.raises(Exception, match=match):
            hashref.load_case_hashes(str(refs), "BAD", str(ROOT))

    nc = tmp_path / "out.nc"
    write_nc(nc, build_arrays())
    with pytest.raises(Exception, match="Hash mismatch") as exc:
        hashref.compare_netcdf_file_to_hash(str(nc), "0" * 64, str(ROOT))
    assert "expected " + "0" * 64 in str(exc.value) and str(nc) in str(exc.value)
    with pytest.raises(Exception, match="not found"):
        hashref.load_case_hashes(str(REFS), "BENGUELA_LR_XIOS", str(ROOT))


def make_croco(**attrs):
    """Create a ``Croco`` instance without running its constructor.

    Args:
        **attrs: Attributes to set on the new instance.

    Returns:
        Configured ``Croco`` object.
    """
    from libs.croco import Croco

    obj = object.__new__(Croco)
    for key, value in attrs.items():
        setattr(obj, key, value)
    return obj


def test_croco_hash_integration(tmp_path):
    """Verify hash-ref checking integration in ``Croco``.

    Args:
        tmp_path: Pytest temporary directory fixture.
    """
    class Config:
        """Minimal bench config for the integration test."""
        debug = True
        hash_ref = str(REFS)
        use_ref = False
        variant_ref_name = "sequential"
        continue_on_error = False
        croco_source_dir = str(ROOT)
        report = None

    def make(restarted):
        """Create a ``Croco`` stub whose ``check_one_file`` records calls.

        Args:
            restarted: Whether the run is the restarted leg.

        Returns:
            Tuple of the Croco object and the list of checked filenames.
        """
        obj = make_croco(
            config=Config(), case_name="THACKER", variant_name="sequential",
            restarted=restarted, case={"check_outputs": ["thacker_his.nc"]},
            variant={"tuning_familly": "gnu", "configure": ""},
        )
        checked = []
        obj.check_one_file = checked.append
        return obj, checked

    for restarted, expected in (
        (False, ["thacker_his.nc"]),
        (True, ["thacker_his.nc", "croco_restart.nc"]),
    ):
        obj, checked = make(restarted)
        obj.check()
        assert checked == expected
    obj, checked = make(False)
    obj.config.hash_ref = False
    obj.check()
    assert checked == []

    refs = tmp_path / "refs"
    refs.mkdir()
    normal = tmp_path / "rundir" / "TEST" / "sequential"
    restarted = tmp_path / "rundir" / "TEST" / "sequential-rst"
    write_build_meta(normal)
    write_build_meta(restarted)
    out_nc = normal / "out.nc"
    write_nc(out_nc, build_arrays())
    digest = hash_netcdf.compute_hash(str(out_nc))
    write_nc(restarted / "out.nc", build_arrays())
    restart_file = restarted / "croco_restart.nc"
    write_nc(restart_file, build_arrays())
    write_hash_json(refs / "TEST.json")
    data = json.loads((refs / "TEST.json").read_text())
    data["contexts"][CTX]["files"]["out.nc"] = digest
    data["contexts"][CTX]["restart_files"]["croco_restart.nc"] = hash_netcdf.compute_hash(str(restart_file))
    (refs / "TEST.json").write_text(json.dumps(data), encoding="utf-8")

    class HashConfig:
        """Minimal config pointing at the temporary reference directory."""
        debug = True
        hash_ref = str(refs)
        croco_source_dir = str(ROOT)

    def make_check(dirname, restarted_flag):
        """Create a ``Croco`` stub for ``check_one_file_hash`` tests.

        Args:
            dirname: Run directory containing the output files.
            restarted_flag: Whether the run is the restarted leg.

        Returns:
            Configured ``Croco`` object.
        """
        return make_croco(
            config=HashConfig(), case_name="TEST", variant_name="sequential",
            restarted=restarted_flag, dirname=str(dirname),
            case={"check_outputs": ["out.nc"]},
            variant={"tuning_familly": "gnu", "configure": ""},
        )

    obj = make_check(normal, False)
    obj.check_one_file_hash("out.nc")
    mutate_file(out_nc, "v2", (3, 3))
    with pytest.raises(Exception, match="Hash mismatch"):
        obj.check_one_file_hash("out.nc")
    obj = make_check(restarted, True)
    obj.check_one_file_hash("out.nc")
    obj.check_one_file_hash("croco_restart.nc")
    mutate_file(restart_file, "v2", (3, 3))
    with pytest.raises(Exception, match="Hash mismatch"):
        obj.check_one_file_hash("croco_restart.nc")


def test_update_verify_and_force(tmp_path):
    """Verify update/verify/force/dry-run behaviour of ``update_hashes.py``.

    Args:
        tmp_path: Pytest temporary directory fixture.
    """
    rundir = tmp_path / "rundir"
    case_dir = rundir / "BASIN" / "sequential"
    write_build_meta(case_dir)
    refs = tmp_path / "refs"
    refs.mkdir()
    assert run_update("update", "gfortran", rundir, "BASIN", refs).returncode != 0
    assert not (refs / "BASIN.json").exists()
    out = case_dir / "basin_his.nc"
    write_nc(out, build_arrays())

    res = run_update("compute", str(out))
    expected = hash_netcdf.compute_hash(str(out))
    assert res.returncode == 0 and res.stdout.strip() == expected
    res = run_update("update", "gfortran", rundir, "BASIN", refs)
    assert res.returncode == 0, res.stderr
    json_path = refs / "BASIN.json"
    data = json.loads(json_path.read_text())
    assert data["contexts"][CTX]["files"]["basin_his.nc"] == expected
    assert set(data) == {"contexts"} and set(data["contexts"][CTX]) == {"files"}
    umask = os.umask(0)
    os.umask(umask)
    assert stat.S_IMODE(json_path.stat().st_mode) == (0o666 & ~umask)
    original = json_path.read_text()

    res = run_update("update", "gfortran", rundir, "BASIN", refs, "--dry-run")
    assert res.returncode == 0 and json_path.read_text() == original
    assert run_update("verify", "gfortran", rundir, "BASIN", refs).returncode == 0

    mutate_file(out, "v2", (3, 3))
    assert run_update("verify", "gfortran", rundir, "BASIN", refs).returncode != 0
    assert run_update("update", "gfortran", rundir, "BASIN", refs).returncode != 0
    assert json_path.read_text() == original

    res = run_update("update", "gfortran", rundir, "BASIN", refs, "--force", "--dry-run")
    assert res.returncode == 0 and json_path.read_text() == original
    assert "basin_his.nc" in res.stdout
    res = run_update("update", "gfortran", rundir, "BASIN", refs, "--force")
    assert res.returncode == 0, res.stderr
    assert json.loads(json_path.read_text())["contexts"][CTX]["files"]["basin_his.nc"] != expected


def test_restart_reference_files_and_lookup(tmp_path):
    """Verify restart reference files are stored and looked up correctly.

    Args:
        tmp_path: Pytest temporary directory fixture.
    """
    rundir = tmp_path / "rundir"
    normal = rundir / "THACKER" / "sequential"
    restart = rundir / "THACKER" / "sequential-rst"
    for directory in (normal, restart):
        write_build_meta(directory)
        write_nc(directory / "thacker_his.nc", build_arrays())
    write_nc(restart / "croco_restart.nc", build_arrays())
    refs = tmp_path / "refs"
    refs.mkdir()
    res = run_update("update", "gfortran", rundir, "THACKER", refs)
    assert res.returncode == 0, res.stderr
    entry = json.loads((refs / "THACKER.json").read_text())["contexts"][CTX]
    assert set(entry["files"]) == {"thacker_his.nc"}
    assert set(entry["restart_files"]) == {"croco_restart.nc"}

    loaded = hashref.load_case_hashes(str(refs), "THACKER", str(ROOT))
    for filename in ("thacker_his.nc", "croco_restart.nc"):
        expected = hashref.resolve_expected_digest(loaded, CTX, True, filename)
        hashref.compare_netcdf_file_to_hash(str(restart / filename), expected, str(ROOT))

    mutate_file(restart / "croco_restart.nc", "v2", (3, 3))
    expected = hashref.resolve_expected_digest(loaded, CTX, True, "croco_restart.nc")
    with pytest.raises(Exception, match="Hash mismatch"):
        hashref.compare_netcdf_file_to_hash(str(restart / "croco_restart.nc"), expected, str(ROOT))
    expected_out = hashref.resolve_expected_digest(loaded, CTX, True, "thacker_his.nc")
    hashref.compare_netcdf_file_to_hash(str(restart / "thacker_his.nc"), expected_out, str(ROOT))
    mutate_file(restart / "thacker_his.nc", "v2", (3, 3))
    with pytest.raises(Exception, match="Hash mismatch"):
        hashref.compare_netcdf_file_to_hash(str(restart / "thacker_his.nc"), expected_out, str(ROOT))
    assert run_update("verify", "gfortran", rundir, "THACKER", refs).returncode != 0


def test_croco_writes_build_metadata(tmp_path):
    """Verify ``write_build_meta`` writes the expected metadata keys.

    Args:
        tmp_path: Pytest temporary directory fixture.
    """
    from types import SimpleNamespace
    from libs.croco import Croco

    obj = make_croco(
        dirname=str(tmp_path), case_name="BASIN", variant_name="sequential",
        config=SimpleNamespace(debug=True, use_host_config="host_ci"),
        variant={"tuning_familly": "gnu"},
        croco_build=SimpleNamespace(fc="gfortran", mpif90="mpif90", fflags="-O0 -g", bit_identical_run=False),
    )
    obj.write_build_meta()
    assert json.loads((tmp_path / "bench_build.json").read_text()) == {
        "compiler": "gfortran", "fc": "gfortran", "mpif90": "mpif90",
        "debug": True, "fflags": "-O0 -g", "math_bit_identical": False,
        "case": "BASIN", "variant": "sequential", "host": "host_ci",
        "tuning_familly": "gnu",
    }


def test_update_validates_rundir_build(tmp_path):
    """Verify ``update`` rejects rundirs with mismatched build metadata.

    Args:
        tmp_path: Pytest temporary directory fixture.
    """
    refs = tmp_path / "refs"
    refs.mkdir()
    out = tmp_path / "rundir" / "BASIN" / "sequential" / "basin_his.nc"
    out.parent.mkdir(parents=True)
    write_nc(out, build_arrays())

    def check(error=None):
        """Run update and assert success or an expected error message.

        Args:
            error: Optional substring expected in stderr on failure.
        """
        res = run_update("update", "gfortran", out.parents[2], "BASIN", refs)
        if error is None:
            assert res.returncode == 0, res.stderr
        else:
            assert res.returncode != 0 and error in res.stderr

    check("bench_build.json")
    write_build_meta(out.parent, compiler="ifx")
    check("expected 'gfortran'")
    write_build_meta(out.parent, debug=False)
    check("not a debug build")
    write_build_meta(out.parent, math_bit_identical=True)
    check("math_bit_identical")
    write_build_meta(out.parent)
    check()
    for case in ("BENGUELA_LR_BULK", "BASIN_PARALLEL_FILES_LOGFILE", "BENGUELA_LR_XIOS"):
        for cmd in ("update", "verify"):
            assert run_update(cmd, "gfortran", out.parents[2], case, refs).returncode != 0


def test_config_hash_ref_pre_checks(tmp_path):
    """Verify ``--hash-ref`` pre-check validation in ``Config``.

    Args:
        tmp_path: Pytest temporary directory fixture.
    """
    from libs.config import Config

    def make_config(**kwargs):
        """Create a ``Config`` stub with the given attribute overrides.

        Args:
            **kwargs: Attributes overriding the defaults.

        Returns:
            Configured ``Config`` object.
        """
        cfg = object.__new__(Config)
        for key, value in {
            "use_ref": False, "hash_ref": False, "debug": True,
            "build_ref": False, "force_ref": False,
            "variant_ref_name": "sequential",
            "variant_names": ["sequential"], "case_names": ["BASIN"],
            **kwargs,
        }.items():
            setattr(cfg, key, value)
        return cfg

    with pytest.raises(Exception, match="only supported together with --debug"):
        make_config(hash_ref=str(tmp_path), debug=False).pre_checks()
    use_ref = tmp_path / "use_ref"
    use_ref.mkdir()
    with pytest.raises(Exception, match="mutually exclusive"):
        make_config(hash_ref=str(tmp_path), use_ref=str(use_ref)).pre_checks()
    with pytest.raises(Exception, match="directory does not exist"):
        make_config(hash_ref=str(tmp_path / "missing")).pre_checks()
    make_config(hash_ref=str(tmp_path)).pre_checks()


def expand_cases(spec, config):
    """Expand a CI case specification (meta group, glob or name list).

    Args:
        spec: Comma-separated case spec from ``.gitlab-ci.yml``.
        config: Merged bench configuration.

    Returns:
        List of expanded case names.
    """
    names = []
    for part in spec.split(","):
        part = part.strip()
        if part.startswith("@"):
            names.extend(config["meta_cases"][part])
        elif any(ch in part for ch in "*?["):
            names.extend(sorted(fnmatch.filter(config["cases"].keys(), part)))
        else:
            names.append(part)
    return names


def test_ci_and_reference_coverage():
    """Verify CI ``--hash-ref`` jobs match the stored reference data."""
    config = update_hashes.load_bench_config()
    text = (ROOT / ".gitlab-ci.yml").read_text(encoding="utf-8")
    blocks, current = {}, None
    for line in text.splitlines():
        top = re.match(r"^([A-Za-z0-9_.-]+):\s*$", line)
        if top:
            current = top.group(1)
            blocks[current] = []
        elif current is not None:
            blocks[current].append(line)

    enabled, accounted = [], 0
    for job, lines in blocks.items():
        block = "\n".join(lines)
        job_options = (re.findall(r'^\s*OPTIONS:\s*"([^"]*)"\s*$', block, re.M) or [""])[0]
        entries = re.findall(r"-\s*\{([^{}]*)\}", block, re.S)

        def field(entry, name):
            """Extract a quoted field value from a CI matrix entry.

            Args:
                entry: Matrix entry text.
                name: Field name to extract.

            Returns:
                Field value or ``None``.
            """
            match = re.search(rf'\b{name}:\s*"([^"]*)"', entry)
            return match.group(1) if match else None

        if entries:
            job_option_accounted = False
            for entry in entries:
                cases_spec, title = field(entry, "CASES"), field(entry, "TITLE")
                options = field(entry, "OPTIONS")
                if options is None:
                    options = job_options
                    if "--hash-ref" in options and not job_option_accounted:
                        accounted += options.count("--hash-ref")
                        job_option_accounted = True
                else:
                    accounted += options.count("--hash-ref")
                if "--hash-ref" in options:
                    enabled.append((job, cases_spec, title, options))
        elif "--hash-ref" in job_options:
            accounted += job_options.count("--hash-ref")
            enabled.append((job, None, job, job_options))

    raw = sum(line.count("--hash-ref") for line in text.splitlines()
              if not line.lstrip().startswith("#"))
    assert accounted == raw
    assert {(job, title) for job, _, title, _ in enabled} == {
        ("gfortran", "debug_base"), ("gfortran", "debug_nbq"),
        ("gfortran", "debug_sediment_mustang"), ("gfortran", "debug_other"),
        ("gfortran", "debug_vortex"), ("gfortran_schedule", "debug-complement"),
        ("gfortran_parallel_io", "restart_wetdry"),
        ("ifx", "debug_ifx-base"), ("ifx", "debug_ifx-nbq"),
        ("ifx", "debug_ifx-sediment_mustang"), ("ifx", "debug_ifx-other"),
        ("ifx", "debug_ifx-vortex"), ("ifx_schedule", "debug_ifx-complement"),
        ("ifx_parallel_io", "restart_ifx-wetdry"),
        ("nvfortran_openacc_gpu", "gpu_basin"),
        ("nvfortran_openacc_gpu", "gpu_soliton"),
        ("nvfortran_openacc_gpu", "gpu_vortex"),
        ("nvfortran_openacc_gpu", "gpu_equator"),
        ("nvfortran_openacc_gpu", "gpu_overflow"),
        ("nvfortran_openacc_gpu_allow_failure", "gpu_base"),
        ("nvfortran_openacc_gpu_allow_failure", "gpu_nbq"),
        ("nvfortran_openacc_gpu_allow_failure", "gpu_sediment_mustang"),
        ("nvfortran_openacc_gpu_allow_failure", "gpu_other"),
        ("nvfortran_openacc_gpu_allow_failure", "gpu_vortex_agrif"),
        ("nvfortran_openacc_gpu_parallel_io", "gpu_mpi_basin"),
        ("nvfortran_openacc_gpu_parallel_io", "gpu_mpi_soliton"),
        ("nvfortran_schedule", "gpu_debug-complement"),
        ("nvfortran_openacc_gpu_parallel_io_allow_failure", "gpu_restart_wetdry"),
    }

    contexts = {
        "gfortran": CTX,
        "ifx": "ifx/debug/bit_identical_math=false",
        "nvfortran": "nvfortran/debug/bit_identical_math=true",
    }
    for job, cases_spec, title, options in enabled:
        compiler = next(name for name in contexts if job.startswith(name))
        assert "--debug" in options
        for case_name in expand_cases(cases_spec, config):
            if case_name not in config["cases"]:
                continue
            outputs = config["cases"][case_name].get("check_outputs", [])
            if not outputs:
                continue
            assert (REFS / f"{case_name}.json").is_file()
            data = hashref.load_case_hashes(str(REFS), case_name, str(ROOT))
            entry = data["contexts"][contexts[compiler]]
            assert set(entry["files"]) == set(outputs)
            if "--restart" in options:
                assert set(entry["restart_files"]) == {"croco_restart.nc"}

    digest_re = re.compile(r"^[0-9a-f]{64}$")
    for json_path in sorted(REFS.glob("*.json")):
        data = hashref.load_case_hashes(str(REFS), json_path.stem, str(ROOT))
        assert set(data) == {"contexts"} and data["contexts"]
        for entry in data["contexts"].values():
            for section in ("files", "restart_files"):
                for digest in entry.get(section, {}).values():
                    assert isinstance(digest, str) and digest_re.match(digest)


ANSI_RE = re.compile(r"\x1b\[[0-9;]*m")


def strip_ansi(text):
    """Remove ANSI escape sequences from text.

    Args:
        text: Text possibly containing color codes.

    Returns:
        Plain text without ANSI escapes.
    """
    return ANSI_RE.sub("", text)


def last_nonempty_line(text):
    """Return the last non-empty line of stripped text.

    Args:
        text: Captured command output.

    Returns:
        Last non-empty line.
    """
    lines = [line for line in strip_ansi(text).splitlines() if line.strip()]
    assert lines
    return lines[-1]


class RecordingReport:
    """Minimal report recorder capturing ``report_status`` calls."""
    def __init__(self):
        """Initialize an empty call list."""
        self.calls = []

    def report_status(self, *args):
        """Record one status report call.

        Args:
            *args: Positional arguments passed by the bench.
        """
        self.calls.append(args)


def test_check_one_file_hash_status_output(tmp_path, capsys):
    """Verify OK/FAILED status output for hash-ref checks.

    Args:
        tmp_path: Pytest temporary directory fixture.
        capsys: Pytest stdout/stderr capture fixture.
    """
    refs = tmp_path / "refs"
    refs.mkdir()
    rundir = tmp_path / "rundir" / "TEST" / "sequential"
    rundir.mkdir(parents=True)
    out_nc = rundir / "out.nc"
    write_nc(out_nc, build_arrays())
    digest = hash_netcdf.compute_hash(str(out_nc))
    data = write_hash_json(refs / "TEST.json")
    data["contexts"][CTX]["files"]["out.nc"] = digest
    (refs / "TEST.json").write_text(json.dumps(data), encoding="utf-8")

    class Config:
        """Minimal config enabling hash-ref with debug mode."""
        debug = True
        hash_ref = str(refs)
        use_ref = False
        variant_ref_name = "sequential"
        continue_on_error = True
        croco_source_dir = str(ROOT)

    def make(continue_on_error=True, report=None):
        """Create a ``Croco`` stub configured for status output tests.

        Args:
            continue_on_error: Whether failures should be reported and swallowed.
            report: Optional report recorder.

        Returns:
            Configured ``Croco`` object.
        """
        config = Config()
        config.continue_on_error = continue_on_error
        config.report = report
        return make_croco(
            config=config, case_name="TEST", variant_name="sequential",
            restarted=False, dirname=str(rundir),
            case={"check_outputs": ["out.nc"]},
            variant={"tuning_familly": "gnu", "configure": ""},
        )

    # success
    report = RecordingReport()
    make(report=report).check_one_file("out.nc")
    out = strip_ansi(capsys.readouterr().out)
    line = last_nonempty_line(out)
    assert line.endswith("OK")
    assert "TEST" in line and "out.nc" in line and "hash-ref" in line
    assert report.calls == [("TEST", "sequential", False, "check", True)]

    # mismatch with continue_on_error=True
    mutate_file(out_nc, "v2", (3, 3))
    report = RecordingReport()
    make(continue_on_error=True, report=report).check_one_file("out.nc")
    out = strip_ansi(capsys.readouterr().out)
    assert "Hash mismatch" in out
    assert last_nonempty_line(out).endswith("FAILED")
    assert report.calls[0][:5] == ("TEST", "sequential", False, "check", False)
    assert "Hash mismatch" in report.calls[0][5]

    # mismatch with continue_on_error=False
    report = RecordingReport()
    with pytest.raises(Exception, match="Hash mismatch"):
        make(continue_on_error=False, report=report).check_one_file("out.nc")
    out = strip_ansi(capsys.readouterr().out)
    assert last_nonempty_line(out).endswith("FAILED")
    assert report.calls == []


def test_check_one_file_ref_dir_status_output(tmp_path, capsys):
    """Verify OK/FAILED status output for reference-directory checks.

    Args:
        tmp_path: Pytest temporary directory fixture.
        capsys: Pytest stdout/stderr capture fixture.
    """
    refs = tmp_path / "refs"
    ref_file = refs / "TEST" / "out.nc"
    ref_file.parent.mkdir(parents=True)
    write_nc(ref_file, build_arrays())
    rundir = tmp_path / "rundir" / "TEST" / "sequential"
    rundir.mkdir(parents=True)
    out_nc = rundir / "out.nc"
    write_nc(out_nc, build_arrays())

    class Config:
        """Minimal config using a reference directory instead of hash-ref."""
        debug = False
        hash_ref = False
        use_ref = str(refs)
        variant_ref_name = "sequential"
        continue_on_error = True
        croco_source_dir = str(ROOT)

    def make(continue_on_error=True, report=None):
        """Create a ``Croco`` stub configured for status output tests.

        Args:
            continue_on_error: Whether failures should be reported and swallowed.
            report: Optional report recorder.

        Returns:
            Configured ``Croco`` object.
        """
        config = Config()
        config.continue_on_error = continue_on_error
        config.report = report
        return make_croco(
            config=config, case_name="TEST", variant_name="sequential",
            restarted=False, dirname=str(rundir),
            case={"check_outputs": ["out.nc"]},
            variant={"tuning_familly": "gnu", "configure": ""},
        )

    report = RecordingReport()
    make(report=report).check_one_file("out.nc")
    out = strip_ansi(capsys.readouterr().out)
    line = last_nonempty_line(out)
    assert line.endswith("OK")
    assert "TEST" in line and "out.nc" in line
    assert "hash-ref" not in out
    assert report.calls == [("TEST", "sequential", False, "check", True)]

    mutate_file(out_nc, "v2", (3, 3))
    report = RecordingReport()
    make(continue_on_error=True, report=report).check_one_file("out.nc")
    out = strip_ansi(capsys.readouterr().out)
    assert last_nonempty_line(out).endswith("FAILED")
    assert "hash-ref" not in out
    assert report.calls[0][:5] == ("TEST", "sequential", False, "check", False)

    report = RecordingReport()
    with pytest.raises(Exception):
        make(continue_on_error=False, report=report).check_one_file("out.nc")
    out = strip_ansi(capsys.readouterr().out)
    assert last_nonempty_line(out).endswith("FAILED")
    assert report.calls == []
