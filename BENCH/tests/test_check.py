#!/bin/env python3
##########################################################
#  CROCO build system, under CeCILL-C
#  From Sébastien Valat (INRIA & LJK) - 2023
#  CROCO website : http://www.croco-ocean.org
##########################################################

##########################################################
# python
import shutil
import pytest

# numpy
import numpy

# netcdf
from netCDF4 import Dataset

# internal
from libs.check import compare_netcdf_files


##########################################################
def helper_create_netcdf_file(file: str) -> None:
    dataset = Dataset(file, "w", format="NETCDF4")

    # dimensions
    dataset.createDimension("time", None)
    dataset.createDimension("lat", 10)
    dataset.createDimension("lon", 10)

    # create some vars
    lats = dataset.createVariable("lat", "f4", ("lat",))
    lons = dataset.createVariable("lon", "f4", ("lon",))
    value = dataset.createVariable(
        "value",
        "f4",
        (
            "time",
            "lat",
            "lon",
        ),
    )

    # fill values
    lats[:] = numpy.arange(40.0, 50.0, 1.0)
    lons[:] = numpy.arange(-110.0, -100.0, 1.0)
    value[0, :, :] = numpy.random.uniform(
        0, 100, size=(10, 10)
    )  # unifrom random values
    value[1, :, :] = numpy.random.uniform(
        0, 100, size=(10, 10)
    )  # unifrom random values
    value[2, :, :] = numpy.random.uniform(
        0, 100, size=(10, 10)
    )  # unifrom random values

    # close
    dataset.close()


##########################################################
def help_patch_netcdf_file(file: str, variable_name: str, make_close: bool) -> None:
    # load & copy out the given variable
    dataset = Dataset(file, "r", format="NETCDF4")
    out = dataset.variables[variable_name][:]
    dataset.close()

    # change one value inside
    if make_close:
        out[1][5][5] += 0.00001
    else:
        out[1][5][5] = 3.869

    # write again (need to re-open to get it working)
    dataset = Dataset(file, "r+", format="NETCDF4")
    dataset.variables[variable_name][:] = out
    dataset.close()


##########################################################
def test_compare_ok(tmp_path):
    # create file
    helper_create_netcdf_file(f"{tmp_path}/test_check.nc")

    # make some copies
    shutil.copyfile(f"{tmp_path}/test_check.nc", f"{tmp_path}/test_check_copy_ok.nc")

    # compare both files are same
    compare_netcdf_files(
        f"{tmp_path}/test_check.nc", f"{tmp_path}/test_check_copy_ok.nc"
    )


##########################################################
def test_compare_not_ok(tmp_path):
    # create file
    helper_create_netcdf_file(f"{tmp_path}/test_check.nc")

    # copy & patch
    shutil.copyfile(
        f"{tmp_path}/test_check.nc", f"{tmp_path}/test_check_copy_not_ok.nc"
    )
    help_patch_netcdf_file(f"{tmp_path}/test_check_copy_not_ok.nc", "value", False)

    # compare
    with pytest.raises(Exception, match="Non strict equality in variable 'value'"):
        compare_netcdf_files(
            f"{tmp_path}/test_check.nc", f"{tmp_path}/test_check_copy_not_ok.nc"
        )


##########################################################
def test_compare_not_ok_close(tmp_path):
    # create file
    helper_create_netcdf_file(f"{tmp_path}/test_check.nc")

    # copy & patch
    shutil.copyfile(
        f"{tmp_path}/test_check.nc", f"{tmp_path}/test_check_copy_not_ok.nc"
    )
    help_patch_netcdf_file(f"{tmp_path}/test_check_copy_not_ok.nc", "value", True)

    # compare
    with pytest.raises(Exception, match="Non strict equality in variable 'value'"):
        compare_netcdf_files(
            f"{tmp_path}/test_check.nc", f"{tmp_path}/test_check_copy_not_ok.nc"
        )


def write_array(path, data):
    with Dataset(path, "w") as dataset:
        for dim, size in enumerate(data.shape):
            dataset.createDimension(f"d{dim}", size)
        variable = dataset.createVariable(
            "value", "f8", tuple(f"d{dim}" for dim in range(data.ndim))
        )
        variable[...] = data


@pytest.mark.parametrize("ndim", [2, 3, 4])
def test_diagnostics_ignore_edges_and_keep_original_coordinates(tmp_path, ndim):
    shape = (2,) * (ndim - 2) + (6, 6)
    ref = numpy.zeros(shape)
    actual = numpy.zeros(shape)
    # More edge differences than the per-variable diagnostic limit.
    actual[..., 0, :] = 10
    actual[..., :, 0] = 10
    interior = (1,) * (ndim - 2) + (2, 3)
    actual[interior] = 1
    ref_file, actual_file = tmp_path / "ref.nc", tmp_path / "actual.nc"
    write_array(ref_file, ref)
    write_array(actual_file, actual)

    with pytest.raises(Exception) as exc:
        compare_netcdf_files(str(ref_file), str(actual_file))
    message = str(exc.value)
    assert ",".join(map(str, interior)) in message
    assert "diff=1.0" in message
    assert "diff=10.0" not in message


@pytest.mark.parametrize("ndim", [2, 3, 4])
def test_edge_only_differences_do_not_fail(tmp_path, ndim):
    shape = (2,) * (ndim - 2) + (6, 6)
    ref = numpy.zeros(shape)
    actual = ref.copy()
    actual[..., 0, :] = 10
    actual[..., :, -1] = -10
    ref_file, actual_file = tmp_path / "ref.nc", tmp_path / "actual.nc"
    write_array(ref_file, ref)
    write_array(actual_file, actual)
    compare_netcdf_files(str(ref_file), str(actual_file))
    compare_netcdf_files(str(ref_file), str(actual_file), strict=False, atol=0.25)


def test_strict_and_tolerance_modes(tmp_path):
    ref = numpy.zeros((4, 4))
    actual = ref.copy()
    actual[1, 2] = 0.125
    ref_file, actual_file = tmp_path / "ref.nc", tmp_path / "actual.nc"
    write_array(ref_file, ref)
    write_array(actual_file, actual)

    compare_netcdf_files(str(ref_file), str(actual_file), strict=False, atol=0.125)
    with pytest.raises(Exception, match="Non strict equality"):
        compare_netcdf_files(str(ref_file), str(actual_file), strict=True, atol=0.25)
    for atol in (0.0, 0.0625):
        with pytest.raises(Exception, match="Non close equality") as exc:
            compare_netcdf_files(str(ref_file), str(actual_file), strict=False, atol=atol)
        assert "1,2" in str(exc.value)


@pytest.mark.parametrize("strict,atol", [(True, 0.0), (False, 0.0), (False, 0.1)])
@pytest.mark.parametrize("value", [numpy.nan, numpy.inf, -numpy.inf])
def test_nonfinite_values_are_diagnosed(tmp_path, strict, atol, value):
    ref = numpy.zeros((4, 4))
    actual = ref.copy()
    actual[1, 2] = value
    ref_file, actual_file = tmp_path / "ref.nc", tmp_path / "actual.nc"
    write_array(ref_file, ref)
    write_array(actual_file, actual)
    with pytest.raises(Exception) as exc:
        compare_netcdf_files(str(ref_file), str(actual_file), strict=strict, atol=atol)
    assert "1,2" in str(exc.value)
    assert str(value) in str(exc.value)


def test_matching_infinities_and_nan_semantics(tmp_path):
    ref = numpy.zeros((4, 4))
    ref[1, 1] = numpy.inf
    ref[2, 2] = -numpy.inf
    ref_file, actual_file = tmp_path / "ref.nc", tmp_path / "actual.nc"
    write_array(ref_file, ref)
    write_array(actual_file, ref)
    compare_netcdf_files(str(ref_file), str(actual_file), strict=False, atol=0.1)

    ref[1, 2] = numpy.nan
    write_array(ref_file, ref)
    write_array(actual_file, ref)
    with pytest.raises(Exception, match="1,2"):
        compare_netcdf_files(str(ref_file), str(actual_file), strict=False, atol=0.1)


@pytest.mark.parametrize("shape,index", [((), ()), ((4,), (0,)), ((2, 2, 2, 2, 2), (0, 0, 0, 0, 0))])
def test_other_dimensions_compare_the_whole_array(tmp_path, shape, index):
    ref = numpy.zeros(shape)
    actual = ref.copy()
    actual[index] = 1
    ref_file, actual_file = tmp_path / "ref.nc", tmp_path / "actual.nc"
    write_array(ref_file, ref)
    write_array(actual_file, actual)
    with pytest.raises(Exception, match="Non close equality"):
        compare_netcdf_files(str(ref_file), str(actual_file), strict=False)
