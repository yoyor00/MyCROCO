#!/bin/env python3
##########################################################
#  CROCO build system, under CeCILL-C
#  From Sébastien Valat (INRIA & LJK) - 2023
#  CROCO website : http://www.croco-ocean.org
##########################################################

##########################################################
# imports
from netCDF4 import Dataset
import numpy
from .helpers import Messaging


##########################################################
class CompareErrorLogger:
    def __init__(self, max_stored: int = 10, max_total: int = 50):
        self.count = 0
        self.var_error_logs = {}
        self.var_error_count = {}
        self.max_stored = max_stored
        self.max_total = max_total

    def append(
        self,
        varname: str,
        ref,
        actual,
        coord: list,
        is_strict_compare: bool = True,
    ):
        # to help readability with right operator displayed
        if is_strict_compare:
            compare_name = "strict"
            operator = "!="
        else:
            compare_name = "close"
            operator = "!~="

        # calc diff
        diff = abs(ref - actual)

        # build message
        self.append_raw(
            varname,
            "Non %s equality in variable '%s' at %s: ref %s actual : %s %s %s (diff=%s)"
            % (
                compare_name,
                varname,
                {",".join(coord)},
                operator,
                ref,
                operator,
                actual,
                diff,
            ),
        )

    def append_raw(self, varname: str, message: str):
        # count it
        self.count += 1

        # first seen for this var
        if varname not in self.var_error_logs:
            self.var_error_logs[varname] = []
            self.var_error_count[varname] = 0

        # count & get log
        self.var_error_count[varname] += 1
        var_error_log = self.var_error_logs[varname]

        # extract some meaning on limits
        can_still_log_var = len(var_error_log) <= self.max_stored

        # if can still log
        if can_still_log_var:
            var_error_log.append(message)

    def has_error(self) -> bool:
        return self.count > 0

    def __str__(self):
        # prepare some vars
        error_var_names = ", ".join(self.var_error_logs.keys())
        total_error_count = self.count

        # prep per variable messages
        var_messages = []
        log_count = 0
        for varname, log in self.var_error_logs.items():
            var_messages.append(f"-------------------- {varname} ---------------------")
            for entry in log:
                log_count += 1
                if log_count < self.max_total:
                    var_messages.append(entry)
                elif log_count == self.max_total:
                    var_messages.append(
                        ".................... too many errors "
                        + f"(>{self.max_total}), stop logging details ............."
                    )

        # assemble details
        details = "\n".join(var_messages)

        # build full message
        message = f"Found {total_error_count} errors in : {error_var_names}\n{details}"

        # ok
        return message


##########################################################
def compare_netcdf_variables(
    ref: Dataset,
    actual: Dataset,
    skipped=["spherical", "hc", "time_step"],
    *,
    strict: bool = True,
    atol: float = 0.0,
) -> None:
    """
    Compare variables between two NetCDF datasets, checking for shape consistency
    and value equality. Logs detailed errors if discrepancies are found.

    Args:
        ref: Reference NetCDF dataset.
        actual: Actual NetCDF dataset to compare with.
        skipped: List of variable names to skip during comparison (default is ["spherical", "hc"]).
        strict: Also require bit-identical values (default True).  The
            tolerance only applies when this is False.
        atol: Absolute tolerance, ignored while 'strict' is True (default 0,
            i.e. exact).  Absolute rather than relative on purpose: a relative
            tolerance is decided by the near-zero tail of a field, not by its
            physics, and gives no slack at all where the reference is 0.
    """
    for var in ref.variables.keys():
        if var in skipped:
            continue
        # Extract and check shapes
        compare_shapes(ref, actual, var)

        # Compare values: interior domain or entire array
        need_value_compare, error_logger = compare_values(
            ref, actual, var, strict=strict, atol=atol
        )

        if need_value_compare:
            # Log detailed errors with recursion if needed
            log_comparison_errors(
                ref, actual, var, error_logger, strict=strict, atol=atol
            )


def compare_shapes(ref: Dataset, actual: Dataset, var: str) -> None:
    shape_ref = ref.variables[var].shape
    shape_actual = actual.variables[var].shape
    if shape_ref != shape_actual:
        Messaging.step_error(f"Shape is not the same for variable '{var}'")
        raise Exception(f"Shape is not the same for variable '{var}'")


def compare_values(
    ref: Dataset,
    actual: Dataset,
    var: str,
    *,
    strict: bool = True,
    atol: float = 0.0,
):
    np_ref, np_actual = extract_comparable_arrays(ref, actual, var)

    need_value_compare = False
    # Error logger for differences
    error_logger = CompareErrorLogger(max_stored=10, max_total=50)

    # 'atol' defaults to 0, so this is exact equality unless the caller asked
    # for a tolerance: the default comparison is the strict one.
    if not numpy.allclose(np_ref, np_actual, rtol=0.0, atol=atol):
        need_value_compare = True
        error_logger.append_raw(
            var,
            f"Variable '{var}' not close equal via numpy.allclose() "
            + f"(atol={atol:g})",
        )

    if strict and (np_ref != np_actual).any():
        need_value_compare = True
        error_logger.append_raw(
            var, f"Variable '{var}' not strict equal via numpy.any()"
        )

    return need_value_compare, error_logger


def extract_comparable_arrays(ref: Dataset, actual: Dataset, var: str):
    shape_ref = ref.variables[var].shape

    # Slice NetCDF4 variable first, then convert — avoids masked array deprecation
    # [1:-1, 1:-1] to check only interior domain
    if len(shape_ref) == 2:
        return (
            ref.variables[var][1:-1, 1:-1].data,
            actual.variables[var][1:-1, 1:-1].data,
        )
    elif len(shape_ref) == 3:
        return (
            ref.variables[var][:, 1:-1, 1:-1].data,
            actual.variables[var][:, 1:-1, 1:-1].data,
        )
    elif len(shape_ref) == 4:
        return (
            ref.variables[var][:, :, 1:-1, 1:-1].data,
            actual.variables[var][:, :, 1:-1, 1:-1].data,
        )
    else:
        return (
            ref.variables[var][:].data,
            actual.variables[var][:].data,
        )


def log_comparison_errors(
    ref: Dataset,
    actual: Dataset,
    var: str,
    error_logger: CompareErrorLogger,
    *,
    strict: bool = True,
    atol: float = 0.0,
) -> None:
    # Diagnose precisely the domain checked by compare_values.  Otherwise
    # edge differences, which do not trigger the gate, can exhaust the log
    # before the interior mismatch is reported.  Keep NetCDF coordinates.
    np_ref, np_actual = extract_comparable_arrays(ref, actual, var)
    np_ref, np_actual = numpy.asarray(np_ref), numpy.asarray(np_actual)
    ndim = len(ref.variables[var].shape)
    offsets = (0,) * (ndim - 2) + (1, 1) if 2 <= ndim <= 4 else (0,) * ndim
    # Use numpy's elementwise predicate, including its non-finite and dtype
    # behavior, so the detailed mismatches are exactly those of the gate.
    close_errors = ~numpy.isclose(np_ref, np_actual, rtol=0.0, atol=atol)
    strict_errors = np_ref != np_actual
    if strict and atol == 0.0:
        close_errors = numpy.zeros_like(close_errors, dtype=bool)
    if not strict:
        strict_errors = numpy.zeros_like(strict_errors, dtype=bool)
    for flat_index in numpy.flatnonzero(close_errors | strict_errors):
        index = numpy.unravel_index(flat_index, np_ref.shape)
        coord = [str(i + offset) for i, offset in zip(index, offsets)]
        if close_errors[index]:
            error_logger.append(
                var, np_ref[index], np_actual[index], coord,
                is_strict_compare=False,
            )
        if strict_errors[index]:
            error_logger.append(var, np_ref[index], np_actual[index], coord)

    if not error_logger.has_error():
        raise Exception(
            "Ref is different from actual because need_value_compare "
            + "has been set to true. Nevertheless, error_logger did "
            + "not catch the error(s). This is a bug."
        )

    raise Exception(f"Errors detected for variable '{var}': \n{error_logger}")


##########################################################
def compare_netcdf_files(
    ref_file: str, actual_file: str, *, strict: bool = True, atol: float = 0.0
) -> None:
    # load
    ref = Dataset(ref_file, "r")
    actual = Dataset(actual_file, "r")

    # check & forward exception if has one
    try:
        compare_netcdf_variables(ref, actual, strict=strict, atol=atol)
    except Exception as e:
        raise Exception(
            "Error while checking\n"
            + f" - refere : {ref_file}\n"
            + f" - actual : {actual_file}\n"
            + "-----------------------------------------------\n"
            + str(e)
        )
    finally:
        ref.close()
        actual.close()
