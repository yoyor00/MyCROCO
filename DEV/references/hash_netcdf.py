#!/usr/bin/env python3
"""Compute a canonical BLAKE2b-256 digest of a CROCO NetCDF output file.

Canonicalization rules:

* variables named ``spherical``, ``hc`` and ``time_step`` are skipped;
* the outer layer of 2-D/3-D/4-D variables is removed because it may contain
  uninitialized data (e.g. ``[1:-1, 1:-1]`` for 2-D);
* all other ranks are hashed in full;
* global and variable metadata (attributes, history, timestamps) are ignored;
* all non-skipped variables present in the file are hashed.

Usage:
    python3 DEV/references/hash_netcdf.py FILE.nc
"""

import hashlib
import os
import sys

import numpy as np
from netCDF4 import Dataset

SKIPPED = {"spherical", "hc", "time_step"}


def extract_comparable(var):
    """Return the comparable array for a NetCDF4 variable.

    Args:
        var: NetCDF4 variable to extract data from.

    Returns:
        Array data with the outer halo layer removed for 2-D/3-D/4-D
        variables; other ranks are returned in full.
    """
    shape = var.shape
    if len(shape) == 2:
        return var[1:-1, 1:-1].data
    if len(shape) == 3:
        return var[:, 1:-1, 1:-1].data
    if len(shape) == 4:
        return var[:, :, 1:-1, 1:-1].data
    return var[:].data


def compute_hash(path: str) -> str:
    """Return the 64-character lowercase hex digest of ``path``.

    Args:
        path: NetCDF file to hash.

    Returns:
        BLAKE2b-256 digest as a lowercase hexadecimal string.

    Raises:
        FileNotFoundError: If ``path`` does not exist.
        RuntimeError: If the NetCDF file cannot be read.
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(f"NetCDF file not found: {path}")

    h = hashlib.blake2b(digest_size=32)
    try:
        with Dataset(path, "r") as ds:
            for name in sorted(ds.variables):
                if name in SKIPPED:
                    continue
                var = ds.variables[name]
                arr = np.ascontiguousarray(extract_comparable(var))
                # Normalize byte order so equivalent little/big-endian files
                # produce the same digest.
                normalized_dtype = arr.dtype.newbyteorder("<")
                arr = arr.astype(normalized_dtype, copy=False)
                arr = np.ascontiguousarray(arr)
                h.update(name.encode("utf-8") + b"\0")
                h.update(str(arr.dtype).encode("ascii") + b"\0")
                h.update(str(arr.shape).encode("ascii") + b"\0")
                h.update(arr.tobytes())
    except FileNotFoundError:
        raise
    except Exception as exc:
        raise RuntimeError(
            f"Failed to read NetCDF file '{path}': {exc}"
        ) from exc
    return h.hexdigest()


def main(argv=None) -> int:
    """CLI entry point: hash one NetCDF file and print its digest.

    Args:
        argv: Optional argument list; defaults to ``sys.argv[1:]``.

    Returns:
        Process exit code (0 on success, 2 on usage error, 1 on failure).
    """
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        print(
            "Usage: python3 DEV/references/hash_netcdf.py FILE.nc",
            file=sys.stderr,
        )
        return 2
    try:
        digest = compute_hash(argv[0])
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    print(digest)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
