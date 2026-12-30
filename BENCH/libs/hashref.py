##########################################################
#  CROCO build system, under CeCILL-C
#  CROCO website : http://www.croco-ocean.org
##########################################################

"""Helpers for stored NetCDF reference hashes (DEV/references/data/*.json)."""

import json
import os
import shlex
import subprocess
import sys

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
BIT_IDENTICAL_FLAG = "--with-bit-identical-run"


def _run_dev_program(croco_source_dir, filename, *args):
    """Run a helper program from DEV/references and return its stdout.

    Args:
        croco_source_dir: Path to the CROCO source tree.
        filename: Script filename under DEV/references/.
        *args: Command-line arguments forwarded to the script.

    Returns:
        Captured standard output of the script.

    Raises:
        Exception: If the script is missing or exits with a non-zero status.
    """
    script = os.path.join(croco_source_dir, "DEV", "references", filename)
    if not os.path.isfile(script):
        raise Exception(f"Reference hash program not found: {script}")
    result = subprocess.run(
        [sys.executable, script, *args], capture_output=True, text=True
    )
    if result.returncode != 0:
        raise Exception((result.stderr or result.stdout).strip())
    return result.stdout


def compute_hash(path: str, croco_source_dir: str) -> str:
    """Return the canonical BLAKE2b-256 digest of a NetCDF file.

    Args:
        path: NetCDF file to hash.
        croco_source_dir: CROCO source tree containing the hash helper.

    Returns:
        Lowercase 64-character hexadecimal digest.
    """
    return _run_dev_program(croco_source_dir, "hash_netcdf.py", path).strip()


def derive_variant_compiler(variant) -> str:
    """Derive the compiler name from a bench variant configuration.

    Args:
        variant: Variant mapping with ``configure`` and ``tuning_familly``.

    Returns:
        Compiler name used in the hash context (e.g. ``gfortran``, ``ifx``).

    Raises:
        Exception: If the configure string is ambiguous, unsupported or the
            compiler cannot be derived.
    """
    configure = variant.get("configure", "") or ""
    tokens = shlex.split(configure)
    fc_values = [
        os.path.basename(token.split("=", 1)[1])
        for token in tokens
        if token.startswith("FC=") and token.split("=", 1)[1]
    ]
    if len(set(fc_values)) > 1:
        raise Exception(f"Ambiguous FC values in configure '{configure}': {fc_values}")
    if (
        "--with-optim=poseidon" in tokens
        or "-fsanitize" in configure
        or any(token.startswith(("FFLAGS=", "CFLAGS=")) for token in tokens)
    ):
        raise Exception(f"Unsupported variant configure: '{configure}'")
    if fc_values:
        return fc_values[0]
    if variant.get("tuning_familly") == "gnu":
        allowed = ("--with-optim=openmp", "--with-splitting=")
        unexpected = [t for t in tokens if not t.startswith(allowed)]
        if unexpected:
            raise Exception(
                f"Cannot derive compiler for gnu configure '{configure}': {unexpected}"
            )
        return "gfortran"
    raise Exception(
        f"Cannot derive compiler for tuning_familly {variant.get('tuning_familly')!r}"
    )


def hash_context(config, variant) -> str | None:
    """Return the reference-hash context key for a debug bench run.

    Args:
        config: Bench configuration object exposing ``debug``.
        variant: Variant mapping whose configure string selects the compiler
            and whether the bit-identical math build is enabled.

    Returns:
        Context string ``<compiler>/debug/bit_identical_math=<true|false>``,
        or ``None`` when debug mode is disabled.
    """
    if not config.debug:
        return None
    compiler = derive_variant_compiler(variant)
    tokens = shlex.split(variant.get("configure", "") or "")
    math_bit_identical = BIT_IDENTICAL_FLAG in tokens
    return (
        f"{compiler}/debug/bit_identical_math="
        f"{'true' if math_bit_identical else 'false'}"
    )


def load_case_hashes(hash_ref_dir: str, case_name: str, croco_source_dir: str = None):
    """Load and validate the reference hash JSON for one case.

    Args:
        hash_ref_dir: Directory containing ``<case_name>.json``.
        case_name: Name of the case.
        croco_source_dir: Optional CROCO source tree; defaults to repo root.

    Returns:
        Parsed and validated reference hash mapping.
    """
    source_dir = croco_source_dir or REPO_ROOT
    path = os.path.join(hash_ref_dir, f"{case_name}.json")
    out = _run_dev_program(source_dir, "refhash_common.py", "validate", path)
    return json.loads(out)


def resolve_expected_digest(data, context: str, restarted: bool, filename: str) -> str:
    """Resolve the expected digest for one output file.

    Args:
        data: Reference hash mapping loaded from a case JSON file.
        context: Hash context key to look up.
        restarted: Whether the checked file comes from a restart run.
        filename: Output filename to look up.

    Returns:
        Expected 64-character hexadecimal digest.

    Raises:
        Exception: If the context, section or filename is missing.
    """
    contexts = data.get("contexts", {})
    if context not in contexts:
        raise Exception(f"No reference hash context '{context}'")
    entry = contexts[context]
    restart_files = entry.get("restart_files", {})
    section = "restart_files" if restarted and filename in restart_files else "files"
    if section not in entry or not isinstance(entry[section], dict):
        raise Exception(f"Reference hash context '{context}' has no '{section}' section")
    if filename not in entry[section]:
        raise Exception(
            f"No reference digest for '{filename}' in {section} of context '{context}'"
        )
    return entry[section][filename]


def compare_netcdf_file_to_hash(
    actual_file: str, expected_digest: str, croco_source_dir: str
) -> None:
    """Hash a NetCDF file and compare it with the expected digest.

    Args:
        actual_file: Path to the produced NetCDF file.
        expected_digest: Stored reference digest.
        croco_source_dir: CROCO source tree used to run the hash helper.

    Raises:
        Exception: If the file is missing or its digest differs.
    """
    if not os.path.isfile(actual_file):
        raise Exception(f"Actual NetCDF file not found: {actual_file}")
    actual = compute_hash(actual_file, croco_source_dir)
    if actual != expected_digest:
        raise Exception(
            f"Hash mismatch for {actual_file}: expected {expected_digest}, got {actual}"
        )
