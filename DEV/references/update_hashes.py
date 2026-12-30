#!/usr/bin/env python3
"""Compute, update and verify reference NetCDF hash JSON files.

Loads case definitions from ``BENCH/config.jsonc`` and hashes real NetCDF
outputs found in a bench work directory; it never fabricates placeholder
digests.
"""

import argparse
import difflib
import importlib.util
import json
import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BENCH_DIR = ROOT / "BENCH"
REFS_ROOT = ROOT / "DEV" / "references"
DEFAULT_REFS_DIR = REFS_ROOT / "data"
HASH_SCRIPT = REFS_ROOT / "hash_netcdf.py"

sys.path.insert(0, str(REFS_ROOT))
import refhash_common

# compiler name -> (context compiler, math_bit_identical, reference variant)
COMPILER_CONTEXTS = {
    "gfortran": ("gfortran", "false", "sequential"),
    "ifx": ("ifx", "false", "sequential-ifx"),
    "ifort": ("ifort", "false", "sequential-ifort"),
    "nvfortran": ("nvfortran", "true", "sequential-nvfortran-bitident"),
}


class UpdateError(Exception):
    """Raised when reference hash generation or validation fails."""


def load_hash_module():
    """Load DEV/references/hash_netcdf.py as a Python module.

    Returns:
        Imported module exposing ``compute_hash``.

    Raises:
        UpdateError: If the hash script is missing.
    """
    if not HASH_SCRIPT.is_file():
        raise UpdateError(f"Hash extractor not found: {HASH_SCRIPT}")
    spec = importlib.util.spec_from_file_location("croco_hash_netcdf", HASH_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_bench_config():
    """Load BENCH/config.jsonc and merge its imported configuration files.

    Returns:
        Merged bench configuration mapping.

    Raises:
        UpdateError: If an imported file defines a duplicate key.
    """
    import glob
    import json5

    path = BENCH_DIR / "config.jsonc"
    with open(path, "r", encoding="utf-8") as fp:
        config = json5.load(fp)
    for target, patterns in config.get("imports", {}).items():
        if config.get(target) is None:
            config[target] = {}
        for pattern in patterns:
            for file in sorted(glob.glob(str(BENCH_DIR / pattern))):
                with open(file, "r", encoding="utf-8") as fp:
                    data = json5.load(fp)
                for key, value in data.items():
                    if key in config[target]:
                        raise UpdateError(
                            f"Duplicate key '{key}' while importing {file}"
                        )
                    config[target][key] = value
    return config


def select_cases(args, config):
    """Select and validate case names from the CLI arguments.

    Args:
        args: Parsed CLI arguments with ``cases``/``all_non_realist``.
        config: Merged bench configuration mapping.

    Returns:
        List of selected case names.

    Raises:
        UpdateError: If the selection is invalid or a case is not hashable.
    """
    if args.cases and args.all_non_realist:
        raise UpdateError("Use either --cases or --all-non-realist, not both")
    if args.cases:
        names = [name.strip() for name in args.cases.split(",") if name.strip()]
        if not names:
            raise UpdateError("--cases is empty")
        unknown = [name for name in names if name not in config["cases"]]
        if unknown:
            raise UpdateError(f"Unknown case(s): {', '.join(unknown)}")
        for name in names:
            case_cfg = config["cases"][name]
            if "croco_files_path" in case_cfg:
                raise UpdateError(
                    f"Case '{name}' is a realist case (croco_files_path present); "
                    "realist cases are excluded from reference hashes for now"
                )
            if not case_cfg.get("check_outputs"):
                raise UpdateError(
                    f"Case '{name}' has no check_outputs declared; cannot hash/verify"
                )
        return names
    if args.all_non_realist:
        return sorted(
            name
            for name, case in config["cases"].items()
            if "croco_files_path" not in case and case.get("check_outputs")
        )
    raise UpdateError("Specify --cases CASE1,CASE2 or --all-non-realist")


def context_for_compiler(compiler):
    """Return the hash context key and reference variant for a compiler.

    Args:
        compiler: Compiler name (``gfortran``, ``ifx``, ``ifort`` or
            ``nvfortran``).

    Returns:
        Tuple ``(context_key, reference_variant)``.

    Raises:
        UpdateError: If the compiler is unknown.
    """
    if compiler not in COMPILER_CONTEXTS:
        raise UpdateError(
            f"Unknown compiler '{compiler}'. Expected one of: "
            + ", ".join(sorted(COMPILER_CONTEXTS))
        )
    ctx_compiler, math_bit_identical, reference_variant = COMPILER_CONTEXTS[compiler]
    context_key = (
        f"{ctx_compiler}/debug/bit_identical_math={math_bit_identical}"
    )
    return context_key, reference_variant


def validate_run_dir(
    run_dir: Path,
    case_name: str,
    compiler: str,
    math_bit_identical: bool,
) -> None:
    """Check that a rundir has matching build metadata.

    Args:
        run_dir: Benchmark run directory containing ``bench_build.json``.
        case_name: Case name used in error messages.
        compiler: Expected compiler name.
        math_bit_identical: Expected math-bit-identical build setting.

    Raises:
        UpdateError: If metadata is missing, invalid or does not match.
    """
    if not run_dir.is_dir():
        raise UpdateError(f"Run directory not found: {run_dir}")
    meta_path = run_dir / "bench_build.json"
    if not meta_path.is_file():
        raise UpdateError(
            f"Cannot verify compiler/debug build for case '{case_name}': "
            f"missing {meta_path}"
        )
    try:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
    except Exception as exc:
        raise UpdateError(f"Failed to parse build metadata '{meta_path}': {exc}") from exc
    if not isinstance(meta, dict):
        raise UpdateError(f"Invalid build metadata '{meta_path}': expected an object")
    if meta.get("compiler") != compiler:
        raise UpdateError(
            f"Run directory {run_dir} for case '{case_name}' records compiler "
            f"{meta.get('compiler')!r}, expected '{compiler}'"
        )
    if meta.get("debug") is not True:
        raise UpdateError(
            f"Run directory {run_dir} for case '{case_name}' is not a debug build"
        )
    if bool(meta.get("math_bit_identical")) is not math_bit_identical:
        raise UpdateError(
            f"Run directory {run_dir} for case '{case_name}' math_bit_identical "
            "setting does not match requested context"
        )


def hash_required_file(base_dir: Path, filename: str, compute_hash):
    """Compute the digest of a required NetCDF output file.

    Args:
        base_dir: Directory containing the output file.
        filename: Output filename.
        compute_hash: Callable that hashes a file path.

    Returns:
        File digest.

    Raises:
        UpdateError: If the file is missing or cannot be hashed.
    """
    path = base_dir / filename
    if not path.is_file():
        raise UpdateError(f"Required NetCDF output not found: {path}")
    try:
        return compute_hash(str(path))
    except Exception as exc:
        raise UpdateError(f"Failed to hash '{path}': {exc}") from exc


def compute_case_sections(
    case_name,
    case_cfg,
    rundir: Path,
    reference_variant: str,
    compute_hash,
    compiler: str,
    math_bit_identical: bool,
):
    """Collect digests for one case from normal and restart rundirs.

    Args:
        case_name: Case name.
        case_cfg: Case configuration mapping.
        rundir: Bench work directory.
        reference_variant: Variant directory name to hash.
        compute_hash: Callable that hashes a file path.
        compiler: Expected compiler name.
        math_bit_identical: Expected math-bit-identical build setting.

    Returns:
        Tuple ``(files, restart_files, restart_outputs)``; the restart
        entries are ``None`` when no restart run directory exists.

    Raises:
        UpdateError: If outputs are missing or build metadata mismatches.
    """
    outputs = list(case_cfg.get("check_outputs", []))
    if not outputs:
        raise UpdateError(
            f"Case '{case_name}' has no check_outputs declared; cannot hash/verify"
        )

    normal_dir = rundir / case_name / reference_variant
    validate_run_dir(normal_dir, case_name, compiler, math_bit_identical)
    files = {}
    for filename in outputs:
        files[filename] = hash_required_file(normal_dir, filename, compute_hash)

    restart_dir = rundir / case_name / f"{reference_variant}-rst"
    restart_files = None
    restart_outputs = None
    if restart_dir.is_dir():
        validate_run_dir(restart_dir, case_name, compiler, math_bit_identical)
        restart_outputs = {}
        for filename in outputs:
            restart_outputs[filename] = hash_required_file(
                restart_dir, filename, compute_hash
            )
        restart_files = {
            "croco_restart.nc": hash_required_file(
                restart_dir, "croco_restart.nc", compute_hash
            )
        }
    return files, restart_files, restart_outputs


def make_updated_text(
    case_name,
    refs_dir: Path,
    context_key: str,
    files,
    restart_files,
    force: bool,
):
    """Build the updated JSON text for one case context.

    Args:
        case_name: Case name.
        refs_dir: Directory containing reference JSON files.
        context_key: Context key to insert or replace.
        files: Mapping of output filename to digest.
        restart_files: Optional mapping for restart-only files.
        force: Whether to allow overwriting a changed existing context.

    Returns:
        Tuple ``(path, old_text, new_text)``.

    Raises:
        UpdateError: If existing JSON is invalid or would change without force.
    """
    path = refs_dir / f"{case_name}.json"
    old_text = None
    if path.exists():
        old_text = path.read_text(encoding="utf-8")
        try:
            data = json.loads(old_text)
        except Exception as exc:
            raise UpdateError(f"Failed to parse existing reference JSON '{path}': {exc}") from exc
        refhash_common.validate_case_data(str(path), data)
        existing_ctx = data.get("contexts", {}).get(context_key)
    else:
        data = {"contexts": {}}
        existing_ctx = None

    new_ctx = {"files": files}
    if restart_files is not None:
        new_ctx["restart_files"] = restart_files

    if existing_ctx is not None and existing_ctx != new_ctx and not force:
        raise UpdateError(
            f"Reference context '{context_key}' already exists in '{path}' and "
            f"would change; rerun with --force after reviewing the diff"
        )

    data.setdefault("contexts", {})[context_key] = new_ctx
    new_text = json.dumps(data, indent=2, sort_keys=True) + "\n"
    return path, old_text, new_text


def print_diff(path: Path, old_text, new_text):
    """Print a unified diff for a reference JSON update.

    Args:
        path: Path of the JSON file being updated.
        old_text: Previous file content, or ``None`` for a new file.
        new_text: New file content.
    """
    old_lines = (old_text or "").splitlines(keepends=True)
    new_lines = new_text.splitlines(keepends=True)
    fromfile = str(path) if old_text is not None else f"{path} (new)"
    diff = difflib.unified_diff(
        old_lines,
        new_lines,
        fromfile=fromfile,
        tofile=str(path),
    )
    sys.stdout.writelines(diff)


def atomic_write(path: Path, text: str):
    """Atomically write text to a file using a temporary sibling.

    Args:
        path: Destination path.
        text: Content to write.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    current_umask = os.umask(0)
    os.umask(current_umask)
    mode = 0o666 & ~current_umask
    fd, tmp_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent)
    )
    try:
        os.fchmod(fd, mode)
        with os.fdopen(fd, "w", encoding="utf-8") as fp:
            fp.write(text)
            fp.flush()
            os.fsync(fp.fileno())
        os.replace(tmp_name, path)
    except Exception:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def cmd_update(args, config, hash_module):
    """Run the ``update`` subcommand.

    Args:
        args: Parsed CLI arguments.
        config: Merged bench configuration.
        hash_module: Module exposing ``compute_hash``.

    Returns:
        Process exit code (0 on success).

    Raises:
        UpdateError: If validation or hashing fails.
    """
    refs_dir = Path(args.refs_dir).resolve()
    rundir = Path(args.rundir).resolve()
    if not rundir.is_dir():
        raise UpdateError(f"Rundir not found: {rundir}")
    if not refs_dir.is_dir():
        raise UpdateError(f"References directory not found: {refs_dir}")

    context_key, reference_variant = context_for_compiler(args.compiler)
    math_bit_identical = context_key.endswith("bit_identical_math=true")
    case_names = select_cases(args, config)

    planned = []
    for case_name in case_names:
        case_cfg = config["cases"][case_name]
        files, restart_files, restart_outputs = compute_case_sections(
            case_name,
            case_cfg,
            rundir,
            reference_variant,
            hash_module.compute_hash,
            args.compiler,
            math_bit_identical,
        )
        if restart_outputs is not None:
            for filename, digest in restart_outputs.items():
                if files.get(filename) != digest:
                    raise UpdateError(
                        f"Case '{case_name}': restarted output '{filename}' differs "
                        "from the normal output; compact schema stores final outputs "
                        "in 'files'"
                    )
        path, old_text, new_text = make_updated_text(
            case_name,
            refs_dir,
            context_key,
            files,
            restart_files,
            args.force,
        )
        planned.append((case_name, path, old_text, new_text))

    # All cases validated and hashed before writing anything.
    for label, path, old_text, new_text in planned:
        if old_text == new_text:
            print(f"Unchanged {label}: {path}")
            continue
        if args.dry_run:
            print(f"Dry-run diff for {label}:")
            print_diff(path, old_text, new_text)
        else:
            atomic_write(path, new_text)
            print(f"Updated {label}: {path}")
    return 0


def cmd_verify(args, config, hash_module):
    """Run the ``verify`` subcommand.

    Args:
        args: Parsed CLI arguments.
        config: Merged bench configuration.
        hash_module: Module exposing ``compute_hash``.

    Returns:
        Process exit code (1 on mismatch, 0 otherwise).

    Raises:
        UpdateError: If inputs are missing or invalid.
    """
    refs_dir = Path(args.refs_dir).resolve()
    rundir = Path(args.rundir).resolve()
    if not rundir.is_dir():
        raise UpdateError(f"Rundir not found: {rundir}")
    if not refs_dir.is_dir():
        raise UpdateError(f"References directory not found: {refs_dir}")
    context_key, reference_variant = context_for_compiler(args.compiler)
    math_bit_identical = context_key.endswith("bit_identical_math=true")
    case_names = select_cases(args, config)

    failures = []
    checked = 0
    for case_name in case_names:
        case_cfg = config["cases"][case_name]
        path = refs_dir / f"{case_name}.json"
        if not path.is_file():
            raise UpdateError(f"Reference JSON not found for case '{case_name}': {path}")
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except Exception as exc:
            raise UpdateError(f"Failed to parse reference JSON '{path}': {exc}") from exc
        refhash_common.validate_case_data(str(path), data)
        contexts = data.get("contexts", {})
        if context_key not in contexts:
            raise UpdateError(
                f"No context '{context_key}' in '{path}' for case '{case_name}'"
            )
        stored_ctx = contexts[context_key]
        files, restart_files, restart_outputs = compute_case_sections(
            case_name,
            case_cfg,
            rundir,
            reference_variant,
            hash_module.compute_hash,
            args.compiler,
            math_bit_identical,
        )

        expected_files = stored_ctx.get("files", {})
        if set(expected_files.keys()) != set(files.keys()):
            failures.append(
                f"{case_name}: files keys differ: stored={sorted(expected_files)} "
                f"actual={sorted(files)}"
            )
        else:
            for filename, digest in files.items():
                if expected_files[filename] != digest:
                    failures.append(
                        f"{case_name}: {filename} hash mismatch: "
                        f"expected {expected_files[filename]}, got {digest}"
                    )
                checked += 1

        if restart_outputs is not None:
            for filename, digest in restart_outputs.items():
                expected = expected_files.get(filename)
                if expected != digest:
                    failures.append(
                        f"{case_name}: restarted {filename} hash mismatch: "
                        f"expected {expected}, got {digest}"
                    )
                checked += 1

        stored_restart = stored_ctx.get("restart_files")
        if restart_files is not None:
            if not isinstance(stored_restart, dict):
                failures.append(
                    f"{case_name}: restart run data present but no restart_files in context"
                )
            elif set(stored_restart.keys()) != set(restart_files.keys()):
                failures.append(
                    f"{case_name}: restart_files keys differ: "
                    f"stored={sorted(stored_restart)} actual={sorted(restart_files)}"
                )
            else:
                for filename, digest in restart_files.items():
                    if stored_restart[filename] != digest:
                        failures.append(
                            f"{case_name}: restart {filename} hash mismatch: "
                            f"expected {stored_restart[filename]}, got {digest}"
                        )
                    checked += 1
        elif isinstance(stored_restart, dict) and stored_restart:
            failures.append(
                f"{case_name}: context stores restart_files but no restarted run dir found"
            )

    if failures:
        for failure in failures:
            print(f"MISMATCH: {failure}", file=sys.stderr)
        print(f"Verification failed with {len(failures)} mismatch(es)", file=sys.stderr)
        return 1
    print(f"Verification OK ({checked} file digest(s) checked)")
    return 0


def cmd_validate(args):
    """Run the ``validate`` subcommand.

    Args:
        args: Parsed CLI arguments.

    Returns:
        Process exit code (0 on success).
    """
    refs_dir = Path(args.refs_dir).resolve()
    if not refs_dir.is_dir():
        raise UpdateError(f"References directory not found: {refs_dir}")
    checked = 0
    for path in sorted(refs_dir.glob("*.json")):
        refhash_common.load_case_file(str(path))
        checked += 1
    print(f"Reference JSON OK ({checked} case file(s) validated)")
    return 0


def build_parser():
    """Build the command-line argument parser.

    Returns:
        Configured ``argparse.ArgumentParser``.
    """
    parser = argparse.ArgumentParser(
        prog="update_hashes.py",
        description="Compute/update/verify reference NetCDF hashes.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_compute = sub.add_parser("compute", help="Hash one NetCDF file")
    p_compute.add_argument("file", help="NetCDF file to hash")

    def add_common(p):
        """Add options shared by the update and verify subcommands.

        Args:
            p: Subcommand parser to extend.
        """
        p.add_argument("--compiler", required=True, help="gfortran, ifx, ifort or nvfortran")
        p.add_argument("--rundir", required=True, help="Bench work directory")
        p.add_argument("--cases", help="Comma separated case names")
        p.add_argument(
            "--all-non-realist",
            action="store_true",
            help="Select all non-realist cases with check_outputs",
        )
        p.add_argument(
            "--refs-dir",
            default=str(DEFAULT_REFS_DIR),
            help="Reference JSON directory (default DEV/references)",
        )

    p_update = sub.add_parser("update")
    add_common(p_update)
    p_update.add_argument("--force", action="store_true", help="Overwrite changed contexts")
    p_update.add_argument("--dry-run", action="store_true", help="Show diffs without writing")

    p_verify = sub.add_parser("verify")
    add_common(p_verify)

    p_validate = sub.add_parser("validate")
    p_validate.add_argument(
        "--refs-dir",
        default=str(DEFAULT_REFS_DIR),
        help="Reference JSON directory (default DEV/references)",
    )
    return parser


def main(argv=None):
    """CLI entry point.

    Args:
        argv: Optional argument list; defaults to ``sys.argv[1:]``.

    Returns:
        Process exit code (0 on success, 1 on error).
    """
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "compute":
            print(load_hash_module().compute_hash(args.file))
            return 0
        if args.command == "validate":
            return cmd_validate(args)
        hash_module = load_hash_module()
        config = load_bench_config()
        if args.command == "update":
            return cmd_update(args, config, hash_module)
        if args.command == "verify":
            return cmd_verify(args, config, hash_module)
        raise UpdateError(f"Unknown command: {args.command}")
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
