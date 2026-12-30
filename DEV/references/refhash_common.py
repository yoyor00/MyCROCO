"""Shared validation and lookup helpers for reference hash JSON files."""

import argparse
import json
import os
import re
import sys

DIGEST_RE = re.compile(r"^[0-9a-f]{64}$")
CONTEXT_RE = re.compile(
    r"^(?P<compiler>[a-z0-9_]+)/debug/bit_identical_math=(?P<bit>true|false)$"
)


def _validate_digest_map(path: str, context: str, section: str, values) -> None:
    """Validate a filename-to-digest mapping in a reference hash file.

    Args:
        path: Reference JSON path used in error messages.
        context: Context key the mapping belongs to.
        section: Section name (``files`` or ``restart_files``).
        values: Mapping of filename to 64-hex digest to validate.

    Raises:
        Exception: If the mapping, filename or digest is invalid.
    """
    if not isinstance(values, dict):
        raise Exception(
            f"Invalid reference hash file '{path}': context '{context}' "
            f"'{section}' must be an object"
        )
    for filename, digest in values.items():
        if not isinstance(filename, str) or not filename:
            raise Exception(
                f"Invalid reference hash file '{path}': bad filename in "
                f"context '{context}' '{section}'"
            )
        if not isinstance(digest, str) or not DIGEST_RE.fullmatch(digest):
            raise Exception(
                f"Invalid reference hash file '{path}': bad digest for "
                f"'{filename}' in context '{context}' '{section}'"
            )


def validate_context(path: str, context: str, entry) -> None:
    """Validate one context entry in a reference hash file.

    Args:
        path: Reference JSON path used in error messages.
        context: Context key string to validate.
        entry: Parsed context value to validate.

    Raises:
        Exception: If the key is malformed or its content is invalid.
    """
    if not CONTEXT_RE.fullmatch(context):
        raise Exception(
            f"Invalid reference hash file '{path}': malformed context key '{context}'"
        )
    if not isinstance(entry, dict):
        raise Exception(
            f"Invalid reference hash file '{path}': context '{context}' must be an object"
        )
    allowed = {"files", "restart_files"}
    extra = set(entry) - allowed
    if extra:
        raise Exception(
            f"Invalid reference hash file '{path}': context '{context}' "
            f"has unexpected keys: {', '.join(sorted(extra))}"
        )
    _validate_digest_map(path, context, "files", entry.get("files"))
    if "restart_files" in entry:
        _validate_digest_map(
            path, context, "restart_files", entry.get("restart_files")
        )


def validate_case_data(path: str, data) -> dict:
    """Validate the top-level structure of a reference hash file.

    Args:
        path: Reference JSON path used in error messages.
        data: Parsed JSON data to validate.

    Returns:
        The validated ``data`` mapping.

    Raises:
        Exception: If the structure or any context entry is invalid.
    """
    if not isinstance(data, dict):
        raise Exception(f"Invalid reference hash file '{path}': expected a JSON object")
    if set(data) != {"contexts"}:
        raise Exception(
            f"Invalid reference hash file '{path}': expected only 'contexts'"
        )
    if not isinstance(data.get("contexts"), dict):
        raise Exception(f"Invalid reference hash file '{path}': missing 'contexts' object")
    for context, entry in data["contexts"].items():
        validate_context(path, context, entry)
    return data


def load_case_file(path: str) -> dict:
    """Load and validate a reference hash JSON file.

    Args:
        path: Path to the JSON file.

    Returns:
        Parsed and validated data mapping.

    Raises:
        Exception: If the file is missing, unreadable or invalid.
    """
    if not os.path.isfile(path):
        raise Exception(f"Reference hash file not found: {path}")
    try:
        with open(path, "r", encoding="utf-8") as fp:
            data = json.load(fp)
    except Exception as exc:
        raise Exception(f"Failed to parse reference hash file '{path}': {exc}") from exc
    return validate_case_data(path, data)


def main(argv=None):
    """CLI entry point to validate a reference hash JSON file.

    Args:
        argv: Optional argument list; defaults to ``sys.argv[1:]``.

    Returns:
        Process exit code (0 on success, 1 on error).
    """
    parser = argparse.ArgumentParser(prog="refhash_common.py")
    sub = parser.add_subparsers(dest="command", required=True)
    p_validate = sub.add_parser("validate")
    p_validate.add_argument("file")
    args = parser.parse_args(argv)
    try:
        data = load_case_file(args.file)
        print(json.dumps(data, sort_keys=True))
        return 0
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
