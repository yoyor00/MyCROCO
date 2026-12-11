#!/bin/sh
# Fetch the CROCO CI datasets (Option C) from the croco-ci-data image.
#
# The compiler images no longer bake /data: the datasets are shipped as an
# OCI image in the project registry and downloaded here, at job time.
#
# Usage: DEV/fetch_ci_data.sh [CASES]
#   CASES defaults to $CI_DATA_CASES, then $CASES.  When none of the cases
#   declares croco_files_path the download is skipped (the realist cases are
#   the only ones that use external data).
#
# Output (stdout): a single "export DATAROOTPATH=..." line, meant to be
# evaluated by the caller.  Diagnostics go to stderr.
#
# Environment:
#   CI_REGISTRY_IMAGE, CI_REGISTRY, CI_SERVER_URL, CI_REGISTRY_USER,
#   CI_REGISTRY_PASSWORD   provided by GitLab CI
#   CROCO_CI_IMAGE_PREFIX  registry holding croco-ci-data
#                          (default: registry.gitlab.inria.fr/croco-ocean/croco_docker)
#   CI_DATA_TAG            data image tag        (default: ci-2024-12)
#   CROCO_DATA_DIR         extraction directory  (default: $CI_PROJECT_DIR/.ci_data)
set -e

CASES="${1:-${CI_DATA_CASES:-${CASES:-}}}"
: "${CI_DATA_TAG:=ci-2024-12}"
: "${CROCO_CI_IMAGE_PREFIX:=registry.gitlab.inria.fr/croco-ocean/croco_docker}"
: "${CROCO_DATA_DIR:=$CI_PROJECT_DIR/.ci_data}"
DATA_ROOT="$CROCO_DATA_DIR/data"

# ---------------------------------------------------------------------------
# Does this job need external data at all?
# Exit 0 from the checker = at least one case has croco_files_path.
# ---------------------------------------------------------------------------
needs_data=1
if [ -n "$CASES" ]; then
    if ( cd "$CI_PROJECT_DIR/BENCH" && python3 - "$CASES" <<'PY'
import contextlib
import io
import sys

from libs.config import Config

cases = sys.argv[1]
sys.argv = [
    "bench-croco.py", "--host", "host_ci", "-a", "-N",
    "--case", cases, "--variants", "sequential",
]
with contextlib.redirect_stdout(io.StringIO()):
    config = Config()
    config.parse()
    config.load_config()
sys.exit(
    0
    if any("croco_files_path" in config.config["cases"][name]
           for name in config.case_names)
    else 1
)
PY
    ); then
        needs_data=1
    else
        rc=$?
        if [ "$rc" -eq 1 ]; then
            needs_data=0
        else
            echo "ci-data: need-check failed (exit $rc) for '$CASES'" >&2
            exit 1
        fi
    fi
fi

# ---------------------------------------------------------------------------
# Fetch (or reuse the cached extraction of) the data image layer.
# ---------------------------------------------------------------------------
if [ "$needs_data" -eq 1 ]; then
    mkdir -p "$CROCO_DATA_DIR"
    if [ -f "$CROCO_DATA_DIR/.complete" ]; then
        echo "ci-data: cache hit ($CROCO_DATA_DIR)" >&2
    else
        repo="$CROCO_CI_IMAGE_PREFIX/croco-ci-data"
        echo "ci-data: cache miss, fetching $repo:$CI_DATA_TAG" >&2

        token=$(curl -fsSL -u "$CI_REGISTRY_USER:$CI_REGISTRY_PASSWORD" \
            "$CI_SERVER_URL/jwt/auth?service=container_registry&scope=repository:${repo#*/}:pull" \
            | python3 -c 'import json,sys;print(json.load(sys.stdin)["token"])')

        layers=$(curl -fsSL -H "Authorization: Bearer $token" \
                -H "Accept: application/vnd.docker.distribution.manifest.v2+json" \
                "https://$CI_REGISTRY/v2/${repo#*/}/manifests/$CI_DATA_TAG" \
            | python3 -c 'import json,sys;print(" ".join(l["digest"] for l in json.load(sys.stdin).get("layers", [])))')
        [ -n "$layers" ] || { echo "ci-data: no layers in $repo:$CI_DATA_TAG" >&2; exit 1; }

        for digest in $layers; do
            curl -fsSL -H "Authorization: Bearer $token" \
                "https://$CI_REGISTRY/v2/${repo#*/}/blobs/$digest" -o /tmp/ci_data_layer
            if gzip -t /tmp/ci_data_layer 2>/dev/null; then
                tar -xzf /tmp/ci_data_layer -C "$CROCO_DATA_DIR"
            else
                tar -xf /tmp/ci_data_layer -C "$CROCO_DATA_DIR"
            fi
            rm -f /tmp/ci_data_layer
        done
        touch "$CROCO_DATA_DIR/.complete"
    fi

    test -d "$DATA_ROOT/COASTAL_VILAINE_BCK"
    test -d "$DATA_ROOT/LR_CROCO_FILES_BCK"
else
    echo "ci-data: '$CASES' needs no external data, skipping fetch" >&2
fi

echo "export DATAROOTPATH=$DATA_ROOT"
