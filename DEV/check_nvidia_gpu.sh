#!/bin/sh
# Check that the current container/runner really exposes an NVIDIA GPU.
#
# 'nvidia-smi' is injected by the NVIDIA container toolkit together with the
# devices, so it is the probe for "this container has a GPU": the binary has
# to exist, it has to run, and it has to list at least one device.  A job
# that silently runs on the host instead would make the OpenACC comparisons
# meaningless, so we abort early rather than later.
#
# This is the build-time counterpart of CROCO_REQUIRE_GPU=1, which CROCO
# itself checks at run time (OCEAN/MPI_Setup.F) and which also aborts when
# no accelerator is visible.
#
# Usage: DEV/check_nvidia_gpu.sh [MIN_GPU]
#   MIN_GPU  minimum number of devices expected (default: 1)
#
# Exit status: 0 if enough devices are visible, 1 otherwise.
set -e

min_gpu="${1:-1}"

command -v nvidia-smi >/dev/null 2>&1 || {
    echo "ERROR: 'nvidia-smi' not found: this container has no NVIDIA devices."
    echo "ERROR: the 'nvidia-gpu' tag must select a runner which passes them through."
    exit 1
}

devices=$(nvidia-smi -L) || {
    echo "ERROR: 'nvidia-smi -L' failed: this container has no NVIDIA devices."
    echo "ERROR: the 'nvidia-gpu' tag must select a runner which passes them through."
    exit 1
}

echo "GPUs visible in this container:"
echo "$devices"

count=$(printf '%s\n' "$devices" | grep -c '^GPU ') || true
[ "$count" -ge "$min_gpu" ] || {
    echo "ERROR: 'nvidia-smi' lists $count GPU(s), at least $min_gpu expected."
    exit 1
}
