#!/bin/bash

# A successful run must both exit successfully and reach CROCO's end marker.
# In particular, MPI can abort after printing the marker.
#
# The old version deliberately ignored the exit status and only looked for
# 'MAIN: DONE', because nvfortran returned ieee_inexact even on success.  The
# status is authoritative now: if an nvfortran job starts failing here, fix
# the build (e.g. -Kieee, or remove -Ktrap=inexact), not this wrapper.
set -u

if [ "$#" -eq 0 ]; then
    echo "usage: $0 <command> [args...]" >&2
    exit 2
fi

logfile=$(mktemp) || exit 1
trap 'rm -f "$logfile"' EXIT

"$@" 2>&1 | tee "$logfile"
statuses=("${PIPESTATUS[@]}")
command_status=${statuses[0]}
tee_status=${statuses[1]}

if ! grep -q 'MAIN: DONE' "$logfile"; then
    echo "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!" >&2
    echo "CROCO didn't reach the end of execution!" >&2
    echo "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!" >&2
    tail -n 16 "$logfile" >&2
    echo "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!" >&2
    # Keep the actual command's failure when available.
    if (( command_status == 0 )); then
        command_status=1
    fi
fi

if (( command_status != 0 )); then
    echo "CROCO command failed with status $command_status" >&2
    exit "$command_status"
fi
if (( tee_status != 0 )); then
    echo "Failed to capture CROCO output (tee status $tee_status)" >&2
    exit "$tee_status"
fi
exit 0
