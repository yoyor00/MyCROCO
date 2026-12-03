import json
from pathlib import Path
import subprocess
import sys

import pytest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "assert_mpi_gpu_coverage.py"


def report_entry(case, variant, steps):
    return {
        "case": case,
        "variant": variant,
        "status": {step: {"status": status} for step, status in steps.items()},
    }


def run_check(tmp_path, report):
    (tmp_path / "status_report.json").write_text(json.dumps(report))
    return subprocess.run(
        [sys.executable, str(SCRIPT), str(tmp_path), "SOLITON", "2"],
        capture_output=True, text=True, check=False,
    )


def write_gpu_build_log(tmp_path, content="mpif90 -c -O2 -acc=gpu step2d.f\n"):
    directory = tmp_path / "SOLITON" / "mpi-nvfortran-gpu-2"
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "jobcomp.log").write_text(content)


def valid_report():
    cpu = "mpi-nvfortran-2"
    gpu = "mpi-nvfortran-gpu-2"
    return {
        f"SOLITON-{cpu}": report_entry("SOLITON", cpu, {"build": True, "run": True}),
        f"SOLITON-{gpu}": report_entry(
            "SOLITON", gpu, {"build": True, "run": True, "check": True}
        ),
    }


def test_valid_report(tmp_path):
    write_gpu_build_log(tmp_path)
    result = run_check(tmp_path, valid_report())
    assert result.returncode == 0, result.stderr


def test_missing_status_report(tmp_path):
    result = subprocess.run(
        [sys.executable, str(SCRIPT), str(tmp_path), "SOLITON", "2"],
        capture_output=True, text=True, check=False,
    )
    assert result.returncode != 0
    assert "cannot read" in result.stderr


@pytest.mark.parametrize(
    ("problem", "expected"),
    [
        ("missing_case", "missing expected case/variant SOLITON-mpi-nvfortran-gpu-2"),
        ("missing_check", "SOLITON-mpi-nvfortran-gpu-2 check: expected True, got None"),
        ("failed_check", "SOLITON-mpi-nvfortran-gpu-2 check: expected True, got False"),
        ("skipped_check", "SOLITON-mpi-nvfortran-gpu-2 check: expected True, got None"),
        ("missing_gpu_log", "cannot read GPU build log"),
        ("no_gpu_flag", "no GPU compiler command with -acc=gpu"),
        ("gpu_flag_without_compile", "no GPU compiler command with -acc=gpu"),
    ],
)
def test_incomplete_or_failing_report_is_not_coverage(tmp_path, problem, expected):
    report = valid_report()
    if problem == "gpu_flag_without_compile":
        write_gpu_build_log(tmp_path, "mpif90 -O2 -acc=gpu step2d.f -o croco\n")
    elif problem == "no_gpu_flag":
        write_gpu_build_log(tmp_path, "mpif90 -c -O2 step2d.f\n")
    elif problem != "missing_gpu_log":
        write_gpu_build_log(tmp_path)
    gpu = report["SOLITON-mpi-nvfortran-gpu-2"]
    if problem == "missing_case":
        del report["SOLITON-mpi-nvfortran-gpu-2"]
    elif problem == "missing_check":
        del gpu["status"]["check"]
    elif problem == "failed_check":
        gpu["status"]["check"]["status"] = False
    elif problem == "skipped_check":
        gpu["status"]["check"]["status"] = None
    result = run_check(tmp_path, report)
    assert result.returncode != 0
    assert "ERROR:" in result.stderr
    assert expected in result.stderr
