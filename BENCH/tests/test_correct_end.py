import subprocess
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "correct_end.sh"


def run_wrapper(*command):
    return subprocess.run(
        ["bash", str(SCRIPT), *command],
        capture_output=True,
        text=True,
        check=False,
    )


def test_success_passes_output_through():
    result = run_wrapper("sh", "-c", "echo 'MAIN: DONE'")
    assert result.returncode == 0
    assert "MAIN: DONE" in result.stdout


def test_nonzero_exit_is_reported_even_with_end_marker():
    result = run_wrapper("sh", "-c", "echo 'MAIN: DONE'; exit 3")
    assert result.returncode == 3
    assert "failed with status 3" in result.stderr


def test_missing_end_marker_fails():
    result = run_wrapper("sh", "-c", "echo starting")
    assert result.returncode == 1
    assert "didn't reach the end" in result.stderr


def test_command_status_wins_over_synthetic_missing_marker_status():
    result = run_wrapper("sh", "-c", "exit 7")
    assert result.returncode == 7
    assert "failed with status 7" in result.stderr


def test_end_marker_on_stderr_is_accepted():
    result = run_wrapper("sh", "-c", "echo 'MAIN: DONE' >&2")
    assert result.returncode == 0


def test_no_arguments_is_a_usage_error():
    result = run_wrapper()
    assert result.returncode == 2
    assert "usage:" in result.stderr
    assert "unbound variable" not in result.stderr
