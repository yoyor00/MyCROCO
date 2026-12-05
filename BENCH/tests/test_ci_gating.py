from pathlib import Path

import pytest
import yaml


CI_FILE = Path(__file__).resolve().parents[2] / ".gitlab-ci.yml"


def load_jobs():
    if not CI_FILE.exists():
        pytest.skip(f"{CI_FILE} is not present")
    data = yaml.safe_load(CI_FILE.read_text())
    return {
        name: job
        for name, job in data.items()
        if isinstance(job, dict) and "script" in job
    }


def script_text(job):
    script = job["script"]
    if isinstance(script, list):
        return "\n".join(str(line) for line in script)
    return str(script)


def test_no_tolerance_options_remain():
    """BENCH comparisons are exact; the tolerance flags must stay removed."""
    for name, job in load_jobs().items():
        script = script_text(job)
        assert "--compare-atol" not in script, name
        assert "--no-strict-compare" not in script, name


def test_bit_identical_gpu_gate_is_blocking():
    job = load_jobs()["nvfortran_openacc_gpu_bitidentical"]
    assert job.get("allow_failure", False) is not True
    script = script_text(job)
    assert "sequential-nvfortran-bitident,openacc-native-gpu-bitident" in script
    assert "--compare-to sequential-nvfortran-bitident" in script
