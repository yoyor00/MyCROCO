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


def allows_failure(job):
    return job.get("allow_failure", False) is True


def test_validated_gpu_jobs_are_blocking():
    jobs = load_jobs()

    assert allows_failure(jobs["nvfortran_openacc_gpu_unvalidated"])
    assert not allows_failure(jobs["nvfortran_openacc_gpu"])
    assert not allows_failure(jobs["nvfortran_mpi_gpu"])


def test_tolerance_requires_explicit_non_strict_compare():
    for name, job in load_jobs().items():
        script = script_text(job)
        if "--compare-atol" in script:
            assert "--no-strict-compare" in script, name


@pytest.mark.parametrize(
    "name",
    ["nvfortran_openacc_gpu", "nvfortran_openacc_gpu_unvalidated", "nvfortran_mpi_gpu"],
)
def test_cpu_gpu_jobs_explicitly_request_tolerance(name):
    script = script_text(load_jobs()[name])
    assert "--compare-atol 1e-7" in script
    assert "--no-strict-compare" in script
