.. _model_ci:

******************************************************
CI on GitLab (For developpers with gitlab access only)
******************************************************

The continuous integration runs on GitLab
(https://gitlab.inria.fr/croco-ocean/croco) and is entirely described by the
top-level ``.gitlab-ci.yml``.  This section explains which jobs run when, how
to select compilers, where the images and the test datasets come from, and how
to reproduce a job locally.

.. note::

   Everything below is driven by ``.gitlab-ci.yml``; that file stays the
   reference if the two ever disagree.

Stages and jobs
===============

The pipeline has four stages: ``test``, ``bench``, ``report`` and ``docs``.

``test``
   Fast gates that do not compile CROCO: ``make_depend``
   (``DEV/python/tests`` regressions), ``bench_tests`` (``BENCH/tests``
   pytest suite) and
   ``check_compiler_selection`` (fails fast on a typo in
   ``CROCO_CI_COMPILERS``).

``bench``
   One job family per compiler, each a ``parallel: matrix`` over cases and
   variants of the :doc:`benchmark script <model.bench>`:

   * ``gfortran`` / ``gfortran_parallel_io`` — GNU compiler
   * ``ifx`` / ``ifx_parallel_io`` — Intel compiler
   * ``nvfortran_openacc_gpu*`` — NVIDIA compiler with OpenACC, comparing
     CPU and GPU runs

   The ``*_parallel_io`` families run the cases that use XIOS and/or
   external datasets; the others run the purely analytical cases.  A few
   families are duplicated as ``*_schedule`` jobs that only run on scheduled
   pipelines, and the nvfortran jobs whose GPU checks are not yet stable are
   named ``*_allow_failure`` so they stay visible without turning the
   pipeline red.

``report``
   ``bench_report`` (HTML bench summary).  Runtime tracking across pipelines
   is ``track_perf``, which runs in the ``bench`` stage.

``docs``
   ``doc_makehtml``, ``doc_makepdf`` and ``pages``, which build and publish
   this documentation.

Selecting the compilers
=======================

``CROCO_CI_COMPILERS`` (a CI/CD variable, set when running a pipeline
manually or through the API) selects the compiler families:

.. list-table::
   :header-rows: 1

   * - Value
     - Jobs created
   * - unset
     - ``gfortran`` on push and merge request pipelines; every family on
       scheduled pipelines
   * - ``all``
     - every family
   * - a comma separated list
     - exactly the listed families, out of ``gfortran``, ``ifx`` and
       ``nvfortran_openacc_gpu``

For example, to run only the Intel jobs:

.. code-block:: bash

    CROCO_CI_COMPILERS=ifx

The ``*_schedule`` jobs keep running on scheduled pipelines only, whatever
the value; ``all`` (or a list) enables the regular jobs of a family without
pulling in its ``*_schedule`` jobs.

The ``workflow:`` rules avoid creating both a branch pipeline and a merge
request pipeline for the same push: pipelines are created for schedules,
merge requests, manual/API runs and the default branch, nothing else.

Images
======

All images live in the project registry and their prefix is
``CROCO_CI_IMAGE_PREFIX``, which defaults to
``registry.gitlab.inria.fr/croco-ocean/croco_docker``:

.. list-table::
   :header-rows: 1

   * - Image
     - Used by
   * - ``debian_gfortran:dev``
     - ``test`` stage, ``gfortran``, ``bench_report``
   * - ``ubuntu_gfortran_parallel_io:dev``
     - ``gfortran_parallel_io``, ``track_perf``
   * - ``ubuntu_intel_parallel_io:dev``
     - ``ifx``, ``ifx_parallel_io``
   * - ``ubuntu_nvfortran_parallel_io:dev``
     - every ``nvfortran*`` job
   * - ``sphinx_pdf:2.0.0``
     - ``doc_makehtml``, ``doc_makepdf``, ``pages``

Set ``CROCO_CI_IMAGE_PREFIX`` to another registry (for instance
``$CI_REGISTRY_IMAGE``) to run every job on a private mirror of the images,
which is handy in a fork: the mirror then has to provide the same image
names, ``sphinx_pdf`` included.

Test datasets
=============

The compiler images do **not** contain the datasets needed by the realistic
cases.  Jobs that need them fetch the ``croco-ci-data`` image from the same
registry through ``DEV/fetch_ci_data.sh``, extract it into ``.ci_data/`` and
export ``DATAROOTPATH``:

* the image tag is ``CI_DATA_TAG`` (currently ``ci-2026-12``);
* the extraction is cached across pipelines with the same key, so only the
  first job of a pipeline pays for the download;
* the script checks the selected cases first and skips the download
  altogether when none of them declares ``croco_files_path``.

Reproducing a job locally
=========================

The jobs only rely on the image and on the repository, so a failing job can
be reproduced in a container:

.. code-block:: bash

    docker run --rm -it -v $PWD:/src -w /src \
        registry.gitlab.inria.fr/croco-ocean/croco_docker/ubuntu_intel_parallel_io:dev bash

    cd BENCH
    ./bench-croco.py --case @realist_base --variants sequential-ifx,mpi-ifx-4 \
        --title repro --debug --compare-to sequential-ifx \
        --rebuild --host host_ci --data-root-path /src/.ci_data/data --report

``--host host_ci`` (see ``BENCH/config.d/hosts/host_ci.jsonc``) is the host
configuration the CI jobs use.  ``DEV/fetch_ci_data.sh`` needs the
``CI_*`` registry variables to download the datasets; on a workstation it is
usually simpler to point ``--data-root-path`` at a local copy of the data.

GPU jobs
========

The ``nvfortran*`` jobs require a runner whose containers get the NVIDIA
devices (tag ``nvidia-gpu``).  Before building, ``DEV/check_nvidia_gpu.sh``
verifies that ``nvidia-smi`` exists, runs, and lists at least one device, so a
container without a GPU fails immediately instead of silently running on the
host.  At run time ``CROCO_REQUIRE_GPU=1`` makes CROCO itself abort when no
accelerator is visible.
