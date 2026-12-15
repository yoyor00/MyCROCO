.. _testcase_ts_hadv_test:

Horizontal tracer advection
===========================

Test case for CROCO horizontal tracer advection schemes.

Variations of the test case :

================= ================================================
TS_HADV_TEST      Body-forced (no velocity override)
TS_HADV_TEST_ROT  Example with spatially varying velocity
TS_HADV_TEST_DIAG Constant advection in the diagonal
TS_HADV_TEST_PER  Example with a space and time-varying velocity
================= ================================================

All the necessary files to run the test case are provided in the TEST_CASES/TS_HADV_TEST
directory (``cppdefs_TS_HADV_TEST.h``, ``param_TS_HADV_TEST.h``, ``croco_TS_HADV_TEST.nml``).

The ``cppdefs_TS_HADV_TEST.h`` contains only the necessary options to compile the model
for the TS_HADV_TEST test case.

CPP options:

::

  /*
  !                       Horizontal TRACER ADVECTION EXAMPLE
  !                       ========== ====== ========= =======
  !
  !  Velocity mode is selected at runtime via testcase_name in the nml:
  !    'TS_HADV_TEST'      : body-forced (no velocity override),  dt=7
  !    'TS_HADV_TEST_ROT'  : solid-body rotation (freeze u/v),    dt=4
  !    'TS_HADV_TEST_DIAG' : constant diagonal advection,         dt=4
  !    'TS_HADV_TEST_PER'  : cosine-modulated solid-body,         dt=4
  */
  # undef  OPENMP
  # undef  MPI
  # undef  UV_ADV
  # undef  UV_COR
  # define SOLVE3D
  # define M2FILTER_NONE
  # define ANA_VMIX
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define ANA_SSFLUX
  # define NO_FRCFILE
  # define SALINITY
  # define EW_PERIODIC
  # define NS_PERIODIC

  /* Choose specific advection scheme */
  # define TS_HADV_UP3
  # undef  TS_HADV_C4
  # undef  TS_HADV_UP5
  # undef  TS_HADV_WENO5
  # undef  TS_HADV_C6


  # define PGF_FLAT_BOTTOM

To compile and run the test case, create its configuration with
``create_config.bash -c TS_HADV_TEST`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/TS_HADV_TEST`` directory
are copied into it, with ``cppdefs_TS_HADV_TEST.h``, ``param_TS_HADV_TEST.h`` and
``croco_TS_HADV_TEST.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n TS_HADV_TEST -c TS_HADV_TEST
    cd ~/CONFIGS/TS_HADV_TEST
    ./jobcomp
    ./croco croco.nml

.. raw:: latex

    \clearpage
