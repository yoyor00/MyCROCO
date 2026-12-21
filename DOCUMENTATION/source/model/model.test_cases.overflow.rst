.. _testcase_overflow:

Gravitational/Overflow
======================

All the necessary files to run the test case are provided in the TEST_CASES/OVERFLOW directory (``cppdefs_OVERFLOW.h``, ``param_OVERFLOW.h``, ``croco_OVERFLOW.nml``).

The ``cppdefs_OVERFLOW.h`` contains only the necessary options to compile the model
for the OVERFLOW test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define UV_ADV
  # define UV_COR
  # define UV_VIS2
  # define TS_DIF2
  # define TS_MIX_GEO
  # define SOLVE3D
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_BTFLUX
  # define NO_FRCFILE




To compile and run the test case, create its configuration with
``create_config.bash -c OVERFLOW`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/OVERFLOW`` directory
are copied into it, with ``cppdefs_OVERFLOW.h``, ``param_OVERFLOW.h`` and
``croco_OVERFLOW.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n OVERFLOW -c OVERFLOW
    cd ~/CONFIGS/OVERFLOW
    ./jobcomp
    ./croco croco.nml


**Results :**
 
.. figure:: figures/test_cases/test_cases_overflow.png
            :scale: 50 %

            OVERFLOW results : initial state (up) and density evolution (down)

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_overflow_opt.png
   :scale: 50 %

.. raw:: latex

    \clearpage
