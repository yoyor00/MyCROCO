.. _testcase_upwelling:

Upwelling
=========

All the necessary files to run the test case are provided in the TEST_CASES/UPWELLING
directory (``cppdefs_UPWELLING.h``, ``param_UPWELLING.h``, ``croco_UPWELLING.nml``).

The ``cppdefs_UPWELLING.h`` contains only the necessary options to compile the model
for the UPWELLING test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define SOLVE3D
  # define UV_COR
  # define UV_ADV
  # define ANA_GRID
  # define ANA_INITIAL
  # define AVERAGES
  # define SALINITY
  # define NONLIN_EOS
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define ANA_BSFLUX
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define LMD_MIXING
  # define LMD_SKPP
  # define LMD_BKPP
  # define LMD_RIMIX
  # define LMD_CONVEC
  # define EW_PERIODIC
  # define NO_FRCFILE



To compile and run the test case, create its configuration with
``create_config.bash -c UPWELLING`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/UPWELLING`` directory
are copied into it, with ``cppdefs_UPWELLING.h``, ``param_UPWELLING.h`` and
``croco_UPWELLING.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n UPWELLING -c UPWELLING
    cd ~/CONFIGS/UPWELLING
    ./jobcomp
    ./croco croco.nml

**Settings :**

**Results :**    

.. figure:: figures/test_cases/test_cases_upwelling.png
            :scale: 50 %

            UPWELLING results : temperature

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_upwelling_opt.png
   :scale: 50 %

.. raw:: latex

    \clearpage
