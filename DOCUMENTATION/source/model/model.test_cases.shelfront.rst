.. _testcase_shelfront:

Shelf front
===========

All the necessary files to run the test case are provided in the TEST_CASES/SHELFRONT directory 
(``cppdefs_SHELFRONT.h``, ``param_SHELFRONT.h``, ``croco_SHELFRONT.nml``).


CPP options: 

::

  # undef  OPENMP
  # undef  MPI
  # define UV_ADV
  # define UV_COR
  # define SOLVE3D
  # define SALINITY
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define EW_PERIODIC
  # define NO_FRCFILE


To compile and run the test case, create its configuration with
``create_config.bash -c SHELFRONT`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/SHELFRONT`` directory
are copied into it, with ``cppdefs_SHELFRONT.h``, ``param_SHELFRONT.h`` and
``croco_SHELFRONT.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n SHELFRONT -c SHELFRONT
    cd ~/CONFIGS/SHELFRONT
    ./jobcomp
    ./croco croco.nml

**Results :**    

.. figure:: figures/test_cases/test_cases_shelfront.png
            :scale: 50 %

            SHELFRONT results : temperature profile

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_shelfront_opt.png
   :scale: 50 %

.. raw:: latex

    \clearpage
