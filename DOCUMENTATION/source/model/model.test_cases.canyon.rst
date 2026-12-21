.. _testcase_canyon:

Canyon
======

All the necessary files to run the test case are provided in the ``TEST_CASES/CANYON``
directory (``cppdefs_CANYON.h``, ``param_CANYON.h``, ``croco_CANYON.nml``).

Variations of the test case :

================= =======================================================
CANYON            Idealized canyon over a uniform-density ocean (default)
CANYON_STRAT      Idealized canyon over a stratified ocean
================= =======================================================

The ``cppdefs_CANYON.h`` file contains the options required to compile CROCO for the canyon test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define UV_ADV
  # define UV_COR
  # define SOLVE3D
  # define EW_PERIODIC
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_BTFLUX
  # define NO_FRCFILE


To compile and run the test case, create its configuration with
``create_config.bash -c CANYON`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/CANYON`` directory
are copied into it, with ``cppdefs_CANYON.h``, ``param_CANYON.h`` and
``croco_CANYON.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n CANYON -c CANYON
    cd ~/CONFIGS/CANYON
    ./jobcomp
    ./croco croco.nml


**Results :**

.. figure:: figures/test_cases/test_cases_canyon.png
            :scale: 50 %

            CANYON results : density (up) and sea surface elevation (down)

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_canyon_opt.png
   :scale: 50 %

.. raw:: latex

    \clearpage
