.. _testcase_basin:

Basin
=====

This is a rectangular, flat-bottomed basin with double-gyre wind forcing. 
It produces a western boundary current flowing into a central Gulf Stream 
which goes unstable and generates eddies if resolution is increased.

All the necessary files to run the test case are provided in the ``TEST_CASES/BASIN`` 
directory (``cppdefs_BASIN.h``, ``param_BASIN.h``, ``croco_BASIN.nml``).

The ``cppdefs_BASIN.h`` contains only the necessary options to compile the model for the basin test case. 

CPP options:

::

    # undef  OPENMP
    # undef  MPI
    # define UV_ADV
    # define UV_COR
    # define UV_VIS2
    # define SOLVE3D
    # define TS_DIF2
    # define BODYFORCE
    # define ANA_GRID
    # define ANA_INITIAL
    # define ANA_SMFLUX
    # define ANA_STFLUX
    # define ANA_BTFLUX
    # define NO_FRCFILE
    # undef  STOGEN
    # define PGF_FLAT_BOTTOM

To compile and run the test case, create its configuration with
``create_config.bash -c BASIN`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/BASIN`` directory
are copied into it, with ``cppdefs_BASIN.h``, ``param_BASIN.h`` and
``croco_BASIN.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n BASIN -c BASIN
    cd ~/CONFIGS/BASIN
    ./jobcomp
    ./croco croco.nml


**Results :**

.. figure:: figures/test_cases/test_cases_basin.png
            :scale: 50 %

            BASIN results : density (up) and sea surface elevation (down)

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_basin_opt.png
   :scale: 50 %

.. raw:: latex

    \clearpage
