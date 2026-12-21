.. _testcase_thacker:

Thacker
=======

This test case was introduced by :cite:t:`thacker_exact_1981` for the nonlinear shallow-water equations. 

All the necessary files to run the test case are provided in the TEST_CASES/THACKER
directory (``cppdefs_THACKER.h``, ``param_THACKER.h``, ``croco_THACKER.nml``).

Variations of the test case :

================= ================================================
THACKER           Rotating, axisymmetric parabolic basin (default)
THACKER_2DV       Non-rotating, 2D (x-z) parabolic basin
================= ================================================

The ``cppdefs_THACKER.h`` contains only the necessary options to compile the model
for the THACKER test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI

  # define SOLVE3D
  # define UV_COR
  # define UV_ADV
  # undef  UV_VIS2
  # define WET_DRY
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define NO_FRCFILE
  # define PGF_FLAT_BOTTOM


To compile and run the test case, create its configuration with
``create_config.bash -c THACKER`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/THACKER`` directory
are copied into it, with ``cppdefs_THACKER.h``, ``param_THACKER.h`` and
``croco_THACKER.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n THACKER -c THACKER
    cd ~/CONFIGS/THACKER
    ./jobcomp
    ./croco croco.nml


**Results :**    

.. figure:: figures/test_cases/test_cases_thacker_zcomp.png
            :scale: 50 %

            THACKER results : elevation

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_thacker_zcomp_opt.png
   :scale: 50 %


.. raw:: latex

    \clearpage
