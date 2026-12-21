.. _testcase_equator:

Equator
=======

:cite:t:`boccaletti_thermal_2004`

All the necessary files to run the test case are provided in the ``TEST_CASES/EQUATOR``
directory (``cppdefs_EQUATOR.h``, ``param_EQUATOR.h``, ``croco_EQUATOR.nml``).

The ``cppdefs_EQUATOR.h`` contains only the necessary options to compile the model for 
the equator test case. 

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define UV_ADV
  # define UV_COR
  # define UV_VIS2
  # define SOLVE3D
  # define TS_DIF2
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SRFLUX
  # define ANA_SSFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define QCORRECTION
  # define ANA_SST
  # define LMD_MIXING
  # define LMD_RIMIX
  # define LMD_CONVEC
  # define NO_FRCFILE
  # define PGF_FLAT_BOTTOM


To compile and run the test case, create its configuration with
``create_config.bash -c EQUATOR`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/EQUATOR`` directory
are copied into it, with ``cppdefs_EQUATOR.h``, ``param_EQUATOR.h`` and
``croco_EQUATOR.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n EQUATOR -c EQUATOR
    cd ~/CONFIGS/EQUATOR
    ./jobcomp
    ./croco croco.nml


**Results :**

.. figure:: figures/test_cases/test_cases_equator_sections.png
            :scale: 50 %

            EQUATOR results : temperature , time evolution (up) vertical section (down)

.. figure:: figures/test_cases/test_cases_equator_speed.png
            :scale: 50 %

            EQUATOR results : speed (up) and sea surface elevation (down)

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_equator_speed_opt.png
   :scale: 50 %


.. raw:: latex

    \clearpage
