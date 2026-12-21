.. _testcase_seamount:

Seamount
==========
All the necessary files to run the test case are provided in the TEST_CASES/SEAMOUNT
directory (``cppdefs_SEAMOUNT.h``, ``param_SEAMOUNT.h``, ``croco_SEAMOUNT.nml``).

The ``cppdefs_SEAMOUNT.h`` contains only the necessary options to compile the model
for the SEAMOUNT test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define UV_ADV
  # define UV_COR
  # define SOLVE3D
  # define SALINITY
  # define NONLIN_EOS
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define NO_FRCFILE



To compile and run the test case, create its configuration with
``create_config.bash -c SEAMOUNT`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/SEAMOUNT`` directory
are copied into it, with ``cppdefs_SEAMOUNT.h``, ``param_SEAMOUNT.h`` and
``croco_SEAMOUNT.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n SEAMOUNT -c SEAMOUNT
    cd ~/CONFIGS/SEAMOUNT
    ./jobcomp
    ./croco croco.nml


**Results :**    

.. figure:: figures/test_cases/test_cases_seamount.png
            :scale: 50 %

            SEAMOUNT results : bottom speed

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_seamount_opt.png
   :scale: 50 %

.. raw:: latex

    \clearpage
