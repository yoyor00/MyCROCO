.. _testcase_acoustic:

Acoustic wave
=============

All the necessary files to run the test case are provided in the TEST_CASES/ACOUSTIC directory 
(``cppdefs_ACOUSTIC.h``, ``param_ACOUSTIC.h``, ``croco_ACOUSTIC.nml``).

The ``cppdefs_ACOUSTIC.h`` contains only the necessary options to compile the model for the
ACOUSTIC test case.

CPP options:

::

  # define ACOUSTIC_FORCING
  # undef  MPI
  # define NBQ
  # ifdef NBQ
  #  undef  NBQ_PRECISE
  # endif
  # undef  UV_VIS2
  # define SOLVE3D
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SRFLUX
  # define ANA_BTFLUX
  # define NO_FRCFILE
  # define PGF_FLAT_BOTTOM

To compile and run the test case, create its configuration with
``create_config.bash -c ACOUSTIC`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/ACOUSTIC`` directory
are copied into it, with ``cppdefs_ACOUSTIC.h``, ``param_ACOUSTIC.h`` and
``croco_ACOUSTIC.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n ACOUSTIC -c ACOUSTIC
    cd ~/CONFIGS/ACOUSTIC
    ./jobcomp
    ./croco croco.nml

.. raw:: latex

    \clearpage
