.. _testcase_internal:

Internal Tide
=============

Internal Gravity Wave solution over a ridge :cite:p:`di_lorenzo_numerical_2006`.

All the necessary files to run the test case are provided in the TEST_CASES/INTERNAL directory (``cppdefs_INTERNAL.h``, ``param_INTERNAL.h``, ``croco_INTERNAL.nml``).

The ``cppdefs_INTERNAL.h`` contains only the necessary options to compile the model
for the INTERNAL test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # define SOLVE3D
  # define UV_COR
  # define UV_ADV
  # define BODYTIDE
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define ANA_VMIX
  # define EW_PERIODIC
  # define NS_PERIODIC
  # ifdef INTERNALSHELF
  #  undef   EW_PERIODIC
  #  define OBC_EAST
  #  define OBC_WEST
  #  define SPONGE
  #  define ANA_SSH
  #  define ANA_M2CLIMA
  #  define ANA_M3CLIMA
  #  define ANA_TCLIMA
  #  define ZCLIMATOLOGY
  #  define M2CLIMATOLOGY
  #  define M3CLIMATOLOGY
  #  define TCLIMATOLOGY
  #  define M2NUDGING
  #  define M3NUDGING
  #  define TNUDGING
  # endif
  # define NO_FRCFILE




To compile and run the test case, create its configuration with
``create_config.bash -c INTERNAL`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/INTERNAL`` directory
are copied into it, with ``cppdefs_INTERNAL.h``, ``param_INTERNAL.h`` and
``croco_INTERNAL.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n INTERNAL -c INTERNAL
    cd ~/CONFIGS/INTERNAL
    ./jobcomp
    ./croco croco.nml

**Results :**
 
.. figure:: figures/test_cases/test_cases_internal_rho.png
      :scale: 50 %

      INTERNAL results : generation of an internal wave

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_internal_rho_opt.png
   :scale: 50 %

.. raw:: latex

    \clearpage
