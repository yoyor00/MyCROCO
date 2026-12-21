.. _testcase_igw:

Internal Tide (COMODO)
======================

Internal Gravity Wave solution over continental slope and shelf (COMODO test), :cite:t:`pichon2007`.

All the necessary files to run the test case are provided in the TEST_CASES/IGW directory 
(``cppdefs_IGW.h``, ``param_IGW.h``, ``croco_IGW.nml``).


The ``cppdefs_IGW.h`` contains only the necessary options to compile the model for the IGW test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
   /* define NBQ for Boussinesq solver (IGW_NBQ in igw.jsonc) */
  # undef  NBQ
  # define TIDES
  # define TIDERAMP
  # define SSH_TIDES
  # define UV_TIDES
  # define SOLVE3D
  # define UV_ADV
  # define UV_COR
  # define UV_VIS2
  # undef  VADV_ADAPT_IMP
  # define SPHERICAL
  # define CURVGRID
  # define ANA_INITIAL
  # define ANA_VMIX
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SRFLUX
  # define ANA_SSFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define NS_PERIODIC
  # define OBC_EAST
  # define OBC_WEST
  # undef  SPONGE
  # define ANA_SSH
  # define ANA_M2CLIMA
  # define ANA_M3CLIMA
  # define ANA_TCLIMA
  # define ZCLIMATOLOGY
  # define M2CLIMATOLOGY
  # define M3CLIMATOLOGY
  # define TCLIMATOLOGY
  # define M2NUDGING
  # define M3NUDGING
  # define TNUDGING
  # undef  ONLINE_ANALYSIS



To compile and run the test case, create its configuration with
``create_config.bash -c IGW`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/IGW`` directory
are copied into it, with ``cppdefs_IGW.h``, ``param_IGW.h`` and
``croco_IGW.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n IGW -c IGW
    cd ~/CONFIGS/IGW
    ./jobcomp
    ./croco croco.nml



**Results :**    

.. figure:: figures/test_cases/test_cases_IGW.png
            :scale: 50 %

            IGW results : internal gravity waves generation

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_IGW_opt.png
   :scale: 50 %


.. raw:: latex

    \clearpage
