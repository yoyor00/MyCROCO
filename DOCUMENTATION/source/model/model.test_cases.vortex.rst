.. _testcase_vortex:

Baroclinic Vortex
=================

Free evolution of a baroclinic vortex (South West drift) that retains part of 
its initial axisymmetric shape as advective effects compensate for weak-amplitude 
Rossby-wave dispersion in its wake. 1-way and 2-way nesting were tested with this 
configuration :cite:p:`mcwilliams_evolution_1979,penven_evaluation_2006,debreu_two-way_2012`.

All the necessary files to run the test case are provided in the 
``TEST_CASES/VORTEX`` directory (``cppdefs_VORTEX.h``, ``param_VORTEX.h``, ``croco_VORTEX.nml``).

.. note:: 
  
  You can use the make_vortex.m matlab script to create netcdf forcing and initial 
  conditions. The resulting files are in ``TEST_CASES/VORTEX``.

The ``cppdefs_VORTEX.h`` contains only the necessary options to compile the model
for the VORTEX test case.

CPP options:

::

  # undef  OPENMP
  # undef  MPI
  # undef  AGRIF
  # undef  AGRIF_2WAY
  # undef  NBQ
  # define SOLVE3D
  # define UV_COR
  # define UV_ADV
  # define ANA_STFLUX
  # define ANA_SMFLUX
  # define ANA_BSFLUX
  # define ANA_BTFLUX
  # define ANA_VMIX
  # define OBC_EAST
  # define OBC_WEST
  # define OBC_NORTH
  # define OBC_SOUTH
  # define SPONGE
  # define ZCLIMATOLOGY
  # define M2CLIMATOLOGY
  # define M3CLIMATOLOGY
  # define TCLIMATOLOGY
  # define ZNUDGING
  # define M2NUDGING
  # define M3NUDGING
  # define TNUDGING
  # define NO_FRCFILE
  # define PGF_FLAT_BOTTOM

To compile and run the test case, create its configuration with
``create_config.bash -c VORTEX`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/VORTEX`` directory
are copied into it, with ``cppdefs_VORTEX.h``, ``param_VORTEX.h`` and
``croco_VORTEX.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n VORTEX -c VORTEX
    cd ~/CONFIGS/VORTEX
    ./jobcomp
    ./croco croco.nml

The ``croco_VORTEX.nml`` file indicates the location of forcing and initial
conditions files. The user can change the location of these files in the
namelist. The forcing and initial conditions files are provided in the
TEST_CASES/VORTEX directory.

::
    
  &croco_initial
    nrrec = 0
    ininame = "vortex_ini.nc"
  /

  &croco_grid
    grdname = "vortex_grd.nc"
  /

  &croco_climatology
    clmname = "vortex_clm.nc"
  /


**Results :**    

.. figure:: figures/test_cases/test_cases_vortex.png

            VORTEX results : 
            parent (grey lines) and child (black line) surface elevation (left) 
            difference between parent and child grid (cm) (right)

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_vortex_opt.png

.. raw:: latex

    \clearpage
