.. _testcase_kilpatrick:

Kilpatrick
==========

The purpose of this ktest is to simulate the response of the Atmospheric 
Boundary Layer 1d (ABL1d) model to a 2-dimensional (x-z) SST front. 
This ktest is based on :cite:t:`kilpatrick_boundary_2014` case study 
(see also :cite:t:`spall_midlatitude_2007,ayet_analytical_2019,lemarie_simplified_2021`).

Description of the ABL1d model can be found in :cite:t:`lemarie_simplified_2021`. 
Same version of the ABL1d model described in this paper has been implemented in CROCO.

All the necessary files to run the test case are provided in the `TEST_CASES/KILPATRICK` directory (``cppdefs_KILPATRICK.h``, ``param_KILPATRICK.h``, ``croco_KILPATRICK.nml``).


**Settings :**


The ``cppdefs_KILPATRICK.h`` contains only the necessary options to compile the model
for the Kilpatrick test case.

CPP options (:file:`cppdefs_KILPATRICK.h`) :

.. code-block:: fortran

  # define ABL_NO_OCEAN_FEEDBACK
  # define CONST_TRACERS
  # define MPI
  # define AVERAGES
  # define NONLIN_EOS
  # define SOLVE3D
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_BTFLUX
  # define NO_FRCFILE
  # define ABL1D
  # ifdef  ABL1D
  #  define BULK_FLUX
  #  undef  BULK_ECUMEV0
  #  undef  BULK_ECUMEV6
  #  define BULK_GUSTINESS
  #  define ANA_ABL_LSDATA
  #  define ANA_ABL_VGRID
  #  define STRESS_AT_RHO_POINTS
  #  undef  ABL_NUDGING
  #  undef  ABL_NUDGING_DYN
  #  undef  ABL_NUDGING_TRA
  #  undef  ABL_DYN_RESTORE_EQ
  #  undef  SFLUX_CFB
  # else
  #  undef BULK_FLUX
  # endif


.. raw:: latex

    \clearpage


.. warning::
 
   It's mandatory to use BULK_FLUX when ABL1D is activated. 
   The file :file:`cppdefs_dev.h` has been modified accordingly :

   .. code-block:: fortran

       ======================================================================
          ABL1D option
       ======================================================================
       ! 
       ! Using BULK_FLUX is mandatory whenever ABL1D is activated.
       !
       */
       #ifdef ABL1D
       # define BULK_FLUX
       #endif

To compile and run the test case, create its configuration with
``create_config.bash -c KILPATRICK`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/KILPATRICK`` directory
are copied into it, with ``cppdefs_KILPATRICK.h``, ``param_KILPATRICK.h`` and
``croco_KILPATRICK.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n KILPATRICK -c KILPATRICK
    cd ~/CONFIGS/KILPATRICK
    ./jobcomp
    ./croco croco.nml

**Results :**

.. figure:: figures/test_cases/test_cases_kilpatrick_ctow.png
            :align: center

            Cold-to-warm case of Kilpatrick - sensitivity to bulk parametrizations

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_kilpatrick_ctow_opt.png
   :align: center

.. raw:: latex

    \clearpage
