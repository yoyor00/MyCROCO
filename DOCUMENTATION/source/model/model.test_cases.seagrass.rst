.. _TESTCASE_SEAGRASS:

Seagrass
========


This case aims at reproducing flume experiments of :cite:t:`ganthy_seagrass_experiment_2015`. 

These experiments were conducted in a recirculating straight flume for five 
contrasting seagrass development stages (T1 to T5), a case without vegetation (Ts)
and four flow regimes (V1 to V4), leading to twenty-four velocity profiles 
measured 0.45 m downstream of the leading edge of the vegetation patch.

.. figure:: figures/test_cases/test_cases_seagrass_description.png
            :align: center

            Description of the experiment modelled with SEAGRASS test case

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_seagrass_description_opt.png
   :align: center

All the necessary files to run the test case are provided in the `TEST_CASES/SEAGRASS` 
directory (``cppdefs_SEAGRASS.h``, ``param_SEAGRASS.h``, ``croco_SEAGRASS.nml``).

The ``cppdefs_SEAGRASS.h`` contains only the necessary options to compile the model for the Seagrass test case. 

.. code-block:: fortran

  # define OBSTRUCTION

  # undef  OPENMP
  # undef  MPI
  # define SOLVE3D
  # define UV_ADV
  # define UV_COR
  # define NONLIN_EOS
  # define SALINITY
  # define ANA_GRID
  # define MASKING
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_SSFLUX
  # define ANA_SRFLUX
  # define ANA_BTFLUX
  # define ANA_BSFLUX
  # define GLS_MIXING
  # define PSOURCE
  # undef  PSOURCE_MASS
  # define ANA_PSOURCE
  # define NS_PERIODIC
  # define NO_FRCFILE
  # define OBC_EAST
  # define FRC_BRY
  # ifdef FRC_BRY
  #  define ANA_BRY
  #  define Z_FRC_BRY
  #  define OBC_M2CHARACT
  #  define OBC_REDUCED_PHYSICS
  #  define M2_FRC_BRY
  #  undef  M3_FRC_BRY
  #  define T_FRC_BRY
  # endif

To compile and run the test case, create its configuration with
``create_config.bash -c SEAGRASS`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/SEAGRASS`` directory
are copied into it, with ``cppdefs_SEAGRASS.h``, ``param_SEAGRASS.h`` and
``croco_SEAGRASS.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n SEAGRASS -c SEAGRASS
    cd ~/CONFIGS/SEAGRASS
    ./jobcomp
    ./croco croco.nml

**Settings :**

The test case corresponds to a 2DV case.
The water depth is around 0.20 m discretized with 40 sigma layers.
The spatial resolution is 0.05 m and the domain is 1.8 m long.

For each test (T1 to T5 and Ts) and flow regime (V1 to V4, 
corresponding to speeds from 0.1 to 0.4 m/s), the model 
was run for 3 minutes. An equilibrium state was reached on average 
after 1 minute. Results are output at 1 Hz over the last 30 seconds 
of the run and then time-averaged.

All parameters for T4V4 configuration are available in 
`TEST_CASES/SEAGRASS` directory in files :

* croco.in.Seagrass : CROCO parameters, current speed is forced by river input
* obstruction_seagrass_para.txt : OBSTRUCTION module parameters, 
  see :ref:`OBSTRUCTION main parameter file <OBST_main_param_file>` for more details about parameters
* obstruction_seagrass_var.txt : seagrass parameters, 
  see :ref:`variable specific file <OBST_variable_specific_file>` for more details about parameters
* obstruction_seagrass_position.nc : seagrass position, 
  see :ref:`position file format <OBST_position_file>` for more details
* obstruction_seagrass_distri.txt : seagrass vertical distribution, 
  see :ref:`vertical distribution file format <OBST_variable_vertdistri_file>` for more details

Please refer to :cite:t:`ganthy_seagrass_experiment_2015`, :cite:t:`ganthy_article_2025`
and :cite:t:`ganthy_phdthesis_2011` 
for details for the others configurations.


**Results :**

.. figure:: figures/test_cases/test_cases_seagrass_results.png
            :align: center

            Normalized velocity profiles obtained at 0.45 m downstream of the 
            leading edge of the vegetation patch for 4 speed values (V1 to V4) 
            for T4 seagrass characteristics (modelled in blue, measured in grey) 
            and modelled canopy (green).

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_seagrass_results_opt.png
   :align: center

.. raw:: latex

    \newpage
