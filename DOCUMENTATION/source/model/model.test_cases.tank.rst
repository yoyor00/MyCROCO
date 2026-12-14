.. _testcase_tank:

Tank
====

The non-hydrostatic solver is tested with several analytical solutions and laboratory experiments. 
The TANK test case simulates a two-dimensional, deepwater standing wave in a rectangular basin 
with a depth D and length :math:`l` of 10 m. The oscillation is caused by a sinusoidal free-surface 
set-up at time=0. The model uses a uniform grid spacing of 0.2 m in the horizontal and vertical 
directions. From the dispersion relation (:math:`\sigma = 2 \pi / T = g k \tanh{kD}`, 
with :math:`L = k/2\pi = 2 l` the wave length), the wave period is T = 3.6 s and phase speed 
is c = 5.6 m/s. With the hydrostatic assumption, the phase speed and frequency are higher 
(T = 2.0 s and c = 9.9 m/s). The simulations are compared to analytical solutions.

:cite:t:`chen_fully_2003`

All the necessary files to run the test case are provided in the TEST_CASES/TANK
directory (``cppdefs_TANK.h``, ``param_TANK.h``, ``croco_TANK.nml``).

Variations of the test case :

================= ======================================================
TANK              Standing wave oriented along the X direction (default)
TANKY             Standing wave oriented along the Y direction
================= ======================================================

The ``cppdefs_TANK.h`` contains only the necessary options to compile the model
for the TANK test case.

CPP options:

::

  # undef  MPI
  # define NBQ
  # define NBQ_PRECISE
  # define SOLVE3D
  # undef  UV_ADV
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_BTFLUX
  # define ANA_SMFLUX
  # define ANA_SRFLUX
  # define ANA_STFLUX
  # define NO_FRCFILE
  # define NOT_NBQ_AM4
  # define PGF_FLAT_BOTTOM

To compile and run the test case, create its configuration with
``create_config.bash -c TANK`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/TANK`` directory
are copied into it, with ``cppdefs_TANK.h``, ``param_TANK.h`` and
``croco_TANK.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n TANK -c TANK
    cd ~/CONFIGS/TANK
    ./jobcomp
    ./croco croco.nml

**Results :**    

.. figure:: figures/test_cases/test_cases_tank_series.png
            :scale: 70 %

            TANK results : Comparison between analytical, hydrostatique and non-hydrostatique solutions


.. raw:: latex

    \clearpage
