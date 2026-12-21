.. _testcase_isoliton:

Internal Soliton
================

The non-hydrostatic solver is tested with several analytical solutions and laboratory experiments. 
The Internal Soliton test case is set up from the experiment of :cite:t:`horn_degeneration_2001`. 
It illustrates the processes acting on an interfacial basin-scale standing wave known as an internal 
seiche, neglecting the Earth’s rotation. The propagation regimes depend on the ratio of the amplitude 
of the initial wave to the depth of the thermocline, and the ratio of the depth of the thermocline to 
the overall depth of the basin. In the present setup with moderate wave amplitude, the degeneration 
mechanism of the basin-scale internal wave is the generation of solitons by nonlinear steepening. 
As the wave steepens its horizontal lengthscale decreases until the dispersive terms can no longer 
be neglected. Eventually, a balance between nonlinear steepening and dispersion leads to the 
evolution of solitary waves, a process described by the Korteweg–de Vries (KdV) equation for the 
interfacial displacement :math:`\eta_i`:

.. math::

    \frac{\partial \eta_i}{\partial t} + c_0 \frac{\partial \eta_i}{\partial x} +\alpha \eta_i \frac{\partial \eta_i}{\partial x} + \beta \frac{\partial^3 \eta_i}{\partial x^3} 

The evolution of solitons is sensitive to the numerical damping associated with the choice of 
resolution, advection schemes and diffusion operators (implicit in the advection scheme or explicit).

The simulations can be compared with the laboratory experiments of :cite:t:`horn_degeneration_2001`, 
which were carried out in a tank 6 m long and 29 cm deep. The two-layer fluid is given by a 
hyperbolic tangent density profile, which is rotated around the center of the basin to initiate 
the internal seiche at the basin scale. The resolution of the model is 10 cm horizontally and 
4 mm vertically.

All the necessary files to run the test case are provided in the TEST_CASES/ISOLITON directory (``cppdefs_ISOLITON.h``, ``param_ISOLITON.h``, ``croco_ISOLITON.nml``).

The ``cppdefs_ISOLITON.h`` contains only the necessary options to compile the model
for the ISOLITON test case.

CPP options:

::

  # undef  MPI
  # define NBQ
  # undef  XIOS
  # define SOLVE3D
  # define UV_ADV
  # define TS_HADV_WENO5
  # define TS_VADV_WENO5
  # define UV_HADV_WENO5
  # define UV_VADV_WENO5
  # define W_HADV_WENO5
  # define W_VADV_WENO5
  # undef  UV_VIS2
  # undef  TS_DIF2
  # define ANA_GRID
  # define ANA_INITIAL
  # define ANA_SMFLUX
  # define ANA_STFLUX
  # define ANA_BTFLUX
  # undef  PASSIVE_TRACER
  # define NO_FRCFILE


To compile and run the test case, create its configuration with
``create_config.bash -c ISOLITON`` from the CROCO root directory (see
:ref:`testcasesreview`): the files of the ``TEST_CASES/ISOLITON`` directory
are copied into it, with ``cppdefs_ISOLITON.h``, ``param_ISOLITON.h`` and
``croco_ISOLITON.nml`` as ``cppdefs.h``, ``param.h`` and ``croco.nml``.
Then compile and run the test case in it:

::

    ./create_config.bash -d ~/CONFIGS -n ISOLITON -c ISOLITON
    cd ~/CONFIGS/ISOLITON
    ./jobcomp
    ./croco croco.nml

**Results :**    

.. figure:: figures/test_cases/test_cases_isoliton.png
            :scale: 70 %

            ISOLITON results : generation of a train of internal solitons from a basin-scale internal seiche

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/test_cases/test_cases_isoliton_opt.png
   :scale: 70 %

.. raw:: latex

    \clearpage
