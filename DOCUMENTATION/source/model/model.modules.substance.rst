.. _substance_nml:

SUBSTANCE module
================

The SUBSTANCE module defines and manages the "substances" (passive tracers,
sediment classes, dissolved, particulate, sorbed, fixed or benthic species)
that can be transported and/or processed in CROCO. It is used by the
:ref:`MUSTANG sediment model <CROCO_MUSTANG>` to characterize GRAVEL, SAND
and MUD sediment classes, and can also define other substances that can
interact with sediment depending on their characteristics.

To activate SUBSTANCE within CROCO environment, the **SUBSTANCE** CPP key
must be defined.

Input file: croco.nml
----------------------

The location of the SUBSTANCE input file is defined in the CROCO input
file **croco.nml** as follows:

::

    &croco_substance
      subsfilename = "parasubstance.nml"
    /

In this example, the file is located in the run directory (where the croco
executable is), but it could be placed in any directory. A full example
namelist listing every parameter together with its description is given in
**MUSTANG/parasubstance_full_example.nml**; per-test-case namelists are
located next to each test case, in
**TEST_CASES/<case>/parasubstance_<case>.nml**.

Input file: Substance namelist
-------------------------------

The Substance module allows defining eight different types of substance with different behavior.
Sediments are defined as MUD, SAND or GRAVEL (see
:ref:`MUSTANG documentation <CROCO_MUSTANG>`).

The Substance input file contains at least five namelists and at most ten namelists,
depending on the CPP keys MUSTANG and key_benthic:

* :ref:`nmlnbvar <nmlnbvar>`: number of each type of substance to be defined
  (other than T (temperature) & S (salinity))
* :ref:`nmlpartnc <nmlpartnc>`: characterization of Non Constitutive Particulate substances
* :ref:`nmlpartsorb <nmlpartsorb>`: characterization of particulate substances
  sorbed on another particle
* :ref:`nmlvardiss <nmlvardiss>`: characterization of dissolved substances
* :ref:`nmlvarfix <nmlvarfix>`: characterization of fixed substances (not advected)
* :ref:`nmlgravels <nmlgravels>` (if MUSTANG only): characterization of GRAVEL substances
* :ref:`nmlsands <nmlsands>` (if MUSTANG only): characterization of SAND substances
* :ref:`nnmlmuds <nmlmuds>` (if MUSTANG only): characterization of MUD substances
* :ref:`nmlvarbent <nmlvarbent>` (if key_benthic only): characterization of
  benthic substances
* :ref:`nmlsubmassbalance <nmlsubmassbalance>`:
  parameters for submassbalance computation (see also:
  :ref:`Details on submassbalance computation <submassbalance_details>`)

Each namelist is described below with the description of each parameter.

.. _nmlnbvar:

&nmlnbvar namelist:

* **nv_dis**: number of dissolved substances
* **nv_ncp**: number of Non Constitutive Particulate substances, like for
  example trace metals, bacteria, nitrogen, organic matter.
* **nv_fix**: number of fixed substances (not advected)
* **nv_bent**: number of benthic substances (effective only if CPP key
  key_benthic is defined, see :ref:`nmlvarbent <nmlvarbent>` below)
* **nv_grav**: number of Constitutive substances type GRAVELS
  (only if CPP key MUSTANG)
* **nv_sand**: number of Constitutive substances type SAND
  (only if CPP key MUSTANG)
* **nv_mud**: number of Constitutive substances type MUD
  (only if CPP key MUSTANG)
* **nv_sorb**: number of particulate substances sorbed on another particle

.. note ::

    If the MUSTANG CPP key is not defined, **nv_grav**, **nv_sand** and **nv_mud**
    are not read

.. _nmlgravels:

&nmlgravels namelist: each parameter is a vector of length nv_grav

.. note ::

    GRAVEL substances are transported only as bedload, with no suspended
    load (see the sediment-type table in the MUSTANG presentation).
    Unlike every other substance type, they have no **init_cv_name_n()**/
    **obc_cv_name_n()** parameter: their water-column initial and
    boundary concentrations are always the uniform **cini_wat_n()**/
    **cobc_wat_n()** constants below, never read from a file — reading a
    water-column field for a substance that is never actually in
    suspension would not be meaningful.

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospheric (dry) deposition (unit/m2/s);
  added to the substance's surface flux as a constant term (only if CPP
  key SUBSTANCE is defined; combines with **cv_rain_n()** above when
  RAIN_FLUX is also defined, see **OCEAN/bulk_flux.F**)
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water); added to
  the substance's surface flux as ``prate x cv_rain_n()`` (only if CPP
  keys SALINITY and RAIN_FLUX are both defined, see
  **OCEAN/bulk_flux.F**)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **cobc_wat_n()**: boundaries uniform and constant concentration (kg/m3)
* **l_out_subs_n()**: saving in output file if TRUE
* **cini_sed_n()**: initial fraction in the seafloor (only if CPP key MUSTANG)
* **tocd_n()**: critical stress of deposition (N/m2) (only if CPP key MUSTANG)
* **ros_n()**: density of particle (kg/m3) (only if CPP key MUSTANG)
* **l_bedload_n()**: allow bedload transport if true (only if CPP key MUSTANG
  and key_MUSTANG_V2)
* **diam_n()**: diameter of particles (m)


.. note ::

    If nv_grav = 0 this namelist is not read.

.. _nmlsands:

&nmlsands namelist: each parameter is a vector of length nv_sand

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospheric (dry) deposition (unit/m2/s);
  added to the substance's surface flux as a constant term (only if CPP
  key SUBSTANCE is defined; combines with **cv_rain_n()** above when
  RAIN_FLUX is also defined, see **OCEAN/bulk_flux.F**)
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water); added to
  the substance's surface flux as ``prate x cv_rain_n()`` (only if CPP
  keys SALINITY and RAIN_FLUX are both defined, see
  **OCEAN/bulk_flux.F**)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: substance's initial condition; see
  :ref:`Initial conditions on substances <substance_init>` below
* **obc_cv_name_n()**: substance's open boundary condition; see
  :ref:`Boundary conditions on substances <substance_obc>` above
* **cini_sed_n()**: initial fraction in the seafloor (only if CPP key MUSTANG)
* **tocd_n()**: critical stress of deposition (N/m2) (only if CPP key MUSTANG)
* **ros_n()**: density of particle (kg/m3) (only if CPP key MUSTANG)
* **l_bedload_n()**: allow bedload transport if true (only if CPP key MUSTANG
  and key_MUSTANG_V2)
* **diam_n()**: diameter of particles (m)
* **l_sand2D()**: treat sand variable as 2D variable if true
  see :ref:`Treatment of high settling velocities: SAND variables <mustang_highsettlingvelocities>`)
* **l_outsandrouse()**: if true, use a reconstitution of a ROUSE profile
  for output in water column (used only if l_sand2D is TRUE for this variable,
  see :ref:`Treatment of high settling velocities: SAND variables <mustang_highsettlingvelocities>`)

.. note ::

    If nv_sand = 0 this namelist is not read.

    **nmlsands** has no **cobc_wat_n()** parameter: SAND substances
    cannot have a non-zero uniform OBC/fallback concentration. Whenever
    a sand's open boundary falls back on it (**obc_cv_name_n()** =
    ``'none'``, or a named/defaulted variable not found in the bry
    file), its value is always 0, see
    :ref:`Boundary conditions on substances <substance_obc>` above.

.. warning ::

    If you have several sands in your simulation,
    start with the coarser sands and continue with progressively finer ones.


.. _nmlmuds:

&nmlmuds namelist: each parameter is a vector of length nv_mud

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospheric (dry) deposition (unit/m2/s);
  added to the substance's surface flux as a constant term (only if CPP
  key SUBSTANCE is defined; combines with **cv_rain_n()** above when
  RAIN_FLUX is also defined, see **OCEAN/bulk_flux.F**)
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water); added to
  the substance's surface flux as ``prate x cv_rain_n()`` (only if CPP
  keys SALINITY and RAIN_FLUX are both defined, see
  **OCEAN/bulk_flux.F**)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: substance's initial condition; see
  :ref:`Initial conditions on substances <substance_init>` below
* **obc_cv_name_n()**: substance's open boundary condition; see
  :ref:`Boundary conditions on substances <substance_obc>` above
* **cini_sed_n()**: initial fraction in the seafloor (only if CPP key MUSTANG)
* **tocd_n()**: critical stress of deposition (N/m2) (only if CPP key MUSTANG)
* **ros_n()**: density of particle (kg/m3) (only if CPP key MUSTANG)
* **cobc_wat_n()**: boundaries uniform and constant concentration (kg/m3);
  also used as the OBC fallback value when **obc_cv_name_n()** = ``'none'``
  (see :ref:`Boundary conditions on substances <substance_obc>` above)
* **ws_free_opt_n()**: integer, choice of free settling formulation:
  0 constant, 1 Van Leussen, 2 Winterwerp, 3 Wolanski (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_min_n()**: minimum settling velocity (m/s)  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_max_n()**: maximum settling velocity (m/s)  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_para_n(1:4,num substance)**: 4 additional parameters  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_hind_opt_n()**: choice of hindered settling formulation:
  0 no hindered settling, 1 Scott, 2 Winterwerp, 3 Wolanski  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_hind_para_n(1:2,num substance)**: 2 additional parameters  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **diam_n()**: diameter of particles (m) (used only if
  **l_flocmod** is activated, see
  :ref:`FLOCMOD <mustang_flocculation>`)



.. note ::

    If nv_mud = 0 this namelist is not read.



.. _nmlpartnc:

&nmlpartnc namelist: each parameter is a vector of length nv_ncp

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospheric (dry) deposition (unit/m2/s);
  added to the substance's surface flux as a constant term (only if CPP
  key SUBSTANCE is defined; combines with **cv_rain_n()** above when
  RAIN_FLUX is also defined, see **OCEAN/bulk_flux.F**)
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water); added to
  the substance's surface flux as ``prate x cv_rain_n()`` (only if CPP
  keys SALINITY and RAIN_FLUX are both defined, see
  **OCEAN/bulk_flux.F**)
* **t90_n()**: mortality/decay time (h); see
  :ref:`Mortality/decay (T90) <substance_t90>` below (0. = no decay,
  default)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: substance's initial condition; see
  :ref:`Initial conditions on substances <substance_init>` below
* **obc_cv_name_n()**: substance's open boundary condition; see
  :ref:`Boundary conditions on substances <substance_obc>` above
* **cini_sed_n()**: initial concentration in sediment (quantity/kg of
  dry sediment)  (only if CPP key MUSTANG)
* **tocd_n()**: critical stress of deposition (N/m2) (only if CPP key MUSTANG)
* **ros_n()**: density of particle (kg/m3) (only if CPP key MUSTANG)
* **cobc_wat_n()**: boundaries uniform and constant concentration (kg/m3);
  also used as the OBC fallback value when **obc_cv_name_n()** = ``'none'``
  (see :ref:`Boundary conditions on substances <substance_obc>` above)
* **ws_free_opt_n()**: integer, choice of free settling formulation:
  0 constant, 1 Van Leussen, 2 Winterwerp, 3 Wolanski (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_min_n()**: minimum settling velocity (m/s)  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_max_n()**: maximum settling velocity (m/s)  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_free_para_n(1:4,num substance)**: 4 additional parameters  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_hind_opt_n()**: choice of hindered settling formulation:
  0 no hindered settling, 1 Scott, 2 Winterwerp, 3 Wolanski  (see :ref:`Settling velocity <mustang_settlingvelocity>`)
* **ws_hind_para_n(1:2,num substance)**: 2 additional parameters  (see :ref:`Settling velocity <mustang_settlingvelocity>`)


.. note ::

    If nv_ncp = 0 this namelist is not read.

    If MUSTANG CPP key is not defined, **cini_sed_n**, **tocd_n**, **ros_n**, **ws_free_opt_n**,
    **ws_free_para_n**, **ws_hind_opt_n**, **ws_hind_para_n**
    are not read and must not be present



.. _nmlpartsorb:

&nmlpartsorb namelist: each parameter is a vector of length nv_sorb

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospheric (dry) deposition (unit/m2/s);
  added to the substance's surface flux as a constant term (only if CPP
  key SUBSTANCE is defined; combines with **cv_rain_n()** above when
  RAIN_FLUX is also defined, see **OCEAN/bulk_flux.F**)
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water); added to
  the substance's surface flux as ``prate x cv_rain_n()`` (only if CPP
  keys SALINITY and RAIN_FLUX are both defined, see
  **OCEAN/bulk_flux.F**)
* **t90_n()**: mortality/decay time (h); see
  :ref:`Mortality/decay (T90) <substance_t90>` below (0. = no decay,
  default)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: substance's initial condition; see
  :ref:`Initial conditions on substances <substance_init>` below
* **obc_cv_name_n()**: substance's open boundary condition; see
  :ref:`Boundary conditions on substances <substance_obc>` above
* **cini_sed_n()**: initial concentration in sediment (quantity/kg of
  dry sediment)  (only if CPP key MUSTANG)
* **cobc_wat_n()**: boundaries uniform and constant concentration (kg/m3);
  also used as the OBC fallback value when **obc_cv_name_n()** = ``'none'``
  (see :ref:`Boundary conditions on substances <substance_obc>` above)
* **name_varpc_assoc_n()**: name of associated particulate substance
  on which this substance is sorbed


.. note ::

    If nv_sorb = 0 this namelist is not read.

    If MUSTANG CPP key is not defined, **cini_sed_n** is not read and must not be present


.. _nmlvardiss:

&nmlvardiss namelist: each parameter is a vector of length nv_dis

* **name_var_n()**: name of variable
* **long_name_var_n()**: long name of variable
* **standard_name_var_n()**: standard name of variable
* **unit_var_n()**: string, unit of concentration of variable
* **flx_atm_n()**: uniform atmospheric (dry) deposition (unit/m2/s);
  added to the substance's surface flux as a constant term (only if CPP
  key SUBSTANCE is defined; combines with **cv_rain_n()** above when
  RAIN_FLUX is also defined, see **OCEAN/bulk_flux.F**)
* **cv_rain_n()**: concentration in rainwater (kg/m3 of water); added to
  the substance's surface flux as ``prate x cv_rain_n()`` (only if CPP
  keys SALINITY and RAIN_FLUX are both defined, see
  **OCEAN/bulk_flux.F**)
* **t90_n()**: mortality/decay time (h); see
  :ref:`Mortality/decay (T90) <substance_t90>` below (0. = no decay,
  default)
* **cini_wat_n()**: initial concentration in water column (kg/m3)
* **l_out_subs_n()**: saving in output file if TRUE
* **init_cv_name_n()**: substance's initial condition; see
  :ref:`Initial conditions on substances <substance_init>` below
* **obc_cv_name_n()**: substance's open boundary condition; see
  :ref:`Boundary conditions on substances <substance_obc>` above
* **cini_sed_n()**: initial concentration in sediment (quantity/kg of
  dry sediment)  (only if CPP key MUSTANG)
* **cobc_wat_n()**: boundaries uniform and constant concentration (kg/m3);
  also used as the OBC fallback value when **obc_cv_name_n()** = ``'none'``
  (see :ref:`Boundary conditions on substances <substance_obc>` above)
* **D0_funcT_opt_n()**: integer, choice of formulation for the molecular
  diffusion coefficient D0 of the dissolved substance in sediment
  porewater: 1 for a direct linear fit with temperature
  (D0 = D0_m0_n + D0_m1_n x T), 2 for a Stokes-Einstein-like
  temperature/viscosity-dependent fit (only if CPP key MUSTANG)
* **D0_m0_n()**, **D0_m1_n()**: real, coefficients of the
  **D0_funcT_opt_n()** formulation above (only if CPP key MUSTANG)

.. note ::

    If nv_dis = 0 this namelist is not read.

    If MUSTANG CPP key is not defined, **cini_sed_n**, **D0_funcT_opt_n**,
    **D0_m0_n** and **D0_m1_n** are not read and must not be present

.. _nmlvarfix:

&nmlvarfix namelist: each parameter is a vector of length nv_fix

* **name_var_fix()**: name of variable
* **long_name_var_fix()**: long name of variable
* **standard_name_var_fix()**: standard name of variable
* **unit_var_fix()**: string, unit of concentration of variable
* **cini_wat_fix()**: initial concentration in water column (kg/m3);
  also the fallback value used when **init_cv_name_fix()** = ``'none'``
  or when the named/defaulted variable is not found in the initial file
* **l_out_subs_fix()**: saving in output file if TRUE
* **init_cv_name_fix()**: substance's initial condition, same
  ``'none'``/empty-default mechanism as **init_cv_name_n()**; see
  :ref:`Initial conditions on substances <substance_init>` above

.. note ::

    If nv_fix = 0 this namelist is not read.

.. _nmlvarbent:

&nmlvarbent namelist: each parameter is a vector of length nv_bent

* **name_var_bent()**: name of variable
* **long_name_var_bent()**: long name of variable
* **standard_name_var_bent()**: standard name of variable
* **unit_var_bent()**: string, unit of concentration of variable
* **cini_bent()**: initial concentration
* **l_out_subs_bent()**: saving in output file if TRUE

.. note ::

    If nv_bent = 0 or CPP key key_benthic is not defined, this namelist is not read.


.. _nmlsubmassbalance:

&nmlsubmassbalance namelist: (see also:
  :ref:`Details on submassbalance computation <submassbalance_details>`)

* **submassbalance_l**: activate submassbalance computation if TRUE (default = FALSE)
* **submassbalance_nb_border**: number of polygons and lines (default = 0)
* **submassbalance_input_file**: path of the input file
  (see format information here:
  :ref:`submassbalance input file format <submassbalance_inputfile>`)
  (if '' or 'all_domain', only one budget zone is taken into account
  (the whole domain), and fluxes through open borders are ignored), (default = "")
* **submassbalance_output_file**: path of the output file
  (in netcdf, more information here:
  :ref:`submassbalance output file format <submassbalance_outputfile>`),
  (default = "outsubmassbalance.nc")
* **submassbalance_dtout**:  = output frequency in hours (h) (default = 1.)
* **submassbalance_date_start**: = starting date for budget/fluxes
  computing, e.g. '1999/01/01 00:00:00' , (default = "1999/01/01 00:00:00")




.. _substance_obc:

Boundary conditions on substances
---------------------------------

Each advected substance's open boundary condition is controlled by its
**obc_cv_name_n()** parameter:

* a value other than ``'none'`` or ``'nullGradient'`` is the name of the
  variable read from the bry file for this substance (``<name>_west``,
  ``<name>_east``, ``<name>_south``, ``<name>_north``);
* ``'none'`` disables bry-file reading for this substance: it is then
  forced to its uniform, constant **cobc_wat_n()** concentration instead
  (the same value used when there is no bry file at all);
* ``'nullGradient'`` imposes a plain zero-gradient (Neumann) condition
  instead (no bry-file value, no **cobc_wat_n()**);
* left empty (``''``), **obc_cv_name_n()** defaults to **name_var_n()**
  (i.e. CROCO looks for a variable with the same name as the substance
  itself in the bry file, same default behavior as **init_cv_name_n()**
  below).

If the named variable (whether explicitly set or defaulted to
**name_var_n()**) is not found in the bry-file, CROCO falls back
directly on **cobc_wat_n()** as well. 

.. note ::

    ``'none'`` does **not** disable the open boundary condition itself --
    it only changes where its target value comes from. Whichever OBC
    scheme is compiled in (``OBC_COM_TSPECIFIED``, ``OBC_COM_TORLANSKI``,
    ...) still actively uses that target (directly, or blended with the
    interior solution via the radiation relaxation parameter ``tau``);
    with ``'none'``, that target is just the constant **cobc_wat_n()**
    rather than a bry-file value.

.. _substance_init:

Initial conditions on substances
---------------------------------

Each advected substance's initial condition is controlled by its
**init_cv_name_n()** parameter, the same way **obc_cv_name_n()** controls
its open boundary condition:

* ``'none'`` disables initial-file reading for this substance: no netCDF
  lookup is attempted at all, and the substance is initialized directly to
  its uniform, constant **cini_wat_n()** concentration (the same value
  used as the OBC fallback concentration, see
  :ref:`Boundary conditions on substances <substance_obc>` above);
* any other, non-empty value is the name of the variable read from the
  initial file for this substance;
* left empty (``''``), **init_cv_name_n()** defaults to **name_var_n()**
  (i.e. CROCO looks for a variable with the same name as the substance
  itself), same default as **obc_cv_name_n()** above. For
  **init_cv_name_n()** specifically, this also preserves the behavior
  that already existed before **'none'** was introduced: every
  substance's initial condition was always read by matching its own
  name.

If the named variable (whether explicitly set or defaulted to
**name_var_n()**) is not found in the initial file, CROCO falls back
directly on **cini_wat_n()** as well.

.. note ::

    GRAVEL substances (:ref:`nmlgravels <nmlgravels>`) have neither
    **init_cv_name_n()** nor **obc_cv_name_n()**: being bedload-only,
    never actually in suspension, their initial and boundary water
    concentrations are always the uniform **cini_wat_n()**/
    **cobc_wat_n()** constants, with no option to read them from a
    file.

.. _substance_t90:

Mortality/decay (T90)
----------------------

Dissolved, non-constitutive particulate and sorbed particulate
substances (:ref:`nmlvardiss <nmlvardiss>`, :ref:`nmlpartnc <nmlpartnc>`,
:ref:`nmlpartsorb <nmlpartsorb>`) can optionally decay exponentially
over time, through their **t90_n()** parameter: the time (in hours)
after which their concentration has dropped to 10% of its value,
everywhere in the domain. This is the classic formulation used for
bacterial/pathogen indicator die-off (e.g. faecal coliforms), but can
be used for any substance subject to a simple first-order decay.
**t90_n()** has no equivalent in GRAVEL/SAND/MUD substances
(:ref:`nmlgravels <nmlgravels>`, :ref:`nmlsands <nmlsands>`,
:ref:`nmlmuds <nmlmuds>`): mortality/decay is not a meaningful concept
for physical sediment grain classes.

**t90_n()** = 0. (the default) disables decay entirely for that
substance. For a non-zero **t90_n()**, the concentration is multiplied
at every model time step by a decay factor **f90_n()**, computed once
at initialization from **t90_n()** and the model time step
:math:`\Delta t` (**dt**):

.. math::

   f_{90} = \exp\left( - \Delta t \, \frac{\ln(10)}{T_{90} \times 3600} \right)

with :math:`T_{90}` in hours (hence the ``x 3600`` to convert it to
seconds, matching CROCO's :math:`\Delta t` in seconds). By construction,
applying this factor repeatedly for a total elapsed time equal to
:math:`T_{90}` brings the concentration down to exactly 10% of its
initial value:

.. math::

   C(t_0 + T_{90}) = C(t_0) \times f_{90}^{\,T_{90}/\Delta t} = C(t_0) \times \exp\left( -\ln(10) \right) = 0.1 \times C(t_0)

This mirrors the Ifremer MARS3D model's own **t90**/**f90** formulation.

.. note ::

   With MUSTANG and **l_diss_insed** = .true. (cf :ref:`namsedim_diss
   <namsedim_diss>`), the same **f90_n()** factor is also applied, once per
   model time step, to the sediment porewater concentration of dissolved
   substances.

.. _submassbalance_details:

Available online diagnostics: SUBMASSBALANCE
----------------------------------------------

This functionality allows you to compute for each substance :

* fluxes through boundaries
* budgets (stocks and fluxes ) in sub-domains

By default, one domain is considered, containing the entire computational grid.
The user can also define one or several subdomains and boundaries in a specific file
(see :ref:`submassbalance input file <submassbalance_inputfile>`).

To use this functionality, set **submassbalance_l** = .true. in the
:ref:`nmlsubmassbalance <nmlsubmassbalance>` namelist block.

Two types of borders can be defined: closed subdomains or open boundaries.


* For a closed subdomain (a budget subdomain is only valid if the boundary
  is closed), this functionality computes:

  * net cumulated fluxes through water (since the start date of the mass balance
    computation) in and out of a given subdomain,
  * net cumulated input fluxes into the subdomain due to river discharges,
  * total budget of substance in the sub-domain (total budget must be constant
    if conservative substance),
  * stocks in the water column and in the sediment within the sub-domain
    (if MUSTANG is activated),
  * net cumulated input fluxes into the sub-domain due to bedload transport
    (if MUSTANG and bedload is activated).

* For open boundaries, this functionality computes:

  * net cumulated fluxes through boundaries (since the start date of the mass balance
    computation), with the sign depending on the definition of each segment of the
    boundary.

Boundaries and subdomains are defined for the entire water column (from the surface
water to the bottom).


.. _submassbalance_outputfile:

Output file: submassbalance results
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Submassbalance results are written in a separate NetCDF file (path defined in
:ref:`nmlsubmassbalance: parameter submassbalance_output_file <nmlsubmassbalance>`).

Each border can be retrieved by its name in the border_name variable, and each substance
can be retrieved by its name in the tracer_name variable.
Units correspond to the unit of the substance, for example kg for a sediment substance.

"border_*" variables correspond to open-border results and masks.

"budget_*" variables correspond to closed-domain results and masks.

Mask variables allow the user to check the border definition :

* border_mask_N and budget_mask_N: equals 1 if the mesh is a
  South boundary ; -1 if the mesh is a North boundary and 0 otherwise
* border_mask_E and budget_mask_E: equals 1 if the mesh is a
  West boundary ; -1 if the mesh is an East boundary and 0 otherwise
* budget_mask: equals 1 in the sub-domain and 0 out of the sub-domain

Header of an example submassbalance output file: ::

        dimensions:
            xi_rho = 821 ;
            eta_rho = 623 ;
            lchain = 200 ;
            time = UNLIMITED ; // (8748 currently)
            border = 89 ;
            budget = 3 ;
            tracer = 3 ;
        variables:
            double xi_rho(xi_rho) ;
                xi_rho:units = "index x axis" ;
            double eta_rho(eta_rho) ;
                eta_rho:units = "index y axis" ;
            double time(time) ;
                time:units = "seconds since 1900-01-01" ;
            double lon_rho(eta_rho, xi_rho) ;
                lon_rho:long_name = "longitude of RHO-points" ;
                lon_rho:units = "degree_east" ;
            double lat_rho(eta_rho, xi_rho) ;
                lat_rho:long_name = "latitude of RHO-points" ;
                lat_rho:units = "degree_north" ;
            double border(border) ;
            char border_name(border, lchain) ;
            int border_mask_N(eta_rho, xi_rho, border) ;
            int border_mask_E(eta_rho, xi_rho, border) ;
            double budget(budget) ;
            char budget_name(budget, lchain) ;
            int budget_mask_N(eta_rho, xi_rho, budget) ;
            int budget_mask_E(eta_rho, xi_rho, budget) ;
            int budget_mask(eta_rho, xi_rho, budget) ;
            double tracer(tracer) ;
            char tracer_name(tracer, lchain) ;
            double border_flux(time, tracer, border) ;
                border_flux:description = "FLux through line" ;
            double budget_total(time, tracer, budget) ;
                budget_total:description = "Global budget (should be constant if conservative var)" ;
            double budget_stwat(time, tracer, budget) ;
                budget_stwat:description = "Stock in water" ;
            double budget_stsed(time, tracer, budget) ;
                budget_stsed:description = "Stock in sediment" ;
            double budget_flux_ws(time, tracer, budget) ;
                budget_flux_ws:description = "FLux at interface water-sediment (> if from sed to wat)" ;
            double budget_flux_obc(time, tracer, budget) ;
                budget_flux_obc:description = "FLux from zone boundaries (>if in)" ;
            double budget_flux_source(time, tracer, budget) ;
                budget_flux_source:description = "FLux from rivers" ;

.. _submassbalance_inputfile:

Input file: submassbalance definition of borders and budget areas
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The name of this file is set in  :ref:`nmlsubmassbalance <nmlsubmassbalance>`.

This feature permits computing mass fluxes and/or budgets during the simulation
over areas (closed domain) or through boundaries (open domain). (see also:
:ref:`Details on submassbalance computation <submassbalance_details>`)

Boundaries are defined by several contiguous segments S-N and/or W-E with
any number of segments and any direction (S-N or N-S, WE or E-W).

An example of a submassbalance input file is:

::

        *****
        1
        test
        F
        2
        10 100 45 N
        100 45 60 E
        *****
        2
        test2
        T
        4
        50 60 50 S
        60 50 80 E
        60 50 80 N
        50 80 50 W
        *****


Each segment is separated by a line (here containing ``*****``).

Then the file contains :

* the number of the border
* the name of the border
* a boolean set to True if the border is a closed polygon
* the number of segments of the border
* the list of segment borders (number of lines corresponds to the number of
  segments of the border)

::

        *****
        1                 ! number of the border
        test              ! name of the border
        F                 ! boolean set to true for closed domain
        2                 ! number of segments of the border
        10 100 45 N       ! segment description
        100 45 60 E       ! segment description
        *****
        ...


Each segment is characterized by 3 indices and a letter N, S, W or E
to determine whether this border is a north, south, west or east segment
of the sub-domain.

For north and south segments, the 3 indices are i_start i_end j.

For west and east segments, the 3 indices are i j_start j_end.

.. figure:: figures/substance/submassbalance_lines_def.png
    :width: 16cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/substance/submassbalance_lines_def_opt.png
   :width: 16cm
   :align: center

Open boundaries are assigned FIRST and closed boundaries next.

For an open boundary, E,W,S,N give the direction of flow.

For a closed sub-domain: “East” segments are borders placed at the
east of the closed area. “South” segments are borders placed at the
south of the area, etc. Budgets are computed only inside subdomains
surrounded by closed boundaries.

.. figure:: figures/substance/submassbalance_ex.png
    :width: 16cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/substance/submassbalance_ex_opt.png
   :width: 16cm
   :align: center


You can verify your domains masks in the output file, see
:ref:`submassbalance output file format <submassbalance_outputfile>`.

FAQ / known issues
-------------------

**What's the difference between 'none' and 'nullGradient' for
obc_cv_name_n()?**
See :ref:`Boundary conditions on substances <substance_obc>` above:
``'none'`` falls back to the substance's uniform **cobc_wat_n()**
value, while ``'nullGradient'`` imposes a zero-gradient (Neumann)
condition instead of reading a boundary file.

**Why isn't my substance's initial/boundary condition being read from
my input file?**
Check **init_cv_name_n()**/**obc_cv_name_n()**: an empty value falls
back to **name_var_n()**, and ``'none'`` skips the file entirely in
favor of the uniform **cini_wat_n()**/**cobc_wat_n()** value - see
:ref:`Initial conditions on substances <substance_init>` and
:ref:`Boundary conditions on substances <substance_obc>` above.

**My sediment porewater concentration doesn't decay even though I set
t90_n().**
The water-column decay (see :ref:`Mortality/decay (T90) <substance_t90>`
above) is applied regardless of other settings, but the porewater
pathway additionally requires **l_diss_insed** = ``.true.`` in
:ref:`&namsedim_diss <namsedim_diss>`; it defaults to ``.false.``.

**I upgraded from an older namelist and dissolved-in-sediment tracking
seems to have stopped working.**
Before the CPP-key cleanup, dissolved-in-sediment tracking was on
whenever ``key_noTSdiss_insed`` was *not* defined. It is now controlled
by **l_diss_insed** in :ref:`&namsedim_diss <namsedim_diss>`, which
defaults to ``.false.``: add **l_diss_insed** = ``.true.`` to your
namelist to restore the old behavior.

**I set flx_atm_n()/cv_rain_n() and nothing happens.**
If you are on a version predating this port's fix, these were read
from the namelist but never actually applied to any concentration.
They are now added to the surface flux the same way as temperature and
salinity (see **flx_atm_n()**/**cv_rain_n()** above); update to a
version that includes the fix.

