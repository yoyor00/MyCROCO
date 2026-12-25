.. _namelist-croco.nml:

Namelist
--------


Parameters are now defined in a namelist file called `croco.nml` (for former users `croco.nml`
replaces the `croco.in` file). It is a Fortran standard which is human-readable and flexible. 
It gathers all the parameters needed to run a simulation into named blocks 
(e.g. `&croco_time_stepping`). It is read once at the start of the simulation, and 
can be edited to change the parameters of a run without recompiling the model.


.. Note::

  For former users that were used to croco.in, please refer to the
  :ref:`Migration from croco.in to croco.nml<migration-croco-in-to-nml>` section.


Default values
**************

Every namelist variable has a compiled-in default, set in `croco_namelist.F90`. You do
not need to list every block or every variable in `croco.nml`:

- If a block is entirely absent from the file, a warning is printed
  ("optional namelist section ... not found, default values are used") and every
  variable in that block keeps its compiled-in default. A handful of blocks are
  mandatory instead (currently `croco_time_stepping`, `croco_time_stepping_nbq` when
  `NBQ` is defined, and `croco_calendar`) — omitting one of those is a fatal error.
- If a block is present but only some of its variables are set, the remaining
  variables in that block also keep their compiled-in default (standard Fortran
  namelist behaviour).

The default values shown in the sections below are those compiled-in defaults.

.. tip::

    Whatever the source of a value (the file or the compiled-in default) every
    namelist block is echoed back to standard output near the start of the run, right
    after `croco.nml` is read. This lets you check the actual, effective configuration
    of a run (including any values that were left at their default) directly in the
    run log, without having to cross-reference `croco.nml` and the source code.

.. _migration-croco-in-to-nml:

Migration from croco.in to croco.nml
************************************

Migration from the old `croco.in` file to the new `croco.nml` file is possible using
the `convert_in_to_nml.py` script, which is provided in the `CROCO` home directory.
Run it with the `-h` option to see the full list of arguments:

::

    python convert_in_to_nml.py -h

The conversion requires 3 files, passed as positional arguments in this order: the old
`croco.in`, `cppdefs.h`, and `param.h`.
`param.h` is needed because it contains the number of tracers (and other resolved
array-sizing parameters).
Here is an example of how to convert the `croco.in` file for the Estuary 
test case to a `croco.nml` file.

After conversion, 3 others files are created:

- `croco.nml` : The input namelist file

- `cppdefs_config.h` : The input `cppdefs.h`` where only the active case's
  section is extracted.

- `param_config.h` : `param.h` used as a structural template (same line count, comments,
  `#ifdef` sections, `#include` lines), with each simple literal value filled in from
  the input.


::

    python convert_in_to_nml.py croco.in.Estuary cppdefs.h param.h

You can also specify the output paths for `croco.nml`, `cppdefs_config.h` and
`param_config.h` individually using the `--output_namelist`, `--output_cppdef` and
`--output_param` options (each defaulting to that filename in the current directory).
The `--src` option points to the CROCO `OCEAN/` source directory (default: the
`OCEAN/` next to the script) and is used both as the structural template for
`param_config.h` and as an extra include path so `cppdefs.h`'s own includes
(`cppdefs_dev.h`, `set_global_definitions.h`) can be resolved when `cppdefs.h` / `param.h`
live in a separate run directory:

::

    python convert_in_to_nml.py croco.in cppdefs.h param.h \\
        --output_namelist /path/to/rundir/croco.nml \\
        --output_cppdef /path/to/rundir/cppdefs_config.h \\
        --output_param /path/to/rundir/param_config.h





Listing of the parameters in the croco.nml file
***********************************************

The following sections provide a listing of the parameters in the `croco.nml` file, 
along with their default values and descriptions.
You can see a complete list of the parameters in the `croco_full.nml` 
file, which is provided in the `CROCO` home directory. 

.. note::

    For all output files (history, averages, restart, diagnostics, etc.), 
    the `nrpf*` parameter controls how many records are written to each file. 
    The following values are valid:

    ::

        CYCLING SWITCH (nrpf* variables)
        0   : write multiple records per file (single output file)
        >0  : write N records per file, then open a new numbered file
        -1  : overwrite the same record each time (single-slot file)


General
#######

The configuration name for the CROCO simulation is defined in the `title` parameter,
this is only used in output. 
The file path for STDOUT (used with ``LOGFILE``) is defined in the `logname` parameter. 
This file will be created in the working directory where you run the model. 

If you want to run a test case, you can specify the name of the 
test case in the `testcase_name` parameter. This enables the model 
to use appropriate parameters for the selected test case. 
It replaces the need to define the test case using CPP keys before. 
Do not forget that all the test cases are provided in the `TEST_CASES` 
directory of the CROCO home directory, and have their own 
`cppdefs.h`, `param.h` and `croco.nml` files ready there:
``create_config.bash -c <case>`` sets up a configuration with them
(See :ref:`testcasesreview` for a complete list of the test cases).

.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_title``
     - /
     - ``title``
     - Short label written to output files.
     - ``"CROCO simulation"``
   * - ``&croco_logfile``
     - ``LOGFILE``
     - ``logname``
     - Redirect stdout to this file. Only active when LOGFILE is defined.
     - ``"croco.log"``
   * - ``&croco_testcase``
     - /
     - ``testcase_name``
     - Identifies the analytical test case to use appropriate parameters at runtime. 
       Leave empty (default) for realistic configurations.  
       Available test cases (validated by croco_namelist_check.F90): 
       ACOUSTIC, ANA_JET, BASIN, CANYON, CANYON_STRAT, DUNE, ANA_DUNE, 
       DUNE3D, EQUATOR, ESTUARY, ESTUARY_SQUARE, FLASH_RIP, GRAV_ADJ, 
       IGW, INNERSHELF, INNERSHELF_EKMAN, INTERNAL, ISOLITON, KH_INST, 
       KH_INST3D, KH_INSTY, KILPATRICK, MOVING_BATHY, OVERFLOW, RIP, 
       RIP_TOPO_2D, BISCA, GRANDPOPO, RIVER, SEAGRASS, SANDBAR, 
       SANDBAR_OFFSHORE, SANDBAR_ONSHORE, SC_DIURNAL_CYCLE, 
       SC_KATO_PHILLIPS, SC_WILLIS_DEARDORFF, SC_FORCED_EKBBL, 
       SC_FORCED_DBLEEK, SC_FORCED_NONROTBBL, SC_FORCED_OSCNONROTBBL, 
       SEAMOUNT, SED_TOY, SED_TOY_CONSOLID, SED_TOY_FLOC_0D, SED_TOY_FLOC_1D, 
       SED_TOY_RESUSP, SED_TOY_ROUSE, SHELFRONT, SHOREFACE, SOLITON, SWASH, 
       TANK, TANKY, THACKER, THACKER_2DV, TIDAL_FLAT, TS_HADV_TEST, 
       TS_HADV_TEST_ROT, TS_HADV_TEST_DIAG, TS_HADV_TEST_PER, UPWELLING, 
       VORTEX
     - ``''``

Time stepping
#############

The `time_stepping` namelist block defines the model time integration settings.
dt is the baroclinic time step in seconds. The total number of baroclinic time
steps (NTIMES) is not read from the namelist: it is derived at runtime from
``dt`` and either the ``start_date``/``end_date`` or the ``end_nstep`` of the
mandatory ``&croco_calendar`` block (see `Calendar`_ below).
NDTFAST is the number of barotropic sub-steps performed within each baroclinic step.
For 2D configurations, set ndtfast to 1.
NINFO is the number of time steps between status messages written to standard output.
M2FILTER_ALPHA is the alpha coefficient controlling the barotropic time-filter weight
(used with ``M2FILTER_NONE``).
LCHECK_VELOCITY toggles the barotropic CFL check (see `Barotropic velocity check`_ below).

The `time_stepping_nbq` namelist block defines non-hydrostatic (NBQ) sub-stepping parameters.
CSOUND_NBQ is the sound speed used by the NBQ pressure solver.
VISC2_NBQ is the Laplacian viscosity coefficient used by the NBQ pressure solver.


.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_time_stepping``
     - /
     - ``dt``
     - Baroclinic (3-D) time step [s].
     - ``3600.0``
   * -
     -
     - ``ndtfast``
     - Number of barotropic (2-D) sub-steps per baroclinic step. Set ndtfast = 1 for pure 2-D configurations.
     - ``60``
   * - 
     - 
     - ``ninfo``
     - Print diagnostics to stdout every ninfo baroclinic steps.
     - ``1``
   * -
     -
     - ``m2filter_alpha``
     - M2FILTER_NONE alpha coefficient (controls barotropic time-filter weight).
     - ``0.25``
   * -
     -
     - ``lcheck_velocity``
     - Check the barotropic velocities for a CFL violation at every barotropic
       step, and stop the run if it occurs (see `Barotropic velocity check`_).
     - ``.true.``
   * - ``&croco_time_stepping_nbq``
     - ``NBQ``
     - ``csound_nbq``
     - Non-hydrostatic (NBQ) acoustic sub-stepping parameters. Speed of sound used in the NBQ pressure solver [m/s].
     - ``1000.0``
   * - 
     - 
     - ``visc2_nbq``
     - Laplacian viscosity coefficient for the NBQ pressure solver [m2/s].
     - ``0.01``

Barotropic velocity check
##########################

At every barotropic step (in ``step2d`` and ``step3d_fast``), CROCO can check
``ubar``/``vbar`` for a CFL violation: if the maximum barotropic velocity ``VMAX``
exceeds 100 m/s, the run prints ``VMAX``, its location (``IMAX``, ``JMAX``) and
stops with an ``ABNORMAL JOB END`` message, rather than continuing with a
diverging, unusable solution.

This check is controlled by ``lcheck_velocity`` and is enabled by default. The
global maximum reduction it requires is a synchronisation point at every
barotropic sub-step, so it can be set to ``.false.`` in production runs (once the
configuration is known to be stable) to avoid that overhead, in particular on
large MPI configurations.

Calendar
########

``start_date`` is always mandatory: it anchors ``calendar_type`` and the
"seconds since start_date" time axis written to output files. It also sets
the actual run start time when ``ANA_INITIAL`` is defined; otherwise the run
starts from the time read from the initial/restart NetCDF file. 

How the simulation ends is chosen with ``flag_end_date``: 

- when ``.true.`` (the default), the run lasts until ``end_date`` is 
  reached; 
- when ``.false.``, the run lasts a fixed number of time steps ``end_nstep``, 
  counted from the initial/restart time. 
  
In either case the total number of baroclinic time
steps (``ntimes``) is derived at runtime and is not itself read from the
namelist. 

An unrecognized ``calendar_type`` is a fatal error at
initialization.

History, averages and restart files are still written at intervals expressed in
baroclinic time steps, via ``nwrt``, ``navg`` and ``nrst`` respectively (see
`Outputs files (history, averages, restart)`_ below).


.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_calendar``
     - /
     - ``start_date``
     - Run start date, format "YYYY-MM-DD HH:MM:SS" (mandatory).
     - ``""``
   * -
     -
     - ``flag_end_date``
     - Chooses how the simulation duration is computed. ``.true.``: the run
       lasts until ``end_date`` is reached (``end_date`` mandatory).
       ``.false.``: the run lasts a fixed number of time steps
       ``end_nstep``, counted from the initial/restart time (``end_nstep``
       mandatory).
     - ``.true.``
   * -
     -
     - ``end_nstep``
     - Number of time steps the run lasts, from the initial/restart time.
       Read only if ``flag_end_date`` is ``.false.``.
     - ``0``
   * -
     -
     - ``end_date``
     - Run end date, format "YYYY-MM-DD HH:MM:SS". Read only if
       ``flag_end_date`` is ``.true.``.
     - ``""``
   * -
     -
     - ``calendar_type``
     - CF-convention calendar type written to output files and used for time
       arithmetic (case-insensitive; CF aliases of the same calendar, e.g.
       ``"standard"``/``"gregorian"``/``"proleptic_gregorian"``, are
       equivalent). Allowed values: ``"gregorian"`` / ``"standard"`` /
       ``"proleptic_gregorian"``, ``"360_day"``, ``"noleap"`` / ``"365_day"``
       / ``"no_leap"``, ``"all_leap"`` / ``"366_day"``, ``"julian"``.
     - ``"gregorian"``

.. note::

    ``"gregorian"``/``"standard"`` is implemented as the proleptic Gregorian
    calendar: identical to the CF mixed Julian/Gregorian ``"standard"``
    calendar for every date from 1582-10-15 on, but not before. A
    ``start_date``, or a file's declared origin date, before 1582-10-15
    under ``"gregorian"``/``"standard"`` is a fatal error; use
    ``calendar_type = "proleptic_gregorian"`` (and declare the file's
    ``calendar`` attribute the same way) if you genuinely need dates before
    that.

Time variables in input NetCDF files (forcing, initial/boundary conditions,
climatology) may use ``seconds``, ``minutes``, ``hours`` or ``days`` as the
CF ``units`` prefix (e.g. ``"hours since 2000-01-01 00:00:00"``), in
addition to their UDUNITS singular/short forms (``sec``, ``hr``, ``d``,
...). A file's own ``calendar`` attribute does not need to match the run's
``calendar_type`` — CROCO reconciles each file's declared origin/calendar
against the run's own automatically — but an unrecognized or missing
``calendar`` attribute triggers a warning, and a missing or malformed
``units`` attribute is a fatal error.


Vertical grid
#############


The `s_coord` namelist block defines the vertical grid settings.
THETA_S controls the stretching of S-levels near the sea surface.
Increasing THETA_S concentrates more vertical levels in the upper ocean.
THETA_B controls the stretching of S-levels near the seabed.
Increasing THETA_B concentrates more vertical levels close to the bottom.
HC (m) defines the surface or bottom boundary-layer thickness where enhanced
vertical resolution is applied during the stretching process.


.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_s_coord``
     - ``SOLVE3D``
     - ``theta_s``
     - S-coordinate surface control parameter. Larger values concentrate 
       grid points near the surface (theta_s > 0).
     - ``7.0d0``
   * - 
     - 
     - ``theta_b``
     - S-coordinate bottom control parameter. Larger values concentrate 
       grid points near the bottom (theta_b > 0).
     - ``2.0d0``
   * - 
     - 
     - ``hc``
     - Surface/bottom boundary layer width [m] where higher vertical 
       resolution is required during S-coordinate stretching.
     - ``200.0d0``



Initial conditions
##################

CROCO read the initial state from a NetCDF file.
The `nrrec` parameter indicates which time record to read from the file.
If `nrrec` is negative (for example, `nrrec = -1`), the model will start from 
the most recent time record.
The `ininame` parameter specifies the path to the initial conditions or 
restart NetCDF file.
On restart, the record counters of the history, averages and diagnostics files
are read from the restart file, so that the output is appended to the existing
files. Set `lresetrec = .true.` to reset them and start new output files.

.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_initial``
     - /
     - ``nrrec``
     - Time index of the record to read from the IC/restart file. 
       > 0 : read that specific record ;
       -1  : read the most recent record in the file (auto-detect)
     - ``1``
   * - 
     - 
     - ``ininame``
     - Path to the initial conditions or restart NetCDF file.
     - ``"CROCO_FILES/croco_ini.nc"``
   * -
     -
     - ``lresetrec``
     - Reset the record counters of all output files (his/avg/diags) on restart
       and start new files (existing files with the same names are overwritten).
       Useful to change an output frequency or to start a new branch at a time
       step that is not a multiple of ``nrpf*``.
     - ``.false.``

.. _namelist-grid-forcing-files:

Grid and forcing files
######################

All the forcing files are described in this section. 

Notice all the CPP keys that are required to read the 
corresponding forcing file.


.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_grid``
     - ``!ANA_GRID``
     - ``grdname``
     - NetCDF grid file (not read when ANA_GRID is defined).
     - ``"CROCO_FILES/croco_grd.nc"``
   * - ``&croco_forcing``
     - /
     - ``frcname``
     - Surface/tidal forcing file.  Read when the active CPP combination 
       requires an external forcing file (TIDES, surface fluxes, 
       MRL_WCI with external wave data, etc.).  See croco_namelist.F90 
       for the full condition.
     - ``"CROCO_FILES/croco_frc.nc"``
   * - ``&croco_bulk_forcing``
     - ``BULK_FLUX && !ANA_ABL_LSDATA && !ONLINE``
     - ``bulkname``
     - Atmospheric bulk forcing fields (wind, T, q, radiation, ...).
     - ``"CROCO_FILES/croco_blk.nc"``
   * - ``&croco_climatology``
     - ``(TCLIMATOLOGY && !ANA_TCLIMA) || (ZCLIMATOLOGY && !ANA_SSH) || (M2CLIMATOLOGY && !ANA_M2CLIMA) || (M3CLIMATOLOGY && !ANA_M3CLIMA)``
     - ``clmname``
     - Climatology file used for boundary nudging.
     - ``"CROCO_FILES/croco_clm.nc"``
   * - ``&croco_boundary``
     - ``!ANA_BRY && FRC_BRY``
     - ``bry_file``
     - Open-boundary conditions file.
     - ``"CROCO_FILES/croco_bry.nc"``
   * - ``&croco_bottom_forcing``
     - ``BHFLUX || (BWFLUX && SALINITY)``
     - ``btfname``
     - Bottom hydrothermal flux file.
     - ``"CROCO_FILES/croco_btf.nc"``
   * - ``&croco_sponge``
     - ``SPONGE && !SPONGE_GRID``
     - ``x_sponge``
     - Thickness of the lateral sponge / nudging layer [m]. Set to 0 to disable the sponge.
     - ``0.0``
   * - ``&croco_wetdry``
     - ``WET_DRY``
     - .. _namelist-wetdry:

       ``D_wetdry``
     - Critical depth for wetting/drying cells [m].
     - ``0.2``
   * - ``&croco_wavedry``
     - ``MRL_WCI && WAVE_DRY``
     - ``D_wavedry``
     - Minimum water depth above which wave forcing is applied [m] (should be > D_wetdry when WET_DRY is also active).
     - ``1.0``
   * - ``&croco_ols``
     - ``MPI_OLS_2D_MAX_ADD_LAYERS > 0``
     - .. _namelist-ols:

       ``lols_2d``
     - Enable Overlapping Schwarz (OLS) 2-D latency hiding. Requires an MPI build with ``MPI_OLS_2D_MAX_ADD_LAYERS > 0``.
     - ``.false.``
   * -
     -
     - ``ols_2d_add_layers``
     - Extra halo layers to communicate (1 <= value <= ``MPI_OLS_2D_MAX_ADD_LAYERS``).
     - ``1``
   * -
     -
     - ``ols_2d_comm_n_times``
     - Number of barotropic steps per exchange block.
     - ``1``
   * -
     -
     - ``ols_2d_ts_halo_reduction``
     - Layers removed from the computed range per barotropic step. Must satisfy ``ols_2d_add_layers >= ols_2d_ts_halo_reduction*(ols_2d_comm_n_times-1)+1``; with ``M2_HADV_UP3`` and ``ols_2d_comm_n_times > 1`` it must be at least 2.
     - ``1``
   * - ``&croco_nudging``
     - ``any of T_FRC_BRY, M2_FRC_BRY, M3_FRC_BRY, Z_FRC_BRY, W_FRC_BRY, NBQ_FRC_BRY, TCLIMATOLOGY, M2CLIMATOLOGY, M3CLIMATOLOGY, ZCLIMATOLOGY, WCLIMATOLOGY, NBQCLIMATOLOGY, TNUDGING, ZNUDGING, M2NUDGING, M3NUDGING, NBQ_NUDGING, SPONGE``
     - ``tauT_in``
     - Nudging (relaxation) time scales [days]. Inflow nudging time scale for tracers.
     - ``1.0``
   * - 
     - 
     - ``tauT_out``
     - Outflow nudging time scale for tracers.
     - ``360.0``
   * - 
     - 
     - ``tauM_in``
     - Inflow nudging time scale for momentum.
     - ``3.0``
   * - 
     - 
     - ``tauM_out``
     - Outflow nudging time scale for momentum.
     - ``360.0``

Outputs files (history, averages, restart)
##########################################


The history file contains the instantaneous values of the model variables
wanted in output (see boolean in sections below). 
You can choose to create a new history file or append to an existing 
one using the `ldefhis` parameter.

The history file is written every NWRT time steps.
The NRPFHIS parameter controls how many records are written to each
history file.

- If NRPFHIS = 0, several records are written to a single history file.
- If NRPFHIS > 0, more than one history file (with sequential numbers)
  is created and NRPFHIS records are written to each file.
- If NRPFHIS = -1, the history file is overwritten every NWRT time steps.

The average file contains all the averaged values of the
model variables wanted in output (see boolean in sections below).
We can write fields every ``navg`` baroclinic time steps.
As for the history file, the ``nrpfavg`` parameter controls how many
records are written to each restart file:

-  0: write several records every NAVG time steps
- >0: create more than one file (with sequential numbers) and write NRPAVG
  records per file
- -1: overwrite record every NAVG time steps

The restart file contains all the instantaneous values of the
model variables necessary to restart a simulation.
We can write fields every ``nrst`` baroclinic time steps. If ``nrst = -1``,
it is forced to the number of time steps of the current run, so that a
restart file is written only once, at the end of the simulation.
As for the history file, the ``nrpfrst`` parameter controls how many
records are written to each restart file:

-  0: write several records every NRST time steps
- >0: create more than one file (with sequential numbers) and write NRPRST
  records per file
- -1: overwrite record every NRST time steps

On restart, output files are never overwritten: new records are appended to
the existing history, averages and diagnostics files, continuing the record
numbering saved in the restart file. A new file is created only if it does not
exist. Each diagnostics file may have its own output frequency; for a seamless
time series, choose ``nrst`` as a multiple of the output periods.




.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_history``
     - /
     - ``ldefhis``
     - Create a new history file (.true.) or append to existing (.false.).
       On restart, records are always appended to the existing file.
     - ``.true.``
   * - 
     - 
     - ``nwrt``
     - Write history output every nwrt baroclinic time steps.
     - ``72``
   * - 
     - 
     - ``nrpfhis``
     - History file cycling switch (see header for values).
     - ``0``
   * - 
     - 
     - ``hisname``
     - History output file path.
     - ``"CROCO_FILES/croco_his.nc"``
   * - ``&croco_averages``
     - ``AVERAGES``
     - ``ntsavg``
     - First baroclinic step at which accumulation of averages begins. Useful for spin-up: set to the first step of the averaging period.
     - ``1``
   * - 
     - 
     - ``navg``
     - Write time-averaged output every navg baroclinic steps.
     - ``72``
   * - 
     - 
     - ``nrpfavg``
     - Averages file cycling switch (see header for values).
     - ``0``
   * - 
     - 
     - ``avgname``
     - Averages output file path.
     - ``"CROCO_FILES/croco_avg.nc"``
   * - ``&croco_restart``
     - /
     - ``nrst``
     - Write restart fields every nrst baroclinic time steps. If -1, forced
       to the number of time steps of the current run (restart at the end
       of the simulation).
     - ``-1``
   * -
     -
     - ``nrpfrst``
     - Restart file cycling switch (see header for values).
     - ``0``
   * - 
     - 
     - ``rstname``
     - Restart output file path.
     - ``"CROCO_FILES/croco_rst.nc"``
   * - ``&croco_surf``
     - ``OUTPUTS_SURFACE && !XIOS``
     - ``ldefsurf``
     - Create new surface output file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``nwrtsurf``
     - Write surface fields every nwrtsurf steps (0 = use nwrt).
     - ``0``
   * - 
     - 
     - ``nrpfsurf``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``surfname``
     - Surface output file path.
     - ``"CROCO_FILES/croco_surf.nc"``
   * - ``&croco_surf_avg``
     - ``OUTPUTS_SURFACE && !XIOS && AVERAGES``
     - ``ldefsurf_avg``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``ntssurf_avg``
     - Starting time-step for accumulation of averaged surface fields.
     - ``1``
   * - 
     - 
     - ``nwrtsurf_avg``
     - Write averaged surface fields every nwrtsurf_avg steps (0 = use navg).
     - ``0``
   * - 
     - 
     - ``nrpfsurf_avg``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``surfname_avg``
     - Averaged surface output file path.
     - ``"CROCO_FILES/croco_surf_avg.nc"``




Physics parameters
##################

.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_rho0``
     - /
     - ``rho0``
     - Mean density used in the Boussinesq approximation [kg/m3].
     - ``1025.0``
   * - ``&croco_bottom_drag``
     - /
     - ``rdrg``
     - Drag coefficient for the linear bottom stress formulation [m/s].
     - ``3.e-4``
   * - 
     - 
     - ``rdrg2``
     - Drag coefficient for the constant quadratic bottom stress 
       formulation (dimensionless).
     - ``3.e-3``
   * - 
     - 
     - ``Zobt``
     - Bottom roughness length for the log-layer (Von-Karman) 
       bottom stress formulation [m].
     - ``0.02``
   * - 
     - 
     - ``Cdb_min``
     - Minimum drag coefficient for the Von-Karman quadratic formulation.
     - ``1.e-4``
   * - 
     - 
     - ``Cdb_max``
     - Maximum drag coefficient for the Von-Karman quadratic formulation.
     - ``1.e-1``
   * - ``&croco_gamma2``
     - /
     - ``gamma2``
     - Lateral boundary slipperiness parameter. 
       +1  = free-slip ; -1  = no-slip ; intermediate values = partial-slip
     - ``1.0``
   * - ``&croco_lateral_visc``
     - /
     - ``visc2``
     - Laplacian horizontal momentum viscosity background value [m2/s]. 
       Active when UV_VIS2 is defined; set to 0 to disable.
     - ``0.0``
   * - 
     - 
     - ``visc4``
     - Bilaplacian horizontal momentum viscosity background value [m4/s]. 
       Active when UV_VIS4 is defined; set to 0 to disable.
     - ``0.0``
   * - ``&croco_tracer_diff2``
     - ``SOLVE3D && TRACERS``
     - ``tnu2``
     - Laplacian horizontal diffusivity for each tracer [m2/s]. 
       Active when TS_DIF2 is defined.  
       One value per tracer; the array size equals NT 
       (number of active tracers, e.g. 2 for temp+salt).
     - ``2*0.0``
   * - ``&croco_tracer_diff4``
     - ``SOLVE3D && TRACERS``
     - ``tnu4``
     - Bilaplacian horizontal diffusivity for each tracer [m4/s]. 
       Active when TS_DIF4 is defined.  Array of size NT.
     - ``2*0.0``
   * - ``&croco_vertical_mixing``
     - ``SOLVE3D && !LMD_MIXING && !GLS_MIXING``
     - ``Akv_bak``
     - Background vertical mixing coefficients used when no 
       turbulence closure scheme is active (i.e. with ANA_VMIX). 
       Background vertical viscosity [m2/s].
     - ``1.e-5``
   * - 
     - 
     - ``Akt_bak``
     - Background vertical diffusivity for each tracer [m2/s]. 
       Array of size NT.
     - ``2*1.e-6``
   * - ``&croco_lin_eos``
     - ``!NONLIN_EOS``
     - ``R0``
     - Linear equation of state parameters 
       (used when NONLIN_EOS is NOT defined). Reference density [kg/m3].
     - ``1027.0``
   * - 
     - 
     - ``T0``
     - Reference potential temperature [Celsius].
     - ``14.0``
   * - 
     - 
     - ``S0``
     - Reference salinity [PSU].
     - ``35.0``
   * - 
     - 
     - ``Tcoef``
     - Thermal expansion coefficient [kg/m3/Celsius].
     - ``1.7e-4``
   * - 
     - 
     - ``Scoef``
     - Saline contraction coefficient [kg/m3/PSU].
     - ``7.6e-4``



Diagnostics
###########

.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_diagnostics_ts``
     - ``DIAGNOSTICS_TS``
     - ``ldefdia``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``nwrtdia``
     - Write tracer diagnostic fields every nwrtdia steps (0 = use nwrt).
     - ``0``
   * - 
     - 
     - ``nrpfdia``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``dianame``
     - Tracer diagnostics file path.
     - ``"CROCO_FILES/croco_dia.nc"``
   * - ``&croco_diag_avg``
     - ``DIAGNOSTICS_TS && AVERAGES``
     - ``ldefdia_avg``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``ntsdia_avg``
     - First step for accumulation of diagnostic averages.
     - ``1``
   * - 
     - 
     - ``nwrtdia_avg``
     - Write averaged tracer diagnostics every nwrtdia_avg steps (0 = navg).
     - ``0``
   * - 
     - 
     - ``nrpfdia_avg``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``dianame_avg``
     - Averaged tracer diagnostics file path.
     - ``"CROCO_FILES/croco_dia_avg.nc"``
   * - ``&croco_diag_mld``
     - ``DIAGNOSTICS_TS && DIAGNOSTICS_TS_MLD``
     - ``mld_crit_type``
     - mld criterion used for diagnostic TS integration ("turbulence" = mixing layer from AKt threshold; "hbl" = mixing layer from turbulence scheme; "density" = mixed layer from density threshold; "temperature" = mixed layer from temperature threshold)
     - ``"density"``
   * - 
     -
     - ``mld_crit_turb``
     - Turbulence (AKt) criterion for mixing-layer depth [m2/s].
     - ``2.e-5``
   * - 
     - 
     - ``mld_crit_dens``
     - Density criterion for mixed-layer depth [kg/m3].
     - ``3.e-2``
   * - 
     - 
     - ``mld_crit_temp``
     - Temperature criterion for mixed-layer depth [Celsius].
     - ``2.e-1``
   * - 
     - 
     - ``mld_depth_ref_turb``
     - Reference depth for turbulence (AKt) mixing-layer criteria [m].
     - ``0.5``
   * - 
     - 
     - ``mld_depth_ref_dens``
     - Reference depth for density mixed-layer criteria [m].
     - ``10``
   * - 
     - 
     - ``mld_depth_ref_temp``
     - Reference depth for temperature mixed-layer criteria [m].
     - ``10``
   * - ``&croco_diagnosticsM``
     - ``DIAGNOSTICS_UV``
     - ``ldefdiaM``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``nwrtdiaM``
     - Write momentum diagnostic fields every nwrtdiaM steps (0 = nwrt).
     - ``0``
   * - 
     - 
     - ``nrpfdiaM``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``dianameM``
     - Momentum diagnostics file path.
     - ``"CROCO_FILES/croco_diaM.nc"``
   * - ``&croco_diagM_avg``
     - ``DIAGNOSTICS_UV && AVERAGES``
     - ``ldefdiaM_avg``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``ntsdiaM_avg``
     - Starting time-step for accumulation of averaged momentum diagnostics.
     - ``1``
   * - 
     - 
     - ``nwrtdiaM_avg``
     - Write averaged momentum diagnostics every nwrtdiaM_avg steps (0 = navg).
     - ``0``
   * - 
     - 
     - ``nrpfdiaM_avg``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``dianameM_avg``
     - Averaged momentum diagnostics file path.
     - ``"CROCO_FILES/croco_diaM_avg.nc"``
   * - ``&croco_diags_vrt``
     - ``DIAGNOSTICS_VRT``
     - ``ldefdiags_vrt``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``nwrtdiags_vrt``
     - Write vorticity budget every nwrtdiags_vrt steps (0 = nwrt).
     - ``0``
   * - 
     - 
     - ``nrpfdiags_vrt``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``diags_vrtname``
     - Vorticity diagnostics file path.
     - ``"CROCO_FILES/croco_diags_vrt.nc"``
   * - ``&croco_diags_vrt_avg``
     - ``DIAGNOSTICS_VRT && AVERAGES``
     - ``ldefdiags_vrt_avg``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``ntsdiags_vrt_avg``
     - Starting time-step for accumulation of averaged vorticity diagnostics.
     - ``1``
   * - 
     - 
     - ``nwrtdiags_vrt_avg``
     - Write averaged vorticity budget every nwrtdiags_vrt_avg steps (0 = navg).
     - ``0``
   * - 
     - 
     - ``nrpfdiags_vrt_avg``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``diags_vrtname_avg``
     - Averaged vorticity diagnostics file path.
     - ``"CROCO_FILES/croco_diags_vrt_avg.nc"``
   * - ``&croco_diags_ek``
     - ``DIAGNOSTICS_KE``
     - ``ldefdiags_ek``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``nwrtdiags_ek``
     - Write energy budget every nwrtdiags_ek steps (0 = nwrt).
     - ``0``
   * - 
     - 
     - ``nrpfdiags_ek``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``diags_ekname``
     - Energy diagnostics file path.
     - ``"CROCO_FILES/croco_diags_ek.nc"``
   * - ``&croco_diags_ek_avg``
     - ``DIAGNOSTICS_KE && AVERAGES``
     - ``ldefdiags_ek_avg``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``ntsdiags_ek_avg``
     - Starting time-step for accumulation of averaged energy diagnostics.
     - ``1``
   * - 
     - 
     - ``nwrtdiags_ek_avg``
     - Write averaged energy budget every nwrtdiags_ek_avg steps (0 = navg).
     - ``0``
   * - 
     - 
     - ``nrpfdiags_ek_avg``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``diags_ekname_avg``
     - Averaged energy diagnostics file path.
     - ``"CROCO_FILES/croco_diags_ek_avg.nc"``
   * - ``&croco_diags_pv``
     - ``DIAGNOSTICS_PV``
     - ``ldefdiags_pv``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``nwrtdiags_pv``
     - Write PV diagnostics every nwrtdiags_pv steps (0 = nwrt).
     - ``0``
   * - 
     - 
     - ``nrpfdiags_pv``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``diags_pvname``
     - PV diagnostics file path.
     - ``"CROCO_FILES/croco_diags_pv.nc"``
   * - ``&croco_diags_pv_avg``
     - ``DIAGNOSTICS_PV && AVERAGES``
     - ``ldefdiags_pv_avg``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``ntsdiags_pv_avg``
     - Starting time-step for accumulation of averaged PV diagnostics.
     - ``1``
   * - 
     - 
     - ``nwrtdiags_pv_avg``
     - Write averaged PV diagnostics every nwrtdiags_pv_avg steps (0 = navg).
     - ``0``
   * - 
     - 
     - ``nrpfdiags_pv_avg``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``diags_pvname_avg``
     - Averaged PV diagnostics file path.
     - ``"CROCO_FILES/croco_diags_pv_avg.nc"``
   * - ``&croco_diags_eddy_avg``
     - ``DIAGNOSTICS_EDDY && !XIOS && AVERAGES``
     - ``ldefdiags_eddy_avg``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``ntsdiags_eddy_avg``
     - Starting time-step for accumulation of averaged eddy diagnostics.
     - ``1``
   * - 
     - 
     - ``nwrtdiags_eddy_avg``
     - Write averaged eddy diagnostics every nwrtdiags_eddy_avg steps (0 = navg).
     - ``0``
   * - 
     - 
     - ``nrpfdiags_eddy_avg``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``diags_eddyname_avg``
     - Averaged eddy diagnostics file path.
     - ``"CROCO_FILES/croco_diags_eddy_avg.nc"``



Stations
########

.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_stations``
     - ``STATIONS``
     - ``ldefsta``
     - Create new stations file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``nsta``
     - Write station data every nsta baroclinic time steps.
     - ``400``
   * - 
     - 
     - ``nrpfsta``
     - Stations file cycling switch.
     - ``0``
   * - 
     - 
     - ``staposname``
     - ASCII file listing station positions (lon/lat or i/j indices).
     - ``"stations.in"``
   * - 
     - 
     - ``staname``
     - Stations output NetCDF file path.
     - ``"CROCO_FILES/stations.nc"``



Optional modules
################

.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_abl``
     - ``ABL1D && !XIOS``
     - ``ldefablhis``
     - Create new ABL history file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``nwrtablhis``
     - Write ABL history every nwrtablhis baroclinic steps (0 = use nwrt).
     - ``36``
   * - 
     - 
     - ``nrpfablhis``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``ablname``
     - ABL history file path.
     - ``"CROCO_FILES/croco_abl_his.nc"``
   * - ``&croco_abl_averages``
     - ``ABL1D && !XIOS && AVERAGES``
     - ``ldefablavg``
     - Create new file (.true.) or append (.false.).
     - ``.false.``
   * - 
     - 
     - ``ntsablavg``
     - Starting time-step for accumulation of averaged ABL fields.
     - ``1``
   * - 
     - 
     - ``nwrtablavg``
     - Write ABL averaged fields every nwrtablavg baroclinic steps (0 = use navg).
     - ``0``
   * - 
     - 
     - ``nrpfablavg``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``ablname_avg``
     - Averaged ABL file path.
     - ``"CROCO_FILES/croco_abl_avg.nc"``
   * - ``&croco_abl_nudg_tra``
     - ``ABL1D && ABL_NUDGING && ABL_NUDGING_TRA``
     - ``ltra_min``
     - ABL tracer nudging timescale at the bottom of the ABL [s].
     - ``1.0e5``
   * - 
     - 
     - ``ltra_max``
     - ABL tracer nudging timescale at the top of the ABL [s].
     - ``1.0e4``
   * - ``&croco_abl_nudg_dyn``
     - ``ABL1D && ABL_NUDGING && ABL_NUDGING_DYN``
     - ``ldyn_min``
     - ABL dynamics nudging timescale at the bottom of the ABL [s].
     - ``1.0e5``
   * - 
     - 
     - ``ldyn_max``
     - ABL dynamics nudging timescale at the top of the ABL [s].
     - ``1.0e4``
   * - ``&croco_online``
     - ``ONLINE``
     - ``yearnum``
     - Start year for online bulk forcing data.
     - ``2000``
   * -
     -
     - ``monthnum``
     - Start month for online bulk forcing data.
     - ``1``
   * -
     -
     - ``recordsperday``
     - Number of forcing records per day.
     - ``4``
   * -
     -
     - ``yearend``
     - End year for the forcing data series.
     - ``2000``
   * -
     -
     - ``monthend``
     - End month for the forcing data series.
     - ``3``
   * -
     -
     - ``pathbulk``
     - Path to the directory containing bulk forcing data files.
     - ``"DATA/"``
   * - ``&croco_wkb_boundary``
     - ``WKB_WWAVE && !ANA_BRY_WKB``
     - ``brywkb_file``
     - WKB wave boundary conditions file.
     - ``"CROCO_FILES/croco_wkb.nc"``
   * - ``&croco_wkb_wwave``
     - ``WKB_WWAVE``
     - ``wkb_amp``
     - Offshore incident wave amplitude [m].
     - ``0.25``
   * - 
     - 
     - ``wkb_ang``
     - Offshore wave angle (coming from) [degrees, measured from North].
     - ``190.0``
   * - 
     - 
     - ``wkb_prd``
     - Offshore wave period [s].
     - ``8.0``
   * - 
     - 
     - ``wkb_tide``
     - Constant offshore water level [m].
     - ``-2.0``
   * - 
     - 
     - ``wkb_btg``
     - B parameter for the empirical wave-breaking model (Battjes-Janssen).
     - ``1.3``
   * - 
     - 
     - ``wkb_gam``
     - Gamma parameter: Hrms/h ratio threshold for wave breaking.
     - ``0.38``
   * - ``&croco_wkb_roller``
     - ``WKB_WWAVE && WAVE_ROLLER``
     - ``wkb_rsb``
     - sin(beta): roller-energy dissipation slope parameter.
     - ``0.1``
   * - 
     - 
     - ``wkb_roller``
     - Fraction of breaking energy transferred to the surface roller [0, 1].
     - ``0.5``
   * - ``&croco_wave_maker``
     - ``WAVE_MAKER``
     - ``wmaker_amp``
     - RMS wave amplitude [m].
     - ``0.0``
   * -
     -
     - ``wmaker_prd``
     - Peak wave period [s].
     - ``8.0``
   * -
     -
     - ``wmaker_dir``
     - Mean wave direction [degrees].
     - ``0.0``
   * -
     -
     - ``wmaker_dsp``
     - Directional spread [degrees].
     - ``0.0``
   * -
     -
     - ``wmaker_fsp``
     - Frequency spread – gamma parameter in the JONSWAP spectrum.
     - ``3.3``
   * -
     -
     - ``wmaker_wf1``
     - First frequency [Hz] (WAVE_MAKER_BICHROMATIC mode).
     - ``0.0``
   * -
     -
     - ``wmaker_wf2``
     - Second frequency [Hz] (WAVE_MAKER_BICHROMATIC mode).
     - ``0.0``
   * -
     -
     - ``wmaker_wa1``
     - Amplitude of the first bichromatic component [m].
     - ``0.0``
   * -
     -
     - ``wmaker_wa2``
     - Amplitude of the second bichromatic component [m].
     - ``0.0``
   * - ``&croco_wave_offline``
     - ``WAVE_OFFLINE && MUSTANG``
     - ``wave_file``
     - Offline wave forcing file used by the MUSTANG sediment model.
     - ``"CROCO_FILES/croco_wave.nc"``
   * - ``&croco_biology``
     - ``BIOLOGY && PISCES``
     - ``bioname``
     - Iron dust deposition forcing file for PISCES.
     - ``"CROCO_FILES/croco_frcbio.nc"``
   * - ``&croco_diagnostics_bio``
     - ``DIAGNOSTICS_BIO``
     - ``ldefdiabio``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``nwrtdiabio``
     - Write bio diagnostics every nwrtdiabio steps (0 = nwrt).
     - ``0``
   * - 
     - 
     - ``nrpfdiabio``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``dianamebio``
     - Bio diagnostics file path.
     - ``"CROCO_FILES/croco_diabio.nc"``
   * - ``&croco_diagbio_avg``
     - ``DIAGNOSTICS_BIO && AVERAGES``
     - ``ldefdiabio_avg``
     - Create new file (.true.) or append (.false.).
     - ``.true.``
   * - 
     - 
     - ``ntsdiabio_avg``
     - Starting time-step for accumulation of averaged bio diagnostics.
     - ``1``
   * - 
     - 
     - ``nwrtdiabio_avg``
     - Write averaged bio diagnostics every nwrtdiabio_avg steps (0 = navg).
     - ``0``
   * - 
     - 
     - ``nrpfdiabio_avg``
     - File cycling switch.
     - ``0``
   * - 
     - 
     - ``dianamebio_avg``
     - Averaged bio diagnostics file path.
     - ``"CROCO_FILES/croco_diabio_avg.nc"``
   * - ``&croco_bodyforce``
     - ``BODYFORCE``
     - ``levsfrc``
     - Deepest sigma level to apply surface stress as a body force.
     - ``1``
   * -
     -
     - ``levbfrc``
     - Shallowest sigma level to apply bottom stress as a body force.
     - ``1``

.. _psource-namelist:

.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_psource``
     - ``ANA_PSOURCE && (PSOURCE || PSOURCE_MASS || PSOURCE_NCFILE)``
     - ``psource_Nsrc``
     - Total number of point sources/sinks.
     - ``0``
   * - ``&croco_psource_ncfile_data``
     - ``ANA_PSOURCE && PSOURCE_NCFILE``
     - ``psource_Isrc``
     - I-grid indices of each source (array of size psource_Nsrc).
     - ``1``
   * -
     -
     - ``psource_Jsrc``
     - J-grid indices of each source.
     - ``1``
   * -
     -
     - ``psource_Dsrc``
     - Direction flag per source: 0 = along XI, >0 = along ETA.
     - ``0``
   * -
     -
     - ``psource_qbarname``
     - Path to the river runoff NetCDF file.
     - ``""``
   * -
     -
     - ``psource_qbardir``
     - Sign of runoff direction at each source (+1 or -1).
     - ``1.0``
   * - ``&croco_psource_data``
     - ``ANA_PSOURCE && (PSOURCE || PSOURCE_MASS) && !PSOURCE_NCFILE``
     - ``psource_Isrc``
     - I-grid indices of each source.
     - ``1``
   * -
     -
     - ``psource_Jsrc``
     - J-grid indices of each source.
     - ``1``
   * - 
     - 
     - ``psource_Dsrc``
     - Direction flag per source.
     - ``0``
   * - 
     - 
     - ``psource_Qbar``
     - Vertically integrated transport at each source [m3/s].
     - ``0.0``
   * - ``&croco_psource_tracer``
     - ``ANA_PSOURCE && (PSOURCE || PSOURCE_MASS || PSOURCE_NCFILE) && TRACERS``
     - ``psource_Lsrc``
     - Tracer switch per source/tracer (psource_Nsrc x NT): ``.true.`` imposes a
       concentration for this tracer; ``.false.`` lets the flux use the ambient/upwind
       ocean concentration instead.
     - ``.false.``
   * -
     -
     - ``psource_Tsrc0``
     - Fallback tracer value at each source (psource_Nsrc x NT), used only where
       ``psource_Lsrc = .true.``. See :doc:`model.river` for the current caveats.
     - ``0.0``

.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_sediments``
     - ``SEDIMENT``
     - ``sedname``
     - Path to the sediment model parameters input file.
     - ``"sediment.in"``
   * - ``&croco_sediments_mustang``
     - ``MUSTANG``
     - ``sedname_must``
     - Path to the MUSTANG parameters input file.
     - ``"paraMUSTANG.txt"``
   * - ``&croco_substance``
     - ``SUBSTANCE``
     - ``subsfilename``
     - Path to the substance module parameters file.
     - ``"parasubstance.txt"``
   * - ``&croco_obstruction``
     - ``OBSTRUCTION``
     - ``obstname``
     - Path to the sub-grid obstruction parameters file.
     - ``"obstruction.in"``
   * - ``&croco_xios_origin_date``
     - ``XIOS``
     - ``xios_origin_date``
     - Time origin for XIOS output (format: "YYYY-MM-DD HH:MM:SS").
     - ``"1900-01-01 00:00:00"``
   * - ``&croco_assimilation``
     - ``ASSIMILATION``
     - ``aparnam``
     - Assimilation parameters namelist file.
     - ``"assimilation.par"``
   * - 
     - 
     - ``assname``
     - Assimilation observations file.
     - ``"assimilation.nc"``


Output field selectors
######################



.. list-table::
   :header-rows: 1
   :widths: 18 14 14 40 18

   * - Namelist block
     - CPP guard
     - Name
     - Description
     - Default value
   * - ``&croco_primary_history_fields``
     - /
     - ``out_his_zeta``
     - Free-surface elevation
     - ``.true.``
   * - 
     - 
     - ``out_his_ubar``
     - Depth-averaged u-velocity
     - ``.true.``
   * - 
     - 
     - ``out_his_vbar``
     - Depth-averaged v-velocity
     - ``.true.``
   * - ``&croco_primary_history_3d_fields``
     - ``SOLVE3D``
     - ``out_his_u``
     - 3-D u-velocity
     - ``.true.``
   * - 
     - 
     - ``out_his_v``
     - 3-D v-velocity
     - ``.true.``
   * - ``&croco_primary_history_tracer_fields``
     - ``SOLVE3D && TRACERS``
     - ``out_his_tracer``
     - Temperature, salinity (and extra tracers)
     - ``2*.true.``
   * - ``&croco_auxiliary_history_fields``
     - /
     - ``out_his_bostr``
     - Bottom stress magnitude
     - ``.false.``
   * -
     -
     - ``out_his_bustr``
     - Bottom xi-stress
     - ``.false.``
   * -
     -
     - ``out_his_bvstr``
     - Bottom eta-stress
     - ``.false.``
   * -
     -
     - ``out_his_wstr``
     - Wind stress magnitude
     - ``.false.``
   * -
     -
     - ``out_his_ustr``
     - Surface xi-stress
     - ``.false.``
   * -
     -
     - ``out_his_vstr``
     - Surface eta-stress
     - ``.false.``
   * - ``&croco_auxiliary_history_3d_fields``
     - ``SOLVE3D``
     - ``out_his_rho``
     - Density anomaly
     - ``.false.``
   * -
     -
     - ``out_his_omega``
     - S-coordinate vertical velocity
     - ``.false.``
   * -
     -
     - ``out_his_w``
     - True vertical velocity
     - ``.false.``
   * -
     -
     - ``out_his_akv``
     - Vertical viscosity Akv
     - ``.false.``
   * -
     -
     - ``out_his_z_r``
     - Depth of rho-points z_r
     - ``.false.``
   * -
     -
     - ``out_his_z_w``
     - Depth of w-points z_w
     - ``.false.``
   * - ``&croco_temperature_history_fields``
     - ``SOLVE3D && TEMPERATURE``
     - ``out_his_akt``
     - Vertical diffusivity for temperature
     - ``.false.``
   * - 
     - 
     - ``out_his_shflx``
     - Net surface heat flux
     - ``.false.``
   * - 
     - 
     - ``out_his_shflx_rsw``
     - Shortwave radiation component
     - ``.false.``
   * - ``&croco_salinity_history_fields``
     - ``SOLVE3D && SALINITY``
     - ``out_his_aks``
     - Vertical diffusivity for salinity
     - ``.false.``
   * - 
     - 
     - ``out_his_swflx``
     - Net surface freshwater flux
     - ``.false.``
   * - ``&croco_bulk_flux_history_fields``
     - ``SOLVE3D && BULK_FLUX``
     - ``out_his_shflx_rlw``
     - Longwave radiation
     - ``.false.``
   * - 
     - 
     - ``out_his_shflx_lat``
     - Latent heat flux
     - ``.false.``
   * - 
     - 
     - ``out_his_shflx_sen``
     - Sensible heat flux
     - ``.false.``
   * - ``&croco_bhflux_history_fields``
     - ``SOLVE3D && BHFLUX``
     - ``out_his_bhflx``
     - Bottom hydrothermal heat flux
     - ``.false.``
   * - ``&croco_bwflux_history_fields``
     - ``SOLVE3D && BWFLUX && SALINITY``
     - ``out_his_bwflx``
     - Bottom hydrothermal freshwater flux
     - ``.false.``
   * - ``&croco_bvf_history_fields``
     - ``SOLVE3D && (ANA_VMIX || LMD_MIXING || LMD_SKPP || LMD_BKPP || GLS_MIXING)``
     - ``out_his_bvf``
     - Brunt-Väisälä frequency squared
     - ``.false.``
   * - ``&croco_hbl_history_fields``
     - ``SOLVE3D && (LMD_SKPP || GLS_MIXING)``
     - ``out_his_hbl``
     - Surface boundary layer depth
     - ``.false.``
   * - ``&croco_lmd_bkpp_history_fields``
     - ``SOLVE3D && LMD_BKPP``
     - ``out_his_hbbl``
     - Bottom boundary layer depth
     - ``.false.``
   * - ``&croco_vis_coef_history_fields``
     - ``SOLVE3D && VIS_COEF_3D``
     - ``out_his_visc3d``
     - 3-D horizontal viscosity field
     - ``.false.``
   * - ``&croco_dif_coef_history_fields``
     - ``SOLVE3D && DIF_COEF_3D``
     - ``out_his_diff3d``
     - 3-D horizontal diffusivity field
     - ``.false.``
   * - ``&croco_gls_history_fields``
     - ``SOLVE3D && GLS_MIXING``
     - ``out_his_tke``
     - Turbulent kinetic energy
     - ``.true.``
   * - 
     - 
     - ``out_his_gls``
     - GLS length-scale variable
     - ``.true.``
   * - 
     - 
     - ``out_his_lscale``
     - Turbulent length scale
     - ``.true.``
   * - ``&croco_biology_history_fields``
     - ``SOLVE3D && BIOLOGY && !PISCES``
     - ``out_his_hel``
     - Euphotic layer depth
     - ``.false.``
   * - ``&croco_bio_nchlpzd_history_fields``
     - ``SOLVE3D && BIO_NChlPZD``
     - ``out_his_chc``
     - Chlorophyll concentration
     - ``.false.``
   * - 
     - 
     - ``out_his_u10``
     - 10-m wind speed (for gas exchange)
     - ``.false.``
   * - 
     - 
     - ``out_his_kvo2``
     - Piston velocity for O2
     - ``.false.``
   * - 
     - 
     - ``out_his_o2sat``
     - O2 saturation
     - ``.false.``
   * - ``&croco_bio_bioebus_history_fields``
     - ``SOLVE3D && BIO_BioEBUS``
     - ``out_his_aou``
     - Apparent oxygen utilisation
     - ``.false.``
   * - 
     - 
     - ``out_his_wind10``
     - 10-m wind speed
     - ``.false.``
   * - ``&croco_morphodyn_history_fields``
     - ``SOLVE3D && MORPHODYN``
     - ``out_his_hm``
     - Morphodynamic bed level
     - ``.true.``
   * - ``&croco_sediment_history_fields``
     - ``SOLVE3D && SEDIMENT``
     - ``out_his_sed_athk``
     - Active layer thickness
     - ``.true.``
   * - 
     - 
     - ``out_his_sed_bthk``
     - Total sediment bed thickness
     - ``.true.``
   * - 
     - 
     - ``out_his_sed_bpor``
     - Bed porosity
     - ``.true.``
   * - ``&croco_sediment_bfra_history_fields``
     - ``SOLVE3D && SEDIMENT``
     - ``out_his_sed_bfra``
     - Bed fraction per sediment class
     - ``1*.true.``
   * - ``&croco_sediment_suspload_history_fields``
     - ``SOLVE3D && SEDIMENT && SUSPLOAD``
     - ``out_his_sed_dflx``
     - Deposition flux per sediment class
     - ``1*.true.``
   * - 
     - 
     - ``out_his_sed_eflx``
     - Erosion flux per sediment class
     - ``1*.true.``
   * - ``&croco_sediment_bedload_history_fields``
     - ``SOLVE3D && SEDIMENT && BEDLOAD``
     - ``out_his_sed_bdlu``
     - Bedload transport u per sediment class
     - ``1*.true.``
   * - 
     - 
     - ``out_his_sed_bdlv``
     - Bedload transport v per sediment class
     - ``1*.true.``
   * - ``&croco_sediment_cohesive_history_fields``
     - ``SOLVE3D && SEDIMENT && (MIXED_BED || COHESIVE_BED)``
     - ``out_his_sed_btcr``
     - Critical bed shear stress for erosion
     - ``.true.``
   * - ``&croco_bbl_history_fields``
     - ``BBL``
     - ``out_his_abed``
     - Near-bottom wave orbital amplitude
     - ``.true.``
   * - 
     - 
     - ``out_his_hripple``
     - Ripple height
     - ``.true.``
   * - 
     - 
     - ``out_his_lripple``
     - Ripple wavelength
     - ``.true.``
   * - 
     - 
     - ``out_his_zbnot``
     - Physical bottom roughness
     - ``.true.``
   * - 
     - 
     - ``out_his_zbapp``
     - Apparent bottom roughness
     - ``.true.``
   * - 
     - 
     - ``out_his_bostrw``
     - Wave-current combined bottom stress
     - ``.true.``
   * - ``&croco_wci_history_fields``
     - ``MRL_WCI``
     - ``out_his_sup``
     - Wave-induced set-up
     - ``.true.``
   * - 
     - 
     - ``out_his_ust2d``
     - Depth-averaged Stokes drift u
     - ``.true.``
   * - 
     - 
     - ``out_his_vst2d``
     - Depth-averaged Stokes drift v
     - ``.true.``
   * - ``&croco_wci_history_3d_fields``
     - ``MRL_WCI && SOLVE3D``
     - ``out_his_ust``
     - 3-D Stokes drift u
     - ``.true.``
   * -
     -
     - ``out_his_vst``
     - 3-D Stokes drift v
     - ``.true.``
   * -
     -
     - ``out_his_wst``
     - 3-D Stokes drift w
     - ``.true.``
   * -
     -
     - ``out_his_akb``
     - Wave breaking-induced eddy viscosity
     - ``.true.``
   * -
     -
     - ``out_his_akw``
     - Wave-induced eddy viscosity (full)
     - ``.true.``
   * -
     -
     - ``out_his_kvf``
     - Vortex-force viscosity
     - ``.true.``
   * -
     -
     - ``out_his_calp``
     - Wave celerity
     - ``.true.``
   * -
     -
     - ``out_his_kaps``
     - Wave energy dissipation
     - ``.true.``
   * - ``&croco_wave_history_fields``
     - ``MRL_WCI || OW_COUPLING``
     - ``out_his_hrm``
     - RMS wave height
     - ``.true.``
   * -
     -
     - ``out_his_frq``
     - Peak wave frequency
     - ``.true.``
   * -
     -
     - ``out_his_action``
     - Wave action density
     - ``.true.``
   * -
     -
     - ``out_his_k_xi``
     - Wavenumber xi-component
     - ``.true.``
   * -
     -
     - ``out_his_k_eta``
     - Wavenumber eta-component
     - ``.true.``
   * -
     -
     - ``out_his_eps_b``
     - Wave breaking dissipation
     - ``.true.``
   * -
     -
     - ``out_his_eps_d``
     - Wave dissipation (bottom friction)
     - ``.true.``
   * -
     -
     - ``out_his_erol``
     - Wave roller energy
     - ``.true.``
   * -
     -
     - ``out_his_eps_r``
     - Wave roller dissipation
     - ``.true.``
   * - ``&croco_abl_history_fields``
     - ``ABL1D && !XIOS``
     - ``out_his_abl_pu_dta``
     - ABL geostrophic u at bottom
     - ``.true.``
   * -
     -
     - ``out_his_abl_pv_dta``
     - ABL geostrophic v at bottom
     - ``.true.``
   * -
     -
     - ``out_his_abl_pt_dta``
     - ABL potential temperature at bottom
     - ``.true.``
   * -
     -
     - ``out_his_abl_pq_dta``
     - ABL specific humidity at bottom
     - ``.true.``
   * -
     -
     - ``out_his_abl_pgu_dta``
     - ABL zonal pressure gradient
     - ``.true.``
   * -
     -
     - ``out_his_abl_pgv_dta``
     - ABL meridional pressure gradient
     - ``.true.``
   * -
     -
     - ``out_his_abl_u_abl``
     - ABL zonal wind
     - ``.true.``
   * -
     -
     - ``out_his_abl_v_abl``
     - ABL meridional wind
     - ``.true.``
   * -
     -
     - ``out_his_abl_t_abl``
     - ABL potential temperature
     - ``.true.``
   * -
     -
     - ``out_his_abl_q_abl``
     - ABL specific humidity
     - ``.true.``
   * -
     -
     - ``out_his_abl_tke_abl``
     - ABL turbulent kinetic energy
     - ``.true.``
   * -
     -
     - ``out_his_abl_mxlm_abl``
     - ABL mixing length (master)
     - ``.true.``
   * -
     -
     - ``out_his_abl_mxld_abl``
     - ABL mixing length (dissipation)
     - ``.true.``
   * -
     -
     - ``out_his_abl_avm_abl``
     - ABL eddy viscosity
     - ``.true.``
   * -
     -
     - ``out_his_abl_avt_abl``
     - ABL eddy diffusivity
     - ``.true.``
   * -
     -
     - ``out_his_abl_ablh_abl``
     - ABL boundary layer height
     - ``.true.``
   * -
     -
     - ``out_his_abl_zr_abl``
     - ABL cell-centre heights
     - ``.true.``
   * -
     -
     - ``out_his_abl_zw_abl``
     - ABL cell-edge heights
     - ``.true.``
   * -
     -
     - ``out_his_abl_Hzr_abl``
     - ABL cell thicknesses at centres
     - ``.true.``
   * -
     -
     - ``out_his_abl_Hzw_abl``
     - ABL cell thicknesses at edges
     - ``.true.``
   * - ``&croco_surf_history_fields``
     - ``OUTPUTS_SURFACE && !XIOS``
     - ``out_his_surf``
     - Write fields to the surface history file
     - ``.true.``
   * - ``&croco_stochastic_history_fields``
     - ``STOGEN``
     - ``out_his_xi2d``
     - 2-D stochastic forcing pattern
     - ``.true.``
   * - 
     - 
     - ``out_his_xi3d``
     - 3-D stochastic forcing pattern
     - ``.true.``
   * - ``&croco_diag3D_history_fields``
     - ``DIAGNOSTICS_TS && TRACERS``
     - ``out_his_dia3D_tracer``
     - 3-D tracer tendency budget terms
     - ``2*.true.``
   * - ``&croco_diag2D_history_fields``
     - ``DIAGNOSTICS_TS && TRACERS && DIAGNOSTICS_TS_MLD``
     - ``out_his_dia2D_tracer``
     - 2-D MLD-integrated tracer tendency terms
     - ``2*.true.``
   * - ``&croco_diagM_history_fields``
     - ``DIAGNOSTICS_UV``
     - ``out_his_diagM_u``
     - Momentum tendency u budget
     - ``.true.``
   * - 
     - 
     - ``out_his_diagM_v``
     - Momentum tendency v budget
     - ``.true.``
   * - ``&croco_diags_vrt_history_fields``
     - ``DIAGNOSTICS_VRT``
     - ``out_his_diags_vrt``
     - Vorticity budget terms
     - ``.true.``
   * - ``&croco_diags_ek_history_fields``
     - ``DIAGNOSTICS_KE``
     - ``out_his_diags_ek``
     - Kinetic energy budget terms
     - ``.true.``
   * - ``&croco_diags_pv_history_fields``
     - ``DIAGNOSTICS_PV && TRACERS``
     - ``out_his_diags_pv_tracer``
     - PV budget per tracer
     - ``2*.true.``
   * - ``&croco_diagbioFlux_history_fields``
     - ``DIAGNOSTICS_BIO``
     - ``out_his_diagbioFlux``
     - Bio flux diagnostics
     - ``1*.true.``
   * - 
     - 
     - ``out_his_diagbioVSink``
     - Bio sinking-velocity diagnostics
     - ``1*.true.``
   * - ``&croco_diagbioGasExc_history_fields``
     - ``DIAGNOSTICS_BIO && (BIO_NChlPZD && OXYGEN || BIO_BioEBUS)``
     - ``out_his_diagbioGasExc``
     - Gas exchange diagnostics
     - ``1*.true.``
   * - ``&croco_primary_average_fields``
     - ``AVERAGES``
     - ``out_avg_zeta``
     - Free-surface elevation
     - ``.true.``
   * - 
     - 
     - ``out_avg_ubar``
     - Depth-averaged u-velocity
     - ``.true.``
   * - 
     - 
     - ``out_avg_vbar``
     - Depth-averaged v-velocity
     - ``.true.``
   * - ``&croco_primary_3d_average_fields``
     - ``AVERAGES && SOLVE3D``
     - ``out_avg_u``
     - 3-D u-velocity
     - ``.true.``
   * - 
     - 
     - ``out_avg_v``
     - 3-D v-velocity
     - ``.true.``
   * - ``&croco_primary_tracer_average_fields``
     - ``AVERAGES && SOLVE3D && TRACERS``
     - ``out_avg_tracer``
     - Array of size NT.
     - ``2*.true.``
   * - ``&croco_auxiliary_averages_fields``
     - ``AVERAGES``
     - ``out_avg_bostr``
     - Bottom stress magnitude
     - ``.false.``
   * -
     -
     - ``out_avg_bustr``
     - Bottom xi-stress
     - ``.false.``
   * -
     -
     - ``out_avg_bvstr``
     - Bottom eta-stress
     - ``.false.``
   * -
     -
     - ``out_avg_wstr``
     - Wind stress magnitude
     - ``.false.``
   * -
     -
     - ``out_avg_ustr``
     - Surface xi-stress
     - ``.false.``
   * -
     -
     - ``out_avg_vstr``
     - Surface eta-stress
     - ``.false.``
   * - ``&croco_auxiliary_averages_3d_fields``
     - ``AVERAGES && SOLVE3D``
     - ``out_avg_rho``
     - Density anomaly
     - ``.false.``
   * -
     -
     - ``out_avg_omega``
     - S-coordinate vertical velocity
     - ``.false.``
   * -
     -
     - ``out_avg_w``
     - True vertical velocity
     - ``.false.``
   * -
     -
     - ``out_avg_akv``
     - Vertical viscosity Akv
     - ``.false.``
   * -
     -
     - ``out_avg_z_r``
     - Depth of rho-points z_r
     - ``.false.``
   * -
     -
     - ``out_avg_z_w``
     - Depth of w-points z_w
     - ``.false.``
   * - ``&croco_temperature_averages_fields``
     - ``AVERAGES && SOLVE3D && TEMPERATURE``
     - ``out_avg_akt``
     - Vertical diffusivity for temperature
     - ``.false.``
   * - 
     - 
     - ``out_avg_shflx``
     - Net surface heat flux
     - ``.false.``
   * - 
     - 
     - ``out_avg_shflx_rsw``
     - Shortwave radiation component
     - ``.false.``
   * - ``&croco_salinity_averages_fields``
     - ``AVERAGES && SOLVE3D && SALINITY``
     - ``out_avg_aks``
     - Vertical diffusivity for salinity
     - ``.false.``
   * - 
     - 
     - ``out_avg_swflx``
     - Net surface freshwater flux
     - ``.false.``
   * - ``&croco_bulk_flux_averages_fields``
     - ``AVERAGES && SOLVE3D && BULK_FLUX``
     - ``out_avg_shflx_rlw``
     - Longwave radiation
     - ``.false.``
   * - 
     - 
     - ``out_avg_shflx_lat``
     - Latent heat flux
     - ``.false.``
   * - 
     - 
     - ``out_avg_shflx_sen``
     - Sensible heat flux
     - ``.false.``
   * - ``&croco_bhflux_averages_fields``
     - ``AVERAGES && SOLVE3D && BHFLUX``
     - ``out_avg_bhflx``
     - Bottom hydrothermal heat flux
     - ``.false.``
   * - ``&croco_bwflux_averages_fields``
     - ``AVERAGES && SOLVE3D && BWFLUX && SALINITY``
     - ``out_avg_bwflx``
     - Bottom hydrothermal freshwater flux
     - ``.false.``
   * - ``&croco_bvf_averages_fields``
     - ``AVERAGES && SOLVE3D && (ANA_VMIX || LMD_MIXING || LMD_SKPP || LMD_BKPP || GLS_MIXING)``
     - ``out_avg_bvf``
     - Brunt-Väisälä frequency squared
     - ``.false.``
   * - ``&croco_hbl_averages_fields``
     - ``AVERAGES && SOLVE3D && (LMD_SKPP || GLS_MIXING)``
     - ``out_avg_hbl``
     - Surface boundary layer depth
     - ``.false.``
   * - ``&croco_lmd_bkpp_averages_fields``
     - ``AVERAGES && SOLVE3D && LMD_BKPP``
     - ``out_avg_hbbl``
     - Bottom boundary layer depth
     - ``.false.``
   * - ``&croco_vis_coef_averages_fields``
     - ``AVERAGES && SOLVE3D && VIS_COEF_3D``
     - ``out_avg_visc3d``
     - 3-D horizontal viscosity field
     - ``.false.``
   * - ``&croco_dif_coef_averages_fields``
     - ``AVERAGES && SOLVE3D && DIF_COEF_3D``
     - ``out_avg_diff3d``
     - 3-D horizontal diffusivity field
     - ``.false.``
   * - ``&croco_gls_averages_fields``
     - ``AVERAGES && SOLVE3D && GLS_MIXING``
     - ``out_avg_tke``
     - Turbulent kinetic energy
     - ``.true.``
   * - 
     - 
     - ``out_avg_gls``
     - GLS length-scale variable
     - ``.true.``
   * - 
     - 
     - ``out_avg_lscale``
     - Turbulent length scale
     - ``.true.``
   * - ``&croco_biology_averages_fields``
     - ``AVERAGES && SOLVE3D && BIOLOGY && !PISCES``
     - ``out_avg_hel``
     - Euphotic layer depth
     - ``.false.``
   * - ``&croco_bio_nchlpzd_averages_fields``
     - ``AVERAGES && SOLVE3D && BIO_NChlPZD``
     - ``out_avg_chc``
     - Chlorophyll concentration
     - ``.false.``
   * - 
     - 
     - ``out_avg_u10``
     - 10-m wind speed (for gas exchange)
     - ``.false.``
   * - 
     - 
     - ``out_avg_kvo2``
     - Piston velocity for O2
     - ``.false.``
   * - 
     - 
     - ``out_avg_o2sat``
     - O2 saturation
     - ``.false.``
   * - ``&croco_bio_bioebus_averages_fields``
     - ``AVERAGES && SOLVE3D && BIO_BioEBUS``
     - ``out_avg_aou``
     - Apparent oxygen utilisation
     - ``.false.``
   * - 
     - 
     - ``out_avg_wind10``
     - 10-m wind speed
     - ``.false.``
   * - ``&croco_morphodyn_averages_fields``
     - ``AVERAGES && SOLVE3D && MORPHODYN``
     - ``out_avg_hm``
     - Morphodynamic bed level
     - ``.false.``
   * - ``&croco_abl_averages_fields``
     - ``ABL1D && !XIOS && AVERAGES``
     - ``out_avg_abl_pu_dta``
     - ABL geostrophic u at bottom
     - ``.true.``
   * -
     -
     - ``out_avg_abl_pv_dta``
     - ABL geostrophic v at bottom
     - ``.true.``
   * -
     -
     - ``out_avg_abl_pt_dta``
     - ABL potential temperature at bottom
     - ``.true.``
   * -
     -
     - ``out_avg_abl_pq_dta``
     - ABL specific humidity at bottom
     - ``.true.``
   * -
     -
     - ``out_avg_abl_pgu_dta``
     - ABL zonal pressure gradient
     - ``.true.``
   * -
     -
     - ``out_avg_abl_pgv_dta``
     - ABL meridional pressure gradient
     - ``.true.``
   * -
     -
     - ``out_avg_abl_u_abl``
     - ABL zonal wind
     - ``.true.``
   * -
     -
     - ``out_avg_abl_v_abl``
     - ABL meridional wind
     - ``.true.``
   * -
     -
     - ``out_avg_abl_t_abl``
     - ABL potential temperature
     - ``.true.``
   * -
     -
     - ``out_avg_abl_q_abl``
     - ABL specific humidity
     - ``.true.``
   * -
     -
     - ``out_avg_abl_tke_abl``
     - ABL turbulent kinetic energy
     - ``.true.``
   * -
     -
     - ``out_avg_abl_mxlm_abl``
     - ABL mixing length (master)
     - ``.true.``
   * -
     -
     - ``out_avg_abl_mxld_abl``
     - ABL mixing length (dissipation)
     - ``.true.``
   * -
     -
     - ``out_avg_abl_avm_abl``
     - ABL eddy viscosity
     - ``.true.``
   * -
     -
     - ``out_avg_abl_avt_abl``
     - ABL eddy diffusivity
     - ``.true.``
   * -
     -
     - ``out_avg_abl_ablh_abl``
     - ABL boundary layer height
     - ``.true.``
   * -
     -
     - ``out_avg_abl_zr_abl``
     - ABL cell-centre heights
     - ``.true.``
   * -
     -
     - ``out_avg_abl_zw_abl``
     - ABL cell-edge heights
     - ``.true.``
   * -
     -
     - ``out_avg_abl_Hzr_abl``
     - ABL cell thicknesses at centres
     - ``.true.``
   * -
     -
     - ``out_avg_abl_Hzw_abl``
     - ABL cell thicknesses at edges
     - ``.true.``
   * - ``&croco_surf_average_fields``
     - ``OUTPUTS_SURFACE && !XIOS && AVERAGES``
     - ``out_avg_surf``
     - Write fields to the surface averages file
     - ``.true.``
   * - ``&croco_wci_average_fields``
     - ``MRL_WCI && AVERAGES``
     - ``out_avg_sup``
     - Wave-induced set-up
     - ``.true.``
   * - 
     - 
     - ``out_avg_ust2d``
     - Depth-averaged Stokes drift u
     - ``.true.``
   * - 
     - 
     - ``out_avg_vst2d``
     - Depth-averaged Stokes drift v
     - ``.true.``
   * - ``&croco_wci_average_3d_fields``
     - ``MRL_WCI && AVERAGES && SOLVE3D``
     - ``out_avg_ust``
     - 3-D Stokes drift u
     - ``.true.``
   * -
     -
     - ``out_avg_vst``
     - 3-D Stokes drift v
     - ``.true.``
   * -
     -
     - ``out_avg_wst``
     - 3-D Stokes drift w
     - ``.true.``
   * -
     -
     - ``out_avg_akb``
     - Wave breaking-induced eddy viscosity
     - ``.true.``
   * -
     -
     - ``out_avg_akw``
     - Wave-induced eddy viscosity (full)
     - ``.true.``
   * -
     -
     - ``out_avg_kvf``
     - Vortex-force viscosity
     - ``.true.``
   * -
     -
     - ``out_avg_calp``
     - Wave celerity
     - ``.true.``
   * -
     -
     - ``out_avg_kaps``
     - Wave energy dissipation
     - ``.true.``
   * - ``&croco_wave_average_fields``
     - ``(MRL_WCI || OW_COUPLING) && AVERAGES``
     - ``out_avg_hrm``
     - RMS wave height
     - ``.true.``
   * -
     -
     - ``out_avg_frq``
     - Peak wave frequency
     - ``.true.``
   * -
     -
     - ``out_avg_action``
     - Wave action density
     - ``.true.``
   * -
     -
     - ``out_avg_k_xi``
     - Wavenumber xi-component
     - ``.true.``
   * -
     -
     - ``out_avg_k_eta``
     - Wavenumber eta-component
     - ``.true.``
   * -
     -
     - ``out_avg_eps_b``
     - Wave breaking dissipation
     - ``.true.``
   * -
     -
     - ``out_avg_eps_d``
     - Wave dissipation (bottom friction)
     - ``.true.``
   * -
     -
     - ``out_avg_erol``
     - Wave roller energy
     - ``.true.``
   * -
     -
     - ``out_avg_eps_r``
     - Wave roller dissipation
     - ``.true.``
   * - ``&croco_diag3D_average_fields``
     - ``DIAGNOSTICS_TS && AVERAGES && TRACERS``
     - ``out_avg_dia3D_tracer``
     - Array of size NT.
     - ``2*.true.``
   * - ``&croco_diag2D_average_fields``
     - ``DIAGNOSTICS_TS && AVERAGES && TRACERS && DIAGNOSTICS_TS_MLD``
     - ``out_avg_dia2D_tracer``
     - Array of size NT.
     - ``2*.true.``
   * - ``&croco_diagM_average_fields``
     - ``DIAGNOSTICS_UV && AVERAGES``
     - ``out_avg_diagM_u``
     - Momentum tendency u budget
     - ``.true.``
   * - 
     - 
     - ``out_avg_diagM_v``
     - Momentum tendency v budget
     - ``.true.``
   * - ``&croco_diags_vrt_average_fields``
     - ``DIAGNOSTICS_VRT && AVERAGES``
     - ``out_avg_diags_vrt``
     - Vorticity budget terms
     - ``.true.``
   * - ``&croco_diags_ek_average_fields``
     - ``DIAGNOSTICS_KE && AVERAGES``
     - ``out_avg_diags_ek``
     - Kinetic energy budget terms
     - ``.true.``
   * - ``&croco_diags_pv_average_fields``
     - ``DIAGNOSTICS_PV && TRACERS && AVERAGES``
     - ``out_avg_diags_pv_tracer``
     - Array of size NT.
     - ``2*.true.``
   * - ``&croco_diags_eddy_average_fields``
     - ``DIAGNOSTICS_EDDY && !XIOS && AVERAGES``
     - ``out_avg_diags_eddy``
     - Eddy diagnostics budget terms
     - ``.true.``
   * - ``&croco_diagbioFlux_average_fields``
     - ``DIAGNOSTICS_BIO && AVERAGES``
     - ``out_avg_diagbioFlux``
     - Bio flux diagnostics
     - ``1*.true.``
   * - 
     - 
     - ``out_avg_diagbioVSink``
     - Bio sinking-velocity diagnostics
     - ``1*.true.``
   * - ``&croco_diagbioGasExc_average_fields``
     - ``DIAGNOSTICS_BIO && AVERAGES && (BIO_NChlPZD && OXYGEN || BIO_BioEBUS)``
     - ``out_avg_diagbioGasExc``
     - Gas exchange diagnostics
     - ``1*.true.``
   * - ``&croco_station_fields``
     - ``STATIONS``
     - ``sta_grd``
     - Grid metrics (h, f, pm, pn, angle)
     - ``.true.``
   * - 
     - 
     - ``sta_temp``
     - Temperature
     - ``.true.``
   * - 
     - 
     - ``sta_salt``
     - Salinity
     - ``.true.``
   * - 
     - 
     - ``sta_rho``
     - Density
     - ``.true.``
   * - 
     - 
     - ``sta_vel``
     - Velocity (u, v, w, ubar, vbar)
     - ``.true.``



Execution of croco with a given namelist file 
**********************************************

For running the CROCO model with a specific namelist file, use the 
following command:

::

    ./croco mynamelist.nml

or if you want to use a namelist file located in a specific directory, 
you can specify the path to that file. For example:

::

    ./croco TEST_CASES/river.nml

The paths of the input files given in the namelist are relative to the
directory where CROCO is run, not to the namelist file.

