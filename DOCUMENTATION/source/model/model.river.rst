.. _rivers:

Rivers
======

This section describes how to configure rivers in CROCO, done in the
``croco.nml`` namelist file, in the ``&croco_psource_xxx`` blocks. You can choose where the river
enters the grid, how to supply the discharge and concentrations, and the vertical distribution
of the point source outflow. See the :ref:`point source namelist parameters <psource-namelist>`
for the parameter definitions.

The behaviour of rivers via the croco.nml namelist remains the same as when croco.in was used, 
but particular care has been taken to explain this behaviour in more detail here.

At the moment, you cannot choose different injection techniques for different rivers; the same
technique applies to all rivers.

**Related CPP options:**


====================== ==========================================================================
PSOURCE                Activate point sources (rivers)
PSOURCE_MASS           | or Apply point source as volume vertical influx at rho point
                       | instead of a flux through u,v interfaces
PSOURCE_NCFILE         Read variable river transports in a NetCDF file
PSOURCE_NCFILE_TS      Read variable river transport and concentration in NetCDF file
====================== ==========================================================================

Two independent choices control how a river is injected:

- **where** the flow enters the grid: **PSOURCE** (through a u/v cell face) or
  **PSOURCE_MASS** (as a vertical influx at a rho-point cell center). These two are
  mutually exclusive;
- **how** the flow rate (and, with tracers, the concentrations) is supplied: constant,
  from the namelist, or time-varying, read from a NetCDF file.

Either way, ``psource_Isrc`` , ``psource_Jsrc`` keep meaning "u/v-face" or "rho-cell" according 
to whichever of **PSOURCE** or **PSOURCE_MASS** is active.

.. note::

    **Vertical distribution:**  The default injection shape is exponential (``EXP_SHAPE``).
    A uniform shape (``CST_SHAPE``) is also available. Both are hardcoded (commented/uncommented)
    in subroutine *ana_psource* in `analytical.F`, and are not set from ``cppdefs.h`` or the namelist.


.. note::

    A river channel narrower than the grid resolution can be represented with
    **REDUC_SECTION**, a grid-file option described in
    :ref:`Sub-grid channel section <reduc_section>`.


Choose where the river enters the grid: PSOURCE or PSOURCE_MASS
------------------------------------------------------------------------

When using **PSOURCE**, Isrc and Jsrc refer to the i,j indices of the u-face or v-face the 
flow crosses - NOT the i,j index of the rho cell it flows into. The i,j values must follow 
CROCO Fortran numbering convention for the appropriate u-point or v-point on the CROCO 
staggered grid.

This numbering convention is shown in the figure below 
(courtesy of the ROMS-RUTGERS team) for flow crossing a u-face
into a cell from either the left or the right. This makes it more obvious why the index 
of the u-face must be specified, because to give the i,j indices of the receiving 
rho-cell would be ambiguous.

The u-face or v-face should be a land/sea mask boundary (i.e. a coastline). If the cell 
face is placed wholly in the land you get nothing because there is no wet cell for the 
flow to enter. If the face is in the middle of open water you have a situation where the 
flow at that cell face computed by the advection algorithm is *replaced*, not augmented, 
by the source.

It is very easy to misconfigure source/sink locations so caution and careful checking is 
required.

.. image:: figures/river_riverposition.jpg
	:scale: 75 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/river_riverposition.svg
   :scale: 75 %

When using **PSOURCE_MASS**,  Isrc and Jsrc refer to the i,j index of the rho cell it flows into. 
In this case there is no need to be along land/sea boundary


Choose how to supply the discharge and concentrations
-----------------------------------------------------

In addition to these CPP keys, you can choose how to supply the discharge and tracers 
concentrations by adding new options. The table below summarizes the options you can choose 
in the namelist. 

.. list-table::
   :header-rows: 1
   :widths: 26 20 27 27

   * - Configuration
     - NetCDF-related CPP key
     - Discharge (``Qbar``)
     - Tracer concentrations
   * - Constant discharge and concentrations
     - None
     - ``psource_Qbar`` in ``&croco_psource_data``
     - ``psource_Tsrc0`` in ``&croco_psource_tracer``
   * - NetCDF discharge and constant concentrations
     - ``PSOURCE_NCFILE``
     - NetCDF file specified in ``&croco_psource_ncfile_data``
     - ``psource_Tsrc0`` in ``&croco_psource_tracer``
   * - NetCDF discharge and concentrations
     - ``PSOURCE_NCFILE_TS``
     - Same NetCDF file
     - NetCDF tracer series. See :ref:`river-tracer-concentrations` for fallback rules.

For cell-centered injection with a NetCDF discharge, keep ``PSOURCE_MASS``
enabled together with the appropriate NetCDF key.

An example of runoff file with **PSOURCE_NCFILE** is given below (this file can be created 
using the croco_tools or croco_pytools preprocessing toolbox) 

::

  netcdf croco_runoff {
  dimensions:
  qbar_time = 28193 ;
  n_qbar = 9 ;
  runoffname_StrLen = 30 ;
  two = 2 ;
  temp_src_time = 10690 ;
  salt_src_time = 10690 ;
  variables:
  double qbar_time(qbar_time) ;
    qbar_time:long_name = "runoff time" ;
    qbar_time:units = "days" ;
    qbar_time:cycle_length = 0. ;
    qbar_time:long_units = "days since 1900-01-01" ;
  char runoff_name(n_qbar, runoffname_StrLen) ;
    runoff_name:long_name = "runoff name" ;
  double runoff_position(n_qbar, two) ;
    runoff_position:long_name = "position of the runoff (by line) in the CROCO grid" ;
  double runoff_direction(n_qbar, two) ;
    runoff_direction:long_name = "direction/sense of the runoff (by line) in the CROCO grid" ;
  double Qbar(n_qbar, qbar_time) ;
    Qbar:long_name = "runoff discharge" ;
    Qbar:units = "m3.s-1" ;
  double temp_src_time(temp_src_time) ;
    temp_src_time:cycle_length = 0. ;
    temp_src_time:long_units = "days since 1900-01-01" ;
  double salt_src_time(salt_src_time) ;
    salt_src_time:cycle_length = 0. ;
    salt_src_time:long_units = "days since 1900-01-01" ;
  double temp_src(n_qbar, temp_src_time) ;
    temp_src:long_name = "runoff temperature" ;
    temp_src:units = "Degrees Celsius" ;
  double salt_src(n_qbar, temp_src_time) ;
    salt_src:long_name = "runoff salinity" ;
    salt_src:units = "psu" ;
                } 



Meaning of ``psource_qbardir`` with PSOURCE_NCFILE (PSOURCE or PSOURCE_MASS)
-----------------------------------------------------------------------------

With **PSOURCE_NCFILE**, each source still has a ``psource_qbardir`` (+1 or -1), but its
meaning differs between **PSOURCE** and **PSOURCE_MASS**:

- For **PSOURCE**, it gives the sign of the runoff relative to ``Dsrc`` (the u/v-face
  crossing direction), as shown below:

  .. image:: figures/river_dsrc_qbardir.png
     :width: 50%

  ..
     IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

  .. image:: figures/river_dsrc_qbardir.svg
     :width: 50%

  .. warning::

      The cell FROM which the flowrate comes MUST be masked (land).

- For **PSOURCE_MASS**, there is no face to cross, so the diagram above doesn't apply —
  ``psource_qbardir`` just flips whether the volume at that rho-cell (``Isrc``/``Jsrc``)
  acts as a source or a sink.

.. _river-tracer-concentrations:

How to impose tracer concentrations and fallback rules
-------------------------------------------------------

For each source and each tracer (arrays of size ``psource_Nsrc`` x ``NT``), two independent
questions decide the concentration used in the river water:

1. **Is a concentration imposed at all?** Controlled by ``psource_Lsrc(is,itrc)``.
2. **If so, which value is used?** Decided by a priority order, described below, that
   only applies with **PSOURCE_NCFILE** or **PSOURCE_NCFILE_TS**.

Step 1: impose a concentration, or use the upwind value — ``psource_Lsrc``
*****************************************************************************

- ``psource_Lsrc(is,itrc) = .true.`` imposes a concentration on the river water for that
  tracer, applied in the advective flux. The value imposed follows the priority order
  described in Step 2 below.
- ``psource_Lsrc(is,itrc) = .false.`` — the default if left unset in the namelist — imposes
  no concentration; the flux instead takes the **upwind ocean value**:

  - with **PSOURCE** (flux through a u/v-face), the concentration of whichever of the two
    neighboring cells is wet;
  - with **PSOURCE_MASS** (volume influx at a rho-point), the concentration already in the
    receiving cell.

  In both cases, ``psource_Tsrc0`` is ignored.

.. warning::

    With **PSOURCE**, ``psource_Lsrc = .false.`` is only handled cleanly when the u/v-face
    is a real land/sea mask boundary, i.e. exactly one of the two neighboring cells is
    masked.

Step 2: priority order when ``psource_Lsrc`` is ``.true.``
****************************************************************

With **PSOURCE_NCFILE** or **PSOURCE_NCFILE_TS**, the discharge is read from a NetCDF file,
and the imposed concentration of tracer '<name>' is then resolved in this order:

1. the **time-varying concentration in the NetCDF file**, if its time coordinate
   ``<name>_src_time`` is present. The series itself must then be named ``<name>_src``; if
   the time coordinate is present but the series is missing, CROCO reports an error and
   stops.

2. otherwise, **``psource_Tsrc0``** from ``&croco_psource_tracer`` in the namelist — except
   for tracers that have a predefined analytical fallback (see table below), where CROCO
   replaces it with that fallback value instead.

Analytical fallbacks available for tracer concentrations
*********************************************************

The analytical fallbacks are defined in ``ana_psource_tile`` in
``OCEAN/analytical.F``. They depend on the tracer and are configured for specific combinations of CPP keys.


.. list-table::
   :header-rows: 1
   :widths: 20 35 45

   * - Tracer or model
     - CPP keys active
     - Analytical fallback
   * - Temperature
     - ``TEMPERATURE``
     - 5 °C
   * - Salinity
     - ``SALINITY``
     - 2 PSU
   * - Passive tracer
     - ``PASSIVE_TRACER``
     - 1
   * - Nitrate (NO3)
     - ``BIOLOGY``
     - Formula using the river temperature with ``TEMPERATURE``, or
       25 °C as the formula input when ``TEMPERATURE`` is disabled.
   * - PISCES tracers
     - ``BIOLOGY`` and ``PISCES``
     - Tracer-specific defaults. The full model adds defaults when
       ``key_pisces_npzd`` is disabled. The ligand and quota options add
       defaults with ``key_ligand`` and ``key_pisces_quota``, respectively.
   * - NChlPZD
     - ``BIOLOGY`` and ``BIO_NChlPZD``
     - Model-specific defaults.
   * - N2ChlPZD2
     - ``BIOLOGY`` and ``BIO_N2ChlPZD2``
     - Model-specific defaults.
   * - BioEBUS
     - ``BIOLOGY`` and ``BIO_BioEBUS``
     - Model-specific defaults, including an additional default for
       nitrous oxide with ``NITROUS_OXIDE``.

For a tracer not covered by any active CPP key in this table, step 2 simply uses
``psource_Tsrc0`` as given in the namelist (this is the case for SUBSTANCE CPP key).

Example
********

In this example, two rivers and two tracers (temperature and salinity) are configured as follows in
``&croco_psource_tracer``:

.. code-block:: fortran

  &croco_psource_tracer
    psource_Lsrc(1,1) = .true.      ! River #1, tracer #1 (temperature)
    psource_Lsrc(1,2) = .true.      ! River #1, tracer #2 (salinity)
    psource_Lsrc(2,1) = .true.      ! River #2, tracer #1 (temperature)
    psource_Lsrc(2,2) = .false.      ! River #2, tracer #2 (salinity)
    psource_Tsrc0(1,1) = 18.   ! River #1, tracer #1 (temperature)
    psource_Tsrc0(2,1) = 20.   ! River #2, tracer #1 (temperature)
    psource_Tsrc0(1,2) = 5.   ! River #1, tracer #2 (salinity)
    psource_Tsrc0(2,2) = 5.   ! River #2, tracer #2 (salinity)
  /

Assume the NetCDF runoff file supplies a time-varying series for temperature only (both
rivers); salinity has no such series. Then:

- **River #1 and #2, temperature** — ``psource_Lsrc = .true.`` and the NetCDF series is
  available: it is used directly, and ``psource_Tsrc0`` is ignored for both rivers
  (Step 2, priority 1).
- **River #1, salinity** — ``psource_Lsrc(1,2) = .true.``, but no NetCDF series is
  available, so CROCO falls back to ``psource_Tsrc0``; since salinity has a predefined
  analytical fallback (2 PSU, see table above), that value is used instead of the
  ``psource_Tsrc0(1,2) = 5.`` given in the namelist (Step 2, priority 2).
- **River #2, salinity** — ``psource_Lsrc(2,2) = .false.``: no concentration is imposed,
  the flux takes the upwind ocean value instead, and ``psource_Tsrc0(2,2)`` is ignored
  (Step 1).

.. warning::

    With **PSOURCE_NCFILE** / **PSOURCE_NCFILE_TS**, the order of the rivers in the NetCDF
    file (dimension ``n_qbar``) MUST match the order of the sources given in the namelist
    (``psource_Isrc``, ``psource_Jsrc``, ...). Tracer fields are matched by variable name
    (``temp_src``, ``salt_src``, ``no3_src``, ...), not by position.

