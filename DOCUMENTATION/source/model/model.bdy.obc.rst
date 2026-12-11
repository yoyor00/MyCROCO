Initial and open boundary conditions
====================================

Initial conditions
------------------

Every CROCO simulation starts from a given ocean state. This state is read
at the beginning of the run from the NetCDF file declared in the
``&croco_initial`` block of the ``croco.nml`` namelist. There are two ways of
starting the model:

* from an initial file (``croco_ini.nc``), also called a **cold-start**
  file, built outside the model (interpolated from a parent model or a
  reanalysis, or defined analytically);
* from a restart file (``croco_rst.nc``), also called a **hot-start** file,
  written by a previous CROCO run.

The two cases are described below, followed by how to set them up in
``croco.nml``.

Initialization from scratch (*cold-start*)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In a cold-start, the initial file is not produced by CROCO itself: it
comes from an external estimate of the ocean state (a reanalysis, a
climatology or an analytical profile).

As a consequence:

* The state only contains the physical variables at a single time: there
  is no history of the model time stepping.
* The state is not dynamically balanced with the model (grid, bathymetry,
  numerics, forcing). The first days of the simulation therefore include
  an adjustment phase (wave propagation, geostrophic adjustment, ...), and
  this spin-up period must be excluded from the analysis. Its length
  depends on the application, from a few days for a coastal configuration
  forced at its boundaries to several years for the deep ocean.
* This is the usual way to start a new simulation, or the first of a series
  of simulations.


.. _restart_hydro:

Restart from previous run (*hot-start*)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In a restart, the model resumes a simulation from a restart file
``croco_rst.nc`` written by a previous run.

Typical uses:

* splitting a long simulation into several shorter jobs (wall-time limits
  on clusters);
* resuming a run that stopped (machine failure, wall time exceeded).

Since the state comes from the model itself, no new adjustment is needed:
there is no additional spin-up.

About perfect restartability
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The 3D kernel of CROCO uses a multi-level time-stepping
scheme: a leapfrog predictor corrected by an Adams-Moulton step (LF-AM3). To
compute step :math:`n+1`, it uses a centered scheme that needs the two
previous states, :math:`n-1` and :math:`n`:

.. math::

   \phi^{n+1} \approx \phi^{n-1} + 2\,\Delta t \, F(\phi^{n})

Two time levels are therefore needed to advance by one step.

In CROCO, when the initialization file has only one record, the model has
no :math:`n-1` level, so it performs a special forward-Euler first step:

.. math::

   \phi^{1} = \phi^{0} + \Delta t \, F(\phi^{0})

The multi-level scheme then takes over. This forward-Euler first step is
only first-order accurate and does not behave like the regular multi-level
scheme, which introduces a small perturbation.

For an initialization, this does not matter: the initial state is
unbalanced anyway, and the spin-up absorbs this shock.

For a restart, it is more of a problem. The run resumes from state
:math:`n` with a forward-Euler step, whereas a continuous run would have used
the multi-level step with :math:`n-1`. The restarted solution is therefore not
identical to the continuous run: the run is not **perfectly
restartable**.

This is a problem because:

* **The results depend on how the simulation is split into jobs.** The same
  simulation run in one job, or in monthly or yearly chunks, does not give
  the same solution. The job length, a purely technical choice, then changes
  the physical results.
* **Validation and comparison become harder.** It is no longer possible to
  check that two runs give bit-for-bit identical results (e.g. regression
  tests after a code change, or comparison of a sensitivity experiment with
  a reference run). The differences due to the restart then get mixed
  with the differences one actually wants to study.

To avoid this and ensure perfect restartability, CROCO saves by default two
successive records in the restart file, corresponding to levels :math:`n-1`
and :math:`n`. At restart, the second one is read as level :math:`n` and the
first one provides level :math:`n-1`. The multi-level scheme then continues without
a new Euler step, and the restarted run follows the continuous run up to
round-off errors. The corresponding settings are given in
:ref:`ini-recipes`.


Configuration in ``croco.nml``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Reading the initial state: ``&croco_initial``
"""""""""""""""""""""""""""""""""""""""""""""

.. code-block:: fortran

   &croco_initial
     nrrec   = 1
     ininame = "CROCO_FILES/croco_ini.nc"
   /

``nrrec``
    Time index of the record to read from the initial or restart NetCDF
    file.

    * ``nrrec = 1``: the model starts from the first record (usual case for
      an initial file).
    * ``nrrec = X``, with ``X > 0``: the model starts from the ``X``-th time
      record of the file (typically a restart file).
    * ``nrrec = -1``: the model starts from the most recent time record of
      the file. The initialization record is detected automatically.

``ininame``
    Path to the NetCDF file containing the initial state (initial or
    restart file).

Writing the restart file: ``&croco_restart``
""""""""""""""""""""""""""""""""""""""""""""

.. code-block:: fortran

   &croco_restart
     nrst    = 720
     nrpfrst = 0
     rstname = "CROCO_FILES/croco_rst.nc"
   /

``nrst``
    Number of baroclinic time steps between two writes of the restart fields.
    If ``nrst = -1`` (the default), it is forced to the number of time steps
    of the current run, so that a restart file is written only once, at the
    end of the simulation.

``nrpfrst``
    Restart file cycling switch:

    * ``-1``: overwrite the same record every ``nrst`` time steps
      (single-record file),
    * ``0``: store all restart records in one file,
    * ``X > 0``: store ``X`` records per file, then open a new numbered file.

``rstname``
    Path of the restart output file.


.. _ini-recipes:

Recipes
"""""""

**Cold-start**, from an initial file

A cold-start only needs **one record**, read in ``&croco_initial``:

.. code-block:: fortran

   &croco_initial
     nrrec   = 1
     ininame = "CROCO_FILES/croco_ini.nc"
   /

The first time step is then a forward-Euler step.

**Perfect restart (hot-start)**, from two successive records of a restart
file

*1. In the run that produces the restart file*, ``&croco_restart``:

.. code-block:: fortran

   &croco_restart
     nrst    = 720
     nrpfrst = 0
     rstname = "CROCO_FILES/croco_rst.nc"
   /

Every ``nrst`` time steps, CROCO writes **two successive records**, one time
step apart, at levels :math:`n-1` and :math:`n`. With ``nrpfrst = 0`` all the
records are kept in the same file, with ``nrpfrst = 2`` each file contain
2 records, so the file(s) holds pairs of records:

.. note::

   With the default ``nrst = -1``, this happens only once, at the end of the
   run: ``nrst`` is then forced to the number of time steps of the current
   run. Set ``nrst`` to a positive value, as above, to also write
   intermediate restart files during the run.

.. code-block:: text

   record   1       2     |   3       4     |   5       6     | ...
   level   n-1      n     |  n-1      n     |  n-1      n     |
           ---- 1st pair --- ---- 2nd pair --- ---- 3rd pair ---

.. warning::

   With ``nrpfrst = -1``, the same single record is overwritten each time, so
   the file only holds level :math:`n`. A perfect restart is then not
   possible, and the run restarts with a forward-Euler step.

*2. In the restarted run*, ``&croco_initial``:

.. code-block:: fortran

   &croco_initial
     nrrec   = 2
     ininame = "CROCO_FILES/croco_rst.nc"
   /

``nrrec`` must point to the **second record of a pair** (level :math:`n`),
so it must be **even**: ``2``, ``4``, ``6``, ``8``, ... CROCO reads record
``nrrec`` as level :math:`n` and record ``nrrec-1`` as level :math:`n-1`. The
multi-level time stepping then continues without a new Euler step. In
practice, ``nrrec = -1`` (the last record of the file, which is always the
second of a pair) is usually the most convenient choice.

CROCO checks that the two records are one time step ``dt`` apart. If they
are not (e.g. odd ``nrrec``, or a file with a single record), it falls back
to a forward-Euler start, without stopping the run.

.. list-table::
   :header-rows: 1
   :widths: 30 23 24

   * -
     - Cold-start
     - Perfect restart
   * - File
     - ``croco_ini.nc``
     - ``croco_rst.nc``
   * - Records used
     - 1
     - 2 successive ones (:math:`n-1`, :math:`n`)
   * - First step
     - Forward Euler
     - Regular scheme
   * - Identical to the continuous run
     - --
     - Yes (up to round-off errors)
   * - ``nrpfrst`` (previous run)
     - --
     - ``0``
   * - ``nrrec``
     - ``1``
     - even: ``2``, ``4``, ``6``, ... or ``-1``


Open boundary conditions
------------------------

If a lateral boundary faces the open ocean, robust open boundary conditions (OBCs) 
are needed :cite:p:`marchesiello_open_2001`. Forcing of tracer and baroclinic 
flow is applied via an adaptive radiation condition, which helps perturbations 
to leave the domain with only a small effect on the interior solution. The same 
method can be applied to the depth-averaged flow, but (for tidal forcing in 
particular) we generally prefer the incoming characteristic of the shallow water 
system as in Flather-type conditions :cite:p:`marchesiello_open_2001,blayo_revisiting_2005`. 
This allows long-wave data to be forced in while those generated inside the domain 
can leave it, guaranteeing the quasi-conservation of mass and energy across 
the open boundary. A sponge layer is added near the open boundaries to limit small-scale 
effects and ease the transition between the interior solution and the boundary data. 
The boundary data can be applied only at the boundary (see BRY strategy below) or in 
a nudging layer (CLIMATOLOGY strategy).

This set of OBCs is given as default if no other choice is made. They have performed 
well in most applications, from the deep ocean to the coastal areas. For details, 
refer to :cite:t:`marchesiello_open_2001` and :cite:t:`blayo_revisiting_2005`.

OBC
~~~

**Related CPP options:**

=============== ===============================================
OBC_EAST        Open eastern boundary
OBC_WEST        Open western boundary
OBC_SOUTH       Open southern boundary
OBC_NORTH       Open northern boundary
=============== ===============================================

**Related CPP options:**

=============== =====================================================================
OBC_M2SPECIFIED Activate specified OBCs for barotropic velocities
OBC_M2CHARACT   Activate OBCs from characteristic methods for
                barotropic velocities (default)
OBC_M2ORLANSKI  Activate radiative OBCs for barotropic velocities
OBC_VOLCONS     Enforce mass conservation at open boundaries 
                (with OBC_M2ORLANSKI)

OBC_M3SPECIFIED Activate specified OBCs for baroclinic velocities
OBC_M3ORLANSKI  Activate radiative OBCs for baroclinic velocities (default)
OBC_TSPECIFIED  Activate specified OBCs for tracers
OBC_TORLANSKI   Activate radiative OBCs for tracers (default)
OBC_TUPWIND     Activate upwind OBCs for tracers
=============== =====================================================================

For non-tidal forcing, the combination of OBC_M2ORLANSKI and OBC_VOLCONS often 
provides the best performance in terms of transparency of barotropic flow at 
the open boundaries. However, OBC_M2CHARACT is nearly as good and also provides 
the best conditions for tidal forcing. It is, therefore, set as default in cppdefs_dev.h.

*Preselected options (in cppdefs_dev.h but set your own choice in cppdefs.h if needed):*
::

# undef  OBC_M2SPECIFIED 
# define OBC_M2CHARACT 
# undef  OBC_M2ORLANSKI 
# ifdef OBC_M2ORLANSKI 
#  define OBC_VOLCONS 
# endif 
# define OBC_M3ORLANSKI 
# define OBC_TORLANSKI 
# undef  OBC_M3SPECIFIED 
# undef  OBC_TSPECIFIED


Sponge Layer
~~~~~~~~~~~~

Whenever ``SPONGE`` is active, ``cppdefs_dev.h`` automatically turns on 
``SPONGE_GRID``, ``SPONGE_DIF2`` and ``SPONGE_VIS2`` 
(and ``SPONGE_SED`` if ``SEDIMENT`` is also defined), unless
``SPONGE_GRID`` has been explicitly disabled with ``NO_SPONGE_GRID``.

In the sponge layer, viscosity and diffusivity are always set to the maximum
value allowed by the CFL stability condition at each grid point
(:math:`0.01/(pm \cdot pn \cdot dt)`), tapered with a cosine shape function
from that maximum at the open boundary down to zero at the inner edge of the
layer. ``SPONGE_GRID`` only controls how the **width** of that layer (in
number of grid points) is set:

- ``SPONGE_GRID`` defined (default): fixed width of 10 grid points, whatever
  the actual horizontal resolution.
- ``SPONGE_GRID`` undefined: the width is read from ``x_sponge``, in the
  ``&croco_sponge`` block of ``croco.nml``, and converted from meters to
  grid points using the resolution at the domain corner, so this option is
  best suited to quasi-uniform grids:

::

  &croco_sponge
    x_sponge = 0.0
  /

``x_sponge`` is the thickness of the sponge/nudging layer [m]
(``0`` disables the sponge).

**Related CPP options:**

=============== ==========================================================
SPONGE          Activate enhanced viscosity/diffusivity in a layer near
                lateral open boundaries.
SPONGE_GRID     Set the sponge width to a fixed number of grid points,
                regardless of resolution (default; else read from
                ``x_sponge``, see above).
SPONGE_DIF2     Sponge on tracers (default)
SPONGE_VIS2     Sponge on momentum (default)
SPONGE_SED      Sponge on sediment (default, if SEDIMENT is defined)
=============== ==========================================================

Nudging layers
~~~~~~~~~~~~~~

The nudging layer has the same extension as the sponge layer. In nudging layers, 
tracer and momentum fields are nudged towards climatological values at a time 
scale Tau_out (possibly different for momentum and tracers) that is given in 
the ``&croco_nudging`` block of ``croco.nml``:

::

  &croco_nudging
    tauT_in  = 1.0
    tauT_out = 360.0
    tauM_in  = 3.0
    tauM_out = 360.0
  /

The ``tau*`` values are in days. ``tauT`` are for tracers and ``tauM`` for
momentum; ``*_in`` apply to inflow and ``*_out`` to outflow conditions.

**Related CPP options:**

=============== ==========================================================
ZNUDGING        Activate nudging layer for sea level
M2NUDGING       Activate nudging layer for barotropic velocities
M3NUDGING       Activate nudging layer for baroclinic velocities
TNUDGING        Activate nudging layer for tracers
ROBUST_DIAG     Activate nudging over the whole domain
=============== ==========================================================


Lateral forcing
~~~~~~~~~~~~~~~

CLIMATOLOGY strategy
""""""""""""""""""""
**Related CPP options:**

=============== ==========================================================
CLIMATOLOGY     | Activate processing of 2D/3D data (climatological or 
                | simulation/reanalysis) used as forcing 
                |  at the open boundary points +  nudging layers
ZCLIMATOLOGY    Activate processing of sea level
M2CLIMATOLOGY   Activate processing of barotropic velocities
M3CLIMATOLOGY   Activate processing of baroclinic velocities
TCLIMATOLOGY    Activate processing of tracers
=============== ==========================================================

The climatology file is given in the ``&croco_climatology`` block of
``croco.nml`` (not read when the corresponding ``ANA_*`` keys are used):

::

  &croco_climatology
    clmname = "CROCO_FILES/croco_clm.nc"
  /


BRY strategy
""""""""""""
FRC_BRY is useful for inter-annual forcing on high-resolution 
domains. FRC_BRY is compatible with CLIMATOLOGY and can 
still be used for nudging layers.

**Related CPP options:**

=============== ==========================================================
FRC_BRY         | Activate processing of 1D/2D data used as forcing
                | at open boundary points, strictly
Z_FRC_BRY       Activate open boundary forcing for sea level
M2_FRC_BRY      Activate open boundary forcing for barotropic velocities
M3_FRC_BRY      Activate open boundary forcing for baroclinic velocities
T_FRC_BRY       Activate open boundary forcing for tracers
=============== ==========================================================

The boundary file is given in the ``&croco_boundary`` block of ``croco.nml``
(read when ``FRC_BRY`` is defined and ``ANA_BRY`` is not):

::

  &croco_boundary
    bry_file = "CROCO_FILES/croco_bry.nc"
  /


*Preselected options (cppdefs.h):*
::

# define CLIMATOLOGY 
# ifdef CLIMATOLOGY 
#  define ZCLIMATOLOGY 
#  define M2CLIMATOLOGY 
#  define M3CLIMATOLOGY 
#  define TCLIMATOLOGY
#  define ZNUDGING
#  define M2NUDGING
#  define M3NUDGING
#  define TNUDGING
#  undef ROBUST_DIAG
# endif 
# undef FRC_BRY 
# ifdef FRC_BRY 
#  define Z_FRC_BRY 
#  define M2_FRC_BRY 
#  define M3_FRC_BRY 
#  define T_FRC_BRY 
# endif
