
Introduction to the Lagrangian module
=====================================

The LAGRANGIAN module performs online tracking of passive particles within
CROCO. It originates from the particle-tracking module of MARS3D, developed at
Ifremer.

Horizontal transport combines advection by CROCO currents with optional
random dispersion based on a prescribed horizontal diffusion coefficient. The
vertical component can be configured independently for each patch as constant
depth, advection only, or advection with turbulent diffusion represented by a
random walk.

Applications range from surface drifters to the three-dimensional transport of
pelagic organisms, including fish eggs and larvae
(:cite:t:`huret2010dispersal`). Simulations requiring bioenergetics, life-cycle
processes, or active fish movement should use the :ref:`FOIL module <foil>`,
which relies on LAGRANGIAN for particle transport.



LAGRANGIAN module architecture
==============================

LAGRANGIAN is coupled online to CROCO without feedback on the hydrodynamic
model. ``lagr_plug_croco`` passes the required CROCO fields to the particle
initialization and update routines through ``lagr_hydro_interface``.

The source files are organized as follows::

    LAGRANGIAN/
    |-- lagr_plug_croco.F90
    |   `-- Interface between CROCO and the LAGRANGIAN routines
    |-- lagr_hydro_interface.F
    |   `-- Provides access to CROCO grid, forcing, and state variables
    |-- lagr_traject3d.F90
    |   `-- Particle advection, turbulent diffusion, and boundary handling
    |-- lagr_trajinitsave.F90
    |   `-- Patch initialization and trajectory output
    |-- lagr_trajectools.F90
    |   `-- Position, coordinate-conversion, and interpolation utilities
    |-- lagr_comtraj.F90
    |   `-- Particle and patch structures and shared variables
    |-- ionc4.F90 and comionc4.F90
    |   `-- NetCDF input and output
    |-- lagr_trajmpi.F90
    |   `-- Particle exchanges and collective MPI operations
    `-- lagr_macros.h
        `-- Preprocessor utilities shared by the source modules

The particle structures and several supporting modules are also used by the
:ref:`FOIL module <foil>`.

.. note::

    LAGRANGIAN supports CROCO's MPI domain decomposition.
    Its spatial and temporal scales are inherited from the CROCO configuration:
    particle transport uses the CROCO computational grid and is updated at the
    CROCO model time step.



Processes represented in LAGRANGIAN
===================================

Three-dimensional particle transport is computed by ``LAGRANGIAN_update`` in
``lagr_traject3d.F90``.

.. _horizontal_move:

Horizontal transport
^^^^^^^^^^^^^^^^^^^^

**Horizontal advection**

The ``avance`` routine advects particles using the CROCO horizontal velocity
field and a second-order Runge--Kutta (RK2) predictor--corrector scheme. Let
:math:`(x(t),y(t))` be the particle coordinates at the current time, and let
:math:`u(t)` and :math:`v(t)` be the interpolated CROCO velocities at that
position. The predicted position is

.. math::

    x^* = x(t) + \Delta t\,\frac{u(t)}{\Delta x(t)},
    \qquad
    y^* = y(t) + \Delta t\,\frac{v(t)}{\Delta y(t)},

where :math:`\Delta x(t)` and :math:`\Delta y(t)` are the local CROCO grid
spacings stored as ``om_r`` and ``on_r``. The velocities :math:`u^*` and
:math:`v^*` and grid spacings :math:`\Delta x^*` and :math:`\Delta y^*` are
then evaluated at the predicted position. This second evaluation accounts for
spatial changes in velocity that are ignored when computing the predictor from
the velocity at the initial position alone. The final RK2 position uses the
average of the velocities at the initial and predicted positions:

.. math::

    x(t+\Delta t) = x(t) + \frac{\Delta t}{2}
    \left(\frac{u(t)}{\Delta x(t)} + \frac{u^*}{\Delta x^*}\right),
    \qquad
    y(t+\Delta t) = y(t) + \frac{\Delta t}{2}
    \left(\frac{v(t)}{\Delta y(t)} + \frac{v^*}{\Delta y^*}\right).

Here, :math:`\Delta t` is the CROCO time step. Division by the local grid
spacing converts velocity in :math:`\mathrm{m\,s^{-1}}` into displacement in
the model's fractional grid coordinates.

**Horizontal diffusion**

An isotropic random displacement can be added using the constant horizontal
diffusion coefficient ``hdiff``. Setting ``hdiff`` to zero disables horizontal
diffusion.

**Boundary handling**

Land boundaries are treated as impermeable walls: a particle attempting to
cross a land boundary is kept on the wet side and its ``flag`` counter is
incremented. A particle reaching the outer boundary of the model domain is
flagged and no longer updated.


.. _vertical_move:

Vertical transport
^^^^^^^^^^^^^^^^^^

The vertical mode is selected for each patch through ``itypevert``:

* ``itypevert = 0``: constant depth, where permitted by the local bathymetry;
* ``itypevert < 0``: vertical advection only;
* ``itypevert > 0``: vertical advection and turbulent diffusion.

No additional biological vertical velocity is currently applied by the
standalone LAGRANGIAN module.

**Vertical advection**

For particles subject to vertical advection (``itypevert != 0``), the vertical
velocity is evaluated after the horizontal displacement. The code uses the
midpoint between the initial and final horizontal positions,
:math:`(x_{\mathrm{mid}},y_{\mathrm{mid}})`, to represent the location of the
particle during the time step.

CROCO uses a dimensionless terrain-following vertical coordinate
:math:`\sigma`, ranging from -1 at the seabed to 0 at the free surface. Unlike
depth :math:`z` in meters, the :math:`\sigma` levels follow the bathymetry and
free-surface variations and may be vertically stretched.

The CROCO vertical volume flux :math:`W` is first divided by the horizontal
cell area to obtain a physical vertical velocity :math:`w_z` in
:math:`\mathrm{m\,s^{-1}}`. It is then converted into the rate of change of the
terrain-following coordinate,

.. math::

    w_{\sigma} = \frac{d\sigma}{dt}
    = w_z\,\frac{\Delta\sigma}{H_z},

where :math:`H_z` is the local layer thickness in meters and
:math:`\Delta\sigma` is the corresponding layer thickness in terrain-following
coordinates. Thus, :math:`w_{\sigma}` has units of :math:`\mathrm{s^{-1}}`.
It is interpolated to the particle position, and the vertical displacement due
to advection is

.. math::

    \Delta\sigma_{\mathrm{adv}}
    = \Delta t\,w_{\sigma}
    (x_{\mathrm{mid}},y_{\mathrm{mid}},\sigma(t)),

where :math:`\Delta t` is the CROCO time step. This advective displacement is
added to the particle's vertical position after the turbulent-diffusion
displacement, when the latter is enabled.

**Vertical diffusion**

When vertical diffusion is enabled, a random walk represents turbulent mixing
from the CROCO vertical eddy diffusivity :math:`K(z)`, expressed in
:math:`\mathrm{m^2\,s^{-1}}`. The code obtains :math:`K` from the CROCO tracer
diffusivity ``Akt``, interpolates it horizontally, and smooths its vertical
profile. The non-naive formulation accounts for vertical gradients in
diffusivity and limits artificial particle accumulation in weakly mixed layers
(:cite:t:`visser1997using`; :cite:t:`ross2004recipe`):

.. math::

    z_{j+1} = z_j + K'(z_j)\,\Delta t_{\mathrm{RW}}
    + R_j\left[
    \frac{2K\!\left(z_j + 0.5 K'(z_j)\Delta t_{\mathrm{RW}}\right)
    \Delta t_{\mathrm{RW}}}{r}
    \right]^{1/2}.

Here, :math:`z_j` is the physical vertical coordinate in meters at random-walk
substep :math:`j`, :math:`\Delta t_{\mathrm{RW}}` is the substep duration set
by ``dtz``, :math:`K'=\partial K/\partial z`, and :math:`R_j=2U_j-1`, where
:math:`U_j` is uniformly distributed between 0 and 1. Thus, :math:`R_j` has
zero mean and variance :math:`r=1/3`.

.. note::

    For numerical stability, the random-walk substep should satisfy

    .. math::

        \Delta t_{\mathrm{RW}}
        \ll \frac{1}{\max_z |K''(z)|}.

    This criterion is not enforced by the code. The value of ``dtz`` must
    therefore be small enough to resolve the vertical structure of
    diffusivity, particularly near the surface and seabed. The code rounds
    :math:`\Delta t/\Delta t_{\mathrm{RW}}` to obtain the number of substeps
    without adjusting their duration; ``dtz`` should therefore divide the
    CROCO time step exactly.

Near the surface and bottom, particles located within a 2 m boundary layer are
redistributed randomly within that layer. The random walk is skipped where the
total water depth is 5 m or less.



Lagrangian parameterisation
===========================

LAGRANGIAN uses hydrodynamic fields provided online by CROCO. Configuration of
the hydrodynamic model is outside the scope of this section.

.. _cppkeys_lag:

CPP keys
^^^^^^^^

The following CPP keys must be defined before compiling CROCO with LAGRANGIAN:

+------------------+----------------------------------------------------------------------+
| CPP options      | Description                                                          |
+------------------+----------------------------------------------------------------------+
| ``CURVGRID``     | Enables curvilinear horizontal coordinates                           |
+------------------+----------------------------------------------------------------------+
| ``SPHERICAL``    | Uses longitude and latitude as horizontal coordinates                |
+------------------+----------------------------------------------------------------------+
| ``USE_CALENDAR`` | Enables calendar-based time management                               |
+------------------+----------------------------------------------------------------------+
| ``LAGRANGIAN``   | Activates particle tracking and its coupling to CROCO                |
+------------------+----------------------------------------------------------------------+

Particle positions are expressed in longitude and latitude, which requires both
``CURVGRID`` and ``SPHERICAL``.

.. warning::

    LAGRANGIAN requires grid and initial files containing the variables needed
    for particle positioning. It is not compatible with all CROCO test cases,
    but is currently operational with ``Benguela_LR``.



Input files
^^^^^^^^^^^

LAGRANGIAN is configured through ``lagrangian_paralag.txt``, which points to a patch
initialization file. Particles are grouped into patches that share release
dates, initial-position settings, vertical-transport options, and an output
file. Several patches can be simulated simultaneously.

**croco.nml**

The path to the main LAGRANGIAN input file is defined in ``croco.nml`` as
follows::

    &croco_lagrangian
        lagrangianname = "LAGRANGIAN_EXAMPLES/lagrangian_paralag.txt"
    /

Relative paths are resolved from the directory in which CROCO is run. Here,
``lagrangian_paralag.txt`` is located in ``LAGRANGIAN_EXAMPLES``.

**lagrangian_paralag.txt**

This file contains four namelists. A complete example is shown below.

::

    &namtraj
        file_patch = 'LAGRANGIAN_EXAMPLES/lagrangian_patch_netcdf3.dat'
        dir_pathout = './output/'
        dtsave_traj = 24.d0
    /
    &namrestart
        lagrangian_restart = .false.
    /
    &namreproducibility
        reproducibility = .false.
    /
    &namtrajadiff
        hadv  = .true.
        dtz         = 3
        hdiff       = 5.0
        transport_min_depth = 5.0
    /

This configuration writes particle positions every 24 h, disables restart and
MPI-independent random draws, enables horizontal transport, uses a 3 s vertical
random-walk substep, and sets horizontal diffusivity to
:math:`5\ \mathrm{m^2\,s^{-1}}`. Resulting positions after hor. transport where
the instantaneous water-column depth is less than 5 m are rejected; the particle
is reset to its previous position.

The namelist parameters are described below:

* ``namtraj`` defines the common input and output settings:

  * ``file_patch``: path to the patch initialization file;
  * ``dir_pathout``: base directory prepended to trajectory output filenames;
  * ``dtsave_traj``: output interval shared by all patches (h).

* ``namrestart`` controls particle restart:

  * ``lagrangian_restart``: when true, restore particles from the last record
    of their NetCDF trajectory files. With FOIL enabled, the biological state
    is restored as well. Restart is supported only for type-3 patches (netcdf).

* ``namreproducibility`` controls random-number generation:

  * ``reproducibility``: when true, random draws depend on the particle
    identifier and model time rather than on MPI rank and processing order.
    This makes stochastic trajectories reproducible across MPI decompositions,
    at some computational cost.

* ``namtrajadiff`` controls particle transport:

  * ``hadv``: enable horizontal advection and diffusion. In some test cases 
    (ex: 1DV) you may prefer not to have hor. transport;
  * ``dtz``: duration of a vertical random-walk substep (s);
  * ``hdiff``: horizontal diffusion coefficient
    (:math:`\mathrm{m^2\,s^{-1}}`), with zero disabling horizontal diffusion;
  * ``transport_min_depth``: minimum instantaneous water-column depth (m)
    allowed at a new position produced by horizontal advection and diffusion.
    If the proposed position is shallower than this threshold, the horizontal
    displacement is rejected and the particle remains at its previous
    position. Set the parameter to zero or a negative value to disable this
    restriction.

.. note::

    When the ``WET_DRY`` CPP key is enabled, ``transport_min_depth`` should be
    set high enough to restrict particles to cells that remain wet throughout
    the wetting and drying cycle. The case of a particle already located in a
    cell that subsequently dries is not currently handled robustly and may
    leave the particle stranded until the cell becomes wet again.

**Patch initialization file**

Each patch block starts with its name followed by its type: 1 for a circle, 2 for a rectangle, or 3
for positions read from NetCDF. A single file may mix the three types. Each
block is preceded by a separator line beginning with at least five asterisks
(``*****``).

All patch formats define:

* ``name_patch``: patch name;
* ``itypepatch``: patch type (1, 2, or 3);
* ``tbegtraj`` and ``tendtraj``: start and end dates of particle transport;
* ``filetrajout``: trajectory output filename, relative to ``dir_pathout``;
* ``nb_part_intro``: number of particles released at each initial position;
    May be useful to test diffusion and decorrelation time scales from a 
    single position;
* ``itypevert``: vertical-transport scheme (0: constant depth, < 0: vertical
  advection only, or > 0: vertical advection and turbulent diffusion).

**Format 1 — Circular patch (itypepatch = 1)**

Circular patches are generated analytically from a center, radius, and depth
range. Example::

    **************************************************************
    patch1                      ,| name_patch
    1                           ,| Patch type (circle)
    2009/01/01 00:00:00         ,| tbegtraj
    2011/12/31 23:59:59         ,| tendtraj
    circle1.nc                  ,| Output trajectory file
    3                           ,| Particles released at each location
    0                           ,| Constant depth (itypevert)
    .true.                      ,| Use CROCO grid indices for the patch center
    90 90                       ,| Center grid indices (i, j)
    20000                       ,| Patch radius (m)
    300                         ,| Approximate release locations per depth
    5 25                        ,| Minimum and maximum release depths (m)
    1                           ,| Vertical spacing between release depths (m)
    **************************************************************

In addition to the common fields, this format defines:

* ``location in indexes``: use CROCO grid indices (``.true.``) or longitude and
  latitude (``.false.``) for the patch center;
* ``center location``: center coordinates in the selected coordinate system;
* ``patch radius``: circle radius (m);
* ``number of particles per level``: approximate number of horizontal release
  locations generated at each depth;
* ``ktachemin`` and ``ktachemax``: minimum and maximum release depths (m,
  positive downward);
* ``kstep_patch``: spacing between release depths (m).

**Format 2 — Rectangular patch (itypepatch = 2)**

Rectangular patches are generated analytically from horizontal boundaries,
horizontal spacing, and a depth range. Example::

    **************************************************************
    patch2                      ,| name_patch
    2                           ,| Patch type (rectangle)
    2009/01/01 00:00:00         ,| tbegtraj
    2011/12/31 23:59:59         ,| tendtraj
    rectvert.nc                 ,| Output trajectory file
    1                           ,| Particles released at each location
    -1                          ,| Vertical advection only (itypevert)
    .true.                      ,| Use CROCO grid indices for the boundaries
    80 100 80 100               ,| Boundary indices (i_min, i_max, j_min, j_max)
    1 1                         ,| Horizontal release spacing (i step, j step)
    1 10                        ,| Minimum and maximum release depths (m)
    1                           ,| Vertical spacing between release depths (m)
    **************************************************************

In addition to the common fields, this format defines:

* ``location in indexes``: use CROCO grid indices (``.true.``) or geographic
  coordinates (``.false.``) for the patch boundaries;
* ``itachemin``, ``itachemax``, ``jtachemin``, and ``jtachemax``: western,
  eastern, southern, and northern boundaries;
* ``istep_patch`` and ``jstep_patch``: spacing between horizontal release
  locations in grid cells;
* ``ktachemin`` and ``ktachemax``: minimum and maximum release depths (m,
  positive downward);
* ``kstep_patch``: spacing between release depths (m).

**Format 3 — NetCDF-based patch (itypepatch = 3)**

This format reads arbitrary initial particle positions from a NetCDF file.
Example::

    **************************************************************
    patch3                          ,| name_patch
    3                               ,| Patch type (NetCDF positions)
    2009/01/01 00:00:00             ,| tbegtraj
    2011/12/31 23:59:59             ,| tendtraj
    PlT2.nc                         ,| Output trajectory file
    1                               ,| Particles released per NetCDF position
    1                               ,| Vertical advection and diffusion (itypevert)
    ./init_position.nc              ,| Input NetCDF file
    **************************************************************

In addition to the common fields, this format defines ``filetrajin``, the path
to the NetCDF file containing initial particle positions. It must contain the
variables ``longitude``, ``latitude``, and ``DEPTH``. ``DEPTH`` is expressed in
meters and is positive downward. A typical structure is::

    dimensions:
    	time = 1 ;
    	traj = 5 ;
    variables:
    	double longitude(time, traj) ;
    		longitude:_FillValue = NaN ;
    	double latitude(time, traj) ;
    		latitude:_FillValue = NaN ;
    	double DEPTH(time, traj) ;
    		DEPTH:_FillValue = NaN ;
    	int64 time(time) ;
    	int64 traj(traj) ;
            time:units = "seconds since 1900-01-01T00:00:00Z" ;

The ``traj`` dimension is the number of positions. If several time records are
present, LAGRANGIAN reads the last one. Particle transport nevertheless starts
at ``tbegtraj``; the time value in ``filetrajin`` does not set the patch release
date.


.. warning::

    When ``lagrangian_restart`` is true, every patch must be of type 3. The
    model stops if a circular or rectangular patch is present in restart mode.



Output file
^^^^^^^^^^^

LAGRANGIAN writes one NetCDF trajectory file per patch. The ``traj`` dimension
is the number of particles in the patch and ``time`` is unlimited. The sizes in
the following example are illustrative::

    netcdf PlT2 {
    dimensions:
    	traj = 24915 ;
    	time = UNLIMITED ; // (366 currently)
    variables:
    	int traj(traj) ;
    		traj:long_name = "traj" ;
    		traj:axis = "X" ;
    	double time(time) ;
    		time:long_name = "time in seconds (UT)" ;
    		time:standard_name = "time" ;
    		time:units = "seconds since 1900-01-01T00:00:00Z" ;
    		time:axis = "T" ;
    		time:time_origin = "01-JAN-1900 00:00:00" ;
    	double latitude(time, traj) ;
    		latitude:long_name = "latitude" ;
    		latitude:units = "degrees_north" ;
    		latitude:_FillValue = -1.7e+38 ;
    	double longitude(time, traj) ;
    		longitude:long_name = "longitude" ;
    		longitude:units = "degrees_east" ;
    		longitude:_FillValue = -1.7e+38 ;
    	double DEPTH(time, traj) ;
    		DEPTH:long_name = "depth" ;
    		DEPTH:units = "m" ;
    		DEPTH:_FillValue = 1.7e+38 ;
    	double TOTAL_DEPTH(time, traj) ;
    		TOTAL_DEPTH:long_name = "Total Depth" ;
    		TOTAL_DEPTH:units = "m" ;
    		TOTAL_DEPTH:_FillValue = 1.7e+38 ;
    	int NUM(time, traj) ;
    		NUM:long_name = "number of the particle" ;
    		NUM:units = "" ;
    		NUM:_FillValue = 0 ;
    	double flag(time, traj) ;
    		flag:long_name = "flag" ;
    		flag:units = "nbr" ;
    		flag:_FillValue = -1.7e+38 ;
    }

where:

* ``DEPTH`` is particle depth in meters, positive downward;
* ``TOTAL_DEPTH`` is the total water-column depth, including free-surface elevation, at
  the particle position;
* ``NUM`` is the persistent particle identifier;
* ``flag`` counts attempted crossings of land boundaries. It is set to the
  missing value when a particle reaches the outer model boundary, after which
  that particle is no longer updated.

Restart from a previous run
^^^^^^^^^^^^^^^^^^^^^^^^^^^

LAGRANGIAN can restart from a previous run with all states variables 
of the trajectories allowing a continuous simulation made of several runs. 
This is useful for long simulations for which you don't have enough time 
allocated on your machine.
A typical 1 year simulation with ~100 000 particles in a realistic 
configuration will typically last 24h, which makes it unavoidable for multi-
year simulations to make save and restart every year.

The first simulation of a series of continuous runs can start with any
type of patch (circle, rectangular or netcdf). Obviously, because after 
the first simulation all particles are spread around, the restart needs 
to be made from a netcdf patch type (type 3), which is logically the 
name of the output file from the previous run. 
The restart is set in the LAGRANGIAN file lagrangian_paralag.txt as described
in :ref:`the LAGRANGIAN input section <lagrangian>`. 

In summary, if you want to do a restart:

* Follow the guidelines on how to :ref:`restart with CROCO <restart_hydro>`
* Set lagrangian_restart = .true. in your lagrangian_paralag.txt input file
* Make or update your new patch file with the name of the 
  input netcdf file containing initial particle positions (filetrajin) set to the
  output trajectory file (filetrajout) of your previous run. It will use its 
  latest time step together with all necessary fields of the netcdf file for a correct 
  restart. 

.. note::

    Restart has not been tested in a large set of configuration yet, so 
    may not be very robust.
    The documentation will be extended in future releases to describe the 
    automatic management of save and restart configurations together 
    with their associated input files. 