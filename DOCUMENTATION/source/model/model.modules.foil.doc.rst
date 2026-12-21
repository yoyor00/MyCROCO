Introduction to the FOIL module
===============================

FOIL (Fish Online IBM-Lagrangian) is a mechanistic, individual-based model
designed to investigate fish population dynamics under environmental
constraints. It is implemented in Fortran and integrated into the CROCO ocean
modeling system within a Lagrangian framework.

FOIL can simulate the transport of early life stages and other passive marine
organisms by relying on the CROCO :ref:`LAGRANGIAN module <lagrangian>`. It
can also represent complete fish life cycles and population dynamics over multiple
generations. Growth, maturation, reproduction, and starvation mortality are
described by a Dynamic Energy Budget (DEB) model, while a dedicated movement
component represents the active displacement of non-passive fish stages.

FOIL has been specifically developed and parameterized for European anchovy
(*Engraulis encrasicolus*) and European sardine (*Sardina pilchardus*)
populations in the Bay of Biscay. Adapting it to other species or regions will
therefore require users to review and, where necessary, revise the biological
equations and parameter values.


.. figure:: figures/foil/figure_FOIL.png
    :width: 20cm
    :align: center
    :alt: Main components and environmental forcing of the FOIL model

    Main components and environmental forcing of the FOIL model.

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/foil/figure_FOIL_opt.png
   :width: 20cm
   :align: center
   :alt: Main components and environmental forcing of the FOIL model

The individual-based model (IBM) describes life-history trajectories in time
and three-dimensional space. Each numerical particle represents a group of
individuals that share the same properties, following a super-individual
approach. Population abundance changes through reproduction and mortality, and
population-level dynamics emerge from interactions among individuals and
between individuals and their environment (:cite:t:`bueno2020integration`;
:cite:t:`menuphd`).

The DEB component is based on the bioenergetic theory developed by
:cite:t:`DEB_Kooijman`. It describes ontogenetic changes in four state
variables: reserve, structure, maturity, and the reproduction buffer. These
variables determine individual growth, maturation, reproduction, and
starvation mortality. The current parameterization was calibrated for European
anchovy and European sardine in the Bay of Biscay
(:cite:t:`gatti2017comparing`).

The DEB component requires temperature and food availability as environmental
forcing, while the :ref:`LAGRANGIAN component <lagrangian>` uses CROCO velocity
fields to transport passive stages (eggs and larvae).

.. note::

    A standalone version of FOIL can also be run outside of CROCO. 
    In that case, FOIL is a zero-dimensional (0-D) configuration, 
    in which forcing variables (Temp, Food) are spatially averaged over the study domain. 
    FOIL online with CROCO can also be forced by outputs of a biogeochemical model
    (if not available online in your configuration), that have to be provided 
    as :ref:`2D-fields <foodoffline>`.


FOIL module architecture
========================

FOIL is connected to CROCO through ``foil_plug_croco`` and organized into the
following source files::

    FOIL/
    |-- foil_plug_croco.F90
    |   `-- Interface between CROCO and the FOIL initialization and update routines
    |-- foil_hydro_interface.F
    |   `-- Provides access to CROCO grid, forcing, and state variables
    |-- foil_ibm.F90
    |   `-- Main initialization, life-cycle update, reproduction, mortality,
    |       and output routines
    |-- foil_debmodel.F90
    |   `-- DEB bioenergetics, species parameters, and food forcing
    |-- foil_ibmmove.F90
    |   `-- Juvenile and adult horizontal movement
    `-- foil_ibmtools.F90
        `-- Biological, interpolation, vertical-behavior, and fishing utilities

FOIL also relies on components shared with the
:ref:`LAGRANGIAN module <lagrangian>`:

* ``lagr_comtraj`` defines the particle and patch structures and their shared
  variables;
* ``lagr_trajinitsave`` initializes patches and manages the common trajectory
  files;
* ``lagr_traject3d`` computes particle advection and turbulent diffusion;
* ``lagr_trajectools`` provides particle-position and interpolation utilities;
* ``ionc4`` handles NetCDF input and output;
* ``lagr_trajmpi`` handles MPI particle exchanges and collective operations.

.. note::

    FOIL supports CROCO's MPI domain decomposition.



Processes represented in FOIL
=============================

FOIL represents six life stages, each associated with specific processes:

* **Stage 1 — egg:** development and buoyancy;
* **Stage 2 — yolk-sac larva:** development and simple growth;
* **Stage 3 — first-feeding larva:** DEB growth and maturation;
* **Stage 4 — migrating larva:** DEB growth and maturation, and diel vertical
  migration;
* **Stage 5 — juvenile:** DEB growth and maturation, temperature exposure based
  on seasonal and diel depth ranges, and horizontal movement;
* **Stage 6 — adult:** DEB growth and reproduction, temperature exposure based
  on seasonal and diel depth ranges, and horizontal movement.

At the population level, abundance changes through reproduction and mortality.


The Super-Individual framework
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Simulating every fish in a population is computationally impractical. FOIL
therefore uses a super-individual approach, in which each particle represents
``N`` individuals sharing the same state variables and trajectory. The value of
``N`` is defined through reproduction and decreases with mortality.

The number of particles must balance spatial and trait representativity against
computational cost.


Inter-individual variability
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

FOIL combines two sources of inter-individual variability intended to
approximate phenotypic plasticity and genetic variability. Plastic variability
emerges from environmental exposure: individuals born at different times and
locations experience different conditions and therefore follow different
life-history trajectories, even within the same annual cohort.

Variability with a potential genetic basis is approximated by assigning each
new particle a dimensionless DEB zoom factor, :math:`z`
(:cite:t:`DEB_Kooijman`). This factor represents body-size scaling relative to
the calibrated reference individual. FOIL draws

.. math::

   z \sim \mathcal{N}\left(\mu=1,\,\sigma=\frac{0.2}{3}\right),

so that approximately 99.7% of values lie between 0.8 and 1.2. The same factor
scales the assimilation parameter :math:`p_{Am}` linearly and the maturity
thresholds :math:`H_b`, :math:`H_j`, and :math:`H_p` cubically. Using a single
scaling factor preserves relationships among calibrated DEB parameters while
allowing individual life-history trajectories to differ. This approach does
not explicitly represent genetic inheritance or reaction norms, but provides
proxies for their effects on individual variability.


Bioenergetics (``foil_debmodel.F90``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The ``foil_debmodel`` module implements the DEB formulation described by
:cite:t:`DEB_Kooijman` and its adaptations for anchovy and sardine
(:cite:t:`gatti2017comparing`; :cite:t:`huret2019variation`;
:cite:t:`bueno2020integration`; :cite:t:`menu2023testing`).

DEB theory describes how assimilated energy is stored in reserve and mobilized
to meet metabolic demands. A fraction :math:`\kappa` of mobilized energy is
allocated to somatic maintenance and structural growth; the remaining fraction
supports maturity maintenance and maturation before puberty, or reproduction
after puberty. FOIL tracks four main DEB state variables: reserve, structure,
maturity, and the reproduction buffer. An additional gamete buffer represents
energy allocated to batch production.

FOIL uses a simplified larval acceleration factor, ``cor_l``, which increases
from ``lfactor`` at first feeding to 1 at the end of the larval acceleration
period. Unlike the standard DEB ``abj`` formulation, this correction is applied
to assimilation only and does not scale energy conductance.

FOIL includes additional reallocations when current mobilization cannot cover
maintenance. If the somatic growth flux becomes negative, :math:`p_{M2}` draws
energy from the reproduction buffer. During the spawning season, if this is
still insufficient, :math:`p_{M3}` can draw energy from the gamete buffer. These
successive emergency fluxes prioritize maintenance before starvation mortality
is applied.


Density-dependence
^^^^^^^^^^^^^^^^^^

Density dependence is represented as competition for food following
:cite:t:`menuphd`. In the standard DEB formulation, the Holling type-II
functional response is

.. math::

   f = \frac{X}{X + X_K},

where :math:`X` is food concentration and :math:`X_K` is the half-saturation
constant. FOIL adds a Beddington-DeAngelis competition term:

.. math::

   f_i = \frac{X}{X + X_K + \dfrac{B_V}{b_K W_{V,i}^{\gamma}}},

where :math:`B_V` is the total structural biomass of feeding stages,
:math:`W_{V,i}` is the structural mass of individual :math:`i`, :math:`b_K` is
a species-specific coefficient controlling the overall intensity of
competition, and :math:`\gamma` controls how this intensity scales with
individual structural mass. Competition is therefore strongest for small
individuals and decreases through ontogeny. By reducing food intake, it affects
growth and can indirectly increase starvation mortality.

Structural biomass is used instead of total biomass to avoid fluctuations
caused by seasonal changes in reserves and reproduction buffers.

.. note::

    The current implementation uses one total structural biomass per species
    over the entire model domain; competition is not spatialized. The
    ``density_dependent`` setting is currently read from ``foil_parafoil.txt`` but is
    not used to switch this process on or off. Density dependence is applied
    when spatially varying food is used (``F_Fix = .false.``). Its coefficients
    were calibrated for the MANGA configuration and must be reviewed for other
    regions or model setups.


The transport of early life stages (Lagrangian module of CROCO)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Early life stages are transported by the CROCO
:ref:`LAGRANGIAN module <lagrangian>`. Horizontal displacement combines
current-driven advection and optional random dispersion
(see :ref:`Lagrangian horizontal displacement <horizontal_move>`). Vertical
transport can include hydrodynamic advection and turbulent diffusion through a
random walk, depending on the selected ``itypevert`` value
(see :ref:`Lagrangian vertical displacement <vertical_move>`).

FOIL adds stage-specific biological vertical velocities. Initial egg density is
parameterized from surface-water density following :cite:t:`huret2016eggs`, and
is updated during development using species-specific polynomial relationships,
calibrated on PELGAS experiments following :cite:t:`ospina2012`. The resulting
buoyancy determines egg vertical movement.

Stage-4 larvae perform diel vertical migration between the surface at night and
a fixed daytime depth, based on observations from PELGAS surveys.

If ``itypevert`` is set to 0, then there won't be any vertical advection 
nor diffusion but the vertical position will still be modified depending 
on the stage and its specific vertical buoyancy behaviour. If you start from 
the juvenile or adult stages then you should logically set ``itypevert`` to 0
in the patch file.


Fish movement (juveniles and adults; ``foil_ibmmove`` module)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Juvenile and adult movement is constrained by spatial probability maps derived
from acoustic surveys and stratified by fish length and season
(:ref:`probadistrib.nc <probadistrib_file>`). Two seasonal maps are used. They
represent average observed distributions and currently include no interannual
variability.

.. note::

    Earlier versions of FOIL tested mechanistic movement rules driven by
    environmental cues. These rules reproduced some seasonal spawning
    migrations, but were not sufficiently robust to represent year-round fish
    behavior. Future developments will investigate how to integrate such
    mechanistic processes into the current probabilistic framework.

At each movement attempt, the ``foil_ibmmove`` module applies a Metropolis algorithm.
For a fish of length class :math:`l` located in cell :math:`i`:

* one of the four neighboring cells, :math:`j`, is selected at random;
* the move is accepted if :math:`P(j,l) \geq P(i,l)`;
* if the destination cell is less favorable, a random number :math:`u` is drawn
  uniformly between 0 and 1. The move is accepted if
  :math:`u < P(j,l)/P(i,l)`; otherwise, the particle remains in its current cell.

Allowing occasional moves toward less favorable cells prevents particles from
becoming trapped in local high-probability areas and allows them to cross
lower-probability zones. This individual movement rule makes the simulated
population converge toward the selected size- and season-dependent probability
distribution.


.. figure:: figures/foil/Metropolis_3.png
    :width: 10cm
    :align: center
    :alt: Illustration of active movement for juvenile and adult fish

    Illustration of active movement for juvenile and adult fish.

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/foil/Metropolis_3.svg
   :width: 10cm
   :align: center
   :alt: Illustration of active movement for juvenile and adult fish

After an accepted move, the particle is placed randomly within the destination
cell. Movement attempts are scheduled according to fish length and the CROCO
grid metric, assuming a cruising speed of 1.5 body lengths per second. A
proposed destination is accepted only if its instantaneous water-column depth
is at least ``active_move_min_depth``; otherwise, the fish remains at its
current position. This depth restriction can be disabled by setting the
parameter to zero or a negative value.

.. warning::

    ``NaN`` values in the ``Probability`` variable define cells outside the
    active-movement distribution domain. A movement attempt toward a neighboring
    ``NaN`` cell is rejected. If the probability in the fish's current cell is
    ``NaN`` when active movement is evaluated, for example because the fish
    entered that cell during an earlier passive-drift stage, FOIL removes the
    represented individuals from the population: ``flag`` is set to the missing
    value and ``NUMBER`` is set to zero. The particle is consequently skipped by
    subsequent biological updates.

    This removal is performed only when active horizontal movement is enabled
    and ``foil_ibmmove`` is called for a juvenile or adult. The probability mask must
    contain actual IEEE ``NaN`` values. A finite numeric ``_FillValue`` is not
    recognized as missing by this test and may produce unintended movement.


Reproduction
^^^^^^^^^^^^

The DEB module determines individual fecundity, spawning seasons, and batch
production. Spawned eggs are accumulated by species and grid cell during the
numerical spawning interval ``dt_spawn`` configured in
:ref:`foil_parafoil.txt <parafoil_file>`.

Creating one particle per egg would be computationally impossible. FOIL
therefore aggregates the eggs into a target number of new super-individuals. For
species :math:`s`, the target number created at each spawning event is

.. math::

   N_{\mathrm{target},s} = \operatorname{round}\left(
   N_{\max}\frac{\Delta t_{\mathrm{spawn}}/24}{D_s}\right),

where :math:`N_{\max}` is ``max_part``, :math:`\Delta t_{\mathrm{spawn}}` is
``dt_spawn`` in hours, and :math:`D_s` is the spawning-season duration in days.
The current implementation uses :math:`D_s=138` for anchovy and :math:`D_s=122`
for sardine.

The target controls how many particles are created over the entire domain. These
particles are then distributed among grid cells in proportion to the number of
eggs accumulated locally. If :math:`\mathrm{Eggs}_{i,s}` is the number of eggs
of species :math:`s` in cell :math:`i`, the particle quota for that cell is

.. math::

   q_{i,s} = N_{\mathrm{target},s}
   \frac{\mathrm{Eggs}_{i,s}}{\sum_k \mathrm{Eggs}_{k,s}}.

Here, :math:`k` indexes all grid cells containing eggs of species :math:`s` over
the model domain; the denominator is therefore the total number of eggs of that
species accumulated during the spawning interval.

Each cell first receives :math:`\lfloor q_{i,s}\rfloor` particles. The remaining
particles are assigned to the cells with the largest fractional remainders,
:math:`q_{i,s}-\lfloor q_{i,s}\rfloor`. If :math:`n_{i,s}` is the resulting
integer number of particles in each cell, this procedure ensures that

.. math::

   \sum_i n_{i,s} = N_{\mathrm{target},s}.

This spatial allocation determines the number of particles in each cell, but not
their individual abundance. All particles created for the same species during a
given spawning event receive the same abundance, regardless of their cell:

.. math::

   N_{\mathrm{SI},s} =
   \frac{\sum_k \mathrm{Eggs}_{k,s}}{N_{\mathrm{target},s}}.

This conserves the total number of eggs at the domain scale. Because an integer
number of particles is assigned to each cell, the number represented locally is
only an approximation of the number of eggs in that cell. Particles created at
different spawning events may have different abundances.

New particles are placed randomly within their assigned horizontal cell and
between 0 and 20 m depth. A separate offspring patch and NetCDF output file are
created for each species and year.

.. note::

    ``dt_spawn`` controls the temporal aggregation of eggs, while ``max_part``
    controls the approximate number of particles per annual cohort. The
    hard-coded spawning-season durations must be reviewed when adapting FOIL to
    other species or configurations.


Mortality
^^^^^^^^^

Mortality is applied to the abundance of each super-individual, allowing losses
to depend on individual traits. FOIL represents background natural mortality,
DEB starvation mortality, and fishing mortality.

Background natural mortality decreases with individual length:

.. math::

   Z_{M,i} = Z_a + (Z_e-Z_a)
   \exp\left[-z_l\left(L_i-L_{\mathrm{egg}}\right)\right],

where :math:`Z_e` is the daily egg mortality rate, :math:`Z_a` is the
asymptotic adult mortality rate, :math:`z_l` controls the decrease with length,
:math:`L_i` is individual length, and :math:`L_{\mathrm{egg}}` is egg length.
The current implementation sets :math:`Z_a=0` for both species.

At each model time step, abundance is updated as

.. math::

   N_i(t+\Delta t) = N_i(t)
   \exp\left(-Z_{M,i}\frac{\Delta t}{86400}\right),

where :math:`\Delta t` is expressed in seconds and :math:`Z_{M,i}` in
:math:`\mathrm{d}^{-1}`.

Starvation mortality is triggered when an individual cannot cover somatic or
maturity maintenance from its available DEB energy buffers. The
``frac_deb_death`` option determines whether a fixed fraction of the abundance
or the entire super-individual is removed.

Fishing mortality is applied when ``fish_mort = .true.``. The selected
``fishing_strategy`` determines whether mortality comes from prescribed
historical, evaluation, or control-rule rates (``historical``, ``F_eval``, or
``HCR``) or from monthly catch time series distributed across the exploitable
biomass (``Catch``). The latter includes size selectivity and excludes age-0
fish.

For rate-based fishing strategies, the abundance update follows the same
exponential form as background mortality, using the fishing rate :math:`Z_{F,i}`.

.. note::

    Fishing is currently applied at the scale of the full model domain and is
    not spatialized.



FOIL parameterisation
=====================

CPP keys
^^^^^^^^

The following CPP keys must be defined before compiling CROCO with FOIL:

+------------------+----------------------------------------------------------------------+
| CPP options      | Description                                                          |
+------------------+----------------------------------------------------------------------+
| ``CURVGRID``     | Enables curvilinear horizontal coordinates                           |
+------------------+----------------------------------------------------------------------+
| ``SPHERICAL``    | Uses longitude and latitude as horizontal coordinates                |
+------------------+----------------------------------------------------------------------+
| ``LAGRANGIAN``   | Activates the particle-tracking framework used by FOIL               |
+------------------+----------------------------------------------------------------------+
| ``FOIL``         | Activates FOIL biological processes and their coupling with CROCO    |
+------------------+----------------------------------------------------------------------+

FOIL particle positions are expressed in longitude and latitude, which requires
both ``CURVGRID`` and ``SPHERICAL``.

.. warning::

    FOIL has the same constraints as the :ref:`LAGRANGIAN module <lagrangian>`
    regarding the grid and initial files (see
    :ref:`cppkeys lagrangian <cppkeys_lag>`). It is not
    compatible with all CROCO test cases, but is currently operational with
    ``Benguela_LR``.

FOIL relies on the :ref:`LAGRANGIAN module <lagrangian>` for particle transport;
both ``LAGRANGIAN`` and ``FOIL`` must therefore be defined for a FOIL run.


Input files
^^^^^^^^^^^

As in the :ref:`LAGRANGIAN module <lagrangian>`, particles are grouped into
patches. Particles within a patch share its configuration, including the
release period, species, initial biological state, and output settings. Each
patch is written into a separate netcdf file.

FOIL uses two complementary configuration files. The LAGRANGIAN file defines
patch initialization, transport, restart, reproducibility, and trajectory
output. The FOIL file, ``foil_parafoil.txt``, defines biological processes and points
to the species parameter files. Their paths are specified in ``croco.nml``.



**croco.nml**

The paths to the LAGRANGIAN and FOIL input files are defined in ``croco.nml`` as
follows:

::

    &croco_lagrangian
        lagrangianname = "foil_paralag.txt"
    /

    &croco_foil
        foilname = "foil_parafoil.txt"
    /

Relative paths are resolved from the directory in which CROCO is run.

.. _parafoil_file:

**foil_parafoil.txt**

This file contains four namelists. A shortened example is shown below.

::

     &namibmmove
        w_max = 0.0
        alpha_w = 0.8
        adult_move = .true.
        active_move_min_depth = 5.0 /
    :
     &namibmpop
        repro             = .true.
        dt_spawn          = 24
        max_part          = 1500
        fish_mort         = .true.
        fishing_strategy  = 'Catch'
        multiplier_tac    = 0.8
        density_dependent = .false. /
    :
     &namibmdeb
        debuse          =.true.
        F_Fix           = .true.
        ffix            = 0.8
        file_food       = '../FOIL_EXAMPLES/food_file.nc'
        frac_deb_death  = .false. /
    :
     &namibmfiles
        fileanchovy = '../FOIL_EXAMPLES/foil_parameters_anchovy.txt'
        filesardine = '../FOIL_EXAMPLES/foil_parameters_sardine.txt' /

Patch initialization and restart are configured in the LAGRANGIAN file described
in :ref:`the LAGRANGIAN input section <lagrangian>`. The species files referenced
here contain the species-specific IBM, forcing, mortality, fishing, density-
dependence, and DEB parameters.

The four namelists are described below.

* ``namibmmove`` contains movement parameters:

  * ``w_max``: nominal maximum vertical swimming speed (m s\ :sup:`-1`);
  * ``alpha_w``: convergence factor used to calculate swimming velocity toward
    the target depth;
  * ``adult_move``: enable probabilistic horizontal movement of juveniles and
    adults;
  * ``active_move_min_depth``: minimum instantaneous water-column depth (m)
    allowed in a destination cell proposed by active juvenile or adult
    movement. A move into shallower water is rejected. Set the parameter to
    zero or a negative value to disable this restriction.

.. note::

    When the ``WET_DRY`` CPP key is enabled, ``active_move_min_depth`` and the
    LAGRANGIAN ``transport_min_depth`` parameter should be set high enough to
    restrict particles to cells that remain wet throughout the wetting and
    drying cycle. The case of a particle already located in a cell that
    subsequently dries is not currently handled robustly and may leave the
    particle stranded until the cell becomes wet again.


* ``namibmpop`` controls population dynamics and fishing:

  * ``repro``: enable reproduction;
  * ``dt_spawn``: interval between spawning events (h);
  * ``max_part``: maximum number of particles in each offspring patch;
  * ``fish_mort``: enable fishing mortality;
  * ``fishing_strategy``: select ``historical``, ``HCR``, ``Catch``, or
    ``F_eval`` (values are case-sensitive);
  * ``multiplier_tac``: intended scaling factor for total allowable catch;
    currently read but not applied by the active code;
  * ``density_dependent``: intended switch for density-dependent larval
    mortality; currently read but not used by the active code.



* ``namibmdeb`` configures the DEB model and its food forcing:

  * ``debuse``: enable DEB bioenergetics and the full life cycle; if false,
    particles retain the simpler drifting-larvae behavior;
  * ``F_Fix``: use the constant functional response ``ffix``; if false, food
    availability is calculated from ``file_food``;
  * ``ffix``: constant functional response, :math:`f=X/(X+K)`;
  * ``file_food``: NetCDF file containing :ref:`zooplankton fields <foodoffline>` 
    when not available online, i.e. without a biogeochemical model coupled 
    to CROCO in your configuration;
  * ``frac_deb_death``: remove only a fraction of a super-individual when DEB
    starvation occurs; if false, remove the entire particle.



* ``namibmfiles`` provides the species parameter files:

  * ``fileanchovy`` and ``filesardine``: complete parameter files for anchovy
    and sardine, including their forcing-file paths.



**foil_patch.dat**

This file defines the initial FOIL patches and their biological states. It uses
the :ref:`LAGRANGIAN patch formats <lagrangian>`, with additional fields for
fish biology. Each block starts with its name followed by its patch type, and a single file may mix
circular, rectangular, and NetCDF-based patches. Each particle represents a
super-individual rather than a single fish.

::

    ****************************************************
    name_patch                          ,| Patch name
    3                                   ,| Patch type (NetCDF positions)
    2009/04/01 00:00:00                 ,| tbegtraj
    2015/04/01 00:00:00                 ,| tendtraj
    anchovy_output.nc                   ,| filetrajout
    1                                   ,| nb_part_intro
    1                                   ,| itypevert
    ../FOIL_EXAMPLES/init_position_anchovy.nc  ,| filetrajin
    anchovy                             ,| species	
    6                                   ,| stage 
    12.13                               ,| size (cm)
    148387.688684                       ,| super
    1025.0                              ,| density
    305                                 ,| age
    1                                   ,| age class (age at adult stage, 1 to 4 for anc)
    12026.0                             ,| H
    20625.0                             ,| E
    7548.4                              ,| R
    0.0                                 ,| Gam
    ****************************************************

The fields are:

* ``Patch name``: patch name
* ``itypepatch``: patch type (1: circle, 2: rectangle, or 3: NetCDF positions)
* ``tbegtraj``: patch initialization date (start of the trajectory)
* ``tendtraj``: trajectory end date
* ``filetrajout``: output trajectory file
* ``nb_part_intro``: number of particles released at each initial position
* ``itypevert``: initial vertical-movement scheme:

  * 0: constant depth (no vertical advection or turbulent diffusion)
  * < 0: vertical advection only
  * > 0: vertical advection and turbulent diffusion using a random walk

* for a type-3 patch, ``filetrajin``: input NetCDF file containing initial
  particle positions

* ``species``: species name (``anchovy`` or ``sardine``)
* ``stage``: developmental stage at initialization:

  * 1: eggs
  * 2--4: larvae
  * 5: juvenile
  * 6: adult

* ``size``: individual length (cm)
* ``super``: number of individuals represented by each particle
* ``density``: individual density
* ``age``: individual age (d)
* ``age class``: individual age class
* ``H``: maturity energy (J)
* ``E``: reserve energy (J)
* ``R``: reproduction-buffer energy (J)
* ``Gam``: gamete-buffer energy (J)


.. note::

    Several patches with different initial conditions can be defined in the
    same file. Each patch block must be preceded by a separator line beginning
    with at least five asterisks (``*****``), as in the example above.


**foil_parameters_anchovy.txt and foil_parameters_sardine.txt**

Separate files define the anchovy and sardine biological parameters and
external forcing. Their
default values come from DEB-IBM calibrations for the Bay of Biscay
(:cite:t:`gatti2017comparing`,
:cite:t:`huret2019variation`, :cite:t:`menu2023testing`).
The files contain seven namelists. ``deb_para`` contains species-specific DEB
parameters, whereas ``deb_fixed_param`` contains parameters shared by the
current formulations.

::

     &ibm_species
        duration_ibm = xxx /
    :
     &ibm_external_forcing
        catch            = 'catch_species.txt'
        fileprobadistrib = 'probadistrib_species.nc'
        nbSizeClass      = 36
        sizemin          = 3.5 /
    :
     &ibm_mortality
        Z0      = xxx
        Ze      = xxx
        z_decay = xxx /
    :
     &ibm_fishing
        alpha_sel = xxx
        beta_sel  = xxx /
    :
     &ibm_density_dependency
        gamma     = xxx
        K_biomass = xxx /
    :
     &deb_para
        pAm     = xxx
        pMi     = xxx
        EG      = xxx
        vc      = xxx
        kap     = xxx
        Kx      = xxx
        Hp      = xxx
        TA      = xxx
        K       = xxx
        shapeb  = xxx
        lfactor = xxx
        E0      = xxx
        Rfbatch = xxx
        SF      = xxx /
    :    
     &deb_fixed_param
        kj      = 0.048
        Hb      = 0.09
        Hj      = 30.0
        T1      = 293.0
        TAL     = 30000.0
        TL      = 281.0
        shape   = 0.2
        d_V     = 0.106
        rho_V   = 20100.0
        rho_E   = 31332.0
        rho_R   = 24937.0
        rho_Gam = 23880.0
        Kr      = 0.95
        Sizeb   = 0.40
        Lj      = 4.0
        TR      = 286.0
        E_i     = 0.110
        R_i     = 0.0/

with:

* ``ibm_species``

  * ``duration_ibm``: maximum lifespan (d)

* ``ibm_external_forcing``

  * ``catch``: monthly catch file
  * ``fileprobadistrib``: NetCDF spatial-probability file
  * ``nbSizeClass``: number of fish-length classes in that file
  * ``sizemin``: minimum represented fish length (cm)

* ``ibm_mortality``

  * ``Z0``: asymptotic natural-mortality rate at large body size (d-1)
  * ``Ze``: natural-mortality rate at egg size (d-1)
  * ``z_decay``: exponential length-dependence coefficient (cm-1)

* ``ibm_fishing``

  * ``alpha_sel``: slope of the logistic size-selectivity curve (cm-1)
  * ``beta_sel``: length at 50% fishing selectivity (cm)

* ``ibm_density_dependency``

  * ``gamma``: exponent controlling the individual-mass effect
  * ``K_biomass``: structural-biomass scaling coefficient

* ``deb_para``

  * ``pAm``: maximum surface-area-specific assimilation rate (J cm-2 d-1)
  * ``pMi``: volume-specific somatic maintenance cost (J cm-3 d-1)
  * ``EG``: volume-specific cost of structural growth (J cm-3)
  * ``vc``: energy conductance (cm d-1)
  * ``kap``: fraction of mobilized energy allocated to somatic maintenance and
    growth (dimensionless)
  * ``Kx``: assimilation efficiency (dimensionless); currently stored for each
    particle but not used by the active DEB equations
  * ``Hp``: maturity threshold at puberty (J; Nisbet, 2012)
  * ``TA``: Arrhenius temperature controlling metabolic-rate correction (K)
  * ``K``: half-saturation constant for food limitation (mg C m-3)
  * ``shapeb``: shape coefficient at birth, after correction for larval
    shrinkage (dimensionless structural length / physical length)
  * ``lfactor``: minimum larval acceleration correction applied to assimilation
    (dimensionless)
  * ``E0``: energy content of one egg (J egg-1)
  * ``Rfbatch``: relative batch fecundity (eggs g-1 body mass)
  * ``SF``: reference batch-spawning frequency (d-1)

* ``deb_fixed_param``

  * ``kj``: maturity-maintenance rate coefficient (d-1); currently read but not
    used by the active DEB equations
  * ``Hb``: maturity threshold at birth/first feeding (J; Nisbet, 2012)
  * ``Hj``: maturity threshold at metamorphosis (J)
  * ``T1``: reference temperature for metabolic rates (K)
  * ``TAL``: low-temperature Arrhenius parameter (K); currently read but unused
  * ``TL``: lower boundary of the tolerance range (K); currently read but unused
  * ``shape``: post-larval shape coefficient (dimensionless structural length /
    physical length)
  * ``d_V``: structural dry-mass density (g cm-3)
  * ``rho_V``: energy density of structural dry mass (J g-1)
  * ``rho_E``: energy density of reserve dry mass (J g-1)
  * ``rho_R``: energy density of reproduction-buffer dry mass (J g-1)
  * ``rho_Gam``: energy density of gamete dry mass (J g-1)
  * ``Kr``: fraction of reproduction-buffer energy transferred to gametes
    (dimensionless)
  * ``Sizeb``: physical length at birth/first feeding (cm)
  * ``Lj``: physical length at the end of larval acceleration (cm)
  * ``TR``: spawning-onset temperature (K); currently read but unused
  * ``E_i``: initial reserve energy assigned to an egg (J)
  * ``R_i``: initial reproduction-buffer energy assigned to an egg (J)


.. _foodoffline:

**food.nc**

This NetCDF file contains zooplankton field as carbon concentration. A typical structure is::

    dimensions:
	    time = 31 ;
	    latitude = 168 ;
	    longitude = 180 ;
    variables:
	    double time(time) ;
		  string time:standard_name = "time" ;
		  string time:long_name = "Time" ;
		  string time:units = "seconds since 1970-01-01 00:00:00" ;
		  string time:calendar = "gregorian" ;
		  string time:axis = "T" ;
	  float latitude(latitude) ;
		  string latitude:standard_name = "latitude" ;
		  string latitude:long_name = "Latitude" ;
		  string latitude:units = "degrees_north" ;
		  string latitude:unit_long = "Degrees North" ;
		  string latitude:axis = "Y" ;
	  float longitude(longitude) ;
		  string longitude:standard_name = "longitude" ;
		  string longitude:long_name = "Longitude" ;
		  string longitude:units = "degrees_east" ;
		  string longitude:unit_long = "Degrees East" ;
		  string longitude:axis = "X" ;
	  float zooc(time, latitude, longitude) ;
		  string zooc:units = "mgC.m-3" ;
		  zooc:_FillValue = NaNf ;
		  string zooc:standard_name = "mass_content_of_zooplankton_expressed_as_carbon_in_sea_water" ;
		  string zooc:long_name = "Mass content of zooplankton expressed as carbon in sea water" ;

The dimensions are:

    * ``time``: any frequency, will be interpolated in between;
    * ``latitude`` and ``longitude``: need to be sae dimension as CROCO, so usually interpolated on CROCO grid before use.


.. _probadistrib_file:

**probadistrib.nc**

These NetCDF files contain species- and size-dependent spatial probability maps
used to guide juvenile and adult movement. A typical structure is::

    dimensions:
    	classe = 36 ;
    	eta_rho = 623 ;
    	xi_rho = 821 ;
    	time = 2 ;
    variables:
    	double classe(classe) ;
    		classe:_FillValue = NaN ;
    		classe:units = "cm" ;
    	double longitude(eta_rho, xi_rho) ;
    		longitude:_FillValue = NaN ;
    	double latitude(eta_rho, xi_rho) ;
    		latitude:_FillValue = NaN ;
    	double Probability(time, classe, eta_rho, xi_rho) ;
    		Probability:_FillValue = NaN ;
    	int64 time(time) ;

The dimensions are:

    * ``time``: season;
    * ``classe``: number of fish-length class;
    * ``eta_rho`` and ``xi_rho``: CROCO horizontal-grid dimensions.

The variables are:

    * ``time(time)``: seasonal index (1 for February--July and 2 for
      August--January);
    * ``classe(classe)``: represented fish lengths (cm);
    * ``longitude(eta_rho, xi_rho)`` and
      ``latitude(eta_rho, xi_rho)``: grid coordinates;
    * ``Probability(time, classe, eta_rho, xi_rho)``: spatial probabilities.




**catch_species.txt**

These text files contain monthly catches for the stock over the full model
domain. Each row represents one year and contains twelve monthly values.
 
.. note::
    Catch forcing is not currently spatialized.




Output files
^^^^^^^^^^^^

FOIL writes one NetCDF trajectory file per patch. The sizes below are only
illustrative; the ``traj`` dimension depends on the maximum number of particles
in the patch, and ``time`` is unlimited. The file has the following structure:

::

    netcdf anchovy_output {
    // global attributes:
        :run_id = "RUN_YYYYMMDD_HHMMSS_counter" ;
    dimensions:
    	traj = 24915 ;
    	time = UNLIMITED ; // (335 currently)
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
    	float latitude(time, traj) ;
    		latitude:long_name = "latitude" ;
    		latitude:units = "degrees_north" ;
    		latitude:_FillValue = -1.7e+38f ;
    	float longitude(time, traj) ;
    		longitude:long_name = "longitude" ;
    		longitude:units = "degrees_east" ;
    		longitude:_FillValue = -1.7e+38f ;
    	float DEPTH(time, traj) ;
    		DEPTH:long_name = "depth as immersion" ;
    		DEPTH:units = "m" ;
    		DEPTH:_FillValue = 1.7e+38f ;
    	float TOTAL_DEPTH(time, traj) ;
    		TOTAL_DEPTH:long_name = "Total Depth" ;
    		TOTAL_DEPTH:units = "m" ;
    		TOTAL_DEPTH:_FillValue = 1.7e+38f ;
    	int NUM(time, traj) ;
    		NUM:long_name = "number of the particle" ;
    		NUM:units = "" ;
    		NUM:_FillValue = 0 ;
    	float flag(time, traj) ;
    		flag:long_name = "flag" ;
    		flag:units = "nbr" ;
    		flag:_FillValue = -1.7e+38f ;
    	float TEMP(time, traj) ;
    		TEMP:long_name = "temperature" ;
    		TEMP:units = "degrees_Celsius" ;
    		TEMP:_FillValue = -1.7e+38f ;
    	float SIZE(time, traj) ;
    		SIZE:long_name = "Size" ;
    		SIZE:units = "Centimeters" ;
    		SIZE:_FillValue = -1.7e+38f ;
    	int STAGE(time, traj) ;
    		STAGE:long_name = "Stage" ;
    		STAGE:units = "" ;
    		STAGE:_FillValue = -1 ;
    	float NUMBER(time, traj) ;
    		NUMBER:long_name = "Number of individuals" ;
    		NUMBER:units = "Number" ;
    		NUMBER:_FillValue = -1.7e+38f ;
    	float DENSITY(time, traj) ;
    		DENSITY:long_name = "Density" ;
    		DENSITY:units = "sigma" ;
    		DENSITY:_FillValue = -1.7e+38f ;
    	float DRATE(time, traj) ;
    		DRATE:long_name = "Development rate of egg or larva" ;
    		DRATE:units = "" ;
    		DRATE:_FillValue = -1.7e+38f ;
	    float DAYBIRTH(time, traj) ;
    		DAYBIRTH:long_name = "Date of birth" ;
    		DAYBIRTH:units = "" ;
    		DAYBIRTH:_FillValue = -1.7e+38f ;
    	int AGE(time, traj) ;
    		AGE:long_name = "Age in days" ;
    		AGE:units = "" ;
    		AGE:_FillValue = -1 ;
	    int AGECLASS(time, traj) ;
    		AGECLASS:long_name = "Age in year of fish" ;
    		AGECLASS:units = "" ;
    		AGECLASS:_FillValue = -1 ;
      int HMOVE(time, traj) ;
        HMOVE:long_name = "Absolute model hour of the previous fish movement" ;
        HMOVE:units = "model hour" ;
        HMOVE:_FillValue = -1 ;
    	float FOOD(time, traj) ;
    		FOOD:long_name = "food" ;
    		FOOD:units = "mg/m3" ;
    		FOOD:_FillValue = -1.7e+38f ;
    	float F(time, traj) ;
    		F:long_name = "f" ;
    		F:units = "" ;
    		F:_FillValue = -1.7e+38f ;
    	float EDEB(time, traj) ;
    		EDEB:long_name = "Energy" ;
    		EDEB:units = "Joules" ;
    		EDEB:_FillValue = -1.7e+38f ;
    	float HDEB(time, traj) ;
    		HDEB:long_name = "Maturity" ;
    		HDEB:units = "Joules" ;
    		HDEB:_FillValue = -1.7e+38f ;
    	float RDEB(time, traj) ;
    		RDEB:long_name = "Repro" ;
    		RDEB:units = "Joules" ;
    		RDEB:_FillValue = -1.7e+38f ;
    	float GAM(time, traj) ;
    		GAM:long_name = "Energy gametes" ;
    		GAM:units = "Joules" ;
    		GAM:_FillValue = -1.7e+38f ;
    	float WEIGHT(time, traj) ;
    		WEIGHT:long_name = "weight" ;
    		WEIGHT:units = "g" ;
    		WEIGHT:_FillValue = -1.7e+38f ;
	    float NEGGS(time, traj) ;
    		NEGGS:long_name = "Number of eggs" ;
    		NEGGS:units = "Number" ;
    		NEGGS:_FillValue = -1.7e+38f ;
      float NEGGS_TOT(time, traj) ;
        NEGGS_TOT:long_name = "Cumulative number of spawned eggs" ;
        NEGGS_TOT:units = "Number" ;
        NEGGS_TOT:_FillValue = -1.7e+38f ;
	    int YEARSPAWN(time, traj) ;
    		YEARSPAWN:long_name = "Year authorised to spawn" ;
    		YEARSPAWN:units = "" ;
    		YEARSPAWN:_FillValue = 0 ;
	    int DAYSPAWN(time, traj) ;
    		DAYSPAWN:long_name = "Julian day start spawning" ;
    		DAYSPAWN:units = "" ;
    		DAYSPAWN:_FillValue = 0 ;
	    int DAYJUV(time, traj) ;
    		DAYJUV:long_name = "Julien day at metamorphosis" ;
    		DAYJUV:units = "" ;
    		DAYJUV:_FillValue = 0 ;
	    int SEASON(time, traj) ;
        SEASON:long_name = "Whether within spawning season" ;
        SEASON:_FillValue = -1 ;
	    int NBATCH(time, traj) ;
        NBATCH:long_name = "Cumulative number of spawned batches" ;
        NBATCH:_FillValue = -1 ;
	    float ZOOM(time, traj) ;
		    ZOOM:long_name = "Zoom value" ;
		    ZOOM:units = "" ;
		    ZOOM:_FillValue = -1.7e+38f ;
	    float DENSPAWN(time, traj) ;
		    DENSPAWN:long_name = "Density of egg at spawning" ;
		    DENSPAWN:units = "sigma" ;
		    DENSPAWN:_FillValue = -1.7e+38f ;
	    float Death_DEB(time, traj) ;
		    Death_DEB:long_name = "Number dead by starvation" ;
		    Death_DEB:units = "" ;
		    Death_DEB:_FillValue = -1.7e+38f ;
	    float Death_FISH(time, traj) ;
		    Death_FISH:long_name = "Number dead by fishing" ;
		    Death_FISH:units = "" ;
		    Death_FISH:_FillValue = -1.7e+38f ;
	    float Death_NAT(time, traj) ;
		    Death_NAT:long_name = "Number dead by natural mortality" ;
		    Death_NAT:units = "" ;
		    Death_NAT:_FillValue = -1.7e+38f ;
    }

where:

* ``TOTAL_DEPTH`` is the total water-column depth, including free-surface elevation 
  at the particle position;
* ``NUM`` is the particle identifier used to track its trajectory;
* ``flag`` records particle status, including land-boundary interactions and
  mortality;
* ``NUMBER`` is the number of individuals represented by the super-individual;
* ``HMOVE`` stores the absolute model hour of the previous active movement;
* ``F`` is the scaled functional response to food availability
  (:math:`f \in [0,1]`);
* ``NEGGS_TOT``, ``SEASON``, and ``NBATCH`` preserve reproduction state,
  including across restarts;
* ``Death_DEB``, ``Death_FISH``, and ``Death_NAT`` record the numbers of
  individuals removed by starvation, fishing, and natural mortality,
  respectively.

The file also stores the global attributes ``run_id``, ``yearref``, and
``t_spawn``. FOIL records the run identifier in ``FOIL.info`` so it can be
reused when continuing a run.

Restart from a previous run
^^^^^^^^^^^^^^^^^^^^^^^^^^^

FOIL can restart from a previous run with all states variables of the IBM 
and other key variables allowing a continuous simulation made of several runs. 
This is useful for long simulations for which you don't have enough time 
allocated on your machine.
A typical 1 year simulation with ~100 000 particles in a realistic 
configuration will typically last 24h, which makes it anavoidable for multi-
year simulations to make save and restart every year.

The firt simulation of a series of continuous runs can start with any 
type of patch (circle, rectangular or netcdf). Obviously, because after 
the first simulation all particles are spread around, the restart needs 
to be made from a netcdf patch type (type 3), which is logically the 
name of the output file from the previous run. 
The restart is set in the LAGRANGIAN file foil_paralag.txt as described
in :ref:`the LAGRANGIAN input section <lagrangian>`. 

In summary, if you want to do a restart:

* Follow the guidelines on how to :ref:`restart with CROCO <restart_hydro>`
* Set lagrangian_restart = .true. in your foil_paralag.txt input file
* Make or update your new patch file with the name of the 
  input netcdf file containing initial particle positions (filetrajin) set to the
  output trajectory file (filetrajout) of your previous run. It will use its 
  latest time step together with all necessary fields of the netcdf file for a correct 
  restart. 
* Fill the patch file with as many patches as needed based on the number of 
  active output files from the previous run, which should be the foil output 
  files with suffix corresponding to the ongoing year when restart is defined. 

.. note::

    Restart has not been tested in a large set of configuration yet, so 
    may not be very robust.
    The documentation will be extended in future releases to describe the 
    automatic management of save and restart configurations together 
    with their associated input files.
