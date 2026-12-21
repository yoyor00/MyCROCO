.. _CROCO_MUSTANG:

MUSTANG Sediment model
======================


MUSTANG presentation
--------------------

.. figure:: figures/mustang/Logo_Mustang_LR.jpg

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/Logo_Mustang_LR_opt.jpg
           

MUSTANG (**MU**\d and **S**\and **T**\ran **ANS**\sport modelli **NG**) is a sediment 
module. Compared to a pure hydrodynamical simulation, it adds variables related to sediment behaviour 
such as sediment concentration in water and sediment bed evolution. 
This module was developed by **Le Hir et al.**, coupled with the hydrodynamic model **SiAM**. 
Then, it has continued to evolve, coupled with the parallelized **MARS3D** hydrodynamic model.
It is now renamed **MUSTANG** (MUd and Sand TranSport modelliNG) and is available in the **CROCO** 
community model since release 1.2.


The module provides for the modeling of two types of sediment transport:

* **Bedload**: sediment particles are set in motion from a certain critical tension. 
  They move by staying close to the bottom
* **Suspension**: sediment particles are suspended in the water column. 
  They are transported in the water column as a passive tracer with a settling velocity 
  through the advection-diffusion equation and eventually settle to the bottom.

MUSTANG module deals with various sediments classified into 3 types: GRAVEL, SAND and MUD. 
Gravels are transported only in bedload (no suspension). Sands can be transported by both types. 
Muds are transported only in suspension (no bedload).

From a sedimentary bottom consisting of a set of sedimentary facies, each of which is defined 
by a proportion of each of the classes, hydrosedimentary modeling consists of changing the 
proportions of each class of the sedimentary bottom as well as the thickness of the layers 
which constitute it, and therefore the bathymetry. It is then possible to inject the new 
bathymetry thus obtained into the hydrodynamic module (morphodynamic coupling).

MUSTANG computes these evolutions by taking into account several processes such as settling, flocculation, 
erosion fluxes, deposit fluxes, consolidation (porosity) in sediment bed, bedload transport for 
non-cohesive sediment, morphodynamic...


.. figure:: figures/mustang/main_processes.png
    :width: 12cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/main_processes_opt.png
   :width: 12cm
   :align: center


There are 2 main erosion algorithms for this module, selected at runtime
via the ``l_erosion_by_class`` namelist flag (see :ref:`namsedim_erosion
<namsedim_erosion>`):

* One equivalent to the previous module “mixsed” :cite:p:`le_hir_dynamics_2011`
  (``l_erosion_by_class = .false.``) - **default**
* One developed by :cite:t:`mengual_numerical_2021`, which includes bedload
  processes :cite:p:`rivier_2017` (``l_erosion_by_class = .true.``)

Independently of this choice, the porosity formulation is itself
selected at runtime via the ``poro_option`` namelist flag (see
:ref:`namsedim_poro <namsedim_poro>` and :ref:`Porosity of a sediment
mixture <mustang_poro>`): a constant value
(``poro_option = 1``, incompatible with ``l_erosion_by_class = .true.``),
or one of two composition-dependent closure laws,
:cite:t:`wu_porosity_2017` (``poro_option = 2``, incompatible with
sediment consolidation) or an ideal coarse/fine packing mix
(``poro_option = 3``, **default**). The three options are not
interchangeable variants of the same formula: in particular,
``poro_option = 1`` alone also routes effective deposition through a
distinct algorithm (see :ref:`Deposition layer management
<mustang_depositlayer>`).


MUSTANG sediment compartment is 1DV in the sediment part, all exchanges between horizontal meshes,
such as bedload, lateral erosion or sliding effect, are
done at the interface between sediment and water.


.. figure:: figures/mustang/mesh.png
    :width: 10cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/mesh_opt.png
   :width: 10cm
   :align: center

MUSTANG considers three types of sediment, but not all features are available for all types of sediment:

+------------+--------------------------+----------------+----------------------------+
| Type       | | Bedload transport      | Suspended load | | Flocculation             |
|            | | (if l_erosion_by_class |                | | (if l_flocmod)           |
|            | | and l_bedload_n )      |                | |                          |
+------------+--------------------------+----------------+----------------------------+
| **MUD**    | NO                       | YES            | YES                        |
+------------+--------------------------+----------------+----------------------------+
| **SAND**   | YES                      | YES            | NO                         |
+------------+--------------------------+----------------+----------------------------+
| **GRAVEL** | YES                      | NO             | NO                         |
+------------+--------------------------+----------------+----------------------------+


Other substances can be defined via the :ref:`SUBSTANCE <substance_nml>` module and can
interact with sediment depending on their characteristics.

This documentation presents:

* in MUSTANG :ref:`user guide <userguide>`, input and output files format 
  are detailed and available cppkeys are listed with a description of the effect 
  of each key and a list of compatibility/incompatibility between keys
* in MUSTANG :ref:`technical documentation <technicaldocumentation>`, a description 
  of the insertion of MUSTANG calls in the CROCO temporal loop and a description of 
  the modelisation of the main processes

.. _userguide:

MUSTANG user guide
------------------

The MUSTANG module cannot be used alone: it needs a hydrodynamic model and the
:ref:`SUBSTANCE <substance_nml>` module.

In this documentation, the hydrodynamic model is **CROCO**. Hydrodynamic parametrization 
will not be detailed here, please refer to hydrodynamic module documentation.

To use MUSTANG in CROCO you will need to:

* define appropriate cppkeys in **cppdefs.h**. To activate MUSTANG within CROCO 
  environment, the **MUSTANG** and **SUBSTANCE** cppkeys must be defined. To 
  activate certain processes other cppkeys must be defined 
  (see :ref:`available cppkeys <available_cppkeys>`)
* define MUSTANG and SUBSTANCE files in CROCO input file **croco.nml**, these files 
  contain MUSTANG parameters and SUBSTANCE characteristics 
  (see :ref:`MUSTANG namelist <mustang_nml>`
  and :ref:`SUBSTANCE namelist <substance_nml>`)
* define appropriate dimensions in **param.h** file
* depending on the options you choose via your cppkeys and input file (MUSTANG 
  namelist and SUBSTANCE namelist), you will have to define other input file 
  such as :ref:`initialization file <mustang_init_file>`, 
  :ref:`wave file <mustang_wave_file>`, 
  :ref:`source with solid discharge file <mustang_river_file>`

Then you can compile and run CROCO as any other CROCO run.

.. note ::  
    
    MUSTANG is controlled through both CPP keys and input files. 
    For some processes it is needed to activate the options through a CPP key, 
    and also through a flag (true or false) in the input files


.. _mustang_croconml:

Input file: croco.nml
*********************

The name and location of the MUSTANG and SUBSTANCE input files are defined in 
the CROCO input file **croco.nml** as follows: 

::

    &croco_sediments_mustang
      sedname_must = "paraMUSTANG.nml"
    /

    &croco_substance
      subsfilename = "parasubstance.nml"
    /




In this example, the files are located in the run directory (where croco
executable is) but they could be placed in any directory.

All MUSTANG namelist default values are declared directly in the Fortran
code, as initializers on the corresponding variables: 
if the user does not specify a parameter in the
namelist file, this compiled-in default value is used (see
:ref:`Default parameter values <mustang_default_values>` below for the
complete list).

A full example namelist listing every parameter together with its default
value and a description is given in **MUSTANG/paraMUSTANG_full_example.nml**
(and, for the SUBSTANCE namelist, **MUSTANG/parasubstance_full_example.nml**).
Per-test-case namelists are located next to each test case, in
**TEST_CASES/<case>/paraMUSTANG_<case>.nml** and
**TEST_CASES/<case>/parasubstance_<case>.nml**.


Input file: param.h
*******************

Before the code compilation, the following dimensions must be defined in the 
**param.h** file to use SUBSTANCE and MUSTANG:

* ksdmin and ksdmax: integers corresponding to the layers of sediment (sediment 
  variables are allocated with the ksdmin:ksdmax dimension)
* ntrc_subs: number of substances corresponding to a tracer (advected)
* ntfix: number of fixed substances (not advected)
* ntrc_substot: total number of substances (= ntrc_subs + ntfix)

If these dimensions are modified, the code must be compiled again.


Input file: Substance namelist
******************************

The substances characterized as GRAVEL, SAND and MUD sediment classes
(**nmlgravels**, **nmlsands**, **nmlmuds** namelists), and their open
boundary conditions, are defined in the
:doc:`SUBSTANCE namelist <model.modules.substance>`.

.. _mustang_nml:

Input file: Mustang namelist
****************************

.. note ::

    If the user does not specify a parameter in the namelist file,
    the default value is used (see
    :ref:`Default parameter values <mustang_default_values>` below for the
    complete list).

    These compiled-in defaults cover all the parameters that are needed
    for both erosion algorithms (``l_erosion_by_class = .true.`` or
    ``.false.``) and all porosity formulations (``poro_option``).
    Therefore, not all parameters are used, depending on the namelist
    flags set in the MUSTANG input file itself.

    The whole set of namelist groups is read from the single user-defined
    input file defined in croco.nml (there is no separate default file read
    beforehand anymore). The user-defined input file can either be a full
    copy of **MUSTANG/paraMUSTANG_full_example.nml**, or only define the
    parameters that matter the most for a specific configuration.
    In the latter case, even if the parameters are not mentioned,
    the namelist group section needs to be present in the file even if empty, e.g.:

    ::

      &namsedim_deposition
      /



Mustang input file contains 17 namelists:

* :ref:`namsedim_init <namsedim_init>`: relative to sediment initialization
* :ref:`namsedim_layer <namsedim_layer>`: relative to sediment layers
  characterization and active layer
* :ref:`namsedim_bottomstress <namsedim_bottomstress>`: relative to bottom shear stress
* :ref:`namsedim_deposition <namsedim_deposition>`: relative to sediment deposition
* :ref:`namsedim_erosion <namsedim_erosion>`: relative to sediment erosion
* :ref:`namsedim_poro <namsedim_poro>`: relative to porosity
* :ref:`namsedim_bedload <namsedim_bedload>`: relative to sediment bedload
  (only relevant if bedload is activated by a substance in the SUBSTANCE
  namelist, and requires ``l_erosion_by_class = .true.``)
* :ref:`namsedim_lateral_erosion <namsedim_lateral_erosion>`: relative to lateral
  sediment erosion
* :ref:`namsedim_consolidation <namsedim_consolidation>`: relative to sediment consolidation
* :ref:`namsedim_morpho <namsedim_morpho>`: relative to morphodynamic
* :ref:`namsedim_diss <namsedim_diss>`: relative to dissolved substances and
  porewater exchange in sediment
* :ref:`namsedim_diffusion <namsedim_diffusion>`: relative to dissolved diffusion in sediment
  (effective only if l_diss_insed = .true.)
* :ref:`namsedim_bioturb <namsedim_bioturb>`: relative to bioturbation in sediment
  (l_biodiffs and its _diss parameters are effective only if l_diss_insed = .true.)
* :ref:`namtempsed <namtempsed>`: relative to temperature estimation in sediment
  (used only if l_diss_insed = .true.)
* :ref:`namsedoutput <namsedoutput>`: parameters used for output results in the file sediment
* :ref:`namflocmod <namflocmod>`: parameters used for the FLOCMOD module
  (active only if l_flocmod)
* :ref:`namdredging <namdredging>`: relative to dredging feature
  (see also: :ref:`Details on dredging effect <mustang_dredging_details>`)

.. _mustang_default_values:

Default parameter values
^^^^^^^^^^^^^^^^^^^^^^^^

All the default values below are declared directly on the corresponding
Fortran variables in **MUSTANG/mustang_com.F90**, and are also gathered,
together with their description, in the full example namelist
**MUSTANG/paramustang_full_example.nml**. Each table below gives a quick
reference of the default value used for every parameter of the corresponding
namelist group; see the detailed parameter descriptions further down this
page for the meaning of each parameter.

Each namelist is described below with the description of each parameter.

.. _namsedim_init:

&namsedim_init: 

* **date_start_dyninsed**: starting date for dynamic processes in sediment
* **date_start_morpho**: starting date for morphodynamic processes 
* **l_unised**: set to .true. for a uniform bottom initialization,
  set to .false. to read initialization from filerepsed file
* **filrepsed**: file path from which the model is initialized for 
  the continuation of a previous run or a non-uniform initialization
  used if l_unised = .false.
* **hseduni**: initial uniform sediment thickness (m)
* **cseduni**: initial sediment concentration (kg/m3)
* **ksmiuni**: lower grid cell index in the sediment
* **ksmauni**: upper grid cell index in the sediment
* **sini_sed**: initial interstitial water uniform salinity (in the
  sediment) (PSU)
* **tini_sed**: initial interstitial water uniform temperature (in
  the sediment) (Celsius degree)
* **l_initsed_vardiss**: set to .true. if initialization of
  dissolved variables, temperature and salinity in 
  sediment (will be done with concentrations in water 
  at bottom (k=1))

Default values for ``namsedim_init`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``date_start_dyninsed``
     - ``'0000/01/01 00:00:00'``
     -
   * - ``date_start_morpho``
     - ``'0000/01/01 00:00:00'``
     -
   * - ``l_unised``
     - ``.TRUE.``
     -
   * - ``filrepsed``
     - ``'./'``
     -
   * - ``hseduni``
     - ``1.0``
     - m
   * - ``cseduni``
     - ``1500.0``
     - kg/m3
   * - ``ksmiuni``
     - ``1``
     -
   * - ``ksmauni``
     - ``1``
     -
   * - ``sini_sed``
     - ``35.5``
     - PSU
   * - ``tini_sed``
     - ``10.0``
     - Celsius degree
   * - ``l_initsed_vardiss``
     - ``.FALSE.``
     -

.. _namsedim_layer:

&namsedim_layer: 

* **dzsmin**: minimum sediment layer thickness (m)
* **dzsmax_bottom**: maximum thickness of bottom layers resulting 
  from merging when ksdmax is exceeded (m)
* **l_dzsmaxuni**: if set to .true. dzsmax = dzsmaxuni , 
  if set to .false. then linearly computed at initialization
  from dzsmaxuni to dzsmaxuni/100 depending on water depth
* **dzsmaxuni**: uniform maximum thickness for the superficial sediment 
  layer (m), must be >0 
* **nlayer_surf_sed**: number of layers below the sediment surface
  that cannot be melted (max thickness = dzsmax)
* **l_splitlayersurf**: boolean, set to .true. to split surface sediment
  layers for a regular, precise discretization at the surface when too
  thick (over nlayer_surf_sed layers below the surface); if .false., the
  excess is simply moved into one new layer above
* **k1HW97**: ref value k1HW97 = 0.07, parameter to compute active layer
  thickness :cite:p:`harris_approaches_1997` (only used if
  l_erosion_by_class=.TRUE.)
* **k2HW97**: ref value k2HW97 = 6.0, parameter to compute active layer
  thickness :cite:p:`harris_approaches_1997` (only used if
  l_erosion_by_class=.TRUE.)
* **fusion_para_activlayer**: criterion cohesiveness for fusion in
  active layer (only used if l_erosion_by_class=.TRUE.):

  * 0: no fusion,
  * = 1: frmudcr1,
  * > 1: between frmudcr1 & frmudcr2

Default values for ``namsedim_layer`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``dzsmin``
     - ``0.5e-2``
     - m
   * - ``dzsmax_bottom``
     - ``2.0``
     - m
   * - ``l_dzsmaxuni``
     - ``.TRUE.``
     -
   * - ``dzsmaxuni``
     - ``2.0e-2``
     - m
   * - ``nlayer_surf_sed``
     - ``5``
     -
   * - ``l_splitlayersurf``
     - ``.FALSE.``
     -
   * - ``k1HW97``
     - ``0.07``
     - l_erosion_by_class=.TRUE. only
   * - ``k2HW97``
     - ``6.0``
     - l_erosion_by_class=.TRUE. only
   * - ``fusion_para_activlayer``
     - ``1.0``
     - l_erosion_by_class=.TRUE. only

.. _namsedim_bottomstress:

&namsedim_bottomstress, this part combine :ref:`bottom stress <mustang_shearstress>`  
and :ref:`roughness <mustang_roughness>` parameters: 

* **l_z0seduni**: if true, z0seduni is used; if false z0sed is computed from 
  sediment diameter
* **z0seduni**: uniform bed roughness (m)
* **z0sedmin**: minimum bed roughness (m) (used only if l_unised is false)
* **z0sedbedrock**: bed roughness for bedrock (no sediment) (m) (used
  only if l_unised is false)
* **l_tauskin_center**, if True, compute :math:`u^*` directly at (rho) location 
  (center of the cell) using immediate u,v components. This option uses 4 points 
  of current components. If False, compute :math:`u^*` 
  components at (u,v) locations first and 
  then at the center of the cell. This option uses 12 points of current 
  components.
* **l_tauskin_ubar** compute :math:`u^*` using ubar,vbar value instead of 
  bottom layer u,v values.
* **l_tauskin_upwind** depending on current direction, use only component 
  upwind (not combinable with **l_tauskin_center** == True). 
  This option uses 8 to 12 points of current components.
* **l_fricwave**: if true the wave related friction factor is computed
  from wave orbital velocity and period; if false then fricwav namelist value is used
  (see :ref:`wave skin friction <mustang_waveskinfriction>`)
* **fricwav**: default value is 0.06, wave related friction factor (used 
  for bottom shear stress computation if l_fricwave is false)
* **l_z0hydro_coupl_init**: if true the evaluation of z0 hydro 
  depends on sediment composition at the beginning 
  of the simulation
* **l_z0hydro_coupl**: if true the evaluation of z0 hydro 
  depends on sediment composition along the run
* **coef_z0_coupl**: if l_z0hydro_coupl is true, 
  parameter to compute z0hydro in the first centimeter 
  z0hydro = coef_z0_coupl * sand diameter 
* **z0_hydro_mud**: if l_z0hydro_coupl is true, z0hydro if pure mud (m)
* **z0_hydro_bed**: if l_z0hydro_coupl is true, z0hydro if no sediment (m)

Default values for ``namsedim_bottomstress`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_z0seduni``
     - ``.TRUE.``
     -
   * - ``z0seduni``
     - ``2.0e-5``
     - m
   * - ``z0sedmud``
     - ``1.0e-4``
     - m
   * - ``z0sedbedrock``
     - ``5.0e-3``
     - m
   * - ``l_tauskin_center``
     - ``.FALSE.``
     -
   * - ``l_tauskin_ubar``
     - ``.FALSE.``
     -
   * - ``l_tauskin_upwind``
     - ``.FALSE.``
     -
   * - ``l_fricwave``
     - ``.TRUE.``
     -
   * - ``fricwav``
     - ``0.06``
     -
   * - ``l_z0hydro_coupl_init``
     - ``.FALSE.``
     -
   * - ``l_z0hydro_coupl``
     - ``.FALSE.``
     -
   * - ``coef_z0_coupl``
     - ``1.0``
     -
   * - ``z0_hydro_mud``
     - ``1.0e-4``
     - m
   * - ``z0_hydro_bed``
     - ``5.0e-3``
     - m

.. _namsedim_deposition:

&namsedim_deposition: 

* **cfreshmud**: prescribed fresh deposit concentration in kg/m3 
  (must be around 100 if consolidation 
  or higher (300-500 if no consolidation)
* **csedmin**: concentration of the upper layer under which there is 
  fusion with the underlying sediment cell (in kg/m3)
* **cmudcr**: critical relative concentration of the surface layer above 
  which no mixing is allowed with the underlying sediment (in kg/m3)
* **aref_sand**: reference height above sediment in meter. Used for computing of 
  sand deposit for sand extrapolation on water 
  column and correct sand transport, value by default = 0.02 
  correspond to Van Rijn experiments. **DO NOT CHANGED IF NOT EXPERT**. (
  see :ref:`Treatment of high settling velocities: SAND variables <mustang_highsettlingvelocities>`)
* **l_corflux**: boolean to activate correction on horizontal sand fluxes. (
  see :ref:`Treatment of high settling velocities: SAND variables <mustang_highsettlingvelocities>`)
* **cvolmaxsort**: maximum volumic concentration of sorted sand
* **cvolmaxmel**: maximum volumic concentration of mixed sediments
* **l_slipdeposit**: boolean to activate sliding (avalanching) fluxes for
  deposited sediment on steep slopes
  (see :ref:`sliding fluxes <mustang_slipdeposit>`)
* **slopefac**: slope effect multiplicative on sliding part of deposit
  (only if l_slipdeposit see :ref:`sliding fluxes <mustang_slipdeposit>`)

Default values for ``namsedim_deposition`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``cfreshmud``
     - ``550.0``
     - kg/m3
   * - ``csedmin``
     - ``100.0``
     - kg/m3
   * - ``cmudcr``
     - ``2000.0``
     - kg/m3
   * - ``aref_sand``
     - ``0.02``
     - m
   * - ``l_corflux``
     - ``.TRUE.``
     -
   * - ``cvolmaxsort``
     - ``0.58``
     -
   * - ``cvolmaxmel``
     - ``0.67``
     -
   * - ``l_slipdeposit``
     - ``.FALSE.``
     -
   * - ``slopefac``
     - ``0.01``
     -

.. _namsedim_erosion:

&namsedim_erosion:

* **l_erosion_by_class**: choice of erosion algorithm for non-cohesive
  sediment.

  * .false. (**default**): sediment always eroded as a
    mixture, same algorithm whatever the composition, no bedload.
  * .true. : non-cohesive layers (frmudsup<frmudcr1) are
    eroded class by class (needed for bedload transport, ``l_bedload``);
    cohesive layers are still eroded as a mixture either way.
    **Incompatible with** ``poro_option = 1`` 

* **frmudcr2**: critical mud fraction above which the behaviour is purely
  muddy (between frmudcr1 and frmudcr2, the behaviour is intermediate
  between sand and mud)
* **coef_frmudcr1**: such that critical mud fraction under which sandy
  behaviour (frmudcr1=min(coef_frmudcr1*d50 sand,frmudcr2))
  (not used if l_frmudcr1_uni=.TRUE.)
* **l_frmudcr1_uni**: set to .TRUE. to keep frmudcr1 constant, equal to
  frmudcr1_uni, instead of depending on the mean grain diameter of
  sand/gravel
* **frmudcr1_uni**: uniform (constant) critical mud fraction under which
  the behaviour is purely sandy (used only if l_frmudcr1_uni=.TRUE.)
* **diam_sand_max**: maximum grain diameter (m) taken into account as
  sand when computing E0_sand and taucr_sand; coarser grains declared as
  sand are excluded (only used if l_erosion_by_class=.FALSE.)
* **x1toce_mud**: mud erosion parameter:
  toce = x1_toce_mud*(relative mud concentration)**x2_toce_mud
* **x2toce_mud**: mud erosion parameter:
  toce = x1_toce_mud*(relative mud concentration)**x2_toce_mud
* **E0_sand_option**: choice of formulation for
  E0_sand evaluation:

  * 0: E0_sand = E0_sand_Cst read in this namelist
  * 1: E0_sand evaluated with :cite:t:`van_rijn_sediment_1984` formulation
  * 2: E0_sand evaluated with erodimetry
    (min(0.27,1000*d50-0.01)*toce**n_eros_sand)
  * 3: E0_sand evaluated with :cite:t:`wu_nonuniform_2014` formulation

* **E0_sand_Cst**: constant erosion flux for sand (used if E0_sand_option= 0)
* **E0_sand_para**: coefficient used to modulate erosion flux for sand
  (=1 if no correction )
* **n_eros_sand**: parameter for erosion flux for sand
  (E0_sand*(tenfo/toce-1.)**n_eros_sand ).
  WARNING: choose parameters compatible with E0_sand_option
  (example: n_eros_sand=1.6 for E0_sand_option=1)
* **E0_mud**: parameters for erosion flux for pure mud
* **E0_mud_para_indep**: parameter to correct E0_mud in case of erosion
  class by class in non cohesive regime (only used if
  l_erosion_by_class=.TRUE.)
* **n_eros_mud**: E0_mud*(tenfo/toce-1.)**n_eros_mud
* **ero_option**: choice of erosion formulation for mixing sand-mud.
  **These formulations are debatable and must be considered
  carefully by the user. Other laws are possible and
  could be programmed.**

  * 0: pure mud behavior (for all particles and whatever
    the mixture)
  * 1: linear interpolation between sand and mud
    behavior, depend on proportions of the mixture
  * 2: formulation derived from that of :cite:t:`vareilles_2013`
  * 3: formulations proposed by :cite:t:`mengual_modelling_2017` with
    exponential coefficients depend on proportions of the mixture

* **l_xexp_ero_cst**: set to .true. if xexp_ero estimated from
  empirical formulation, depending on frmudcr1 (only used if ero_option=3)
* **xexp_ero**: used only if ero_option=3: adjustment on exponential
  variation  (more brutal when xexp_ero high)
* **x1xexp_ero**: slope coefficient in the empirical formulation
  xexp_ero=x1xexp_ero*frmudcr1-x2xexp_ero :cite:p:`mengual_numerical_2021`
  (only used if ero_option=3 and l_xexp_ero_cst=.FALSE.)
* **x2xexp_ero**: intercept coefficient in the empirical formulation
  xexp_ero=x1xexp_ero*frmudcr1-x2xexp_ero :cite:p:`mengual_numerical_2021`
  (only used if ero_option=3 and l_xexp_ero_cst=.FALSE.)
* **tau_cri_option**: choice of critical stress formulation

  * 0: Shields
  * 1: :cite:t:`wu_nonuniform_2014`

* **tau_cri_mud_option_eroindep**: choice of mud critical stress formulation

  * 0: x1toce_mud*cmudr**x2toce_mud
  * 1: toce_meansan if somsan>eps (else->case0)
  * 2: minval(toce_sand*cvsed/cvsed+eps) if >0 (else->case0)
  * 3: min( case 0; toce(isand2) ) (only used if l_erosion_by_class=.TRUE.)

* **l_eroindep_mud**:

  * set to .true. if mud erosion independent for
    sands erosion
  * set to .false. if mud erosion proportional to total sand
    erosion (only used if l_erosion_by_class=.TRUE.)

* **l_peph_suspension**: set to .true. if hindering / exposure
  processes in critical shear stress estimate for suspension
  (only used if l_erosion_by_class=.TRUE.)

Default values for ``namsedim_erosion`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_erosion_by_class``
     - ``.FALSE.``
     -
   * - ``frmudcr2``
     - ``0.7``
     -
   * - ``coef_frmudcr1``
     - ``1000.0``
     -
   * - ``l_frmudcr1_uni``
     - ``.FALSE.``
     -
   * - ``frmudcr1_uni``
     - ``0.3``
     -
   * - ``diam_sand_max``
     - ``0.002``
     - m
   * - ``x1toce_mud``
     - ``0.1``
     -
   * - ``x2toce_mud``
     - ``0.0``
     -
   * - ``E0_sand_option``
     - ``0``
     -
   * - ``E0_sand_Cst``
     - ``0.00594``
     -
   * - ``E0_sand_para``
     - ``1.0``
     -
   * - ``n_eros_sand``
     - ``1.5``
     -
   * - ``E0_mud``
     - ``1.0e-5``
     -
   * - ``E0_mud_para_indep``
     - ``1.0``
     - l_erosion_by_class=.TRUE. only
   * - ``n_eros_mud``
     - ``1.0``
     -
   * - ``ero_option``
     - ``3``
     -
   * - ``l_xexp_ero_cst``
     - ``.FALSE.``
     - ero_option=3 only
   * - ``xexp_ero``
     - ``40.0``
     -
   * - ``x1xexp_ero``
     - ``78.5``
     - ero_option=3 and l_xexp_ero_cst=.FALSE. only
   * - ``x2xexp_ero``
     - ``2.0``
     - ero_option=3 and l_xexp_ero_cst=.FALSE. only
   * - ``tau_cri_option``
     - ``0``
     -
   * - ``tau_cri_mud_option_eroindep``
     - ``1``
     - l_erosion_by_class=.TRUE. only
   * - ``l_eroindep_mud``
     - ``.FALSE.``
     - l_erosion_by_class=.TRUE. only
   * - ``l_peph_suspension``
     - ``.FALSE.``
     - l_erosion_by_class=.TRUE. only

.. _namsedim_poro:

&namsedim_poro: 

* **poro_option**: choice of porosity formulation -- see :ref:`Porosity
  of a sediment mixture <mustang_poro>` for the formula used by each
  option and its compatibility with ``l_erosion_by_class`` and
  ``l_consolid``

  * 1: constant; also selects a distinct deposition
    algorithm (incompatible with ``l_erosion_by_class``)
  * 2: :cite:t:`wu_porosity_2017` (incompatible with ``l_consolid``)
  * 3: mix ideal coarse/fine packing (**default**)
* **poro_min**: minimum porosity below which consolidation is stopped;
  also used, whichever ``poro_option`` is chosen, as the porosity floor
  applied during consolidation/bioturbation
* **Awooster**: parameter of the formulation of :cite:t:`wooster_sediment_2008`
  for estimating porosity associated to the non-cohesive sediment
  (used by ``poro_option = 2`` and ``3``)
  see :cite:t:`cui_numerical_1996` ; ref value = 0.42
* **Bwooster**: parameter of the formulation of :cite:t:`wooster_sediment_2008`
  for estimating porosity associated to the non-cohesive sediment
  (used by ``poro_option = 2`` and ``3``)
  see :cite:t:`cui_numerical_1996` ; ref value = -0,458
* **Bmax_wu**: maximum portion of the coarse sediment
  class participating in filling (``poro_option = 2`` only); ref value = 0.65

Default values for ``namsedim_poro`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``poro_option``
     - ``3``
     -
   * - ``poro_min``
     - ``0.2``
     -
   * - ``Awooster``
     - ``0.42``
     -
   * - ``Bwooster``
     - ``-0.458``
     -
   * - ``Bmax_wu``
     - ``0.65``
     -

.. _namsedim_bedload:

&namsedim_bedload: (only relevant if bedload is activated by a substance
in the SUBSTANCE namelist, and requires ``l_erosion_by_class = .true.``)

* **l_peph_bedload**: set to .true. if hindering / exposure processes
  in critical shear stress estimate for bedload
* **l_slope_effect_bedload**: set to .true. if accounting for slope 
  effects in bedload fluxes (Lesser formulation)
* **alphabs**: coefficient for slope effects (default coefficients 
  :cite:t:`lesser_development_2004`, alphabs = 1.)
* **alphabn**: coefficient for slope effects (default coefficients 
  :cite:t:`lesser_development_2004`, default alphabn is 1.5 but can be higher, 
  until 5-10 (Gerald Herling experience))
* **hmin_bedload**: no bedload in u/v directions if 
  h0+ssh <= hmin_bedload in neighbouring cells
* **l_fsusp**: limitation erosion fluxes of non-coh sediment in case
  of simultaneous bedload transport, according to Wu & Lin
  formulations. Set to .true. if erosion flux is fitted to total transport
  should be set to .false. if E0_sand_option=3 (Wu & Lin)
* **l_vandera**: set to .true. to add the wave skewness/asymmetry
  contribution to bedload transport, on top of the current-driven bedload
  transport (see :ref:`Wave skewness/asymmetry effect <mustang_vandera>`,
  :cite:t:`van_der_a_2013`). Requires a wave forcing (CPP key WAVE_OFFLINE,
  MRL_WCI or OW_COUPLING)

Default values for ``namsedim_bedload`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_peph_bedload``
     - ``.FALSE.``
     -
   * - ``l_slope_effect_bedload``
     - ``.TRUE.``
     -
   * - ``alphabs``
     - ``1.0``
     -
   * - ``alphabn``
     - ``1.5``
     -
   * - ``hmin_bedload``
     - ``0.1``
     - m
   * - ``l_fsusp``
     - ``.FALSE.``
     -
   * - ``l_vandera``
     - ``.FALSE.``
     -

.. _namsedim_lateral_erosion:

&namsedim_lateral_erosion:  (see :ref:`Lateral erosion <mustang_lateralerosion>`)

* **l_erolat**: set to .true in order to activate lateral erosion
* **coef_erolat**: slope effect multiplicative factor 
* **coef_tauskin_lat**: parameter to evaluate the lateral stress as a 
  function of the average tangential velocity on the vertical
* **l_erolat_wet_cell**: set to .true in order to take into account 
  wet cells in lateral erosion
* **htncrit_eros**: critical water height so as to prevent erosion under
  a given threshold (note that the threshold value is different for
  flooding or ebbing, cf. :cite:t:`hibma_2004` page 78)

Default values for ``namsedim_lateral_erosion`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_erolat``
     - ``.FALSE.``
     -
   * - ``coef_erolat``
     - ``0.002``
     -
   * - ``coef_tauskin_lat``
     - ``5.0``
     -
   * - ``l_erolat_wet_cell``
     - ``.FALSE.``
     -
   * - ``htncrit_eros``
     - ``0.0``
     -

.. _namsedim_consolidation:

&namsedim_consolidation: 

* **l_consolid**: set to .true. if sediment consolidation is 
  accounted for
* **dt_consolid**: time step for consolidation processes in sediment 
  (will in fact use the min between dt_consolid, dt_diffused 
  if l_diffused, dt_bioturb if l_bioturb)
* **subdt_consol**: sub time step for consolidation processes in sediment
  (< or = min(dt_consolid, ..))(will in fact use the min 
  between subdt_consolid, subdt_bioturb if l_bioturb)
* **csegreg**: DO NOT CHANGE VALUE if not expert, default 250.0
* **csandseg**: DO NOT CHANGE VALUE if not expert, default 1250.0
* **xperm1**: parameter to compute permeability
  permeability=xperm1*d50*d50*voidratio**xperm2
* **xperm2**: parameter to compute permeability
  permeability=xperm1*d50*d50*voidratio**xperm2
* **xsigma1**: parameter used in :cite:t:`merckelbach_equations_2004` 
  formulation. DO NOT CHANGE VALUE if not expert, default 6.0e+05
* **xsigma2**: real, parameter used in :cite:t:`merckelbach_equations_2004`
  formulation. DO NOT CHANGE VALUE if not expert, default 6

Default values for ``namsedim_consolidation`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_consolid``
     - ``.FALSE.``
     -
   * - ``dt_consolid``
     - ``600.0``
     - s
   * - ``subdt_consol``
     - ``30.0``
     - s
   * - ``csegreg``
     - ``250.0``
     - do not change if not expert
   * - ``csandseg``
     - ``1250.0``
     - do not change if not expert
   * - ``xperm1``
     - ``4.0e-12``
     -
   * - ``xperm2``
     - ``-6.0``
     -
   * - ``xsigma1``
     - ``6.0e+05``
     - do not change if not expert
   * - ``xsigma2``
     - ``6.0``
     - do not change if not expert


.. _namsedim_morpho:

&namsedim_morpho: 

* **l_morphocoupl**: set to .true if coupling module morphodynamic, see
  :ref:`Morphodynamic <mustang_morphodynamic>`
* **MF**: morphological factor: multiplication factor for 
  morphological evolutions, equivalent to a "time acceleration" 
  (morphological evolutions over a MF*T duration are assumed to be 
  equal to MF * the morphological evolutions over T). 
* **dt_morpho**: time step for morphodynamic (s)
* **l_MF_dhsed**: 

  * set to .true. if morphodynamic applied with sediment height variation 
    amplification
  * set to .false. if morphodynamic is applied with erosion/deposit fluxes
    amplification

Default values for ``namsedim_morpho`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_morphocoupl``
     - ``.FALSE.``
     -
   * - ``MF``
     - ``1.0``
     -
   * - ``l_MF_dhsed``
     - ``.FALSE.``
     -
   * - ``dt_morpho``
     - ``0.1``
     - s

.. _namsedim_diss:

&namsedim_diss: relative to dissolved substances and porewater exchange in sediment

* **l_diss_insed**: set to .true. to activate dissolved-in-sediment
  computations (porewater density, diffusion and water/sediment exchange
  fluxes for dissolved substances). If .false., porewater density falls
  back to rho0, no diffusion is computed, and no water/sediment exchange
  fluxes are computed for dissolved substances (gates
  :ref:`namsedim_diffusion <namsedim_diffusion>`'s l_diffused,
  :ref:`namsedim_bioturb <namsedim_bioturb>`'s l_biodiffs, and
  :ref:`namtempsed <namtempsed>`)
* **l_fluxwat_IWS**: set to .true. to activate porewater exchange fluxes
  generated by erosion, settling and consolidation (not available yet in
  CROCO, has to be migrated from MARS)

Default values for ``namsedim_diss`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_diss_insed``
     - ``.FALSE.``
     -
   * - ``l_fluxwat_IWS``
     - ``.FALSE.``
     -


.. _namsedim_diffusion:

&namsedim_diffusion: 

* **l_diffused**: set to .true. if taking into account dissolved
  diffusion in sediment and at the water/sediment interface
  (has no effect unless l_diss_insed = .true., cf :ref:`namsedim_diss <namsedim_diss>`)
* **dt_diffused**: time step for diffusion processes in sediment 
  (will in fact use the min between dt_diffused, dt_consolid 
  if l_consolid, dt_bioturb if l_bioturb)
* **choice_flxdiss_diffsed**: choice for expression of dissolved 
  fluxes at sediment-water interface

  * 1: Fick law: gradient between Cv_wat at dz(1)/2
  * 2: Fick law: gradient between Cv_wat at distance epdifi

* **xdifs1**: diffusion coefficients within the sediment
* **xdifsi1**: diffusion coefficients at the water sediment interface
* **epdifi**: diffusion thickness in the water at the sediment-water 
  interface
* **fexcs**: factor of eccentricity of concentrations in vertical fluxes 
  evaluation (.5 to 1) (numerical scheme for dissolved 
  diffusion/advection (by consolidation) in sediment) 

Default values for ``namsedim_diffusion`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_diffused``
     - ``.FALSE.``
     -
   * - ``dt_diffused``
     - ``500.0``
     - s
   * - ``choice_flxdiss_diffsed``
     - ``3``
     -
   * - ``xdifs1``
     - ``1.0e-8``
     -
   * - ``xdifsi1``
     - ``1.0e-6``
     -
   * - ``epdifi``
     - ``0.01``
     -
   * - ``fexcs``
     - ``0.5``
     -

.. _namsedim_bioturb:

&namsedim_bioturb: 

* **l_bioturb**: set to .true. if taking into account particulate 
  bioturbation (diffusive mixing) in sediment
* **l_biodiffs**: set to .true. if taking into account dissolved
  bioturbation diffusion in sediment
  (and the other _diss parameters below, effective only if
  l_diss_insed = .true., cf :ref:`namsedim_diss <namsedim_diss>`)
* **dt_bioturb**: time step for bioturbation processes in sediment 
  (will in fact use the min between dt_bioturb, dt_consolid 
  if l_consolid, dt_diffused if l_diffused)
* **subdt_bioturb**: sub time step for bioturbation processes in sediment 
  (< or = min(dt_bioturb, ..)) (will in fact use the min 
  between subdt_bioturb, subdt_consolid if l_consolid)
* **xbioturbmax_part**: max particular bioturbation coefficient by 
  bioturbation Db (in surface)
* **xbioturbk_part**: coef (slope) for part. bioturbation coefficient 
  between max Db at sediment surface and 0 at bottom
* **dbiotu0_part**: max depth beneath the sediment surface below which 
  there is no bioturbation
* **dbiotum_part**: sediment thickness where the part-bioturbation 
  coefficient Db is constant (max)
* **xbioturbmax_diss**: max diffusion coefficient by biodiffusion Db 
  (in surface)
* **xbioturbk_diss**: coef (slope) for biodiffusion coefficient between 
  max Db at sediment surface and 0 at bottom
* **dbiotu0_diss**: max depth beneath the sediment surface below which 
  there is no bioturbation
* **dbiotum_diss**: sediment thickness where the  
  diffsolved-bioturbation coefficient Db is constant (max)
* **frmud_db_min**: mud fraction limit (min) below which there is no 
  Biodiffusion
* **frmud_db_max**: mud fraction limit (max)above which the biodiffusion
  coefficient Db is maximum (muddy sediment)

Default values for ``namsedim_bioturb`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_bioturb``
     - ``.FALSE.``
     -
   * - ``l_biodiffs``
     - ``.FALSE.``
     -
   * - ``dt_bioturb``
     - ``600.0``
     - s
   * - ``subdt_bioturb``
     - ``30.0``
     - s
   * - ``xbioturbmax_part``
     - ``8.2e-12``
     -
   * - ``xbioturbk_part``
     - ``6.0``
     -
   * - ``dbiotu0_part``
     - ``0.1``
     -
   * - ``dbiotum_part``
     - ``0.1``
     -
   * - ``xbioturbmax_diss``
     - ``1.157e-9``
     -
   * - ``xbioturbk_diss``
     - ``6.0``
     -
   * - ``dbiotu0_diss``
     - ``0.1``
     -
   * - ``dbiotum_diss``
     - ``0.005``
     -
   * - ``frmud_db_min``
     - ``0.6``
     -
   * - ``frmud_db_max``
     - ``0.8``
     -

.. _namtempsed:

&namtempsed: (used only if l_diss_insed = .true., cf :ref:`namsedim_diss <namsedim_diss>`)

* **mu_tempsed1**: parameters used to estimate thermal diffusivity
  function of mud fraction 
* **mu_tempsed2**: parameters used to estimate thermal diffusivity
  function of mud fraction 
* **mu_tempsed3**: parameters used to estimate thermal diffusivity
  function of mud fraction 
* **epsedmin_tempsed**: sediment thickness limits for estimation heat  
  loss at bottom, if hsed < epsedmin_tempsed: heat loss 
  at sediment bottom = heat flux a sediment surface
* **epsedmax_tempsed**: sediment thickness limits for estimation heat
  loss at bottom, if hsed > epsedmax_tempsed: heat loss
  at sediment bottom = 0.

Default values for ``namtempsed`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``mu_tempsed1``
     - ``8.0e-7``
     -
   * - ``mu_tempsed2``
     - ``-1.4e-6``
     -
   * - ``mu_tempsed3``
     - ``9.0e-7``
     -
   * - ``epsedmin_tempsed``
     - ``0.2``
     -
   * - ``epsedmax_tempsed``
     - ``2.0``
     -

.. _namsedoutput:

&namsedoutput: 

* **l_outsed_nb_lay_sed**: boolean, set to true to output the number of sediment 
  layers (upper sediment layer index named ksma)
* **l_outsed_hsed**: boolean, set to true to output sediment height (m)
* **l_outsed_dzs**: boolean, set to true to output sediment layer thickness (m)
* **l_outsed_temp_sed**: boolean, set to true to output temperature in sediment 
  layers
* **l_outsed_salt_sed**: boolean, set to true to output salinity in sediment 
  layers
* **l_outsed_cv_sed**: boolean, set to true to output concentration of sediment
  class (kg/m3). Note that if the **l_out_subs_n** boolean of the class is
  set to false in the :ref:`SUBSTANCE namelist <substance_nml>`,
  the corresponding variable is not output
* **l_outsed_ws**: boolean, set to true to output settling velocity of sediment
  class (m/s). Note that it is not output for gravels, sands
  and if the **l_out_subs_n** boolean of the class is set to false
  in the :ref:`SUBSTANCE namelist <substance_nml>`
* **l_outsed_z0sed**: boolean, set to true to output skin roughness length (m)
* **l_outsed_z0hydro**: boolean, set to true to output hydrodynamic roughness 
  length (m)
* **l_outsed_tauskin**: boolean, set to true to output total bottom shear 
  stress (N/m2)
* **l_outsed_tauskin_cw**: boolean, set to true to output current bottom shear 
  stress and wave bottom shear stress (N/m2)
* **l_outsed_poro**: boolean, set to true to output porosity of sediment layers
* **l_outsed_toce**: boolean, set to true to output critical shear stress for
  each sediment class. Note that if the **l_out_subs_n** boolean of the class
  is set to false in the :ref:`SUBSTANCE namelist <substance_nml>`,
  the corresponding variable is not output
* **l_outsed_flx_s2w_w2s**: boolean, set to true to output erosion fluxes and 
  deposition fluxes (kg/m-2)
* **l_outsed_frmudsup**: boolean, set to true to output mud fraction in the 
  interface sediment/water layer
* **l_outsed_dzs_ksmax**: boolean, set to true to output the 
  interface sediment/water layer thickness (m)
* **l_outsed_pephm_fcor**: boolean, set to true to output the hindering exposure
  factor on critical shear stress for each class
* **l_outsed_theoric_active_layer**: boolean, set to true to output theoretical 
  active layer thickness according to Harris and
  Wiberg 1997
* **l_outsed_ero_details**: boolean, set to true to output time elapsed in the 
  cohesive/non-cohesive erosion regime and part of 
  erosion iterations in each regime
* **l_outsed_bedload**: boolean, set to true to output bedload components on 
  x and y axis (kg/m/s) and divergence of bedload fluxes
* **l_outsed_fsusp**: boolean, set to true to output the fraction of transport 
  in suspension
* **l_outsed_consolidation**: boolean, set to true to output consolidation 
  variables
* **choice_nivsed_out**: choice of saving output 

  * 1: all the layers (ksdmin to ksdmax) are saved 
    (k=1: bottom layer) (nk_nivsed_out, ep_nivsed_out,
    epmax_nivsed_out are not used)
  * 2: only save the nk_nivsed_out surficial layers  
    (k=1: layer most bottom) 
  * 3: each layer from the sediment surface are saved till the 
    thickness epmax_nivsed_out (which must be non zero 
    and > dzsmax (k=1: bottom layer) )
    This option is not recommended if l_dzsmaxuni=.False.
  * 4: 1 to 5 layers of constant thickness are saved; thickness
    are selected with ep_nivsed_out and concentrations are 
    interpolated to describe the sediment thickness
    (k=1: surface layer) the thickness of the bottom layer 
    (nk_nivsed_out+1) will vary depending on the total 
    thickness of sediment in the cell

* **nk_nivsed_out**: number of saved sediment layers 

  * unused if choice_nivsed_out = 1                     
  * <ksdmax if choice_nivsed_out = 2, 
  * unused if choice_nivsed_out = 3
  * <6 if choice_nivsed_out = 4, 

* **ep_nivsed_out()**: 5 values of sediment layer thickness (mm), 
  beginning with surface layer (used if choice_nivsed_out=4)
* **epmax_nivsed_out**: maximum thickness (mm) for output of each layer of 
  sediment (used if choice_nivsed_out=3). 
  Below the layer which bottom level exceed this thickness,
  an addition layer is an integrative layer till bottom

Default values for ``namsedoutput`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_outsed_nb_lay_sed``
     - ``.TRUE.``
     -
   * - ``l_outsed_hsed``
     - ``.TRUE.``
     -
   * - ``l_outsed_tauskin``
     - ``.TRUE.``
     -
   * - ``l_outsed_tauskin_cw``
     - ``.FALSE.``
     -
   * - ``l_outsed_poro``
     - ``.FALSE.``
     -
   * - ``l_outsed_dzs``
     - ``.TRUE.``
     -
   * - ``l_outsed_temp_sed``
     - ``.TRUE.``
     -
   * - ``l_outsed_salt_sed``
     - ``.TRUE.``
     -
   * - ``l_outsed_cv_sed``
     - ``.TRUE.``
     -
   * - ``l_outsed_ws``
     - ``.FALSE.``
     -
   * - ``l_outsed_toce``
     - ``.FALSE.``
     -
   * - ``l_outsed_flx_s2w_w2s``
     - ``.FALSE.``
     -
   * - ``l_outsed_pephm_fcor``
     - ``.FALSE.``
     -
   * - ``l_outsed_bedload``
     - ``.FALSE.``
     -
   * - ``l_outsed_fsusp``
     - ``.FALSE.``
     -
   * - ``l_outsed_frmudsup``
     - ``.FALSE.``
     -
   * - ``l_outsed_dzs_ksmax``
     - ``.FALSE.``
     -
   * - ``l_outsed_theoric_active_layer``
     - ``.FALSE.``
     -
   * - ``l_outsed_ero_details``
     - ``.FALSE.``
     -
   * - ``l_outsed_z0sed``
     - ``.FALSE.``
     -
   * - ``l_outsed_z0hydro``
     - ``.FALSE.``
     -
   * - ``l_outsed_consolidation``
     - ``.FALSE.``
     -
   * - ``choice_nivsed_out``
     - ``1``
     -
   * - ``nk_nivsed_out``
     - ``5``
     -
   * - ``ep_nivsed_out``
     - ``0., 0., 0., 0., 0.``
     - mm
   * - ``epmax_nivsed_out``
     - ``0.0``
     - mm

.. _namflocmod:

&namflocmod:

* **l_flocmod**: boolean, set to .true. to activate the FLOCMOD
  flocculation module for mud settling velocity
* **l_ADS**: set to .true. if aggregation by differential settling
* **l_ASH**: set to .true. if aggregation by shear
* **l_COLLFRAG**: set to .true. if fragmentation by collision
* **f_dp0**: primary particle size (default 4.e-6 m)
* **f_nf**: fractal dimension (default 2.0, usual range from 1.6 to 2.8)
* **f_nb_frag**: nb of fragments of equal size by shear fragmentation  
  (default 2.0 as binary fragmentation)
* **f_alpha**: flocculation efficiency parameter (default 0.15)
* **f_beta**: floc break up parameter (default 0.1)
* **f_ater**: ternary fragmentation factor: proportion of flocs 
  fragmented as half the size of the initial binary fragments 
  (0.0 if full binary fragmentation, 0.5 if ternary fragmentation)
* **f_ero_frac**: floc erosion (% of floc mass eroded) (default 0.05)
* **f_ero_nbfrag**: nb of fragments produced by erosion (default 2.0)
* **f_ero_iv**: fragment class (mud variable index corresponding to the 
  eroded particle size - typically 1)
* **f_mneg_param**: negative mass after flocculation/fragmentation 
  allowed before redistribution (default 0.001 g/l)
* **f_dmin_frag**: minimum diameter for fragmentation 
  (default 10e-6 microns)
* **f_cfcst**: fraction of mass lost by flocs if fragmentation by 
  collision .. (default: =3._rsh/16._rsh)
* **f_fp**: relative depth of inter particle penetration  
  (default =0.1) :cite:p:`mcanally_aggregation_1999`
* **f_fy**: floc yield strength  (default= 1.0e-10) :cite:p:`winterwerp_flocculation_2002`
* **f_collfragparam**: fraction of shear aggregation leading to
  fragmentation by collision (default 0.0, must be less
  than 1.0)

Default values for ``namflocmod`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``l_flocmod``
     - ``.FALSE.``
     -
   * - ``l_ASH``
     - ``.TRUE.``
     -
   * - ``l_ADS``
     - ``.FALSE.``
     -
   * - ``l_COLLFRAG``
     - ``.FALSE.``
     -
   * - ``f_dp0``
     - ``4.0e-6``
     - m
   * - ``f_nf``
     - ``2.0``
     -
   * - ``f_nb_frag``
     - ``2.0``
     -
   * - ``f_alpha``
     - ``0.15``
     -
   * - ``f_beta``
     - ``0.150``
     -
   * - ``f_ater``
     - ``0.0``
     -
   * - ``f_ero_frac``
     - ``0.0``
     -
   * - ``f_ero_nbfrag``
     - ``2.0``
     -
   * - ``f_ero_iv``
     - ``1``
     -
   * - ``f_mneg_param``
     - ``0.001``
     -
   * - ``f_dmin_frag``
     - ``1.0e-5``
     -
   * - ``f_cfcst``
     - ``0.1875``
     -
   * - ``f_fp``
     - ``0.1``
     -
   * - ``f_fy``
     - ``1.0e-10``
     -
   * - ``f_collfragparam``
     - ``0.01``
     -

.. _namdredging:

&namdredging: Namelist relative to dredging effect (see also: 
:ref:`Details on dredging effect <mustang_dredging_details>`)

* **dredging_location_file**: input netcdf file path containing :

  * dredging areas location and name 
  * dumping area location and name

  Note that in case of overlapping dredging areas, the deepest one is chosen
  during the simulation

* **dredging_settings_file**: parameters input file path containing association 
  between dredging area and dumping area and level limit for dredging
* **dredging_out_file**: output netcdf file path containing for every sediment 
  class and every dredging area the cumulated mass dredged
* **dredging_dumping_layer**: water layer where the mud and sand are dumped 
  (gravel are directly in deposit). Must be an integer between 1 and the number 
  of layer in water.
* **dredging_dt**: dredging time step (in seconds)
* **dredging_dt_out**: dredging output time step (in seconds, must be greater
  than dredging_dt)

Default values for ``namdredging`` parameters:

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Parameter
     - Default value
     - Notes
   * - ``dredging_location_file``
     - ``''``
     -
   * - ``dredging_settings_file``
     - ``''``
     -
   * - ``dredging_out_file``
     - ``''``
     -
   * - ``dredging_dumping_layer``
     - ``1``
     -
   * - ``dredging_dt``
     - ``3600.0``
     - s
   * - ``dredging_dt_out``
     - ``3600.0``
     - s


.. _mustang_init_file:

Input file: Initialization of the sediment cover
************************************************

If the initialization of sediment bed is not uniform ( spatially and vertically), 
the sediment cover is read from a netcdf file 
(see :ref:`Initialization <mustang_initialization>` for more details).

This netcdf file path is given in 
:ref:`MUSTANG namelist &namsedim_init <namsedim_init>` as follow: 

::

              filrepsed='./repsed.nc'


The netcdf file needs to have the concentration values under the 
names *NAME_sed*, with NAME corresponding to the names defined in the 
:ref:`SUBSTANCE namelist <substance_nml>`. 
The number of vertical levels (ksmi, ksma) and the layer thickness (DZS) also 
need to be defined. 
The file structure is similar to the RESTART netcdf file, and a CROCO RESTART
file can be used here.

If the file contains several time records, the **last** available record is
always used (whatever the value of the global **nrrec** namelist parameter,
which only controls the hydrodynamic restart record); if the file contains a
single time record, that record is used.

Header of an example sediment cover file: 

::

    dimensions:
         ni = 821 ;
         nj = 623 ;
         time = UNLIMITED ; // (1 currently)
             level = 10 ;
             variables:
         double latitude(nj, ni) ;
         double longitude(nj, ni) ;
         double time(time) ;
         double level(level) ;
         double ksmi(time, nj, ni) ;
         double ksma(time, nj, ni) ;
         double DZS(time, level, nj, ni) ;
         double temp_sed(time, level, nj, ni) ;
         double salt_sed(time, level, nj, ni) ;
         double GRAV_sed(time, level, nj, ni) ;
         double SAND_sed(time, level, nj, ni) ;
         double MUD1_sed(time, level, nj, ni) ;


If the dredging feature is used, this file must contains another variable
called dredg_hsed_init containing the initial sediment height to be able to 
retrieve bed rock position even in morphostatic simulation.

In this case, the header of a sediment cover file is: 

::

    dimensions:
         ni = 821 ;
         nj = 623 ;
         time = UNLIMITED ; // (1 currently)
             level = 10 ;
             variables:
         double latitude(nj, ni) ;
         double longitude(nj, ni) ;
         double time(time) ;
         double level(level) ;
         double ksmi(time, nj, ni) ;
         double ksma(time, nj, ni) ;
         double DZS(time, level, nj, ni) ;
         double temp_sed(time, level, nj, ni) ;
         double salt_sed(time, level, nj, ni) ;
         double GRAV_sed(time, level, nj, ni) ;
         double SAND_sed(time, level, nj, ni) ;
         double MUD1_sed(time, level, nj, ni) ;
         double dredg_hsed_init(time, nj, ni) ;



.. _mustang_wave_file: 

Input file: Wave 
****************

If cpp keys **WAVE_OFFLINE** and **MUSTANG** are activated, a netcdf file must 
be given in CROCO input file **croco.nml** as follow: 

::

  &croco_wave_offline
    wave_file = "wave.nc"
  /


Significant wave height, wave period, wave direction and bottom orbital velocity 
are read in this NetCDF file. Note that the significant wave height 
(or wave amplitude) has to be given for now but is not used to 
compute the bed shear stress. 

The NetCDF file should have a temporal window at least covering the simulation 
period. Temporal interpolation is made between
each time step in the file. 
**If your configuration includes wetting-drying effects, be careful with values 
on land and do not use negative values**. We advise you to set hs, dir and 
ubr to 0 and t01 to 10 (to avoid division by zero). 


Header of an example wave file: 

::

    dimensions:
        wwv_time = UNLIMITED ; // (25 currently)
        eta_rho = 132 ;
        xi_rho = 182 ;
    variables:
        double dir(wwv_time, eta_rho, xi_rho) ;
            dir:_FillValue = 0s ;
        double hs(wwv_time, eta_rho, xi_rho) ;
            hs:_FillValue = 0s ;
        double t01(wwv_time, eta_rho, xi_rho) ;
            t01:_FillValue = 10s ;
        double ubr(wwv_time, eta_rho, xi_rho) ;
            ubr:_FillValue = 0s ;
        double uubr(wwv_time, eta_rho, xi_rho) ;
            uubr:_FillValue = 0s ;
        double vubr(wwv_time, eta_rho, xi_rho) ;
            vubr:_FillValue = 0s ;
        double wwv_time(wwv_time) ;


.. _mustang_river_file: 

Input file: Solid discharge in rivers
*************************************

If the CPP keys **PSOURCE_NCFILE** and **PSOURCE_NCFILE_TS** are activated, a NetCDF 
file must be given in the CROCO input file **croco.nml** as follows: 

::

  &croco_psource
    psource_Nsrc = 2
  /

  &croco_psource_ncfile_data
    psource_qbarname = "psource.nc"
    ! Loire 
    psource_Isrc(   1) =   167, psource_Jsrc(   1) =    56, psource_Dsrc(   1) =     0, psource_qbardir(   1) =    -1 
    ! Vilaine_arzal
    psource_Isrc(   2) =    91, psource_Jsrc(   2) =    99, psource_Dsrc(   2) =     0, psource_qbardir(   2) =    -1
  /

  &croco_psource_tracer
    psource_Lsrc(1,1) = T        ! River #1, tracer #1 (temperature)
    psource_Lsrc(1,2) = T        ! River #1, tracer #2 (salinity)
    psource_Lsrc(1,3) = T        ! River #1, tracer #3 (GRAV)
    psource_Lsrc(1,4) = T        ! River #1, tracer #4 (SAND)
    psource_Lsrc(1,5) = T        ! River #1, tracer #5 (MUD)
    psource_Lsrc(2,1) = T        ! River #2, tracer #1 (temperature)
    psource_Lsrc(2,2) = T        ! River #2, tracer #2 (salinity)
    psource_Lsrc(2,3) = T        ! River #2, tracer #3 (GRAV)
    psource_Lsrc(2,4) = T        ! River #2, tracer #4 (SAND)
    psource_Lsrc(2,5) = T        ! River #2, tracer #5 (MUD)
    psource_Tsrc0(1,1) = 20.0    ! River #1, tracer #1 (temperature)
    psource_Tsrc0(1,2) = 15.0    ! River #1, tracer #2 (salinity)
    psource_Tsrc0(1,3) = 0.      ! River #1, tracer #3 (GRAV)
    psource_Tsrc0(1,4) = 0.      ! River #1, tracer #4 (SAND)
    psource_Tsrc0(1,5) = 0.      ! River #1, tracer #5 (MUD)
    psource_Tsrc0(2,1) = 20.0    ! River #2, tracer #1 (temperature)
    psource_Tsrc0(2,2) = 15.0    ! River #2, tracer #2 (salinity)
    psource_Tsrc0(2,3) = 0.      ! River #2, tracer #3 (GRAV)
    psource_Tsrc0(2,4) = 0.      ! River #2, tracer #4 (SAND)
    psource_Tsrc0(2,5) = 0.      ! River #2, tracer #5 (MUD)
  /



This file is in NetCDF format. It reads the concentration values 
(T, S and sediment) in get_psource_ts.F.

The name of the sediment variable must match the name chosen in 
:ref:`SUBSTANCE namelist <substance_nml>`, in the example below: MUD1.

Header of an example source file: 

::

        dimensions:
            qbar_time = 7676 ;
            n_qbar = 6 ;
            runoffname_StrLen = 30 ;
            temp_src_time = 8037 ;
            salt_src_time = 8037 ;
            MUD1_src_time = 7676 ;
                variables:
            double qbar_time(qbar_time) ;
                qbar_time:long_name = "runoff time" ;
                qbar_time:units = "days" ;
                qbar_time:cycle_length = 0 ;
                qbar_time:long_units = "days since 1900-01-01" ;
            double Qbar(n_qbar, qbar_time) ;
                Qbar:long_name = "runoff discharge" ;
                Qbar:units = "m3.s-1" ;
            char runoff_name(n_qbar, runoffname_StrLen) ;
            double temp_src_time(temp_src_time) ;
                temp_src_time:cycle_length = 0 ;
                temp_src_time:long_units = "days since 1900-01-01" ;
            double salt_src_time(salt_src_time) ;
                salt_src_time:cycle_length = 0 ;
                salt_src_time:long_units = "days since 1900-01-01" ;
            double temp_src(n_qbar, temp_src_time) ;
                temp_src:long_name = "runoff temperature" ;
                temp_src:units = "Degrees Celsius" ;
            double salt_src(n_qbar, salt_src_time) ;
                salt_src:long_name = "runoff salinity" ;
                salt_src:units = "psu" ;
            double MUD1_src_time(MUD1_src_time) ;
                MUD1_src_time:long_name = "runoff time" ;
                MUD1_src_time:units = "days" ;
                MUD1_src_time:long_units = "days since 1900-01-01" ;
            double MUD1_src(n_qbar, MUD1_src_time) ;


.. _mustang_outputs:

Output options
**************

Outputs for sediment variables are written directly by CROCO or XIOS. 

Two options are available:

* Classic NetCDF outputs
* XIOS output

Classic NetCDF CROCO output
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Classic NetCDF CROCO output can be used to have MUSTANG variables.

The selection is done by the :ref:`namsedoutput <namsedoutput>` namelist.

Note that if l_out_subs_n boolean of the class is set to false in 
:ref:`SUBSTANCE namelist <substance_nml>` the corresponding variables 
are not output.


XIOS Outputs
^^^^^^^^^^^^

XIOS (#define XIOS) can be configured to output the same variables as the 
classic NetCDF output.

Here is an example of an XML field file for a case with four sediment classes
named GRAV, SAND, MUD and MUD2 for the preselected output booleans in 
:ref:`namsedoutput <namsedoutput>` namelist. 
The id of each field has to be consistent with the given name of the sediment.

::

      <field id="GRAV" long_name="Sediment concentration in the water column" unit="g/l" grid_ref="rho_3D" />
      <field id="SAND" long_name="Sediment concentration in the water column" unit="g/l" grid_ref="rho_3D"/>
      <field id="MUD" long_name="Sediment concentration in the water column" unit="g/l" grid_ref="rho_3D" />
      <field id="MUD2" long_name="Sediment concentration in the water column" unit="g/l" grid_ref="rho_3D" />
      <field id="GRAV_sed" long_name="Sediment concentration in the seabed" unit="g/l" grid_ref="b_3D"/>
      <field id="SAND_sed" long_name="Sediment concentration in the seabed" unit="g/l" grid_ref="b_3D"/>
      <field id="MUD_sed" long_name="Sediment concentration in the seabed" unit="g/l" grid_ref="b_3D"/>
      <field id="MUD2_sed" long_name="Sediment concentration in the seabed" unit="g/l" grid_ref="b_3D"/>
      <field id="temp_sed" long_name="Temperature in the seabed" unit="Celsius" grid_ref="b_3D"/>
      <field id="salt_sed" long_name="Salinity in the seabed" unit="PSU" grid_ref="b_3D"/>
      <field id="dzs" long_name="Sediment layer thickness" unit="m" grid_ref="b_3D"/>
      <field id="z0sed" long_name="Skin roughness length" unit="m"/>
      <field id="z0hydro" long_name="Hydrodynamic roughness length" unit="m"/>
      <field id="tauskin" long_name="Total bottom shear stress" unit="N meter-2"/>
      <field id="tauskin_c" long_name="Current-induced bottom shear stress" unit="N meter-2"/>
      <field id="tauskin_w" long_name="Wave-induced bottom shear stress" unit="N meter-2"/>
      <field id="hsed" long_name="Bottom thickness" unit="m"/>
      <field id="ksma" long_name="Upper sediment layer index" unit="no unit"/>

Other fields are available depending on :ref:`namsedoutput <namsedoutput>`
namelist and the ``l_erosion_by_class`` namelist flag:

* settling velocities for sediment of type MUD if l_outsed_ws is set to True :

  ::

      <field id="MUD_ws" long_name="Settling velocity" unit="m/s" grid_ref="rho_3D" />

* critical shear stress if l_outsed_toce is set to True :

  ::

      <field id="MUD_toce" long_name="critical shear stress" unit="N/m2"/>


* erosion and deposition fluxes if l_outsed_flx_s2w_w2s is set to True :

  ::

      <field id="MUD_flx_s2w" long_name="erosion flux" unit="kg.m-2"/>
      <field id="MUD_flx_w2s" long_name="deposition flux" unit="kg.m-2"/>
      <field id="flx_s2w_noncoh" long_name="erosion flux of non-cohesive sediments (sum: isand1 to isand2)" unit="kg.m-2"/>
      <field id="flx_w2s_noncoh" long_name="deposition flux of non-cohesive sediments (sum: isand1 to isand2)" unit="kg.m-2"/>
      <field id="flx_s2w_coh" long_name="erosion flux of cohesive sediments (sum: imud1 to imud2)" unit="kg.m-2"/>
      <field id="flx_w2s_coh" long_name="deposition flux of cohesive sediments (sum: imud1 to imud2)" unit="kg.m-2"/>



* mud fraction in the upper sediment layer if l_outsed_frmudsup is set to True :

  ::

      <field id="frmudsup" long_name="mud fraction in the ksmax layer" unit="no unit"/>

* layer thickness in the upper sediment layer if l_outsed_dzs_ksmax is set to True :

  ::

      <field id="dzs_ksmax" long_name="layer thickness at sediment surface" unit="m"/>

* if l_outsed_ero_details is set to True (populated for both erosion
  algorithms; ``tero_noncoh``/``pct_iter_noncoh`` only ever get a
  non-zero value with l_erosion_by_class=.TRUE., since there is no
  separate non-cohesive regime otherwise) :

  ::

      <field id="tero_noncoh" long_name="time elapsed in the non-cohesive erosion regime" unit="h"/>
      <field id="tero_coh" long_name="time elapsed in the cohesive erosion regime" unit="h"/>
      <field id="pct_iter_noncoh" long_name="part of erosion iterations in the non-cohesive regime" unit="percent"/>
      <field id="pct_iter_coh" long_name="part of erosion iterations in the cohesive regime" unit="percent"/>
      <field id="niter_ero" long_name="number of iterations in sed_erosion during time step" unit="no unit"/>

* if l_erosion_by_class:

  * if l_outsed_pephm_fcor is set to True :

    ::

        <field id="SAND_pephm_fcor" long_name="Hindering exposure factor on toce" unit="no unit"/>

  * if l_outsed_theoric_active_layer is set to True :

    ::

        <field id="theoric_active_layer" long_name="Theoretical active layer thickness Harris and Wiberg 1997" unit="m"/>


* if l_erosion_by_class and l_outsed_bedload :

  ::

    <field id="SAND_flx_bx" long_name="Bedload flux along x-axis" unit="kg/m/s"/>
    <field id="SAND_flx_by" long_name="Bedload flux along y-axis" unit="kg/m/s"/>
    <field id="SAND_bil_bedload" long_name="Divergence of bedload flux" unit="kg.m-2"/>
    <field id="SAND_fsusp" long_name="fraction of transport in suspension" unit="no unit"/>
    <field id="flx_bx_int" long_name="Total bedload flux along x-axis" unit="kg/m/s"/>
    <field id="flx_by_int" long_name="Total bedload flux along y-axis" unit="kg/m/s"/>
    <field id="bil_bedload_int" long_name="Divergence of total bedload flux" unit="kg.m-2"/>

* if l_outsed_consolidation and l_dyn_insed :

  ::

      <field id="loadograv" long_name="excess of interstitial water pressure in the middle of the layer" unit="-" grid_ref="b_3D"/>
      <field id="sigmadjge" long_name="sigma unseparated (without the share of water)" unit="-" grid_ref="b_3D"/>
      <field id="sigmapsg" long_name="effective stress (transmitted from grain to grain)" unit="-"grid_ref="b_3D"/>
      <field id="stateconsol" long_name="state of consolidation indicator" unit="-" grid_ref="b_3D"/>
      <field id="permeab" long_name="permeability" unit="-" grid_ref="b_3D"/>
      <field id="hinder" long_name="shackling sand / gravel between 0 and 1'" unit="-" grid_ref="b_3D"/>
      <field id="sed_rate" long_name="advection speed of mud particles" unit="-" grid_ref="b_3D"/>
      <field id="dtsdzs" long_name="dtsdzs" unit="-" grid_ref="b_3D"/>



.. _available_cppkeys:

Available CPP keys
******************

The compulsory CPP keys to use MUSTANG in CROCO:

* **MUSTANG**: activate module MUSTANG
* **SUBSTANCE**: activate module SUBSTANCE  
* **SALINITY**: needed for SUBSTANCE 
* **TEMPERATURE**: needed for SUBSTANCE 

The optional CPP keys, to choose processes:

* **MORPHODYN**: to activate morphodynamics
  (**l_morphocoupl** must also be set to .true., see 
  :ref:`Morphodynamic <mustang_morphodynamic>`)
* **SED_DENS**: to activate the effect of suspended sediment on the density, 
  see :ref:`Effect on density <mustang_sed_dens>`
* **WAVE_OFFLINE**: to use wave in bed shear stress computation,
  see :ref:`wave skin friction <mustang_waveskinfriction>`
* **PSOURCE_NCFILE** and **PSOURCE_NCFILE_TS**: to read solid discharge in
  rivers from NetCDF files


.. _technicaldocumentation:

MUSTANG technical documentation
-------------------------------

Overall architecture of the module
**********************************

To compute sediment behavior, MUSTANG executes the following steps:

* :ref:`Initialization <mustang_initialization>` of sediment variables from 
  input files
* :ref:`Temporal loop <mustang_temporal_loop>` with a sequence of forcing update, 
  erosion phase, exchange between sediment and water, deposition phase, 
  morphodynamic update and call to output feature

The MUSTANG module is integrated into the CROCO code. It is composed of elements 
added to the existing code in a MUSTANG directory. The interface between the 
sedimentary module and the hydrodynamic code is done via :

* plug_MUSTANG_CROCO.F90 which makes the 4 main subroutines available to the 
  rest of the code :

  * mustang_init_main: initialization
  * mustang_update_main: update of forcing and erosion phase
  * mustang_deposition_main: deposition phase
  * mustang_morpho_main: to apply morphodynamic

* modification of CROCO files :

  * Initialization in main.F
  * Main calls in step.F
  * Treatment of settling and sediment/water exchanges in step3d_t.F
  * Input features in read_inp.F
  * Output features in: XIOS/send_xios_diags.F, OCEAN/wrt_his.F,
    OCEAN/wrt_rst.F, OCEAN/wrt_sta.F, OCEAN/nc_sta.h, 
    OCEAN/ncscrum.h, OCEAN/nf_read.h, OCEAN/fillvalue.F, step_sta.F, sta.h
  * Wave forcing in OCEAN directory in files:  forces.h, get_vbc.F, get_wwave.F,
    init_arrays.F, init_scalars.F
  * Test cases in OCEAN/ana_grid.F and OCEAN/ana_initial.F
  * Compilation and dimension in OCEAN directory in files:  Makefile, 
    jobcomp, param.h, cppdefs.h, cppdefs_dev.h


Roughly, all sediment calculations are done in the MUSTANG Fortran files, 
except for the advection part which is intimately linked to step3d_t.F.
Modifications in CROCO files are mostly for I/O features or test cases
analytical forcing.


.. _mustang_initialization:

Initialization
**************

The initialization must be done for water column variables and sediment bed 
variables.

In the water column, the initialization is done from an initial file if provided 
(see hydrodynamic code).
If there is no initial file, the water concentrations are initialized
from a uniform value in the :ref:`SUBSTANCE namelist <substance_nml>`.

To initialize the sediment cover, two options are available:

* Uniform sediment cover

  In paraMUSTANG*.txt: ::

      l_unised = .true.  ! boolean set to true for a uniform bottom initialization
      hseduni = 0.03     ! initial uniform sediment thickness(m)
      cseduni= 1500.0    ! initial sediment concentration
      ksmiuni = 1        ! lower grid cell indices in the sediment
      ksmauni = 10       ! upper grid cell indices in the sediment

  And then, the fraction of each sediment variable in the seafloor is 
  defined with *cini_sed_n()* in parasubstance_MUSTANG.txt

* Read the sediment cover from a NetCDF file (format of a RESTART file, 
  see :ref:`input file for sediment cover <mustang_init_file>`)



.. _mustang_temporal_loop:

Temporal loop
*************

In the temporal loop of the CROCO model, the main calls to MUSTANG routines are in 
step3D_t_thread.

::

           call prestep3D_thread()
           call step2d_thread()
           call step3D_uv_thread()
           call step3D_t_thread()
           ----> call mustang_update_main()
           ----> call step3d_t
           -----------------> #  include "t3dmix_tridiagonal_settling.h"
           ----> CALL mustang_deposition_main
           ----> CALL mustang_morpho_main


The erosion and deposition phases are sequenced at each time step:

* erosive phase is treated before the call to step3d_t 
  (treatment of vertical advection). 
  This phase contains: 

  * calculation of the :ref:`roughness <mustang_roughness>` and :ref:`bottom shear stress <mustang_shearstress>`, 
  * calculation of the :ref:`erosion fluxes <mustang_erosionfluxes>` for each class 
  * evolution of the sedimentary bed from erosion: :ref:`erosion layer management <mustang_erosionlayer>`
  * calculation of the tendency to deposition :ref:`deposit fluxes <mustang_depositfluxes>`.

* exchanges from the water column point of view are processed in step3d_t via 
  "t3dmix_tridiagonal_settling.h" and compute also the effective deposit fluxes
* deposit step is processed after the call to step3d_t. This phase includes 

  * calculation of the deposit for each class, 
  * evolution of the sedimentary bed: 
    :ref:`deposition layer management <mustang_depositlayer>`

* :ref:`morphodynamic <mustang_morphodynamic>` coupling.

The calculations are carried out cell by cell by considering most of the 
sedimentary variables at the center of the cell. The majority of the 
calculations are therefore carried out in 1DV.
Certain calculations must however be carried out taking into account the 
adjacent meshes:

* calculate skin stress has current are computed on the mesh edges
* calculate the slope of the bottom and the coefficients necessary to take into 
  account its effect on transport by bedload
* calculate the correction of horizontal sand fluxes 
* calculate the fluxes entering a cell induced by bedload and suspension 
  transport

**TODO**: add a scheme to explain the two main phases: erosion/deposit

.. _mustang_roughness:

Roughness length
****************

MUSTANG uses the **grain roughness length** to evaluate the moving conditions of 
particles.

MUSTANG can also compute a **form roughness length** to account for ripple 
effects on the flow and transmit it to the hydrodynamic code (here CROCO).

The **grain roughness length** can be:

* constant in time and uniform in space with **l_z0seduni** = .TRUE., in this 
  case, the skin roughness length is equal to z0seduni namelist value 
  (see :ref:`namelist namsedim_bottomstress <namsedim_bottomstress>`)
* variable in time and space with **l_z0seduni** = .FALSE., in this case, the
  skin roughness length is computed at each time step from sediment bed
  composition in each cell (i,j) :

  * if sediment is not present, then z0sed = z0sedbedrock
    (see :ref:`z0sedbedrock in namsedim_bottomstress <namsedim_bottomstress>`)
  * if sediment is present, z0sed is computed as a blend between a grain
    (sand/gravel) roughness and a minimum (mud) roughness, weighted by
    their respective mass fraction in the superficial sediment layer:

    * the grain roughness is computed from a Nikuradse formulation
      (z0gravsan = diam/12), with diam corresponding to the ponderate
      sum of gravel and sand diameter over the whole superficial layer
      composition:

      :math:`diam = \sum_{n=igrav1}^{isand2} cv_{sed}(n,kmax)/c_{sedtot}(n,kmax) * diameter(n)`

    * the resulting skin roughness length is then:

      :math:`z0sed = \max(z0sedmin,\ z0gravsan \cdot fracgravsan + z0sedmin \cdot fracmud)`

      with *fracgravsan* and *fracmud* the mass fractions of gravel+sand
      and mud in the superficial sediment layer, and **z0sedmin** the
      minimum (i.e. mud) bed roughness
      (see :ref:`z0sedmin in namsedim_bottomstress <namsedim_bottomstress>`)

The **form roughness length** is computed and sent to CROCO
only if l_z0hydro_coupl (at each time step) or l_z0hydro_coupl_init 
(just at initialization) :

* if there is no sediment, z0hydro = z0_hydro_bed 
  (see :ref:`z0_hydro_bed in namsedim_bottomstress <namsedim_bottomstress>`)
* if there is sediment :
  
  * if there is more than 30% of mud in the first centimeter of sediment, 
    z0hydro = z0_hydro_mud 
    (see :ref:`z0_hydro_mud in namsedim_bottomstress <namsedim_bottomstress>`)
  * else the weighted diameter of sand is used and 
    z0hydro = coef_z0_coupl * weighted diameter of sand
    (see :ref:`coef_z0_coupl in namsedim_bottomstress <namsedim_bottomstress>`). 
    Note that gravel is not taken into account here




.. _mustang_shearstress:

Shear stress
************

The shear-stress skin friction is computed following these steps:

* compute current skin friction
* if the CPP key WAVE_OFFLINE is activated, compute wave skin friction  
* if the CPP key WAVE_OFFLINE is activated, compute the combination of current 
  and wave skin friction

.. figure:: figures/mustang/shear_stress.png
    :width: 12cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/shear_stress_opt.png
   :width: 12cm
   :align: center

**Current skin friction**

Current skin friction is computed from the friction velocity using a 
logarithmic profile. The friction velocity :math:`u^*` is computed from 
roughness length z0 and current components (bottom (u,v) or barotropic 
(ubar,vbar)) using a logarithmic profile:

:math:`u^* = \frac{\kappa \cdot \sqrt{u^2+v^2}} {ln(\frac{z} {z0})}` 
with :math:`z`, height of the bottom cell. 

or 

:math:`u^* = \frac{\kappa \cdot \sqrt{ubar^2+vbar^2}} {ln(\frac{z} {e \cdot z0})}` 
with :math:`z`, the water height. 

Current skin friction is computed using :
:math:`tauskin\_current = \rho_w \cdot (u^*)^2`


The following options are available:

* **l_tauskin_center**, if True, compute :math:`u^*` directly at (rho) location 
  (center of the cell) using immediate u,v components. This option uses 4 points 
  of current components. If False, compute :math:`u^*` 
  components at (u,v) locations first and 
  then at the center of the cell. This option uses 12 points of current 
  components.
* **l_tauskin_ubar** compute :math:`u^*` using ubar,vbar value instead of 
  bottom layer u,v values.
* **l_tauskin_upwind**: depending on current direction, use only component 
  upwind (not combinable with **l_tauskin_center** == True). 
  This option uses 8 to 12 points of current components.
* **BBL**, activated by CPP key: computation is done via the BBL module of CROCO 
  using a constant roughness (corresponding to a 160-micron diameter).
  **This option is not recommended** with MUSTANG due to constant roughness.

.. figure:: figures/mustang/tauskin.png    
    :width: 14cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/tauskin_opt.png
    :width: 14cm
    :align: center


.. _mustang_waveskinfriction:

**Wave skin friction**

Wave skin friction is computed using Soulsby (1997) formula.

:math:`tauskin\_wave = \frac{1} {2} \cdot \rho_w \cdot f_w \cdot Uwave^2` 

With 

*   :math:`f_w` equal to **fricwav** 
    :ref:`namelist namsedim_bottomstress <namsedim_bottomstress>` 
    value or computed from :ref:`WAVE_OFFLINE file <mustang_wave_file>`
    variables (:math:`Uwave` and :math:`Pwave`) and roughness if **l_fricwave** 
    :ref:`namelist namsedim_bottomstress <namsedim_bottomstress>`  
    value is True using 
    :math:`f_w = 1.39 \cdot (\frac{Uwave \cdot Pwave} {2 \cdot \pi \cdot z0sed}) ^ {-0.52}`
*   :math:`Uwave` and :math:`Pwave` are read from the :ref:`WAVE_OFFLINE file <mustang_wave_file>` 


**Combination of current and wave stresses**

Combination of current and wave stresses is done from :cite:t:`Soulsby1997` 
(Dynamics of marine sands - eq.69 and 70 page 92), :math:`tauskin` equal 
to :math:`tau\_max`

:math:`tau\_mean = tauskin\_current \cdot \left( 1 + 1.2 \cdot \left( \frac{tauskin\_wave} { tauskin\_current + tauskin\_wave} \right)^{3.2} \right)`

:math:`tau\_max = \sqrt{ \left( tau\_mean + tauskin\_wave \cdot |cos(phi)| \right)^2+ \left(tauskin\_wave \cdot |sin(phi)| \right)^2 }`

With :math:`phi` angle between current and wave.

.. note::

    abs() is used on cos() and sin() because of alternative direction of tau_w
    in the vector
    addition of tau_c and tau_w (see :cite:t:`Soulsby1997`
    (Dynamics of marine sands - figure 16 page 89))

.. note::

    :math:`phi`, the angle between current and wave, is always computed
    from the depth-averaged current (ubar, vbar), whatever the
    **l_tauskin_ubar** setting used for the current skin friction
    magnitude (:math:`tauskin\_current`, near-bed current by default, see
    above).

    :math:`tauskin` (:math:`tau\_max`) is only a scalar magnitude: it
    carries the wave contribution, but has no x/y components. The
    directional components **tauskin_x**, **tauskin_y** (and
    **tauskin_c**) stay current-only (same current field as
    :math:`tauskin\_current`, so near-bed by default, or ubar/vbar if
    **l_tauskin_ubar** is set) and are not recombined with the wave
    direction.

    As a consequence, in the :ref:`Bedload transport <mustang_bedload>`
    formulation, which uses :math:`tauskin` for the transport magnitude
    but **tauskin_x/tauskin_c** and **tauskin_y/tauskin_c** to orient the
    flux, a wave forcing increases the bedload transport rate but does
    not rotate its direction towards the wave propagation direction
    (unlike the :ref:`Van der A wave bedload contribution
    <mustang_vandera>`, which is explicitly oriented along the wave
    direction).


Settling
********

The settling process is taken into account during the advection-diffusion 
scheme in the water column and in the exchange from water to sediment via the 
deposit fluxes. 

.. _mustang_settlingvelocity:

**Settling velocity modelling strategy**

.. figure:: figures/mustang/settling.png
    :width: 15cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/settling_opt.png
   :width: 15cm
   :align: center

The settling velocity is the main 
variable of the settling process and is modelled differently for each substance 
type :

* GRAV: gravels are not transported in suspension, they have no settling 
  velocity because they are not in the water column

* SAND: sands have a constant settling velocity computed directly from :cite:t:`Soulsby1997`
  using their diameters defined in the :ref:`SUBSTANCE namelist &nmlsands <nmlsands>` (diam_n). 
  
  :math:`Ws = 10^{-6} \cdot \frac{(107.33 + 1.049 \cdot Dstar^3 )^{0.5} -10.36}{D}`
  
  With :math:`Dstar = D \cdot 10^4 \cdot (g\cdot(\frac{\rho_s}{\rho_w}-1))^\frac{1}{3}`
  the dimensionless diameter of sediment and :math:`D` the diameter of the sediment class,
  :math:`\rho_w` the water density and :math:`\rho_s` the sediment density.
  
  The resulting settling velocity could be high.

* MUD and Non Constitutive Particulate substances: the settling velocity 
  can vary in time and space
  depending on the parameters chosen by the user in 
  :ref:`SUBSTANCE namelist &nmlmuds <nmlmuds>`: ws_free_opt_n(), ws_free_min_n(), 
  ws_free_max_n(), ws_free_para_n(1:4,num substance), ws_hind_opt_n(), 
  ws_hind_para_n(1:2,num substance) ) or by cpp key for flocculation module 
  (see :ref:`Flocculation <mustang_flocculation>`)
  
  If the flocculation module is not used, the settling velocity is the result of the 
  choices for ws_free_opt_n and ws_hind_opt_n in the :ref:`SUBSTANCE namelist &nmlmuds <nmlmuds>`
  and is computed for every cell "i,j" and layer "k" in the water domain.
  
  :math:`Ws = max( ws\_free\_min\_n\ ;\ min( ws\_free\_max\_n\ ;\ Ws_{free} \cdot Hind))`

  See appropriate chapters for details on :ref:`free settling velocity <mustang_free_settling_velocity>` 
  and :ref:`hindered settling parameter <mustang_hindered_settling_parameter>`.

* Sorbed substances: the settling velocity of sorbed substance is the same as 
  the particulate substance to which it is associated

* Dissolved and fixed substances: no settling velocity

.. _mustang_free_settling_velocity:


**Free settling velocity**

:math:`Ws_{free}` the free settling velocity is computed from :

* if  ws_free_opt_n = 0: constant value, :math:`Ws_{free} = ws\_free\_min\_n`

* if  ws_free_opt_n = 1: formulation of :cite:t:`van_leussen_estuarine_1994`,  
  :math:`Ws_{free} = kC^m \cdot \frac{1 + aG}{1 + b G^2}`
    
  With :

  * :math:`k = ws\_free\_para\_n(1)` (= 0.0005 in the reference)
  * :math:`m = ws\_free\_para\_n(2)` (= 1.2 in the reference)
  * :math:`a = ws\_free\_para\_n(3)` (= 0.3 in the reference)
  * :math:`b = ws\_free\_para\_n(4)` (= 0.09 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer
  * :math:`G = \sqrt{ \frac{turbulence\ dissipation\ rate}{vertical\ viscosity\ coefficient}}` = turbulence energy

* if  ws_free_opt_n = 2: formulation of :cite:t:`winterwerp_1999`, 
  :math:`Ws_{free} = \frac{1}{18} \cdot \frac{( \rho_s - \rho_w)g}{\rho_w \nu} \cdot Dp^{3-nf} \cdot De^{nf-1}`

  With :

  * :math:`De = max( Dp + \frac{ka \cdot C}{kb \cdot \sqrt{G}}\ ;\ \sqrt{\frac{\nu}{G}})`
  * :math:`Dp = ws\_free\_para\_n(1)` =  Primary Particle Diameter, (= 4.10-6 in the reference)
  * :math:`ka = ws\_free\_para\_n(2)` = aggregation factor, (= 14.6 in the reference)
  * :math:`kb = ws\_free\_para\_n(3)` = breakup factor, (= 30000 in the reference)
  * :math:`nf = ws\_free\_para\_n(4)` = fractal dimension, (= 2 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer
  * :math:`G = \sqrt{ \frac{turbulence\ dissipation\ rate}{vertical\ viscosity\ coefficient}}` = turbulence energy
  * :math:`\nu = 0.00000102\ m^2/s` = water kinematic viscosity
  * :math:`g` = gravity
  * :math:`\rho_s` = sediment density
  * :math:`\rho_w` = water density

* if  ws_free_opt_n = 3: formulation of :cite:t:`wolanski_mixing_1989`,
  :math:`Ws_{free} = kC^m`
    
  With :

  * :math:`k = ws\_free\_para\_n(1)` (= 0.01 in the reference)
  * :math:`m = ws\_free\_para\_n(2)` (= 2.1 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer


.. _mustang_hindered_settling_parameter:

**Hindered settling parameter**

:math:`Hind` the hindered settling parameter is computed from :

* if  ws_hind_opt_n = 0:  no hindered effect, :math:`Hind = 1`

* if  ws_hind_opt_n = 1: formulation of Scott, 1984,
  :math:`Hind = (1- \phi)^m`

  With :

  * :math:`\phi = min(1\ ;\ \frac{C}{cgel})`
  * :math:`C` = Sum of concentration of MUD substances in the layer
  * :math:`cgel = ws\_hind\_para\_n(1)` (= 40 in the reference)
  * :math:`m = ws\_hind\_para\_n(2)` (= 4.5 in the reference)

* if  ws_hind_opt_n = 2: formulation of :cite:t:`winterwerp_flocculation_2002`,
  :math:`Hind = (1 - \phi_v)^m \cdot \frac{(1 - \phi)}{(1 + 2.5 \phi_v)}`

  With :

  * :math:`\phi = \frac{C}{\rho_s}`
  
  * If ws_free_opt_n is not 2 then :math:`\phi_v = \frac{C}{cgel}`
  * If ws_free_opt_n is 2 then :math:`\phi_v = \phi \cdot (\frac{De}{Dp})^{3-nf}`

    * :math:`De = max( Dp + \frac{ka \cdot C}{kb \cdot \sqrt{G}}\ ;\ \sqrt{\frac{\nu}{G}})`
    * :math:`Dp = ws\_free\_para\_n(1)` =  Primary Particle Diameter, 
      (= 4.10-6 in the reference)
    * :math:`nf = ws\_free\_para\_n(4)` = fractal dimension, (= 2 in the reference)

  * :math:`cgel = ws\_hind\_para\_n(1)` (= 40 in the reference)
  * :math:`m = ws\_hind\_para\_n(2)` (= 1 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer
  * :math:`\rho_s` = sediment density


* if  ws_hind_opt_n = 3: formulation of :cite:t:`wolanski_mixing_1989`,
  this formulation has to be combined with ws_free_opt_n = 3.
  
  If ws_free_opt_n is not 3 then no hindered effect :math:`Hind = 1`
    
  If ws_free_opt_n is 3 then :math:`Hind = \frac{1}{(C^2+b_w^2)^{m_w}}`

  With :

  * :math:`b_w = ws\_hind\_para\_n(1)` (= 2 in the reference)
  * :math:`m_w = ws\_hind\_para\_n(2)` (= 1.46 in the reference)
  * :math:`C` = Sum of concentration of MUD substances in the layer


.. _mustang_highsettlingvelocities:

**Treatment of high settling velocities: SAND variables**

For high settling velocities, most of the sediment is concentrated in a thin layer near 
the bottom. The thickness of the bottom water layer may be unsuitable for representing the 
concentration at the bottom correctly. This could lead to an underestimation of deposit fluxes and horizontal 
transport fluxes.

Furthermore, to avoid numerical instabilities, vertical transport is computed using sub time steps. 
The number of sub time steps depends on the settling velocity of each substance. 
For high settling velocities, this could be time-consuming. 

In MUSTANG, these issues are considered for SAND variables only. 
It is considered that MUD have too low settling velocities and 
GRAVEL are not transported in suspension.

That is why three features have been developed for SAND variables in MUSTANG to treat these issues :

* vertical deposit fluxes are corrected considering a Rouse profile in the bottom layer in water. 
  The concentration is extrapolated at a given reference height (parameter **aref_sand** 
  of :ref:`MUSTANG namelist <mustang_nml>`) to obtain a correct deposit flow. 
* horizontal advection fluxes could, as an option, be corrected considering a Rouse profile of  
  concentration and the current logarithmic gradient near bottom. 
  This option is activated by a boolean l_corflux in :ref:`MUSTANG namelist <mustang_nml>`
* SAND sediments could, as an option, be considered as 2D variables, a boolean **l_sand2D**
  in :ref:`SUBSTANCE namelist &nmlsands <nmlsands>` specify for each SAND substance if
  it has to be treated as a 2D variable and not 3D. This option makes it possible 
  to treat the settling of SAND-type sediments by
  considering that transport in suspension only takes place in the bottom layer
  (2D sand transport in a single layer). This makes it possible to skip the 
  vertical transport and mixing for this substance and save computation time.
  As an option (**l_outsandrouse** in :ref:`SUBSTANCE namelist &nmlsands <nmlsands>`), 
  the Rouse profile is reconstructed in the outputs.
      

The Rouse profile used in those three features involves the ratio Ws/u* to calculate the 
Rouse number (Z in the formulation below). The formulations used are
those proposed by :cite:t:`vareilles_2013`

Rouse profile:

:math:`C(z) = C(a) \cdot (\frac{h-z}{z} \cdot  \frac{a}{z-a})^{Z}`

With: 

* :math:`a`: reference height
* :math:`h`: water height
* :math:`Z`: Rouse number


For :math:`\frac{W_s}{u_*}< 0.1`: :math:`\beta=1 , Z = \frac{W_s}{\kappa \cdot u_*}`

For :math:`0.1 <= \frac{W_s}{u_*}< 0.75`: :math:`\beta=1+2(\frac{W_s}{u_*})^2 , Z = \frac{W_s}{\beta \cdot\kappa \cdot u_*}`

For :math:`0.75 <= \frac{W_s}{u_*}< 1.34`: :math:`Z = 0.35 \frac{W_s}{u_*} + 0.727`

For :math:`1.34 <= \frac{W_s}{u_*}`: :math:`Z = 1.2`


.. figure:: figures/mustang/sand_suspension.png
    :width: 14cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/sand_suspension_opt.png
   :width: 14cm
   :align: center



.. _mustang_flocculation:

Flocculation with FLOCMOD
*************************

Introduction
^^^^^^^^^^^^

Suspended particulate matter (SPM) dynamics in estuaries and coastal seas is 
driven by flocculation processes. These processes modify floc sizes and 
floc densities, and hence their settling velocity. This parameter is crucial 
when modelling SPM transport in coastal systems. It can be set as a constant 
value, or evaluated though an empirical function (such as Van Leussen 
relationship, see :ref:`settling velocity chapter <mustang_settlingvelocity>`) 
to mimic flocculation dynamics with processes “at equilibrium”.

**FLOCMOD** is a 0D size-class-based module developed by Ifremer to simulate 
explicit flocculation processes (see :cite:t:`verney_behaviour_2011`). 
It is based on the population equation system originally proposed by 
:cite:t:`smoluchowski_versuch_1917`. As a size class-based model, this means 
that the floc size distribution is represented by a discrete number of sediment 
classes of increasing sizes. This module simulates the effect of turbulence and 
SPM concentration and flocculation processes, and uses the fractal approach to 
represent main floc properties (floc density, floc mass, floc settling 
velocity).

Future developments are scheduled to include seasonal variability in organic 
matter content and hence modulate flocculation processes, and floc resistance 
to breakup for instance.

Module description: FLOCMOD in CROCO
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**FLOCMOD** is available in CROCO using the SEDIMENT (USGS) module or the
MUSTANG module. Using MUSTANG, **FLOCMOD** is activated by setting
**l_flocmod** = .true. in the :ref:`namflocmod <namflocmod>` namelist block
(the MUSTANG specific CPP keys must also be activated).

Floc size classes are defined as mud types in 
:ref:`SUBSTANCE namelist parasubstance_MUSTANG.txt <substance_nml>`. The floc 
diameter in the namelist corresponds to the floc size of the given class. Update 
the number of sediment classes in param.h (ntrc_subs) accordingly. You may also 
update obc and input files and sediment initial distribution file if you want 
to prescribe a specific floc size distribution from rivers or open boundary 
conditions. Floc sizes are discrete classes, which means that flocs created by 
aggregation or fragmentation are redistributed along the two nearest classes 
(in floc mass) using a mass-conservative interpolation scheme based on inverse 
distance.

.. figure:: figures/mustang/flocmod/Figure_01.png
    :width: 17cm
    :align: center

    Flocmod redistribution on discrete classes

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/flocmod/Figure_01_opt.png
   :width: 17cm
   :align: center


FLOCMOD parameters are all defined in :ref:`MUSTANG namelist <mustang_nml>` 
within the flocmod namelist :ref:`namflocmod <namflocmod>`. The different 
parameters are listed and detailed below when describing flocculation processes.

To save computation time, probability kernels are mainly pre-processed before 
the computation loop, except the fragmentation by collision kernel. Be careful, 
if **l_COLLFRAG** is activated, computation time can be very significantly 
impacted.

FLOCMOD processes
^^^^^^^^^^^^^^^^^

Flocculation processes are actually competition between aggregation and breakup 
mechanisms, driven by turbulence, SPM concentration, and potentially salinity 
and organic matter content. The last two control parameters are not yet included 
in FLOCMOD explicitly. Aggregation is controlled by turbulent shear and 
differential settling, while fragmentation is exclusively controlled by shear, 
with different (concurrently usable) options: shear fragmentation, shear 
erosion, collision-induced fragmentation. All floc interactions are limited 
to “two-body” interactions. The generic equation given below defines all 
processes involved in FLOCMOD, both in terms of gain (G) or loss (L) per class. 
The main model variable is the number concentration of flocs Nk in a given 
class k. 
ASH, ADS and fragmentation by collision can be activated using boolean l_ASH, 
l_ADS and l_COLLFRAG respectively from the namelist.

.. figure:: figures/mustang/flocmod/flocmod.png
    :width: 17cm
    :align: center

    Flocmod processes

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/flocmod/flocmod_opt.png
    :width: 17cm
    :align: center


Floc fractal approach
^^^^^^^^^^^^^^^^^^^^^

Flocs observed in nature are characterized by a wide range of size and 
densities, based on mineral intrinsic features, the organic matter content in 
SPM, and on hydrological and hydrodynamic factors. In general, small 
flocs have high excess densities (O(100-1000 kg/m3)), and large flocs low 
densities (O(10-100kg/m3)). In FLOCMOD, we use the fractal approach to 
represent floc characteristics :cite:p:`kranenburg_fractal_1994`: floc size D, 
floc mass M, floc excess density :math:`\Delta \rho` (:math:`\rho - \rho_w`). 
Flocs are formed from N primary particles with a unique size :math:`D_p` 
(f_dp0 in the namelist) and density :math:`\rho_p` (ros from the 
:ref:`SUBSTANCE namelist parasubstance_MUSTANG.txt <substance_nml>`). The floc 
structure (~compactivity) is controlled by the fractal dimension 
:math:`n_f` (f_nf) such as: 

:math:`N = (\frac{D} {D_p})^n_f` 

:math:`M = \rho_p \cdot \frac{\pi} {6} \cdot {D_p}^3 \cdot N` 

:math:`\Delta \rho = (\rho_p - \rho_w) \cdot (\frac{D} {D_p})^{3-n_f}` 


.. figure:: figures/mustang/flocmod/Figure_02.png
    :width: 12cm
    :align: center

    Flocmod fractal approach

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/flocmod/Figure_02_opt.png
   :width: 12cm
   :align: center


Shear rate G
^^^^^^^^^^^^

The shear rate G is a hydrodynamic parameter. If the GLS_MIXING CPP key is used in 
CROCO, G can be directly calculated from :math:`\epsilon` as: 

:math:`G = \sqrt{\frac{\epsilon}{\nu}}`

Otherwise, an :math:`\epsilon` vertical profile is calculated 
from Nezu and Nakagawa and the bottom friction velocity 
:math:`u^*` (from MUSTANG) such as: 

:math:`\epsilon = \frac{{u^*}^3}{\kappa h} \frac{h-z}{z}`

Where h is the water depth and z the distance from bottom.

Shear aggregation (:math:`G_{ASH}` ; :math:`L_{ASH}`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

These terms correspond to the gain or loss of class k particles when 
i) two particles in movement (by shear) collide and 
ii) the collision is efficient, i.e. the newly formed bond between the two 
particles can withstand the shear induced by the collision. The two-body 
collision probability function :math:`A_{SH}(i,j)` is a function of the shear 
rate :math:`G` and particle diameters :math:`D_i` and 
:math:`D_j` :cite:p:`mcanally_collisional_2000,mcanally_significance_2002`.

:math:`G_{ASH}(k) = \frac{1}{2} \sum_{M_i+M_j=M_k} \alpha_{ij} A_{SH}(i,j) n_i n_j`

:math:`L_{ASH}(k) = \sum_{i=1}^{nc} \alpha_{ik} A_{SH}(i,k) n_i n_k`

:math:`A_{SH}(i,j) = \frac{G}{6} (D_i + D_j)^3`

:math:`\alpha_{ij}` is the collision efficiency representing particle 
cohesiveness, i.e. the physico-chemical forces and the sticking properties 
of organic matter. In the current version of FLOCMOD, 
:math:`\alpha_{ij} = \alpha` is a constant parameter (between 0 and 1) 
set in the FLOCMOD namelist. 

Differential settling aggregation (:math:`G_{ADS}` ; :math:`L_{ADS}`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

:math:`A_{DS}` represents collisions and 
aggregation that can occur when two flocs with 
different settling velocities interact 
during settling. 
Kernels are similar to :math:`G_{ASH}` and :math:`L_{ASH}`, 
except that the collision probability :math:`A_{SH}` is 
substituted with :math:`A_{DS}` such as: 

:math:`A_{DS}(i,j) = \frac{\pi}{4} (D_i + D_j)^2 \mid W_{s,i} - W_{s,j} \mid`

Where :math:`W_{s,i}` is the floc settling velocity of class i, calculated 
from Stokes :

:math:`W_{s,i} = \frac{g}{18 \mu} \Delta\rho_i {D_i}^2`

Shear fragmentation (:math:`G_{SB}` ; :math:`L_{SB}`)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Shear fragmentation represents the action of shear (turbulent) forces on flocs, 
leading to breakup.

:math:`G_{SB}(k) = \sum_{i=k+1}^{nc} FDSB_{ki} B_i n_i`

:math:`L_{SB}(k) = B_k n_k`

:math:`B_i = \beta_i G^{\beta_2} D_i (\frac{D_i - D_p}{D_p})^{\beta_3}`

:math:`\beta_i` is the fragmentation rate, 
indirectly related to yield strength and 
floc resistance to breakup. In the current 
version of FLOCMOD, :math:`\beta_i` is a 
constant set in the FLOCMOD namelist. 
Following :cite:t:`winterwerp_flocculation_2002`, `\beta_2 = 3/2` and 
`\beta_3 = 3 - n_f`.

FDSB is the size distribution function of 
fragmented flocs by shear. Two modes are 
available: binary or ternary breakup.

* Binary distribution: fragmentation of a floc 
  with mass :math:`m_i` in two identical flocs 
  of mass :math:`m_i/2`.

  :math:`FDSB_{ij} = \left\{\begin{array}{ll}2 & \mbox{if } m_j = \frac{m_i}{2} \\0 & \mbox{otherwise}\end{array}\right.`

* Ternary distribution: fragmentation of a 
  floc with mass :math:`m_i` in one floc of 
  mass :math:`m_i/2` and 2 flocs of mass :math:`m_i/4`.

  :math:`FDSB_{ij} = \left\{\begin{array}{ll}1 & \mbox{if } m_j = \frac{m_i}{2} \\2 & \mbox{if } m_j = \frac{m_i}{4} \\0 & \mbox{otherwise}\end{array}\right.`


In FLOCMOD, binary fragmentation is activated if 
f_nb_frag = 2 and f_ater = 0, and ternary fragmentation
if f_nb_frag = 2 and f_ater = 0.5; shear breakup can 
only be applied from a given floc size to limit 
fragmentation for small flocs. This can be set in 
FLOCMOD by changing f_dmin_frag.

Erosion fragmentation
^^^^^^^^^^^^^^^^^^^^^

Shear fragmentation by floc erosion is an additional 
option to represent floc breakup. In this case, flocs 
are not broken into 2 or 4 fragments, but a small fraction of the floc 
mass is eroded from the parent floc. This mode transfers 
a part of the shear fragmentation probability to floc 
erosion using f_ero_frac. This means that (1-f_ero_frac) 
contributes to binary/ternary fragmentation and f_ero_frac 
to fragmentation by erosion.

:math:`G_{SEB}` and :math:`L_{SEB}` are calculated 
identically to :math:`G_{SB}` and :math:`L_{SB}`, 
except that the fragmentation distribution changes 
according to the floc erosion parameter 
(FDSEB instead of FDSB): 

:math:`FDSEB_{ij} = \left\{\begin{array}{ll}1 & \mbox{if } m_j = m_i - f\_ero\_nbfrag \cdot m_i \\2 & \mbox{if } m_j = m_i \\0 & \mbox{otherwise}\end{array}\right.`

Collision fragmentation
^^^^^^^^^^^^^^^^^^^^^^^

Collision cannot only contribute to form bigger flocs; 
if turbulence is strong, collision can exceed 
floc strength and then contribute to breaking particles by 
mechanical failure. Hence, when activating this option, 
part of the collision probability (:math:`A_{SH}(i,j)`) 
can induce fragmentation. 

:math:`G_{CB}(k) = \sum_{i=1}^{nc} \sum_{j=i}^{nc} FDCB_{ij} \cdot A_{SH}(i,j) \cdot n_i \cdot n_j`

:math:`L_{CB}(k) = \sum_{i=1}^{nc} FDCB_{ik} \cdot A_{SH}(i,k) \cdot n_i \cdot n_k`

:math:`FDCB_{ij}` is the distribution of flocs after collision, and is 
function of the floc strength :math:`\tau_{y,i}` and the collision-induced 
shear stress between floc i and j: :math:`\tau_{collij,i}`. 

:math:`\tau_{collij,i} = \frac{8}{\pi} \frac{(G \frac{D_i + D_j}{2})^2}{F_p \cdot {D_i}^2 (D_i + D_j)} \frac{M_i \cdot M_j}{M_i+M_j}`

:math:`\tau_{y,i} = F_y \frac{\Delta\rho_i}{\rho_w}^\frac{2}{3-nf}` 


Fp and Fy can be user-defined in the FLOCMOD namelist 
as f_fp and f_fy respectively.

For two-body interactions (i and j), two types of failures 
are likely to happen and control the expression of 
:math:`FDBC_{ij}` :cite:p:`mcanally_aggregation_1999`:

*   Collision fragmentation #1 :
    :math:`\tau_{y,i} > \tau_{collij,i}` and :math:`\tau_{collij,i} > \tau_{y,j}`: 
    the collision-induced shear stress exceeds 
    the shear strength of the weakest 
    aggregate only, consequently during the 
    collision, the j floc breaks into two 
    fragments (:math:`F_{j,1}` and :math:`F_{j,2}`) such as 
    :math:`MF_{j,1} = (1-cfcst) \cdot Mj`  and 
    :math:`MF_{j,2} = cfcst \cdot Mj`. 
    :math:`F_{j,1}` is a free fragment while :math:`F_{j,2}` is 
    bound with the i floc. cfcst is the 
    inter-penetration depth, fixed as 3/16 
    based on :cite:t:`mcanally_aggregation_1999`. This parameter 
    is found in the namelist as f_cfcst.

*   Collision fragmentation #2: 
    :math:`\tau_{y,i} < \tau_{collij,i}` and :math:`\tau_{collij,i} > \tau_{y,j}`: 
    the shear stress is larger than shear 
    strength of both i and j flocs. Both flocs 
    break into two fragments (:math:`F_{i,1}`; :math:`F_{i,2}`) and 
    (:math:`F_{j,1}`; :math:`F_{j,2}`) such as :math:`[m_F{i,1}; m_F{j,1}]=(1-cfcst) [M_j; M_j]` 
    and :math:`[M_F{i,2} ;m_F{j,2}]=cfcst [M_j; M_j]`. Two particles are 
    formed from the two parent flocs :math:`F_{i,1}` 
    and :math:`F_{j,1}`. A third floc is formed from 
    the two fragments (:math:`F_{i,2}` and :math:`F_{j,2}`) that 
    bond during collision.


The fraction of collision contributing to floc breakup 
is controlled through the parameter f_collfragparam. 

FLOCMOD execution
^^^^^^^^^^^^^^^^^

FLOCMOD can be non-conservative for high shear rates and/or high SPM 
concentration. To prevent instabilities, FLOCMOD includes a sub-time 
step algorithm. After mass exchange due to flocculation, FLOCMOD checks 
if the new floc size distribution is fully positive or null. 
If true, execution continues. Otherwise, the time step 
is divided by two and a new floc size distribution is recalculated. 
This time-step adaptation is applied as long as floc size distribution 
contains negative mass. Flocculation is then repeated until reaching a 
cumulated time step corresponding to the CROCO time step.

It is possible to be slightly permissive and allow a small negative 
mass concentration (f_mneg_param). In this case, the class 
characterized by negative mass is set to 0 and the 
“corresponding added mass” is proportionally removed from the 
positive classes to be mass conservative. 
This can help to limit time step adaptation, and hence reduce 
computation costs.

It is also possible to disconnect FLOCMOD when SPM concentration 
is very low. In FLOCMOD, this concentration threshold (in g/l) 
is defined in f_clim and set by default to 0.001 g/l. 

Example
^^^^^^^

Test cases are provided; see :ref:`FLOCMOD cases <TESTCASE_FLOCMOD>`
for more information.


.. _mustang_bedload:

Bedload transport
*****************

Bedload transport is only available for non-cohesive sediment classes
(SAND and GRAVEL) and requires **l_erosion_by_class = .true.** and the
boolean **l_bedload_n()** set to .true. for the sediment class considered
(see :ref:`SUBSTANCE namelist parasubstance_MUSTANG.txt <substance_nml>`).

For each sand/gravel class, a bedload flux is first evaluated at the
center of the mesh from the local bottom skin friction **tauskin**
(current alone, or combined current+wave if a wave forcing is active,
see :ref:`Shear stress <mustang_shearstress>`), following the
transport-capacity divergence approach of :cite:t:`rivier_2017`. This
flux is then corrected for:

* **hiding/exposure** processes between sediment classes on the critical
  shear stress, if **l_peph_bedload** is activated (see
  :ref:`namsedim_bedload <namsedim_bedload>`),
* **slope effects**, following :cite:t:`lesser_development_2004`, if
  **l_slope_effect_bedload** is activated,
* a cut-off of the flux in the u/v direction when the water height
  (h0+ssh) of a neighbouring cell is lower than **hmin_bedload** (see
  :ref:`namsedim_bedload <namsedim_bedload>`).

The corrected flux, evaluated at the mesh center, is exchanged with the
four neighbouring cells to compute, at each cell, the net bedload flux
(in minus out, over the four edges). This net flux is added to the other
water-to-sediment fluxes that update the sediment bed at the deposition
step (**l_outsed_bedload** outputs the bedload flux components and their
divergence).

Independently, if **l_fsusp** is activated (see
:ref:`namsedim_bedload <namsedim_bedload>`), the erosion flux feeding
suspended load is reduced, following the Wu & Lin (2014) formulation, so
that the sum of bedload and suspended transport does not exceed the total
sediment transport capacity.

.. _mustang_vandera:

Wave skewness/asymmetry effect (Van der A et al., 2013)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In shallow and coastal environments, non-linear surface waves become
skewed and/or asymmetric (sharper, more intense crests; longer, flatter
troughs), which induces a net bedload transport, even without any mean
current. Even when a wave forcing is active, the :cite:t:`rivier_2017`
formulation above only responds to the time-averaged bottom shear stress
**tauskin** (combined current+wave, see
:ref:`Shear stress <mustang_shearstress>`); it cannot reproduce the net
transport caused by the asymmetric shape of the orbital velocity within
each wave cycle. This intra-wave effect can be added, on top of the
formulation above, by setting **l_vandera** to .true. in
:ref:`namsedim_bedload <namsedim_bedload>` (requires
**l_erosion_by_class = .true.**), following the half-cycle (SANTOSS-type)
formulation of
:cite:t:`van_der_a_2013`.

This additional wave bedload flux is computed, for each sand/gravel class
(grain diameter d50, grain density :math:`\rho_s`), from the local water
depth and the wave height, period and direction (:math:`H_s`, :math:`T`,
:math:`D_{wave}`) supplied by the wave forcing (requires CPP key
**WAVE_OFFLINE**, **MRL_WCI** or **OW_COUPLING**). The method:

* derives the orbital velocity skewness/asymmetry parameters *r* and
  :math:`\phi` from :math:`H_s`, :math:`T` and the water depth, following
  :cite:t:`ruessink_2012` and :cite:t:`malarkey_davies_2012`,
* splits the wave cycle into a crest and a trough half-cycle (duration and
  representative peak orbital velocity of each half-cycle), following
  :cite:t:`abreu_2010`,
* computes, for each half-cycle, the wave-related bed/ripple roughness,
  friction factor and Shields parameter (:cite:t:`van_der_a_2013`,
  Appendices A to C),
* computes the sand load entrained within each half-cycle, and the
  fraction carried over to the following half-cycle due to phase-lag
  effects between entrainment and transport (:cite:t:`van_der_a_2013`
  Eq. 23-26),
* combines the crest and trough half-cycle contributions into a net
  bedload transport flux (:cite:t:`van_der_a_2013` Eq. 1), oriented along
  the wave propagation direction, which is added to the bedload flux
  computed above (in kg/m/s).

.. note::

    This implementation only accounts for the wave contribution of
    :cite:t:`van_der_a_2013` (zero-current case): the current-related
    terms of the original formulation (near-bed current velocity at the
    top of the wave boundary layer, current-related friction, current/wave
    interaction on bed roughness and on the half-cycle Shields parameters)
    are set to zero. This current/wave interaction on the intra-wave
    asymmetric transport is therefore simply neglected: it is a different
    mechanism from the mean current (and wave-averaged) contribution to
    bedload transport, which is accounted for by the
    :cite:t:`rivier_2017` formulation above through **tauskin**.


.. _mustang_erosion:

Erosion process
***************

.. _mustang_erosionlayer:

**Erosion general algorithm**

For each cell, erosion of the surface layer ``ksmax`` runs as a retry loop
within the timestep: on every pass, if ``l_erosion_by_class = .true.``
(namelist :ref:`&namsedim_erosion <namsedim_erosion>`), the current
``ksmax`` composition is re-tested for cohesion (mud fraction compared
against the critical mud fraction **frmudcr1**, derived from the layer's
own grain size), and the pass is handed to
one of two peer algorithms :

- Erosion by class for non-cohesive composition
- Erosion by mixture for mixed or cohesive, and always when
  ``l_erosion_by_class = .false.``, **default**. 
  
The loop repeats until the time budget of the timestep is spent or 
all sediment have been eroded.


**Cohesive or non-cohesive surface sediment layer**

The ``isitcohesive`` function decides whether the ``ksmax`` surface layer is
cohesive or not, by comparing its mud fraction :math:`f_{mud}` to a critical
mud fraction **frmudcr1**:

.. math::

   f_{mud} = \frac{\sum_{mud} C_i}{\sum_{mud} C_i + \sum_{sand} C_i + \sum_{grav} C_i}

where the three sums run over the mud, sand and gravel sediment classes
respectively, taken in the ``ksmax`` layer. The layer is cohesive
(``l_isitcohesive = .true.``) if :math:`f_{mud} \geq` **frmudcr1**, and
non-cohesive otherwise.

**frmudcr1** is not a namelist input: it is recomputed from the layer's own
mean gravel/sand diameter :math:`d_{gs}` (``diamgravsan``, the
concentration-weighted mean diameter of the gravel and sand classes present
in the layer) every time the retry loop re-tests cohesion:

.. math::

   \text{frmudcr1} = \min\left(\text{coef\_frmudcr1} \times d_{gs},\ \text{frmudcr2}\right)

or, if ``l_frmudcr1_uni = .true.``, a user-set constant value is used
instead of the diameter-based estimate:

.. math::

   \text{frmudcr1} = \min\left(\text{frmudcr1\_uni},\ \text{frmudcr2}\right)

In both cases **frmudcr2** acts as an upper bound on **frmudcr1**: a coarser
(sandier) layer raises the mud fraction needed to call it cohesive, but
never above **frmudcr2**, the fraction beyond which behaviour is purely
muddy (see :ref:`namsedim_erosion <namsedim_erosion>` above).

.. _mustang_erosionfluxes:

**Erosion fluxes**

Erosion of the surface layer ``ksmax`` happens if the skin-friction shear
stress **tauskin** exceeds a critical shear stress **toce**. 

The layer is then eroded following a Partheniades-type law and 
bounded by the sediment mass actually available in the eroded layer.

:math:`sed\_eros\_flx = xeros \cdot \left(\dfrac{tauskin}{toce}-1\right)^{excespowr}`

with 

- **sed_eros_flx** in kg.m\ :sup:`-2`.s\ :sup:`-1`
- **toce** critical shear stress, in N.m\ :sup:`-2`
- **xeros** erosion constant, in kg.m\ :sup:`-2`.s\ :sup:`-1`
- **excespowr** exponent, dimensionless

When computing a global erosion flux for all sediment classes (mixed or cohesive regime
or l_erosion_by_class = .false.), the parameters **toce**, **xeros**
and **excespowr** are obtained from the layer's mud fraction **frmudsup**
compared to **frmudcr1**/**frmudcr2** (:ref:`namsedim_erosion
<namsedim_erosion>`, see above), and from the sand/mud erosion laws selected
there:

- for a pure-sand layer (frmudsup below **frmudcr1**): **xeros** = E0_sand,
  **excespowr** = n_eros_sand, with E0_sand computed per
  **E0_sand_option** (constant **E0_sand_Cst**, or one of the
  :cite:t:`van_rijn_sediment_1984` / erodimetry / :cite:t:`wu_nonuniform_2014`
  formulations);
- for a pure-mud layer (frmudsup above **frmudcr2**): **xeros** = E0_mud,
  **excespowr** = n_eros_mud, and **toce** = x1toce_mud *
  (relative mud concentration)\ :sup:`x2toce_mud`;
- in between (intermediate sand/mud mixture), the sand and mud values above
  are combined following the law chosen with **ero_option** (linear
  interpolation, :cite:t:`vareilles_2013`, or the
  :cite:t:`mengual_modelling_2017` exponential formulation controlled by
  **l_xexp_ero_cst**/**x1xexp_ero**/**x2xexp_ero**).

The flux is compute globally and then proportionnaly distributed by class.

When computing an erosion by class (non-cohesive sédiment and l_erosion_by_class = .true.),
the parameters **toce**, **xeros** 
and **excespowr** are the one of each sediment class (computed from Soulsby formula 
for gravel and sand and given by namelist for mud)

Soulsby formula for gravel and sand is (:cite:t:`Soulsby1997`, used when
``tau_cri_option = 0``, **default**) :

Dimensionless grain diameter, with :math:`\nu=10^{-6}` m\ :sup:`2`.s\
:sup:`-1` the (constant) kinematic viscosity of water:

.. math::

   D_* = d\left(\dfrac{g\,(\rho_s/\rho_0-1)}{\nu^2}\right)^{1/3}

Settling velocity:

.. math::

   w_s = \dfrac{\nu}{d}\left[\left(10.36^2+1.049\,D_*^{\,3}\right)^{1/2}-10.36\right]

Critical Shields parameter and critical shear stress **toce**:

.. math::

   \theta_{cr} = \dfrac{0.3}{1+1.2\,D_*}+0.055\left[1-\exp(-0.02\,D_*)\right]

.. math::

   toce = \theta_{cr}\,g\,(\rho_s-\rho_0)\,d

with **d** and :math:`\rho_s` the diameter and density of the sediment
class considered. **toce** feeds directly the erosion-by-class flux law
above. **w_s** is passed to ``mustang_E0sand`` too, but only used there
when ``E0_sand_option = 3``, where it enters the
:cite:t:`wu_nonuniform_2014` pick-up-function formula for **E0_sand**; for
the other **E0_sand_option** values (constant, :cite:t:`van_rijn_sediment_1984`,
erodimetry) it is computed but ignored. If ``tau_cri_option = 1`` instead,
**toce** uses the :cite:t:`wu_nonuniform_2014` critical Shields value
**shield_cri_wu** in place of :math:`\theta_{cr}` above.

**Bedload fluxes**

Bedload transport is evaluated class by class (sand and gravel classes
only) from the ``ksmax`` surface layer composition, following
:cite:t:`wu_nonuniform_2014` as implemented by :cite:t:`rivier_2017`:

.. math::

   \phi_{bed} = 0.0053\left[\max\left(\dfrac{tauskin}{toce_{loc}}-1,\ 0\right)\right]^{2.2}

.. math::

   q_b = \phi_{bed}\sqrt{\left(\dfrac{\rho_s}{\rho_0}-1\right) g\, d^3}\;\;\rho_s\;\dfrac{C_{iv}}{C_{tot}}

with **q_b** in kg.m\ :sup:`-1`.s\ :sup:`-1`, **d** and :math:`\rho_s` the
class' own diameter and density, and :math:`C_{iv}/C_{tot}` its volume
fraction of the ``ksmax`` layer.

If ``l_peph_bedload = .true.``, **toce_loc** includes a hiding/exposure
correction on the class' own critical shear stress **toce**:

.. math::

   toce_{loc} = toce \times \left(p_e/p_h\right)^{-m}, \quad m=0.6

with :math:`p_h`, :math:`p_e` the hiding and exposure probabilities summed
over the sand/gravel classes present in the layer, each weighted by the
pair's relative diameter and the other class' volume fraction (otherwise
:math:`toce_{loc}=toce`).

The scalar transport rate **q_b** is then projected along x/y following
the skin-friction shear stress direction:

.. math::

   flx_{bx} = q_b\,\dfrac{tauskin_x}{tauskin_c}, \qquad
   flx_{by} = q_b\,\dfrac{tauskin_y}{tauskin_c}

and, if ``l_slope_effect_bedload = .true.``, corrected for along-slope and
cross-slope bed-slope effects following :cite:t:`lesser_development_2004`
(parameters **alphabs**, **alphabn**, see :ref:`namsedim_bedload
<namsedim_bedload>`).


.. _mustang_lateralerosion:

**Lateral erosion**

The lateral erosion process modifies erosion fluxes as a function of current in
neighboring cells.

Additional erosion flows are calculated from the tangential component of the current and
several user-defined parameters in the corresponding namelist : 
:ref:`namsedim_lateral_erosion <namsedim_lateral_erosion>`

For "dry" cells, the additional erosion fluxes are put into the water of the neighboring wet cell.

For "wet" cells, if lateral erosion is enabled for wet areas (see parameter 
l_erolat_wet_cell in :ref:`namsedim_lateral_erosion <namsedim_lateral_erosion>`), the additional
erosion fluxes are put into the water of the same cell.


.. figure:: figures/mustang/lateral_erosion.png
    :width: 10cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/lateral_erosion_opt.png
   :width: 10cm
   :align: center



.. _mustang_deposit:

Deposit process
***************

Deposit processes are treated implicitly in water transport equations.
First, deposition flux trends are evaluated for each variable before advection 
computations.

Then after advection resolution, effective deposit is computed with new 
concentrations in water 
(estimated after transport and settling) and sediment layers are updated 
(see :ref:`Deposition layer management <mustang_depositlayer>`)

.. _mustang_depositfluxes:

**Deposit fluxes**

For each particulate variable, the deposition flux trend is first evaluated,
before advection, as:

:math:`Fl_{w2s}^{a}=Ws \cdot f_2(tauskin,tocd)` (unit : m/s)

with :math:`Ws` the settling velocity and :math:`tocd` the critical shear
stress of deposition (**tocd**, read for each variable from the substance
parameter file).

Gravel is not concerned by deposition (no :math:`Fl_{w2s}^{a}` is computed
for it). Sand classes always fully settle, with no shear-stress dependency :

:math:`f_2=1`

For mud classes (and for non-constitutive variables carried by mud, e.g.
sorbed substances), deposition is limited by bed shear stress following a
Krone-type law :

:math:`f_2=\max(0,\ 1-\frac{tauskin}{tocd}) \cdot \frac{tocd}{tocd+\epsilon}`

(the small :math:`\epsilon` term only avoids a division by zero when
**tocd** is set to 0). This expresses that mud only deposits where the
bottom shear stress :math:`tauskin` is below its critical deposition
stress **tocd**, with the deposition efficiency decreasing linearly to 0 as
:math:`tauskin` approaches **tocd**. For a non-constitutive variable sorbed
onto sand, :math:`Fl_{w2s}^{a}` simply follows the sand class it is
associated with (no shear-stress dependency); if sorbed onto mud, it follows
the same Krone-type law, and is forced to 0 whenever the associated mud
class itself does not deposit.

Then, once advection is resolved, the effective deposit flux is computed
using the new (post-advection/post-settling) bottom concentration in water,
:math:`Cw_{bottom}`:

:math:`Fl_{w2s}^{b}=Fl_{w2s}^{a} \cdot Cw_{bottom}` (unit : mass/m2/s)

:math:`Fl_{w2s}^{b}` is the flux actually used to update the sediment (see
:ref:`Deposition layer management <mustang_depositlayer>`).


.. _mustang_slipdeposit:

**Sliding fluxes**

A sliding process of the fluid mud is implemented. 
Only MUD sediments are concerned by this feature.
The modelling strategy consists in :

* compute the part of mud which slides if the slope is steep
* deposit this part towards lower neighboring cells 
  according to the slope

To activate this behavior, the boolean **l_slipdeposit** must be set to
.true. and the **slopefac** value in MUSTANG namelist
:ref:`&namsedim_deposition <namsedim_deposition>`  must be greater than 0.

The part of mud which slides on each cell limit is the product of
the slope by the deposit flux for each mud class in the cell and 
by the factor slopefac. 

No sediment slides if the slope is not positive.

The sum of sliding sediment over the four cell limits cannot be 
greater than the deposit flux computed in the cell.

.. figure:: figures/mustang/slip_deposit.png
    :width: 10cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/slip_deposit_opt.png
   :width: 10cm
   :align: center


.. _mustang_depositlayer:


**Deposit general algorithm**

The effective deposit flux is merged into the sediment column by one of
two genuinely distinct algorithms, chosen -- like everything else
porosity-related -- on the ``poro_option`` namelist flag (see
:ref:`Porosity of a sediment mixture <mustang_poro>`):

* ``poro_option = 2`` or ``3`` the composition-dependent porosity
  closure laws, described in the five steps below.
* ``poro_option = 1`` constant, V1-equivalent porosity goes instead
  through a distinct, older algorithm: gravel, then sand, then mud are
  deposited inline, one class group at a time, with layer thickness and
  porosity derived directly from the fixed volumetric packing constants
  **cvolmaxsort**/**cvolmaxmel**, instead of from a composition-dependent
  closure law, and without the mix-or-create-new-layer decision
  (``l_createnewlayer``) described in step 3 below.


For ``poro_option = 2`` or ``3``, once the effective deposit flux
:math:`Fl_{w2s}^{b}` is known for every class, it is merged into the
sediment column in five steps.


1. **Characterization of the deposit.** If the total deposited mass is
   non-zero, the deposit is characterized by its composition (mass fraction
   of each class), its porosity and its equivalent thickness **dzs_dep**.
   Mud is always deposited as a weakly consolidated, "fresh" deposit, with
   a fixed concentration **cfreshmud** (relative concentration
   **crel_mud_dep** = **cfreshmud**, namelist
   :ref:`&namsedim_deposition <namsedim_deposition>`); its porosity and that
   of the whole deposit mixture are then obtained from the
   composition-dependent closure law selected by **poro_option** (see
   :ref:`Porosity of a sediment mixture <mustang_poro>` for the formula).

2. **Characterization of the existing surface layer** (``ksmax``), when at
   least one sediment layer already exists: its relative mud concentration
   **cmudr**, porosity, thickness **dzsa** and composition are read back
   from the state arrays.

3. **Decision: mix with the surface layer, or create a new layer.** The
   deposit is mixed into the existing surface layer (``l_createnewlayer =
   .false.``) when that layer is not yet consolidated
   (:math:`cmudr \le` **cmudcr**) and thin enough to absorb the deposit
   without exceeding :math:`\max(dzsmax,\ 2 \cdot dzsmin)`. Otherwise a new
   layer is created (``l_createnewlayer = .true.``). When the surface layer
   is already consolidated, the nature of the deposit also matters: a
   deposit that is essentially non-cohesive (mud fraction below the
   critical mud fraction **frmudcr1**, computed from the deposit's mean
   grain size) is still mixed in, up to **dzsmax**, to avoid artificially
   inflating the erodible mud stock. If the deposit itself is too thin
   (:math:`dzs\_dep <` **dzsmin**) to justify creating its own layer, part
   of the existing surface layer (down to **dzsmin**) is instead peeled off
   and merged into it to make it thick enough
   (``l_increase_dep = .true.``).

4. **Finalization of the deposit.**

   * If **mixing**: the relative mud concentration and porosity of the
     merged layer are computed as a mass-weighted average of the deposit
     and the pre-existing surface layer (weighted by their respective mud
     masses), the class masses are summed, and the resulting thickness and
     concentrations of layer ``ksmax`` are updated from a new porosity
     calculation on the combined composition.
   * If a **new layer** is created: its characteristics match the deposit
     (thickened, if needed, by the part of the old surface layer peeled off
     in step 3); its relative mud concentration and porosity are likewise
     obtained from the mass-weighted mixture of the deposit and that peeled
     off fraction, and its thickness follows from the same porosity
     calculation.

5. **Merging of bottom layers.** Once the maximum number of sediment layers
   is reached, layers are periodically merged starting from the bottom so
   that new layers can keep being created at the surface: when the
   bottom-most layer's thickness reaches **dzsmax_bottom** (namelist
   :ref:`&namsedim_layer <namsedim_layer>`), it is merged into the layer
   above. The **nlayer_surf_sed** uppermost layers are excluded from this
   merging and keep a maximum thickness of the order of **dzsmax**; when
   needed, **dzsmax_bottom** is expanded automatically so that this
   constraint on the surface layers can still be satisfied.

.. _mustang_poro:

Porosity of a sediment mixture
*******************************

The porosity is computed from the compositionof the layer. 
Which formula is applied is chosen at runtime by
**poro_option** (namelist :ref:`&namsedim_poro <namsedim_poro>`). 
The three options are genuinely different algorithms rather than variants
of one formula, and each comes with its own compatibility constraints
on other namelist choices:

1. **poro_option = 1 -- constant, V1-equivalent.**
   :math:`poro = 1 - cvolmaxsort`: a single, globally-constant packing
   value, independent of the mixture's composition (grain size, mud
   content) in every regime; matching the former "V1" code, which
   never derived porosity from composition at all. Having no
   composition dependence, it cannot reflect how a mixture's packing
   changes as its classes are eroded unevenly, so it is **incompatible
   with** ``l_erosion_by_class = .true.``.

2. **poro_option = 2 -- composition-dependent closure,**
   :cite:t:`wu_porosity_2017`. The porosity of the non-cohesive
   (gravel/sand) fraction alone is first estimated from the geometric
   standard deviation of its grain-size distribution, following
   :cite:t:`wooster_sediment_2008` (parameters **Awooster**,
   **Bwooster**; see also :cite:t:`cui_numerical_1996`). The mud
   fraction is then blended in following :cite:t:`wu_porosity_2017`'s
   bimodal particle-filling model, which estimates how many layers of
   fine (mud) particles are needed to fill the voids between coarse
   particles, bounded by the maximum infilling fraction **Bmax_wu**.
   Being grain-size based, this formula requires every mud class to
   have a meaningful (non-zero) diameter **diam_n** set in the
   substance parameter file (checked at start-up). It is
   **incompatible with** sediment consolidation, but compatible with
   ``l_erosion_by_class``.

3. **poro_option = 3 -- ideal coarse/fine packing mix (default).** A
   simpler, grain-size-independent closure based only on the mixture's
   relative mud concentration **crel_mud**. Compatible with both
   ``l_erosion_by_class`` and ``l_consolid``.


Compatibility summary:

.. list-table::
   :header-rows: 1
   :widths: 15 20 20 35

   * - ``poro_option``
     - ``l_erosion_by_class``
     - ``l_consolid``
     - Deposition algorithm
   * - ``1`` (constant)
     - not allowed
     - allowed
     - ``sed_mustang_effdep_SEQUENTIAL``
   * - ``2`` (:cite:t:`wu_porosity_2017`)
     - allowed
     - not allowed
     - ``sed_mustang_effdep_BYMIXTURE``
   * - ``3`` (ideal coarse/fine packing, default)
     - allowed
     - allowed
     - ``sed_mustang_effdep_BYMIXTURE``

.. _mustang_consolidation:

Consolidation
*************

The mixed-sediment consolidation model, detailed in :cite:p:`grasso_2015`,
is based on :cite:p:`toorman_1996` unifying theory for sedimentation and consolidation 
of several classes of sediment. 

Following Merckelbach’s derivation of Gibson equation, and using as state 
variable the mass concentration of each sediment class Ci, the mass 
conservation equation during consolidation can be written as:

:math:`\frac{\partial C_i}{\partial t}=+\frac{\partial}{\partial z} [\frac{k}{\rho_w}C_i \triangle (load)]`     (Equation 2)

with

:math:`\triangle (load)=C \frac{\rho_s - \rho_w}{\rho_s} + \frac{1}{g} \frac{\partial \sigma'}{\partial z}`     
       
where :

* C is the sediment total mass concentration, assuming the same grain density 
  :math:`\rho_s` for all sediment classes *i*, 
* *k* is the permeability (m/s), 
* :math:`\rho_w` is the water density, 
* *g* the gravity 
* :math:`\sigma'` the effective stress. 


In order to account for segregation due to polydispersity during sedimentation,
the sand settling velocity was chosen as the maximum between the sedimentation 
rate in Eq.2 and the hindered settling velocity :math:`Ws_{si}` hindered of 
the sand class *si* considered. 

The mud fraction, however, is only driven by the sedimentation rate in Eq. 2, 
so that finally the following equation 3 is solved:

:math:`\frac{\partial C_i}{\partial t}=+\frac{\partial}{\partial z} [C_i MAX(\frac{k}{\rho_w}C_i \triangle (load),Ws_{si,hindered}]`   (Equation 3)

We used a segregation formulation based on the relative mud 
concentration (:math:`C_{relmud}`):

:math:`C_{relmud}=\frac{C_{mud}}{1-\varphi_{sand}}=\varphi_{relmud} \rho_s`   (Equation 4)

with :

* :math:`C_{mud}` the mass concentration of mud (clay and silt) 
* :math:`\varphi_{sand}` the volumetric concentration of sand 
  (grain diameter > 63 µm), to express the hindered settling of sand 
  class *si* as:

  :math:`Ws_{si,hindered}=Ws_{si} [1-\frac{C_{relmud}}{C_{relmud_{crit}}}]^p`   (Equation 5)

  where :

  * :math:`Ws_{si}` is the non-hindered settling velocity estimated by 
    Soulsby's (1997) formulation and the power *p* is defined as 4.65 according 
    to Richardson and Zaki's (1954) observations. 
  * :math:`C_{relmud_{crit}}` is an empirical parameter calibrated in order that 
    the sand settling becomes hindered by fine (muddy) particles when their 
    relative concentration gets close to a threshold value.

The resolution of Eq.5 requires the specification of two constitutive 
relationships for the permeability and the effective stress, respectively 
(e.g. :cite:p:`alexis_1992`; :cite:p:`toorman_1999`).

The permeability constitutive relationship is computed in coupling 
two formulations.

The first is related to the void ratio e (e.g. :cite:p:`bartholomeeusen_2002`; 
:cite:p:`le_hir_dynamics_2011`), which reads:

:math:`k_e=k_1 e^{k_2}`   (Equation 6)

and the second is related to the relative volume fraction of fine particles 
relmud (see Eq.5), based on the fractal theory presented by 
:cite:p:`merckelbach_equations_2004` and :cite:p:`merckelbach_equations2_2004`, 
expressed as:

:math:`k_{\varphi}=K_k \cdot {\varphi_{relmud}}^{-n}`   (Equation 7)

with 

* :math:`n = \frac{2}{3-n_f}` 
* :math:`n_f` is the fractal number that characterizes the distribution of 
  solids in the sediment. 

Similarly, this fractal theory makes it possible to compute the effective stress as:

:math:`\sigma'=K_d \cdot {\varphi_{relmud}}^{n}`   (Equation 8)

where :math:`k_1, k_2, K_k, K_d, n` are empirical parameters.

.. note ::

   In the code, values from :cite:p:`grasso_2015` are: 

   * :math:`k_1` = 2e-9
   * :math:`k_2` = 3.7 

   And in :ref:`namsedim_consolidation <namsedim_consolidation>`, default 
   parameters from :cite:p:`grasso_2015` are :
   
   * :math:`K_k` corresponding to xperm1 = 4e-12
   * :math:`K_d` corresponding to xsigma1 = 6e+05
   * :math:`n` corresponding to xsigma2 = 6 (and corresponding to xperm2 = -6)



Diffusion within sediment and at interface
******************************************

Namelist booleans involved: l_diss_insed, l_fluxwat_IWS (cf :ref:`namsedim_diss <namsedim_diss>`)

.. figure:: figures/mustang/diffusion_sed11.jpg
    :width: 9cm
    :align: center

    Diffusion within the sediment and at the water/sediment interface:
    layer notations phi_i(k), Cs(k), ws_i(k), F(k),
    and the diffusive boundary layer thicknesses delta_D / delta_e used in
    the boundary condition below.

If l_diffused = .true. (or l_biodiffs = .true., in which case dissolved
bioturbation is solved together with diffusion, see `Bioturbation`_), each
dissolved substance concentration in sediment layer k is updated, after
consolidation/bioturbation have updated layer thicknesses and porosities, by
solving the mass conservation equation (after :cite:p:`boudreau_1997`):

:math:`\varphi_k \frac{\partial (dzs_k \, Cs_k)}{\partial t} = F_k - F_{k-1}`     (Equation 9)

with the flux at the interface between layer k and layer k+1:

:math:`F_k = \varphi i_k \, Ds_k \, \frac{Cs_{k+1}-Cs_k}{dzsi_k} - Wsi_k \, (c_{ex} \, Cs_{k+1} + f_{ex} \, Cs_k)`     (Equation 10)

where:

* :math:`Cs_k`: dissolved substance concentration in layer k (Mass/m3[pw],
  pw = pore water)
* :math:`F_k`: flux at the interface between layer k and layer k+1
  (Mass/T/m2[sed])
* :math:`dzs_k`: thickness of layer k (m[sed])
* :math:`dzsi_k`: intermediate thickness between layer k and layer k+1
  (m[sed])
* :math:`\varphi_k`: porosity in layer k (m3[pw]/m3[sed])
* :math:`\varphi i_k`: intermediate porosity at the interface between layer k
  and layer k+1 (m3[pw]/m3[sed])
* :math:`Ds_k`: effective dispersion coefficient (m2[sed]/T), corrected by
  tortuosity (see Equation 11 below)
* :math:`Wsi_k`: transfer rate of pore water at the interface between layer
  k and layer k+1 (m3[pw]/m2[sed]/T), generated by consolidation (variable
  **winter** in the code)
* :math:`f_{ex}`, :math:`c_{ex}=1-f_{ex}`: upstream decentering factors for
  the advective term (:math:`f_{ex}=1` is a fully-upstream evaluation; the
  namelist parameter **fexcs** sets :math:`f_{ex}`)

:math:`Ds_k` is corrected for tortuosity :math:`\theta`, function of porosity
(:cite:p:`boudreau_1997`, eq. 4.120 p.132):

:math:`Ds_k = \frac{D_0}{\theta^2}`, with :math:`\theta^2 = 1-2\ln(\varphi_k)`     (Equation 11)

(+ the bioturbation coefficient :math:`Db_k` added to :math:`Ds_k` if
l_biodiffs, see `Bioturbation`_), where:

* for temperature and salinity, the molecular diffusivity :math:`D_0` is the
  constant namelist parameter **xdifs1**;
* for other dissolved substances, :math:`D_0` is estimated from local
  temperature (and, depending on the per-substance flag **D0_funcT_opt** set
  in substance.F90, from the dynamic viscosity of water) using the
  per-substance coefficients **D0_m0**/**D0_m1**, then converted from an
  infinite-dilution to a porewater diffusivity (factor 0.94,
  :cite:p:`boudreau_1997` p.125, after Li and Gregory, 1974).

At the bottom of the sediment column, :math:`F_{k-1} = 0`.

At the sediment surface (water-sediment interface, k = ksmax):

:math:`F_{ksmax} = \beta \, (Cw - Cs_{ksmax}) - Wsi_{ksmax} \, Cs_{ksmax}`

where Cw is the bottom water concentration. Three expressions are proposed
for the mass transfer coefficient :math:`\beta`, depending on
**choice_flxdiss_diffsed** (set in paraMUSTANG.txt):

* **choice_flxdiss_diffsed = 1**: Fick's law, with the diffusive sublayer
  thickness supposed to be half the thickness of the top sediment layer,
  using the constant namelist diffusivity **xdifsi1** (same for all
  dissolved substances, not corrected for tortuosity):

  :math:`\beta = \frac{2 \, xdifsi1}{dzs_{ksmax} + dz(1)}`

  where :math:`dz(1)` is the thickness of the bottom water grid cell

* **choice_flxdiss_diffsed = 2**: Fick's law, with the diffusive sublayer
  thickness supposed to be the distance **epdifi** (given in
  paraMUSTANG.txt), using the same constant diffusivity **xdifsi1**:

  :math:`\beta = \frac{xdifsi1}{0.5 \, dzs_{ksmax} + epdifi}`

* **choice_flxdiss_diffsed = 3** (default): formulation proposed by
  :cite:p:`boudreau_1997`:

  :math:`\beta = \frac{Ds_{ksmax}}{\delta_e}`

  where :math:`\delta_e` is the thickness of an effective diffusive sublayer
  that has a completely linear gradient and the same flux as the real
  diffusive sublayer. In practice, :math:`\beta` is evaluated directly with
  the :cite:p:`shaw_hanratty_1977` correlation (in
  :cite:p:`boudreau_1997`):

  :math:`\beta = 0.0889 \, u_* \, Sc^{-0.704}`

  where :math:`u_*` is the bottom shear velocity and Sc the Schmidt number
  (kinematic viscosity / molecular diffusivity; Sc = 1000 for temperature
  and salinity, substance-specific otherwise).

.. note ::

   l_fluxwat_IWS (porewater exchange fluxes generated by erosion, settling
   and consolidation) is not available yet in CROCO, and has to be migrated
   from MARS3D.


Bioturbation
************

Namelist booleans involved: l_bioturb, l_biodiffs (cf :ref:`namsedim_bioturb <namsedim_bioturb>`)

Bioturbation is the combined effect of meio- and macro-fauna living at the
water-sediment interface or in the upper sediment layers: 

- surface biodiffusion (mechanical homogenisation by near-surface organisms)
- bioirrigation (burrow-driven porewater exchange)
- bioadvection (particleingestion at depth, deposition at the surface). 

In MUSTANG, bioturbation is only represented as an apparent biodiffusion coefficient Db,
which is added to the physical diffusion coefficient of particulate
(l_bioturb) and dissolved (l_biodiffs) substances in the sediment.

.. figure:: figures/mustang/fig_bioturb_Db1.jpg
    :width: 9cm
    :align: center

    Db depth profile: maximum and constant over the thickness **dbiotum**
    (zdbm on the figure), then decreasing with depth down to the maximum
    bioturbation depth **dbiotu0** (zdb0) below which it is null.

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/fig_bioturb_Db1_opt.jpg
   :width: 9cm
   :align: center

Db is maximum near the sediment surface, constant over a thickness
**dbiotum**, then decreases exponentially with depth down to a maximum
bioturbation depth **dbiotu0** below which it is null:

:math:`Db(z) = Db_{max} \, e^{-xbioturbk \, (z - dbiotum)/(dbiotu0 - dbiotum)}`
for z > dbiotum, :math:`Db(z) = Db_{max}` otherwise.

Particulate and dissolved substances use independent parameter sets
(**xbioturbmax_part**/**_diss**, **xbioturbk_part**/**_diss**,
**dbiotu0_part**/**_diss**, **dbiotum_part**/**_diss**). In addition, the
dissolved bioturbation coefficient is weighted by the local mud fraction
frmud (ratio of mud to mud+sand+gravel mass concentration): null below
**frmud_db_min**, maximum (unweighted) above **frmud_db_max**, and linearly
interpolated in between — gravel/sand-dominated sediment is assumed
impermeable to dissolved bioturbation.

Particulate bioturbation is solved together with consolidation (explicit,
sub-time-stepped if l_consolid, or alone otherwise); dissolved bioturbation
is solved together with diffusion (see
`Diffusion within sediment and at interface`_ above).

.. warning ::

        These processes are inherited from MARS3D but NOT YET TESTED/VALIDATED
        IN CROCO.


.. _mustang_sed_dens:

Suspended sediment concentration effect on density
**************************************************

With the CPP key SED_DENS, effects of suspended sediment on the density field are 
included with terms for the weight of each sediment class in the equation of 
state for seawater density as:

.. math::

   \rho = \rho_w+\sum_{i=1}^{nvpc}\frac{C_i}{\rho_{s,i}}\left(\rho_{s,i}-\rho_{w}\right)

This enables the model to simulate processes where sediment density influences 
hydrodynamics, such as density stratification and gravitationally driven flows.

.. note:: 

        Sand variables treated as 2D variables are 
        excluded from the sum and do not modify density



.. _mustang_morphodynamic:

Morphodynamic
*************

Activating morphodynamics means that the bathymetry used in the hydrodynamic 
model will evolve with time. The following figure shows the difference 
between a non-morphodynamic (i.e. morphostatic) simulation and a morphodynamic 
simulation.

The user needs to activate the CPP key **MORPHODYN** and set the boolean 
l_morphocoupl to true (see :ref:`&namsedim_morpho <namsedim_morpho>`) to run in 
morphodynamic mode.

.. figure:: figures/mustang/morpho.png
    :width: 12cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/morpho_opt.png
   :width: 12cm
   :align: center

The user can also accelerate morphologic evolution by using the MF parameter 
(see :ref:`&namsedim_morpho <namsedim_morpho>`). In this case, two options are 
available to accelerate the changes:

* MF can amplify the sediment height variation directly (l_MF_dhsed = T) on 
  the water height. In this case, sediment height and the bed-layer composition 
  are not modified. Bedrock location is modified.
* MF can amplify erosion/deposition fluxes (l_MF_dhsed = F). In this case, 
  depending on the sediment classes in the simulation, the bed-layer composition 
  could be different from the case without MF or with (l_MF_dhsed = T), as 
  coarse sediment settles before the finer ones. 
  Sediment height and bed-layer composition are modified, but bedrock 
  location is maintained.


.. figure:: figures/mustang/morpho_MF.png
    :width: 15cm
    :align: center

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mustang/morpho_MF_opt.png
   :width: 15cm
   :align: center


Specific features
-----------------

.. _mustang_dredging_details:

Dredging effect
***************

This feature has been developed to account for the impact of dredging in 
estuaries, channels, and harbors, where these anthropogenic activities 
cannot be overlooked.

During the simulation, sediment is removed from user-defined areas in 
the domain and possibly discharged elsewhere in the domain.


To enable this feature, the user must complete the `dredging_location_file` 
and `dredging_settings_file` with at least one dredging zone
(see :ref:`namelist for dredging <namdredging>`,
:ref:`dredging setting file <dredging_setting_file>` and
:ref:`dredging NetCDF location file <dredging_location_file>`).

An example of a namelist is given here :

.. code-block:: 

     &namdredging
        dredging_location_file = 'dredging_areas.nc'
        dredging_settings_file = 'dredging_settings.txt'
        dredging_out_file = 'dredging_out.nc'
        dredging_dumping_layer = 1
        dredging_dt = 3600.   
        dredging_dt_out = 3600.   /

The feature operates using designated dredging and dumping zones defined by 
`dredging_location_file` and `dredging_settings_file`. 
During the simulation, at user-defined time intervals (`dredging_dt`), 
MUSTANG assesses the depth of dredging areas. 
If the depth in certain cells is too shallow based on user-defined criteria for 
that area, sediment is removed until the criterion is achieved. 
The extracted sediment is then either discharged in the designated dumping 
zone or excluded from the computation. MUDS and SANDS dredged sediments are 
released into the water column at a user-defined sigma level 
(`dredging_dumping_layer`), while GRAVELS are deposited directly. 
The sediments are evenly distributed across the dumping area.
The dredging and the dumping occur instantly.

A dredging zone is characterized by:

* a name
* a location provided in a netcdf file
* a dredging level in meters referenced to mean sea level 
  (and positive towards the bottom)
* a dumping zone where the dredged sediment is discharged. This is optional; 
  the dredged sediment could also simply be removed from the model domain.

A dumping zone is characterized by:

* a name
* a location provided in a netcdf file

This dredging feature can be first explored with the ESTUARY test case, see
:ref:`ESTUARY test case <TESTCASE_ESTUARY>`


.. _dredging_setting_file:

Details of a dredging setting file
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The dredging setting file defines the depth of the dredging in each area and 
the associated dumping area.

It is a text file with a first header line that is not read by MUSTANG.
The file must contain one line per dredging area, and the name must correspond 
to the name used in the 
:ref:`dredging NetCDF location file <dredging_location_file>`.

In the example below, three zones are dredged. Zone_1 and zone_3 dredged sediments 
are dumped in a zone called dump_1. Zone_2 dredged sediments are dumped outside 
of the model area.

The level of dredging is given in m/mean sea level.


.. code-block:: 

    #Dredging_area depth(m/mean sea level) Dumping_area 
    zone_1     20.        dump_1
    zone_2     16.        none
    zone_3     25.        dump_1


.. tip::

    To dump outside of the model area, put `none` in the dumping area column


.. note::

    Criteria to dredge

    Sediment layers are dredged while h - (hsed - hsed_init) < dredg_depth
    
    With:
    
    * h: model bathymetry at initial state (m/mean sea level)
    * hsed: sediment height (m)
    * hsed_init: sediment_height at initial state (m). This is used to follow 
      bedrock level even in morphostatic simulation.
    * dredg_depth: depth defined in the `dredging_setting_file`

    If the dredg_depth aimed is in the middle of a sediment layer, the layer 
    is partially dredged.



.. _dredging_location_file:

Details of a dredging NetCDF location file
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For each dredging or dumping name specified in the settings file, a 
corresponding variable of the same dimensions as the model must be present in 
the NetCDF file, containing:

* 0 = outside the area
* 1 = inside the area

The total surface of each dumping zone is computed by summing the surface 
areas of all cells within the zone. These total surfaces are then used to 
evenly distribute the dredged sediments.

An example of a NetCDF file header is given below:

.. code-block:: 

        dimensions:
          eta_rho = 92 ;
          xi_rho = 202 ;
        variables:
          double zone_1(eta_rho, xi_rho) ;
          double zone_2(eta_rho, xi_rho) ;
          double zone_3(eta_rho, xi_rho) ;
          double dump_1(eta_rho, xi_rho) ;


.. note::

    Overlapping dredging areas

    In case of overlapping dredging areas, the dredging depths defined in 
    the dredging setting file are used to keep the deepest dredging zone
    in the corresponding cells.


Dredging output file
^^^^^^^^^^^^^^^^^^^^

For each dredging zone and each sediment class, MUSTANG computes the cumulative 
dredged mass over the simulation.

The output file specified in the `dredging_out_file` namelist parameter is a NetCDF 
file with a variable cummulative_mass with dimensions corresponding to the number of sediment 
classes and the number of dredging areas.

An example of a NetCDF file header is given below:

.. code-block:: 

        dimensions:
          lchain = 200 ;
          time = UNLIMITED ; // (188 currently)
          area = 3 ;
          class = 2 ;
        variables:
          double time(time) ; time:units = "seconds since 1900-01-01" ;
          double area(area) ;
          char area_name(area, lchain) ;
          double class(class) ;
          char class_name(class, lchain) ;
          double cummulative_mass(time, class, area)



FAQ and known issues 
--------------------

Coarse sediment in MUSTANG
**************************

With ``l_erosion_by_class = .false.`` (mixture erosion, the former "V1"),
GRAVEL cannot go into suspension, so it will not move. Another way to
deal with GRAVEL in that mode is to declare them as SAND.
They will not travel far anyway in suspension, but at least they will impact the
sediment dynamics. **If their diameter is greater than** ``diam_sand_max``
**(2 mm by default, see** :ref:`namsedim_erosion <namsedim_erosion>` **),
they will not impact the mean critical bed shear stress** (i.e. common
critical bed shear stress for all sediment classes when
``l_erosion_by_class = .false.``).

Nevertheless, ``l_erosion_by_class = .true.`` is recommended to deal with
coarse sediment.

Not yet implemented features 
****************************

Bioturbation and diffusion within the sediment and at the interface are coded but have 
not been tested yet.

