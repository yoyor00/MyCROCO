Tutorial for first steps with MUSTANG
=====================================

Run a test case : ESTUARY
+++++++++++++++++++++++++

1. Get the last version of CROCO

2. Create a new directory for the ESTUARY test case, 
   using ``create_config.bash``, and cd to it:

::

    ./create_config.bash -s $PWD -d ~/CONFIGS -n ESTUARY -o oce-dev -c ESTUARY

This creates ``~/CONFIGS/ESTUARY``, with ``jobcomp`` (already pointing to
the ``OCEAN`` source directory), ``cppdefs.h``, ``param.h`` and
``croco.nml`` already set up for the ESTUARY test case (copies of
``cppdefs_ESTUARY.h``, ``param_ESTUARY.h`` and ``croco_ESTUARY.nml``),
together with every other file of ``TEST_CASES/ESTUARY`` (including
``paramustang_ESTUARY.nml`` and ``parasubstance_ESTUARY.nml``).

3. Check **cppdefs.h**: it should already have (among others)

::

    # undef  SEDIMENT
    # define MUSTANG

4. Compile the model : **./jobcomp**

5. Check **croco.nml**: it should already have the MUSTANG and SUBSTANCE namelists:

::

    &croco_sediments_mustang
        sedname_must = "paramustang_ESTUARY.nml"
    /

    &croco_substance
        subsfilename = "parasubstance_ESTUARY.nml"
    /

6. You can check the paramustang_ESTUARY.nml and parasubstance_ESTUARY.nml which
   define the MUSTANG parameters and the sediment mixture used in this test case
   (mud and sand)

7. Launch the code :

::

    ./croco croco.nml > croco.out

Other test cases are documented in :ref:`Sediment test cases <sediment>`
(DUNE, SED_TOY, TIDAL_FLAT, ...), each with its own set of CPP keys and
namelist files, but following the same steps as above.


Create your own configuration
+++++++++++++++++++++++++++++

First you should have an operationnal hydrodynamic configuration.
Then you can add sediment dynamics to it following these steps.

#. In the param.h file

   * Define the number of substances *ntrc_subs*, this means the 
     number of sediment classes you want to model. For example, 
     if you want to model 1 sand class and 1 mud class, 
     and no other tracers,then *ntrc_subs* = 2.
   * Define the number of sediment layers *ksdmin*,*ksdmax*

#. Modify the cppdefs.h file

   Choose what you want to model with the main CPP keys:
       
   * Without a special CPP key, the model is morphostatic. 
     The seabed evolution does not impact the bathymetry seen by the ocean model. 
     If you want to do morphodynamic runs: 
     
     ::
           
          # define MORPHODYN

     Plus, you will have to put l_morphocoupl=.true. in paraMUSTANG*.txt
 

   * Sand is transported in suspension in 3D by default. 
     This may be very cost-effective for regional-scale modeling 
     (i.e. if your CROCO time step is large compared to the time step 
     needed to guarantee the stability of the explicit settling scheme). 
     To reduce computing time, you can transport sand in suspension in pseudo 2D 
     by defining l_sand2D_n = .true. in :ref:`SUBSTANCE namelist <substance_nml>`.
           
     .. warning::

        If you want to add a source of sand (e.g. rivers) with the pseudo-2D scheme, 
        it has not been tested yet. Most probably your discharge will only be a fraction of what you wanted.
        You will need to either adjust the concentration or to modify step3D_t.F 
        in the following section to sum up the water column fluxes in the bottom layer: 
        ::

           !----------------------------------------------------------
           ! Apply point sources for river runoff simulations
           !----------------------------------------------------------

   
   * Read wave files: 
     ::

        # define WAVE_OFFLINE

     Activates the reading of wave data (this is an existing CROCO CPP option). 
     If combined with #define MUSTANG, it reads significant wave height, wave period, 
     wave direction and bottom orbital velocity. Then the wave-induced bottom shear 
     stress is computed in sed_MUSTANG_CROCO.F90. Note that the significant wave 
     height (or wave amplitude) has to be given for now but is not used to 
     compute the bed shear stress. 

     Header of an example wave file: 

     ::

                dimensions:
            wwv_time = UNLIMITED ; // (2586 currently)
            eta_rho = 623 ;
            xi_rho = 821 ;
                variables:
            double wwv_time(wwv_time) ;
            double hs(wwv_time, eta_rho, xi_rho) ;
                hs:_FillValue = -32767. ;
            double t01(wwv_time, eta_rho, xi_rho) ;
                t01:_FillValue = -32767. ;
            double dir(wwv_time, eta_rho, xi_rho) ;
                dir:_FillValue = -32767. ;
            double ubr(wwv_time, eta_rho, xi_rho) ;
                ubr:_FillValue = -32767. ;


   * Read NetCDF files for solid discharge in rivers: 

     ::

            #  define PSOURCE_NCFILE
            #  define PSOURCE_NCFILE_TS
    
     It reads the concentration values in get_psource_ts.F

#. Compile like with your hydrodynamic only simulation, with jobcomp

#. Create your SUBSTANCE & MUSTANG input files

   * Write down the name and location of your files in the croco.nml file
     (see :ref:`Input file: croco.nml <mustang_croconml>`), pointing to your
     :ref:`MUSTANG namelist <mustang_nml>` and
     :ref:`SUBSTANCE namelist <substance_nml>`

   * Create the substance file by copying **MUSTANG/parasubstance_full_example.nml**.
     Keep only the sections that matter (e.g. don't keep a listing of sand and gravel
     parameters if your run only includes muds). Remember that the number of variables
     should correspond to **ntrc_subs** in param.h

   * Create a user-defined MUSTANG namelist by copying **MUSTANG/paramustang_full_example.nml**.
     Keep only the parameter values that matter for your configuration, but keep every
     namelist group header, even empty, since the whole file is read group by group.
     If MUSTANG does not find a parameter in the user-defined namelist file, it will use
     the default value declared in the code (see :ref:`Default parameter values
     <mustang_default_values>`).
 


Run a realistic test case : COASTAL / VILAINE
++++++++++++++++++++++++++++++++++++++++++++++

``COASTAL`` (``TEST_CASES/REALIST_EXAMPLES/``) is a realistic MUSTANG/SUBSTANCE
configuration of the Vilaine estuary (known as ``VILAINE`` in the ``BENCH``
test suite), forced with real tides, river discharge, waves and ONLINE
atmospheric fluxes, unlike the idealized cases above. Unlike ESTUARY and
TIDAL_FLAT, its input data files are not stored in the CROCO repository and
must be downloaded separately.

1. Create a new directory for the COASTAL test case, using ``create_config.bash``, and cd to it:

::

    ./create_config.bash -s $PWD -d ~/CONFIGS -n VILAINE -o oce-dev -c COASTAL

This creates ``~/CONFIGS/VILAINE``, with ``jobcomp``, ``cppdefs.h``,
``param.h`` and ``croco.nml`` set up from the ``COASTAL`` test case files,
together with ``paramustang_COASTAL.nml`` and ``parasubstance_COASTAL.nml``.

2. Download and extract the real input data into this directory:

::

    https://data-croco.ifremer.fr/CI/CI_CROCO.tar.gz

.. note::

   This archive is large (about 3.3 GB). Extract and store the data.

3. Check the paths to the input data in **croco.nml**, adjust them 
   if you placed the data elsewhere:

::

    &croco_grid
      grdname = "croco_grd.nc"
    /

    &croco_initial
      ininame = "vilaine_ini.nc"
    /

    &croco_forcing
      frcname = "croco_frc_tpxo7_croco.nc"
    /

    &croco_boundary
      bry_file = "bry_vilaine_201501.nc"
    /

    &croco_wave_offline
      wave_file = "wave_vilaine_201501.nc"
    /

    &croco_psource_ncfile_data
      psource_qbarname = "croco_runoff_vilaine.nc"
    /

    &croco_online
      pathbulk = "./"               ! directory holding the ONLINE atmospheric forcing files
    /

4. Compile the model : **./jobcomp**

5. Launch the code :

::

    ./croco croco.nml > croco.out



Once the run has finished, the sediment-related fields are in ``croco_his.nc``
(and ``croco_rst.nc`` for a restart), alongside the usual hydrodynamic
fields. 

Which of them get written is controlled by the
:ref:`namsedoutput <namsedoutput>` namelist (classic NetCDF output) or by
the XIOS field file (``field_def_croco.xml``) if ``XIOS`` is defined; see
:ref:`Output options <mustang_outputs>` for the complete list and how to
enable each one. A few of the most commonly checked:

* **tauskin**, **tauskin_c**, **tauskin_w**: total, current-only and
  wave-only bottom shear stress (N.m\ :sup:`-2`) compare against each
  sediment class' critical shear stress to see where/when erosion 
  actually occurs.

* Sediment concentration in the water column: one 3D field per class, named
  after it (e.g. **MUD**, **SAND**, in g/l), same names as in
  :ref:`SUBSTANCE namelist <substance_nml>`; this is the same variable
  SUBSTANCE already writes for every tracer, not something specific to
  MUSTANG.

* Sediment concentration in the bed: one field per class with a ``_sed``
  suffix (e.g. **MUD_sed**, **SAND_sed**, in g/l), on the sediment vertical
  grid (``ksmi``/``ksma``/``dzs``) rather than the water-column one; see
  :ref:`Deposit process <mustang_deposit>` and :ref:`Erosion process
  <mustang_erosion>` above for how these evolve, and **frmudsup**
  (``l_outsed_frmudsup``) for the mud fraction of the surface layer
  specifically.
