Coupling tools contents
=======================

The ``croco/SCRIPTS/SCRIPTS_COUPLING`` toolbox contains several subdirectories: 

* SCRIPTS_TOOLBOX: contains all the scripts, namelists, and routines
* OASIS_IN: contains base namelists and compilation file examples 
* CROCO_IN: contains base namelists
* WW3_IN: contains base namelists and useful files for compilation
* WRF_IN: contains base namelists and useful files for compilation
* TOY_IN: contains the toy model sources and base namelists


================================ =============================================================
submitjob.sh                     Script to create and launch job
mynamelist.sh                    Namelist for the run ( models, dt, output,...)
myjob.sh                         Information about the job (date, job duration,...)
myenv_mypath.sh                  Machine environment and path to models
================================ =============================================================

In ``OASIS_IN`` directory:

================================ ========================================================================
make.MACHINE                     Example files for OASIS compilation on different MACHINES
namcouple.base.*                 |  Namelist files for the different coupled modes in which
                                 |  ``<...>`` will be replaced by ``cpl_nam.sh`` from ``SCRIPTS_TOOLBOX``
namcouple.base.aw.debug          Example of a namelist file with debug options
namcouple.base.aw.nointerp       Example of namelist with given interpolation file
================================ ========================================================================

In ``CROCO_IN`` directory:

==================== ================================================================================
croco.nml.base       | Base namelist file for CROCO (time stepping, input, output...), 
                     | in which ``<...>`` will be replaced by ``oce_nam.sh`` from ``SCRIPTS_TOOLBOX``
cppdefs.h.base       | Base cppdefs.h file for CROCO in which coupling options will be 
                     | replaced by ``oce_compile.sh`` from ``SCRIPTS_TOOLBOX``
param.h.base         | Base param.h file for CROCO in which grid size and MPI options will be
                     | replaced by ``oce_compile.sh`` from ``SCRIPTS_TOOLBOX``
jobcomp              Script to compile CROCO, with adapted paths and environment variables
==================== ================================================================================

In ``WRF_IN`` directory:

================================ ==========================================================================
compile.wrf.*                    Jobs to launch ``make_WRF_compil`` on some machines
make_WRF_compil                  Script to compile WRF
configure.namelist.real          Configure file to edit for running real.exe
run_real.bash                    Script to run real.exe (WRF pre-processing)
job.real.*                       Job script to run real.exe
namelist.input.base.complete     | Namelist base in which ``<...>`` will be replaced by ``run_real`` 
                                 | and ``atm_nam.sh`` from ``SCRIPTS_TOOLBOX``
README.namelist                  README with all the namelist options available (also available in WRF)
myoutfields.txt                  | Example of a file that can be prescribed in the WRF namelist to
                                 |  add or remove variable outputs
**CONFIGURE_WRF/MACHINE**
-----------------------------------------------------------------------------------------------------------
    configure.wrf.coupled        Example of a configure file for compiling WRF in coupled mode
    configure.wrf.uncoupled      Example of a configure file for compiling WRF in forced mode
================================ ==========================================================================

In ``WW3_IN`` directory:

================================ =============================================================
switch_*                         Switches for the different modes
ww3_grid.inp.base                | Grid input file in which ``<...>`` (time steps, etc.)
                                 | will be replaced by ``wav_getfile.sh`` script
ww3_prnc.inp.*                   prnc input file for preparing WW3 input files
ww3_strt.inp                     strt input file for running ``ww3_strt``
ww3_shel.inp.base.*              | shel input files for the different modes in which ``<...>``
                                 | (dates, etc) will be replaced by ``wav_getfile.sh``
ww3_ounf.inp.base                ounf input file in which dates will be replaced
ww3_ounp.inp.base                ounp input file in which dates will be replaced
ww3_bounc.inp                    boundary input file for running ``ww3_bounc``
make_WW3_compil                  Script to compile WW3
**modified_ftn**                 Directory with a few WW3 functions modified from v6.07.1
================================ =============================================================

In ``SCRIPTS_TOOLBOX`` directory:

================================ =============================================================
\*_nam.sh                        | Update pre-filled namelist with ``mynamelist.sh``
                                 | information
\*_get*.sh                       Get input files for the models
\*_putfile.sh                    | Retrieve output and restart files and put them where they are
                                 | specified in header_*.sh
chained_job.sh                   | Submit all jobs at the beginning, with each following job
                                 | depending on the previous one
caldat.sh                        Return the calendar date and time given a Julian date
julday.sh                        | Calculate the Julian Day Number for a given month, day,
                                 | and year
caltools.sh                      Compute dates for the experiment
getversion.sh                    Return the model version used (and write it in the log file)
**MACHINE**
----------------------------------------------------------------------------------------------
    header.MACHINE               | Job header for different machines,
                                 | paths to model executables, input directories,
                                 | namelists, and execution, output, and restart directories
    launch.MACHINE               | Script to create app.conf file for launching coupled runs 
                                 | with MPMD (multiple executables launched on HPC clusters)
    myenv.MACHINE*               | Necessary modules on the different machines to compile and
                                 | run the models
**NAMELIST**
----------------------------------------------------------------------------------------------
    namelist_*                   | Different namelists which are concatenated in 
                                 | create_config to build ``mynamelist.sh``
**PATHS**
----------------------------------------------------------------------------------------------
    path_*.sh                    Script used in ``create_config`` to build ``myenv_mypath.sh``
**OASIS_SCRIPTS**
----------------------------------------------------------------------------------------------
create_oasis_grids_for_wrf.sh    | Script to create grids.nc and masks.nc files for
                                 | OASIS for WRF (useful only if you are using a version of WRF
                                 | in which the oasis function is not implemented. In the wrf-croco 
                                 | fork the function is implemented and this script is not used). 
create_oasis_restart_from_cal... | Script to create restart files for OASIS from calm conditions
                                 | This script is called in ``cpl_getrst.sh``
create_oasis_restart_from_pre... | Script to create restart files for OASIS from pre-existing
                                 | model files. This script can be called in 
                                 | ``cpl_getrst.sh``
create_oasis_toy_files.sh        | Script to create files that will be used by the toy model
                                 | to mimic another model.
from_*.sh                        Useful functions called by the previous scripts
to_wrf_stag_grid.sh              Useful functions called by the previous scripts
mpmdconf_create.sh               | script to create required config file to run multiple 
                                 | executables on HPC clusters 
================================ =============================================================

.. note:: 
    MPMD (Multiple Program Multiple Data) is supported on some machines. 
    Different executables are launched and communicate with each other using 
    MPI; all MPI processes are included within the same MPI_COMM_WORLD 
    communicator. This execution method uses a text file (called here ``app.conf``) 
    which contains the mapping between MPI processes and executables


The ``croco_tools/Coupling_tools`` toolbox contains:

================================ =============================================================
**CROCO**
----------------------------------------------------------------------------------------------
README_preprocess_croco          README for croco_tools classic pre-processing (in MATLAB)
README_nest_cpl                  README for preparing nests in coupled runs
make_grid_from_WRF.m             | Script to generate a grid for CROCO from a WRF grid with 
                                 | a possible refinement coefficient
find_childgrid_inparentgrid.m    | Script to find the position of a nested grid in the parent 
                                 | before using AGRIF tools
job_prepro_matlab.pbs            Example job to run MATLAB preprocessing on a supercomputer
prepro_*.m                       Example scripts used by the job script
**WW3**
----------------------------------------------------------------------------------------------
make_ww3_grd_input_i..._grd.m    | Script to generate coord./bathy. files for WW3 from
                                 | a croco_grd.nc file
script_make_CFSR_wind_for_ww3.sh Script to create wind input file for WW3 from CFSR
script_make_WRF_wind_for_ww3.sh  Script to create wind input file for WW3 from WRF
script_make_CROCO_current....sh  Script to create current and level input files for WW3
UV2T.sh                          | Useful function to change from U,V to T grid, used in 
                                 | above-mentioned scripts
**WRF_WPS**
----------------------------------------------------------------------------------------------
    README_download_CFSR_data    Useful README for WPS
    README_wps                   Useful README for WPS
    README.Vtable                Useful README for WPS
    configure.namelist.wps       Configure file to edit for running WPS
    Vtable.CFSR_sfc_flxf06       Vtables for CFSR data
    Vtable.CFSR_press_pgbh06     Vtables for CFSR data
    Vtable.GDAS_4soillevel_my    Vtable for GFS/GDAS data
    METGRID.TBL.GDAS             Table for metgrid
    job.wps.*                    Job scripts to run WPS pre-processing
    run_wps.bash                 Script to run WPS (WRF pre-processing)
    **CONFIGURE_WPS**            Examples of configure files for compiling WPS
================================ =============================================================

