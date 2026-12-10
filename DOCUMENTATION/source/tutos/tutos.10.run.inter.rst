Running with interannual forcing
--------------------------------

Run after classical interannual pre-processing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Before running, you should prepare your interannual input files by following the 
interannual preprocessing tutorial in the 
croco_tools (https://croco-ocean.gitlabpages.inria.fr/croco_tools/) or 
croco_pytools (https://croco-ocean.gitlabpages.inria.fr/croco_pytools/)
documentation. 

To run a plurimonth simulation, we provide the following scripts in 
``~/croco/croco/SCRIPTS/Plurimonths_scripts``:

* ``run_croco_inter.bash``: plurimonth run with interannual forcing
* ``run_croco.bash``: plurimonth run with climatological/cycling forcing. 
  It is a simplified version of run_croco_inter.bash which is not described below.


These scripts: 

* get the grid, the forcing, the initial and the boundary files
* run the model for 1 month
* store the output files in a specific form: *e.g.* ``croco_avg_Y????M?.nc`` 
* replace the initial file by the restart file (``croco_rst.nc``) which has 
  been generated at the end of the month
* re-launch the model for the next month

A dedicated namelist input file is also required and provided: 
``~/croco/croco/SCRIPTS/Plurimonths_scripts/croco_inter.nml``

All these files are already copied to your configuration directory if you 
have used ``create_config.bash``. Otherwise, copy them from the source 
directory to your configuration directory. 

#. Edit ``run_croco_inter.bash``:
   Paths should already be correct. 

   ::

        #
        # Name used for the input files. For example croco_grd.nc
        MODEL=croco

        # Scratch directory where the model is run
        SCRATCHDIR=`pwd`/SCRATCH

        # Input directory where the croco_inter.in input file is located
        INPUTDIR=`pwd`/CROCO_IN  # prod architecture
        #INPUTDIR=`pwd`          # dev architecture

        # AGRIF input file which defines the position of child grids
        AGRIF_FILE=AGRIF_FixedGrids.in

        # Directory where the croco input NetCDF files (croco_grd.nc, ...) are stored
        MSSDIR=`pwd`/CROCO_FILES

        # Directory where the croco output and restart NetCDF files (croco_his.nc, ...) are stored
        MSSOUT=$SCRATCHDIR

        # CROCO executable
        CODFILE=croco

   .. warning:: 
          Check ``INPUTDIR`` depending on the architecture you chose 
          (prod or dev architecture)

   Number of MPI CPUs and command for running
   ::
 
        # number of processors for MPI run
        NBPROCS=4

        # command for running the model: ./ for sequential job, mpirun -np NBPROCS for MPI run
        # WARNING: for mpi run command, it is needed to add a space at the end and take care about ./
        RUNCMD='./'
        #RUNCMD="mpirun -np $NBPROCS ./"
        #RUNCMD="$MPI_LAUNCH ./"
        #RUNCMD='srun ./'
        #RUNCMD="mpiexec -np ${NBPROCS} ./"

   Define environment variables for OpenMP
   ::

     OMP_SCHEDULE=static
     OMP_NUM_THREADS=2
     OMP_DYNAMIC=false
     OMP_NESTED=false
     KMP_LIBRARY=throughput
     KMP_STACKSIZE=2m
     KMP_DUPLICATE_LIB_OK=TRUE

   Types of forcing
   ::

     # Define which type of inputs are used
     #
     BULK_FILES=1
     FORCING_FILES=0
     CLIMATOLOGY_FILES=0
     BOUNDARY_FILES=1
     RUNOFF_FILES=0
     TIDE_FILES=0
     ONLINE_FILES=0
     ONLINEFREQ=4
     ONLINEPATH="../DATA/CFSR_Benguela_LR" # we recommend using an absolute path

        
   Names of forcing files
   ::

     # Atmospheric bulk file suffix (croco_blk_ATMOS_BULK_Y????M??.nc) - NOT USED IF ONLINE
     ATMOS_BULK=ERA5
     # Atmospheric forcing file suffix (croco_frc_ATMOS_FRC_Y????M??.nc) - NOT USED IF BULK or ONLINE
     ATMOS_FRC=QSCAT
     # Oceanic boundary and initial files suffix (croco_ini_OGCM_Y????M??.nc and croco_bry_OGCM_Y????M??.nc)
     OGCM=SODA
     # Runoff file suffix (croco_runoff_RUNOFF_Y????M??.nc)
     RUNOFF=DAI
     # Tide file suffix (croco_frc_TIDE_FRC.nc)
     TIDE_FRC=tpxo7_croco

   Time step settings
   ::

        # Model time step [seconds]
        DT=3600
        # Number of barotropic time steps within one baroclinic time step [number], 
        # NDTFAST in croco.nml
        NFAST=60

   Agrif nesting settings
   ::

        # Total number of grid levels (1: No child grid)
        NLEVEL=1
        # AGRIF nesting refinement coefficient
        AGRIF_REF=3

   Date settings (according to ``crocotools_param.m`` for MATLAB tools 
   or ``*.ini`` files for Python tools)

   ::

        # WARNING: months must be given without leading zero (1, 2, ..., 9, 10, ...),
        #          not 01, 02, ..., 09 (bash arithmetic would interpret them as octal numbers).
        #          Use MTH_FORMAT below to get 2-digit months in the output file names.
        #
        # Start and end year 
        NY_START=2005
        NY_END=2005
        # Start and end month
        NM_START=1
        NM_END=3
        # Set month format at 1 or 2 digits (for input and output files):
        # "%01d" = 1 digit/ "%02d" = 2 digit  
        MTH_FORMAT="%02d"
        #  Time Schedule  -  TIME_SCHED=0 --> yearly files
        #                    TIME_SCHED=1 --> monthly files
        TIME_SCHED=1

        # Number of years that are considered to be part of the spin-up 
        # (i.e. 365 days per year)
        NY_SPIN=0

   Output settings
   ::

     # Output frequency [days]
     #   average
     ND_AVG=3
     #   history (if = -1 set equal to NUMTIMES, the end of each month/year)
     ND_HIS=-1
     #   restart (if = -1 set equal to NUMTIMES, the end of each month/year)
     ND_RST=-1

   .. note::

     The mandatory ``&croco_calendar`` block (``start_date``/``end_date``) of the
     generated ``croco_inter.nml`` is filled in automatically by the script for
     each month/year of the run — there is nothing to set here.

   Restart settings
   ::

        #  Restart file - RSTFLAG=0 --> No Restart
        #               - RSTFLAG=1 --> Restart
        RSTFLAG=0

        # Cold start Year and Month - define the Year and Month of the cold start ini file
        NY_COLDSTART=2005
        NM_COLDSTART=1

   .. warning::
          
     To avoid restart issues, make sure ``NY_COLDSTART`` and ``NM_COLDSTART`` match the date of the cold-start initial condition file.

     When restarting from a previous run (i.e. from a .rst file), simply set ``NY_COLDSTART`` and ``NM_COLDSTART`` to any prior date to insure exact restartability.

#. Launch the simulation
   Copy the appropriate job script
   ::

        cp ~/croco/croco/SCRIPTS/Plurimonths_scripts/example_job_run_croco_inter.pbs .

   Check the MPI settings and launch the job
   ::

        qsub example_job_run_croco_inter.pbs

#. Check your outputs:
   You should have
   ::

        croco_his_Y2000M1.nc
        croco_his_Y2000M2.nc
        croco_his_Y2000M3.nc
        croco_avg_Y2000M1.nc
        croco_avg_Y2000M2.nc
        croco_avg_Y2000M3.nc
        croco_rst.nc


Alternative method: online interpolation of atmospheric bulk forcing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Instead of pre-processing your atmospheric bulk forcing, you can use online 
interpolation of atmospheric bulk forcing. 

To do so:

#. Your atmospheric files need to be in a format readable by CROCO:
   The following forcings are currently implemented for online interpolation:

   * In MATLAB croco_tools:

     * CFSR data pre-formatted using the script ``Process_CFSR_files_for_CROCO.sh`` 
       available in ``croco_tools``
     * ERAI data pre-formatted using ``reformat_ECMWF.m`` (used in ``make_ECMWF.m`` 
       in ``croco_tools``)
     * AROME data formatted in the Météo-France framework

   * In Python croco_pytools:

     * ERAI data pre-formatted using ``download_era5.py``

#. Edit ``cppdefs.h``
   In the ``Surface forcing`` section
   ::

        #  define ONLINE
        #  ifdef ONLINE 
        #   undef  AROME
        #   undef  ERA_ECMWF
        #  endif

   .. note:: 
          For ``ONLINE`` interpolation, the default is CFSR format. ``AROME`` 
          and ``ERA_ECMWF`` are also available by defining the appropriate CPP keys. 

#. Recompile the model
   First copy your old executable to keep it, then recompile
   ::

        cp croco croco.bck
        ./jobcomp > jobcomp.log.online

#. Link or copy the CFSR files to your ``DATA`` directory
   ::

        mkdir DATA/CFSR_Benguela_LR/ 
        #ln -s ~/DATA/METEOROLOGICAL_FORCINGS/CFSR/BENGUELA/CROCO_format/*2005*.nc DATA/CFSR_Benguela_LR/.
        cp ~/DATA/METEOROLOGICAL_FORCINGS/CFSR/BENGUELA/CROCO_format/*2005*.nc DATA/CFSR_Benguela_LR/.

#. Check and, if necessary, edit the last section of ``croco_inter.nml``
   ::

        online:    byear  bmonth recordsperday byearend bmonthend / data path
                   NYONLINE   NMONLINE      4             2011     3
                  ../DATA/CFSR_Benguela_LR/


#. Re-run the model
   ::

        qsub example_job_run_croco_inter.sh

    
   .. note:: 
          In case of errors while using ONLINE, they are probably associated with 
          time issues: check the time in your CFSR input files, and check your 
          time origin Yorig. 

  
