Adding Rivers
=============

If you want to include rivers in your simulation domain, there are several 
variables to define as follows:

* the number of rivers: Nsrc
* the position of the rivers on the model grid: **Isrc** and **Jsrc**
* the zonal or meridional axis of the river flow: **Dsrc**
* **if flow (and concentration) is constant**, the flow rate of the river 
  (in m3/s): **Qbar** (positive or negative)
* **if flow (and concentration) is variable and read from a netCDF file**, 
  the direction of the flow, **qbardir**: 

  *  1 for west-east / south-north
  * -1 for east-west / north-south

* the type of tracer advected by the river: **Lsrc**
* the value or concentration: **Tsrc**

Constant flow and concentration
###############################

To do this, you need to define the CPP key in cppdefs.h:
::
  
    #define PSOURCE

And recompile. 

Then, in the croco.nml file:
::    

    &croco_psource
      psource_Nsrc = 2
    /
    
    &croco_psource_data
      psource_Isrc(1) = 3, psource_Jsrc(1) = 54, psource_Dsrc(1) = 1, psource_Qbar(1) = 200.
      psource_Isrc(2) = 3, psource_Jsrc(2) = 40, psource_Dsrc(2) = 0, psource_Qbar(2) = 200.
    /

    &croco_psource_tracer
      psource_Lsrc(1,1) = T      ! River #1, tracer #1 (temperature)
      psource_Lsrc(1,2) = T      ! River #1, tracer #2 (salinity)
      psource_Lsrc(2,1) = T      ! River #2, tracer #1 (temperature)
      psource_Lsrc(2,2) = T      ! River #2, tracer #2 (salinity)
      psource_Tsrc0(1,1) = 20.   ! River #1, tracer #1 (temperature)
      psource_Tsrc0(1,2) = 15.   ! River #1, tracer #2 (salinity)
      psource_Tsrc0(2,1) = 20.   ! River #2, tracer #1 (temperature)
      psource_Tsrc0(2,2) = 15.   ! River #2, tracer #2 (salinity)
    /


where ``psource_Nsrc=2`` is the number of rivers processed. Each variable is a vector of size psource_Nsrc.
psource_Isrc and psource_Jsrc are the i, j indices where the river is positioned; psource_Dsrc indicates the orientation (0 for zonal, i.e. along the U direction; 1 for meridional, i.e. along the V direction); and psource_Qbar is the runoff flow value in m3/s, oriented to the east or north depending on the orientation.

Let’s describe parameters for river #1:

* psource_Isrc(1)=3, psource_Jsrc(1)=54 are the i, j indices where the river is positioned
* psource_Dsrc(1)=1  indicates the orientation (here meridional => along V direction)
* psource_Qbar(1)=200 is the runoff flow value in m3/s, oriented to the north
* psource_Lsrc(1,1)=T, psource_Lsrc(1,2)=T are flags indicating whether to read the temperature and salinity tracers
* psource_Tsrc0(1,1)=20 and psource_Tsrc0(1,2)=15 are the temperature and salinity of the river, respectively. 
  You can edit these parameters.

.. warning:: 
  
  The source points must be placed at U or V points of the C-grid, not 
  at RHO-points

You can then run the model:

::

    qsub job_croco_mpi.pbs


Variable flow read in a netCDF file and **constant concentration**
##################################################################

Instead of using a constant flow, you can use a variable flow. 
For that you need to read it from a NetCDF file. 
First define the dedicated CPP key in cppdefs.h:
::

    #define PSOURCE_NCFILE  

And recompile the model. 

Then you also need to prepare the NetCDF river runoff input file. 

To do so, you can choose one of the options:

* If you are using MATLAB croco_tools, you can use ``make_runoff`` 
  (Rivers/make_runoff.m) which detects the main rivers located in your domain 
  (from the **RUNOFF_DAI** runoff climatology: a global monthly runoff climatology 
  containing the first 925 rivers in the world, 
  from *Dai and Trenberth, 2000*). 
  See https://croco-ocean.gitlabpages.inria.fr/croco_tools/rivers.html
* If you are using Python croco_pytools, you can use ``make_rivers.py``.
  See https://croco-ocean.gitlabpages.inria.fr/croco_pytools/


.. warning:: 

    The order of the sources in the ``croco.nml`` file must match the order in 
    the NetCDF file. 
    This is implicitly the case if you generate your runoff file with 
    croco_tools or croco_pytools, 
    which provide the lines to add to your croco.nml file.
  

Variable flow and **variable concentration** from a netCDF file 
################################################################

To run CROCO with a variable concentration of river tracers, you need to 
define the following CPP key in cppdefs.h:

::

  #define PSOURCE_NCFILE_TS

You also need to prepare your NetCDF input file following the tools 
documentation (MATLAB or Python) and adapt your croco.nml file:

::

  &croco_psource_ncfile_data
    psource_qbarname = "CROCO_FILES/croco_runoff.nc"
    psource_Isrc(1) = 25, psource_Jsrc(1) = 34, psource_Dsrc(1) = 0, psource_qbardir(1) = -1
    psource_Isrc(2) = 30, psource_Jsrc(2) = 19, psource_Dsrc(2) = 0, psource_qbardir(2) = -1
  /
  
  &croco_psource_tracer
    psource_Lsrc(1,1) = T      ! River #1, tracer #1 (temperature)
    psource_Lsrc(1,2) = T      ! River #1, tracer #2 (salinity)
    psource_Lsrc(2,1) = T      ! River #2, tracer #1 (temperature)
    psource_Lsrc(2,2) = T      ! River #2, tracer #2 (salinity)
  /



You can also edit these parameters. 


Using a nest
############

The above procedure can be applied to a nested grid to generate 
a runoff file named:

::

  croco_runoff.nc.1


.. note:: 
  
  The runoff has a default vertical profile defined in CROCO as an 
  exponential vertical distribution of velocity. It is in ``analytical.F``, 
  subroutine ``ana_psource``, if you need to change it. 

