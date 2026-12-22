
***************
Parallelisation
***************

CROCO has been designed to be optimized on both shared and distributed memory parallel computer 
architectures. Parallelization is done by two-dimensional subdomain partitioning. Multiple 
subdomains can be assigned to each processor in order to optimize the use of processor cache 
memory. This allows super-linear scaling, when performance grows even faster than the number of CPUs.

**Related CPP options:**

=============== ===============================================
OPENMP          Activate OpenMP parallelization protocol
MPI             Activate MPI parallelization protocol
OPENACC         Activate GPU computation protocol
MPI_NOLAND      No computation on land only CPUs (needs preprocessing)
PARALLEL_FILES  Output one file per CPU
NC4_PAR         Use NetCDF4 capabilities
XIOS            Dedicated CPU for output (needs XIOS installed)
=============== ===============================================

*Preselected options:*

.. code-block:: fortran

   # undef MPI
   # undef OPENMP
   # undef MPI_NOLAND
   # undef PARALLEL_FILES
   # undef NC4_PAR
   # undef XIOS

.. important ::

    Using **MPI_NOLAND** requires a preprocessing step (see
    :ref:`Excluding land-only processors <parallel_mpi_noland>`) and, by default,
    a grid file named ``croco_grd.nc`` located in the root directory of your
    configuration (i.e. the directory containing the CROCO executable).

Parallel strategy overview
##########################


Two kinds of parallelism are currently supported by CROCO: MPI (distributed memory) or OpenMP (shared memory).

CROCO does not currently support MPI+OpenMP hybrid parallelization: the CPP keys ``MPI`` and ``OPENMP`` are mutually exclusive.

OpenMP (``#define OPENMP``)
***************************

.. image:: figures/parallel/parallel_openmp.png

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_openmp.svg


**Variables in param.h:**

* ``NPP``: the number of threads
* ``NSUB_X``: number of tiles in the XI direction
* ``NSUB_E``: number of tiles in the ETA direction

``NSUB_X`` x ``NSUB_E`` has to be a multiple of ``NPP``. Most of the time, we set ``NPP=NSUB_X*NSUB_E``

**Example 1:**

One node with 8 cores:
NPP=8, NSUB_X=2, NSUB_E=4

.. image:: figures/parallel/parallel_openmp_example1.png

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_openmp_example1.svg

Each thread computes **one** sub-domain.

**Example 2:**

Still one node with 8 cores:
NPP=8, NSUB_X=2, NSUB_E=8

.. image:: figures/parallel/parallel_openmp_example2.png

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_openmp_example2.svg

Each thread computes **two** sub-domains.

**Code structure**

* OpenMP is **NOT** implemented at loop level
* but uses a domain decomposition (similar to MPI) with parallel region
* use of *First touch initialisation* so working arrays are attached to the same thread
* working arrays have the size of the sub-domain only 

.. figure:: figures/parallel/parallel_openmp_region1.png
  :scale: 50 %

  Example of a parallel region

..
   IMAGE-REVIEW-CODE: temporary transcription of the screenshot above

.. code-block:: fortran

   C$OMP PARALLEL
       Call step3D_t_thread()
   C$OMP END PARALLEL


.. figure:: figures/parallel/parallel_openmp_region2.png
  :scale: 50 %

  Inside a parallel region

..
   IMAGE-REVIEW-CODE: temporary transcription of the screenshot above

.. code-block:: fortran

   Do tile=my_first,my_last  ! Loop on the tiles computed
                              ! by the current thread
       Call compute_1(tile)  ! No Synchronisation needed
       Call compute_2(tile)  ! by these procedures
   Enddo
   C$OMP BARRIER ! synchronisation

   Do tile=my_first,my_last  ! Loop on the tiles computed
                              ! by the current thread
       Call compute_3(tile)  ! No Synchronisation needed
       Call compute_4(tile)  !
   Enddo
   C$OMP BARRIER ! synchronisation

Here Compute_1 and Compute_2 cannot write to the same index of a global array.

MPI (``#define MPI``)
*********************

**Variables in param.h:**
 
* ``NP_XI``: decomposition in XI direction
* ``NP_ETA``: decomposition in ETA direction
* ``NNODES``: number of cores (=``NP_XI*NP_ETA``, except with ``MPI_NOLAND``)
* ``NPP = 1``
* ``NSUB_X`` and ``NSUB_E``, number of sub-tiles (almost always =1)

.. image:: figures/parallel/parallel_mpi.png
  :scale: 66 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_mpi.svg
   :scale: 66 %


**Example 1:**

8 cores:

* NP_XI=2, NP_ETA=4, NNODES=8
* NPP=1, NSUB_X=1, NSUB_E=1

.. image:: figures/parallel/parallel_mpi_example1.png
  :scale: 50 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_mpi_example1.svg
   :scale: 50 %

**Example 2:**

8 cores:

* ``NP_XI=2``, ``NP_ETA=4``, ``NNODES=8``
* ``NPP=1``, ``NSUB_X=1``, ``NSUB_E=2``

.. image:: figures/parallel/parallel_mpi_example2.png
  :scale: 50 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_mpi_example2.svg
   :scale: 50 %


.. _parallel_mpi_noland:

Excluding land-only processors (``MPI_NOLAND``)
************************************************

With a standard MPI decomposition, processors handling a subdomain made entirely of
land points still allocate memory and take part in the global communications, without
doing any useful computation. The **MPI_NOLAND** option removes these land-only
processors from the decomposition, so that only subdomains containing at least one
ocean point are assigned a CPU.

.. figure:: figures/parallel/parallel_mpi_noland_atlantic.png
  :scale: 60 %

  Example of a regular decomposition (left) compared to the same decomposition with
  land-only processors excluded (right, white subdomains).

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. figure:: figures/parallel/parallel_mpi_noland_atlantic.svg
  :scale: 60 %

  Example of a regular decomposition (left) compared to the same decomposition with
  land-only processors excluded (right, white subdomains).

With this option, the relation ``NNODES = NP_XI x NP_ETA`` no longer holds: ``NNODES``
is the (smaller) number of CPUs actually used, once land-only subdomains have been
discarded from the ``NP_XI x NP_ETA`` grid.

This requires a preprocessing step to determine, for a given grid and a given maximum
number of CPUs, the decomposition that excludes the most land-only subdomains.

**1. Preprocessing**

The preprocessing tool is located in ``MPI_NOLAND`` at the root of the CROCO sources:

.. code-block:: bash

   cd MPI_NOLAND
   # edit Makefile: compiler, options and NetCDF location
   make

Edit the ``namelist`` to set the grid file name (``cbathy``) and the maximum number of
CPUs to test (``jprocx``), then run the tool:

.. code-block:: bash

   ./mpp_optimiz

It prints the optimal decomposition (``NNODES``, ``NP_XI``, ``NP_ETA``) and writes a
``COVDTA`` file named ``<covdta>-<NP_XI>x<NP_ETA>_<NNODES>``, which can be used to
visualize the decomposition:

.. code-block:: bash

   ./mpp_plot.py croco_grd.nc benguela-008x005_033

.. figure:: figures/parallel/parallel_mpi_noland_benguela.png
  :scale: 60 %

  Visualization of a decomposition for the Benguela test case: each number is a CPU
  rank assigned to a subdomain containing ocean points; land-only subdomains (shaded)
  are excluded.

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. figure:: figures/parallel/parallel_mpi_noland_benguela.svg
  :scale: 60 %

  Visualization of a decomposition for the Benguela test case: each number is a CPU
  rank assigned to a subdomain containing ocean points; land-only subdomains (shaded)
  are excluded.

**2. Using the decomposition in CROCO**

* activate the CPP key ``MPI_NOLAND``
* in ``param.h``, set ``NP_XI``, ``NP_ETA`` and ``NNODES`` to the values given by the
  preprocessing step (``NNODES`` <= ``NP_XI`` x ``NP_ETA``)
* compile and run as usual, using ``NNODES`` CPUs

.. important::

    The grid file must be named ``croco_grd.nc`` and located in the directory
    containing the CROCO executable. If a different name or location is needed,
    change it at line 136 of ``MPI_Setup.F``.

.. _parallel_staggered_grid:

Variable placement for staggered grids
######################################

We are working on a staggered grid.

For the barotropic solver, there are 3 different grid points where the variables are stored: 

* ``RHO``: This variable is "centered" at each grid cell.
* ``U``: This variable is at the left/right edge of the grid cell.
* ``V``: This variable is at the top/bottom edge of the grid cell
 



Loops and indexes for staggered grids
#####################################



Parallel/sequential correspondence:
***********************************

.. figure:: figures/parallel/parallel_local_global.png
  :scale: 50 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. figure:: figures/parallel/parallel_local_global.svg
  :scale: 50 %

The top image depicts a decomposition of the domain into 2 sub-domains.

The bottom image shows the indices for the total (sequential) domain.


Decomposition:
**************

Example : 2 MPI domains, with 2 sub-domains for each MPI rank (with or without OpenMP)

.. image:: figures/parallel/parallel_mpi_decomp.png
  :scale: 50 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_mpi_decomp.svg
   :scale: 50 %

``Istr``, ``Iend`` are the limits of the sub-domains (without overlap).
They are calculated at the beginning of the subroutine by including


.. figure:: figures/parallel/parallel_mpi_routine.png
  :scale: 50 %

Computation of ``Istr``, ``Iend`` and use of working arrays.

..
   IMAGE-REVIEW-CODE: temporary transcription of the screenshot above

.. code-block:: fortran

   Subroutine compute_1(tile)
   Integer tile, trd
   #include « private_scratch.h » ! Private work arrays
                             ! A2d, A3d
   #include « compute_tile_bounds.h » Compute Istr, Iend

   trd=0
   C$    trd=omp_get_thread_num()
   Call compute_1_tile(Istr,Iend,Jstr,Jend,A2d(1,1,trd),A3d(1,1,trd))
   Return
   end


Halo layer exchanges
####################

CROCO makes use of 2 or 3 ghost cells depending on the chosen numerical schemes.

.. image:: figures/parallel/parallel_mpi_exchange1.png
  :scale: 50 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_mpi_exchange1.svg
   :scale: 50 %


In the example above (2 ghost cells), for correct exchanges, after computation:

 * :math:`\eta` has to be valid on ``(1:Iend)``
 * :math:`u` has to be valid on ``(1:Iend)`` except on the left domain ``(2:Iend)``
   
.. image:: figures/parallel/parallel_mpi_index.png
  :scale: 50 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/parallel/parallel_mpi_index.svg
   :scale: 50 %

``IstrU`` is the lower limit of validity of the ``U`` points.

Computation of auxiliary indexes is done by including a file:

.. code-block:: fortran

   subroutine step2D_FB_tile (Istr, Iend, Jstr, Jend, zeta_new, ...
   ...
   #include "compute_auxiliary_bounds.h"   ! Compute IstrU, IstrR


Dealing with outputs
####################

By default, with MPI activated input and output files are treated in a 
pseudo-sequential way, and one NetCDF file corresponds to the whole domain. 
This has drawbacks when using a large number of computational cores, since each 
core writes its part of the domain sequentially, the time dedicated to output 
increases with the number of cores. Three alternatives are implemented within CROCO. 


**Split files (#define PARALLEL_FILES)**

In this case, each core is writing its part only of the domain in separated files 
(one per MPI domain). This writing is performed concurrently. Another advantage is 
to avoid the creation of huge output files. The domain related output files can be 
recombined using ncjoin utility (in fortran) compiled at the same time as CROCO. 
Note that in this case, input files have to be split as well, using partit utility.

**Parallel NetCDF (#define NC4PAR)**

This option requires a NetCDF4 version installed with parallel capabilities. All cores 
write concurrently to the same file.

**IO server (#define XIOS)** 

XIOS is an external IO server interfaced with CROCO. Information about use and 
installation can be found there https://forge.ipsl.jussieu.fr/ioserver. In this case, 
output variables are defined in .xml files. See also the Diagnostics chapter.  


Run with GPU
############

* The OpenACC directive-based approach is the most appropriate method to develop the 
  GPU version of CROCO. It has a low development cost, and a single program repository can be 
  shared by CPU and GPU. It is similar to the OpenMP style, which is familiar to many users. 
  An OpenACC-compatible compiler is necessary: only nvfortran and the old PGI compilers have 
  been tested. 
* To run CROCO on GPUs, the key OPENACC must be set in the cppdefs.h file. With 
  MPI, all MPI processes are dispatched over the GPUs. Efficiency is better with 
  one or two MPI processes per GPU. 
    
.. code-block:: fortran

    #define OPENACC

General implementation
**********************

Implementation is done by inserting basic OpenACC directives : 

* Kernels or parallel directives : Basically, inserted into the outermost of nested loops
* Loop independent/seq directives : Inserted according to the loop algorithms

No quantitative configurations for GPU threads are specified.
Gang or vector clauses are not applied, leaving it to the compiler's decision.
    

Example from ``pre_step3.F``

.. code-block:: fortran

    !$acc kernels if(compute_on_device) default(present)
    !$acc end kernels
    !$acc parallel loop if(compute_on_device) default(present)

    
Data directives
***************

Remove redundant data transfer between CPU and GPU.
There is one main copy data to device, on copy-back before output.
The file copy_to_devices.h does this job.

Python script ``common2device.py`` generates the file ``copy_to_devices.h`` 
and has to be rerun when ``*.h`` files are modified.
    
3D loop tuning with preprocessing by compilation
************************************************

For GPU efficiency some 3D loops have to be reordered or variables expanded. 
This is done by an additional preprocessing step (in Python), which is added 
to the jobcomp compilation procedure. There are two kinds of transformations: 
the first transforms 2D variables internal to loops into 3D variables, and the 
second restructures loops with z dependencies. 
    
Example 1:

.. code-block:: fortran

    #   if defined OPENACC
            DOEXTEND(k,1,N,FX,FE,WORK)
    #   endif
    ... FX(i,j) will become FX_3D(i,j,k)  (FE_3D, WORK_3D )
    #   if defined OPENACC
            ENDDOEXTEND
    #   endif

Example 2:

.. code-block:: fortran

    DOLOOP2D(Istr,Iend,Jstr,Jend)
        do k=1,N
          do i=Istr,Iend
             DC(i,k)=1./Hz_half(i,j,k)
          enddo
        enddo
        ...
    ENDDOLOOP2D

Becomes in CPU version:     

.. code-block:: fortran

    !$acc kernels if(compute_on_device) default(present)
    !$acc loop private( DC, FC, CF)
        do j=Jstr,Jend
        do k=1,N
          do i=Istr,Iend
             DC(i,k)=1.D0/Hz_half(i,j,k)
          enddo
        enddo
        do i=Istr,Iend
           DC(i,0)=cdt*pn(i,j)*pm(i,j)
        enddo
        ...
        enddo
        
And becomes in GPU version :

.. code-block:: fortran

    !$acc kernels if(compute_on_device) default(present)
      DO j=Jstr,Jend
    !$acc loop private(DC1D,CF1D,FC1D) vector
        DO i=Istr,Iend
        do k=1,N
             DC1D(k)=1.D0/Hz_half(i,j,k)
        enddo
           DC1D(0)=cdt*pn(i,j)*pm(i,j)
        ENDDO
        ...
      ENDDO

  
