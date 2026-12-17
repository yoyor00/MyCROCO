System requirements 
===================

.. _crocosystemrequirements:

Disk space
^^^^^^^^^^

CROCO, CROCO_TOOLS and CROCO_PYTOOLS source codes require less than 500 MB of 
disk space.
Climatological datasets, provided for regional configuration, require about 18 
GB of disk space.  

Compilers and Libraries
^^^^^^^^^^^^^^^^^^^^^^^

CROCO uses Fortran routines as well as CPP keys. The I/O is in NetCDF. It 
therefore requires:

* a C compiler
* a Fortran compiler
* a NetCDF library
* MPI libraries and compilers if running in parallel
* Python 3.7 or newer (``python3``, or the ``PYTHON`` environment variable)

CROCO_TOOLS uses MATLAB and Python scripts. 

CROCO_PYTOOLS uses Python scripts and Fortran files interfaced using f2py.

Environment variables
^^^^^^^^^^^^^^^^^^^^^

A few environment variables for compilers and libraries should be declared to 
avoid issues when compiling and running CROCO. 
If you are using Intel compilers for instance, you should declare the 
following variables (in your .bashrc file):

::

    export CC=icc
    export FC=ifort
    export F90=ifort
    export F77=ifort

For NetCDF, you should also declare your NetCDF path and add it to 
the ``PATH`` and ``LD_LIBRARY_PATH`` environment variables. Here is an example:

::

    export NETCDF=$HOME/softs/netcdf
    export PATH=$NETCDF/bin:${PATH}
    export LD_LIBRARY_PATH=${LD_LIBRARY_PATH}:${NETCDF}/lib

.. note:: 
    Common errors associated with NetCDF are usually solved by checking that 
    NetCDF is correctly declared in your ``LD_LIBRARY_PATH``.

