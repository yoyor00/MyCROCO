Tips in case of errors during compilation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^


#. *In case of strange errors during compilation (*e.g.* "catastrophic error: could 
   not find ..."), try one of these solutions*

   * check that your home space is not full ;-)
   * check your paths to compilers and libraries (especially the NetCDF library)
   * check that you have the correct permissions and that your executable files 
     (configure, make...) have execute permission
   * check that your shell script headers are correct, or add them if necessary 
     (*e.g.* for Bash: ``#!/bin/bash``)
   * try logging out of the machine, logging back in, cleaning, and restarting the compilation



#. *Errors and tips related to the NetCDF library*

   * with NetCDF 4.3.3.1: you need to add the following compilation flag for all models:  ``-mt_mpi``
    
     The error associated with a missing ``-mt_mpi`` flag is of this type: 
     " /opt/intel//impi/4.1.1.036/intel64/lib/libmpi_mt.so.4: could not read symbols: Bad value "
    
   * with NetCDF 4.1.3: do NOT add the ``-mt_mpi`` flag
   * with NetCDF4, you need to place the HDF5 library path in your environment:
    
   ::
    
     export LD_LIBRARY_PATH=YOUR_HDF5_DIR/lib:$LD_LIBRARY_PATH
    
   * with NetCDF 4, if you use the library split into two parts, C and Fortran, 
     you need to place links to the C library before links to the Fortran library and 
     put both paths in this same order in your LD_LIBRARY_PATH


  
#. *In case of 'segmentation fault' error*

   * try to allocate more memory with "unlimited -s unlimited"
   * try to launch the compilation as a job (batch) with more allocated memory



#. *relocation truncated to fit: R_X86_64_32S against symbol* during compilation in sequential mode

   * add the option mcmodel=large in the compile options (FLAGS) in jobcomp


#. *m2c* error at the beginning of compilation 

   * the path to OCEAN directory in the jobcomp file may be wrong



