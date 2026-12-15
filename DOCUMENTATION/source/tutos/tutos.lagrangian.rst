
Tutorial for first steps with lagrangian module
===============================================


Lagrangian particles into the BENGUELA_LR realist test case
-----------------------------------------------------------

1. Get the last version of CROCO

2. Create a new directory for BENGUELA_LR test case in your config directory and cd to it
 
3. Get the file jobcomp from the directory: 

::

    OCEAN

into the base directory of your config

4. Get the files cppdefs.h, param.h from the directory: 

::

    TEST_CASES/REALIST_EXAMPLES/
    cppdefs_REGIONAL.h and rename to cppdefs.h
    param_REGIONAL.h and rename to param.h

into the base directory of your config

5. **Edit cppdefs.h**: 

::

    # DEFINE MPI  /*  undef or define MPI depending on your choice */
    # DEFINE REGIONAL
    # DEFINE BENGUELA_LR
    # DEFINE LAGRANGIAN

    /* if defined for the Lagrangian run */
    # DEFINE USE_CALENDAR
    # DEFINE SPHERICAL
    # DEFINE CURVGRID 
    

6. **Edit jobcomp** 

    - make sure the path to the source code is the one to the source code OCEAN \
    - check the compiler and compilation options

7. Compile the model : **./jobcomp**

8. Get the input file *croco.nml*, with the LAGRANGIAN input files
   ``lagrangian_paralag.txt`` and ``lagrangian_patch_mixed.dat``, from: 

::

    TEST_CASES/REALIST_EXAMPLES/croco_REGIONAL.nml

9. Your croco.nml should have the lagrangian namelist: 

::

    &croco_lagrangian
        lagrangianname = "lagrangian_paralag.txt"
    /

10. You can check the lagrangian_paralag.txt which should point to: 

::

     lagrangian_patch_mixed.dat
     as a patch file with the 3 types of patch included : circle, rectangle and netcdf

11. Launch the code : 

::

    ./croco croco.nml > croco.out
