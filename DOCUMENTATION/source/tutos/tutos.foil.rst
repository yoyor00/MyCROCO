
Tutorial for first steps with FOIL
==================================

FISH Online IBM with LAGRANGIAN

FISH IBM into the BENGUELA_LR realist test case
-----------------------------------------------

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
    # DEFINE FOIL

    /* if defined for the Lagrangian run */
    # DEFINE USE_CALENDAR
    # DEFINE SPHERICAL
    # DEFINE CURVGRID 

6. **Edit jobcomp** 

    - make sure the path to the source code is the one to the source code OCEAN \
    - check the compiler and compilation options

7. Compile the model : **./jobcomp**

8. Get the input file *croco.nml*, with the LAGRANGIAN and FOIL input files
   (``foil_paralag.txt``, ``foil_patch.dat``, ``foil_parafoil.txt``,
   ``foil_parameters_anchovy.txt`` and ``foil_parameters_sardine.txt``), from: 

::

    TEST_CASES/REALIST_EXAMPLES/croco_REGIONAL_foil.nml

9. Your croco.nml should have the lagrangian and foil namelists:

::

    &croco_lagrangian
        lagrangianname = "foil_paralag.txt"
    /

    &croco_foil
        foilname = "foil_parafoil.txt"
    /

10. You can check the foil_paralag.txt which should point to: 

::

     foil_patch.dat
     as a patch file with the 3 types of patch included : circle, rectangle and netcdf

11. You can check the foil_parafoil.txt which should point to: 

::

     foil_parameters_anchovy.txt
     and
     foil_parameters_sardine.txt

12. Launch the code : 

::

    ./croco croco.nml > croco.out
