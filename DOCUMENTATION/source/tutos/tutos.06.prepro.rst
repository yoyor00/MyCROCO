Preprocessing
=============

The preprocessing phase contains all file and configuration preparation before 
running the model. Depending on the processes you want to take into account, 
you will need different preprocessing steps. For example, to run an 
interannual regional simulation you will first need to define:

* the grid you will work on
* the initial and boundary conditions you will use
* any atmospheric, tidal or river forcing you will add
* ... 

Two possibilities are available to generate the required files:

* croco_tools: historical tools based on MATLAB scripts
* croco_pytools: tools based on Python scripts

MATLAB Tools: croco_tools
~~~~~~~~~~~~~~~~~~~~~~~~~

CROCO preprocessing tools have been developed under MATLAB by 
IRD researchers (formerly Roms_tools). 

These tools were designed to easily build regional configurations using 
climatological data. To use interannual data, some facilities 
are available (NCEP, CFSR, QuikSCAT data for atmospheric forcing, 
SODA and ECCO for lateral boundaries). However, to use other data, 
you will need to adapt the scripts. All utilities/toolboxes required by 
MATLAB croco_tools programs are provided within the UTILITIES directory, 
or can be downloaded here: http://www.croco-ocean.org/download/utilities/

The documentation for this toolbox is available at: 
https://croco-ocean.gitlabpages.inria.fr/croco_tools/ 


Python Tools: croco_pytools
~~~~~~~~~~~~~~~~~~~~~~~~~~~

These Python tools bring together methods used by several
members of the CROCO community but do not constitute a definitive toolbox.
A new, more complete toolbox is under development by the CROCO team.

For preprocessing, the **croco_pytools** toolbox consists of the **prepro** directory: 
a set of Python routines, interfaced with Fortran to process 
the grid and forcing files (initialization, open-boundary conditions, tidal 
forcing, river forcing).

The documentation for this toolbox is available at: 
https://croco-ocean.gitlabpages.inria.fr/croco_pytools/ 

