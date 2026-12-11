Getting other codes (coupling)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* **OASIS coupler**

To use CROCO in coupled mode (coupling with atmosphere and/or waves), 
**OASIS3-MCT version 3 or later** is required. 

.. note::      
     Older versions of OASIS do not include all the necessary functions, such as 
     grid generation in parallel mode.  If you want to use an older version, 
     you need to create your grids.nc, masks.nc, and areas.nc files first, 
     and comment the call to ``cpl_prism_grids`` in ``cpl_prism_define.F``

To download OASIS3-MCT, you need to register on OASIS website:
https://oasis.cerfacs.fr/en/home/

Then, you can download the code from the website or use the git repository:
::

    https://gitlab.com/cerfacs/oasis3-mct

We advise using the latest stable release, i.e. the tag OASIS3-MCT_5.2 
of the branch OASIS3-MCT_5.0
::

    git clone --branch OASIS3-MCT_5.0 https://gitlab.com/cerfacs/oasis3-mct.git
    cd oasis3-mct
    git checkout OASIS3-MCT_5.2

* **WW3**

WAVEWATCH III is now hosted on GitHub in a public repository:
https://github.com/NOAA-EMC/WW3

.. warning:: 
     Currently the coupling tools provided in CROCO are designed to work with 
     the WW3 6.07.1 release plus some additional changes in a few coupled 
     routines in WW3 which are provided in the 
     ``croco/SCRIPTS/SCRIPTS_COUPLING/WW3_IN/modified_ftn`` directory. See 
     ``readme_ww3_version`` in ``WW3_IN``. More recent versions of WW3 contain 
     these modifications, but as these more recent versions are currently not 
     tagged as "releases", we prefer to stick to the latest official release 
     and just add these few modified routines.  

You can clone the WW3 6.07.1 version with:
::

     git clone --branch 6.07.1 --single-branch https://github.com/NOAA-EMC/WW3.git

And copy the modified routines:
::

     cp ~/croco/croco/SCRIPTS/SCRIPTS_COUPLING/WW3_IN/modified_ftn/*.ftn  ~/ww3/model/ftn/.


* **WRF**

Currently the distributed version of WRF does not include coupling with waves, 
and some other functionalities we have recently implemented. We therefore 
suggest to use the fork including modifications for coupling with WW3 and CROCO 
through the OASIS coupler, but note that this is a development version...
https://github.com/wrf-croco/WRF/tree/WRF-CROCO

You can clone it with git : 
::

     git clone https://github.com/wrf-croco/WRF.git

A tag is available for using the up-to-date wrf-croco version. 

.. note:: 
     If using older versions of the wrf-croco fork, you may encounter issues 
     regarding a namelist variable named max_cpldom, which is present in the 
     up-to-date version, but did not exist in previous versions (with older 
     versions, you should remove this variable from your 
     namelist.input.base.complete file). We encourage using the tagged 
     up-to-date version.  

Other versions of WRF are available here:
http://www2.mmm.ucar.edu/wrf/users/download/get_source.html
https://github.com/wrf-model/WRF

* **WPS**

The WRF pre-processing system is also needed to prepare WRF configurations. 
It is available in the following GitHub repository: 
https://github.com/wrf-model/WPS

You can clone it with git: 
::

     git clone https://github.com/wrf-model/WPS.git

You need to use the same WPS version as the version of WRF you use. Currently the 
WRF version in the WRF-CROCO fork is WRF 4.2.1. You should therefore use WPS 
version 4.2. To do so, with git you can move to the appropriate tag:

::

     cd WPS
     git checkout tags/v4.2

