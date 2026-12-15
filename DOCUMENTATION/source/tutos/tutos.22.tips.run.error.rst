TIPS for errors at runtime 
^^^^^^^^^^^^^^^^^^^^^^^^^^


Tips in case of BLOW-UP or ERROR
++++++++++++++++++++++++++++++++


* Check your time steps.
* If necessary, increase NDTFAST and/or decrease the baroclinic time step.
* Check the location of your boundaries (in particular if your blow-up point 
  is located close to them): it should not be placed on too strong a 
  topographic gradient or a particular coastline shape (it is usually better 
  to have a boundary normally crossing the coastline).
* Check the thickness and value of the sponge

Other possible errors
+++++++++++++++++++++


* If, at runtime, you get an error while reading the bathymetry variable *H* (code -57)

  ::
      you may be asking for too many CPUs in MPI compared to the size of your grid

* **XIOS**

  .. warning::

     The output time step in XIOS must be a multiple of the 3D time step in CROCO.
