
*************
Other modules
*************

On top of its core hydrodynamic engine, CROCO comes with a set of additional
modules covering bottom boundary layer processes, sediment transport, flow
obstructions and biogeochemistry:

* :ref:`Bottom Boundary Layer <bbl>`: parametrizes the wave/current bottom
  boundary layer and the related bed roughness.
* **Sediment transport**: CROCO offers two sediment models, the
  :ref:`USGS Sediment model <CROCO_SEDIMENT_USGS>` derived from the UCLA/USGS ROMS
  community, and :ref:`MUSTANG Sediment model <CROCO_MUSTANG>` derived from the Ifremer
  SIAM/MARS community.
* :ref:`SUBSTANCE <substance_nml>`: a generic module used to define the
  substances (passive tracers, sediment classes for MUSTANG model, dissolved,
  particulate or benthic species).
* :ref:`Flow obstructions <CROCO_OBST>`: accounts for the effect on
  hydrodynamics of natural or anthropogenic obstructions such as seagrass
  meadows, shellfish farming or vegetation.
* :ref:`Biogeochemistry <CROCO_BIOGEO>`: a series of BGC models of
  increasing complexity, from simple NPZD-type models to the 24-component
  PISCES model.
* :ref:`LAGRANGIAN <lagrangian>`: online particle tracking using velocity
  and diffusivity fields from the hydrodynamic model.
* :ref:`FOIL <foil>`: a mechanistic, individual-based model
  designed to investigate fish population dynamics under environmental
  constraints

.. toctree::
   :maxdepth: 2

   model.modules.bbl
   model.modules.sediment_usgs
   model.modules.substance
   model.modules.sediment_mustang
   model.modules.obst
   model.modules.biogeo
   model.modules.lagrangian
   model.modules.foil
   