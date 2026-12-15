.. _lagrangian:

LAGRANGIAN
==========

The CROCO LAGRANGIAN module performs online particle tracking using velocity
and diffusivity fields from the hydrodynamic model. It computes three-dimensional
particle transport by advection, with optional turbulent diffusion and
prescribed vertical behavior.

The module can represent passive drifters and pelagic particles. Applications
requiring individual bioenergetics, life-cycle processes, or active fish
movement are handled by the :ref:`FOIL module <foil>`, which relies on
LAGRANGIAN for particle transport.

This documentation describes the module architecture, transport processes,
configuration, and parameterization.


.. toctree::
   :maxdepth: 2

   model.modules.lagrangian.doc
