.. _foil:

FOIL
====

FOIL is a Fortran-based individual-based model integrated into the CROCO
ocean modelling system within a Lagrangian framework.

FOIL relies on the CROCO :ref:`LAGRANGIAN module <lagrangian>` to simulate the
transport of early life stages and other passive marine organisms. It can also
simulate complete life cycles and population dynamics over multiple
generations.
Individual growth, reproduction, and bioenergetics are represented using
a Dynamic Energy Budget (DEB) model, while a dedicated movement component
represents the active displacement of non-passive fish stages.

FOIL is currently developed and parameterized for European anchovy and
sardine populations in the Bay of Biscay. Adapting it to other species or
regions will therefore require users to review and, where necessary, revise
the biological equations and parameter values.

This documentation describes the model architecture, implemented processes,
configuration, and parameterization.


.. toctree::
   :maxdepth: 2

   model.modules.foil.doc
