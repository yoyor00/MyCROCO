CROCO — Coastal and Regional Ocean COmmunity model
===================================================

# CROCO - DEVELOPMENT BRANCH (not stable)
-----------------------------------------

CROCO is an oceanic modeling system built upon ROMS_AGRIF and maintained 
by Inria, Ifremer, SHOM, CNRS, IRD, Université de Toulouse and UBO, 
French institutes working on environmental sciences and applied mathematics. 
An important objective for CROCO is to resolve very fine scales 
(especially in the coastal area), and their interactions with larger scales. 
It includes new capabilities such as a non-hydrostatic solver, 
ocean-wave-atmosphere coupling, evolving sediment dynamics and marine 
biogeochemistry, new high-order numerical schemes for 
advection and mixing, and a dedicated I/O server (XIOS). 

More informations on the croco website at 
https://www.croco-ocean.org

We provide separate DOIs (Digital Object Identifier) for the static versions 
of the code at https://zenodo.org/doi/10.5281/zenodo.7415055

CROCO documentation is available at 
https://croco-ocean.gitlabpages.inria.fr/croco_doc

You can also subscribe at CROCO forum at 
https://forum.croco-ocean.org

## ⚠️ Transition notice

This release brings major changes to CROCO, along with corresponding
updates to the Python ([croco_pytools](https://gitlab.inria.fr/croco-ocean/croco_pytools))
and Matlab ([croco_tools](https://gitlab.inria.fr/croco-ocean/croco_tools))
tools. CROCO has begun a transition plan to modernize its Fortran source
code, moving toward F90 modules. This release is the first step,
introducing the first structural changes, and more will follow in
upcoming releases.

# License
---------

CROCO is free software distributed under the **CeCILL-2.1** license
(CEA-CNRS-INRIA — French copyleft license, equivalent to the GNU GPL).
See [LICENSE.txt](LICENSE.txt) for details and 
third-party component licenses.

# Copyright
-----------

Copyright © 2005–2026 CROCO Development Team
(Inria, Ifremer, SHOM, CNRS, IRD, Université de Toulouse, UBO)

