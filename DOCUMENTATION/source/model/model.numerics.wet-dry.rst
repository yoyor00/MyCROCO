.. _wetting-drying:

Wetting and Drying
==================

The processes of wetting and drying have important physical and biological impacts on shallow 
water systems. Flooding and dewatering effects on coastal mud flats and beaches occur on various 
time scales ranging from storm surge, periodic rise and fall of the tide, to infragravity wave 
motions. To correctly simulate these physical processes with a numerical model requires the 
capability of the computational cells to become flooded and dewatered. :cite:t:`warner_wetting_2013` 
proposed a method for wetting and drying based on an approach consistent with a cell-face 
blocking algorithm. The method allows water to always flow into any cell, but prevents outflow 
from a cell when the total depth in that cell is less than a user defined critical value. See 
:cite:t:`warner_wetting_2013` for details.

The Wetting-Drying scheme is derived from John Warner’s code (Rutgers ROMS) and adapted to the
time stepping scheme of CROCO. The main idea is to cancel the outgoing momentum flux (not the
incoming) from a grid cell if its total depth is below a threshold value: the critical depth,
set uniformly over the domain via the ``D_wetdry`` parameter (default 0.2 m) in the
:ref:`namelist file<namelist-wetdry>`. This
scheme is tested in the :ref:`Thacker test case<testcase_thacker>`, producing oscillations in a
rotating bowl for which an analytical solution is known.

A separate wet/dry mask is maintained at RHO-, PSI-, U- and V-points: the RHO-point mask is
computed first from the critical depth test, and the PSI-, U- and V-point masks are then derived
from the product of the neighboring RHO-point masks. These masks are time-averaged over the
barotropic (fast) sub-steps rather than switched instantaneously, which avoids spurious
flip-flopping of the mask within a single baroclinic step.

When wave-current interaction is active (``MRL_WCI``), the companion CPP key ``WAVE_DRY`` and
namelist parameter ``D_wavedry`` suppress wave forcing in cells shallower than ``D_wavedry``
(which must exceed ``D_wetdry``), preventing spurious wave forcing in drying cells.
