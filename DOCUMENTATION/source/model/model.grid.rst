
********************
Grid and Coordinates
********************

**Related CPP options:**

=============== ===============================================
CURVGRID        Activate curvilinear coordinate transformation
SPHERICAL       Activate longitude/latitude grid positioning
MASKING         Activate land masking
WET_DRY         Activate wetting-drying scheme
REDUC_SECTION   Reduce the u/v-face width used for volume fluxes
                (sub-grid channel section)
Z0B_VAR         Spatially variable bottom roughness length, read from the grid file
=============== ===============================================

*Preselected options:*
::

# define CURVGRID
# define SPHERICAL
# define MASKING
# undef WET_DRY

Vertical S-coordinate
=====================

CROCO uses a generalized, terrain-following vertical coordinate system,
based on the following transformation :cite:p:`shchepetkin_correction_2009`:

Equations for transformation to S-coordinate
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. math::
    :nowrap:

      \begin{eqnarray}
      z(x,y,\sigma,t)  & = & \zeta(x,y,t) +  \left[ \zeta(x,y,t) + h(x,y) \right]  z_0(x,y,\sigma) \\
      z_0 (x,y,\sigma) & = & \frac{ h_c \sigma + h(x,y)Cs(\sigma)}{h_c+h(x,y)}
      \end{eqnarray}


with : 

* :math:`z_0 (x,y,\sigma)`: a nonlinear vertical transformation
* :math:`\zeta (x,y,t)`: the free-surface
* :math:`h(x,y)`: the ocean bottom
* :math:`\sigma`: a fractional vertical stretching coordinate, :math:`-1 \le \sigma \le 0`

Vertical Stretching Functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The vertical grid stretching is controlled by the following parameters:

* :math:`h_c\,`: a positive critical depth controlling the stretching: where :math:`h \ll h_c` the levels are nearly uniform sigma levels, where :math:`h \gg h_c`: they follow :math:`Cs(\sigma)`
* :math:`Cs(\sigma)\,`: a nondimensional, monotonic, vertical stretching, :math:`-1 \le Cs(\sigma) \le 0`
* :math:`\theta_s\,`: the surface stretching parameter, typically :math:`0 \le \theta_s \le 10`: increasing :math:`\theta_s` increases the vertical resolution near the surface
* :math:`\theta_b\,`: the bottom stretching parameter, typically :math:`0 \le \theta_b \le 4`: increasing :math:`\theta_b` increases the vertical resolution near the bottom; with :math:`\theta_b = 0` there is no bottom refinement



With :math:`N` the number of vertical levels and :math:`k` the level index. CROCO uses two
vertically-staggered sets of levels: W-points (cell interfaces, :math:`k=0,\dots,N`) and
RHO-points (cell centers, :math:`k=1,\dots,N`), with :math:`\sigma_k` defined as:

.. math::
    :nowrap:

      \begin{eqnarray}
      \sigma_k^{w}   & = & \frac{k-N}{N}  \\
      \sigma_k^{\rho} & = & \frac{k-N-0.5}{N}
      \end{eqnarray}

The stretching function :math:`Cs(\sigma)` is then computed in two stages: a surface refinement
controlled by :math:`\theta_s`, followed by a bottom refinement controlled by :math:`\theta_b`,
applied to either :math:`\sigma_k^{w}` or :math:`\sigma_k^{\rho}` depending on the point considered:

.. math::
    :nowrap:

      \begin{eqnarray}
      csf(\sigma_k) & = & \frac{1- cosh(\theta_s \, \sigma_k)}{cosh(\theta_s)-1} \quad \textrm{if} \ \theta_s > 0 , \quad csf(\sigma_k)=-\sigma_k^2 \quad \textrm{otherwise}\\
      Cs(\sigma_k) & = & \frac{e^{\theta_b \, \mathrm{csf}(\sigma_k)}-1}{1-e^{-\theta_b}} \quad \textrm{if} \ \theta_b > 0 , \quad Cs(\sigma_k)=\mathrm{csf}(\sigma_k) \quad \textrm{otherwise}
      \end{eqnarray}


Below are some examples of different vertical choices (Courtesy of `ROMS-RUTGERS <https://myroms.org/>`_  team) :


================================================== ==================================================
         |ex1|                                         |ex2|
        :math:`\theta_S=7.0, \theta_B=1.0`           :math:`\theta_S=7.0, \theta_B=3.0`
================================================== ==================================================


.. |ex1| image:: figures/grid/vcoord_ex4.png
                :scale: 60 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. |ex1-svg| image:: figures/grid/vcoord_ex4_opt.png
   :scale: 60 %

Review image: |ex1-svg|

.. |ex2| image:: figures/grid/vcoord_ex6.png
                :scale: 60 %

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. |ex2-svg| image:: figures/grid/vcoord_ex6_opt.png
   :scale: 60 %

Review image: |ex2-svg|


.. warning::

  The vertical grid is also defined when building the initial, climatology and boundary files. The vertical grid 
  parameters (:math:`\theta_s\,`, :math:`\theta_b\,`, :math:`h_c\,`, :math:`N`) must be identical in ``croco.nml`` and 
  in the preprocessing tools (Matlab ``crocotools_param.m`` or Python configuration file, 
  see https://croco-ocean.gitlabpages.inria.fr/croco_pytools/). 
  A mismatch is a common source of errors.


Grid staggering
===============

The discretization is based on a *staggered grid* where not all variables 
are stored at the same grid points.

The free-surface (zeta), density (rho), and active/passive tracers (t) are 
located at the center of the cell whereas the horizontal velocity (u and v) 
are located at the edges of the cell. 

.. code-block:: 

       ----  v(i,j+1)  ----
      |                    |
      |                    |
    u(i,j)   rho(i,j)   u(i+1,j)
      |                    |
      |                    |
       ----   v(i,j)   ----

More information about this and the array indices when using MPI parallelisation
is given in :ref:`staggered grids<parallel_staggered_grid>`.

.. _reduc_section:

Sub-grid channel section (``REDUC_SECTION``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A river or strait channel is often narrower than the grid resolution, so a
u- or v-face spanning its full width overestimates the cross-sectional area
available to the flow (and therefore its influence on the surrounding
circulation, see :ref:`Rivers<rivers>` for point-source river forcing). The
**REDUC_SECTION** CPP key reduces, at selected faces, the width used to
compute volume fluxes, without changing the grid resolution itself.

It reads two extra 2D fields from the grid file (``croco_grd.nc``):
``reduc_u`` (on the u-grid) and ``reduc_v`` (on the v-grid), and applies them
as multiplicative coefficients on the corresponding face width (``on_u``,
``om_v``, see ``setup_grid1.F``). A coefficient of ``1`` means no reduction
(full face width); a coefficient between ``0`` and ``1`` reduces the section
proportionally. Values are clipped to a maximum of ``1``; keep them
non-negative.

.. figure:: figures/river_reducsection.png
  :scale: 60 %

  Example of section reduction at u-faces along a river channel: full faces
  (``reduc_u`` not set, i.e. ``=1``), faces reduced by half (``reduc_u=0.5``)
  and faces reduced to a quarter (``reduc_u=0.25``).

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/river_reducsection.svg
   :scale: 60 %

.. note::

    There is no preprocessing tool to generate ``reduc_u``/``reduc_v``: they
    must be added to the grid file by hand, with the following definitions:

    .. code-block:: text

       double reduc_u(eta_rho, xi_u) ;
         reduc_u:long_name = "reduction coefficient along x-axis" ;
       double reduc_v(eta_v, xi_rho) ;
         reduc_v:long_name = "reduction coefficient along y-axis" ;

.. _z0b_var:

Spatially variable bottom roughness (``Z0B_VAR``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The bottom roughness length :math:`z_{0,b}` used in the log-layer quadratic
bottom friction (see :ref:`Bottom friction<bottom_friction>`)
is by default a single uniform value, ``Zobt``, set in ``&croco_bottom_drag``.
The **Z0B_VAR** CPP key makes it spatially variable instead, by reading an
extra 2D field from the grid file (``croco_grd.nc``): ``z0b`` (on the
rho-grid, in meters), which overrides ``Zobt`` everywhere. This allows the
roughness length to vary with, *e.g.*, the bottom sediment type.

.. code-block:: text

   double z0b(eta_rho, xi_rho) ;
     z0b:long_name = "roughness length" ;

.. note::

    There is no preprocessing tool to generate ``z0b``: it must be added to
    the grid file by hand. Values are floored to a minimum of :math:`10^{-7}`
    m (``get_grid.F``), so with **Z0B_VAR** the log-layer quadratic friction
    is always active, regardless of ``Zobt``.


Wetting-Drying
==============

CROCO can represent the flooding and dewatering of shallow grid cells (mud flats, beaches,
tidal flats) using a cell-face flux-blocking scheme derived from John Warner's code (Rutgers
ROMS) :cite:p:`warner_wetting_2013`. See :ref:`Wetting and Drying<wetting-drying>` for the full
description, the ``D_wetdry`` namelist parameter, and the Thacker test case used to validate it.

