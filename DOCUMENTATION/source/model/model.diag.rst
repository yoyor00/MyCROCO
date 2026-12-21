I/O and Online Diagnostics
==========================

General output options
----------------------

================== =======================================================================
AVERAGES           Process and output time-averaged data
PARALLEL_FILES     Output one file per CPU
NC4PAR             Use NetCDF4 parallel capabilities
XIOS               Use XIOS IO server (only version >= 2 is supported)
================== =======================================================================

XIOS is an external library for output (developed at IPSL) providing flexibility and
improved I/O performance for HPC : see http://forge.ipsl.jussieu.fr/ioserver

*Preselected options:*
::

# define AVERAGES
# undef PARALLEL_FILES
# undef NC4PAR
# undef XIOS


By default, with MPI activated input and output files are treated in a
pseudo-sequential way, and one NetCDF file corresponds to the whole domain.
This has drawbacks when using a large number of computational cores, since each
core is writing its part of the domain sequentially, the time dedicated to outputs
increase with the number of cores. Three alternatives are implemented within CROCO.

**Split files (#define PARALLEL_FILES)**

In this case, each core is writing its part only of the domain in separated files
(one per MPI domain). This writing is performed concurrently. Another advantage is
to avoid the creation of huge output files. The domain related output files can be
recombined using ncjoin utility (in fortran) compiled at the same time as CROCO.
Note that in this case, input files have to be split as well, using partit utility.

**Parallel NetCDF(#define NC4PAR)**

This option requires NetCDF4 version, installed with parallel capabilities. All cores
write concurrently to the same file.

**IO server (#define XIOS)**

XIOS is an external IO server interfaced with CROCO. Information about use and
installation can be found there https://forge.ipsl.jussieu.fr/ioserver. In this case,
output variables are defined in .xml files. See also the Diagnostics chapter.


Advanced diagnostics options
----------------------------

.. tabularcolumns:: |l|L|

======================= =======================================================================
DIAGNOSTICS_TS          Store and output budget terms of the tracer equations
DIAGNOSTICS_TS_ADV      Choose advection rather than transport formulation for tracer budgets
DIAGNOSTICS_TS_MLD      Integrate tracer budgets over the mixing or mixed layer depth (from density, temperature, turbulence, or hbl criteria)
DIAGNOSTICS_TSVAR       Store and output budget terms of the tracer variance equations (instead of tracer)
DIAGNOSTICS_UV          Store and output budget terms of the momentum equations.
DIAGNOSTICS_BARO        Isolate contribution from barotropic/baroclinic coupling (included in the
                        vertical mixing term otherwise) for momentum, barotropic vorticity and kinetic energy budgets
DIAGNOSTICS_VRT         Store and output budget terms of the barotropic vorticity equation
DIAGNOSTICS_KE          Store and output budget terms of the kinetic energy equation (vertically integrated)
DIAGNOSTICS_EDDY        Store and output time-averaged quadratic quantities u^2, v^2, u*v, u*w, v*w, u*b,
                        v*b, w*b, u*sustr, v*svstr, u*bustr, v*bvstr, zeta^2
DIAGNOSTICS_PV          Store and output non conservative term in the momentum equations and diabatic term
                        in the tracer equations. If DIAGNOSTICS_DISS is also defined, terms are multiplied by momentum and
                        thermal/saline expansion coefficients to be used to estimate kinetic and potential energy dissipation.

======================= =======================================================================

*Preselected options:*
::

# undef DIAGNOSTICS_TS
# undef DIAGNOSTICS_TS_ADV
# undef DIAGNOSTICS_TS_MLD
# undef DIAGNOSTICS_TSVAR
# undef DIAGNOSTICS_UV
# undef DIAGNOSTICS_BARO
# undef DIAGNOSTICS_VRT
# undef DIAGNOSTICS_KE
# undef DIAGNOSTICS_PV
# undef DIAGNOSTICS_DISS
# undef DIAGNOSTICS_EDDY


Tracer budget terms
^^^^^^^^^^^^^^^^^^^

**DIAGNOSTICS_TS** computes the tracer budgets in 3D.


The tracer budget terms (:math:`\Delta C_{j}^{n+\frac{1}{2}}`) correspond to the volume integrated tracer changes  between consecutive time-steps :math:`n` and :math:`n+1` (*see step3d\_t.F*), such that:

.. math::

    \frac{H_z^{n+1}}{mn} C^{n+1} = \frac{H_z^{n}}{mn} C^n + \Delta t \sum_j \, \Delta C_{j}^{n+\frac{1}{2}}

where :math:`C` is the tracer (temperature, salinity, or a passive tracer), :math:`\Delta t` is the baroclinic time-step of the model, :math:`H_z` the vertical grid spacing, :math:`m(\xi,\eta)` and :math:`n(\xi,\eta)` are the scale factors, and :math:`\Delta C_{j}^{n+\frac{1}{2}}`  are the terms for each contribution to the tracer equation (corresponding to index :math:`j`).

The terms are volume-integrated (with units of tracer unit :math:`\times` cell volume / time) in order to exactly close the balance between any two time steps (:math:`p,q`) using the time-averaged diagnostics.

.. math::

    \frac{H_z^{p}}{mn} C^{p} -  \frac{H_z^{q}}{mn} C^q =  (q-p) \Delta t \sum_j \underbrace{\sum_p^{q-1}  \frac{1}{q-p} \Delta C_{j}^{p+\frac{1}{2}}}_{\overline{\Delta C_{j}}}

These terms include the different contributions to the tracer budget (advection, horizontal and vertical mixing, forcing/restoring, etc.) as computed in the code, and are output in the following variables:

* ``C_rate`` = rate of change of tracer (``step3d_t.F``)
* ``C_xadv`` = advection along xi-axis (``step3d_t.F``)
* ``C_yadv`` = advection along eta-axis (``step3d_t.F``)
* ``C_vadv`` = vertical advection (``step3d_t.F``)
* ``C_hmix`` = horizontal mixing (implicit + explicit) (``step3d_t.F``, ``t3dmix_ISO.F``, ``t3dmix_S.F``, ``t3dmix_spg.F``)
* ``C_vmix`` = vertical mixing (``step3d_t.F``)
* ``C_forc`` = forcing, nudging, restoring, boundary conditions, etc. (``step3d_t.F``)

The implicit numerical diffusion introduced by the advection scheme is diagnosed by comparing the upwind flux with the equivalent centered flux: C4 for UP3, and C6 for UP5/WENO5. The difference — which represents the dissipative part of the upwind scheme — is removed from the advection tendency and attributed to the horizontal mixing term ``C_hmix``.

All variables are 3D, defined on the horizontal rho-grid and on the vertical rho-grid (N levels).

.. note::

    **Units:** all 3D budget terms are volume-integrated, with units of
    :math:`[\text{tracer}] \times \text{m}^3 \, \text{s}^{-1}`.
    To recover the old per-cell tendency (in :math:`[\text{tracer}] \, \text{s}^{-1}`),
    divide by the cell volume :math:`dx \cdot dy \cdot H_z`.

This pointwise tracer budget is closed (up to model precision):

.. math::
  C_\mathrm{rate}  =  C_\mathrm{xadv} + C_\mathrm{yadv} + C_\mathrm{vadv} +
  C_\mathrm{hmix} + C_\mathrm{vmix} + C_\mathrm{forc}

Mixing or mixed layer integrated Tracer budget terms
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**DIAGNOSTICS_TS_MLD** computes the tracer budgets in 2D integrated over the mixing or mixed layer depth (MLD) depending on the chosen criterion ``mld_crit_type`` in **croco.nml** :

* over the density mixed layer depth, defined as the homogeneous surface layer in density (default)
* over the temperature mixed layer depth, defined as the homogeneous surface layer in temperature
* over the turbulent mixing layer depth, defined as the layer of strong vertical turbulence using a threshold on the temperature vertical diffusion coefficient (:math:`K_{t}`, i.e. AKt in the code)
* over the mixing layer, hbl, defined by the mixing scheme

The MLD integrated budget is computed by vertically summing the 3d terms over the MLD (based on the selected definition).

.. math::

    \Delta C_{ML,j}^{n+\frac{1}{2}} = \sum^N_{k^{n+1}_{ML}} \Delta C_{j}^{n+\frac{1}{2}}

where :math:`k^{n+1}_{ML}` is the index of the level just above the ML depth. The terms are volume-integrated (with units of tracer unit :math:`\times` cell volume / time).

Compared to the 3D budget, there is an additional entrainment term due to the
change in mixed-layer depth over time, such that:

.. math::

      \begin{aligned}
      &\frac{\sum^N_{k^{n+1}_{ML}} H^{n+1} C^{n+1} - \sum^N_{k^{n}_{ML}} H^{n} C^n}{\Delta t} \, dx \, dy \\
      &= \sum^N_{k^{n+1}_{ML}} \frac{ H^{n+1} C^{n+1} -  H^{n} C^n}{\Delta t} \, dx \, dy
      + \frac{\sum^{k^{n+1}_{ML}}_{k^{n}_{ML}} H^{n} C^n}{\Delta t} \, dx \, dy \\
      &=  \sum_j \Delta C_{ML,j}^{n+\frac{1}{2}} + \underbrace{\frac{\sum^{k^{n+1}_{ML}}_{k^{n}_{ML}} H^{n} C^n}{\Delta t} \, dx \, dy}_{\Delta C_{ML,entr}^{n+\frac{1}{2}}} \\
      \end{aligned}



This pointwise tracer budget is closed (up to model precision):

.. math::
  C_\mathrm{rate}  =  C_\mathrm{xadv} + C_\mathrm{yadv} + C_\mathrm{vadv} +
  C_\mathrm{hmix} + C_\mathrm{vmix} + C_\mathrm{forc} + C_\mathrm{entr}


Tracer budgets will be stored in **croco_dia.nc** (instantaneous) and/or **croco_dia_avg.nc** (average) output files.

Mixed layer calculation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The mixed layer depth is generally defined as the slice of the surface ocean where
temperature, salinity and density are homogeneous.
In reality, the mixed layer is not perfectly homogeneous, and a threshold value
is applied to determine when temperature/density is no longer considered
homogeneous.
In addition, in regions of heavy rainfall (e.g. in some tropical regions),
the density-homogeneous layer and the thermal-homogeneous layer may be different, and a salt barrier layer (BL) can form.

- **The density MLD** is thus evaluated in CROCO as the depth of homogeneous density,
  i.e. where the density is equal to a reference density (at a reference depth, set to 10 m by default) plus
  a threshold defined as 0.03 kg/m³ by default (according to :cite:`deboyer_mixedlayer_2004`), but that can be modified by the user in **croco.nml**.
  Starting from the reference depth ``mld_depth_ref_dens``, the mixed layer level corresponds to the last
  level that satisfies the following condition:

  .. math::
  
     D(x,y,k,t) \le D(x,y,k_{\text{ref}},t) + D_{\text{threshold}}
  
  where :math:`D(x,y,k,t)` is the density, :math:`k_{\text{ref}}` is the
  vertical level corresponding to ``mld_depth_ref_dens``, and :math:`D_{\text{threshold}}`
  is 0.03 kg/m\ :sup:`3` by default (this value can be modified by the user
  in **croco.nml**).

- **The temperature MLD** is evaluated in CROCO as the isothermal layer, i.e., the depth of homogeneous temperature.
  Starting from the reference depth ``mld_depth_ref_temp``, the isothermal layer is computed as the last level that satisfies the following condition:

  .. math::

   T(x,y,k,t) \ge T(x,y,k_{\text{ref}},t) - T_{\text{threshold}}

  where :math:`T(x,y,k,t)` is the temperature, :math:`k_{\text{ref}}` is the
  vertical level corresponding to ``mld_depth_ref_temp``, and :math:`T_{\text{threshold}}`
  is 0.2 °C by default (this value can be modified by the user
  in **croco.nml**).


From density MLD (``dens_mld_depth``) and temperature MLD (``temp_mld_depth``), the barrier layer thickness (BLT) can be computed:

.. math::

   BLT = temp\_mld\_depth - dens\_mld\_depth


.. figure:: figures/schema_MLD_BLT.png
   :align: center

   Fig: schematic view of the calculation of the MLD based on the
   density and temperature criteria, and the calculation of the BLT (when existing, right panel).

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/schema_MLD_BLT_opt.png
   :align: center


Mixing layer calculation
~~~~~~~~~~~~~~~~~~~~~~~~~

The turbulent mixing layer can be evaluated in CROCO using two different methods: from *hbl*, or from a :math:`K_{t}` turbulence threshold. 

- **The** *hbl* **boundary layer** is computed by the vertical mixing scheme. If the mixing scheme is KPP, then *hbl* corresponds to the integral layer where production of turbulence by shear balances dissipation by the stratification and is computed using a Richardson criterion. If the mixing scheme is GLS, *hbl* is computed using a density criterion for now, which is a 0.01 kg/m³ difference compared to the 3rd level under the surface (note: this will be changed in the future). If ANA_VMIX or no mixing scheme are used, the diagnostics are integrated from surface (level N) down to level N-5 (arbitrary).

- **The** :math:`K_{t}` **turbulence mixing layer** is the slice of the surface ocean where the temperature vertical diffusion coefficient (:math:`K_{t}`, provided by the vertical mixing scheme) is above a background threshold. Starting from the reference depth ``mld_depth_ref_turb``, the mixing layer is computed as the last level that satisfies the following condition:

  .. math::

     K_{t}(x,y,k,t) > K_{t,\text{threshold}}

  where :math:`K_{t,\text{threshold}}`
  is :math:`2\times 10^{-5}` m\ :sup:`2`/s by default (this value can be modified by the user
  in **croco.nml**).


MLD thresholds
~~~~~~~~~~~~~~

The thresholds are defined and can be modified in the **croco.nml** file (or **croco_inter.nml**):

::

   &croco_diag_mld
     ! mld criterion used for budget integration 
     ! ("density", "temperature", "turbulence", or "hbl")
     mld_crit_type = "density"
     ! Density criterion for mixed-layer depth [kg/m3].
     mld_crit_dens = 3.d-2
     ! Temperature criterion for mixed-layer depth [Celsius].
     mld_crit_temp = 2.d-1
     ! Turbulence (AKt) criterion for mixed-layer depth [m2/s].
     mld_crit_turb = 2.d-5
     ! Reference depth for density mixed layer criteria [m]
     mld_depth_ref_dens = 10
     ! Reference depth for temperature mixed layer criteria [m]
     mld_depth_ref_temp = 10
     ! Reference depth for turbulence mixing layer criteria [m]
     mld_depth_ref_turb = 0.5
   /

.. note::

    These values depend on the study area and default values are generally valid for deep waters.
    The threshold values and the reference depths are user-modifiable parameters.
    The figure below shows the large variability in MLD depending on the chosen criterion.

.. figure:: figures/mld_from_various_criteria.png
   :align: center

   Fig: Example of mixing and mixed layer depth from various criteria (hbl from mixing scheme KPP, temperature vertical diffusion coefficient AKt, and density) on a Pacific configuration. The right panels display the vertical profiles of temperature, salinity and AKt, at the position of the red cross on maps. The different mixing and mixed layer depth are indicated by dotted lines, showing the variability of those depth depending on the chosen criterion.

..
   IMAGE-REVIEW-NEW: temporary pair, remove old image + this marker at final cleanup

.. image:: figures/mld_from_various_criteria_opt.png
   :align: center


Budget terms outputs
~~~~~~~~~~~~~~~~~~~~

The temperature and salinity budget terms over the homogeneous-density MLD are computed, and stored in the following variables:

- ``temp_aver_mld / salt_aver_mld``: temperature/salinity averaged over the MLD
- ``temp_rate_mld / salt_rate_mld``: temperature/salinity MLD rate of change term
- ``temp_entr_mld / salt_entr_mld``: temperature/salinity MLD entrainment term
- ``temp_xadv_mld / salt_xadv_mld``: temperature/salinity MLD x-component horizontal advection term
- ``temp_yadv_mld / salt_yadv_mld``: temperature/salinity MLD y-component horizontal advection term
- ``temp_vadv_mld / salt_vadv_mld``: temperature/salinity MLD vertical advection term
- ``temp_hmix_mld / salt_hmix_mld``: temperature/salinity MLD horizontal mixing term
- ``temp_vmix_mld / salt_vmix_mld``: temperature/salinity MLD vertical mixing term
- ``temp_forc_mld / salt_forc_mld``: temperature/salinity MLD forcing term

.. note::

    **Units:** all 2D MLD budget terms are volume-integrated over the mixed layer, with units of
    :math:`[\text{tracer}] \times \text{m}^3 \, \text{s}^{-1}`.
    To recover the old depth-averaged tendency (in :math:`[\text{tracer}] \, \text{s}^{-1}`),
    divide by the cell surface area and the MLD thickness: :math:`dx \cdot dy \cdot h_{ML}`.

    For reference, ``temp_aver_mld`` / ``salt_aver_mld`` are still depth-averaged.

The mixing and mixed layer depths from turbulence, density and temperature criteria are computed, and can be stored in the following variables.

- ``turb_mld_depth``: MLD from turbulence criterion using AKt threshold
- ``dens_mld_depth``: MLD from density criterion
- ``temp_mld_depth``: MLD from temperature criterion
 
A specific indication is added in the netCDF attributes of the MLD used for the integration of budget terms (indicated in ``mld_crit_type``). 

.. note::
    If ``crit_mld_type="hbl"`` the *hbl* variable used for diagnostic integration is not stored in the diagnostic outputs, as it is already saved in history outputs.

The user can choose which variables to include in the output files by flagging the tracers with T (True) or F (False).

Temperature and salinity are examples of tracers.

::

  &croco_diag3D_history_fields
   ! out_his_dia3D_tracer(1:NT)
    out_his_dia3D_tracer(1:2) = 2*.true.
    out_his_dia3D_tracer(3:50) = 2*.false.
  /

  &croco_diag2D_history_fields
    out_his_dia2D_tracer(1:2) = 2*.true.
    out_his_dia2D_tracer(3:50) = 2*.false.
    out_his_dia2D_mld_turb = .true. ! MLD from turbulence (AKt) criterion
    out_his_dia2D_mld_dens = .true. ! MLD from density criterion
    out_his_dia2D_mld_temp = .true. ! MLD from temperature criterion
  /

  &croco_diag3D_average_fields
    out_avg_dia3D_tracer(1:2) = 2*.true.
    out_avg_dia3D_tracer(3:50) = 2*.false.
  /

  &croco_diag2D_average_fields
    out_avg_dia2D_tracer(1:2) = 2*.true.
    out_avg_dia2D_tracer(3:50) = 2*.false.
  /



Momentum budget terms
^^^^^^^^^^^^^^^^^^^^^

**DIAGNOSTICS_UV** computes the momentum budget in 3D.

Momentum budget will be stored in **croco_diaM.nc** (instantaneous) and/or **croco_diaM_avg.nc**
(average) output files.


The momentum budget terms (:math:`M_{j}^{n+\frac{1}{2}}`) correspond to the volume integrated momentum changes
between consecutive time-steps :math:`n` and :math:`n+1` (*see step3d\_uv1.F, step3d\_uv2.F*), such that:

.. math::

    \frac{H_z^{n+1}}{mn} u_i^{n+1} = \frac{H_z^{n}}{mn} u_i^n + \Delta t \sum_j \, M_{i,j}^{n+\frac{1}{2}}

where :math:`u_i` are the horizontal components of the velocity vector (:math:`i = 1, 2`), :math:`\Delta t`
is the baroclinic time-step of the model, :math:`H_z` the vertical grid spacing, :math:`m(\xi,\eta)` and :math:`n(\xi,\eta)` are the scale factors, and :math:`M_{i,j}^{n+\frac{1}{2}}`
are the terms for each contribution to the momentum equation (corresponding to index :math:`j`).

The terms are volume-integrated (with units of velocities :math:`\times` cell volume / time) in order to exactly close the balance between any two time steps (:math:`p,q`) using the time-averaged diagnostics.

.. math::

    \frac{H_z^{p}}{mn} u_i^{p} -  \frac{H_z^{q}}{mn} u_i^q =  (q-p) \Delta t \sum_j \underbrace{\sum_p^{q-1}  \frac{1}{q-p} M_{i,j}^{p+\frac{1}{2}}}_{\overline{M_{i,j}}}


These terms include the different contributions to the momentum budget (advection, Coriolis, pressure gradient, horizontal and vertical mixing, forcing/restoring, etc.) as computed in the code, and are output in the following variables:

* ``u_rate, v_rate`` = rate of change of momentum (``step3d_uv2.F``)
* ``u_xadv, v_xadv`` = advection + implicit dissipation along xi-axis (``rhs3d.F``)
* ``u_yadv, v_yadv`` = advection + implicit dissipation along eta-axis (``rhs3d.F``)
* ``u_vadv, v_vadv`` = vertical advection (``rhs3d.F``)
* ``u_cor, v_cor`` = Coriolis term + grid curvature terms (see ``CURVGRID``) (``rhs3d.F``)
* ``u_prsgrd, v_prsgrd`` = pressure gradient (``prsgrd.F``)
* ``u_hmix, v_hmix`` = horizontal mixing (explicit) (``uv3dmix4_GP.F``, ``uv3dmix_GP.F``, ``uv3dmix_spg.F``, ``uv3dmix4_S.F``, ``uv3dmix_S.F``)
* ``u_vmix, v_vmix`` = vertical mixing (``step3d_uv2.F``)
* ``u_nudg, v_nudg`` = nudging, restoring, boundary conditions, etc. (``step3d_uv2.F``)
* ``u_fast, v_fast`` = contribution from the fast momentum time stepping (``step3d_fast.F``). *If M3FAST is activated, it includes, in particular, the bottom-drag contribution.*

with additional terms:

* ``u_hdiff, v_hdiff`` = horizontal mixing (implicit) (``rhs3d.F``). It is also included in the advective terms. This term corresponds to the estimation of the diffusive part of the advection and is evaluated by taking the difference with a centered scheme (C4 for UP3 and C6 for UP5/WENO5).
* ``u_baro, v_baro`` = barotropic/baroclinic coupling (``step3d_uv2.F``). This is already included in ``u_vmix, v_vmix`` and is output as an additional term if ``DIAGNOSTICS_BARO`` is activated.

All variables are 3D, defined on the horizontal u- and v-grids and on the vertical rho-grid (N levels).

This pointwise momentum budget is closed (up to model precision):

.. math::

  \begin{cases}
  u_\mathrm{rate} & =  u_\mathrm{xadv} + u_\mathrm{yadv} + u_\mathrm{vadv} +
  u_\mathrm{prsgrd} + u_\mathrm{cor} + u_\mathrm{vmix} + u_\mathrm{hmix} + u_\mathrm{nudg} \, (+ u_\mathrm{fast})

  v_\mathrm{rate} & =  v_\mathrm{xadv} + v_\mathrm{yadv} + v_\mathrm{vadv} +
  v_\mathrm{prsgrd} + v_\mathrm{cor} + v_\mathrm{vmix} + v_\mathrm{hmix} + v_\mathrm{nudg} \, (+ v_\mathrm{fast})
  \end{cases}

Other terms included in the output file (``u_hdiff`` and ``u_baro``) are already included in other terms and are therefore not required to close the budget.

* The ``hdiff`` term is already included in ``xadv`` and ``yadv``.
  But it can be used to separate the advective terms into pure advection and diffusion as follows:

.. math::

  \begin{cases}
  u_\mathrm{adv} = u_\mathrm{xadv} + u_\mathrm{yadv} + u_\mathrm{vadv} - u_\mathrm{hdiff}

  u_\mathrm{hdiff} = u_\mathrm{hdiff}
  \end{cases}

* The optional ``baro`` term is included in ``vmix`` by default.
  However, from a physical perspective, it is more naturally associated with ``prsgrd``.
  It can therefore be redistributed as follows:

.. math::

  \begin{cases}
  u_\mathrm{vmix} = u_\mathrm{vmix} - u_\mathrm{baro}

  u_\mathrm{prsgrd} = u_\mathrm{prsgrd} + u_\mathrm{baro}
  \end{cases}



Kinetic Energy budget terms
^^^^^^^^^^^^^^^^^^^^^^^^^^^

**DIAGNOSTICS_KE** computes the kinetic energy budget in 3D.

Kinetic energy budget will be stored in **croco_diags_ek.nc** (instantaneous) and/or **croco_diags_ek_avg.nc**
(average) output files.


The kinetic energy budget terms (:math:`KE_{j}^{n+\frac{1}{2}}`) correspond to the volume integrated kinetic energy changes
between consecutive time-steps :math:`n` and :math:`n+1` (*see step3d\_uv1.F, step3d\_uv2.F, set_diags_ek.F*), such that:

.. math::

    \frac{1}{2} \frac{  \frac{H_z^{n+1}}{mn} (u^{n+1}+v^{n+1})^2 -   \frac{H_z^{n}}{mn} (u^n+v^n)^2}{\Delta t} = \sum_j \, KE_{j}^{n+\frac{1}{2}}

where :math:`u_i` are the horizontal components of the velocity vector (:math:`i = 1, 2`), :math:`\Delta t`
is the baroclinic time-step of the model, :math:`H_z` the vertical grid spacing, :math:`m(\xi,\eta)` and :math:`n(\xi,\eta)` are the scale factors, and :math:`KE_{i,j}^{n+\frac{1}{2}}`
are the terms for each contribution to the momentum equation (corresponding to index :math:`j`).

The terms are volume-integrated (with units of velocities squared :math:`\times` cell volume / time) in order to exactly close the balance between any two time steps (:math:`p,q`) using the time-averaged diagnostics.

.. math::

      \frac{1}{2} \left( \frac{H_z^{p}}{mn} (u_i^{p})^2 -  \frac{H_z^{q}}{mn} (u_i^q)^2 \right) =  (q-p) \Delta t \sum_j \underbrace{\sum_p^{q-1}  \frac{1}{q-p} KE_{i,j}^{p+\frac{1}{2}}}_{\overline{KE_{i,j}}}


KE terms are computed from the respective momentum terms as:

.. math::

      KE_{i,j}^{n+\frac{1}{2}} = \frac{u^{n+1}+{u^n}}{2} M_{i,j}^{n+\frac{1}{2}}

with the addition of an extra volume correction term (``ke_vol``), because we have:

.. math::

      \sum_j \, KE_{i,j}^{n+\frac{1}{2}} = \frac{u^{n+1}+{u^n}}{2} \sum_j \, M_{i,j}^{n+\frac{1}{2}} \underbrace{- \frac{u^{n+1} {u^n}}{2}\left(\frac{H^{n+1} - H^{n}}{\Delta t}\right)}_{ke_{vol}}



The terms (:math:`j`) thus include the different contributions to the momentum budget (advection, Coriolis, pressure gradient, horizontal and vertical mixing, forcing/restoring, etc.) as computed in the code and the extra volume correction term, and are output in the following variables:

* ``ke_rate`` = rate of change of momentum (``step3d_uv2.F``)
* ``ke_hadv`` = advection + implicit dissipation (``rhs3d.F``)
* ``ke_vadv`` = vertical advection (``rhs3d.F``)
* ``ke_cor`` = Coriolis term + grid curvature terms (see ``CURVGRID``) (``rhs3d.F``)
* ``ke_prsgrd`` = pressure gradient (``prsgrd.F``)
* ``ke_hmix`` = horizontal mixing (explicit) (``uv3dmix4_GP.F``, ``uv3dmix_GP.F``, ``uv3dmix_spg.F``, ``uv3dmix4_S.F``, ``uv3dmix_S.F``)
* ``ke_vmix`` = vertical mixing (``step3d_uv2.F``)
* ``ke_nudg`` = nudging, restoring, boundary conditions, etc. (``step3d_uv2.F``)
* ``ke_fast`` = contribution from the fast momentum time stepping (``step3d_fast.F``). *If M3FAST is activated, it includes, in particular, the bottom-drag contribution.*

with additional terms:

* ``ke_hdiff`` = horizontal mixing (implicit) (``rhs3d.F``). It is already included in the advective terms. This term corresponds to the estimation of the diffusive part of the advection and is evaluated by taking the difference with a centered scheme (C4 for UP3 and C6 for UP5/WENO5).
* ``ke_baro`` = barotropic/baroclinic coupling (``step3d_uv2.F``). This is already included in ``ke_vmix`` and is output as an additional term if ``DIAGNOSTICS_BARO`` is activated.
* ``ke_wind`` = wind stress (``rhs3d.F``). This is already included in ``ke_vmix`` and is output as an additional term.
* ``ke_drag`` = bottom drag (``step3d_uv2.F``). This is already included in ``ke_vmix`` and is output as an additional term.

All variables are 3D, except for ``ke_wind``, ``ke_drag``, and all are defined on the horizontal and vertical rho-grids.

This pointwise momentum budget is closed (up to model precision):

.. math::

  ke_\mathrm{rate}  =  ke_\mathrm{hadv}  + ke_\mathrm{vadv} + ke_\mathrm{cor} +
  ke_\mathrm{prsgrd}  + ke_\mathrm{hmix} + ke_\mathrm{vmix} + ke_\mathrm{nudg} + ke_\mathrm{vol} \, (+ ke_\mathrm{fast})


Other terms included in the output file (``ke_hdiff``, ``ke_baro``, ``ke_wind``, and ``ke_drag``) are already included in other terms and are therefore not required to close the budget.


Barotropic vorticity budget terms
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**DIAGNOSTICS_VRT** computes the barotropic vorticity budget.

The barotropic vorticity budget will be stored in **croco_diags_vrt.nc** (instantaneous) and/or **croco_diags_vrt_avg.nc**
(average) output files.

The barotropic vorticity is defined as the vorticity of the vertically integrated velocities:

.. math::

  \Omega =  \frac{\partial \overline{v}}{\partial \xi} -  \frac{\partial \overline{u}}{\partial \eta}

with :math:`(u,v)` the :math:`(\xi,\eta)` components of the horizontal flow, and where the overbar denotes a vertically integrated quantity:

.. math::

  \overline{u} =  \int_{-h}^\zeta  u \;dz,

The barotropic vorticity budget terms (:math:`VRT_{j}^{n+\frac{1}{2}}`) correspond to the barotropic vorticity changes
between consecutive time-steps :math:`n` and :math:`n+1` (*see set_diags_vrt.F*):

.. math::

  \frac{  \Omega^{n+1} -   \Omega^n}{\Delta t} = \sum_j \, VRT_{j}^{n+\frac{1}{2}}


They are directly computed from the corresponding momentum budget terms (*see set_diags_vrt.F*). The momentum-budget terms are first vertically integrated on their native u- and v-grids. The curl of each vertically integrated momentum term is then evaluated on the psi-grid:

.. math::

   \mathrm{VRT}_{j}^{\,n+\frac{1}{2}}
   =
   \frac{1}{\Delta x}
   \left[
      \sum_{k=1}^{N} M_{2,j,k}^{\,n+\frac{1}{2}}
      -
      \sum_{k=1}^{N} M_{2,j-1,k}^{\,n+\frac{1}{2}}
   \right]
   -
   \frac{1}{\Delta y}
   \left[
      \sum_{k=1}^{N} M_{1,j,k}^{\,n+\frac{1}{2}}
      -
      \sum_{k=1}^{N} M_{1,j-1,k}^{\,n+\frac{1}{2}}
   \right]


The terms (:math:`j`) include the same contributions as the momentum-budget terms (advection, Coriolis, pressure-gradient torque, horizontal and vertical mixing, forcing/restoring, etc.),
with the exception of vertical advection, whose contribution to the vertically integrated vorticity budget is identically zero.

* ``vrt_rate`` = rate of change of barotropic vorticity (``step3d_uv2.F``)
* ``vrt_xadv`` = contribution from advection along the :math:`\xi`-direction, including implicit dissipation and grid-curvature terms (see ``CURVGRID``) (``rhs3d.F``)
* ``vrt_yadv`` = contribution from advection along the :math:`\eta`-direction, including implicit dissipation (``rhs3d.F``)
* ``vrt_cor`` = planetary-vorticity contribution (``rhs3d.F``)
* ``vrt_prsgrd`` = bottom-pressure torque (``prsgrd.F``)
* ``vrt_hmix`` = contribution from explicit horizontal mixing (``uv3dmix4_GP.F``, ``uv3dmix_GP.F``, ``uv3dmix_spg.F``, ``uv3dmix4_S.F``, ``uv3dmix_S.F``)
* ``vrt_vmix`` = contribution from vertical mixing (``step3d_uv2.F``), which is equal to the sum of the wind-stress curl and bottom-drag curl (``step3d_uv2.F``)
* ``vrt_nudg`` = contribution from nudging, restoring, boundary conditions, etc. (``step3d_uv2.F``)

with additional terms:

* ``vrt_hdiff`` = contribution from implicit horizontal dissipation along the :math:`\xi`- and :math:`\eta`-directions (``rhs3d.F``). This term is already included in ``vrt_xadv`` and ``vrt_yadv`` and is therefore not required to close the budget.
* ``vrt_wind`` = wind-stress curl (``step3d_uv2.F``). This term is already included in ``vrt_vmix`` and is output as an additional diagnostic.
* ``vrt_drag`` = bottom-drag curl (``step3d_uv2.F``). This term is already included in ``vrt_vmix`` and is output as an additional diagnostic.

All variables are 2D and defined on the horizontal psi-grid.

The following pointwise vorticity budget is closed (up to model precision):

.. math::

  vrt_\mathrm{rate}  =  vrt_\mathrm{xadv}  + vrt_\mathrm{yadv} + vrt_\mathrm{cor} +
  vrt_\mathrm{prsgrd}  + vrt_\mathrm{hmix} + vrt_\mathrm{vmix} + vrt_\mathrm{nudg}\, (+ vrt_\mathrm{fast})


The additional output terms ``vrt_hdiff``, ``vrt_wind``, and ``vrt_drag`` are already included in other terms
and are therefore not required to close the vorticity budget. It is however useful to output them separately for diagnostic purposes.
In particular the vertical mixing term can be separated into the wind-stress curl and bottom-drag curl: :math:`vrt_\mathrm{vmix} = vrt_\mathrm{wind} + vrt_\mathrm{drag}`
(the interior mixing contribution integrates to zero over the water column).

Note that we recover the barotropic vorticity budget classically expressed as the balance between
the rate of change of barotropic vorticity and the contributions from planetary-vorticity advection,
bottom-pressure torque, wind-stress curl, bottom-drag curl, horizontal diffusion, and nonlinear advection (see :cite:t:`gula_barotropic_2015`, :cite:t:`schoonover_barotropic_2016`):

.. math::

   \underbrace{\frac{\partial \Omega}{\partial t}}_{\rm rate} &= - \underbrace{\vec{\nabla}.(f \vec{ \bar{u}}) }_{\rm planet.\;vort.\;adv.} + \underbrace{ \frac{\mathbf{J}(P_b,h)}{\rho_0} }_{\rm bot.\;pres.\;torque} + \underbrace{ \vec{k} .\vec{\nabla} \times \frac{\vec{\tau}^{wind}}{\rho_0}}_{\rm wind\;curl} - \underbrace{ \vec{k} .\vec{\nabla} \times \frac{ \vec{\tau}^{bot}}{\rho_0}}_{\rm bot.\;drag\;curl} \\
   &+ \underbrace{\mathcal{D}_\Sigma}_{\rm horiz.\;diffusion} - \underbrace{ A_\Sigma}_{\rm NL\;advection}


where the following correspondences are made between the terms in the equation and the output variables:

.. math::

  \begin{aligned}
  \frac{\partial \Omega}{\partial t}
  &\equiv vrt_\mathrm{rate},
  \\
  -\vec{\nabla}\cdot\left(f\,\overline{\vec{u}}\right)
  &\equiv vrt_\mathrm{cor},
  \\
  \frac{\mathbf{J}(P_b,h)}{\rho_0}
  &\equiv vrt_\mathrm{prsgrd},
  \\
  \vec{k}\cdot\vec{\nabla}\times
  \left(\frac{\vec{\tau}^{wind}}{\rho_0}\right)
  &\equiv vrt_\mathrm{wind},
  \\
  -\vec{k}\cdot\vec{\nabla}\times
  \left(\frac{\vec{\tau}^{bot}}{\rho_0}\right)
  &\equiv vrt_\mathrm{drag},
  \\
  \mathcal{D}_{\Sigma}
  &\equiv vrt_\mathrm{hdiff} + vrt_\mathrm{hmix},
  \\
  A_{\Sigma}
  &\equiv vrt_\mathrm{xadv} + vrt_\mathrm{yadv} - vrt_\mathrm{hdiff}.
  \end{aligned}




Eddy budget terms
^^^^^^^^^^^^^^^^^


**DIAGNOSTICS_EDDY** outputs time-averaged quadratic quantities :math:`\overline{\zeta^2}`, :math:`\overline{u^2}`,
:math:`\overline{v^2}`, :math:`\overline{u \, v}`, :math:`\overline{u \, w}`, :math:`\overline{v \, w}`, :math:`\overline{u \, b}`, :math:`\overline{v \, b}`, :math:`\overline{w \, b}`,
:math:`\overline{u \, bustr}`, :math:`\overline{v \, bvstr}`, :math:`\overline{u \, sustr}`, :math:`\overline{v \, svstr}`, :math:`\overline{u_g \, sustr}`, :math:`\overline{v_g \, svstr}`.

These quantities are stored in **croco_diags_eddy_avg.nc** (average) output files.

In conjunction with the **DIAGNOSTICS_UV** and **DIAGNOSTICS_KE** options,
and using the time-averaged variables (:math:`\overline{\zeta}`, :math:`\overline{u}`,
:math:`\overline{v}`, :math:`\overline{w}`, :math:`\overline{b}`),
mean and eddy kinetic energy budgets (see e.g., :cite:t:`harrison_energy_1978`) can be recomputed exactly in post-processing by residuals
(e.g., :math:`\overline{u'^2} = \overline{u^2} - \overline{u}^2`).

The mean kinetic energy (MKE) budget can be expressed as follows:

.. math::

  \begin{aligned}
  \overline{u}_i \overline{\frac{\partial u_i }{\partial{\rm t}} }  +
  \underbrace{ \frac{\partial \left( \frac{1}{2} \overline{u}_j  \overline{u}_i^{2} +
  \frac{1}{\rho_0} \overline{u}_j \overline{p} \right)  }{\partial x_j} }_{{\rm Boundary\, Transport}} = \\
  \underbrace{- \overline{u_i} \frac{\partial \overline{u_j^{\prime} u_i^{\prime}}}{\partial x_j}}_{{\rm EKE \rightarrow MKE}} +
  \underbrace{\overline{w} \overline{b }}_{{\rm MPE \rightarrow MKE}}  +
  \underbrace{\overline{\mathcal{V}_i}    \overline{u_i}}_{{\rm Vertical\,mixing}}+
  \underbrace{\overline{\mathcal{D}_i}    \overline{u_i}}_{{\rm Horizontal\,diffusion}}+
  \underbrace{\overline{\mathcal{S}_i}    \overline{u_i}}_{{\rm sources/sinks}},
  \end{aligned}

The eddy kinetic energy (EKE) budget can be expressed as follows:

.. math::

  \begin{aligned}
  \overline{u_i^{\prime}\frac{\partial{ {u_i^{\prime}}}}{\partial{\rm t}}}+
  \underbrace{\frac{\partial \left( \frac{1}{2} \overline{u_j}\,\overline{u_i^{\prime 2}} + \frac{1}{2} \overline{u_j^{\prime} u_i^{\prime 2}}  +
  \frac{1}{\rho_0} \overline{u_j^{\prime} p^{\prime}} \right) }{\partial x_j}}_{{\rm Boundary\, Transport}}  =   \\
  \underbrace{-\overline{u_j^{\prime} u_i^{\prime}} \frac{\partial \overline{u_i}}{\partial x_j}}_{{\rm MKE \rightarrow EKE}} +
  \underbrace{\overline{w^{\prime} b^{\prime} }}_{{\rm EPE \rightarrow EKE}} +
  \underbrace{\overline{\mathcal{V}^{\prime}_i    u^{\prime}_i}}_{{\rm Vertical\,mixing}}+
  \underbrace{\overline{\mathcal{D}^{\prime}_i    u^{\prime}_i}}_{{\rm Horizontal\,diffusion}}+
  \underbrace{\overline{\mathcal{S}^{\prime}_i    u^{\prime}_i}}_{{\rm sources/sinks}}
  \end{aligned}

Examples of such kinetic energy budgets with CROCO can be found in :cite:t:`gula_energy_2016`.

