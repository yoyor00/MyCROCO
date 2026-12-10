Atmospheric Surface Boundary Layer
##################################

.. _atmosphericsurfaceboundarylayer:

There are two ways to force CROCO with atmospheric fields. 
The first is the use of classical bulk parameterization 
(``BULK_FLUX`` cpp key). Four have been updated and implemented in 
CROCO (COARE3.0, ECUMEV0, ECUMEV6 and WASP). 
The second is the use of a simplified atmospheric model 
(``ABL1D`` cpp key, :cite:t:`lemarie_simplified_2021`) on top of 
the bulk parameterization.

.. note::

   * ABL1D forcing strategy is still under evaluation.

   * In both cases, the use of a bulk parameterization (``BULK_FLUX``) 
     is mandatory.

Below you'll find the CPP keys for these two forcing capabilities 
and their descriptions :

**BULK_FLUX's related CPP options:**

================= ===================================================================================
CPP options       Description
================= ===================================================================================
BULK_FLUX          Activate bulk formulation for surface turbulent fluxes
                   (by default, COARE3.0 parametrization is used)
BULK_ECUMEV0       Use ECUME_v0 bulk formulation instead of COARE3.0 formulation
BULK_ECUMEV6       Use ECUME_v6 bulk formulation instead of COARE3.0 formulation
BULK_WASP          Use WASP bulk formulation instead of COARE3.0 formulation :cite:p:`bouin_2024`
BULK_GUSTINESS     Add a gustiness effect to the surface wind module.
                   Can be used with both bulk parameterizations.
BULK_LW            Add long-wave radiation feedback from model SST
SFLUX_CFB          Activate current feedback on ... :cite:p:`renault_recipes_2020`
CFB_STRESS         | ... surface stress, using the *Stress-Correction Approach*
                    (by default when SFLUX_CFB is defined)
CFB_WIND_TRA       | ... surface wind for turbulent heat fluxes computation,
                    using the *Wind-Correction Approach*
                    (by default when SFLUX_CFB is defined)
SST_SKIN           Activate skin sst computation :cite:p:`zeng_prognostic_2005`
ONLINE             | Read native files and perform online interpolation on CROCO
                   | grid (default cubic interpolation)
QCORRECTION        Activate heat flux correction around model SST (if BULK_FLUX is undefined) 
SFLX_CORR          Activate freshwater flux correction around model SSS (if BULK_FLUX is undefined)
ANA_DIURNAL_SW     | Activate analytical diurnal modulation of shortwave radiation 
                   | (only appropriate if there is no diurnal cycle in data)        
RAIN_FLUX          Add E-P flux to the mass budget (added in omega) 
================= ===================================================================================

By default, the COARE3.0 parameterization is used with gustiness effects.
To change the bulk parameterization, one has to define one of the following cpp keys (not in addition):

* define ``BULK_ECUMEV0`` to use the ECUME_v0 parameterization
* define ``BULK_ECUMEV6`` to use the ECUME_v6 parameterization
* define ``BULK_WASP`` to use the WASP parameterization :cite:p:`bouin_2024`

.. warning::

   It is possible to add gustiness effects for all parameterizations by defining the ``BULK_GUSTINESS`` cpp key

**ABL1D's related CPP options:**

====================     ==========================================================================
CPP options              Description
====================     ==========================================================================
ABL1D                    Activate ABL1d model and BULK_FLUX parametrization
ANA_ABL_LSDATA           Impose large scale forcing data for analytical simulations
ANA_ABL_VGRID            Compute vertical grid for ABL1d online for analytical simulations
STRESS_AT_RHO_POINTS     Compute stress at rho points
ABL_NUDGING              Activate nudging for ...
ABL_NUDGING_DYN          ... dynamics (two components of the horizontal wind speed)
ABL_NUDGING_TRA          ... tracers (air temperature and specific humidity)
ABL_DYN_RESTORE_EQ       Activate equatorial dynamic restoration
====================     ==========================================================================

**ONLINE related CPP options:**

The ONLINE option is an alternative to pre-processing surface forcing 
data for both forcing strategies (ABL1D / BULK_FLUX), and can be useful 
for long-term and/or high-resolution simulations, especially when 
handling multiple configurations. ONLINE option calls for CUBIC_INTERP
in :file:`set_global_definitions.h`.

==============   ===========================================================================
CPP options      Description
==============   ===========================================================================
ECMWF            Use ECMWF atm fluxes
AROME            Use METEO FRANCE fluxes
READ_PATM        | Read atmospheric pressure instead of using default reference pressure
                 | and take into account the atmospheric pressure gradient in the equations
OBC_PATM         | In the case of READ_PATM, inverse barometer effect to the open boundaries if 
                 | the atmospheric pressure is read in the meteo file. 
==============   ===========================================================================


**ONLINE variables description**

The following table describes what is expected in an online forcing file.

+-------------------------------+------------+--------+----------+
| variables                                  |option given cppkey|
+-------------------------------+------------+--------+----------+
| Long name                     | units      | AROME  | ERA_ECMWF| 
+===============================+============+========+==========+
| Temperature above ground      | Kelvin     | t2m    | T2M      |
+-------------------------------+------------+--------+----------+
| specific humidity             | kg/kg      | rh     | Q        |
+-------------------------------+------------+--------+----------+
| precipitation rate            | kg m-2 s-1 | rain   | TP       |
+-------------------------------+------------+--------+----------+
| Upward Net short wave         | W.m-2      | swhf   | SSR      |
+-------------------------------+------------+--------+----------+
| Downward long wave            | W.m-2      | lwhf   | STRD     |
+-------------------------------+------------+--------+----------+
| U component of wind           | m/s        | u10m   | U10M     |
+-------------------------------+------------+--------+----------+
| V component of wind           | m/s        | v10m   | V10M     |
+-------------------------------+------------+--------+----------+
| Pressure at sea level         | Pa         | pmer   | msl      |
+-------------------------------+------------+--------+----------+
| time vector                   | days       | time   | time     |
+-------------------------------+------------+--------+----------+


.. warning:: For *AROME* time units must be in days since 1900-01-01

.. note ::

    With ``ERA_ECMWF``, all variables must be **surface fields** (single-level
    in ERA5 terminology: e.g. 2 m temperature, 10 m wind, precipitation, surface
    fluxes, mean sea level pressure), not pressure-level fields.

    Specific humidity ``Q`` requires particular care: ERA5 does not archive
    humidity as a surface variable, only on pressure levels. Rather than taking
    humidity from a pressure level (e.g. 1000 hPa), ``Q`` must be computed at
    2 m from surface pressure, 2 m temperature and 2 m dew point temperature.
    This is done automatically by ``download_era5.py`` from the
    **croco_pytools** preprocessing toolbox (see the
    `download_era5 documentation <https://croco-ocean.gitlabpages.inria.fr/croco_pytools/prepro/tuto.download.html>`_).

.. note ::

    Longwave flux is either downward or net, depending on your atmospheric model 
    inputs:
    
    * First case: you have a downward flux only. You therefore have to add the 
      ``BULK_LW`` option to compute the net flux.
    
    * Second case: you already have a net longwave flux. You must undefine 
      ``BULK_LW`` to avoid accounting for the feedback twice. 


*Preselected options (cppdefs.h):*

::

# undef BULK_FLUX
# ifdef BULK_FLUX
#  undef  BULK_ECUMEV0
#  undef  BULK_ECUMEV6
#  undef  BULK_WASP
#  define BULK_GUSTINESS
#  define BULK_LW
#  undef  SST_SKIN
#  undef  ANA_DIURNAL_SW
#  undef  ONLINE
#  ifdef ONLINE
#   undef  AROME
#   undef  ERA_ECMWF
#  endif
#  undef READ_PATM
#  ifdef READ_PATM
#   define OBC_PATM
#  endif
# else
#  define QCORRECTION
#  define SFLX_CORR
#  undef  SFLX_CORR_COEF
#  define ANA_DIURNAL_SW
# endif
# undef  SFLUX_CFB
# undef  SEA_ICE_NOFLUX

*Preselected options (cppdefs_dev.h):*

::

#ifdef BULK_FLUX
# ifdef ONLINE
#  define CUBIC_INTERP
# endif
# ifdef BULK_ECUMEV0
#  define BULK_GUSTINESS
# elif defined BULK_ECUMEV6
#  define BULK_GUSTINESS
# elif defined BULK_WASP
#  define BULK_GUSTINESS
# endif
#endif

::

#ifdef SFLUX_CFB
# ifdef BULK_FLUX
#  define CFB_STRESS
#  define CFB_WIND_TRA
# else
#  undef  CFB_STRESS
#  undef  CFB_WIND_TRA
# endif
#endif


