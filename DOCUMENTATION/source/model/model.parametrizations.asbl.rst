Atmospheric Surface Boundary Layer
##################################

.. _atmosphericsurfaceboundarylayer:

There are 3 ways to force CROCO with atmospheric fields. 

* The first is to use forcing files that already contain the wind stress, 
  the heat fluxes (net, solar), and the freshwater flux (E-P), interpolated on CROCO grid. 

* The second is to provide atmospheric variables (wind, air temperature and humidity, 
  precipitation rate, short- and long-wave fluxes) and then use a bulk parameterization 
  (``BULK_FLUX`` cpp key) within CROCO to compute the atmospheric forcing fields. Four 
  bulk parameterizations are available in CROCO (COARE3.0, ECUMEV0, ECUMEV6 and WASP). 

* The third is the use of a simplified atmospheric model 
  (``ABL1D`` cpp key, :cite:t:`lemarie_simplified_2021`) on top of 
  the bulk parameterization.

.. note::

   * ABL1D forcing strategy is still under evaluation.


**Surface forcing's related CPP options:**

+--------------------------------+--------------------------------------------------------------------------------+
| CPP options                    | Description                                                                    |
+================================+================================================================================+
| **Bulk options**                                                                                                |
+--------------------------------+--------------------------------------------------------------------------------+
| BULK_FLUX                      | Activate bulk formulation for surface turbulent fluxes                         |
|                                | (by default, COARE3.0 parametrization is used)                                 |
+--------------------------------+--------------------------------------------------------------------------------+
| BULK_ECUMEV0                   | Use ECUME_v0 bulk formulation instead of COARE3.0 formulation                  |
+--------------------------------+--------------------------------------------------------------------------------+
| BULK_ECUMEV6                   | Use ECUME_v6 bulk formulation instead of COARE3.0 formulation                  |
+--------------------------------+--------------------------------------------------------------------------------+
| BULK_WASP                      | Use WASP bulk formulation instead of COARE3.0 formulation :cite:p:`bouin_2024` |
+--------------------------------+--------------------------------------------------------------------------------+
| BULK_GUSTINESS                 | Add a gustiness effect to the surface wind module.                             |
|                                | Can be used with both bulk parameterizations.                                  |
+--------------------------------+--------------------------------------------------------------------------------+
| BULK_LW                        | Add long-wave radiation feedback from model SST                                |
+--------------------------------+--------------------------------------------------------------------------------+
| ONLINE                         | Read native files and perform online interpolation on CROCO grid               |
|                                | (default cubic interpolation)                                                  |
+--------------------------------+--------------------------------------------------------------------------------+
| READ_PATM                      | Read atmospheric pressure instead of using default reference pressure          |
|                                | and take into account the atmospheric pressure gradient in the equations       |
+--------------------------------+--------------------------------------------------------------------------------+
| OBC_PATM                       | In the case of READ_PATM, inverse barometer effect to the open boundaries      |
|                                | if atmospheric pressure is read in the meteo file                              |
+--------------------------------+--------------------------------------------------------------------------------+
| **ABL1D options**                                                                                               |
+--------------------------------+--------------------------------------------------------------------------------+
| ABL1D                          | Activate ABL1D model and BULK_FLUX parametrization                             |
+--------------------------------+--------------------------------------------------------------------------------+
| ANA_ABL_LSDATA                 | Impose large-scale forcing data for analytical simulations                     |
+--------------------------------+--------------------------------------------------------------------------------+
| ANA_ABL_VGRID                  | Compute vertical grid for ABL1D online for analytical simulations              |
+--------------------------------+--------------------------------------------------------------------------------+
| STRESS_AT_RHO_POINTS           | Compute stress at rho points                                                   |
+--------------------------------+--------------------------------------------------------------------------------+
| ABL_NUDGING                    | Activate nudging for ...                                                       |
+--------------------------------+--------------------------------------------------------------------------------+
| ABL_NUDGING_DYN                | ... dynamics (two components of the horizontal wind speed)                     |
+--------------------------------+--------------------------------------------------------------------------------+
| ABL_NUDGING_TRA                | ... tracers (air temperature and specific humidity)                            |
+--------------------------------+--------------------------------------------------------------------------------+
| ABL_DYN_RESTORE_EQ             | Activate equatorial dynamic restoration                                        |
+--------------------------------+--------------------------------------------------------------------------------+
| **Direct forcing options**                                                                                      |
+--------------------------------+--------------------------------------------------------------------------------+
| QCORRECTION                    | Activate heat flux correction around model SST                                 |
|                                | (if BULK_FLUX is undefined)                                                    |
+--------------------------------+--------------------------------------------------------------------------------+
| SFLX_CORR                      | Activate freshwater flux correction around model SSS                           |
|                                | (if BULK_FLUX is undefined)                                                    |
+--------------------------------+--------------------------------------------------------------------------------+
| **Other related parameterizations and options**                                                                 |
+--------------------------------+--------------------------------------------------------------------------------+
| SFLUX_CFB                      | Activate current feedback on ... :cite:p:`renault_recipes_2020`                |
+--------------------------------+--------------------------------------------------------------------------------+
| CFB_STRESS                     | ... surface stress, using the *Stress-Correction Approach*                     |
|                                | (by default when SFLUX_CFB is defined)                                         |
+--------------------------------+--------------------------------------------------------------------------------+
| CFB_WIND_TRA                   | ... surface wind for turbulent heat fluxes computation,                        |
|                                | using the *Wind-Correction Approach* (by default when SFLUX_CFB is defined)    |
+--------------------------------+--------------------------------------------------------------------------------+
| SST_SKIN                       | Activate skin SST computation :cite:p:`zeng_prognostic_2005`                   |
+--------------------------------+--------------------------------------------------------------------------------+
| ANA_DIURNAL_SW                 | Activate analytical diurnal modulation of shortwave radiation                  |
|                                | (only appropriate if there is no diurnal cycle in data)                        |
+--------------------------------+--------------------------------------------------------------------------------+
| RAIN_FLUX                      | Add E-P flux to the mass budget (added in omega)                               |
+--------------------------------+--------------------------------------------------------------------------------+


When ``BULK_FLUX`` is activated, by default, the COARE3.0 parameterization is used with gustiness effects.
To change the bulk parameterization, one has to define one of the following cpp keys (not in addition):

* define ``BULK_ECUMEV0`` to use the ECUME_v0 parameterization
* define ``BULK_ECUMEV6`` to use the ECUME_v6 parameterization
* define ``BULK_WASP`` to use the WASP parameterization :cite:p:`bouin_2024`

It is possible to add gustiness effects for all parameterizations by defining the ``BULK_GUSTINESS`` cpp key.

The ``ONLINE`` option is an alternative to pre-processing surface forcing 
data for BULK_FLUX and ABL1D forcing strategies. 
With ``ONLINE``, CROCO reads the atmospheric fields on their native grid
and interpolates them on the CROCO grid during the run using a cubic interpolation
(ONLINE calls CUBIC_INTERP in :file:`set_global_definitions.h`). Whatever the
atmospheric source (ERA5, AROME, CFSR, ...), the files must follow
the single format described below. 

.. note::

    For the moment, ONLINE interpolation can
    be made from regular grids only (i.e. longitude and latitude of the original 
    atmospheric fields are in 1D), and cannot perform interpolations from atmospheric
    curvilinear grids where longitude and latitude are 2D. 

**ONLINE forcing files: expected NetCDF format**

*File organisation*

One file per variable and per month, all in the same directory:

::

   <DATA_DIR>/<NAME>_Y<YYYY>M<MM>.nc      e.g.  T2M_Y2005M01.nc, U10M_Y2005M01.nc, ...

``<NAME>`` is one of the names of the table below. 

*File content*

Each file contains a single 2D field on a regular longitude/latitude grid:

* dimensions ``time`` (unlimited), ``lat``, ``lon``;
* ``lon(lon)``: longitude, in degrees east;
* ``lat(lat)``: latitude, in degrees north;
* ``time(time)``: time, in days since the CROCO time origin
  (TODO: ``Yorig`` / reference date read from which attribute?);
* ``<NAME>(time, lat, lon)``: the field, in the units of the table below.

Example header (``ncdump -h T2M_Y2005M01.nc``):

::

   netcdf T2M_Y2005M01 {
   dimensions:
           time = UNLIMITED ; // (744 currently)
           lat = 81 ;
           lon = 101 ;
   variables:
           double time(time) ;
                   time:units = "days since 2000-01-01 00:00:00" ;
           float lat(lat) ;
                   lat:units = "degrees_north" ;
           float lon(lon) ;
                   lon:units = "degrees_east" ;
           float T2M(time, lat, lon) ;
                   T2M:units = "Celsius" ;
                   T2M:long_name = "2 m air temperature" ;
   }

*Variables*

+-------------------------------------------------+--------------+--------+
| Long name                                       | Units        | Name   |
+=================================================+==============+========+
| 2 m air temperature                             | Celsius      | T2M    |
+-------------------------------------------------+--------------+--------+
| 2 m relative humidity                           | 0-1 fraction | RH2M   |
+-------------------------------------------------+--------------+--------+
| Total precipitation rate                        | cm day-1     | TP     |
+-------------------------------------------------+--------------+--------+
| Surface net shortwave radiation                 | W m-2        | SSR    |
| (downward positive)                             |              |        |
+-------------------------------------------------+--------------+--------+
| Surface incoming longwave radiation             | W m-2        | STRD   |
| (downward positive)                             |              |        |
+-------------------------------------------------+--------------+--------+
| Surface net longwave radiation                  | W m-2        | STR    |
| (downward positive)                             |              |        |
| can be used instead of STRD, but requires to    |              |        |
| deactivate the model SST feedback: undef BULK_LW|              |        |
+-------------------------------------------------+--------------+--------+
| 10 m zonal wind component                       | m s-1        | U10M   |
+-------------------------------------------------+--------------+--------+
| 10 m meridional wind component                  | m s-1        | V10M   |
+-------------------------------------------------+--------------+--------+
| Mean sea level pressure,                        | Pa           | MSL    |
| optional, only with: define READ_PATM,          |              |        |
| otherwise reference atmospheric pressure of     |              |        |
| 1000hPa is used                                 |              |        |
+-------------------------------------------------+--------------+--------+

..  note::

    Fluxes must be **rates** (W m-2, cm day-1), not accumulated quantities:
    ERA5 delivers ``SSR`` and ``STRD`` in J m-2 and ``TP`` in m accumulated
    over the output period, which must be converted beforehand. 

    All variables must be **surface fields** (single-level
    in ERA5 terminology: e.g. 2 m temperature, 10 m wind, precipitation, surface
    fluxes, mean sea level pressure), not pressure-level fields.

    Relative humidity ``RH2M`` requires particular care: ERA5 does not archive
    relative humidity as a surface variable, only on pressure levels. Rather than
    taking humidity from a pressure level (e.g. 1000 hPa), ``RH2M`` must be
    computed from the 2 m temperature and the 2 m dew point temperature.

    Tools are provided in `croco_pytools` for both download, conversion of accumulated
    fields into rates, humidity conversion, splitting into monthly files : ``download_era5.py``
    and ``make_aforc.py``. See the associated documentation: https://croco-ocean.gitlabpages.inria.fr/croco_pytools/tuto.atm/html.

*Example*

A ready-to-use set of ONLINE forcing example files, in this format, is provided
in https://data-croco.ifremer.fr/CI/CI_CROCO.tar.gz.

.. note ::

    Longwave flux is either incoming (radlw_in or STRD) or net (radlw or STR), 
    depending on your atmospheric model inputs:
    
    * First case: you have the incoming flux (radlw_in or STRD). You therefore have to define the 
      ``BULK_LW`` option that accounts for the outgoing LW from CROCO SST to compute the net flux.
    
    * Second case: you only have the net longwave flux (thus accounting for the ougoing LW from
      the SST in the forcing data). You therefore must undefine ``BULK_LW``. In such case the bulk is 
      slightly inconsistent with you local model SST. This option should be used only if you cannot
      access the incoming LW radiation only.  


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
#  undef  READ_PATM
#  ifdef  READ_PATM
#   define OBC_PATM
#  endif
# else
#  define QCORRECTION
#  define SFLX_CORR
#  undef  SFLX_CORR_COEF
#  define ANA_DIURNAL_SW
# endif
# undef SFLUX_CFB
# undef SEA_ICE_NOFLUX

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


