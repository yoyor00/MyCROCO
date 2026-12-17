!======================================================================
! CROCO is derived from the ROMS-AGRIF branch of ROMS.
! ROMS-AGRIF was developed by IRD and Inria. CROCO also inherits
! from the UCLA branch (Shchepetkin et al.) and the Rutgers
! University branch (Arango et al.), both under MIT/X style license.
! Copyright (C) 2005-2026 CROCO Development Team
! License: CeCILL-2.1 - see LICENSE.txt
!
! CROCO website : https://www.croco-ocean.org
!======================================================================
!
#include "cppdefs.h"

!=======================================================================
!  MODULE croco_namelist_read
!
!  Purpose : Open the namelist file, read all sections, then call
!            check_all and init_all.
!
!  Public entry points:
!    read_nml_fname  – set fname_nml from command-line argument 1
!    read_nml        – full read / check / init sequence
!
!  Internal helpers:
!    check_nml_presence – locate a section header in the file
!    fatal_nml_error    – print summary abort message (does NOT close
!                         the file; the caller owns the close)
!=======================================================================

MODULE croco_namelist_read
   implicit none
   private

   public :: read_nml_fname
   public :: read_nml

contains

   !---------------------------------------------------------------------
   !  read_nml_fname
   !  Set fname_nml from command-line argument 1 (defaults to croco.nml).
   !---------------------------------------------------------------------
   subroutine read_nml_fname()
      use croco_namelist, ONLY: fname_nml
      implicit none

      call get_command_argument(1, fname_nml)
      if (len_trim(fname_nml) == 0) fname_nml = 'croco.nml'

#ifdef AGRIF
      if (.Not. Agrif_Root()) then
#  ifdef AGRIF_ADAPTIVE
         fname_nml = trim(fname_nml)//'.1'
#  else
         fname_nml = trim(fname_nml)//'.'//Agrif_Cfixed()
#  endif
      end if
#endif
   end subroutine read_nml_fname

   !---------------------------------------------------------------------
   !  read_nml
   !  Phase 1 : read all namelist sections from file.
   !  Phase 2 : validate all parameters (check_all).
   !  Phase 3 : compute derived quantities (init_all).
   !
   !  Separating the three phases means:
   !    - all presence/parse errors are caught before any check runs
   !    - all value errors are reported before any init runs
   !    - each phase remains independently readable / testable
   !---------------------------------------------------------------------
   subroutine read_nml(ierr)
      use param, ONLY: stdout
#if defined SOLVE3D
      use param, ONLY: NT
# if defined SEDIMENT
      use param, ONLY: NST
# endif
#endif
#if defined DIAGNOSTICS_BIO && !defined BLOOM
      use param, ONLY: NumFluxTerms, NumVSinkTerms
# if (defined BIO_NChlPZD && defined OXYGEN) || defined BIO_BioEBUS
      use param, ONLY: NumGasExcTerms
# endif
#endif
      use croco_namelist
      use croco_namelist_check, ONLY: check_all
      use croco_namelist_init, ONLY: init_all
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(out) :: ierr

      integer :: nmlunit, ios
      character(len=256) :: iomsg
      logical :: found

      namelist /croco_testcase/ testcase_name
      namelist /croco_title/ title
      namelist /croco_logfile/ logname
      namelist /croco_time_stepping/ dt, ndtfast, ninfo, m2filter_alpha, lcheck_velocity
      namelist /croco_history/ ldefhis, nwrt, nrpfhis, hisname
      namelist /croco_initial/ nrrec, ininame, lresetrec
      namelist /croco_restart/ nrst, nrpfrst, rstname
#ifdef NBQ
      namelist /croco_time_stepping_nbq/ csound_nbq, visc2_nbq
#endif
#ifdef SOLVE3D
      namelist /croco_s_coord/ theta_s, theta_b, hc
#endif
      namelist /croco_calendar/ start_date, flag_end_date, end_nstep, &
                                end_date, calendar_type
#ifndef ANA_GRID
      namelist /croco_grid/ grdname
#endif
      namelist /croco_forcing/ frcname
#if defined SPONGE && !defined SPONGE_GRID
      namelist /croco_sponge/ x_sponge
#endif
#ifdef WET_DRY
      namelist /croco_wetdry/ D_wetdry
#endif
#if defined MRL_WCI && defined WAVE_DRY
      namelist /croco_wavedry/ D_wavedry
#endif
#if defined T_FRC_BRY     || defined M2_FRC_BRY    || \
      defined M3_FRC_BRY||defined Z_FRC_BRY||\
      defined TCLIMATOLOGY||defined M2CLIMATOLOGY||\
      defined M3CLIMATOLOGY||defined ZCLIMATOLOGY
      namelist /croco_nudging/ tauT_in, tauT_out, tauM_in, tauM_out
#endif
#if defined BHFLUX || (defined BWFLUX && defined SALINITY)
      namelist /croco_bottom_forcing/ btfname
#endif
#if defined BULK_FLUX && !defined ANA_ABL_LSDATA && !defined ONLINE
      namelist /croco_bulk_forcing/ bulkname
#endif
#if (  defined TCLIMATOLOGY  && \
      !defined ANA_TCLIMA) || \
      (defined ZCLIMATOLOGY&&\
      !defined ANA_SSH) || \
      (defined M2CLIMATOLOGY&&\
      !defined ANA_M2CLIMA) || \
      (defined M3CLIMATOLOGY&&\
      !defined ANA_M3CLIMA)
      namelist /croco_climatology/ clmname
#endif
#if !defined ANA_BRY && defined FRC_BRY
      namelist /croco_boundary/ bry_file
#endif
#if defined WKB_WWAVE && !defined ANA_BRY_WKB
      namelist /croco_wkb_boundary/ brywkb_file
#endif
#ifdef WKB_WWAVE
      namelist /croco_wkb_wwave/ wkb_amp, wkb_ang, wkb_prd, wkb_tide, wkb_btg, wkb_gam
#  ifdef WAVE_ROLLER
      namelist /croco_wkb_roller/ wkb_rsb, wkb_roller
#  endif
#endif
#ifdef WAVE_MAKER
      namelist /croco_wave_maker/ wmaker_amp, wmaker_prd, wmaker_dir, wmaker_dsp, wmaker_fsp, &
                                  wmaker_wf1, wmaker_wf2, wmaker_wa1, wmaker_wa2
#endif
#ifdef AVERAGES
      namelist /croco_averages/ ntsavg, navg, nrpfavg, avgname
#endif
#if defined OUTPUTS_SURFACE && !defined XIOS
      namelist /croco_surf/ ldefsurf, nwrtsurf, nrpfsurf, surfname
#  ifdef AVERAGES
      namelist /croco_surf_avg/ ldefsurf_avg, ntssurf_avg, nwrtsurf_avg, &
         nrpfsurf_avg, surfname_avg
#  endif
#endif
#if defined ABL1D && !defined XIOS
      namelist /croco_abl/ ldefablhis, nwrtablhis, nrpfablhis, ablname
#  ifdef AVERAGES
      namelist /croco_abl_averages/ ldefablavg, ntsablavg, nwrtablavg, &
         nrpfablavg, ablname_avg
#  endif
#endif

#if defined DIAGNOSTICS_TS
      namelist /croco_diagnostics_ts/ ldefdia, nwrtdia, nrpfdia, dianame
#  ifdef AVERAGES
      namelist /croco_diag_avg/ ldefdia_avg, ntsdia_avg, nwrtdia_avg, &
         nrpfdia_avg, dianame_avg
#  endif
#  if defined DIAGNOSTICS_TS_MLD
      namelist /croco_diag_mld/ mld_crit_type, mld_crit_turb, mld_crit_dens, &
              mld_crit_temp, & 
              mld_depth_ref_turb, mld_depth_ref_dens, mld_depth_ref_temp
#  endif
#endif
#if defined DIAGNOSTICS_UV
      namelist /croco_diagnosticsM/ ldefdiaM, nwrtdiaM, nrpfdiaM, dianameM
#  ifdef AVERAGES
      namelist /croco_diagM_avg/ ldefdiaM_avg, ntsdiaM_avg, nwrtdiaM_avg, &
         nrpfdiaM_avg, dianameM_avg
#  endif
#endif
#ifdef DIAGNOSTICS_VRT
      namelist /croco_diags_vrt/ ldefdiags_vrt, nwrtdiags_vrt, nrpfdiags_vrt, &
         diags_vrtname
#  ifdef AVERAGES
      namelist /croco_diags_vrt_avg/ ldefdiags_vrt_avg, ntsdiags_vrt_avg, &
         nwrtdiags_vrt_avg, nrpfdiags_vrt_avg, diags_vrtname_avg
#  endif
#endif
#ifdef DIAGNOSTICS_KE
      namelist /croco_diags_ek/ ldefdiags_ek, nwrtdiags_ek, nrpfdiags_ek, &
         diags_ekname
#  ifdef AVERAGES
      namelist /croco_diags_ek_avg/ ldefdiags_ek_avg, ntsdiags_ek_avg, &
         nwrtdiags_ek_avg, nrpfdiags_ek_avg, diags_ekname_avg
#  endif
#endif
#ifdef DIAGNOSTICS_PV
      namelist /croco_diags_pv/ ldefdiags_pv, nwrtdiags_pv, nrpfdiags_pv, &
         diags_pvname
#  ifdef AVERAGES
      namelist /croco_diags_pv_avg/ ldefdiags_pv_avg, ntsdiags_pv_avg, &
         nwrtdiags_pv_avg, nrpfdiags_pv_avg, diags_pvname_avg
#  endif
#endif
#if defined DIAGNOSTICS_EDDY && !defined XIOS
#  ifdef AVERAGES
      namelist /croco_diags_eddy_avg/ ldefdiags_eddy_avg, ntsdiags_eddy_avg, &
         nwrtdiags_eddy_avg, nrpfdiags_eddy_avg, diags_eddyname_avg
#  endif
#endif
#ifdef DIAGNOSTICS_BIO
      namelist /croco_diagnostics_bio/ ldefdiabio, nwrtdiabio, nrpfdiabio, dianamebio
#  ifdef AVERAGES
      namelist /croco_diagbio_avg/ ldefdiabio_avg, ntsdiabio_avg, nwrtdiabio_avg, &
         nrpfdiabio_avg, dianamebio_avg
#  endif
#endif
#ifdef STATIONS
      namelist /croco_stations/ ldefsta, nsta, nrpfsta, staposname, staname
#endif
      namelist /croco_primary_history_fields/ out_his_zeta, out_his_ubar, out_his_vbar
#ifdef SOLVE3D
      namelist /croco_primary_history_3d_fields/ out_his_u, out_his_v
# ifdef TRACERS
      namelist /croco_primary_history_tracer_fields/ out_his_tracer
# endif
#endif
#ifdef AVERAGES
      namelist /croco_primary_average_fields/ out_avg_zeta, out_avg_ubar, out_avg_vbar
# ifdef SOLVE3D
      namelist /croco_primary_3d_average_fields/ out_avg_u, out_avg_v
#  ifdef TRACERS
      namelist /croco_primary_tracer_average_fields/ out_avg_tracer
#  endif
# endif
#endif
#ifdef DIAGNOSTICS_TS
# ifdef TRACERS
      namelist /croco_diag3D_history_fields/ out_his_dia3D_tracer
#  ifdef DIAGNOSTICS_TS_MLD
      namelist /croco_diag2D_history_fields/ &
              out_his_dia2D_tracer, & 
              out_his_dia2D_mld_turb,out_his_dia2D_mld_dens, &
              out_his_dia2D_mld_temp
#  endif
# endif
# if defined AVERAGES && defined TRACERS
      namelist /croco_diag3D_average_fields/ out_avg_dia3D_tracer
#  ifdef DIAGNOSTICS_TS_MLD
      namelist /croco_diag2D_average_fields/ &
              out_avg_dia2D_tracer, & 
              out_avg_dia2D_mld_turb,out_avg_dia2D_mld_dens, &
              out_avg_dia2D_mld_temp
#  endif
# endif
#endif
#ifdef DIAGNOSTICS_UV
      namelist /croco_diagM_history_fields/ out_his_diagM_u, out_his_diagM_v
# ifdef AVERAGES
      namelist /croco_diagM_average_fields/ out_avg_diagM_u, out_avg_diagM_v
# endif
#endif
#ifdef DIAGNOSTICS_VRT
      namelist /croco_diags_vrt_history_fields/ out_his_diags_vrt
# ifdef AVERAGES
      namelist /croco_diags_vrt_average_fields/ out_avg_diags_vrt
# endif
#endif
#ifdef DIAGNOSTICS_KE
      namelist /croco_diags_ek_history_fields/ out_his_diags_ek
# ifdef AVERAGES
      namelist /croco_diags_ek_average_fields/ out_avg_diags_ek
# endif
#endif
#if defined DIAGNOSTICS_PV && defined TRACERS
      namelist /croco_diags_pv_history_fields/ out_his_diags_pv_tracer
# ifdef AVERAGES
      namelist /croco_diags_pv_average_fields/ out_avg_diags_pv_tracer
# endif
#endif
#if defined DIAGNOSTICS_EDDY && !defined XIOS
# ifdef AVERAGES
      namelist /croco_diags_eddy_average_fields/ out_avg_diags_eddy
# endif
#endif
#if defined DIAGNOSTICS_BIO && !defined BLOOM
      namelist /croco_diagbioFlux_history_fields/ &
         out_his_diagbioFlux, out_his_diagbioVSink
# if (defined BIO_NChlPZD && defined OXYGEN) || defined BIO_BioEBUS
      namelist /croco_diagbioGasExc_history_fields/ out_his_diagbioGasExc
# endif
# ifdef AVERAGES
      namelist /croco_diagbioFlux_average_fields/ &
         out_avg_diagbioFlux, out_avg_diagbioVSink
#  if (defined BIO_NChlPZD && defined OXYGEN) || defined BIO_BioEBUS
      namelist /croco_diagbioGasExc_average_fields/ out_avg_diagbioGasExc
#  endif
# endif
#endif
#ifdef STOGEN
      namelist /croco_stochastic_history_fields/ out_his_xi2d, out_his_xi3d
#endif
#if defined SOLVE3D && defined GLS_MIXING
      namelist /croco_gls_history_fields/ out_his_tke, out_his_gls, out_his_lscale
#endif
#if defined AVERAGES && defined SOLVE3D && defined GLS_MIXING
      namelist /croco_gls_averages_fields/ out_avg_tke, out_avg_gls, out_avg_lscale
#endif
#if defined ABL1D && !defined XIOS
      namelist /croco_abl_history_fields/ &
         out_his_abl_pu_dta, out_his_abl_pv_dta, out_his_abl_pt_dta, &
         out_his_abl_pq_dta, out_his_abl_pgu_dta, out_his_abl_pgv_dta, &
         out_his_abl_u_abl, out_his_abl_v_abl, out_his_abl_t_abl, out_his_abl_q_abl, &
         out_his_abl_tke_abl, out_his_abl_mxlm_abl, out_his_abl_mxld_abl, &
         out_his_abl_avm_abl, out_his_abl_avt_abl, out_his_abl_ablh_abl, &
         out_his_abl_zr_abl, out_his_abl_zw_abl, out_his_abl_Hzr_abl, out_his_abl_Hzw_abl
# ifdef AVERAGES
      namelist /croco_abl_averages_fields/ &
         out_avg_abl_pu_dta, out_avg_abl_pv_dta, out_avg_abl_pt_dta, &
         out_avg_abl_pq_dta, out_avg_abl_pgu_dta, out_avg_abl_pgv_dta, &
         out_avg_abl_u_abl, out_avg_abl_v_abl, out_avg_abl_t_abl, out_avg_abl_q_abl, &
         out_avg_abl_tke_abl, out_avg_abl_mxlm_abl, out_avg_abl_mxld_abl, &
         out_avg_abl_avm_abl, out_avg_abl_avt_abl, out_avg_abl_ablh_abl, &
         out_avg_abl_zr_abl, out_avg_abl_zw_abl, out_avg_abl_Hzr_abl, out_avg_abl_Hzw_abl
# endif
#endif
#if defined OUTPUTS_SURFACE && !defined XIOS
      namelist /croco_surf_history_fields/ out_his_surf
# ifdef AVERAGES
      namelist /croco_surf_average_fields/ out_avg_surf
# endif
#endif
      namelist /croco_auxiliary_history_fields/ &
         out_his_bostr, out_his_bustr, out_his_bvstr, out_his_wstr, out_his_ustr, out_his_vstr
# ifdef SOLVE3D
      namelist /croco_auxiliary_history_3d_fields/ &
         out_his_rho, out_his_omega, out_his_w, out_his_akv, &
         out_his_z_r, out_his_z_w
# endif
# if defined SOLVE3D && defined TEMPERATURE
      namelist /croco_temperature_history_fields/ out_his_akt, out_his_shflx, out_his_shflx_rsw
# endif
# if defined SOLVE3D && defined SALINITY
      namelist /croco_salinity_history_fields/ out_his_aks, out_his_swflx
# endif
# if defined SOLVE3D && defined BULK_FLUX
      namelist /croco_bulk_flux_history_fields/ out_his_shflx_rlw, out_his_shflx_lat, out_his_shflx_sen
# endif
# if defined SOLVE3D && defined BHFLUX
      namelist /croco_bhflux_history_fields/ out_his_bhflx
# endif
# if defined SOLVE3D && defined BWFLUX && defined SALINITY
      namelist /croco_bwflux_history_fields/ out_his_bwflx
# endif
# if defined SOLVE3D && \
      (defined ANA_VMIX||defined LMD_MIXING||\
      defined LMD_SKPP||defined LMD_BKPP||\
      defined GLS_MIXING)
      namelist /croco_bvf_history_fields/ out_his_bvf
# endif
# if defined SOLVE3D && (defined LMD_SKPP || defined GLS_MIXING)
      namelist /croco_hbl_history_fields/ out_his_hbl
# endif
# if defined SOLVE3D && defined LMD_BKPP
      namelist /croco_lmd_bkpp_history_fields/ out_his_hbbl
# endif
# if defined SOLVE3D && defined VIS_COEF_3D
      namelist /croco_vis_coef_history_fields/ out_his_visc3d
# endif
# if defined SOLVE3D && defined DIF_COEF_3D
      namelist /croco_dif_coef_history_fields/ out_his_diff3d
# endif
# if defined SOLVE3D && defined BIOLOGY && !defined PISCES
      namelist /croco_biology_history_fields/ out_his_hel
# endif
# if defined SOLVE3D && defined BIO_NChlPZD
      namelist /croco_bio_nchlpzd_history_fields/ out_his_chc, out_his_u10, out_his_kvo2, out_his_o2sat
# endif
# if defined SOLVE3D && defined BIO_BioEBUS
      namelist /croco_bio_bioebus_history_fields/ out_his_aou, out_his_wind10
# endif
# if defined SOLVE3D && defined MORPHODYN
      namelist /croco_morphodyn_history_fields/ out_his_hm
# endif
# ifdef AVERAGES
      namelist /croco_auxiliary_averages_fields/ &
         out_avg_bostr, out_avg_bustr, out_avg_bvstr, out_avg_wstr, out_avg_ustr, out_avg_vstr
# endif
# if defined AVERAGES && defined SOLVE3D
      namelist /croco_auxiliary_averages_3d_fields/ &
         out_avg_rho, out_avg_omega, out_avg_w, out_avg_akv, &
         out_avg_z_r, out_avg_z_w
# endif
# if defined AVERAGES && defined SOLVE3D && defined TEMPERATURE
      namelist /croco_temperature_averages_fields/ out_avg_akt, out_avg_shflx, out_avg_shflx_rsw
# endif
# if defined AVERAGES && defined SOLVE3D && defined SALINITY
      namelist /croco_salinity_averages_fields/ out_avg_aks, out_avg_swflx
# endif
# if defined AVERAGES && defined SOLVE3D && defined BULK_FLUX
      namelist /croco_bulk_flux_averages_fields/ out_avg_shflx_rlw, out_avg_shflx_lat, out_avg_shflx_sen
# endif
# if defined AVERAGES && defined SOLVE3D && defined BHFLUX
      namelist /croco_bhflux_averages_fields/ out_avg_bhflx
# endif
# if defined AVERAGES && defined SOLVE3D && defined BWFLUX && defined SALINITY
      namelist /croco_bwflux_averages_fields/ out_avg_bwflx
# endif
# if defined AVERAGES && defined SOLVE3D && \
      (defined ANA_VMIX||defined LMD_MIXING||\
      defined LMD_SKPP||defined LMD_BKPP||\
      defined GLS_MIXING)
      namelist /croco_bvf_averages_fields/ out_avg_bvf
# endif
# if defined AVERAGES && defined SOLVE3D && \
      (defined LMD_SKPP||defined GLS_MIXING)
      namelist /croco_hbl_averages_fields/ out_avg_hbl
# endif
# if defined AVERAGES && defined SOLVE3D && defined LMD_BKPP
      namelist /croco_lmd_bkpp_averages_fields/ out_avg_hbbl
# endif
# if defined AVERAGES && defined SOLVE3D && defined VIS_COEF_3D
      namelist /croco_vis_coef_averages_fields/ out_avg_visc3d
# endif
# if defined AVERAGES && defined SOLVE3D && defined DIF_COEF_3D
      namelist /croco_dif_coef_averages_fields/ out_avg_diff3d
# endif
# if defined AVERAGES && defined SOLVE3D && defined BIOLOGY && !defined PISCES
      namelist /croco_biology_averages_fields/ out_avg_hel
# endif
# if defined AVERAGES && defined SOLVE3D && defined BIO_NChlPZD
      namelist /croco_bio_nchlpzd_averages_fields/ out_avg_chc, out_avg_u10, out_avg_kvo2, out_avg_o2sat
# endif
# if defined AVERAGES && defined SOLVE3D && defined BIO_BioEBUS
      namelist /croco_bio_bioebus_averages_fields/ out_avg_aou, out_avg_wind10
# endif
# if defined AVERAGES && defined SOLVE3D && defined MORPHODYN
      namelist /croco_morphodyn_averages_fields/ out_avg_hm
# endif
#ifdef STATIONS
      namelist /croco_station_fields/ sta_grd, sta_temp, sta_salt, &
         sta_rho, sta_vel
#endif
#if defined SOLVE3D && defined SEDIMENT
      namelist /croco_sediment_history_fields/ &
         out_his_sed_athk, out_his_sed_bthk, out_his_sed_bpor
      namelist /croco_sediment_bfra_history_fields/ out_his_sed_bfra
# ifdef SUSPLOAD
      namelist /croco_sediment_suspload_history_fields/ &
         out_his_sed_dflx, out_his_sed_eflx
# endif
# ifdef BEDLOAD
      namelist /croco_sediment_bedload_history_fields/ &
         out_his_sed_bdlu, out_his_sed_bdlv
# endif
# if defined MIXED_BED || defined COHESIVE_BED
      namelist /croco_sediment_cohesive_history_fields/ out_his_sed_btcr
# endif
#endif
#ifdef BBL
      namelist /croco_bbl_history_fields/ &
         out_his_abed, out_his_hripple, out_his_lripple, out_his_zbnot, out_his_zbapp, &
         out_his_bostrw
#endif
#ifdef MRL_WCI
      namelist /croco_wci_history_fields/ out_his_sup, out_his_ust2d, out_his_vst2d
# ifdef SOLVE3D
      namelist /croco_wci_history_3d_fields/ &
         out_his_ust, out_his_vst, out_his_wst, out_his_akb, out_his_akw, out_his_kvf, &
         out_his_calp, out_his_kaps
# endif
# ifdef AVERAGES
      namelist /croco_wci_average_fields/ out_avg_sup, out_avg_ust2d, out_avg_vst2d
#  ifdef SOLVE3D
      namelist /croco_wci_average_3d_fields/ &
         out_avg_ust, out_avg_vst, out_avg_wst, out_avg_akb, out_avg_akw, out_avg_kvf, &
         out_avg_calp, out_avg_kaps
#  endif
# endif
#endif
#if defined MRL_WCI || defined OW_COUPLING
      namelist /croco_wave_history_fields/ &
         out_his_hrm, out_his_frq, out_his_action, out_his_k_xi, out_his_k_eta, &
         out_his_eps_b, out_his_eps_d, out_his_erol, out_his_eps_r
# ifdef AVERAGES
      namelist /croco_wave_average_fields/ &
         out_avg_hrm, out_avg_frq, out_avg_action, out_avg_k_xi, out_avg_k_eta, &
         out_avg_eps_b, out_avg_eps_d, out_avg_erol, out_avg_eps_r
# endif
#endif
#ifdef ONLINE
      namelist /croco_online/ yearnum, monthnum, recordsperday, &
         yearend, monthend, pathbulk
#endif
#if defined WAVE_OFFLINE && defined MUSTANG
      namelist /croco_wave_offline/ wave_file
#endif
#if defined BIOLOGY && defined PISCES
      namelist /croco_biology/ bioname
#endif
#ifdef BODYFORCE
      namelist /croco_bodyforce/ levsfrc, levbfrc
#endif
#if !defined NONLIN_EOS
      namelist /croco_lin_eos/ R0, T0, S0, Tcoef, Scoef
#endif
#if defined ABL1D && defined ABL_NUDGING && defined ABL_NUDGING_TRA
      namelist /croco_abl_nudg_tra/ ltra_min, ltra_max
#endif
#if defined ABL1D && defined ABL_NUDGING && defined ABL_NUDGING_DYN
      namelist /croco_abl_nudg_dyn/ ldyn_min, ldyn_max
#endif
#ifdef SEDIMENT
      namelist /croco_sediments/ sedname
#endif
#ifdef MUSTANG
      namelist /croco_sediments_mustang/ sedname_must
#endif
#ifdef SUBSTANCE
      namelist /croco_substance/ subsfilename
#endif
#ifdef BLOOM
      namelist /croco_bloom/ bloomfilename
#  ifdef DIAGNOSTICS_BIO
      namelist /croco_bloom_diag/ bloomdiagfilename
#  endif
#endif
#if defined BIOLink && defined BIOLink_PAR_eval && !defined DIAGNOSTICS_BIO
      namelist /croco_BIOLink_par_history_fields/ out_his_Biolinkpar
#endif
#ifdef OBSTRUCTION
      namelist /croco_obstruction/ obstname
#endif
#ifdef LAGRANGIAN
      namelist /croco_lagrangian/ lagrangianname
#endif
#ifdef FOIL
      namelist /croco_foil/ foilname
#endif
#ifdef ASSIMILATION
      namelist /croco_assimilation/ aparnam, assname
#endif
      namelist /croco_rho0/ rho0
      namelist /croco_bottom_drag/ rdrg, rdrg2, Zobt, Cdb_min, Cdb_max
      namelist /croco_gamma2/ gamma2
      namelist /croco_lateral_visc/ visc2, visc4
#ifdef SOLVE3D
#  ifdef TRACERS
      namelist /croco_tracer_diff2/ tnu2
      namelist /croco_tracer_diff4/ tnu4
#  endif
#  if !defined LMD_MIXING && !defined GLS_MIXING
      namelist /croco_vertical_mixing/ Akv_bak, Akt_bak
#  endif
#endif
#if defined ANA_PSOURCE
# if defined PSOURCE || defined PSOURCE_MASS || defined PSOURCE_NCFILE
      namelist /croco_psource/ psource_Nsrc
#  if defined PSOURCE_NCFILE
      namelist /croco_psource_ncfile_data/ psource_Isrc, psource_Jsrc, psource_Dsrc, &
         psource_qbarname, psource_qbardir
#  else
      namelist /croco_psource_data/ psource_Isrc, psource_Jsrc, psource_Dsrc, psource_Qbar
#  endif
#  if defined TRACERS
      namelist /croco_psource_tracer/ psource_Lsrc, psource_Tsrc0
#  endif
# endif
#endif
      ierr = 0

      ! Allocate all NT-sized arrays before any namelist read.
#ifdef SOLVE3D
# ifdef TRACERS
      if (.not. allocated(tnu2)) then; allocate (tnu2(NT)); tnu2 = 0.0; end if
      if (.not. allocated(tnu4)) then; allocate (tnu4(NT)); tnu4 = 0.0; end if
#  if !defined LMD_MIXING
      if (.not. allocated(Akt_bak)) then; allocate (Akt_bak(NT)); Akt_bak = 1.e-6; end if
#  endif
      if (.not. allocated(out_his_tracer)) then; allocate (out_his_tracer(NT)); out_his_tracer = .true.; end if
#  if defined AVERAGES
      if (.not. allocated(out_avg_tracer)) then; allocate (out_avg_tracer(NT)); out_avg_tracer = .true.; end if
#  endif
#  ifdef DIAGNOSTICS_TS
      if (.not. allocated(out_his_dia3D_tracer)) then; allocate (out_his_dia3D_tracer(NT)); out_his_dia3D_tracer = .true.; end if
#   ifdef DIAGNOSTICS_TS_MLD
      if (.not. allocated(out_his_dia2D_tracer)) then; allocate (out_his_dia2D_tracer(NT)); out_his_dia2D_tracer = .true.; end if
#   endif
#   ifdef AVERAGES
      if (.not. allocated(out_avg_dia3D_tracer)) then; allocate (out_avg_dia3D_tracer(NT)); out_avg_dia3D_tracer = .true.; end if
#    ifdef DIAGNOSTICS_TS_MLD
      if (.not. allocated(out_avg_dia2D_tracer)) then; allocate (out_avg_dia2D_tracer(NT)); out_avg_dia2D_tracer = .true.; end if
#    endif
#   endif
#  endif
#  ifdef DIAGNOSTICS_PV
      if (.not. allocated(out_his_diags_pv_tracer)) then
         allocate (out_his_diags_pv_tracer(NT)); out_his_diags_pv_tracer = .true.
      end if
#   ifdef AVERAGES
      if (.not. allocated(out_avg_diags_pv_tracer)) then
         allocate (out_avg_diags_pv_tracer(NT)); out_avg_diags_pv_tracer = .true.
      end if
#   endif
#  endif
# endif
#endif
#if defined DIAGNOSTICS_BIO && !defined BLOOM
      if (.not. allocated(out_his_diagbioFlux)) then
         allocate (out_his_diagbioFlux(NumFluxTerms)); out_his_diagbioFlux = .true.
      end if
      if (.not. allocated(out_his_diagbioVSink)) then
         allocate (out_his_diagbioVSink(NumVSinkTerms)); out_his_diagbioVSink = .true.
      end if
# if (defined BIO_NChlPZD && defined OXYGEN) || defined BIO_BioEBUS
      if (.not. allocated(out_his_diagbioGasExc)) then
         allocate (out_his_diagbioGasExc(NumGasExcTerms)); out_his_diagbioGasExc = .true.
      end if
# endif
# ifdef AVERAGES
      if (.not. allocated(out_avg_diagbioFlux)) then
         allocate (out_avg_diagbioFlux(NumFluxTerms)); out_avg_diagbioFlux = .true.
      end if
      if (.not. allocated(out_avg_diagbioVSink)) then
         allocate (out_avg_diagbioVSink(NumVSinkTerms)); out_avg_diagbioVSink = .true.
      end if
#  if (defined BIO_NChlPZD && defined OXYGEN) || defined BIO_BioEBUS
      if (.not. allocated(out_avg_diagbioGasExc)) then
         allocate (out_avg_diagbioGasExc(NumGasExcTerms)); out_avg_diagbioGasExc = .true.
      end if
#  endif
# endif
#endif
#if defined SOLVE3D && defined SEDIMENT
      if (.not. allocated(out_his_sed_bfra)) then
         allocate (out_his_sed_bfra(NST)); out_his_sed_bfra = .true.
      end if
# ifdef SUSPLOAD
      if (.not. allocated(out_his_sed_dflx)) then
         allocate (out_his_sed_dflx(NST)); out_his_sed_dflx = .true.
      end if
      if (.not. allocated(out_his_sed_eflx)) then
         allocate (out_his_sed_eflx(NST)); out_his_sed_eflx = .true.
      end if
# endif
# ifdef BEDLOAD
      if (.not. allocated(out_his_sed_bdlu)) then
         allocate (out_his_sed_bdlu(NST)); out_his_sed_bdlu = .true.
      end if
      if (.not. allocated(out_his_sed_bdlv)) then
         allocate (out_his_sed_bdlv(NST)); out_his_sed_bdlv = .true.
      end if
# endif
#endif

      MPI_master_only write (stdout, *) '*** READING NAMELIST ***'

      ! Open the namelist file; stop with a clear error if absent.
      ! newunit= lets the compiler pick a free unit number automatically.
      ! open (newunit=nmlunit, file=trim(fname_nml), status='old', &
      !       action='read', iostat=ios)
      ! AGRIF conv incompatibility with newunit for now...
      ! TODO, update AGRIF conv
      nmlunit = 10
      open (unit=nmlunit, file=trim(fname_nml), status='old', &
            action='read', iostat=ios)
      if (ios /= 0) then
         MPI_master_only write (stdout, '(3a)') &
            'Error - namelist file not found: "', trim(fname_nml), '".'
         ierr = ierr + 1
         return
      end if

      ! ----------------------------------------------------------------
      ! Phase 1 – read all sections
      ! Both presence errors (mandatory section absent) and parse errors
      ! (malformed section) are accumulated in ierr and do NOT stop the
      ! loop: a rewind(nmlunit) always follows a read (success or
      ! failure), so every subsequent section is read from a clean file
      ! position regardless of earlier failures. This lets one run
      ! report every broken/missing section at once instead of only the
      ! first. The file is closed once, at the end of this phase.
      ! ----------------------------------------------------------------

      ! --- croco_testcase (optional) ---
      call check_nml_presence(nmlunit, "croco_testcase", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_testcase, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_testcase (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_testcase)
            ierr = ierr + 1
         end if
      end if

      ! --- croco_title (optional) ---
      call check_nml_presence(nmlunit, "croco_title", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_title, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_title (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_title)
            ierr = ierr + 1
         end if
      end if

      ! --- croco_time_stepping (mandatory) ---
      call check_nml_presence(nmlunit, "croco_time_stepping", .true., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_time_stepping, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_time_stepping (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_time_stepping)
            ierr = ierr + 1
         end if
      end if

#ifdef NBQ
      ! --- croco_time_stepping_nbq (mandatory if NBQ) ---
      call check_nml_presence(nmlunit, "croco_time_stepping_nbq", .true., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_time_stepping_nbq, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_time_stepping_nbq (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_time_stepping_nbq)
            ierr = ierr + 1
         end if
      end if
#endif /* NBQ */

      ! --- croco_calendar (mandatory) ---
      call check_nml_presence(nmlunit, "croco_calendar", .true., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_calendar, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_calendar (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_calendar)
            ierr = ierr + 1
         end if
      end if

#ifdef SOLVE3D
      ! --- croco_s_coord (optional if SOLVE3D) ---
      call check_nml_presence(nmlunit, "croco_s_coord", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_s_coord, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_s_coord (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_s_coord)
            ierr = ierr + 1
         end if
      end if
#endif /* SOLVE3D */

      ! --- croco_history (optional) ---
      call check_nml_presence(nmlunit, "croco_history", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_history, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_history (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_history)
            ierr = ierr + 1
         end if
      end if

      ! --- croco_initial (optional) ---
      call check_nml_presence(nmlunit, "croco_initial", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_initial, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_initial (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_initial)
            ierr = ierr + 1
         end if
      end if

      ! --- croco_restart (optional) ---
      call check_nml_presence(nmlunit, "croco_restart", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_restart, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_restart (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_restart)
            ierr = ierr + 1
         end if
      end if

#ifndef ANA_GRID
      ! --- croco_grid (optional) ---
      call check_nml_presence(nmlunit, "croco_grid", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_grid, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_grid (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_grid)
            ierr = ierr + 1
         end if
      end if
#endif /* ANA_GRID */

      if (use_frcname) then
         ! --- croco_forcing (optional) ---
         call check_nml_presence(nmlunit, "croco_forcing", .false., found, ierr)
         if (found) then
            read (nmlunit, nml=croco_forcing, iostat=ios, iomsg=iomsg); rewind (nmlunit)
            if (ios /= 0) then
               call fatal_nml_error("croco_forcing (parse error)", nmlunit, ios, iomsg)
               MPI_master_only WRITE (stdout, nml=croco_forcing)
               ierr = ierr + 1
            end if
         end if
      end if

#if defined SPONGE && !defined SPONGE_GRID
      ! --- croco_sponge (optional) ---
      call check_nml_presence(nmlunit, "croco_sponge", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_sponge, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_sponge (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_sponge)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef WET_DRY
      ! --- croco_wetdry (optional) ---
      call check_nml_presence(nmlunit, "croco_wetdry", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wetdry, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wetdry (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wetdry)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined MRL_WCI && defined WAVE_DRY
      ! --- croco_wavedry (optional) ---
      call check_nml_presence(nmlunit, "croco_wavedry", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wavedry, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wavedry (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wavedry)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined T_FRC_BRY     || defined M2_FRC_BRY    || \
      defined M3_FRC_BRY||defined Z_FRC_BRY||\
      defined W_FRC_BRY||defined NBQ_FRC_BRY||\
      defined TCLIMATOLOGY||defined M2CLIMATOLOGY||\
      defined M3CLIMATOLOGY||defined ZCLIMATOLOGY||\
      defined WCLIMATOLOGY||defined NBQCLIMATOLOGY
      ! --- croco_nudging (optional) ---
      call check_nml_presence(nmlunit, "croco_nudging", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_nudging, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_nudging (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_nudging)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined BHFLUX || (defined BWFLUX && defined SALINITY)
      ! --- croco_bottom_forcing (optional) ---
      call check_nml_presence(nmlunit, "croco_bottom_forcing", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bottom_forcing, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_bottom_forcing (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bottom_forcing)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined BULK_FLUX && !defined ANA_ABL_LSDATA && !defined ONLINE
      ! --- croco_bulk_forcing (optional) ---
      call check_nml_presence(nmlunit, "croco_bulk_forcing", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bulk_forcing, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_bulk_forcing (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bulk_forcing)
            ierr = ierr + 1
         end if
      end if
#endif

#if (  defined TCLIMATOLOGY  && \
      !defined ANA_TCLIMA) || \
      (defined ZCLIMATOLOGY&&\
      !defined ANA_SSH) || \
      (defined M2CLIMATOLOGY&&\
      !defined ANA_M2CLIMA) || \
      (defined M3CLIMATOLOGY&&\
      !defined ANA_M3CLIMA)
      ! --- croco_climatology (optional) ---
      call check_nml_presence(nmlunit, "croco_climatology", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_climatology, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_climatology (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_climatology)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined WAVE_OFFLINE && (defined MUSTANG || defined BBL || defined MRL_WCI)
      ! --- croco_wave_offline (optional) ---
      call check_nml_presence(nmlunit, "croco_wave_offline", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wave_offline, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wave_offline (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wave_offline)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined BIOLOGY && defined PISCES
      ! --- croco_biology (optional) ---
      call check_nml_presence(nmlunit, "croco_biology", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_biology, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_biology (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_biology)
            ierr = ierr + 1
         end if
      end if
#endif

#if !defined ANA_BRY && defined FRC_BRY
      ! --- croco_boundary (optional) ---
      call check_nml_presence(nmlunit, "croco_boundary", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_boundary, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_boundary (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_boundary)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined WKB_WWAVE && !defined ANA_BRY_WKB
      ! --- croco_wkb_boundary (optional) ---
      call check_nml_presence(nmlunit, "croco_wkb_boundary", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wkb_boundary, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wkb_boundary (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wkb_boundary)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef WKB_WWAVE
      ! --- croco_wkb_wwave (optional) ---
      call check_nml_presence(nmlunit, "croco_wkb_wwave", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wkb_wwave, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wkb_wwave (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wkb_wwave)
            ierr = ierr + 1
         end if
      end if
#  ifdef WAVE_ROLLER
      ! --- croco_wkb_roller (optional) ---
      call check_nml_presence(nmlunit, "croco_wkb_roller", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wkb_roller, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wkb_roller (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wkb_roller)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif

#ifdef WAVE_MAKER
      ! --- croco_wave_maker (optional) ---
      call check_nml_presence(nmlunit, "croco_wave_maker", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wave_maker, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wave_maker (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wave_maker)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef AVERAGES
      ! --- croco_averages (optional) ---
      call check_nml_presence(nmlunit, "croco_averages", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_averages, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_averages (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_averages)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined OUTPUTS_SURFACE && !defined XIOS
      ! --- croco_surf (optional) ---
      call check_nml_presence(nmlunit, "croco_surf", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_surf, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_surf (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_surf)
            ierr = ierr + 1
         end if
      end if
#  ifdef AVERAGES
      ! --- croco_surf_avg (optional) ---
      call check_nml_presence(nmlunit, "croco_surf_avg", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_surf_avg, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_surf_avg (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_surf_avg)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif

#if defined ABL1D && !defined XIOS
      ! --- croco_abl (optional) ---
      call check_nml_presence(nmlunit, "croco_abl", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_abl, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_abl (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_abl)
            ierr = ierr + 1
         end if
      end if
#  ifdef AVERAGES
      ! --- croco_abl_averages (optional) ---
      call check_nml_presence(nmlunit, "croco_abl_averages", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_abl_averages, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_abl_averages (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_abl_averages)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif

      ! --- croco_logfile (optional) ---
#ifdef LOGFILE
      call check_nml_presence(nmlunit, "croco_logfile", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_logfile, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_logfile (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_logfile)
            ierr = ierr + 1
         end if
      end if
#endif /* LOGFILE */

#if defined DIAGNOSTICS_TS
      ! --- croco_diagnostics_ts (optional) ---
      call check_nml_presence(nmlunit, "croco_diagnostics_ts", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagnostics_ts, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagnostics_ts (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagnostics_ts)
            ierr = ierr + 1
         end if
      end if
#  ifdef AVERAGES
      ! --- croco_diag_avg (optional) ---
      call check_nml_presence(nmlunit, "croco_diag_avg", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diag_avg, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diag_avg (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diag_avg)
            ierr = ierr + 1
         end if
      end if
#  endif
#  if defined DIAGNOSTICS_TS_MLD
      ! --- croco_diag_mld (optional) ---
      call check_nml_presence(nmlunit, "croco_diag_mld", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diag_mld, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diag_mld (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diag_mld)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif
#if defined DIAGNOSTICS_UV
      ! --- croco_diagnosticsM (optional) ---
      call check_nml_presence(nmlunit, "croco_diagnosticsM", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagnosticsM, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagnosticsM (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagnosticsM)
            ierr = ierr + 1
         end if
      end if
#  ifdef AVERAGES
      ! --- croco_diagM_avg (optional) ---
      call check_nml_presence(nmlunit, "croco_diagM_avg", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagM_avg, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagM_avg (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagM_avg)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif
#ifdef DIAGNOSTICS_VRT
      ! --- croco_diags_vrt (optional) ---
      call check_nml_presence(nmlunit, "croco_diags_vrt", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_vrt, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_vrt (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_vrt)
            ierr = ierr + 1
         end if
      end if
#  ifdef AVERAGES
      ! --- croco_diags_vrt_avg (optional) ---
      call check_nml_presence(nmlunit, "croco_diags_vrt_avg", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_vrt_avg, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_vrt_avg (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_vrt_avg)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif
#ifdef DIAGNOSTICS_KE
      ! --- croco_diags_ek (optional) ---
      call check_nml_presence(nmlunit, "croco_diags_ek", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_ek, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_ek (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_ek)
            ierr = ierr + 1
         end if
      end if
#  ifdef AVERAGES
      ! --- croco_diags_ek_avg (optional) ---
      call check_nml_presence(nmlunit, "croco_diags_ek_avg", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_ek_avg, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_ek_avg (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_ek_avg)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif
#ifdef DIAGNOSTICS_PV
      ! --- croco_diags_pv (optional) ---
      call check_nml_presence(nmlunit, "croco_diags_pv", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_pv, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_pv (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_pv)
            ierr = ierr + 1
         end if
      end if
#  ifdef AVERAGES
      ! --- croco_diags_pv_avg (optional) ---
      call check_nml_presence(nmlunit, "croco_diags_pv_avg", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_pv_avg, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_pv_avg (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_pv_avg)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif
#if defined DIAGNOSTICS_EDDY && !defined XIOS
#  ifdef AVERAGES
      ! --- croco_diags_eddy_avg (optional) ---
      call check_nml_presence(nmlunit, "croco_diags_eddy_avg", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_eddy_avg, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_eddy_avg (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_eddy_avg)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif
#ifdef DIAGNOSTICS_BIO
      ! --- croco_diagnostics_bio (optional) ---
      call check_nml_presence(nmlunit, "croco_diagnostics_bio", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagnostics_bio, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagnostics_bio (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagnostics_bio)
            ierr = ierr + 1
         end if
      end if
#  ifdef AVERAGES
      ! --- croco_diagbio_avg (optional) ---
      call check_nml_presence(nmlunit, "croco_diagbio_avg", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagbio_avg, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagbio_avg (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagbio_avg)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif
#ifdef STATIONS
      ! --- croco_stations (optional) ---
      call check_nml_presence(nmlunit, "croco_stations", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_stations, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_stations (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_stations)
            ierr = ierr + 1
         end if
      end if
#endif
      ! --- croco_primary_history_fields (optional) ---
      call check_nml_presence(nmlunit, "croco_primary_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_primary_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_primary_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_primary_history_fields)
            ierr = ierr + 1
         end if
      end if
#ifdef SOLVE3D
      ! --- croco_primary_history_3d_fields (optional) ---
      call check_nml_presence(nmlunit, "croco_primary_history_3d_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_primary_history_3d_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_primary_history_3d_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_primary_history_3d_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef TRACERS
      ! --- croco_primary_history_tracer_fields (optional) ---
      call check_nml_presence(nmlunit, "croco_primary_history_tracer_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_primary_history_tracer_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_primary_history_tracer_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_primary_history_tracer_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#ifdef AVERAGES
      ! --- croco_primary_average_fields (optional) ---
      call check_nml_presence(nmlunit, "croco_primary_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_primary_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_primary_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_primary_average_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef SOLVE3D
      ! --- croco_primary_3d_average_fields (optional) ---
      call check_nml_presence(nmlunit, "croco_primary_3d_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_primary_3d_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_primary_3d_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_primary_3d_average_fields)
            ierr = ierr + 1
         end if
      end if
#  ifdef TRACERS
      ! --- croco_primary_tracer_average_fields (optional) ---
      call check_nml_presence(nmlunit, "croco_primary_tracer_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_primary_tracer_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_primary_tracer_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_primary_tracer_average_fields)
            ierr = ierr + 1
         end if
      end if
#  endif
# endif
#endif
      ! --- croco_auxiliary_history_fields (optional) ---
      call check_nml_presence(nmlunit, "croco_auxiliary_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_auxiliary_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_auxiliary_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_auxiliary_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef SOLVE3D
      ! --- croco_auxiliary_history_3d_fields (optional) ---
      call check_nml_presence(nmlunit, "croco_auxiliary_history_3d_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_auxiliary_history_3d_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_auxiliary_history_3d_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_auxiliary_history_3d_fields)
            ierr = ierr + 1
         end if
      end if
# endif
      ! --- history: per-physics optional blocks (14 blocks) ---
# if defined SOLVE3D && defined TEMPERATURE
      call check_nml_presence(nmlunit, "croco_temperature_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_temperature_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_temperature_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_temperature_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined SALINITY
      call check_nml_presence(nmlunit, "croco_salinity_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_salinity_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_salinity_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_salinity_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined BULK_FLUX
      call check_nml_presence(nmlunit, "croco_bulk_flux_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bulk_flux_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bulk_flux_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bulk_flux_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined BHFLUX
      call check_nml_presence(nmlunit, "croco_bhflux_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bhflux_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bhflux_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bhflux_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined BWFLUX && defined SALINITY
      call check_nml_presence(nmlunit, "croco_bwflux_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bwflux_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bwflux_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bwflux_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && \
      (defined ANA_VMIX||defined LMD_MIXING||\
      defined LMD_SKPP||defined LMD_BKPP||\
      defined GLS_MIXING)
      call check_nml_presence(nmlunit, "croco_bvf_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bvf_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bvf_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bvf_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && (defined LMD_SKPP || defined GLS_MIXING)
      call check_nml_presence(nmlunit, "croco_hbl_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_hbl_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_hbl_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_hbl_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined LMD_BKPP
      call check_nml_presence(nmlunit, "croco_lmd_bkpp_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_lmd_bkpp_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_lmd_bkpp_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_lmd_bkpp_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined VIS_COEF_3D
      call check_nml_presence(nmlunit, "croco_vis_coef_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_vis_coef_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_vis_coef_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_vis_coef_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined DIF_COEF_3D
      call check_nml_presence(nmlunit, "croco_dif_coef_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_dif_coef_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_dif_coef_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_dif_coef_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined BIOLOGY && !defined PISCES
      call check_nml_presence(nmlunit, "croco_biology_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_biology_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_biology_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_biology_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined BIO_NChlPZD
      call check_nml_presence(nmlunit, "croco_bio_nchlpzd_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bio_nchlpzd_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bio_nchlpzd_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bio_nchlpzd_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined BIO_BioEBUS
      call check_nml_presence(nmlunit, "croco_bio_bioebus_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bio_bioebus_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bio_bioebus_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bio_bioebus_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined SOLVE3D && defined MORPHODYN
      call check_nml_presence(nmlunit, "croco_morphodyn_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_morphodyn_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_morphodyn_history_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_morphodyn_history_fields)
            ierr = ierr + 1; end if
      end if
# endif
      ! --- averages: per-physics optional blocks (15 blocks) ---
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_auxiliary_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_auxiliary_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_auxiliary_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_auxiliary_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D
      call check_nml_presence(nmlunit, "croco_auxiliary_averages_3d_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_auxiliary_averages_3d_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_auxiliary_averages_3d_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_auxiliary_averages_3d_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined TEMPERATURE
      call check_nml_presence(nmlunit, "croco_temperature_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_temperature_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_temperature_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_temperature_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined SALINITY
      call check_nml_presence(nmlunit, "croco_salinity_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_salinity_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_salinity_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_salinity_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined BULK_FLUX
      call check_nml_presence(nmlunit, "croco_bulk_flux_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bulk_flux_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bulk_flux_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bulk_flux_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined BHFLUX
      call check_nml_presence(nmlunit, "croco_bhflux_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bhflux_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bhflux_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bhflux_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined BWFLUX && defined SALINITY
      call check_nml_presence(nmlunit, "croco_bwflux_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bwflux_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bwflux_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bwflux_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && \
      (defined ANA_VMIX||defined LMD_MIXING||\
      defined LMD_SKPP||defined LMD_BKPP||\
      defined GLS_MIXING)
      call check_nml_presence(nmlunit, "croco_bvf_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bvf_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bvf_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bvf_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && \
      (defined LMD_SKPP||defined GLS_MIXING)
      call check_nml_presence(nmlunit, "croco_hbl_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_hbl_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_hbl_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_hbl_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined LMD_BKPP
      call check_nml_presence(nmlunit, "croco_lmd_bkpp_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_lmd_bkpp_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_lmd_bkpp_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_lmd_bkpp_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined VIS_COEF_3D
      call check_nml_presence(nmlunit, "croco_vis_coef_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_vis_coef_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_vis_coef_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_vis_coef_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined DIF_COEF_3D
      call check_nml_presence(nmlunit, "croco_dif_coef_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_dif_coef_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_dif_coef_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_dif_coef_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined BIOLOGY && !defined PISCES
      call check_nml_presence(nmlunit, "croco_biology_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_biology_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_biology_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_biology_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined BIO_NChlPZD
      call check_nml_presence(nmlunit, "croco_bio_nchlpzd_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bio_nchlpzd_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bio_nchlpzd_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bio_nchlpzd_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined BIO_BioEBUS
      call check_nml_presence(nmlunit, "croco_bio_bioebus_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bio_bioebus_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_bio_bioebus_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bio_bioebus_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
# if defined AVERAGES && defined SOLVE3D && defined MORPHODYN
      call check_nml_presence(nmlunit, "croco_morphodyn_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_morphodyn_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then; call fatal_nml_error("croco_morphodyn_averages_fields", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_morphodyn_averages_fields)
            ierr = ierr + 1; end if
      end if
# endif
#ifdef DIAGNOSTICS_TS
# ifdef TRACERS
      call check_nml_presence(nmlunit, "croco_diag3D_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diag3D_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diag3D_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diag3D_history_fields)
            ierr = ierr + 1
         end if
      end if
#  ifdef DIAGNOSTICS_TS_MLD
      call check_nml_presence(nmlunit, "croco_diag2D_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diag2D_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diag2D_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diag2D_history_fields)
            ierr = ierr + 1
         end if
      end if
#  endif
# endif
# if defined AVERAGES && defined TRACERS
      call check_nml_presence(nmlunit, "croco_diag3D_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diag3D_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diag3D_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diag3D_average_fields)
            ierr = ierr + 1
         end if
      end if
#  ifdef DIAGNOSTICS_TS_MLD
      call check_nml_presence(nmlunit, "croco_diag2D_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diag2D_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diag2D_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diag2D_average_fields)
            ierr = ierr + 1
         end if
      end if
#  endif
# endif
#endif
#ifdef DIAGNOSTICS_UV
      call check_nml_presence(nmlunit, "croco_diagM_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagM_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagM_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagM_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_diagM_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagM_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagM_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagM_average_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#ifdef DIAGNOSTICS_VRT
      call check_nml_presence(nmlunit, "croco_diags_vrt_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_vrt_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_vrt_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_vrt_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_diags_vrt_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_vrt_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_vrt_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_vrt_average_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#ifdef DIAGNOSTICS_KE
      call check_nml_presence(nmlunit, "croco_diags_ek_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_ek_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_ek_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_ek_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_diags_ek_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_ek_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_ek_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_ek_average_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#if defined DIAGNOSTICS_PV && defined TRACERS
      call check_nml_presence(nmlunit, "croco_diags_pv_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_pv_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_pv_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_pv_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_diags_pv_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_pv_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_pv_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_pv_average_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#if defined DIAGNOSTICS_EDDY && !defined XIOS
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_diags_eddy_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diags_eddy_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diags_eddy_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diags_eddy_average_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#if defined DIAGNOSTICS_BIO && !defined BLOOM
      call check_nml_presence(nmlunit, "croco_diagbioFlux_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagbioFlux_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagbioFlux_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagbioFlux_history_fields)
            ierr = ierr + 1
         end if
      end if
# if (defined BIO_NChlPZD && defined OXYGEN) || defined BIO_BioEBUS
      call check_nml_presence(nmlunit, "croco_diagbioGasExc_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagbioGasExc_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagbioGasExc_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagbioGasExc_history_fields)
            ierr = ierr + 1
         end if
      end if
# endif
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_diagbioFlux_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagbioFlux_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagbioFlux_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagbioFlux_average_fields)
            ierr = ierr + 1
         end if
      end if
#  if (defined BIO_NChlPZD && defined OXYGEN) || defined BIO_BioEBUS
      call check_nml_presence(nmlunit, "croco_diagbioGasExc_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_diagbioGasExc_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_diagbioGasExc_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_diagbioGasExc_average_fields)
            ierr = ierr + 1
         end if
      end if
#  endif
# endif
#endif
#ifdef STOGEN
      call check_nml_presence(nmlunit, "croco_stochastic_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_stochastic_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_stochastic_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_stochastic_history_fields)
            ierr = ierr + 1
         end if
      end if
#endif
#if defined SOLVE3D && defined GLS_MIXING
      call check_nml_presence(nmlunit, "croco_gls_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_gls_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_gls_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_gls_history_fields)
            ierr = ierr + 1
         end if
      end if
#endif
#if defined AVERAGES && defined SOLVE3D && defined GLS_MIXING
      call check_nml_presence(nmlunit, "croco_gls_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_gls_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_gls_averages_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_gls_averages_fields)
            ierr = ierr + 1
         end if
      end if
#endif
#if defined ABL1D && !defined XIOS
      call check_nml_presence(nmlunit, "croco_abl_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_abl_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_abl_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_abl_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_abl_averages_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_abl_averages_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_abl_averages_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_abl_averages_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#if defined OUTPUTS_SURFACE && !defined XIOS
      call check_nml_presence(nmlunit, "croco_surf_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_surf_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_surf_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_surf_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_surf_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_surf_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_surf_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_surf_average_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#ifdef STATIONS
      call check_nml_presence(nmlunit, "croco_station_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_station_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_station_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_station_fields)
            ierr = ierr + 1
         end if
      end if
#endif
#if defined SOLVE3D && defined SEDIMENT
      call check_nml_presence(nmlunit, "croco_sediment_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_sediment_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_sediment_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_sediment_history_fields)
            ierr = ierr + 1
         end if
      end if
      call check_nml_presence(nmlunit, "croco_sediment_bfra_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_sediment_bfra_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_sediment_bfra_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_sediment_bfra_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef SUSPLOAD
      call check_nml_presence(nmlunit, "croco_sediment_suspload_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_sediment_suspload_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_sediment_suspload_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_sediment_suspload_history_fields)
            ierr = ierr + 1
         end if
      end if
# endif
# ifdef BEDLOAD
      call check_nml_presence(nmlunit, "croco_sediment_bedload_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_sediment_bedload_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_sediment_bedload_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_sediment_bedload_history_fields)
            ierr = ierr + 1
         end if
      end if
# endif
# if defined MIXED_BED || defined COHESIVE_BED
      call check_nml_presence(nmlunit, "croco_sediment_cohesive_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_sediment_cohesive_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_sediment_cohesive_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_sediment_cohesive_history_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#ifdef BBL
      call check_nml_presence(nmlunit, "croco_bbl_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bbl_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_bbl_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bbl_history_fields)
            ierr = ierr + 1
         end if
      end if
#endif
#ifdef MRL_WCI
      call check_nml_presence(nmlunit, "croco_wci_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wci_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wci_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wci_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef SOLVE3D
      call check_nml_presence(nmlunit, "croco_wci_history_3d_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wci_history_3d_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wci_history_3d_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wci_history_3d_fields)
            ierr = ierr + 1
         end if
      end if
# endif
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_wci_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wci_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wci_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wci_average_fields)
            ierr = ierr + 1
         end if
      end if
#  ifdef SOLVE3D
      call check_nml_presence(nmlunit, "croco_wci_average_3d_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wci_average_3d_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wci_average_3d_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wci_average_3d_fields)
            ierr = ierr + 1
         end if
      end if
#  endif
# endif
#endif
#if defined MRL_WCI || defined OW_COUPLING
      call check_nml_presence(nmlunit, "croco_wave_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wave_history_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wave_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wave_history_fields)
            ierr = ierr + 1
         end if
      end if
# ifdef AVERAGES
      call check_nml_presence(nmlunit, "croco_wave_average_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_wave_average_fields, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_wave_average_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_wave_average_fields)
            ierr = ierr + 1
         end if
      end if
# endif
#endif
#ifdef ONLINE
      ! --- croco_online (optional) ---
      call check_nml_presence(nmlunit, "croco_online", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_online, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_online (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_online)
            ierr = ierr + 1
         end if
      end if
#endif
#ifdef BODYFORCE
      ! --- croco_bodyforce (optional) ---
      call check_nml_presence(nmlunit, "croco_bodyforce", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bodyforce, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_bodyforce (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bodyforce)
            ierr = ierr + 1
         end if
      end if
#endif

#if !defined NONLIN_EOS
      ! --- croco_lin_eos (optional) ---
      call check_nml_presence(nmlunit, "croco_lin_eos", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_lin_eos, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_lin_eos (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_lin_eos)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined ABL1D && defined ABL_NUDGING && defined ABL_NUDGING_TRA
      ! --- croco_abl_nudg_tra (optional) ---
      call check_nml_presence(nmlunit, "croco_abl_nudg_tra", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_abl_nudg_tra, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_abl_nudg_tra (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_abl_nudg_tra)
            ierr = ierr + 1
         end if
      end if
#endif

#if defined ABL1D && defined ABL_NUDGING && defined ABL_NUDGING_DYN
      ! --- croco_abl_nudg_dyn (optional) ---
      call check_nml_presence(nmlunit, "croco_abl_nudg_dyn", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_abl_nudg_dyn, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_abl_nudg_dyn (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_abl_nudg_dyn)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef SEDIMENT
      ! --- croco_sediments (optional) ---
      call check_nml_presence(nmlunit, "croco_sediments", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_sediments, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_sediments (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_sediments)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef MUSTANG
      ! --- croco_sediments_mustang (optional) ---
      call check_nml_presence(nmlunit, "croco_sediments_mustang", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_sediments_mustang, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_sediments_mustang (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_sediments_mustang)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef SUBSTANCE
      ! --- croco_substance (optional) ---
      call check_nml_presence(nmlunit, "croco_substance", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_substance, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_substance (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_substance)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef BLOOM
      ! --- croco_bloom (optional) ---
      call check_nml_presence(nmlunit, "croco_bloom", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bloom, iostat=ios); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_bloom (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bloom)
            ierr = ierr + 1; close (nmlunit); return
         end if
      end if
#  ifdef DIAGNOSTICS_BIO
      ! --- croco_bloom_diag (optional) ---
      call check_nml_presence(nmlunit, "croco_bloom_diag", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bloom_diag, iostat=ios); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_bloom_diag (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bloom_diag)
            ierr = ierr + 1; close (nmlunit); return
         end if
      end if
#  endif
#endif
#if defined BIOLink && defined BIOLink_PAR_eval && !defined DIAGNOSTICS_BIO
      ! --- croco_BIOLink_par_history_fields (optional) ---
      call check_nml_presence(nmlunit, "croco_BIOLink_par_history_fields", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_BIOLink_par_history_fields, iostat=ios); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_BIOLink_par_history_fields (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_BIOLink_par_history_fields)
            ierr = ierr + 1; close (nmlunit); return
         end if
      end if
#endif

#ifdef OBSTRUCTION
      ! --- croco_obstruction (optional) ---
      call check_nml_presence(nmlunit, "croco_obstruction", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_obstruction, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_obstruction (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_obstruction)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef LAGRANGIAN
      ! --- croco_lagrangian (optional) ---
      call check_nml_presence(nmlunit, "croco_lagrangian", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_lagrangian, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_lagrangian (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_lagrangian)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef FOIL
      ! --- croco_foil (optional) ---
      call check_nml_presence(nmlunit, "croco_foil", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_foil, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_foil (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_foil)
            ierr = ierr + 1
         end if
      end if
#endif

#ifdef ASSIMILATION
      ! --- croco_assimilation (optional) ---
      call check_nml_presence(nmlunit, "croco_assimilation", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_assimilation, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_assimilation (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_assimilation)
            ierr = ierr + 1
         end if
      end if
#endif

      ! --- croco_rho0 (optional) ---
      call check_nml_presence(nmlunit, "croco_rho0", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_rho0, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_rho0 (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_rho0)
            ierr = ierr + 1
         end if
      end if

      ! --- croco_bottom_drag (optional) ---
      call check_nml_presence(nmlunit, "croco_bottom_drag", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_bottom_drag, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_bottom_drag (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_bottom_drag)
            ierr = ierr + 1
         end if
      end if

      ! --- croco_gamma2 (optional) ---
      call check_nml_presence(nmlunit, "croco_gamma2", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_gamma2, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_gamma2 (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_gamma2)
            ierr = ierr + 1
         end if
      end if

      ! --- croco_lateral_visc (optional) ---
      call check_nml_presence(nmlunit, "croco_lateral_visc", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_lateral_visc, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_lateral_visc (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_lateral_visc)
            ierr = ierr + 1
         end if
      end if

#ifdef SOLVE3D
#  ifdef TRACERS
      ! --- croco_tracer_diff2 (optional) ---
      call check_nml_presence(nmlunit, "croco_tracer_diff2", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_tracer_diff2, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_tracer_diff2 (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_tracer_diff2)
            ierr = ierr + 1
         end if
      end if

      ! --- croco_tracer_diff4 (optional) ---
      call check_nml_presence(nmlunit, "croco_tracer_diff4", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_tracer_diff4, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_tracer_diff4 (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_tracer_diff4)
            ierr = ierr + 1
         end if
      end if
#  endif

#  if !defined LMD_MIXING && !defined GLS_MIXING
      ! --- croco_vertical_mixing (optional) ---
      call check_nml_presence(nmlunit, "croco_vertical_mixing", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_vertical_mixing, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_vertical_mixing (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_vertical_mixing)
            ierr = ierr + 1
         end if
      end if
#  endif
#endif
#if defined ANA_PSOURCE
# if defined PSOURCE || defined PSOURCE_MASS || defined PSOURCE_NCFILE
      ! --- croco_psource: read psource_Nsrc first ---
      call check_nml_presence(nmlunit, "croco_psource", .false., found, ierr)
      if (found) then
         read (nmlunit, nml=croco_psource, iostat=ios, iomsg=iomsg); rewind (nmlunit)
         if (ios /= 0) then
            call fatal_nml_error("croco_psource (parse error)", nmlunit, ios, iomsg)
            MPI_master_only WRITE (stdout, nml=croco_psource)
            ierr = ierr + 1
         end if
      end if
      ! Allocate per-source arrays now that psource_Nsrc is known
      if (psource_Nsrc > 0) then
         if (.not. allocated(psource_Isrc)) then
            allocate (psource_Isrc(psource_Nsrc)); psource_Isrc = 1
         end if
         if (.not. allocated(psource_Jsrc)) then
            allocate (psource_Jsrc(psource_Nsrc)); psource_Jsrc = 1
         end if
         if (.not. allocated(psource_Dsrc)) then
            allocate (psource_Dsrc(psource_Nsrc)); psource_Dsrc = 0
         end if
         if (.not. allocated(psource_Qbar)) then
            allocate (psource_Qbar(psource_Nsrc)); psource_Qbar = 0.0
         end if
         if (.not. allocated(psource_qbardir)) then
            allocate (psource_qbardir(psource_Nsrc)); psource_qbardir = 1.0
         end if
#  if defined TRACERS
         if (.not. allocated(psource_Lsrc)) then
            allocate (psource_Lsrc(psource_Nsrc, NT)); psource_Lsrc = .false.
         end if
         if (.not. allocated(psource_Tsrc0)) then
            allocate (psource_Tsrc0(psource_Nsrc, NT)); psource_Tsrc0 = 0.0
         end if
#  endif
         ! --- read per-source data ---
#  if defined PSOURCE_NCFILE
         call check_nml_presence(nmlunit, "croco_psource_ncfile_data", .false., found, ierr)
         if (found) then
            read (nmlunit, nml=croco_psource_ncfile_data, iostat=ios, iomsg=iomsg); rewind (nmlunit)
            if (ios /= 0) then
               call fatal_nml_error("croco_psource_ncfile_data (parse error)", nmlunit, ios, iomsg)
               MPI_master_only WRITE (stdout, nml=croco_psource_ncfile_data)
               ierr = ierr + 1
            end if
         end if
#  else
         call check_nml_presence(nmlunit, "croco_psource_data", .false., found, ierr)
         if (found) then
            read (nmlunit, nml=croco_psource_data, iostat=ios, iomsg=iomsg); rewind (nmlunit)
            if (ios /= 0) then
               call fatal_nml_error("croco_psource_data (parse error)", nmlunit, ios, iomsg)
               MPI_master_only WRITE (stdout, nml=croco_psource_data)
               ierr = ierr + 1
            end if
         end if
#  endif
#  if defined TRACERS
         call check_nml_presence(nmlunit, "croco_psource_tracer", .false., found, ierr)
         if (found) then
            read (nmlunit, nml=croco_psource_tracer, iostat=ios, iomsg=iomsg); rewind (nmlunit)
            if (ios /= 0) then
               call fatal_nml_error("croco_psource_tracer (parse error)", nmlunit, ios, iomsg)
               MPI_master_only WRITE (stdout, nml=croco_psource_tracer)
               ierr = ierr + 1
            end if
         end if
#  endif
      end if
# endif
#endif
      ! Single close: the file is no longer needed after this point.
      close (nmlunit)

      ! Any accumulated presence or parse error (ierr > 0) is fatal: stop
      ! here so that check_all and init_all never run on incomplete data.
      if (ierr /= 0) return

      ! ----------------------------------------------------------------
      ! Phase 2 – validate all parameter values
      ! All check_xxx routines run regardless of individual failures so
      ! the user sees the complete error list in one pass.
      ! ----------------------------------------------------------------
      call check_all(ierr)
      if (ierr /= 0) return

      ! ----------------------------------------------------------------
      ! Phase 3 – compute derived quantities
      ! init logfile change stdout direction
      ! ----------------------------------------------------------------
      call init_all(ierr)
      if (ierr /= 0) return

      ! ----------------------------------------------------------------
      ! Phase 4 – write nml in log
      ! ----------------------------------------------------------------
      ! Echo all namelists to stdout so the user can verify what was read
      ! Note : can not do that in subroutine due to incompatibility of
      ! AGRIF conv with a namelist declaration at module level
      MPI_master_only WRITE (stdout, *) "---------------------"
      MPI_master_only WRITE (stdout, *) "CROCO namelist :"
      MPI_master_only WRITE (stdout, *)

      MPI_master_only WRITE (stdout, *) "1.  GENERAL ----------------------------------------"
      MPI_master_only WRITE (stdout, nml=croco_testcase)
      MPI_master_only WRITE (stdout, nml=croco_title)
#ifdef LOGFILE
      MPI_master_only WRITE (stdout, nml=croco_logfile)
#endif

      MPI_master_only WRITE (stdout, *) "2.  TIME STEPPING ----------------------------------"
      MPI_master_only WRITE (stdout, nml=croco_time_stepping)
#ifdef NBQ
      MPI_master_only WRITE (stdout, nml=croco_time_stepping_nbq)
#endif

      MPI_master_only WRITE (stdout, *) "3.  CALENDAR  ------------------"
      MPI_master_only WRITE (stdout, nml=croco_calendar)

      MPI_master_only WRITE (stdout, *) "4.  VERTICAL GRID  (CPP: SOLVE3D) ------------------"
#ifdef SOLVE3D
      MPI_master_only WRITE (stdout, nml=croco_s_coord)
#endif

      MPI_master_only WRITE (stdout, *) "5.  INITIAL CONDITIONS -----------------------------"
      MPI_master_only WRITE (stdout, nml=croco_initial)

      MPI_master_only WRITE (stdout, *) "6.  GRID AND FORCING FILES -------------------------"
#ifndef ANA_GRID
      MPI_master_only WRITE (stdout, nml=croco_grid)
#endif
      if (use_frcname) then
         MPI_master_only WRITE (stdout, nml=croco_forcing)
      end if
#if defined BULK_FLUX && !defined ANA_ABL_LSDATA && !defined ONLINE
      MPI_master_only WRITE (stdout, nml=croco_bulk_forcing)
#endif
#if (  defined TCLIMATOLOGY  && \
      !defined ANA_TCLIMA) || \
      (defined ZCLIMATOLOGY&&\
      !defined ANA_SSH) || \
      (defined M2CLIMATOLOGY&&\
      !defined ANA_M2CLIMA) || \
      (defined M3CLIMATOLOGY&&\
      !defined ANA_M3CLIMA)
      MPI_master_only WRITE (stdout, nml=croco_climatology)
#endif
#if !defined ANA_BRY && defined FRC_BRY
      MPI_master_only WRITE (stdout, nml=croco_boundary)
#endif
#if defined BHFLUX || (defined BWFLUX && defined SALINITY)
      MPI_master_only WRITE (stdout, nml=croco_bottom_forcing)
#endif
#if defined SPONGE && !defined SPONGE_GRID
      MPI_master_only WRITE (stdout, nml=croco_sponge)
#endif
#ifdef WET_DRY
      MPI_master_only WRITE (stdout, nml=croco_wetdry)
#endif
#if defined MRL_WCI && defined WAVE_DRY
      MPI_master_only WRITE (stdout, nml=croco_wavedry)
#endif
#if defined T_FRC_BRY     || defined M2_FRC_BRY    || \
      defined M3_FRC_BRY||defined Z_FRC_BRY||\
      defined W_FRC_BRY||defined NBQ_FRC_BRY||\
      defined TCLIMATOLOGY||defined M2CLIMATOLOGY||\
      defined M3CLIMATOLOGY||defined ZCLIMATOLOGY||\
      defined WCLIMATOLOGY||defined NBQCLIMATOLOGY
      MPI_master_only WRITE (stdout, nml=croco_nudging)
#endif

      MPI_master_only WRITE (stdout, *) "7.  HISTORY (AVERAGES) RESTART (SURFACE) OUTPUT ----"
      MPI_master_only WRITE (stdout, nml=croco_history)
#ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_averages)
#endif
      MPI_master_only WRITE (stdout, nml=croco_restart)
#if defined OUTPUTS_SURFACE && !defined XIOS
      MPI_master_only WRITE (stdout, nml=croco_surf)
#  ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_surf_avg)
#  endif
#endif

      MPI_master_only WRITE (stdout, *) "8.  PHYSICS PARAMETERS -----------------------------"
      MPI_master_only WRITE (stdout, nml=croco_rho0)
      MPI_master_only WRITE (stdout, nml=croco_bottom_drag)
      MPI_master_only WRITE (stdout, nml=croco_gamma2)
      MPI_master_only WRITE (stdout, nml=croco_lateral_visc)
#ifdef SOLVE3D
#  ifdef TRACERS
      MPI_master_only WRITE (stdout, nml=croco_tracer_diff2)
      MPI_master_only WRITE (stdout, nml=croco_tracer_diff4)
#  endif
#  if !defined LMD_MIXING && !defined GLS_MIXING
      MPI_master_only WRITE (stdout, nml=croco_vertical_mixing)
#  endif
#endif
#if !defined NONLIN_EOS
      MPI_master_only WRITE (stdout, nml=croco_lin_eos)
#endif

      MPI_master_only WRITE (stdout, *) "9. DIAGNOSTICS -------------------------------------"
#if defined DIAGNOSTICS_TS
      MPI_master_only WRITE (stdout, nml=croco_diagnostics_ts)
#  ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diag_avg)
#  endif
#  if defined DIAGNOSTICS_TS_MLD
      MPI_master_only WRITE (stdout, nml=croco_diag_mld)
#  endif
#endif
#if defined DIAGNOSTICS_UV
      MPI_master_only WRITE (stdout, nml=croco_diagnosticsM)
#  ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diagM_avg)
#  endif
#endif
#ifdef DIAGNOSTICS_VRT
      MPI_master_only WRITE (stdout, nml=croco_diags_vrt)
#  ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diags_vrt_avg)
#  endif
#endif
#ifdef DIAGNOSTICS_KE
      MPI_master_only WRITE (stdout, nml=croco_diags_ek)
#  ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diags_ek_avg)
#  endif
#endif
#ifdef DIAGNOSTICS_PV
      MPI_master_only WRITE (stdout, nml=croco_diags_pv)
#  ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diags_pv_avg)
#  endif
#endif
#if defined DIAGNOSTICS_EDDY && !defined XIOS
#  ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diags_eddy_avg)
#  endif
#endif
#ifdef DIAGNOSTICS_BIO
      MPI_master_only WRITE (stdout, nml=croco_diagnostics_bio)
#  ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diagbio_avg)
#  endif
#endif

      MPI_master_only WRITE (stdout, *) "10.  STATIONS  (CPP: STATIONS) ---------------------"
#ifdef STATIONS
      MPI_master_only WRITE (stdout, nml=croco_stations)
#endif

      MPI_master_only WRITE (stdout, *) "11.  OPTIONAL MODULES ------------------------------"
#if defined ABL1D && !defined XIOS
      MPI_master_only WRITE (stdout, nml=croco_abl)
#  ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_abl_averages)
#  endif
#  if defined ABL_NUDGING && defined ABL_NUDGING_TRA
      MPI_master_only WRITE (stdout, nml=croco_abl_nudg_tra)
#  endif
#  if defined ABL_NUDGING && defined ABL_NUDGING_DYN
      MPI_master_only WRITE (stdout, nml=croco_abl_nudg_dyn)
#  endif
#endif
#ifdef ONLINE
      MPI_master_only WRITE (stdout, nml=croco_online)
#endif
#if defined WKB_WWAVE && !defined ANA_BRY_WKB
      MPI_master_only WRITE (stdout, nml=croco_wkb_boundary)
#endif
#ifdef WKB_WWAVE
      MPI_master_only WRITE (stdout, nml=croco_wkb_wwave)
#  ifdef WAVE_ROLLER
      MPI_master_only WRITE (stdout, nml=croco_wkb_roller)
#  endif
#endif
#ifdef WAVE_MAKER
      MPI_master_only WRITE (stdout, nml=croco_wave_maker)
#endif
#if defined WAVE_OFFLINE && defined MUSTANG
      MPI_master_only WRITE (stdout, nml=croco_wave_offline)
#endif
#if defined BIOLOGY && defined PISCES
      MPI_master_only WRITE (stdout, nml=croco_biology)
#endif
#ifdef BODYFORCE
      MPI_master_only WRITE (stdout, nml=croco_bodyforce)
#endif
#if defined ANA_PSOURCE
# if defined PSOURCE || defined PSOURCE_MASS || defined PSOURCE_NCFILE
      MPI_master_only WRITE (stdout, nml=croco_psource)
      ! The per-source arrays are zero-sized when psource_Nsrc = 0.  Writing
      ! such a namelist group aborts on some gfortran versions (the runtime
      ! trips over the zero-size descriptor), so only echo it when there is at
      ! least one source.
      if (psource_Nsrc > 0) then
#  ifdef PSOURCE_NCFILE
         MPI_master_only WRITE (stdout, nml=croco_psource_ncfile_data)
#  else
         MPI_master_only WRITE (stdout, nml=croco_psource_data)
#  endif
#  ifdef TRACERS
         MPI_master_only WRITE (stdout, nml=croco_psource_tracer)
#  endif
      end if
# endif
#endif
#ifdef SEDIMENT
      MPI_master_only WRITE (stdout, nml=croco_sediments)
#endif
#ifdef MUSTANG
      MPI_master_only WRITE (stdout, nml=croco_sediments_mustang)
#endif
#ifdef SUBSTANCE
      MPI_master_only WRITE (stdout, nml=croco_substance)
#endif
#ifdef BLOOM
      MPI_master_only WRITE (stdout, nml=croco_bloom)
#  ifdef DIAGNOSTICS_BIO
      MPI_master_only WRITE (stdout, nml=croco_bloom_diag)
#  endif
#endif
#if defined BIOLink && defined BIOLink_PAR_eval && !defined DIAGNOSTICS_BIO
      MPI_master_only WRITE (stdout, nml=croco_BIOLink_par_history_fields)
#endif
#ifdef OBSTRUCTION
      MPI_master_only WRITE (stdout, nml=croco_obstruction)
#endif
#ifdef LAGRANGIAN
      MPI_master_only WRITE (stdout, nml=croco_lagrangian)
#endif
#ifdef FOIL
      MPI_master_only WRITE (stdout, nml=croco_foil)
#endif
#ifdef ASSIMILATION
      MPI_master_only WRITE (stdout, nml=croco_assimilation)
#endif

      MPI_master_only WRITE (stdout, *) "12.  OUTPUT FIELD SELECTORS ------------------------"
      MPI_master_only WRITE (stdout, *) "12a.  HISTORY FIELDS"
      MPI_master_only WRITE (stdout, nml=croco_primary_history_fields)
#ifdef SOLVE3D
      MPI_master_only WRITE (stdout, nml=croco_primary_history_3d_fields)
# ifdef TRACERS
      MPI_master_only WRITE (stdout, nml=croco_primary_history_tracer_fields)
# endif
#endif
      MPI_master_only WRITE (stdout, nml=croco_auxiliary_history_fields)
#ifdef SOLVE3D
      MPI_master_only WRITE (stdout, nml=croco_auxiliary_history_3d_fields)
#endif
#if defined SOLVE3D && defined TEMPERATURE
      MPI_master_only WRITE (stdout, nml=croco_temperature_history_fields)
#endif
#if defined SOLVE3D && defined SALINITY
      MPI_master_only WRITE (stdout, nml=croco_salinity_history_fields)
#endif
#if defined SOLVE3D && defined BULK_FLUX
      MPI_master_only WRITE (stdout, nml=croco_bulk_flux_history_fields)
#endif
#if defined SOLVE3D && defined BHFLUX
      MPI_master_only WRITE (stdout, nml=croco_bhflux_history_fields)
#endif
#if defined SOLVE3D && defined BWFLUX && defined SALINITY
      MPI_master_only WRITE (stdout, nml=croco_bwflux_history_fields)
#endif
#if defined SOLVE3D && \
      (defined ANA_VMIX||defined LMD_MIXING||\
      defined LMD_SKPP||defined LMD_BKPP||\
      defined GLS_MIXING)
      MPI_master_only WRITE (stdout, nml=croco_bvf_history_fields)
#endif
#if defined SOLVE3D && (defined LMD_SKPP || defined GLS_MIXING)
      MPI_master_only WRITE (stdout, nml=croco_hbl_history_fields)
#endif
#if defined SOLVE3D && defined LMD_BKPP
      MPI_master_only WRITE (stdout, nml=croco_lmd_bkpp_history_fields)
#endif
#if defined SOLVE3D && defined VIS_COEF_3D
      MPI_master_only WRITE (stdout, nml=croco_vis_coef_history_fields)
#endif
#if defined SOLVE3D && defined DIF_COEF_3D
      MPI_master_only WRITE (stdout, nml=croco_dif_coef_history_fields)
#endif
#if defined SOLVE3D && defined GLS_MIXING
      MPI_master_only WRITE (stdout, nml=croco_gls_history_fields)
#endif
#if defined SOLVE3D && defined BIOLOGY && !defined PISCES
      MPI_master_only WRITE (stdout, nml=croco_biology_history_fields)
#endif
#if defined SOLVE3D && defined BIO_NChlPZD
      MPI_master_only WRITE (stdout, nml=croco_bio_nchlpzd_history_fields)
#endif
#if defined SOLVE3D && defined BIO_BioEBUS
      MPI_master_only WRITE (stdout, nml=croco_bio_bioebus_history_fields)
#endif
#if defined SOLVE3D && defined MORPHODYN
      MPI_master_only WRITE (stdout, nml=croco_morphodyn_history_fields)
#endif
#if defined SOLVE3D && defined SEDIMENT
      MPI_master_only WRITE (stdout, nml=croco_sediment_history_fields)
      MPI_master_only WRITE (stdout, nml=croco_sediment_bfra_history_fields)
# ifdef SUSPLOAD
      MPI_master_only WRITE (stdout, nml=croco_sediment_suspload_history_fields)
# endif
# ifdef BEDLOAD
      MPI_master_only WRITE (stdout, nml=croco_sediment_bedload_history_fields)
# endif
# if defined MIXED_BED || defined COHESIVE_BED
      MPI_master_only WRITE (stdout, nml=croco_sediment_cohesive_history_fields)
# endif
#endif
#ifdef BBL
      MPI_master_only WRITE (stdout, nml=croco_bbl_history_fields)
#endif
#ifdef MRL_WCI
      MPI_master_only WRITE (stdout, nml=croco_wci_history_fields)
# ifdef SOLVE3D
      MPI_master_only WRITE (stdout, nml=croco_wci_history_3d_fields)
# endif
#endif
#if defined MRL_WCI || defined OW_COUPLING
      MPI_master_only WRITE (stdout, nml=croco_wave_history_fields)
#endif
#if defined ABL1D && !defined XIOS
      MPI_master_only WRITE (stdout, nml=croco_abl_history_fields)
#endif
#if defined OUTPUTS_SURFACE && !defined XIOS
      MPI_master_only WRITE (stdout, nml=croco_surf_history_fields)
#endif
#ifdef STOGEN
      MPI_master_only WRITE (stdout, nml=croco_stochastic_history_fields)
#endif
#if defined DIAGNOSTICS_TS && defined TRACERS
      MPI_master_only WRITE (stdout, nml=croco_diag3D_history_fields)
# ifdef DIAGNOSTICS_TS_MLD
      MPI_master_only WRITE (stdout, nml=croco_diag2D_history_fields)
# endif
#endif
#ifdef DIAGNOSTICS_UV
      MPI_master_only WRITE (stdout, nml=croco_diagM_history_fields)
#endif
#ifdef DIAGNOSTICS_VRT
      MPI_master_only WRITE (stdout, nml=croco_diags_vrt_history_fields)
#endif
#ifdef DIAGNOSTICS_KE
      MPI_master_only WRITE (stdout, nml=croco_diags_ek_history_fields)
#endif
#if defined DIAGNOSTICS_PV && defined TRACERS
      MPI_master_only WRITE (stdout, nml=croco_diags_pv_history_fields)
#endif
#if defined DIAGNOSTICS_BIO && !defined BLOOM
      MPI_master_only WRITE (stdout, nml=croco_diagbioFlux_history_fields)
# if (defined BIO_NChlPZD && defined OXYGEN) || defined BIO_BioEBUS
      MPI_master_only WRITE (stdout, nml=croco_diagbioGasExc_history_fields)
# endif
#endif

      MPI_master_only WRITE (stdout, *) "12b.  AVERAGE FIELDS  (all require CPP: AVERAGES)"
#ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_primary_average_fields)
# ifdef SOLVE3D
      MPI_master_only WRITE (stdout, nml=croco_primary_3d_average_fields)
#  ifdef TRACERS
      MPI_master_only WRITE (stdout, nml=croco_primary_tracer_average_fields)
#  endif
# endif
#endif
#ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_auxiliary_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D
      MPI_master_only WRITE (stdout, nml=croco_auxiliary_averages_3d_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined TEMPERATURE
      MPI_master_only WRITE (stdout, nml=croco_temperature_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined SALINITY
      MPI_master_only WRITE (stdout, nml=croco_salinity_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined BULK_FLUX
      MPI_master_only WRITE (stdout, nml=croco_bulk_flux_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined BHFLUX
      MPI_master_only WRITE (stdout, nml=croco_bhflux_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined BWFLUX && defined SALINITY
      MPI_master_only WRITE (stdout, nml=croco_bwflux_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && \
      (defined ANA_VMIX||defined LMD_MIXING||\
      defined LMD_SKPP||defined LMD_BKPP||\
      defined GLS_MIXING)
      MPI_master_only WRITE (stdout, nml=croco_bvf_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && \
      (defined LMD_SKPP||defined GLS_MIXING)
      MPI_master_only WRITE (stdout, nml=croco_hbl_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined LMD_BKPP
      MPI_master_only WRITE (stdout, nml=croco_lmd_bkpp_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined VIS_COEF_3D
      MPI_master_only WRITE (stdout, nml=croco_vis_coef_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined DIF_COEF_3D
      MPI_master_only WRITE (stdout, nml=croco_dif_coef_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined GLS_MIXING
      MPI_master_only WRITE (stdout, nml=croco_gls_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined BIOLOGY && !defined PISCES
      MPI_master_only WRITE (stdout, nml=croco_biology_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined BIO_NChlPZD
      MPI_master_only WRITE (stdout, nml=croco_bio_nchlpzd_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined BIO_BioEBUS
      MPI_master_only WRITE (stdout, nml=croco_bio_bioebus_averages_fields)
#endif
#if defined AVERAGES && defined SOLVE3D && defined MORPHODYN
      MPI_master_only WRITE (stdout, nml=croco_morphodyn_averages_fields)
#endif
#if defined ABL1D && !defined XIOS && defined AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_abl_averages_fields)
#endif
#if defined OUTPUTS_SURFACE && !defined XIOS && defined AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_surf_average_fields)
#endif
#ifdef MRL_WCI
# ifdef AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_wci_average_fields)
#  ifdef SOLVE3D
      MPI_master_only WRITE (stdout, nml=croco_wci_average_3d_fields)
#  endif
# endif
#endif
#if (defined MRL_WCI || defined OW_COUPLING) && defined AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_wave_average_fields)
#endif
#if defined DIAGNOSTICS_TS && defined AVERAGES && defined TRACERS
      MPI_master_only WRITE (stdout, nml=croco_diag3D_average_fields)
# ifdef DIAGNOSTICS_TS_MLD
      MPI_master_only WRITE (stdout, nml=croco_diag2D_average_fields)
# endif
#endif
#if defined DIAGNOSTICS_UV && defined AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diagM_average_fields)
#endif
#if defined DIAGNOSTICS_VRT && defined AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diags_vrt_average_fields)
#endif
#if defined DIAGNOSTICS_KE && defined AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diags_ek_average_fields)
#endif
#if defined DIAGNOSTICS_PV && defined TRACERS && defined AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diags_pv_average_fields)
#endif
#if defined DIAGNOSTICS_EDDY && !defined XIOS && defined AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diags_eddy_average_fields)
#endif
#if defined DIAGNOSTICS_BIO && !defined BLOOM && defined AVERAGES
      MPI_master_only WRITE (stdout, nml=croco_diagbioFlux_average_fields)
# if (defined BIO_NChlPZD && defined OXYGEN) || defined BIO_BioEBUS
      MPI_master_only WRITE (stdout, nml=croco_diagbioGasExc_average_fields)
# endif
#endif

      MPI_master_only WRITE (stdout, *) "12c.  STATION FIELDS  (CPP: STATIONS)"
#ifdef STATIONS
      MPI_master_only WRITE (stdout, nml=croco_station_fields)
#endif

      MPI_master_only WRITE (stdout, *)
      MPI_master_only WRITE (stdout, *) "End of CROCO namelist"
      MPI_master_only WRITE (stdout, *) "---------------------"
      MPI_master_only WRITE (stdout, *)

   end subroutine read_nml

   !---------------------------------------------------------------------
   !  check_nml_presence  (private helper)
   !
   !  Scan the namelist file line by line looking for "&nml_name"
   !  (case-insensitive).  Rewinds before and after the search.
   !  Does NOT close the file on error; the caller owns the close.
   !---------------------------------------------------------------------
   subroutine check_nml_presence(nmlunit, nml_name, is_mandatory, found, ierr)
      use param, ONLY: stdout
      use tools_string, ONLY: to_lowercase
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      integer, intent(in)    :: nmlunit
      character(len=*), intent(in)    :: nml_name
      logical, intent(in)    :: is_mandatory
      logical, intent(out)   :: found
      integer, intent(inout) :: ierr

      character(len=256) :: line
      integer            :: ios

      found = .false.
      rewind (nmlunit)
      do
         read (nmlunit, '(A)', iostat=ios) line
         if (ios /= 0) exit
         if (index(adjustl(to_lowercase(line)), &
                   '&'//to_lowercase(trim(nml_name))) == 1) then
            found = .true.
            exit
         end if
      end do
      rewind (nmlunit)

      if (.not. found) then
         if (is_mandatory) then
            MPI_master_only write (stdout, '(3a)') &
               'Error - mandatory namelist section "', &
               trim(nml_name), '" not found.'
            ierr = ierr + 1
         else
            MPI_master_only write (stdout, '(3a)') &
               'Warning - optional namelist section "', trim(nml_name), &
               '" not found, default values are used.'
         end if
      end if

   end subroutine check_nml_presence

   !---------------------------------------------------------------------
   !  fatal_nml_error  (private helper)
   !
   !  Print a single "aborting" line, followed by the iostat code and
   !  the compiler-provided iomsg (e.g. offending variable, bad index,
   !  type mismatch...) when available, then echo the RAW lines of the
   !  offending namelist section straight from the file (everything
   !  between "&nml_name" and the closing "/"), so the user sees exactly
   !  what was typed instead of an in-memory default/current value.
   !
   !  This raw echo is done with a plain text scan (same technique as
   !  check_nml_presence), NOT a namelist WRITE: a namelist group name is
   !  resolved at compile time and cannot be passed as an argument or
   !  built from a string (verified: gfortran rejects both "namelist
   !  cannot be an argument" and "symbol must be a NAMELIST group name").
   !  The text-scan approach has no such restriction, which is why it can
   !  live here once instead of being repeated at each of the ~140 call
   !  sites.
   !
   !  nml_name may carry a " (parse error)" suffix for display; only the
   !  part before the first blank is used to match "&<name>" in the file.
   !
   !  Does NOT close the namelist file: the caller is responsible for
   !  closing it, which avoids any risk of double-close.
   !---------------------------------------------------------------------
   subroutine fatal_nml_error(nml_name, nmlunit, ios, iomsg)
      use param, ONLY: stdout
#if defined SOLVE3D
      use param, ONLY: NT
#endif
#if defined PSOURCE || defined PSOURCE_MASS || defined PSOURCE_NCFILE
      use croco_namelist, ONLY: psource_Nsrc
#endif
      use tools_string, ONLY: to_lowercase
#if defined MPI
      use scalars, ONLY: mynode
#endif
      implicit none
      character(len=*), intent(in) :: nml_name
      integer, intent(in) :: nmlunit
      integer, intent(in), optional :: ios
      character(len=*), intent(in), optional :: iomsg

      character(len=256) :: line
      character(len=64)  :: base_name
      integer :: ios_scan, iblank, nlines, ic
      logical :: found, looks_like_array

      MPI_master_only write (stdout, '(3a)') &
         'FATAL: aborting after errors in "', trim(nml_name), '" namelist.'
      if (present(ios)) then
         MPI_master_only write (stdout, '(a,i0)') '  -> iostat = ', ios
      end if
      if (present(iomsg)) then
         if (len_trim(iomsg) > 0) then
            MPI_master_only write (stdout, '(2a)') '  -> ', trim(iomsg)
         end if
      end if

      iblank = index(trim(nml_name), ' ')
      if (iblank > 0) then
         base_name = nml_name(1:iblank - 1)
      else
         base_name = trim(nml_name)
      end if

      MPI_master_only write (stdout, '(a)') '  -> raw namelist section as read from file:'
      found = .false.
      looks_like_array = .false.
      nlines = 0
      rewind (nmlunit)
      do
         read (nmlunit, '(A)', iostat=ios_scan) line
         if (ios_scan /= 0) exit
         if (.not. found) then
            if (index(adjustl(to_lowercase(line)), &
                      '&'//to_lowercase(trim(base_name))) == 1) found = .true.
         end if
         if (found) then
            MPI_master_only write (stdout, '(2a)') '     ', trim(line)
            nlines = nlines + 1
            ! a comma-separated list or a "N*value" repeat count both
            ! indicate the assigned variable is an array, not a scalar
            if (index(line, ',') > 0) looks_like_array = .true.
            ic = index(line, '*')
            if (ic > 1) then
               if (line(ic - 1:ic - 1) >= '0' .and. line(ic - 1:ic - 1) <= '9') &
                  looks_like_array = .true.
            end if
            if (index(adjustl(line), '/') == 1) exit
            if (nlines > 200) exit ! safety cap on a malformed/unterminated file
         end if
      end do
      rewind (nmlunit)

      if (looks_like_array) then
         MPI_master_only write (stdout, '(a)') &
            '  -> this assigns an array'
#if defined SOLVE3D
         MPI_master_only write (stdout, '(a,i0,a)') &
            '  -> if it is sized per-tracer '// &
            '(like tnu2, tnu4, Akt_bak), it must have exactly NT = ', NT, &
            ' values.'
#endif
#if defined PSOURCE || defined PSOURCE_MASS || defined PSOURCE_NCFILE
         MPI_master_only write (stdout, '(a,i0,a)') &
            '  -> if it is sized per river/point-source '// &
            'it must have exactly psource_Nsrc = ', psource_Nsrc, &
            ' values.'
         MPI_master_only write (stdout, '(a)') &
            '  -> if it is sized per river/point-source and per-tracer '// &
            'it must have exactly NT*psource_Nsrc values (e.g. psource_Tsrc0).'
#endif
      end if

      MPI_master_only write (stdout, '(a)') &
         '  -> default/current in-memory values (also reveals declared '// &
         'array size, e.g. if the file supplied too few/many values):'

   end subroutine fatal_nml_error

END MODULE croco_namelist_read
