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
! This block is included after the implicit vertical mixing step
! (t3dmix_tridiagonal.h, t3dmix_tridiagonal_substance.h), inside the
! itrc and j loops, once TVmix has been computed:
!
! - active tracers (DIAGNOSTICS_DIAPYCNAL): convert the vertical
!   mixing term into a vertical flux at w-points (advective sign
!   convention, no flux at the bottom): FC(k) = FC(k-1) - TVmix(k)
! - itrc <= ntrc_diavadv: add the diffusive part of the vertical
!   advection scheme (flux stored in TF_zVmix in step3d_t, where it
!   was removed from TVadv) to TVmix
! - active tracers (DIAGNOSTICS_DIAPYCNAL): TF_zVmix becomes the
!   total diffusive vertical flux (used for the diapycnal buoyancy
!   flux)
!
#if defined DIAGNOSTICS_TS || defined DIAGNOSTICS_DIAPYCNAL
# ifdef DIAGNOSTICS_DIAPYCNAL
          if (itrc.le.NTA) then
            do i=Istr,Iend
              FC(i,0)=0.
            enddo
            do k=1,N
              do i=Istr,Iend
                FC(i,k)=FC(i,k-1)-TVmix(i,j,k,itrc)
              enddo
            enddo
          endif
# endif
          if (itrc.le.ntrc_diavadv) then
            do k=1,N
              do i=Istr,Iend
                TVmix(i,j,k,itrc)=TVmix(i,j,k,itrc)
     &            -(TF_zVmix(i,j,k,itrc)-TF_zVmix(i,j,k-1,itrc))
# ifdef MASKING
     &                                                 * rmask(i,j)
# endif
              enddo
            enddo
          endif
# ifdef DIAGNOSTICS_DIAPYCNAL
          if (itrc.le.NTA) then
            do k=0,N
              do i=Istr,Iend
                TF_zVmix(i,j,k,itrc)=TF_zVmix(i,j,k,itrc)+FC(i,k)
              enddo
            enddo
          endif
# endif
#endif /* DIAGNOSTICS_TS || DIAGNOSTICS_DIAPYCNAL */
