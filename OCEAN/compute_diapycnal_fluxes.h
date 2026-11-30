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
!----------------------------------------------------------
! Compute the product of the diffusive tracer fluxes with
! the adiabatic buoyancy gradient (on sigma-levels),
! interpolated at rho-points, per unit area:
!
!   TF_xHmix_rot = TF_xHmix * dbdx / (Hz dy)
!   TF_yHmix_rot = TF_yHmix * dbdy / (Hz dx)
!   TF_zHmix_rot = TF_zHmix * dbdz / (dx dy)
!   TF_zVmix_rot = TF_zVmix * dbdz / (dx dy)
!
! used to diagnose diapycnal fluxes (DIAGNOSTICS_DIAPYCNAL)
! This block is included in set_diags_diapycnal_tile
!----------------------------------------------------------
!
      do itrc=1,NTA
!
!----------------------------
! Vertical component
!----------------------------
!
        do j=JstrV-1,Jend
          do k=N,1,-1
            do i=IstrU-1,Iend
              cff=0.5*pm(i,j)*pn(i,j)
              TF_zHmix_rot(i,j,k,itrc)= cff *
     &                     ( TF_zHmix(i,j,k  ,itrc) * dbdz(i,j,k)
     &                     + TF_zHmix(i,j,k-1,itrc) * dbdz(i,j,k-1) )
              TF_zVmix_rot(i,j,k,itrc)= cff *
     &                     ( TF_zVmix(i,j,k  ,itrc) * dbdz(i,j,k)
     &                     + TF_zVmix(i,j,k-1,itrc) * dbdz(i,j,k-1) )
            enddo ! i
          enddo ! k
        enddo ! j

!----------------------------
! Horizontal components
!----------------------------

#  ifndef EW_PERIODIC
        if (WESTERN_EDGE) then
          imin=IstrU
        else
          imin=IstrU-1
        endif
        if (EASTERN_EDGE) then
          imax=Iend
        else
          imax=Iend+1
        endif
#  else
        imin=Istr-1
        imax=Iend+1
#  endif

#  ifndef NS_PERIODIC
        if (SOUTHERN_EDGE) then
          jmin=JstrV
        else
          jmin=JstrV-1
        endif
        if (NORTHERN_EDGE) then
          jmax=Jend
        else
          jmax=Jend+1
        endif
#  else
        jmin=Jstr-1
        jmax=Jend+1
#  endif

        do k=N,1,-1    !<-- k loop
!
! XI-component
!
          do j=Jstr,Jend
            do i=imin,imax
              cff = dbdx(i,j,k) * 2./(Hz(i,j,k)+Hz(i-1,j,k))
              rx(i,j) = TF_xHmix(i,j,k,itrc) * cff
#  ifdef MASKING
     &                              *umask(i,j)
#  endif
            enddo
          enddo

#  ifndef EW_PERIODIC
          if (WESTERN_EDGE) then
            do j=Jstr,Jend
              rx(imin-1,j)=rx(imin,j)
            enddo
          endif
          if (EASTERN_EDGE) then
            do j=Jstr,Jend
              rx(imax+1,j)=rx(imax,j)
            enddo
          endif
#  endif

          do j=Jstr,Jend
            do i=Istr,Iend
              TF_xHmix_rot(i,j,k,itrc)=0.5*(rx(i,j)+rx(i+1,j))*pn(i,j)
            enddo ! i
          enddo ! j
!
! ETA-component
!
          do j=jmin,jmax
            do i=Istr,Iend
              cff = dbdy(i,j,k) * 2./(Hz(i,j,k)+Hz(i,j-1,k))
              rx(i,j)=TF_yHmix(i,j,k,itrc) * cff
#  ifdef MASKING
     &                              *vmask(i,j)
#  endif
            enddo
          enddo

#  ifndef NS_PERIODIC
          if (SOUTHERN_EDGE) then
            do i=Istr,Iend
              rx(i,jmin-1)=rx(i,jmin)
            enddo
          endif
          if (NORTHERN_EDGE) then
            do i=Istr,Iend
              rx(i,jmax+1)=rx(i,jmax)
            enddo
          endif
#  endif

          do j=Jstr,Jend
            do i=Istr,Iend
              TF_yHmix_rot(i,j,k,itrc)=0.5*(rx(i,j)+rx(i,j+1))*pm(i,j)
            enddo ! i
          enddo ! j

        enddo   ! k loop

      enddo   ! itrc (active tracers)
