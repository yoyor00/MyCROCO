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
! Compute the norm of the 3D adiabatic buoyancy gradient
! at rho-points:
!
!   gradbuoy = sqrt( (db/dx)_z^2 + (db/dy)_z^2 + (db/dz)^2 )
!
! where the horizontal derivatives (db/dx)_z, (db/dy)_z are
! obtained from the sigma-derivatives dbdx, dbdy:
!
!   (db/dx)_z = (db/dx)_s - (dz/dx)_s * db/dz
!
! The global arrays dbdx, dbdy, dbdz are left untouched.
!
! used to diagnose diapycnal velocity and diffusivity
! (DIAGNOSTICS_DIAPYCNAL)
! This block is included in set_diags_diapycnal_tile
!----------------------------------------------------------
!
!
! Vertical component (interpolated from w- to rho-points)
!
      do k=1,N
        do j=Jstr,Jend
          do i=Istr,Iend
            gradbuoy(i,j,k)=(0.5*(dbdz(i,j,k)+dbdz(i,j,k-1)))**2
          enddo
        enddo
      enddo

#   ifndef EW_PERIODIC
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
#   else
      imin=Istr-1
      imax=Iend+1
#   endif

#   ifndef NS_PERIODIC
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
#   else
      jmin=Jstr-1
      jmax=Jend+1
#   endif

      do k=N,1,-1    !<-- k loop
!
! XI-component
!
        do j=Jstr,Jend
          do i=imin,imax
            dZx(i,j)=(z_r(i,j,k)-z_r(i-1,j,k))
     &                * 0.5 * (pm(i,j)+pm(i-1,j))
#   ifdef MASKING
     &                              *umask(i,j)
#   endif
            rx(i,j)=dbdx(i,j,k)
          enddo
        enddo

#   ifndef EW_PERIODIC
        if (WESTERN_EDGE) then
          do j=Jstr,Jend
            dZx(imin-1,j)=dZx(imin,j)
            rx (imin-1,j)=rx (imin,j)
          enddo
        endif
        if (EASTERN_EDGE) then
          do j=Jstr,Jend
            dZx(imax+1,j)=dZx(imax,j)
            rx (imax+1,j)=rx (imax,j)
          enddo
        endif
#   endif

        do j=Jstr,Jend
          do i=Istr,Iend
            cff = 0.5*(rx(i,j)+rx(i+1,j))
     &          - 0.5*(dZx(i,j)+dZx(i+1,j))
     &           *0.5*(dbdz(i,j,k)+dbdz(i,j,k-1))
            gradbuoy(i,j,k)=gradbuoy(i,j,k)+cff**2
          enddo
        enddo
!
! ETA-component
!
        do j=jmin,jmax
          do i=Istr,Iend
            dZx(i,j)=(z_r(i,j,k)-z_r(i,j-1,k))
     &                * 0.5 * (pn(i,j)+pn(i,j-1))
#   ifdef MASKING
     &                              *vmask(i,j)
#   endif
            rx(i,j)=dbdy(i,j,k)
          enddo
        enddo

#   ifndef NS_PERIODIC
        if (SOUTHERN_EDGE) then
          do i=Istr,Iend
            dZx(i,jmin-1)=dZx(i,jmin)
            rx (i,jmin-1)=rx (i,jmin)
          enddo
        endif
        if (NORTHERN_EDGE) then
          do i=Istr,Iend
            dZx(i,jmax+1)=dZx(i,jmax)
            rx (i,jmax+1)=rx (i,jmax)
          enddo
        endif
#   endif

        do j=Jstr,Jend
          do i=Istr,Iend
            cff = 0.5*(rx(i,j)+rx(i,j+1))
     &          - 0.5*(dZx(i,j)+dZx(i,j+1))
     &           *0.5*(dbdz(i,j,k)+dbdz(i,j,k-1))
            gradbuoy(i,j,k)=sqrt(gradbuoy(i,j,k)+cff**2)
          enddo
        enddo

      enddo   ! k loop
