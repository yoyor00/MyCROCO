#include "cppdefs.h"
#if defined DIAGNOSTICS_KE


      subroutine set_diags_ek (tile)
      implicit none
      integer tile
# include "param.h"
# include "private_scratch.h"
# include "compute_tile_bounds.h"
      call set_diags_ek_tile (istr,iend,jstr,jend,tile)
      return
      end

      subroutine set_diags_ek_tile (istr,iend,jstr,jend,tile)
!
!
      USE croco_namelist, ONLY: dt
      implicit none
# include "param.h"
      integer istr,iend,jstr,jend, i,j, ilc, iflux,
     &     imin,imax,jmin,jmax,tile
# ifdef SOLVE3D
     &                       , itrc, k
# endif
      real cff,cff1,cff2,
     &     dH(N), jstri(2), istri(2),
     &     jendi(2), iendi(2)
# include "scalars.h"
# include "ncscrum.h"
# include "grid.h"
# include "ocean2d.h"
# include "ocean3d.h"
# include "work.h"
# include "diagnostics.h"
# include "diags_ek.h"
!# include "compute_auxiliary_bounds.h"
# include "compute_extended_bounds.h"


!--------------------------------------------------

# ifdef EW_PERIODIC
#  define IU_RANGE Istr,Iend
#  define IV_RANGE Istr,Iend
# else
#  define IU_RANGE Istr,IendR
#  define IV_RANGE IstrR,IendR
# endif
!
# ifdef NS_PERIODIC
#  define JU_RANGE Jstr,Jend
#  define JV_RANGE Jstr,Jend
# else
#  define JU_RANGE JstrR,JendR
#  define JV_RANGE Jstr,JendR
# endif

!--------------------------------------------------
! Compute first ekrate and ekol (not present in momentum budget)
!--------------------------------------------------

       do k=1,N

         do j=JU_RANGE
           do i=IU_RANGE
            work2d(i,j)=0.5 * (
     &           0.5*(Hz(i,j,k)+Hz(i-1,j,k))*u(i,j,k,nnew)**2
     &          -0.5*(Hz_bak(i,j,k)+Hz_bak(i-1,j,k))*u(i,j,k,nstp)**2)
     &                                        *om_u(i,j)*on_u(i,j)/dt
#  ifdef MASKING
     &                     *umask(i,j)
#  endif
           enddo
         enddo

         do j=JV_RANGE
           do i=IV_RANGE
            work2d2(i,j)=0.5 * (
     &           0.5*(Hz(i,j,k)+Hz(i,j-1,k))*v(i,j,k,nnew)**2
     &          -0.5*(Hz_bak(i,j,k)+Hz_bak(i,j-1,k))*v(i,j,k,nstp)**2)
     &                                        *om_v(i,j)*on_v(i,j)/dt
#  ifdef MASKING
     &                     *vmask(i,j)
#  endif
           enddo
         enddo

         do j=Jstr,Jend
           do i=Istr,Iend

            ekrate(i,j,k) = 0.5 * (
     &                         work2d(i  ,j  )
     &                       + work2d(i+1,j  )
     &                       + work2d2(i  ,j  )
     &                       + work2d2(i  ,j+1)
     &                      )


          enddo
        enddo
       enddo


      do k=1,N

         do j=JU_RANGE
           do i=IU_RANGE
            work2d(i,j)=0.5* (
     &                  (  0.5*(Hz_bak(i,j,k)+Hz_bak(i-1,j,k))
     &                   - 0.5*(Hz(i,j,k)+Hz(i-1,j,k))        )
     &                  * u(i,j,k,nstp) * u(i,j,k,nnew)
     &                                     )  *om_u(i,j)*on_u(i,j)/dt
#  ifdef MASKING
     &                     *umask(i,j)
#  endif
           enddo
         enddo

         do j=JV_RANGE
           do i=IV_RANGE
            work2d2(i,j)=0.5* (
     &                  (  0.5*(Hz_bak(i,j,k)+Hz_bak(i,j-1,k))
     &                   - 0.5*(Hz(i,j,k)+Hz(i,j-1,k))        )
     &                  * v(i,j,k,nstp) * v(i,j,k,nnew)
     &                                     )  *om_v(i,j)*on_v(i,j)/dt
#  ifdef MASKING
     &                     *vmask(i,j)
#  endif
           enddo
         enddo

         do j=Jstr,Jend
           do i=Istr,Iend

            ekvol(i,j,k) = 0.5 * (
     &                         work2d(i  ,j  )
     &                       + work2d(i+1,j  )
     &                       + work2d2(i  ,j  )
     &                       + work2d2(i  ,j+1)
     &                      )


          enddo
        enddo
      enddo

!--------------------------------------------------
! Compute other terms from the momentum budget
!--------------------------------------------------
       do k=1,N

         do j=JU_RANGE
           do i=IU_RANGE
            work2d(i,j)=0.5*(u(i,j,k,nstp)+u(i,j,k,nnew))
           enddo
         enddo

         do j=JV_RANGE
           do i=IV_RANGE
            work2d2(i,j)=0.5*(v(i,j,k,nstp)+v(i,j,k,nnew))
           enddo
         enddo

         do j=Jstr,Jend
           do i=Istr,Iend

            ekHadv(i,j,k) = 0.5 * (
     &       (MXadv(i  ,j  ,k,1)+ MYadv(i  ,j  ,k,1))*work2d(i  ,j)
     &      +(MXadv(i+1,j  ,k,1)+ MYadv(i+1,j  ,k,1))*work2d(i+1,j)
     &      +(MXadv(i  ,j  ,k,2)+ MYadv(i  ,j  ,k,2))*work2d2(i,j  )
     &      +(MXadv(i  ,j+1,k,2)+ MYadv(i  ,j+1,k,2))*work2d2(i,j+1)
     &                      )

            ekHdiff(i,j,k) = 0.5 * (
     &                         MHdiff(i  ,j  ,k,1) * work2d(i  ,j)
     &                       + MHdiff(i+1,j  ,k,1) * work2d(i+1,j)
     &                       + MHdiff(i  ,j  ,k,2) * work2d2(i,j  )
     &                       + MHdiff(i  ,j+1,k,2) * work2d2(i,j+1)
     &                      )


            ekVadv(i,j,k) = 0.5 * (
     &                         MVadv(i  ,j  ,k,1) * work2d(i  ,j)
     &                       + MVadv(i+1,j  ,k,1) * work2d(i+1,j)
     &                       + MVadv(i  ,j  ,k,2) * work2d2(i,j  )
     &                       + MVadv(i  ,j+1,k,2) * work2d2(i,j+1)
     &                      )

            ekCor(i,j,k) = 0.5 * (
     &                         MCor(i  ,j  ,k,1) * work2d(i  ,j)
     &                       + MCor(i+1,j  ,k,1) * work2d(i+1,j)
     &                       + MCor(i  ,j  ,k,2) * work2d2(i,j  )
     &                       + MCor(i  ,j+1,k,2) * work2d2(i,j+1)
     &                      )

            ekPrsgrd(i,j,k) = 0.5 * (
     &                        MPrsgrd(i  ,j  ,k,1) * work2d(i  ,j)
     &                      + MPrsgrd(i+1,j  ,k,1) * work2d(i+1,j)
     &                      + MPrsgrd(i  ,j  ,k,2) * work2d2(i,j  )
     &                      + MPrsgrd(i  ,j+1,k,2) * work2d2(i,j+1)
     &                      )

            ekHmix(i,j,k) = 0.5 * (
     &                    MHmix(i  ,j  ,k,1,3-nstp) * work2d(i  ,j)
     &                  + MHmix(i+1,j  ,k,1,3-nstp) * work2d(i+1,j)
     &                  + MHmix(i  ,j  ,k,2,3-nstp) * work2d2(i,j  )
     &                  + MHmix(i  ,j+1,k,2,3-nstp) * work2d2(i,j+1)
     &                      )

            ekVmix(i,j,k) = 0.5 * (
     &                         MVmix(i  ,j  ,k,1) * work2d(i  ,j)
     &                       + MVmix(i+1,j  ,k,1) * work2d(i+1,j)
     &                       + MVmix(i  ,j  ,k,2) * work2d2(i,j  )
     &                       + MVmix(i  ,j+1,k,2) * work2d2(i,j+1)
     &                      )


            ekVmix2(i,j,k) = 0.5 * (
     &                         MVmix2(i  ,j  ,k,1) * work2d(i  ,j)
     &                       + MVmix2(i+1,j  ,k,1) * work2d(i+1,j)
     &                       + MVmix2(i  ,j  ,k,2) * work2d2(i,j  )
     &                       + MVmix2(i  ,j+1,k,2) * work2d2(i,j+1)
     &                      )

# if defined DIAGNOSTICS_BARO
            ekBaro(i,j,k) = 0.5 * (
     &                         MBaro(i  ,j  ,k,1) * work2d(i  ,j)
     &                       + MBaro(i+1,j  ,k,1) * work2d(i+1,j)
     &                       + MBaro(i  ,j  ,k,2) * work2d2(i,j  )
     &                       + MBaro(i  ,j+1,k,2) * work2d2(i,j+1)
     &                      )
# endif
# if defined M3FAST
            ekfast(i,j,k) = 0.5 * (
     &                         Mfast(i  ,j  ,k,1) * work2d(i  ,j)
     &                       + Mfast(i+1,j  ,k,1) * work2d(i+1,j)
     &                       + Mfast(i  ,j  ,k,2) * work2d2(i,j  )
     &                       + Mfast(i  ,j+1,k,2) * work2d2(i,j+1)
     &                      )
# endif




          enddo
        enddo
       enddo

! ------- ------------- ------ ------ - -----

        do j=Jstr,Jend
          do i=Istr,Iend

          ekWind(i,j) = 0.5 * (ekwrkWind(i,j,1) + ekwrkWind(i+1,j,1))
     &                + 0.5 * (ekwrkWind(i,j,2) + ekwrkWind(i,j+1,2))


          ekDrag(i,j) = 0.5 * (ekwrkDrag(i,j,1) + ekwrkDrag(i+1,j,1))
     &                + 0.5 * (ekwrkDrag(i,j,2) + ekwrkDrag(i,j+1,2))


          enddo
         enddo

# ifdef BSTRESS_FAST
!
! With BSTRESS_FAST the bottom drag is applied in the fast mode: ekDrag
! is the work of the drag averaged over the fast steps (Mdrag), i.e.
! the drag part of ekfast (it is not part of ekVmix).
!
         do j=JU_RANGE
           do i=IU_RANGE
            work2d(i,j)=0.5*(u(i,j,1,nstp)+u(i,j,1,nnew))
           enddo
         enddo
         do j=JV_RANGE
           do i=IV_RANGE
            work2d2(i,j)=0.5*(v(i,j,1,nstp)+v(i,j,1,nnew))
           enddo
         enddo
         do j=Jstr,Jend
           do i=Istr,Iend
            ekDrag(i,j) = 0.5 * (
     &                         Mdrag(i  ,j  ,1,1) * work2d(i  ,j)
     &                       + Mdrag(i+1,j  ,1,1) * work2d(i+1,j)
     &                       + Mdrag(i  ,j  ,1,2) * work2d2(i,j  )
     &                       + Mdrag(i  ,j+1,1,2) * work2d2(i,j+1)
     &                      )
           enddo
         enddo
# endif



! ------- ------------- ------ ------ - -----
      return
      end
#else /* DIAGNOSTICS_KE*/
      subroutine set_diags_ek_empty
      end
#endif /* DIAGNOSTICS_KE */










