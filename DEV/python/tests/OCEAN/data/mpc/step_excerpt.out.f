      real rho1(0:Lm+1+padd_X,0:Mm+1+padd_E,N)
      real rho(0:Lm+1+padd_X,0:Mm+1+padd_E,N)
      common /ocean_rho1/rho1 /ocean_rho/rho
      real qp1(0:Lm+1+padd_X,0:Mm+1+padd_E,N)
      common /ocean_qp1/qp1
      real qp2
      parameter (qp2=0.0000172D0)
      integer*4 range
      integer*4 ntrds,trd,
     &        my_first,my_last, tile, my_iif
      integer*4 itrc
      character(len=30) cltra
      integer*4 omp_get_num_threads, omp_get_thread_num
      ntrds=omp_get_num_threads()
      trd=omp_get_thread_num()
C$OMP BARRIER
      range=(NSUB_X*NSUB_E+ntrds-1)/ntrds
      my_first=trd*range
      my_last=min(my_first + range-1, NSUB_X*NSUB_E-1)
C$OMP MASTER
      time=time_start+dt*float(iic-ntstart)
      tdays=(time-time_start+dt*float(ntstart-1))*sec2day
      nstp=1+mod(iic-ntstart,2)
      nrhs=nstp
      nnew=3
      if (synchro_flag) then
            call get_bry
        call get_vbc
        synchro_flag=.false.
      endif
C$OMP END MASTER
C$OMP BARRIER
      if (may_day_flag.ne.0) return
      do tile=my_first,my_last,+1
        call set_vbc (tile)
      enddo
C$OMP BARRIER
      do tile=my_last,my_first,-1
          call set_bry (tile)
        call rho_eos (tile)
        call set_HUV (tile)
        call diag(tile)
      enddo
C$OMP BARRIER
      do tile=my_first,my_last,+1
      enddo
C$OMP BARRIER
      do tile=my_last,my_first,-1
        call bulk_flux (tile)
      enddo
C$OMP BARRIER
C$OMP BARRIER
      if (may_day_flag.ne.0) return
      do tile=my_first,my_last,+1
        call lmd_vmix (tile)
        call omega (tile)
      enddo
C$OMP BARRIER
      do tile=my_last,my_first,-1
        call prsgrd (tile)
        call rhs3d (tile)
        call pre_step3d (tile)
      enddo
C$OMP BARRIER
      do tile=my_first,my_last,+1
        call uv3dmix_spg (tile)
        call set_avg (tile)
      enddo
C$OMP BARRIER
C$OMP MASTER
      nrhs=3
      nnew=3-nstp
      call output
C$OMP END MASTER
C$OMP BARRIER
      if (may_day_flag.ne.0) return
      return
      end
      subroutine step2D_thread()
      implicit none
      integer*4, parameter :: LLm0 = 41
      integer*4, parameter :: MMm0 = 42
      integer*4, parameter :: N = 32
      integer*4, parameter :: ntrc_pas = 0
      integer*4, parameter :: ntrc_subs = 0
      integer*4, parameter :: ntrc_substot = 0
      integer*4, parameter :: ntrc_sed = 0
      integer*4, parameter :: N_sl = 0
      integer*4, parameter :: NPP = 1
      integer*4, parameter :: NSUB_X = 1
      integer*4, parameter :: NSUB_E = NPP
      integer*4  LLm,Lm,MMm,Mm
      parameter (LLm=LLm0,  MMm=MMm0)
      integer*4 Lmmpi,Mmmpi,iminmpi,imaxmpi,jminmpi,jmaxmpi
      common /comm_setup_mpi1/ Lmmpi,Mmmpi
      common /comm_setup_mpi2/ iminmpi,imaxmpi,jminmpi,jmaxmpi
      integer*4, parameter :: NWEIGHT = 1000
      integer*4 stdout, padd_X,padd_E
      parameter (stdout=6)
      integer*4, parameter :: Np = N+1
      integer*4, parameter :: NpHz = (N+1+N_sl)
      parameter (Lm=LLm, Mm=MMm)
      parameter (padd_X=(Lm+2)/2-(Lm+1)/2)
      parameter (padd_E=(Mm+2)/2-(Mm+1)/2)
      integer*4, parameter :: NSA = 28
      integer*4, parameter :: size_XI = 7+(Lm+NSUB_X-1)/NSUB_X
      integer*4, parameter :: size_ETA = 7+(Mm+NSUB_E-1)/NSUB_E
      integer*4, parameter :: sse = size_ETA/Np
      integer*4, parameter :: ssz = Np/size_ETA
      integer*4, parameter :: se = sse/(sse+ssz)
      integer*4, parameter :: sz = 1-se
      integer*4, parameter :: N2d = size_XI*(se*size_ETA+sz*Np)
      integer*4, parameter :: N3d = size_XI*size_ETA*Np
      integer*4, parameter :: N3dHz = size_XI*size_ETA*NpHz
      real, parameter :: Vtransform = 2
      integer*4, parameter :: itemp = 1
      integer*4, parameter :: ntrc_temp = 1
      integer*4, parameter :: ntrc_salt = 1
      integer*4, parameter :: ntrc_bio = 0
      integer*4   ntrc_diats, ntrc_diauv, ntrc_diabio
      integer*4   ntrc_diavrt, ntrc_diaek, ntrc_diapv
      integer*4   ntrc_diaeddy, ntrc_surf
     &          , isalt
      parameter (isalt=itemp+1)
      parameter (ntrc_diabio=0)
      integer*4, parameter :: NTA = itemp+ntrc_salt
      integer*4, parameter :: NT = 
     &                        itemp+ntrc_salt+ntrc_pas+ntrc_bio+ntrc_sed
      integer*4, parameter :: NTot = NT
      parameter (ntrc_diats=0)
      parameter (ntrc_diauv=0)
      parameter (ntrc_diavrt=0)
      parameter (ntrc_diaek=0)
      parameter (ntrc_diapv=0)
      parameter (ntrc_diaeddy=0)
      parameter (ntrc_surf=0)
      real dtfast, time, time2, time_start, tdays, start_time
      character*19 date
      integer*4 iic, kstp, krhs, knew, next_kstp
     &      , iif, nstp, nrhs, nnew, nbstep3d
      logical PREDICTOR_2D_STEP
      common /time_indices/  dtfast, time, time2,time_start, tdays,
     &     start_time,
     &     iic, kstp, krhs, knew, next_kstp,
     &                       iif, nstp, nrhs, nnew, nbstep3d,
     &                       PREDICTOR_2D_STEP
      common /time_indices2/ date
