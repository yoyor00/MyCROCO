

      real rho1(0:Lm+1+padd_X,0:Mm+1+padd_E,N)
      real rho(0:Lm+1+padd_X,0:Mm+1+padd_E,N)
      common /ocean_rho1/rho1 /ocean_rho/rho
      real qp1(0:Lm+1+padd_X,0:Mm+1+padd_E,N)
      common /ocean_qp1/qp1
      real qp2
      parameter (qp2=0.0000172)




      integer range
      integer ntrds,trd,
     &        my_first,my_last, tile, my_iif
      integer itrc
      character(len=30) cltra

      integer omp_get_num_threads, omp_get_thread_num

      ntrds=omp_get_num_threads()
      trd=omp_get_thread_num()
C$OMP BARRIER
      range=(NSUB_X*NSUB_E+ntrds-1)/ntrds
      my_first=trd*range
      my_last=min(my_first + range-1, NSUB_X*NSUB_E-1)

C$OMP MASTER
      time=time_start+dt*float(iic-ntstart)
      ! tdays: elapsed days since the run's true start (restart-invariant)
      tdays=(time-time_start+dt*float(ntstart-1))*sec2day

      nstp=1+mod(iic-ntstart,2)
      nrhs=nstp
      nnew=3




!
! Model input block: read forcing/climatology data from netCDF files.
!------ ----- ------ ---- ------------------- ---- ---- ------ ------
!
      if (synchro_flag) then
            call get_bry
        call get_vbc
        synchro_flag=.false.
      endif  !<-- synchro_flag
C$OMP END MASTER
C$OMP BARRIER


      if (may_day_flag.ne.0) return  !-->  EXIT


! set_vbc ahead of set_bry/ana_bry below which need patm2d 
! (OBC_PATM inverse-barometer correction) already
! up to date rather than lagging by one step
      do tile=my_first,my_last
        call set_vbc (tile)
      enddo
C$OMP BARRIER
      do tile=my_first,my_last
          call set_bry (tile)


        call rho_eos (tile)
        call set_HUV (tile)
        call diag(tile)


      enddo
C$OMP BARRIER
      do tile=my_first,my_last
      enddo
C$OMP BARRIER



      do tile=my_first,my_last
        call bulk_flux (tile)
      enddo
C$OMP BARRIER

C$OMP BARRIER

      if (may_day_flag.ne.0) return  !-->  EXIT



      do tile=my_first,my_last
        call lmd_vmix (tile)
        call omega (tile)
      enddo
C$OMP BARRIER

      do tile=my_first,my_last
        call prsgrd (tile)
        call rhs3d (tile)
        call pre_step3d (tile)
      enddo
C$OMP BARRIER

      do tile=my_first,my_last
        call uv3dmix_spg (tile)

!---------------------------

        call set_avg (tile)
      enddo

C$OMP BARRIER
C$OMP MASTER


      nrhs=3
      nnew=3-nstp


!
! Output block: write restart/history files.
!
      call output

C$OMP END MASTER
C$OMP BARRIER

      if (may_day_flag.ne.0) return  !-->  EXIT


      return
      end
!
!====================================================================
!                   subroutine step2D_thread
!====================================================================
!
      subroutine step2D_thread()

      implicit none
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
!----------------------------------------------------------------------
! Dimensions of Physical Grid and array dimensions
!----------------------------------------------------------------------
! LLm,MMm  Number of the internal points of the PHYSICAL grid.
!          in the XI- and ETA-directions [physical side boundary
!          points and peroodic ghost points (if any) are excluded].
! N        Number of vertical levels.
!
      integer, parameter :: LLm0 = 41
      integer, parameter :: MMm0 = 42
      integer, parameter :: N = 32
!
!----------------------------------------------------------------------
! ABL1D
!----------------------------------------------------------------------
!
!----------------------------------------------------------------------
! Tides
!----------------------------------------------------------------------
!
!----------------------------------------------------------------------
! Point sources, Stations
!----------------------------------------------------------------------

!
!----------------------------------------------------------------------
! Number of tracers
!----------------------------------------------------------------------
      integer, parameter :: ntrc_pas = 0
      integer, parameter :: ntrc_subs = 0
      integer, parameter :: ntrc_substot = 0
      integer, parameter :: ntrc_sed = 0
!
!----------------------------------------------------------------------
! Number of sediment layer
!----------------------------------------------------------------------



!
!----------------------------------------------------------------------
! Number of layers in Sediment (SL)
!----------------------------------------------------------------------
      integer, parameter :: N_sl = 0

!----------------------------------------------------------------------
! Max time increment for computing bottom stress at the 3D fast time
! steps
!----------------------------------------------------------------------

!
!----------------------------------------------------------------------
! MPI related variables
!----------------------------------------------------------------------
! Domain subdivision parameters
! NPP            Maximum allowed number of parallel threads;
! NSUB_X,NSUB_E  Number of SHARED memory subdomains in XI/ETA directions;
! NNODES         Total number of MPI processes (nodes);
! NP_XI,NP_ETA   Number of MPI subdomains in XI/ETA directions;
      integer, parameter :: NPP = 1
      integer, parameter :: NSUB_X = 1
      integer, parameter :: NSUB_E = NPP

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
! Parameters not modified by USER
!
!======================================================================

      integer  LLm,Lm,MMm,Mm
      parameter (LLm=LLm0,  MMm=MMm0)

!
!----------------------------------------------------------------------
! MPI related variables
!----------------------------------------------------------------------
      integer Lmmpi,Mmmpi,iminmpi,imaxmpi,jminmpi,jmaxmpi
      common /comm_setup_mpi1/ Lmmpi,Mmmpi
      common /comm_setup_mpi2/ iminmpi,imaxmpi,jminmpi,jmaxmpi


!
!----------------------------------------------------------------------
! Number maximum of weights for the barotropic mode
!----------------------------------------------------------------------
!
      integer, parameter :: NWEIGHT = 1000

!
!----------------------------------------------------------------------
! Derived dimension parameters
!----------------------------------------------------------------------
!
      integer stdout, padd_X,padd_E
      parameter (stdout=6)
      integer, parameter :: Np = N+1
      integer, parameter :: NpHz = (N+1+N_sl)
      parameter (Lm=LLm, Mm=MMm)
      parameter (padd_X=(Lm+2)/2-(Lm+1)/2)
      parameter (padd_E=(Mm+2)/2-(Mm+1)/2)

      integer, parameter :: NSA = 28
      integer, parameter :: size_XI = 7+(Lm+NSUB_X-1)/NSUB_X
      integer, parameter :: size_ETA = 7+(Mm+NSUB_E-1)/NSUB_E
      integer, parameter :: sse = size_ETA/Np
      integer, parameter :: ssz = Np/size_ETA
      integer, parameter :: se = sse/(sse+ssz)
      integer, parameter :: sz = 1-se
      integer, parameter :: N2d = size_XI*(se*size_ETA+sz*Np)
      integer, parameter :: N3d = size_XI*size_ETA*Np
      integer, parameter :: N3dHz = size_XI*size_ETA*NpHz

!
!----------------------------------------------------------------------
! I/O : flag for type sigma vertical transformation
!----------------------------------------------------------------------
!
      real, parameter :: Vtransform = 2


!
!----------------------------------------------------------------------
! Number of tracers
!----------------------------------------------------------------------
!
!
      integer, parameter :: itemp = 1
      integer, parameter :: ntrc_temp = 1
      integer, parameter :: ntrc_salt = 1

      integer, parameter :: ntrc_bio = 0





!
!----------------------------------------------------------------------
! Tracer identification indices
!----------------------------------------------------------------------
!
      integer   ntrc_diats, ntrc_diauv, ntrc_diabio
      integer   ntrc_diavrt, ntrc_diaek, ntrc_diapv
      integer   ntrc_diaeddy, ntrc_surf
     &          , isalt
!


!
! ================  Parameters  =====================
!

      parameter (isalt=itemp+1)

!
! ===  BIOLOGY  ===
!
      parameter (ntrc_diabio=0)

!
! Total number of active tracers
!
      integer, parameter :: NTA = itemp+ntrc_salt
!
! Total number of tracers
!
      integer, parameter :: NT = itemp+ntrc_salt+ntrc_pas+ntrc_bio+ntrc_sed
      integer, parameter :: NTot = NT



!
! ===  u,v and tracer equations Diagnostics  ===
      parameter (ntrc_diats=0)
      parameter (ntrc_diauv=0)
      parameter (ntrc_diavrt=0)
      parameter (ntrc_diaek=0)
      parameter (ntrc_diapv=0)
      parameter (ntrc_diaeddy=0)
      parameter (ntrc_surf=0)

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
! This is include file "scalars.h"
!---------------------------------
!
!  The following common block contains time variables and indices
! for 2D (k-indices) and 3D (n-indices) computational engines. Since
! they are changed together, they are placed into the same cache line
! despite their mixed type, so that only one cachene is being
! invalidated and has to be propagated accross the cluster.
!
! Note that the real values are placed first into the common block
! before the integer variables. This is done to prevent the
! possibility of misallignment of the 8-byte objects in the case
! when an uneven number of 4-byte integers is placed before a 8-byte
! real (in the case when default real size is set to 8bytes).
! Thought misallignment is not formally a violation of fortran
! standard, it may cause performance degradation and/or make compiler
! issue a warning message (Sun, DEC Alpha) or even crash (Alpha).
!
! time        Time since initialization [seconds];
! time_start  Initialization time [seconds];
! tdays       Time since initialization [days];
! dtfast      Time step for 2D (barotropic) mode [seconds];
!
      real dtfast, time, time2, time_start, tdays, start_time
      character*19 date
      integer iic, kstp, krhs, knew, next_kstp
     &      , iif, nstp, nrhs, nnew, nbstep3d

      logical PREDICTOR_2D_STEP
      common /time_indices/  dtfast, time, time2,time_start, tdays,
     &     start_time,
     &     iic, kstp, krhs, knew, next_kstp,
     &                       iif, nstp, nrhs, nnew, nbstep3d,

     &                       PREDICTOR_2D_STEP
      common /time_indices2/ date

!
! Slowly changing variables: these are typically set in the beginning
! of the run and either remain unchanged, or are changing only in
! association with the I/0.
!
! xl, el   Physical size (m) of domain box in the XI-,ETA-directions.
!
!
! sc_r     S-coordinate independent variable, [-1 < sc < 0] at
!             vertical RHO-points
! sc_w     S-coordinate independent variable, [-1 < sc < 0] at
