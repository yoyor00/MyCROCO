! Copyright (C) 2024-2026 IFREMER
! License: CeCILL-C
! See LICENSES/LICENSE_LAGRANGIAN_FOIL.txt

MODULE lagr_trajinitsave
   !!======================================================================
   !!                   ***  MODULE lagr_trajinitsave  ***
   !! Initialisation and saving of particles position
   !! Read circle or rectangle boundaries to calculate initial position,
   !! or directly real position in netcdf file
   !! Save in a netcdf file
   !&E       !  01-2012 (M. Huret) separation from traject3d
   !&E
   !&E Description :
   !&E    traj_init3d
   !&E    traj_save3d
   !&E
   !&E ** History :
   !&E       !  2011-10 (T. Odaka, M. Huret, V. Garnier) Introduction of MPI
   !&E       !  2012-01 (M. Huret) Read netcdf
   !&E       !  2014-12 (M. Honnorat) Adapt for IBM upgrade
   !&E       !  2024    (M. Caillaud, D. Gourves) Coupled with CROCO
   !&3
   !!======================================================================
#include "cppdefs.h"
#include "lagr_macros.h"
#ifdef LAGRANGIAN

   !! * Modules used
#ifdef MPI
   USE mpi
#endif
   USE lagr_hydro_interface !, ONLY : LLm,MMm, mynode, NNODES
   USE lagr_comtraj, ONLY: rsh, rlg, riosh, lchain, rg_valmanq_io, dg_valmanq_io, &
                           imin, imax, jmin, jmax, kmax
   USE ionc4, ONLY: ionc4_createfile_traj, ionc4_createvar_traj, &
                    ionc4_write_time, ionc4_sync, ionc4_close, &
                    ionc4_write_trajt, ionc4_read_dimtraj, &
                    ionc4_read_trajt, ionc4_openr, ionc4_init, ionc4_read_dimt, &
                    ionc4_var_exists, ionc4_read_time, ionc4_open

   IMPLICIT NONE

#ifdef MPI
#  include "mpi_cpl.h"
#endif

   PRIVATE

   !! * Accessibility
   PUBLIC   :: LAGRANGIAN_init          ! routine called by lagrangian_init_main, ibm_init
   PUBLIC   :: traj_save3d              ! routine called by LAGRANGIAN_update
   PUBLIC   :: init_patch

   !! * Shared module variables
   !! * Private variables

CONTAINS

   !!======================================================================
   SUBROUTINE init_patch(patch, nb_part)

      !&E---------------------------------------------------------------------
      !&E                 ***  ROUTINE init_patch  ***
      !&E
      !&E ** Purpose : Routine to init a patch object
      !&E
      !&E ** Called by : LAGRANGIAN_init, ibm_3d
      !&E
      !&E ** External calls : ADD_ALL_MPI_INT
      !&E
      !&E ** History :
      !&E       !  2015-01 (M. Honnorat) IBM upgrade
      !&E       !  2024    (M. Caillaud, D. Gourves) Coupled with CROCO
      !&E---------------------------------------------------------------------
      !! * Modules used
      USE lagr_comtraj, ONLY: type_patch
#ifdef MPI
      USE lagr_trajmpi, ONLY: ADD_ALL_MPI_INT
#endif
      !! * Arguments
      TYPE(type_patch), INTENT(inout)  :: patch
      INTEGER, INTENT(in)     :: nb_part

      !! * Local declarations
      INTEGER                          :: nb_part_total
      INTEGER                          :: nb_part_alloc

      !!----------------------------------------------------------------------
      !! * Executable part
      IF (nb_part > 0) THEN
         nb_part_alloc = patch%nb_part_batch*(INT(nb_part/patch%nb_part_batch) + 1)
      ELSE
         nb_part_alloc = 0
      END IF
      patch%nb_part_alloc = nb_part_alloc

      ! Allocation of particles of each patch
      ALLOCATE (patch%particles(patch%nb_part_alloc))

      patch%particles(:) = patch%init_particle  ! get the default value of lagr_comtraj,
      ! some were updated in LAGRANGIAN_init
      nb_part_total = nb_part

#ifdef MPI
      CALL ADD_ALL_MPI_INT(nb_part_total)
#endif
      patch%nb_part_total = nb_part_total
      patch%nb_part_max = nb_part_total    ! Will be overwritten in ibm_init

   END SUBROUTINE init_patch

   !!======================================================================
   SUBROUTINE tool_latlon2ij_global(longitude, latitude, i_out, j_out)
      !&E---------------------------------------------------------------------
      !&E                 ***  SUBROUTINE tool_latlon2ij_global  ***
      !&E
      !&E ** Purpose : convert geographic coordinates into (i,j) grid indices,
      !&E              precisely AND identically on every MPI rank -- for
      !&E              patch-boundary/extent definitions (rectangle corners,
      !&E              circle center), which unlike per-particle positions
      !&E              must be the SAME on every rank (they drive the
      !&E              decomposition-independent release grid every patch
      !&E              type relies on).
      !&E
      !&E ** Called by : LAGRANGIAN_init
      !&E
      !&E ** Description : every rank runs tool_latlon2ij's precise local
      !&E              search; exactly one rank's tile actually contains the
      !&E              point (found_local=.TRUE. there), so that rank's exact
      !&E              answer is broadcast to every other rank via MPI. If NO
      !&E              rank finds it, the point is genuinely outside the
      !&E              domain -- a patch-configuration error, not something
      !&E              to silently paper over with an approximation, so this
      !&E              stops the run with a clear message.
      !&E
      !&E---------------------------------------------------------------------
      !! * Modules used
      USE lagr_trajectools, ONLY: tool_latlon2ij
      USE lagr_comtraj, ONLY: ierrorlog, file_patch
      IMPLICIT NONE

      !! * Arguments
      REAL(KIND=rlg), INTENT(in)  :: longitude, latitude
      REAL(KIND=rsh), INTENT(out) :: i_out, j_out

      !! * Local declarations
      LOGICAL :: found_local, found_anywhere
#ifdef MPI
      INTEGER :: my_candidate, winner_rank, ierr_mpi
#endif
      !!----------------------------------------------------------------------
      !! * Executable part

      CALL tool_latlon2ij(longitude, latitude, i_out, j_out, found_local=found_local)

#ifdef MPI
      ! Lowest-numbered rank that actually found it, deterministically
      ! (avoids any race if the point sits exactly on a tile boundary and
      ! more than one rank's local search happens to claim it).
      my_candidate = MERGE(mynode, HUGE(mynode), found_local)
      CALL MPI_ALLREDUCE(my_candidate, winner_rank, 1, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr_mpi)
      found_anywhere = (winner_rank /= HUGE(mynode))

      IF (found_anywhere) THEN
         ! i_out/j_out are REAL(kind=rsh) = double precision (rsh=8, see
         ! lagr_comtraj.F90) -- MPI_DOUBLE_PRECISION, not MPI_REAL, to match.
         CALL MPI_Bcast(i_out, 1, MPI_DOUBLE_PRECISION, winner_rank, MPI_COMM_WORLD, ierr_mpi)
         CALL MPI_Bcast(j_out, 1, MPI_DOUBLE_PRECISION, winner_rank, MPI_COMM_WORLD, ierr_mpi)
      END IF
#else
      found_anywhere = found_local
#endif

      IF (.NOT. found_anywhere) THEN
         WRITE (ierrorlog, *) 'Function tool_latlon2ij_global : position (', longitude, ',', latitude, &
            ') is outside the domain grid -- check the patch definition in file :', trim(file_patch)
         WRITE (ierrorlog, *) 'The simulation is stopped'
         CALL_MPI MPI_FINALIZE(ierr_mpi)
         STOP
      END IF

   END SUBROUTINE tool_latlon2ij_global

   !!======================================================================
   SUBROUTINE LAGRANGIAN_init(xe, Istr, Iend, Jstr, Jend)

      !&E---------------------------------------------------------------------
      !&E                 ***  ROUTINE traj_init3d  ***
      !&E
      !&E ** Purpose : Read file traject.dat to initialize trajectories variables.
      !&E              There are three type of inputs patches : circle patch, rectangular patch
      !&E              and a netcdf patch. Depending on Lagrangian or Foil to fulfill patch info
      !&E
      !&E ** Description :
      !&E
      !&E ** Called by :  lagrangian_init_main
      !&E
      !&E ** External calls : h0int,xeint,loc_h0,update_htot,update_wz,compute_dsig_dcuds
      !&E                     ztosiggen,hc_sigint,tool_latlon2ij,tool_latlon2ij_global
      !&E                     set_htot_bc,define_pos,patch_list_append,init_mpi_type_particle
      !&E                     init_patch
      !&E
      !&E
      !&E ** History :
      !&E       !  12-2006 (M. Chiffle, V. Garnier)  Original code
      !&E       !  05-2010 (M. Sourisseau)  Introduction of derivate type
      !&E       !  01-2011 (M. Huret)  Adaptation to siggen
      !&E       !  2011-11 (V. Garnier) Spatial extension of ssh(Istrm2:Iendp2,Jstrm2:Jendp2)
      !&E       !  2024    (M. Caillaud, D. Gourves) Coupled with CROCO
      !&E       !  2024    (D. Gourves) Add reading FOIL patch data for individual variability for DEB-IBM
      !&E---------------------------------------------------------------------
      !! * Modules used

      USE lagr_hydro_interface !,  ONLY : pi,stdout,start_time, &
      !          Eradius,h,latr,lonu,latv,sc_r,sc_w,N, lagrangianname
      USE lagr_trajectools, ONLY: h0int, xeint, loc_h0, update_htot, update_wz, compute_dsig_dcuds, &
                                  ztosiggen, hc_sigint, tool_latlon2ij, &
                                  set_htot_bc, define_pos, is_local_position
#ifdef MPI
      USE lagr_trajmpi, ONLY: MPI_glob2loc, MPI_loc2glob
      USE lagr_comtraj, ONLY: init_mpi_type_particle
#endif
      USE lagr_comtraj, ONLY: patch_list_append, patches, type_patch, file_patch, &
                              dir_pathout, dtz, hdiff, transport_min_depth, hadv, dtsave_traj, reproducibility
      USE lagr_comtraj, ONLY: lagrangian_restart
      USE lagr_comtraj, ONLY: dsigu, dsigw, kmax, ierrorlog, iscreenlog
      USE lagr_comtraj, ONLY: wz
      USE lagr_comtraj, ONLY: type_position
      USE croco_namelist, ONLY: end_date
      USE tools_calendar, ONLY: tool_datosec, tool_sectodat

      !! * Arguments
      ! xe already sliced to the correct zeta time level (knew) by the
      ! caller (lagr_plug_croco.F90) - see lagr_traject3d.F90's LAGRANGIAN_update.
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(in) :: xe
      INTEGER, INTENT(in) :: Istr, Iend, Jstr, Jend

      !! * Local declarations
      ! For reading input file
      INTEGER                                     :: idimt                    ! Read last time in restart file
      LOGICAL                                     :: ex, l_posit, found_restart_var
      INTEGER                                     :: lstr, lenstr
      CHARACTER(LEN=5)                            :: comment
      CHARACTER(LEN=19)                           :: dateread

      TYPE(type_patch), POINTER                   :: new_patch, patch

      ! Time info of patches
      REAL(KIND=rlg)                              :: t_traj_beg, t_traj_end
      REAL(KIND=rlg)                              :: time_end

      ! Indexes for loops
      CHARACTER(LEN=lchain)                       :: rec
      INTEGER                                     :: eof, i, j, k, nn, npa, m1, m2, kk, l, ivar
      CHARACTER(LEN=16), DIMENSION(10)             :: required_restart_vars

      ! For circle patch, center of the circle patch
      REAL(KIND=rsh)                              :: dxc, dyc
      REAL(KIND=rsh)                              :: fi, radeg, ray_patch, phimin, phimax
      REAL(KIND=rsh)                              :: xpos_patch, ypos_patch
      REAL(KIND=rsh)                              :: rx, ry, dl

      ! Decomposition-independent rank of a circle-patch grid cell
      ! among only the cells that fall inside the circle, so every rank
      ! computes the same values without any MPI communication.
      INTEGER, ALLOCATABLE, DIMENSION(:, :)       :: circle_rank
      INTEGER                                     :: n_circle_cells

      ! To read data from rectangular patch
      REAL(KIND=rlg)                              :: gmin, gmax
      REAL(KIND=rsh)                              :: x_tmp, y_tmp

      ! Position indexes for particles and their number
      INTEGER                                     :: imin_patch, imax_patch, &
                                                     jmin_patch, jmax_patch, &
                                                     kmin_patch, kmax_patch
      INTEGER                                     :: istep_patch, jstep_patch, kstep_patch
      INTEGER                                     :: nb_patch, nb_part_nc, nb_part_intro, nbpart_patch
      CHARACTER(LEN=19)                           :: species
      INTEGER                                     :: nb_part

      ! Type of the current patch (1=circle, 2=rectangle, 3=netcdf), read at
      ! the start of each patch block -- patches of different types can be
      ! mixed within a single file_patch file.
      INTEGER                                     :: itypepatch

      ! Used to derive a decomposition-independent NUM for circle/rectangle
      ! patches, from a particle's (i, j, k) position in the patch's release
      ! grid instead of a rank-cumulative offset -- see the comments at each
      ! assignment of particles(...)%num below.
      INTEGER                                     :: n_i_total, n_depth_levels
      INTEGER                                     :: i_index, j_index, k_index

      ! Variables to fix horizontal and vertical position
      REAL(KIND=rsh)                              :: xtemp, ytemp, xe_lag, h0_lag
      REAL(KIND=rsh)                              :: d3, kint, spos, hc_sig_lag

      ! FOIL
#ifdef FOIL
      INTEGER                                     :: AgeClass, stage
      REAL(KIND=rlg)                              :: size, density, super, age
      REAL(KIND=rlg)                              :: E_deb, H_deb, R_deb, Gam_deb
#endif
      ! To read data from netcdf patch
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)   :: lon_nc, lat_nc, depth_nc, num_nc, spos_nc
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)   :: xpos_nc, ypos_nc
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)   :: flag_nc
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)   :: tot_depth_nc
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)   :: xe_nc

      !  parameters for interpolation at particle location
      REAL(KIND=rsh)                              :: px, py
      INTEGER                                     :: igg, idd, jbb, jhh, hlb, hlt, hrb, hrt
      INTEGER                                     :: ierr
      ! To save a local and global position of particle for MPI and Sequential compatibility
      TYPE(type_position)                         :: pos, pos1, pos2

      ! MPI parameters
      INTEGER                                     :: proc_mpi, ierr_mpi

      REAL(KIND=rlg), DIMENSION(5)                 :: buff_mpi

      NAMELIST /namtraj/ file_patch, dir_pathout, dtsave_traj
      NAMELIST /namrestart/ lagrangian_restart
      NAMELIST /namreproducibility/ reproducibility
      NAMELIST /namtrajadiff/ hadv, dtz, hdiff, transport_min_depth

# include "compute_auxiliary_bounds.h"
      !!----------------------------------------------------------------------
      !! * Executable part

      !translate some variables from MARS to CROCO
      !-------------------------------------------
      iscreenlog = stdout
      ierrorlog = stdout
      imin = 1
      jmin = 1
      imax = LLm
      jmax = MMm
      kmax = N

      time_end = tool_datosec(end_date)

      !init ionc4
      !----------
      CALL ionc4_init()

      !ALLOC VAR
      !----------
      CALL ALLOC_VAR()

      !Compute sigma parameters
      !------------------------
      CALL compute_dsig_dcuds()

      !update water level
      !------------------
      CALL update_htot(Istr, Iend, Jstr, Jend, IstrU, JstrV)
      CALL set_htot_bc(Istr, Iend, Jstr, Jend, IstrU, JstrV)

      !update wz
      !------------------
      CALL update_wz(Istr, Iend, Jstr, Jend)
#ifdef MPI
      CALL exchange_w3d_tile(Istr, Iend, Jstr, Jend, wz(START_2D_ARRAY, 0))
#endif

      ! Open paralag.txt file, given in croco.in file
      !------------------
      lstr = lenstr(lagrangianname)
      OPEN (50, file=lagrangianname(1:lstr), status='old', form='formatted', access='sequential')
      READ (50, namtraj)
      READ (50, namrestart)
      READ (50, namreproducibility)
      READ (50, namtrajadiff)

      dtsave_traj = dtsave_traj*3600.0_rlg

      ! save into simu.log
      !-------------------
      IF_MPI(MASTER) THEN
      WRITE (iscreenlog, *) ' '
      WRITE (iscreenlog, *) ' '
      WRITE (iscreenlog, *) ' '
      WRITE (iscreenlog, *) '**************************************************'
      WRITE (iscreenlog, *) '***************** TRAJ_INIT3D.F90 ****************'
      WRITE (iscreenlog, *) '**************************************************'
      WRITE (iscreenlog, *) ' '
      WRITE (iscreenlog, *) 'fichier definissant les caracteristiques des trajectoires : ', trim(file_patch)
      ENDIF_MPI

      ! Make sure the trajectory file is correct
      INQUIRE (file=file_patch, exist=ex)
      IF (.NOT. ex) THEN
         PRINT *, "Trajectory file '"//trim(file_patch)//"' does not exist."
         PRINT *, "Check in 'paralag.txt' "
         PRINT *, "Simulation stopped."
         CALL_MPI MPI_FINALIZE(ierr_mpi)
         STOP
      END IF

      OPEN (49, file=file_patch, form='formatted')
      comment = 'debut'
      DO WHILE (comment /= '*****')
         READ (49, '(a)', iostat=eof) comment
      END DO

      nb_patch = 0
      DO WHILE (eof == 0)
         READ (49, '(a)', iostat=eof) comment
         IF ((comment == '*****') .AND. (eof == 0)) nb_patch = nb_patch + 1
      END DO
      IF_MPI(MASTER) THEN
      WRITE (iscreenlog, *) 'Number of patches for estimation of trajectories = ', nb_patch
      ENDIF_MPI

      ! Rewind
      REWIND (49)
      comment = 'debut'
      DO WHILE (comment /= '*****')
         READ (49, '(a)', iostat=eof) comment
      END DO

      ! Loop over patches in trajectory file
      DO npa = 1, nb_patch

         ! Create new patch data structure
         new_patch => patch_list_append(patches)

         ! Read name of patch
         READ (49, '(a)', iostat=eof) new_patch%name

         ! Read type of this patch (1=circle, 2=rectangle, 3=netcdf) -- patches
         ! of different types can be mixed within a single file_patch file.
         READ (49, *, iostat=eof) itypepatch
         IF (itypepatch /= 1 .AND. itypepatch /= 2 .AND. itypepatch /= 3) THEN
            PRINT *, "Type of trajectory is not defined correctly for patch number", npa
            PRINT *, "Must be 1 (circle patch), 2 (rectangle patch) or 3 (Netcdf)"
            PRINT *, "Simulation stopped."
            CALL_MPI MPI_FINALIZE(ierr_mpi)
            STOP
         END IF

         IF (lagrangian_restart .AND. itypepatch /= 3) THEN
            IF_MPI(MASTER) THEN
            WRITE (iscreenlog, *) ' '
            WRITE (iscreenlog, *) 'WARNING : PATCH NUMBER : ', npa
            WRITE (iscreenlog, *) 'lagrangian_restart = .TRUE. is only supported for NetCDF patches (type 3).'
            WRITE (iscreenlog, *) 'Current patch type is ', itypepatch, ' (1=circle, 2=rectangle).'
            WRITE (iscreenlog, *) 'Set lagrangian_restart to .FALSE. or use a type-3 restart patch.'
            WRITE (iscreenlog, *) 'Simulation stopped.'
            ENDIF_MPI
            CALL_MPI MPI_FINALIZE(ierr_mpi)
            STOP
         END IF

         ! Read starting date of trajectory
         READ (49, '(a)', iostat=eof) dateread
         t_traj_beg = tool_datosec(dateread)
         IF (t_traj_beg < start_time) THEN
            IF_MPI(MASTER) THEN
            WRITE (iscreenlog, *) ' '
            WRITE (iscreenlog, *) 'WARNING : PATCH NUMBER : ', npa
            WRITE (iscreenlog, *) 'WARNING : Starting date ', trim(dateread), ' is uncorrect (before start of simulation).'
            WRITE (iscreenlog, *) 'WARNING : Consequently patch starts with departure of 3D run on ' &
               , tool_sectodat(start_time)
            ENDIF_MPI
            t_traj_beg = start_time
         END IF
         IF (t_traj_beg > time_end) THEN
            IF_MPI(MASTER) THEN
            WRITE (iscreenlog, *) ' '
            WRITE (iscreenlog, *) 'WARNING : PATCH NUMBER : ', npa
            WRITE (iscreenlog, *) 'WARNING : Starting date ', trim(dateread), ' is uncorrect (after end of simulation).'
            WRITE (iscreenlog, *) 'WARNING : Consequently patch will not be activated'
            ENDIF_MPI
         END IF

         ! Read ending date of trajectory
         READ (49, '(a)', iostat=eof) dateread
         t_traj_end = tool_datosec(dateread)
         IF (t_traj_end < start_time .OR. t_traj_end > time_end) THEN
            IF_MPI(MASTER) THEN
            WRITE (iscreenlog, *) ' '
            WRITE (iscreenlog, *) 'WARNING : PATCH NUMBER : ', npa
            WRITE (iscreenlog, *) 'WARNING : Ending date ', trim(dateread), ' is uncorrect (after 3D simulation ending).'
            WRITE (iscreenlog, *) 'WARNING : Consequently trajectory ends with run on ' &
               , tool_sectodat(time_end)
            ENDIF_MPI
            t_traj_end = time_end
         END IF

         new_patch%t_beg = t_traj_beg
         new_patch%t_end = t_traj_end
         new_patch%t_save = t_traj_beg

         ! Read output file
         READ (49, '(a)', iostat=eof) rec
         kk = index(rec, ',|')
         IF (kk > 0) THEN
            new_patch%file_out = trim(dir_pathout)//rec(1:kk - 1)
         ELSE
            new_patch%file_out = trim(dir_pathout)//rec
         END IF

         ! Number of particles set at each exact initial position (x,y,z)
         READ (49, *, iostat=eof) nb_part_intro

         ! Type of vertical behavior (integer):
         READ (49, *, iostat=eof) new_patch%init_particle%itypevert

         new_patch%init_particle%hadv = hadv  ! hor. transport (or not),
         ! common to all particles of a patch

         IF_MPI(MASTER) THEN
         WRITE (iscreenlog, *) 'PATCH NUMBER : ', npa, new_line(''), &
            '   trajectory from '//trim(tool_sectodat(t_traj_beg)), new_line(''), &
            '                to '//trim(tool_sectodat(t_traj_end)), new_line(''), &
            '   with a ', dtsave_traj/3600.0_rlg, 'hours time step.'
         ENDIF_MPI

         ! Depending on this patch's type, initialise it with the right method
         IF (itypepatch == 1) THEN

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! Initialize circle patches
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            ! Spatial extension of initial patch in indexes or long. lati. ?
            READ (49, *, iostat=eof) l_posit

            ! Read location of initial patch
            IF (l_posit) THEN
               READ (49, *, iostat=eof) imin_patch, jmin_patch
               IF (imin_patch < imin .OR. imin_patch > imax) THEN
                  PRINT *, 'LOCATION OUT OF THE DOMAIN'
                  PRINT *, 'Have a look at file ', trim(file_patch), ' patch number', new_patch%id
                  imin_patch = MIN(MAX(imin_patch, imin), imax)
                  PRINT *, ' its i index is :', imin_patch
               END IF
               IF (jmin_patch < jmin .OR. jmin_patch > jmax) THEN
                  PRINT *, 'LOCATION OUT OF THE DOMAIN'
                  PRINT *, 'Have a look at file ', trim(file_patch), ' patch number', new_patch%id
                  jmin_patch = MIN(MAX(jmin_patch, jmin), jmax)
                  PRINT *, ' its j index is :', jmin_patch
               END IF
            ELSE
               READ (49, *, iostat=eof) gmin, phimin
               CALL tool_latlon2ij_global(gmin, phimin, x_tmp, y_tmp)
               imin_patch = NINT(x_tmp)
               jmin_patch = NINT(y_tmp)
               IF (imin_patch < imin .OR. imin_patch > imax) THEN
                  PRINT *, 'LOCATION OUT OF THE DOMAIN'
                  PRINT *, 'Have a look at file ', trim(file_patch), ' patch number', new_patch%id
                  imin_patch = MIN(MAX(imin_patch, imin), imax)
                  PRINT *, ' its longitude is :', imin_patch
               END IF
               IF (jmin_patch < jmin .OR. jmin_patch > jmax) THEN
                  PRINT *, 'LOCATION OUT OF THE DOMAIN'
                  PRINT *, 'Have a look at file ', trim(file_patch), ' patch number', new_patch%id
                  jmin_patch = MIN(MAX(jmin_patch, jmin), jmax)
                  PRINT *, ' its latitude is :', jmin_patch
               END IF
            END IF
#ifdef MPI
            IF (imin_patch >= iminmpi .and. imin_patch <= imaxmpi .and. &
                jmin_patch >= jminmpi .and. jmin_patch <= jmaxmpi) THEN
               !indexes from global grid to local one (local is the proc's grid)
               CALL MPI_glob2loc(imin_patch, jmin_patch)
               proc_mpi = mynode
            ELSE
               imin_patch = -1
               jmin_patch = -1
               proc_mpi = -1
            END IF
            CALL MPI_BARRIER(MPI_COMM_WORLD, ierr_mpi)
            IF (mynode == proc_mpi) then
               !we send the number of the proc who has the center of the patch
               CALL MPI_Send(proc_mpi, 1, MPI_INTEGER, 0, 22, MPI_COMM_WORLD, ierr_mpi)
            ELSE IF (mynode == 0) THEN
               !let anyone receive this information
               CALL MPI_Recv(proc_mpi, 1, MPI_INTEGER, MPI_ANY_SOURCE, 22, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr_mpi)
            END IF
            ! then broadcast to everyone
            CALL MPI_Bcast(proc_mpi, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
#endif
            ! Read ray of initial patch
            READ (49, *, iostat=eof) ray_patch

            ! Read nbpart_patch (for a given depth, then total number will depend on the vertical resolution set in patch file)
            READ (49, *, iostat=eof) nbpart_patch

            ! Read depth of initial patch (read as immersion in meters)
            READ (49, *, iostat=eof) kmin_patch, kmax_patch

            ! Read resolution depth of initial patch
            READ (49, *, iostat=eof) kstep_patch

            ! Correct if depth not set as imersion
            kstep_patch = ABS(kstep_patch)
            kmin_patch = ABS(kmin_patch)
            kmax_patch = ABS(kmax_patch)

            ! Number of depth levels in the release grid, used below to
            ! derive a decomposition-independent NUM
            n_depth_levels = (kmax_patch - kmin_patch)/kstep_patch + 1

            ! Estimate number of particle inside the circle patch
            ! mean spatial size of the cell
            radeg = pi/180.0_rsh
            fi = REAL(latr(imin_patch, jmin_patch), rsh)
#ifdef MPI
            IF (imin_patch + iminmpi - 1 == imax) THEN
#else
               IF (imin_patch == imax) THEN
#endif
                  dxc = Eradius*COS(fi*radeg)*REAL(lonu(imin_patch, jmin_patch) &
                                                   - lonu(imin_patch - 1, jmin_patch), rsh)*radeg
               ELSE
                  dxc = Eradius*COS(fi*radeg)*REAL(lonu(imin_patch + 1, jmin_patch) &
                                                   - lonu(imin_patch, jmin_patch), rsh)*radeg
               END IF
#ifdef MPI
               IF (jmin_patch + jminmpi - 1 == jmax) THEN
#else
                  IF (jmin_patch == jmax) THEN
#endif
                     dyc = Eradius*REAL(latv(imin_patch, jmin_patch) &
                                        - latv(imin_patch, jmin_patch - 1), rsh)*radeg
                  ELSE
                     dyc = Eradius*REAL(latv(imin_patch, jmin_patch + 1) &
                                        - latv(imin_patch, jmin_patch), rsh)*radeg
                  END IF

                  nn = INT(sqrt(4/pi*nbpart_patch)) + 1
                  dl = 2*ray_patch/nn

                  ! Rank each cell of the nn x nn bounding square among only
                  ! those inside the circle, in the same (j, i) scan order as
                  ! the counting/placement loops below, so NUM starts at 1
                  ALLOCATE (circle_rank(nn, nn))
                  n_circle_cells = 0
                  DO j = 1, nn
                     DO i = 1, nn
                        rx = -ray_patch + REAL(i - 1)*dl
                        ry = -ray_patch + REAL(j - 1)*dl
                        IF (sqrt(rx*rx + ry*ry) <= ray_patch) THEN
                           circle_rank(i, j) = n_circle_cells
                           n_circle_cells = n_circle_cells + 1
                        END IF
                     END DO
                  END DO

                  IF (is_local_position(REAL(imin_patch, rsh), REAL(jmin_patch, rsh), Istr, Iend, Jstr, Jend)) THEN
                     IF (h(imin_patch, jmin_patch) < kmin_patch) THEN
                        PRINT *, 'Patch on land or too deep'
                        PRINT *, 'Check patch number', new_patch%id, 'in file "', trim(file_patch), '"'
                        PRINT *, 'Simulation stopped.'
                        CALL_MPI MPI_FINALIZE(ierr)
                        STOP
                     END IF
                  END IF

                  !send all the patch parameters to all procs
                  !------------------------------------------
#ifdef MPI
                  CALL MPI_loc2glob(imin_patch, jmin_patch)
                  dxc = REAL(dxc, rsh)
                  ! store data in a tab
                  buff_mpi(1) = fi; buff_mpi(2) = dxc; buff_mpi(3) = dyc
                  buff_mpi(4) = imin_patch; buff_mpi(5) = jmin_patch
                  !broadcast data to all procs
                  CALL MPI_Bcast(buff_mpi, 5, MPI_DOUBLE_PRECISION, proc_mpi, MPI_COMM_WORLD, ierr)
                  ! get data from broadcast
                  fi = buff_mpi(1); dxc = buff_mpi(2); dyc = buff_mpi(3)
                  imin_patch = buff_mpi(4); jmin_patch = buff_mpi(5)
#endif
                  nb_part = 0
                  DO j = 1, nn
                     DO i = 1, nn
                        rx = -ray_patch + REAL(i - 1)*dl
                        ry = -ray_patch + REAL(j - 1)*dl
                        IF (sqrt(rx*rx + ry*ry) <= ray_patch) THEN
                           xtemp = imin_patch + rx/dxc
                           ytemp = jmin_patch + ry/dyc
                           IF (is_local_position(xtemp, ytemp, Istr, Iend, Jstr, Jend)) THEN
                              pos1%xp = xtemp; pos1%yp = ytemp
                              CALL define_pos(pos1)
                              DO k = kmin_patch, kmax_patch, kstep_patch
                                 IF (h(NINT(pos1%idx_r), NINT(pos1%idy_r)) > k) THEN
                                    CALL loc_h0(pos1%idx_r, pos1%idy_r, px, py, igg, idd, jbb, jhh, &
                                                hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                                    xe_lag = xeint(xe, px, py, igg, idd, jbb, jhh, &
                                                   hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                                    h0_lag = h0int(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                                    d3 = h0_lag + xe_lag
                                    IF (d3 > k) nb_part = nb_part + nb_part_intro
                                 END IF
                              END DO
                           END IF
                        END IF
                     END DO
                  END DO

                  CALL init_patch(new_patch, nb_part)
                  m2 = 0
                  DO j = 1, nn
                     DO i = 1, nn
                        rx = -ray_patch + REAL(i - 1)*dl
                        ry = -ray_patch + REAL(j - 1)*dl
                        IF (sqrt(rx*rx + ry*ry) <= ray_patch) THEN
                           xtemp = imin_patch + rx/dxc
                           ytemp = jmin_patch + ry/dyc
                           pos%xp = xtemp; pos%yp = ytemp
                           IF (is_local_position(xtemp, ytemp, Istr, Iend, Jstr, Jend)) THEN
                              CALL define_pos(pos)                ! Take local and global position of particle
                              DO k = kmin_patch, kmax_patch, kstep_patch
                                 k_index = (k - kmin_patch)/kstep_patch
                                 IF (h(NINT(pos%idx_r), NINT(pos%idy_r)) > k) THEN
                                    m1 = m2 + 1
                                    m2 = m2 + nb_part_intro
                                    xpos_patch = imin_patch + rx/dxc
                                    ypos_patch = jmin_patch + ry/dyc
                                    new_patch%particles(m1:m2)%xpos = xpos_patch ! i index of initial location
                                    new_patch%particles(m1:m2)%ypos = ypos_patch ! j index of initial location

                                    pos2%xp = xpos_patch; pos2%yp = ypos_patch
                                    ! Use position type for sequential/MPI compatibility
                                    CALL define_pos(pos2)

                                    CALL loc_h0(pos2%idx_r, pos2%idy_r, px, py, igg, idd, jbb, jhh, &
                                                hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                                    xe_lag = xeint(xe, px, py, igg, idd, jbb, jhh, &
                                                   hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                                    h0_lag = h0int(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                                    d3 = h0_lag + xe_lag
                                    IF (d3 > k) THEN
                                       new_patch%particles(m1:m2)%active = .TRUE.
                                       new_patch%particles(m1:m2)%zpos = k      ! immersion depth
                                       kint = -float(k) + xe_lag ! switch from immersion to real z
                                       hc_sig_lag = hc_sigint(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                                       CALL ztosiggen(kint, spos, xe_lag, h0_lag, hc_sig_lag)
                                       new_patch%particles(m1:m2)%spos = spos
                                       new_patch%particles(m1:m2)%hc = hc_sig_lag
                                       new_patch%particles(m1:m2)%d3 = d3
                                       new_patch%particles(m1:m2)%h0 = h0_lag
                                       new_patch%particles(m1:m2)%xe = xe_lag
                                       DO l = 0, nb_part_intro - 1
                                          ! NUM is derived from (i, j, k_index), this particle's
                                          ! position in the patch's release grid, rather than a
                                          ! rank-cumulative offset, so it does not depend on which
                                          ! MPI rank ends up owning the particle -- keeping NUM
                                          ! (and therefore trajectory identity) reproducible
                                          ! across MPI decompositions.
                                          new_patch%particles(m1 + l)%num = &
                                             (circle_rank(i, j)*n_depth_levels + k_index)*nb_part_intro + l + 1
                                       END DO
                                    ELSE
                                       m2 = m2 - nb_part_intro
                                    END IF
                                 END IF
                              END DO
                           END IF
                        END IF
                     END DO
                  END DO
                  DEALLOCATE (circle_rank)

               ELSEIF (itypepatch == 2) THEN
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                  ! Initialize rectangular patches
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

                  ! Spatial extension of initial patch in indexes or long. lati. ?
                  READ (49, *, iostat=eof) l_posit

                  ! Read spatial extension of initial patch
                  IF (l_posit) THEN
                     READ (49, *, iostat=eof) imin_patch, imax_patch, jmin_patch, jmax_patch
                  ELSE
                     READ (49, *, iostat=eof) gmin, gmax, phimin, phimax
                     CALL tool_latlon2ij_global(gmin, phimin, x_tmp, y_tmp)
                     imin_patch = NINT(x_tmp)
                     jmin_patch = NINT(y_tmp)
                     CALL tool_latlon2ij_global(gmax, phimax, x_tmp, y_tmp)
                     imax_patch = NINT(x_tmp)
                     jmax_patch = NINT(y_tmp)

                     IF (imin_patch < imin .OR. imin_patch > imax) THEN
                        PRINT *, 'LOCATION OUT OF THE DOMAIN'
                        PRINT *, 'Have a look at file ', trim(file_patch), ' patch number', new_patch%id
                        imin_patch = MIN(MAX(imin_patch, imin), imax)
                        PRINT *, ' its western longitude is :', imin_patch
                     END IF
                     IF (jmin_patch < jmin .OR. jmin_patch > jmax) THEN
                        PRINT *, 'LOCATION OUT OF THE DOMAIN'
                        PRINT *, 'Have a look at file ', trim(file_patch), ' patch number', new_patch%id
                        jmin_patch = MIN(MAX(jmin_patch, jmin), jmax)
                        PRINT *, ' its southern latitude is :', jmin_patch
                     END IF
                     IF (imax_patch < imin .OR. imax_patch > imax) THEN
                        PRINT *, 'LOCATION OUT OF THE DOMAIN'
                        PRINT *, 'Have a look at file ', trim(file_patch), ' patch number', new_patch%id
                        imax_patch = MIN(MAX(imax_patch, imin), imax)
                        PRINT *, ' its eastern longitude is :', imax_patch
                     END IF
                     IF (jmax_patch < jmin .OR. jmax_patch > jmax) THEN
                        PRINT *, 'LOCATION OUT OF THE DOMAIN'
                        PRINT *, 'Have a look at file ', trim(file_patch), ' patch number', new_patch%id
                        jmax_patch = MIN(MAX(jmax_patch, jmin), jmax)
                        PRINT *, ' its northern latitude is :', jmax_patch
                     END IF
                  END IF

                  ! Read spatial dispersion of particles inside initial patch
                  READ (49, *, iostat=eof) istep_patch, jstep_patch

                  ! Read depth of initial patch (read as immersion in meters)
                  READ (49, *, iostat=eof) kmin_patch, kmax_patch

                  ! Read resolution depth of initial patch
                  READ (49, *, iostat=eof) kstep_patch

                  ! Size of the release grid, used below to derive a
                  ! decomposition-independent NUM
                  n_i_total = (MIN0(imax, imax_patch) - MAX0(imin, imin_patch))/istep_patch + 1
                  n_depth_levels = (kmax_patch - kmin_patch)/kstep_patch + 1

                  ! Estimate number of particle inside the rectangular patch
                  nb_part = 0
                  DO j = MAX0(jmin, jmin_patch), MIN0(jmax, jmax_patch), jstep_patch
                     DO i = MAX0(imin, imin_patch), MIN0(imax, imax_patch), istep_patch
                        IF (is_local_position(REAL(i, rsh), REAL(j, rsh), &
                                              Istr, Iend, Jstr, Jend)) THEN
                           pos%xp = REAL(i, rlg); pos%yp = REAL(j, rlg)
                           CALL define_pos(pos)
                           DO k = kmin_patch, kmax_patch, kstep_patch
                              IF (h(NINT(pos%idx_r), NINT(pos%idy_r)) > k) THEN
                                 CALL loc_h0(pos%idx_r, pos%idy_r, px, py, igg, idd, jbb, jhh, &
                                             hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                                 xe_lag = xeint(xe, px, py, igg, idd, jbb, jhh, &
                                                hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                                 h0_lag = h0int(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                                 d3 = h0_lag + xe_lag
                                 IF (d3 > k) THEN
                                    nb_part = nb_part + nb_part_intro
                                 END IF
                              END IF
                           END DO
                        END IF
                     END DO
                  END DO

                  CALL init_patch(new_patch, nb_part)

                  ! Place particle at their location
                  m2 = 0
                  DO j = MAX0(jmin, jmin_patch), MIN0(jmax, jmax_patch), jstep_patch
                     j_index = (j - MAX0(jmin, jmin_patch))/jstep_patch
                     DO i = MAX0(imin, imin_patch), MIN0(imax, imax_patch), istep_patch
                        i_index = (i - MAX0(imin, imin_patch))/istep_patch
                        IF (is_local_position(REAL(i, rsh), REAL(j, rsh), &
                                              Istr, Iend, Jstr, Jend)) THEN
                           pos1%xp = REAL(i, rlg); pos1%yp = REAL(j, rlg)
                           CALL define_pos(pos1)
                           DO k = kmin_patch, kmax_patch, kstep_patch
                              k_index = (k - kmin_patch)/kstep_patch
                              IF (h(NINT(pos1%idx_r), NINT(pos1%idy_r)) > k) THEN
                                 m1 = m2 + 1
                                 m2 = m2 + nb_part_intro
                                 new_patch%particles(m1:m2)%xpos = pos1%xp   ! global initial position
                                 new_patch%particles(m1:m2)%ypos = pos1%yp
                                 ! total depth at particle s location
                                 CALL loc_h0(pos1%idx_r, pos1%idy_r, px, py, igg, idd, jbb, jhh, &
                                             hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                                 xe_lag = xeint(xe, px, py, igg, idd, jbb, jhh, &
                                                hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                                 h0_lag = h0int(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                                 d3 = h0_lag + xe_lag
                                 IF (d3 > k) THEN
                                    new_patch%particles(m1:m2)%active = .TRUE.
                                    new_patch%particles(m1:m2)%zpos = k      ! immersion depth
                                    kint = -float(k) + xe_lag ! switch from immersion to real z
                                    hc_sig_lag = hc_sigint(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                                    CALL ztosiggen(kint, spos, xe_lag, h0_lag, hc_sig_lag)
                                    new_patch%particles(m1:m2)%spos = spos
                                    new_patch%particles(m1:m2)%hc = hc_sig_lag
                                    new_patch%particles(m1:m2)%d3 = d3
                                    new_patch%particles(m1:m2)%h0 = h0_lag
                                    new_patch%particles(m1:m2)%xe = xe_lag
                                    DO l = 0, nb_part_intro - 1
                                       ! NUM is derived from (i_index, j_index, k_index), this
                                       ! particle's position in the patch's release grid, rather
                                       ! than a rank-cumulative offset, so it does not depend on
                                       ! which MPI rank ends up owning the particle -- keeping
                                       ! NUM (and therefore trajectory identity) reproducible
                                       ! across MPI decompositions.
                                       new_patch%particles(m1 + l)%num = &
                                          ((j_index*n_i_total + i_index)*n_depth_levels + k_index)*nb_part_intro + l + 1
                                    END DO
                                 ELSE
                                    m2 = m2 - nb_part_intro
                                 END IF
                              END IF
                           END DO
                        END IF
                     END DO
                  END DO

               ELSEIF (itypepatch == 3) THEN
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                  ! Initialize netcdf patches
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

                  ! Read name of input netcdf file
                  READ (49, '(a)', iostat=eof) rec
                  kk = index(rec, ',|')
                  IF (kk > 0) THEN
                     new_patch%file_inp = rec(1:kk - 1)
                     IF (lagrangian_restart) new_patch%file_inp = trim(dir_pathout)//rec(1:kk - 1)
                  ELSE
                     new_patch%file_inp = rec
                     IF (lagrangian_restart) new_patch%file_inp = trim(dir_pathout)//rec
                  END IF
                  
                  ! Open input file
                  CALL ionc4_openr(trim(new_patch%file_inp), .false.)

                  IF (lagrangian_restart) THEN
                     required_restart_vars = (/'longitude       ', 'latitude        ', &
                                               'DEPTH           ', 'NUM             ', &
                                               'time            ', 'XPOS            ', &
                                               'YPOS            ', 'flag            ', &
                                               'TOTAL_DEPTH     ', 'XE              '/)
                     DO ivar = 1, UBOUND(required_restart_vars, 1)
                        CALL ionc4_var_exists(trim(new_patch%file_inp), &
                                              trim(required_restart_vars(ivar)), found_restart_var)
                        IF (.NOT. found_restart_var) THEN
                           IF_MPI(MASTER) THEN
                           WRITE (iscreenlog, *) ' '
                           WRITE (iscreenlog, *) 'WARNING : PATCH NUMBER : ', npa
                           WRITE (iscreenlog, *) 'Restart variable ', &
                              trim(required_restart_vars(ivar)), ' is missing from ', trim(new_patch%file_inp)
                           WRITE (iscreenlog, *) 'The file cannot be used for a Lagrangian restart.'
                           WRITE (iscreenlog, *) 'Simulation stopped.'
                           ENDIF_MPI
                           CALL_MPI MPI_FINALIZE(ierr_mpi)
                           STOP
                        END IF
                     END DO
                  END IF

                  ! Estimate/correct number of particle inside the patch
                  CALL ionc4_read_dimtraj(trim(new_patch%file_inp), nb_part_nc)

                  ALLOCATE (lon_nc(nb_part_nc), lat_nc(nb_part_nc), depth_nc(nb_part_nc))

                  IF (lagrangian_restart) ALLOCATE (num_nc(nb_part_nc), spos_nc(nb_part_nc), &
                                                     xpos_nc(nb_part_nc), ypos_nc(nb_part_nc), &
                                                     flag_nc(nb_part_nc), tot_depth_nc(nb_part_nc), &
                                                     xe_nc(nb_part_nc))

                  ! Read time dimension in input file to open last time in restart file
                  idimt = ionc4_read_dimt(trim(new_patch%file_inp))

                  ! read lat,lon,depth of particles in file
                  CALL ionc4_read_trajt(trim(new_patch%file_inp), "longitude", lon_nc, 1, nb_part_nc, idimt)
                  CALL ionc4_read_trajt(trim(new_patch%file_inp), "latitude", lat_nc, 1, nb_part_nc, idimt)
                  CALL ionc4_read_trajt(trim(new_patch%file_inp), "DEPTH", depth_nc, 1, nb_part_nc, idimt)

                  IF (lagrangian_restart) THEN
                     CALL ionc4_read_trajt(trim(new_patch%file_inp), "NUM", num_nc, 1, nb_part_nc, idimt)
                     CALL ionc4_read_trajt(trim(new_patch%file_inp), "SPOS", spos_nc, 1, nb_part_nc, idimt)
                     CALL ionc4_read_trajt(trim(new_patch%file_inp), "XPOS", xpos_nc, 1, nb_part_nc, idimt)
                     CALL ionc4_read_trajt(trim(new_patch%file_inp), "YPOS", ypos_nc, 1, nb_part_nc, idimt)
                     CALL ionc4_read_trajt(trim(new_patch%file_inp), "flag", flag_nc, 1, nb_part_nc, idimt)
                     CALL ionc4_read_trajt(trim(new_patch%file_inp), "TOTAL_DEPTH", tot_depth_nc, 1, nb_part_nc, idimt)
                     CALL ionc4_read_trajt(trim(new_patch%file_inp), "XE", xe_nc, 1, nb_part_nc, idimt)

                     ! update the beginning date of patch at restart date,
                     ! should not be needed if dates set properly in patch file
                     CALL ionc4_read_time(trim(new_patch%file_inp), idimt, new_patch%t_beg)
                     ! savetraj is delayed not to have twice same time step in output
                     ! the latter is included in the restart file as the last record
                     new_patch%t_save = new_patch%t_beg + dtsave_traj
                  ENDIF

                  nb_part = 0
                  DO nn = 1, nb_part_nc

                     ! Filtrer les valeurs manquantes NetCDF, Modif Clara 07/10/2025
                     IF (lon_nc(nn) < -1.0e+30_rsh .OR. lat_nc(nn) < -1.0e+30_rsh) CYCLE

                     IF (depth_nc(nn) < 0.0_rsh) THEN
                        WRITE (ierrorlog, *) 'Function INIT_TRAJ : depth of particle has to be > 0'
                        WRITE (ierrorlog, *) 'Check the netcdf traj file :', new_patch%file_inp
                        WRITE (ierrorlog, *) 'The simulation is stopped'
                        CALL_MPI MPI_FINALIZE(ierr_mpi)
                        STOP
                     END IF

                     IF (lagrangian_restart) THEN
                        ! Exact grid-index position straight from the restart file,
                        ! rather than reconstructed from latitude/longitude
                        xtemp = REAL(xpos_nc(nn), rsh); ytemp = REAL(ypos_nc(nn), rsh)
                        CALL_MPI MPI_glob2loc(xtemp, ytemp)
                     ELSE
                        CALL tool_latlon2ij(lon_nc(nn), lat_nc(nn), xtemp, ytemp)
                     END IF

                     IF (is_local_position(xtemp, ytemp, Istr, Iend, Jstr, Jend)) THEN
                        pos1%xp = xtemp; pos1%yp = ytemp
                        CALL define_pos(pos1)

                        IF (h(NINT(pos1%idx_r), NINT(pos1%idy_r)) > depth_nc(nn) .AND. &
                            rmask(NINT(pos1%idx_r), NINT(pos1%idy_r)) > 0.5_rsh) THEN
                           CALL loc_h0(pos1%idx_r, pos1%idy_r, px, py, igg, idd, jbb, jhh, &
                                       hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                           xe_lag = xeint(xe, px, py, igg, idd, jbb, jhh, &
                                          hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                           h0_lag = h0int(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                           d3 = h0_lag + xe_lag
                           ! clara test : rustine pas propre, car different avec 2nd boucle
                           IF (d3 < depth_nc(nn)) depth_nc(nn) = d3 - 0.1_rsh ! patch tempo pour restart (martin)
                           IF (d3 > depth_nc(nn)) THEN   ! patch tempo pour restart (martin)
                              nb_part = nb_part + nb_part_intro
                           END IF
                        END IF
                     END IF
                  END DO
                  CALL init_patch(new_patch, nb_part)

                  m2 = 0
                  DO nn = 1, nb_part_nc

                     ! Filtrer les valeurs manquantes NetCDF, Modif Clara 07/10/2025
                     IF (lon_nc(nn) < -1.0e+30_rsh .OR. lat_nc(nn) < -1.0e+30_rsh) CYCLE

                     IF (lagrangian_restart) THEN
                        xtemp = REAL(xpos_nc(nn), rsh); ytemp = REAL(ypos_nc(nn), rsh)
                        CALL_MPI MPI_glob2loc(xtemp, ytemp)
                     ELSE
                        CALL tool_latlon2ij(lon_nc(nn), lat_nc(nn), xtemp, ytemp)
                     END IF
                     pos%xp = xtemp; pos%yp = ytemp
                     IF (is_local_position(xtemp, ytemp, Istr, Iend, Jstr, Jend)) THEN
                        CALL define_pos(pos)

                        IF (h(NINT(pos%idx_r), NINT(pos%idy_r)) > depth_nc(nn) .AND. &
                            rmask(NINT(pos%idx_r), NINT(pos%idy_r)) > 0.5_rsh) THEN
                           m1 = m2 + 1
                           m2 = m2 + nb_part_intro
                           new_patch%particles(m1:m2)%xpos = xtemp
                           new_patch%particles(m1:m2)%ypos = ytemp

                           ! total depth at particle s location
                           CALL loc_h0(pos%idx_r, pos%idy_r, px, py, igg, idd, jbb, jhh, &
                                       hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                           xe_lag = xeint(xe, px, py, igg, idd, jbb, jhh, &
                                          hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)
                           h0_lag = h0int(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                           d3 = h0_lag + xe_lag
                           IF (d3 < depth_nc(nn)) depth_nc(nn) = d3 - 0.1_rsh ! patch tempo pour restart (martin)
                           IF (d3 > depth_nc(nn)) THEN
                              new_patch%particles(m1:m2)%active = .TRUE.
                              new_patch%particles(m1:m2)%zpos = depth_nc(nn)   ! immersion depth
                              kint = -depth_nc(nn) + xe_lag ! switch from immersion to real z
                              hc_sig_lag = hc_sigint(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                              IF (lagrangian_restart) THEN
                                 spos = spos_nc(nn)
                              ELSE
                                 CALL ztosiggen(kint, spos, xe_lag, h0_lag, hc_sig_lag)
                              END IF
                              new_patch%particles(m1:m2)%spos = spos
                              IF (lagrangian_restart) new_patch%particles(m1:m2)%flag = REAL(flag_nc(nn), rsh)
                              new_patch%particles(m1:m2)%hc = hc_sig_lag
                              new_patch%particles(m1:m2)%h0 = h0_lag
                              IF (lagrangian_restart) THEN
                                 new_patch%particles(m1:m2)%d3 = tot_depth_nc(nn)
                                 new_patch%particles(m1:m2)%xe = xe_nc(nn)
                              ELSE
                                 new_patch%particles(m1:m2)%d3 = d3
                                 new_patch%particles(m1:m2)%xe = xe_lag
                              END IF
                              DO l = 0, nb_part_intro - 1
                                 ! NUM is derived from (nn, l), the particle's position in the
                                 ! input NetCDF file, rather than from a rank-cumulative offset,
                                 ! so it does not depend on which MPI rank ends up owning the
                                 ! particle -- keeping NUM (and therefore trajectory identity)
                                 ! reproducible across MPI decompositions.
                                 new_patch%particles(m1 + l)%num = (nn - 1)*nb_part_intro + l + 1

                                 ! if restart, we want to keep the original num from netcdf file
                                 IF (lagrangian_restart) new_patch%particles(m1 + l)%num = num_nc(nn)
                              END DO
                           ELSE
                              m2 = m2 - nb_part_intro
                           END IF
                        END IF
                     END IF
                  END DO
                  DEALLOCATE (lon_nc, lat_nc, depth_nc)
                  IF (lagrangian_restart) DEALLOCATE (num_nc, spos_nc, xpos_nc, ypos_nc, flag_nc, tot_depth_nc, xe_nc)

                  ! close netcdf file
                  CALL ionc4_close(new_patch%file_inp)

               END IF  ! end test on itypepatch

#ifdef FOIL
               ! Read FOIL/DEB initial conditions for this patch. Common to all
               ! patch types (circle, rectangle, netcdf): starting values are
               ! given right after each type's own fields, in the same patch
               ! file, and applied uniformly to every particle created for this
               ! patch regardless of how it was created.
               READ (49, '(a)', iostat=eof) species

               IF (species /= 'anchovy' .AND. species /= 'sardine') THEN
                  IF_MPI(MASTER) THEN
                  WRITE (iscreenlog, *) ' '
                  WRITE (iscreenlog, *) 'WARNING : PATCH NUMBER : ', npa
                  WRITE (iscreenlog, *) 'WARNING : species value is not good.'
                  WRITE (iscreenlog, *) 'WARNING : Or you are using FOIL with'
                  WRITE (iscreenlog, *) 'WARNING : a patch file only suited for LAGRANGIAN'
                  WRITE (iscreenlog, *) 'Simulation stopped.'
                  ENDIF_MPI
                  CALL_MPI MPI_FINALIZE(ierr_mpi)
                  STOP
               END IF

               READ (49, *, iostat=eof) stage
               READ (49, *, iostat=eof) size
               READ (49, *, iostat=eof) super
               READ (49, *, iostat=eof) density
               READ (49, *, iostat=eof) age
               READ (49, *, iostat=eof) Ageclass
               READ (49, *, iostat=eof) H_deb
               READ (49, *, iostat=eof) E_deb
               READ (49, *, iostat=eof) R_deb
               READ (49, *, iostat=eof) Gam_deb
               new_patch%species = species

               IF (.not. lagrangian_restart) THEN
                  DO nn = 1, new_patch%nb_part_alloc
                     ! Init some variables from ibm.dat file for fish
                     new_patch%particles(nn)%super = super
                     new_patch%particles(nn)%stage = stage
                     new_patch%particles(nn)%size = size
                     new_patch%particles(nn)%density = density
                     new_patch%particles(nn)%age = age
                     new_patch%particles(nn)%AgeClass = AgeClass
                     new_patch%particles(nn)%H = H_deb
                     new_patch%particles(nn)%E = E_deb
                     new_patch%particles(nn)%R = R_deb
                     new_patch%particles(nn)%Gam = Gam_deb
                  END DO
               END IF
#endif
               ! Consume the "**********" separator ending this patch block
               READ (49, *, iostat=eof)

               END DO  ! loop on patches

               CLOSE (49)

               ! Complete MPI initialisation
               IF_MPI(MASTER) THEN
               INQUIRE (file=file_patch, exist=ex)
               IF (ex) THEN
                  patch => patches%first
                  write (iscreenlog, *) 'VERTICAL COMPONENT OF THE DISPLACEMENT:  '
                  DO npa = 1, patches%nb
                     write (iscreenlog, *) ' dtz : ', dtz
                     IF (patch%init_particle%itypevert == 0) THEN
                        WRITE (iscreenlog, *) ' Patch number', npa, ': Trajectories at constant depth '
                     ELSEIF (patch%init_particle%itypevert < 0) THEN
                        WRITE (iscreenlog, *) ' Patch number', npa, ': Advection only (no random walk) '
                     ELSE
                        WRITE (iscreenlog, *) ' Patch number', npa, ': With random walk (Advection + Diffusion) '
                     END IF
                     patch => patch%next
                  END DO
               END IF
               ENDIF_MPI

               CALL_MPI init_mpi_type_particle

               ! Currently first saving in Lagrangian_upate
#if defined LAGRANGIAN && !defined FOIL
               ! Save initialization only if LAGRANGIAN.
               ! If we save here when FOIL is activated, we will create a file with not
               ! enough variables inside, which will create an error while calling ibm_save
               ! First save done in ibm_init
               CALL traj_save3d 
#endif

               END SUBROUTINE LAGRANGIAN_init

   !!======================================================================
               SUBROUTINE traj_save3d
                  !&E---------------------------------------------------------------------
                  !&E                 ***  ROUTINE traj_save3d  ***
                  !&E
                  !&E ** Purpose : Save trajectories
                  !&E
                  !&E ** Description :
                  !&E
                  !&E ** Called by : LAGRANGIAN_init, LAGRANGIAN_update
                  !&E
                  !&E ** External calls : tool_ind2lat,tool_ind2lon
                  !&E                     MPI_gather_sort_counts,MPI_gather_sort_perm,MPI_gather_sort_var
                  !&E                     ionc4 library
                  !&E
                  !&E ** History :
                  !&E       !  2006-12 (M. Chiffle, V. Garnier)  Original code
                  !&E       !  2010-05 (M. Sourisseau, M. Huret) Coupling with environment variables
                  !&E       !  2014-12 (M. Honnorat) Adapt for IBM upgrade
                  !&E       !  2024    (M. Caillaud, D. Gourves) Coupled with CROCO
                  !&E
                  !&E---------------------------------------------------------------------
      !! * Modules used
                  USE lagr_hydro_interface
                  USE lagr_comtraj, ONLY: patches, type_patch, type_particle, ierrorlog, dtsave_traj
                  USE lagr_trajectools, ONLY: tool_ind2lat, tool_ind2lon
#ifdef MPI
                  USE lagr_trajmpi, ONLY: MPI_gather_sort_counts, MPI_gather_sort_perm, MPI_gather_sort_var, &
                                          MPI_loc2glob
#endif
      !! * Arguments

      !! * Local declarations
                  CHARACTER(LEN=lchain)    :: file_out
                  LOGICAL                                     :: l_out_nc4par, out_ex
                  INTEGER                                     :: npa, npart, num1, num2, nb_part, nb_part_nc, p, ierr_mpi
                  REAL(kind=rsh)                              :: fillval
                  INTEGER, ALLOCATABLE, DIMENSION(:)   :: num_out
                  REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)   :: lat_out, lon_out
                  REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: xpos_out, ypos_out, spos_out, zpos_out
                  REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: tot_depth_out, flag_out, xe_out
                  TYPE(type_patch), POINTER                :: patch
                  TYPE(type_particle), POINTER                :: particle
#ifdef MPI
                  ! Used to gather all particles on MASTER, sorted by NUM, so that the
                  ! record order in the file does not depend on the MPI domain decomposition
                  ! and matches the sequential (non-MPI) output byte-for-byte.
                  INTEGER, DIMENSION(0:NNODES - 1)            :: counts, displs
                  INTEGER                                     :: nb_part_total
                  INTEGER, ALLOCATABLE, DIMENSION(:)          :: iperm, num_glob
                  REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)   :: lat_glob, lon_glob
                  REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: zpos_glob, tot_depth_glob, flag_glob, spos_glob
                  REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: xpos_glob, ypos_glob, xe_glob
#endif

      !!----------------------------------------------------------------------
      !! * Executable part

                  IF (rsh == 8) THEN
                     fillval = dg_valmanq_io
                  ELSE
                     fillval = rg_valmanq_io
                  END IF

#ifdef MPI
                  l_out_nc4par = .true.
#else
                  l_out_nc4par = .false.
#endif

                  ! Loop on patches to initialise particles position
                  patch => patches%first

                  DO npa = 1, patches%nb

                     IF ((time < patch%t_save) .OR. (time > patch%t_end)) THEN
                        patch => patch%next
                        CYCLE
                     END IF

                     file_out = trim(patch%file_out)
                     ! --- Create (or, on restart, continue) output file
                     IF (.NOT. patch%file_out_init) THEN
                        patch%file_out_init = .TRUE.
                        nb_part_nc = patch%nb_part_total

                        IF (nb_part_nc <= 0) THEN
                           WRITE (ierrorlog, *) 'Function traj_save3d : patch number', patch%id, '("', trim(patch%name), &
                              '") has no particle inside the domain'
                           WRITE (ierrorlog, *) 'Check the patch definition and the input trajectory file :', trim(patch%file_inp)
                           WRITE (ierrorlog, *) 'The simulation is stopped'
                           STOP
                        END IF

#ifdef MPI
                        out_ex = .FALSE.
                        IF (mynode == 0) INQUIRE (file=file_out, exist=out_ex)
                        CALL MPI_BCAST(out_ex, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr_mpi)
#else
                        INQUIRE (file=file_out, exist=out_ex)
#endif

                        ! On restart, file_out is repointed at the previous leg's own
                        ! output file (== file_inp): keep appending to it instead of
                        ! recreating it, so both legs end up in one continuous file.
                        IF (out_ex .AND. (file_out == trim(patch%file_inp))) THEN
                           CALL ionc4_open(file_out, l_out_nc4par)
                        ELSE
                           CALL ionc4_createfile_traj(file_out, nb_part_nc, 0, 0, l_out_nc4par=l_out_nc4par)
                           CALL ionc4_createvar_traj(file_out, "latitude", "degrees_north", "latitude", &
                                                     fill_value=dg_valmanq_io, l_out_nc4par=l_out_nc4par)
                           CALL ionc4_createvar_traj(file_out, "longitude", "degrees_east", "longitude", &
                                                     fill_value=dg_valmanq_io, l_out_nc4par=l_out_nc4par)
                           CALL ionc4_createvar_traj(file_out, "DEPTH", "m", "depth", &
                                                     fill_value=-fillval, l_out_nc4par=l_out_nc4par)
                           CALL ionc4_createvar_traj(file_out, "TOTAL_DEPTH", "m", "Total depth of the water column", &
                                                     fill_value=-fillval, l_out_nc4par=l_out_nc4par)
                           CALL ionc4_createvar_traj(file_out, "NUM", "", "number of the particle", &
                                                     fill_value=0, l_out_nc4par=l_out_nc4par)
                           CALL ionc4_createvar_traj(file_out, "flag", "nbr", "flag", &
                                                     fill_value=fillval, l_out_nc4par=l_out_nc4par)
                           CALL ionc4_createvar_traj(file_out, "SPOS", "", "sigma coordinate position", &
                                                     fill_value=fillval, l_out_nc4par=l_out_nc4par)
                           CALL ionc4_createvar_traj(file_out, "XPOS", "", "global i grid-index position", &
                                                     fill_value=fillval, l_out_nc4par=l_out_nc4par)
                           CALL ionc4_createvar_traj(file_out, "YPOS", "", "global j grid-index position", &
                                                     fill_value=fillval, l_out_nc4par=l_out_nc4par)
                           ! Saved directly: re-deriving it from TOTAL_DEPTH-h0 on restart
                           ! cancels catastrophically (see xe_nc's declaration above).
                           CALL ionc4_createvar_traj(file_out, "XE", "m", "free surface height", &
                                                     fill_value=fillval, l_out_nc4par=l_out_nc4par)
                        END IF
                     END IF    ! (.NOT. patch%file_out_init)

                     nb_part = patch%nb_part_alloc
                     ALLOCATE (lat_out(nb_part), lon_out(nb_part))
                     ALLOCATE (xpos_out(nb_part), ypos_out(nb_part))
                     ALLOCATE (spos_out(nb_part), zpos_out(nb_part))
                     ALLOCATE (num_out(nb_part), tot_depth_out(nb_part))
                     ALLOCATE (flag_out(nb_part), xe_out(nb_part))

                     lat_out(:) = dg_valmanq_io; lon_out(:) = dg_valmanq_io
                     xpos_out(:) = fillval; ypos_out(:) = fillval; spos_out(:) = fillval; zpos_out(:) = -fillval
                     tot_depth_out(:) = -fillval; flag_out(:) = fillval; num_out(:) = 0; xe_out(:) = fillval

                     p = 0
                     DO npart = 1, nb_part
                        particle => patch%particles(npart)
                        IF (.NOT. particle%active) CYCLE
                        p = p + 1
                        xpos_out(p) = particle%xpos
                        ypos_out(p) = particle%ypos
                        lat_out(p) = tool_ind2lat(particle%xpos, particle%ypos)
                        lon_out(p) = tool_ind2lon(particle%xpos, particle%ypos)
                        ! Converted to global indices for the file: see the restart-read
                        ! comment next to xpos_nc/ypos_nc's use for why these are saved.
                        CALL_MPI MPI_loc2glob(xpos_out(p), ypos_out(p))
                        spos_out(p) = particle%spos
                        zpos_out(p) = particle%zpos ! for output as immersion
                        tot_depth_out(p) = particle%d3
                        xe_out(p) = particle%xe
                        flag_out(p) = particle%flag
                        num_out(p) = particle%num
                     END DO

                     CALL ionc4_write_time(file_out, 0, time)

                     nb_part = p

#ifdef MPI
                     ! Gather all particles on MASTER, sorted by NUM, and write them from
                     ! MASTER only. Every other rank contributes an empty (zero-count) slab
                     ! to the collective write, so this keeps l_out_nc4par/collective I/O
                     ! and the file layout matches the sequential (non-MPI) output exactly.
                     CALL MPI_gather_sort_counts(nb_part, counts, displs, nb_part_total)
                     CALL MPI_gather_sort_perm(nb_part, num_out(1:nb_part), counts, displs, nb_part_total, iperm)

                     CALL MPI_gather_sort_var(nb_part, lat_out(1:nb_part), counts, displs, nb_part_total, iperm, lat_glob)
                     CALL MPI_gather_sort_var(nb_part, lon_out(1:nb_part), counts, displs, nb_part_total, iperm, lon_glob)
                     CALL MPI_gather_sort_var(nb_part, zpos_out(1:nb_part), counts, displs, nb_part_total, iperm, zpos_glob)
                     CALL MPI_gather_sort_var(nb_part, tot_depth_out(1:nb_part), counts, displs, nb_part_total, iperm, &
                                              tot_depth_glob)
                     CALL MPI_gather_sort_var(nb_part, num_out(1:nb_part), counts, displs, nb_part_total, iperm, num_glob)
                     CALL MPI_gather_sort_var(nb_part, flag_out(1:nb_part), counts, displs, nb_part_total, iperm, flag_glob)
                     CALL MPI_gather_sort_var(nb_part, spos_out(1:nb_part), counts, displs, nb_part_total, iperm, spos_glob)
                     CALL MPI_gather_sort_var(nb_part, xpos_out(1:nb_part), counts, displs, nb_part_total, iperm, xpos_glob)
                     CALL MPI_gather_sort_var(nb_part, ypos_out(1:nb_part), counts, displs, nb_part_total, iperm, ypos_glob)
                     CALL MPI_gather_sort_var(nb_part, xe_out(1:nb_part), counts, displs, nb_part_total, iperm, xe_glob)

                     num1 = 1
                     IF (MASTER) THEN
                        num2 = nb_part_total
                     ELSE
                        num2 = 0
                     END IF

                     CALL ionc4_write_trajt(file_out, 'latitude', lat_glob(1:num2), num1, num2, 0, dg_valmanq_io)
                     CALL ionc4_write_trajt(file_out, 'longitude', lon_glob(1:num2), num1, num2, 0, dg_valmanq_io)
                     CALL ionc4_write_trajt(file_out, 'DEPTH', zpos_glob(1:num2), num1, num2, 0, -fillval)
                     CALL ionc4_write_trajt(file_out, 'TOTAL_DEPTH', tot_depth_glob(1:num2), num1, num2, 0, -fillval)
                     CALL ionc4_write_trajt(file_out, 'NUM', num_glob(1:num2), num1, num2, 0, 0)
                     CALL ionc4_write_trajt(file_out, 'flag', flag_glob(1:num2), num1, num2, 0, fillval)
                     CALL ionc4_write_trajt(file_out, 'SPOS', spos_glob(1:num2), num1, num2, 0, fillval)
                     CALL ionc4_write_trajt(file_out, 'XPOS', xpos_glob(1:num2), num1, num2, 0, fillval)
                     CALL ionc4_write_trajt(file_out, 'YPOS', ypos_glob(1:num2), num1, num2, 0, fillval)
                     CALL ionc4_write_trajt(file_out, 'XE', xe_glob(1:num2), num1, num2, 0, fillval)

                     DEALLOCATE (iperm, num_glob, lat_glob, lon_glob, zpos_glob, tot_depth_glob, flag_glob, spos_glob, &
                                 xpos_glob, ypos_glob, xe_glob)
#else
                     num1 = 1
                     num2 = nb_part
                     CALL ionc4_write_trajt(file_out, 'latitude', lat_out(1:nb_part), num1, num2, 0, dg_valmanq_io)
                     CALL ionc4_write_trajt(file_out, 'longitude', lon_out(1:nb_part), num1, num2, 0, dg_valmanq_io)
                     CALL ionc4_write_trajt(file_out, 'DEPTH', zpos_out(1:nb_part), num1, num2, 0, -fillval)
                     CALL ionc4_write_trajt(file_out, 'TOTAL_DEPTH', tot_depth_out(1:nb_part), num1, num2, 0, -fillval)
                     CALL ionc4_write_trajt(file_out, 'NUM', num_out(1:nb_part), num1, num2, 0, 0)
                     CALL ionc4_write_trajt(file_out, 'flag', flag_out(1:nb_part), num1, num2, 0, fillval)
                     CALL ionc4_write_trajt(file_out, 'SPOS', spos_out(1:nb_part), num1, num2, 0, fillval)
                     CALL ionc4_write_trajt(file_out, 'XPOS', xpos_out(1:nb_part), num1, num2, 0, fillval)
                     CALL ionc4_write_trajt(file_out, 'YPOS', ypos_out(1:nb_part), num1, num2, 0, fillval)
                     CALL ionc4_write_trajt(file_out, 'XE', xe_out(1:nb_part), num1, num2, 0, fillval)
#endif

                     ! To write the data on the disk and not loose data in case of run crash
                     CALL ionc4_sync(file_out)
                     DEALLOCATE (xpos_out, ypos_out, zpos_out, spos_out)
                     DEALLOCATE (lat_out, lon_out, tot_depth_out, flag_out, num_out, xe_out)

                     ! Update of the save date
                     patch%t_save = time + dtsave_traj

                     MPI_master_only write(stdout,*) '      TRAJ_SAVE3D -- wrote netcdf file for patch ',npa

                     patch => patch%next
                  END DO

               END SUBROUTINE traj_save3d

   !!======================================================================
               SUBROUTINE ALLOC_VAR
                  !&E---------------------------------------------------------------------
                  !&E                 ***  ROUTINE ALLOC_VAR  ***
                  !&E
                  !&E ** Purpose : Allocate arrays used in MARS for LAGRANGIAN over whole domain which
                  !&E              don't exist in CROCO
                  !&E
                  !&E ** Called by : LAGRANGIAN_init
                  !&E
                  !&E ** External calls : none
                  !&E
                  !&E ** History :
                  !&E       !  2024    (M. Caillaud) Added for CROCO purpose
                  !&E
                  !&E---------------------------------------------------------------------
                  USE lagr_hydro_interface ! for GLOBAL_2D_ARRAY
                  USE lagr_comtraj, ONLY: htx, hty, hc_sig, wz, dsigu, dsigw, dcusds, dcwsds

                  IMPLICIT NONE

                  ALLOCATE (htx(GLOBAL_2D_ARRAY))
                  ALLOCATE (hty(GLOBAL_2D_ARRAY))
                  ALLOCATE (hc_sig(GLOBAL_2D_ARRAY))
                  ALLOCATE (wz(GLOBAL_2D_ARRAY, 0:N))
                  ALLOCATE (dsigu(kmax))
                  ALLOCATE (dsigw(kmax))
                  ALLOCATE (dcusds(kmax))
                  ALLOCATE (dcwsds(kmax))

                  htx = 0.0
                  hty = 0.0
                  hc_sig = 0.0
                  wz = 0.0
                  dsigu = 0.0
                  dsigw = 0.0
                  dcwsds = 0.0
                  dcusds = 0.0

               END SUBROUTINE ALLOC_VAR

#endif

               END MODULE
