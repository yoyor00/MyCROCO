! Copyright (C) 2024-2026 IFREMER
! License: CeCILL-C
! See LICENSES/LICENSE_LAGRANGIAN_FOIL.txt

MODULE foil_ibm

!!======================================================================
!!                   ***  MODULE foil_ibm   ***
!!
!!         M. Huret 01/2011
!!         IBM (Individual Based model)
!!         To be adapted for each case for which a CPP key has to be defined
!&E
!&E ** History :
!&E       !  2011-10 (M. Huret) Introduction of MPI
!&E       !  2012-02 (M. Huret) Introduction of NAMELIST
!&E       !  2024    (M. Caillaud, M. Huret, D. Gourves) Coupled with CROCO
!&E
!!======================================================================

#include "cppdefs.h"
#include "lagr_macros.h"

#ifdef MPI
   use mpi
#endif

#ifdef FOIL

   USE foil_hydro_interface
   USE lagr_comtraj, ONLY: kmax, rsh, rlg, lchain, type_position, &
                           rg_valmanq_io, dg_valmanq_io, valmanq, &
                           type_particle, type_patch, patches
   USE lagr_comtraj, ONLY: nb_species, duration

   IMPLICIT NONE

#ifdef MPI
#  include "mpi_cpl.h"
#endif

   PRIVATE

   !! * Accessibility
   PUBLIC :: ibm_3d
   PUBLIC :: ibm_init

   !! * Shared module variables

   !! * Private variables
   ! From parafoil namibmmove namelist
   REAL(kind=rsh)                                  :: w_max, alpha_w
   REAL(kind=rsh)                                  :: active_move_min_depth = 0.0_rsh
   ! From parafoil namibmmove namelist
   LOGICAL                                         :: adult_move
   ! From parafoil namibmpop, activate or not repro
   LOGICAL                                         :: repro
   ! From parafoil namibmpop, spawning interval in hours of patch
   REAL(KIND=rlg)                                  :: dt_spawn
   ! From parafoil namibmpop, max nb of particles in a nc file
   INTEGER                                         :: max_part

   ! Logicals to manage spawn
   LOGICAL, DIMENSION(nb_species)                  :: spawn, first_spawn, new_cohort
   REAL(KIND=rlg)                                  :: t_spawn               !
   ! Integers to save current year and day for repro and age of fish
   INTEGER                                         :: current_year, current_day
   ! Logical to update fish AgeClass
   INTEGER                                         :: yearclass
   ! Type of reals in IBM output
   INTEGER, PARAMETER                              :: out = 4

   ! From parafoil, namibmpop namelist arguments
   LOGICAL                                         :: fish_mort, density_dependent
   REAL(KIND=rsh)                                  :: multiplier_tac

   ! Species-specific IBM parameters
   REAL(KIND=rsh), DIMENSION(nb_species)            :: Z0_species, Ze_species, z_decay_species

   ! Variables pour la 2e methode de repro
   INTEGER, DIMENSION(nb_species)                   :: target_particles_per_spawn

   !!==============================================================================================

CONTAINS

   SUBROUTINE ibm_init(xe, sal, temp, Istr, Iend, Jstr, Jend)

      !&E---------------------------------------------------------------------
      !&E                 ***  ROUTINE ibm_init  ***
      !&E
      !&E ** Purpose : Initialize properties of particles with call to traj_init3d
      !&E
      !&E ** Description    :
      !&E ** Called by      : ibm_init_main
      !&E ** External calls : ionc4_openr,ionc4_read_trajt,
      !&E                     ionc4_close,ionc4_read_time,ionc4_read_dimt,deb_init,fish_move_init
      !&E                     ibm_parameter_init
      !&E
      !&E ** History :
      !&E       !  2010-11 (M. Huret) Original code
      !&E       !  2011-10 (M. Huret) Introduction of MPI
      !&E       !  2011-11 (V. Garnier) Spatial extension of ssh(liminm2:limaxp2,ljminm2:ljmaxp2)
      !&E       !  2014-12 (M. Honnorat) Adapt for IBM upgrade
      !&E       !  2024    (M. Caillaud, D. Gourves, M. Huret) Coupled with CROCO
      !&E---------------------------------------------------------------------
      !! * Modules used

      ! Import subroutines
      USE ionc4, ONLY: ionc4_openr, ionc4_read_trajt, &
                       ionc4_close, ionc4_read_time, ionc4_read_dimt, &
                       ionc4_gatt_char_read, ionc4_gatt_read, ionc4_read_dimtraj, &
                       ionc4_var_exists
      USE foil_debmodel, ONLY: deb_init
      USE foil_ibmmove, ONLY: fish_move_init
      USE foil_ibmtools, ONLY: ibm_parameter_init
      USE foil_ibmtools, ONLY: alpha_sel_values => alpha_sel, beta_sel_values => beta_sel

      ! Import variables
      USE lagr_comtraj, ONLY: iscreenlog
      USE lagr_comtraj, ONLY: type_particle, type_patch, patches, lagrangian_restart, dtsave_traj
      USE lagr_comtraj, ONLY: debuse, F_Fix, ffix, file_food, file_NBSS, frac_deb_death, &
                              fileanchovy, filesardine, &
                              fileprobadistrib_anc, nbSizeClass_anc, &
                              sizemin_anc, fileprobadistrib_sar, nbSizeClass_sar, sizemin_sar, &
                              catch_anc, catch_sar, fishing_strategy
      USE tools_calendar, ONLY: tool_sectodat, tool_decompdate

      !! * Arguments
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(in) :: xe
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, kmax), INTENT(in) :: sal, temp
      INTEGER, INTENT(in) :: Istr, Iend, Jstr, Jend

      !! * Local declarations
      CHARACTER(LEN=lchain) :: file_inp ! Name of netcdf restart file with data
      INTEGER :: lstr, lenstr ! To read parafoil file
      INTEGER :: idimt ! Read last time in restart file
      INTEGER :: num ! For restart loop to keep good num info

      LOGICAL :: found_yearref
      LOGICAL :: found_restart_var
      CHARACTER(LEN=16), DIMENSION(20) :: required_restart_vars

      INTEGER :: nb_part_nc ! Number of particles in netcdf for patch
      INTEGER :: duration_ibm, nbSizeClass
      REAL(KIND=rlg) :: sizemin
      CHARACTER(LEN=lchain) :: catch, fileprobadistrib

      INTEGER :: i, j, n, m, il, ivar ! Integers for loops
      INTEGER :: index_num ! Integers for indexing in restart
      INTEGER :: ierr_mpi
      CHARACTER(LEN=lchain) :: current_run_id
      REAL(KIND=rsh) :: Z0, Ze, z_decay
      REAL(KIND=rsh) :: alpha_sel, beta_sel
      ! To convert date to seconds or seconds to date
      INTEGER :: mm_clock, hh, minu, sec ! jj and aaaa are saved as current_year/day for later

      TYPE(type_patch), POINTER                    :: patch                        ! Temporary shortcut for a patch in loops
      TYPE(type_particle), POINTER                    :: particle                     ! Temporary shortcut for a particle in loops
      ! Temporary arrays to read data from netcdf if restart
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)       :: flag_nc, temp_nc, super_nc, w_nc
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)       :: dens_nc, size_nc, drate_nc
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)       :: death_deb_nc, death_fish_nc, death_nat_nc
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)       :: dayb_nc
      INTEGER, ALLOCATABLE, DIMENSION(:)       :: stage_nc, age_nc, AgeClass_nc, num_nc
      INTEGER, ALLOCATABLE, DIMENSION(:)       :: hmove_nc
      ! itypevert/hadv: not derivable from STAGE alone (a particle seeded
      ! directly at stage>=5 can still have itypevert/=0, see foil_ibmtools.F90),
      ! so they must be read back exactly rather than re-derived from STAGE.
      INTEGER, ALLOCATABLE, DIMENSION(:)       :: itypevert_nc, hadv_nc

      ! Definition of namelists in parafoil
      NAMELIST /namibmmove/ w_max, alpha_w, adult_move, active_move_min_depth
      NAMELIST /namibmpop/ repro, dt_spawn, max_part, fish_mort, fishing_strategy, &
         multiplier_tac, density_dependent
      NAMELIST /namibmdeb/ debuse, F_Fix, ffix, file_food, frac_deb_death
      NAMELIST /namibmfiles/ fileanchovy, filesardine
      NAMELIST /ibm_species/ duration_ibm
      NAMELIST /ibm_external_forcing/ catch, fileprobadistrib, nbSizeClass, sizemin
      NAMELIST /ibm_mortality/ Z0, Ze, z_decay
      NAMELIST /ibm_fishing/ alpha_sel, beta_sel

#include "compute_auxiliary_bounds.h"
      !!----------------------------------------------------------------------
      !! * Executable part

      ! namelists in parafoil.txt
      !--------------------------
      lstr = lenstr(foilname)
      OPEN (50, file=foilname(1:lstr), status='old', form='formatted', access='sequential')
      READ (50, namibmmove)
      READ (50, namibmpop)
      READ (50, namibmdeb)
      READ (50, namibmfiles)
      CLOSE (50)

      dt_spawn = dt_spawn*3600.0_rlg
      t_spawn = time + dt_spawn

      lstr = lenstr(fileanchovy)
      OPEN (51, file=fileanchovy(1:lstr), status='old', form='formatted', access='sequential')
      READ (51, ibm_species)
      READ (51, ibm_external_forcing)
      READ (51, ibm_mortality)
      READ (51, ibm_fishing)
      CLOSE (51)
      duration(1) = duration_ibm
      catch_anc = catch
      fileprobadistrib_anc = fileprobadistrib
      nbSizeClass_anc = nbSizeClass
      sizemin_anc = sizemin
      Z0_species(1) = Z0
      Ze_species(1) = Ze
      z_decay_species(1) = z_decay
      alpha_sel_values(1) = alpha_sel
      beta_sel_values(1) = beta_sel

      lstr = lenstr(filesardine)
      OPEN (51, file=filesardine(1:lstr), status='old', form='formatted', access='sequential')
      READ (51, ibm_species)
      READ (51, ibm_external_forcing)
      READ (51, ibm_mortality)
      READ (51, ibm_fishing)
      CLOSE (51)
      duration(2) = duration_ibm
      catch_sar = catch
      fileprobadistrib_sar = fileprobadistrib
      nbSizeClass_sar = nbSizeClass
      sizemin_sar = sizemin
      Z0_species(2) = Z0
      Ze_species(2) = Ze
      z_decay_species(2) = z_decay
      alpha_sel_values(2) = alpha_sel
      beta_sel_values(2) = beta_sel

      ! save into simu.log
      !-------------------
      IF_MPI(MASTER) THEN
      WRITE (iscreenlog, *) ' '
      WRITE (iscreenlog, *) ' '
      WRITE (iscreenlog, *) ' '
      WRITE (iscreenlog, *) '***************************************************'
      WRITE (iscreenlog, *) '*****************   IBM_INIT.F90   ****************'
      WRITE (iscreenlog, *) '***************************************************'
      WRITE (iscreenlog, *) ' '
      ENDIF_MPI

      CALL tool_decompdate(tool_sectodat(time), current_day, mm_clock, current_year, hh, minu, sec)

      IF (.NOT. lagrangian_restart) THEN
#ifdef MPI
         IF (mynode == 0) THEN
            current_run_id = generate_run_id()
            CALL write_run_info(current_run_id)
         END IF
         CALL MPI_BCAST(current_run_id, LEN(current_run_id), MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr_mpi)
#else
         current_run_id = generate_run_id()
         CALL write_run_info(current_run_id)
#endif
      END IF

      patch => patches%first
      DO n = 1, patches%nb

         ! Init patch general data
         IF (.NOT. lagrangian_restart) THEN
            patch%yearref = current_year - 1
         END IF

         ! -------------------------
         ! --- Restart
         IF (lagrangian_restart) THEN
            file_inp = trim(patch%file_inp)

            ! nb_part_nc = patch%nb_part_total ! denis
            CALL ionc4_openr(file_inp, .false.) ! clara

            required_restart_vars(1) = 'flag'
            required_restart_vars(2) = 'TEMP'
            required_restart_vars(3) = 'SIZE'
            required_restart_vars(4) = 'DENSITY'
            required_restart_vars(5) = 'STAGE'
            required_restart_vars(6) = 'NUMBER'
            required_restart_vars(7) = 'DRATE'
            required_restart_vars(8) = 'DAYBIRTH'
            required_restart_vars(9) = 'AGE'
            required_restart_vars(10) = 'AGECLASS'
            required_restart_vars(11) = 'NUM'
            required_restart_vars(12) = 'DAYJUV'
            required_restart_vars(13) = 'DENSPAWN'
            required_restart_vars(14) = 'HMOVE'
            required_restart_vars(15) = 'Death_DEB'
            required_restart_vars(16) = 'Death_FISH'
            required_restart_vars(17) = 'Death_NAT'
            required_restart_vars(18) = 'W'
            required_restart_vars(19) = 'ITYPEVERT'
            required_restart_vars(20) = 'HADV'
            DO ivar = 1, UBOUND(required_restart_vars, 1)
               CALL ionc4_var_exists(file_inp, trim(required_restart_vars(ivar)), found_restart_var)
               IF (.NOT. found_restart_var) THEN
                  IF_MPI(MASTER) THEN
                  WRITE (iscreenlog, *) ' '
                  WRITE (iscreenlog, *) 'WARNING : PATCH NUMBER : ', n
                  WRITE (iscreenlog, *) 'Restart variable ', trim(required_restart_vars(ivar)), &
                     ' is missing from ', trim(file_inp)
                  WRITE (iscreenlog, *) 'The file cannot be used for an IBM restart.'
                  WRITE (iscreenlog, *) 'Simulation stopped.'
                  ENDIF_MPI
                  CALL_MPI MPI_FINALIZE(ierr_mpi)
                  STOP
               END IF
            END DO

            CALL ionc4_read_dimtraj(file_inp, nb_part_nc) !clara
            CALL ionc4_gatt_read(file_inp, 'yearref', patch%yearref, found_yearref)

            ! Restart files created before these attributes were introduced.
            IF (.NOT. found_yearref) patch%yearref = current_year - 1

            ALLOCATE (flag_nc(nb_part_nc), temp_nc(nb_part_nc), size_nc(nb_part_nc), stage_nc(nb_part_nc))
            ALLOCATE (w_nc(nb_part_nc))
            ALLOCATE (dens_nc(nb_part_nc), super_nc(nb_part_nc), drate_nc(nb_part_nc), dayb_nc(nb_part_nc))
            ALLOCATE (age_nc(nb_part_nc), AgeClass_nc(nb_part_nc), num_nc(nb_part_nc))
            ALLOCATE (hmove_nc(nb_part_nc))
            ALLOCATE (death_deb_nc(nb_part_nc), death_fish_nc(nb_part_nc), death_nat_nc(nb_part_nc))
            ALLOCATE (itypevert_nc(nb_part_nc), hadv_nc(nb_part_nc))

            ! Here we set the patch%run_id to the id of the previous run for continuity and unique id for the whole simulation
            CALL ionc4_gatt_char_read(file_inp, 'run_id', patch%run_id)

            ! Read time dimension in input file to open last time in restart file
            idimt = ionc4_read_dimt(file_inp)
            CALL ionc4_read_trajt(file_inp, "flag", flag_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "TEMP", temp_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "W", w_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "SIZE", size_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "DENSITY", dens_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "STAGE", stage_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "NUMBER", super_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "DRATE", drate_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "DAYBIRTH", dayb_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "AGE", age_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "AGECLASS", AgeClass_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "NUM", num_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "HMOVE", hmove_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "Death_DEB", death_deb_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "Death_FISH", death_fish_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "Death_NAT", death_nat_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "ITYPEVERT", itypevert_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(file_inp, "HADV", hadv_nc, 1, nb_part_nc, idimt)

            DO m = 1, patch%nb_part_alloc
               IF (patch%nb_part_alloc == 0) CYCLE ! To avoid an error because of a proc without any particle at restart
               IF (.NOT. patch%particles(m)%active) CYCLE
               num = patch%particles(m)%num
               index_num = -1
               do il = 1, nb_part_nc
                  if (num_nc(il) == num) then
                     index_num = il
                     exit
                  end if
               end do
               IF (index_num == -1) THEN
                  PRINT *, 'ERROR not found num=', num
                  CYCLE
               END IF
               patch%particles(m)%flag = flag_nc(index_num)
               patch%particles(m)%temp = temp_nc(index_num)
               patch%particles(m)%w = w_nc(index_num)
               patch%particles(m)%size = size_nc(index_num)
               patch%particles(m)%density = dens_nc(index_num)
               patch%particles(m)%stage = stage_nc(index_num)
               patch%particles(m)%super = super_nc(index_num)
               patch%particles(m)%Drate = drate_nc(index_num)
               patch%particles(m)%date_orig = dayb_nc(index_num)
               patch%particles(m)%age = age_nc(index_num)
               patch%particles(m)%AgeClass = AgeClass_nc(index_num)
               patch%particles(m)%hmove = hmove_nc(index_num)
               patch%particles(m)%Death_DEB = death_deb_nc(index_num)
               patch%particles(m)%Death_FISH = death_fish_nc(index_num)
               patch%particles(m)%Death_NAT = death_nat_nc(index_num)
            END DO

            CALL ionc4_read_trajt(trim(file_inp), "DAYJUV", dayb_nc, 1, nb_part_nc, idimt)
            CALL ionc4_read_trajt(trim(file_inp), "DENSPAWN", dens_nc, 1, nb_part_nc, idimt)

            DO m = 1, patch%nb_part_alloc
               IF (patch%nb_part_alloc == 0) CYCLE
               IF (.NOT. patch%particles(m)%active) CYCLE

               num = patch%particles(m)%num
               index_num = -1
               do il = 1, nb_part_nc
                  if (num_nc(il) == num) then
                     index_num = il
                     exit
                  end if
               end do
               IF (index_num == -1) THEN
                  PRINT *, 'ERROR not found num=', num
                  CYCLE
               END IF
               patch%particles(m)%dayjuv = dayb_nc(index_num)
               patch%particles(m)%denspawn = dens_nc(index_num)

               ! Restored directly rather than re-derived from STAGE: a particle
               ! seeded directly at stage>=5 (see foil_ibmtools.F90) can have
               ! itypevert/=0 even though stage>=5, so "stage>=5 => itypevert=0"
               ! is not a safe assumption for every particle.
               patch%particles(m)%itypevert = itypevert_nc(index_num)
               patch%particles(m)%hadv = (hadv_nc(index_num) /= 0)

            END DO

            DEALLOCATE (flag_nc, temp_nc, size_nc, stage_nc, dens_nc, super_nc, drate_nc, dayb_nc, w_nc)
            DEALLOCATE (age_nc, AgeClass_nc, num_nc, hmove_nc)
            DEALLOCATE (death_deb_nc, death_fish_nc, death_nat_nc)
            DEALLOCATE (itypevert_nc, hadv_nc)

            CALL ionc4_close(file_inp)

            ! -------------------------
            ! --- If not a restart
         ELSE
            nb_part_nc = patch%nb_part_alloc
            patch%run_id = current_run_id

            DO m = 1, nb_part_nc
               particle => patch%particles(m)
               particle%date_orig = patch%t_beg - particle%age*24.0_rlg*3600.0_rlg
               IF (patch%nb_part_alloc == 0) CYCLE ! To avoid an error because of a proc without any particle at init
               IF (.NOT. particle%active) CYCLE
               ! Init some biological parameters if not a restart
               CALL ibm_parameter_init(particle, patch%species, xe, sal, temp, Istr, Iend, Jstr, Jend)
            END DO      ! loop on patch%nb_part_alloc

         END IF  ! restart or not

         patch => patch%next
      END DO         ! loop on patches%nb

      ! No need of loop to initialize DEB parameters
      IF (debuse) CALL deb_init(lagrangian_restart, fish_mort .AND. fishing_strategy == 'Catch') ! Init DEB
      IF (adult_move) CALL fish_move_init(Istr, Iend, Jstr, Jend)    ! Init fish_move module

      yearclass = current_year + 1                ! Init yearclass to update fish's Ageclass

      ! Init reproduction by creating the egg-laying subgrid
      IF (repro) THEN

         ! Init repro booleans
         new_cohort = .true.
         first_spawn = .false.
         spawn = .false.

         ! A current-year patch means that the first spawning event already occurred.
         IF (lagrangian_restart) THEN
            patch => patches%first
            DO n = 1, patches%nb
               IF (patch%yearref == current_year) THEN
                  IF (patch%species == 'anchovy') new_cohort(1) = .false.
                  IF (patch%species == 'sardine') new_cohort(2) = .false.
               END IF
               patch => patch%next
            END DO
         END IF

         ! Contrainte du nombre de particules a chaque generation selon max_part

         ! Calcul nb particules a creer a chaque evenement de ponte
         target_particles_per_spawn(1) = NINT(max_part*(dt_spawn/(24_rlg*3600_rlg))/(138_rlg))
         ! 138 = nb de jours de ponte pendant une annee pour l'anchois
         target_particles_per_spawn(2) = NINT(max_part*(dt_spawn/(24_rlg*3600_rlg))/(122_rlg))
         ! 183 = nb de jours de ponte pendant une annee pour la sardine, si 2 saisons, sinon 122
      END IF

      ! save initialization states
      CALL ibm_save

   END SUBROUTINE ibm_init

   !!======================================================================
   SUBROUTINE ibm_3d(xe, uz, vz, sal, temp, Istr, Iend, Jstr, Jend)
      !&E---------------------------------------------------------------------
      !&E                 ***  ROUTINE ibm_3d  ***
      !&E
      !&E ** Purpose : Main routine with call to advection, behaviour, growth...
      !&E **          To be adapted by the user depending on case study
      !&E
      !&E
      !&E ** Called by      : ibm_update_main
      !&E ** External calls : LAGRANGIAN_update,init_patch,MPI_gather_sort_counts,
      !&E                     loc_h0,define_pos,ztosiggen,h0int,xeint,hc_sigint
      !&E                     ex_traj,ADD_ALL_MPI_INT,ADD_ALL_MPI_REAL,init_mpi_type_particle
      !&E                     ibm_loc_xyz,ibm_buoy,ibm_traint,ibm_proftraint,selec_dome_or_asymp,tool_julien
      !&E                     ibm_nycth_mig,death_by_fishing,eggs_grid,ibm_parameter_init,fish_move,deb_egg_init
      !&E                     deb_cycle,readfood3d
      !&E
      !&E ** Reference      : Menu et al. (2023), Bueno-Pardo et al. (2020), Gatti et al. (2017), Huret et al. (2010),
      !&E                     Boussouar et al. (2001), Regner (1996), Zweifel&Lasker (1976), Rose el al. (2015)
      !&E                     Boyra (2013), Ospina (2012), Somarakis (2007)
      !&E
      !&E ** History :
      !&E       !  2008-12 (Marc Sourisseau)
      !&E       !  2010-11 (M. Huret)
      !&E       !  2011-10 (M. Huret) Introduction of MPI
      !&E       !  2011-11 (V. Garnier) Spatial extension of ssh(liminm2:limaxp2,ljminm2:ljmaxp2)
      !&E       !  2014-12 (M. Honnorat) Adapt for IBM upgrade
      !&E       !  2023 (C. Menu) Densite-dependance, mortalities
      !&E       !  2024 (M. Caillaud, D. Gourves, M. Huret) Coupled with CROCO
      !&E       !  2024 (M. Huret, D. Gourves) Adding density-dependance and mortality by fishing, spatialisation of reproduction
      !&E---------------------------------------------------------------------
      !! * Modules used
#ifdef PASSIVE_TRACERS
      !USE parameters,   ONLY : nb_var
#endif /* PASSIVE_TRACERS */
      USE lagr_traject3d, ONLY: LAGRANGIAN_update
      USE lagr_trajinitsave, ONLY: init_patch
      USE lagr_trajectools, ONLY: is_local_position
      USE lagr_trajectools, ONLY: loc_h0, define_pos, ztosiggen, h0int, xeint, hc_sigint
      USE lagr_trajectools, ONLY: lag_random_number
      USE lagr_comtraj, ONLY: reproducibility
#ifdef MPI
      USE lagr_trajmpi, ONLY: ex_traj, ADD_ALL_MPI_INT, ADD_ALL_MPI_REAL, BCAST_MPI_REAL
      USE lagr_trajmpi, ONLY: MPI_gather_sort_counts, MPI_gather_sort_perm, MPI_gather_sort_var
      USE lagr_comtraj, ONLY: init_mpi_type_particle
      USE lagr_comtraj, ONLY: down_give, up_give, right_give, left_give
#endif
      USE foil_ibmtools, ONLY: ibm_loc_xyz, ibm_buoy, ibm_traint, ibm_proftraint
      USE foil_ibmtools, ONLY: tool_julien
      USE foil_ibmtools, ONLY: ibm_nycth_mig, ibm_parameter_init
      USE foil_ibmtools, ONLY: death_by_fishing, selec_dome_or_asymp
      USE foil_ibmtools, ONLY: alpha_sel, beta_sel
      USE foil_ibmmove, ONLY: fish_move
      USE foil_debmodel, ONLY: deb_egg_init, deb_cycle
      USE foil_debmodel, ONLY: readfood3d
      USE lagr_comtraj, ONLY: type_particle, type_patch, patches, patch_list_append, resize_patch
      USE lagr_comtraj, ONLY: dir_pathout, hadv
      USE lagr_comtraj, ONLY: jjulien, struc_ad, struc_ad_dd_DEB
      USE lagr_comtraj, ONLY: debuse, F_Fix
      USE lagr_comtraj, ONLY: number_tot, weight_tot, biom_tot, Wdeb_mean
      USE lagr_comtraj, ONLY: fishing_strategy
      USE lagr_comtraj, ONLY: imax, jmax
      USE lagr_comtraj, ONLY: init_anchovy_egg, init_sardine_egg
      USE tools_calendar, ONLY: tool_sectodat, tool_decompdate

      !! * Arguments
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY), INTENT(in) :: xe
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, kmax), INTENT(in) :: sal, temp
      REAL(KIND=rsh), DIMENSION(GLOBAL_2D_ARRAY, kmax), INTENT(in) :: uz, vz
      INTEGER, INTENT(in) :: Istr, Iend, Jstr, Jend

      !! * Local declarations
      INTEGER :: jj, mm_clock, aaaa, hh, minu, sec   ! To convert date to seconds or seconds to date
      INTEGER :: n, m, nn, i, j, k, ind         ! Integers for loops
      INTEGER :: nb_part                  ! Number of particles inside a patch for loop

      REAL(KIND=rlg) :: dtm ! Model time step

      ! Indexes for temporary particle position
      INTEGER :: igg, idd, jhh, jbb
      INTEGER :: hlb, hlt, hrb, hrt
      INTEGER :: kp, km
      REAL(KIND=rsh) :: px, py

      ! Indexes to calculate num in reproduction part
      INTEGER :: idx_s, idx_e, new_size, part_num, last_ind
      ! Local draw counter for lag_random_number, reset for each new spawned
      ! particle below (see lag_random_number for what num/draw_id mean)
      INTEGER :: draw_id
      ! Logical for compliance with the reproduction timing condition
      LOGICAL       :: time_to_spawn 

#ifdef MPI
      ! Per-rank particle counts/displacements giving idx_s a private,
      ! non-overlapping array-slot range per rank (see MPI_gather_sort_counts)
      INTEGER, DIMENSION(0:NNODES - 1) :: counts, displs
      INTEGER :: nb_part_total_dummy
#endif

      CHARACTER(len=8) :: fileout_suffix

      REAL(KIND=rsh) :: zlag, slag

      TYPE(type_patch), POINTER :: patch, child_patch
      TYPE(type_particle), POINTER :: particle, new_particle

      ! To save a local and global position of particle for MPI and Sequential compatibility
      TYPE(type_position) :: pos, pos_ad

      INTEGER :: ierr_mpi ! Integer returned by MPI functions
      INTEGER :: ind_species, child_ind_species, nb_new_particle

      ! To save a local and global position of particle for MPI and Sequential compatibility in repro
      TYPE(type_position) :: new_pos

      LOGICAL :: update, night
      REAL(KIND=rsh) :: depth_day, depth_night
      REAL(KIND=rsh) :: mindepth, maxdepth
      REAL(KIND=rsh) :: tempo, sal_part
      REAL(KIND=rsh) :: new_posx, new_posy ! Eggs spawn position
      REAL(KIND=rsh) :: sal_surf, temp_surf, dens_surf ! Physical variables at particle's location
      INTEGER :: dh, current_hour

      REAL(KIND=rsh) :: harvest, rx, ry

      ! Variables for reproduction
      REAL(KIND=rsh), DIMENSION(imax + 2, jmax + 2, nb_species) :: mat_eggs, mat_all_eggs
      INTEGER, DIMENSION(imax + 2, jmax + 2) :: MAT_new_indv
      REAL(KIND=rsh), DIMENSION(imax + 2, jmax + 2) :: MAT_particle_quota
      REAL(KIND=rsh) :: ratio
      REAL(KIND=rsh) :: new_super
      INTEGER :: target_particles, remaining_particles
      INTEGER, DIMENSION(2) :: remainder_location

      ! Used to derive a decomposition-independent NUM for newly spawned
      ! particles: cum_before(i,j) = how many new particles are spawned at
      ! cells before (i,j) in canonical (i,j) order. MAT_new_indv is
      ! identical on every rank (built from mat_all_eggs, an MPI_ALLREDUCE'd
      ! quantity), so this offset is too -- unlike idx_s, which only gives
      ! each rank a non-overlapping array-index range and must stay
      ! rank-dependent.
      INTEGER, DIMENSION(imax + 2, jmax + 2) :: cum_before
      INTEGER :: cum_running, nb_part_total_before

      ! Mortality variables
      REAL(KIND=rlg), DIMENSION(nb_species) :: Z1, Z2
      LOGICAL, SAVE :: first_timestep_ibm = .true.

      ! Per-patch buffers of each particle's number_tot/weight_tot/struc_ad
      ! contribution, summed deterministically (not via MPI_ALLREDUCE) once
      ! the patch is done ; see the reduction site after "END DO ! particle".
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:) :: contrib_number, contrib_weight, contrib_struc
      INTEGER, ALLOCATABLE, DIMENSION(:) :: contrib_num
      INTEGER :: p_contrib, i_contrib
#ifdef MPI
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:) :: contrib_number_glob, contrib_weight_glob, contrib_struc_glob
      INTEGER, DIMENSION(0:NNODES - 1) :: counts_contrib, displs_contrib
      INTEGER :: nb_contrib_total
      INTEGER, ALLOCATABLE, DIMENSION(:) :: iperm_contrib
#endif

      !!----------------------------------------------------------------------
      !! * Executable part

      ! If transport not needed (e.g. juvenile/adult stage), this will be handled in
      ! LAGRANGIAN_update through particle%hadv and particle%itypevert
      CALL LAGRANGIAN_update(xe, uz, vz, Istr, Iend, Jstr, Jend)

      ! Save old year for reproduction
      CALL tool_decompdate(tool_sectodat(time), jj, mm_clock, aaaa, hh, minu, sec)

      ! Absolute model hour for fish movement
      current_hour = FLOOR(time/3600.0_rlg)

      jjulien = tool_julien(jj, mm_clock, aaaa) - tool_julien(1, 1, aaaa) + 1
      IF (debuse .AND. .NOT. F_Fix) THEN
         CALL readfood3d(Istr, Iend, Jstr, Jend, first_timestep_ibm)
         first_timestep_ibm = .false.
      END IF

      ! Remise a 0 de la matrice des oeufs pondus avant boucle sur les patches
      IF (repro) mat_eggs = 0._rsh

      !--------------------------------------------------------------
      ! Common part to all species
      !---------------------------------------------------------------
      dtm = dt   ! dt = CROCO time step

#ifdef MPI
      down_give = 0
      up_give = 0
      right_give = 0
      left_give = 0
#endif

      ! Managing numerical spawning = release of new particle (real adult spawning is hanled in foil_debmodel)
      ! Test if we have changed the year and update new_cohort for all species
      IF (current_year /= aaaa) new_cohort = .TRUE.
      
      ! Implement time_to_spawn, synchronous for all patches
      ! independently of spawning season which is controled by foil_debmodel
      time_to_spawn = (time >= t_spawn)
      IF (time_to_spawn) THEN
         t_spawn = t_spawn + dt_spawn
      END IF

      ! ================================
      ! ===     Start loop on patches
      patch => patches%first
      DO n = 1, patches%nb

         IF ((time < patch%t_beg) .OR. (time > patch%t_end)) THEN
            patch => patch%next
            CYCLE
         END IF

         SELECT CASE (TRIM(patch%species))
         CASE ('anchovy')
            ind_species = 1
         CASE ('sardine')
            ind_species = 2
         CASE DEFAULT
            PRINT *, 'ERROR: Unknown patch species: ', TRIM(patch%species)
            CALL_MPI MPI_FINALIZE(ierr_mpi)
            STOP
         END SELECT

         ! ================================
         ! ===     Start loop on particles
         nb_part = patch%nb_part_alloc
         ALLOCATE (contrib_number(nb_part), contrib_weight(nb_part), contrib_struc(nb_part))
         ALLOCATE (contrib_num(nb_part))
         contrib_number = 0._rlg; contrib_weight = 0._rlg; contrib_struc = 0._rlg
         p_contrib = 0
         DO m = 1, nb_part

            particle => patch%particles(m)

            ! Skip killed or flagged fish
            IF (.NOT. particle%active) CYCLE
            IF (particle%flag == -valmanq) particle%super = 0._rlg
            IF ((particle%super <= 1.0_rsh) .OR. (particle%flag == -valmanq)) CYCLE

            ! Update age of fish
            IF (current_day /= jj) particle%age = particle%age + 1

            ! Maximum lifespan is an individual property: particles in the same
            ! patch may have different ages, especially after a restart
            ! warning : so far these individuals are not tracked in Death_NAT
            IF (particle%age >= REAL(duration(ind_species), rsh)) THEN
               particle%super = 0.0_rsh
               particle%flag = -valmanq
               CYCLE
            END IF

            ! This particle will reach the number_tot/weight_tot/struc_ad
            ! contribution sites below; reserve its contribution slot now.
            p_contrib = p_contrib + 1
            contrib_num(p_contrib) = particle%num

            IF (yearclass == aaaa .and. particle%age > 101.0_rlg) particle%AgeClass = particle%AgeClass + 1

            pos%xp = particle%xpos; pos%yp = particle%ypos
            call define_pos(pos)
            CALL ibm_loc_xyz(pos%idx_r, pos%idy_r, particle%spos, &
                             px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, kp, km, &
                             Istr, Iend, Jstr, Jend)

            !---------------------------------------------------------------
            ! Specific models with calls to subroutines
            !---------------------------------------------------------------

            ! ===================================
            ! ===   Fish life changes

            ! size in cm
            update = .TRUE.

            ! --------------------------------------------------------------
            ! -----            STAGE 1  : eggs, buyoancy               -----
            !---------------------------------------------------------------
            IF (particle%stage == 1) THEN
               particle%temp = ibm_traint(temp, xe, particle%spos, kp, km, px, py, &
                                          igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                          Istr, Iend, Jstr, Jend)

               IF (patch%species == 'anchovy') THEN
                  ! Egg density dependent on development (Adapted from Ospina 2012 with our data)
                  particle%density = particle%denspawn + 3.2029_rsh*particle%Drate - 7.4937_rsh*(particle%Drate)**2 &
                                     - 3.0858_rsh*(particle%Drate)**3 + 9.0376_rsh*(particle%Drate)**4

                  ! Egg development rate (Regner, 1996)
                  particle%Drate = particle%Drate + (dtm/86400.0_rsh)*0.000559153_rsh*(particle%temp)**2.290236_rsh
                  ! Egg mortality
                  !particle % super = (1.0_rsh-0.266_rsh*dtm/86400.0_rsh)*particle % super
               END IF

               IF (patch%species == 'sardine') THEN
                  ! Egg density dependent on development (Garcia-Garcia. Coefs a reajuster avec nos données)
                  particle%density = particle%denspawn + 2.58_rsh*(0.0012_rsh - 1.8528_rsh*particle%Drate &
                                                                   + 15.507_rsh*(particle%Drate)**2 - &
                                                                   41.1312_rsh*(particle%Drate)**3 &
                                                                   + 40.5289_rsh*(particle%Drate)**4 - &
                                                                   12.1166*(particle%Drate)**5)

                  ! Egg developement miranda Peck (dvpt prédit pour dt en jour) dtm en s
                  particle%Drate = particle%Drate + ((dtm/86400.0_rsh)*0.17_rsh*(particle%temp)**1.9286_rsh)/100.0_rsh
               END IF

               ! Salinity at particle location
               sal_part = ibm_traint(sal, xe, particle%spos, kp, km, px, py, igg, idd, jbb, jhh, &
                                     hlb, hrb, hlt, hrt, Istr, Iend, Jstr, Jend)

               ! Buyoncy
               particle%w = ibm_buoy(particle%density, particle%size, particle%temp, sal_part)

               IF (particle%Drate >= 1.0_rsh) THEN
                  particle%Drate = 0.0_rsh
                  particle%stage = 2
                  particle%size = 0.35_rsh ! on force eclosion taille fixe
                  particle%w = 0.0_rsh
                  update = .FALSE.
               END IF
            END IF ! end of stage 1

            ! --------------------------------------------------------------
            ! -----       STAGE 2  :  yolk sac larva, buoyancy         -----
            !---------------------------------------------------------------

            IF (particle%stage == 2 .AND. update) THEN
               particle%temp = ibm_traint(temp, xe, particle%spos, kp, km, px, py, &
                                          igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                          Istr, Iend, Jstr, Jend)

               ! Buoyancy
               ! sal_part = ibm_traint(sal, xe, particle % spos, kp, km, &
               !                                  px,py,igg,idd,jbb,jhh,hlb,hrb,hlt,hrt,&
               !                                  Istr,Iend,Jstr,Jend)
               ! particle % w = ibm_buoy(particle%density, particle%size, particle%temp, sal_part)

               IF (patch%species == 'anchovy') THEN
                  ! Yolk sac larva development rate (Boussouar et al., 2001), Emmanuelle
                  particle%Drate = particle%Drate + (dtm/3600_rsh)*0.0000311717*(particle%temp)**2.1749
               END IF
               IF (patch%species == 'sardine') THEN
                  ! Yolk sac larvae developement rate Zweifel and Lasker 1976 + Rose et al 2015 for sardinops sagax
                  particle%Drate = particle%Drate + (dtm/86400)* &
                                   0.001_rsh*exp(6.19_rsh*(1.0_rsh - exp(-0.050_rsh*particle%temp))) &
                                   /log(5.15_rsh/(5.15_rsh - log(5.970_rsh/3.740_rsh)))
               END IF

               ! Growth (simple as function of Drate as not handled in DEB model so far)
               particle%size = 0.35_rsh + (0.4_rsh - 0.35_rsh)*particle%Drate
               IF (particle%Drate >= 1.0_rsh) THEN
                  particle%stage = 3
                  particle%size = 0.4_rsh ! on force ouverture bouche a taille fixe (cm) tant que yolk sac pas dans DEB, Regner 1996
                  update = .FALSE.
               END IF
            END IF ! end of stage 2

            ! --------------------------------------------------------------
            ! -----    STAGE 3  : larva without vertical migration     -----
            !---------------------------------------------------------------
            IF (particle%stage == 3 .AND. update) THEN
               particle%temp = ibm_traint(temp, xe, particle%spos, kp, km, px, py, &
                                          igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                          Istr, Iend, Jstr, Jend)

               depth_day = 25.0_rsh
               depth_night = 25.0_rsh

               !sal_part = ibm_traint(sal, xe, particle % spos, kp, km,    &
               !                      px,py,igg,idd,jbb,jhh,hlb,hrb,hlt,hrt,&
               !                      Istr,Iend,Jstr,Jend)
               !particle%w = ibm_buoy(particle%density, particle%size, particle%temp, sal_part)

               w_max = particle%size/10.0_rsh/100.0_rsh ! m.s-1
               particle%w = ibm_nycth_mig(depth_day, depth_night, w_max, w_max, particle, alpha_w)

               ! Growth
               IF (debuse) CALL deb_cycle(particle, dtm, aaaa, mm_clock, jj, patch%species)
               IF (particle%size >= 0.6_rsh) THEN
                  particle%stage = 4
                  update = .FALSE.
               END IF
            END IF ! end of stage 3

            ! --------------------------------------------------------------
            ! -----           STAGE 4  : nycthemeral migration         -----
            !---------------------------------------------------------------

            IF (particle%stage == 4 .AND. update) THEN
               particle%temp = ibm_traint(temp, xe, particle%spos, kp, km, px, py, &
                                          igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                          Istr, Iend, Jstr, Jend)
               depth_day = 25.0_rsh
               depth_night = 0.0_rsh

               ! Calculate an optimal depth ?
               w_max = particle%size/1d3 ! m.s-1
               particle%w = ibm_nycth_mig(depth_day, depth_night, w_max, w_max, particle, alpha_w)

               ! Growth
               IF (debuse) CALL deb_cycle(particle, dtm, aaaa, mm_clock, jj, patch%species)
               IF (particle%H >= particle%Hj) THEN
                  particle%stage = 5
                  particle%hadv = .FALSE. ! stop advection/diffusion in the horizontal from stage 5
                  ! when better movement algorithm for adult better to only turn off vertical ad / diff
                  particle%itypevert = 0 ! stop advection/diffusion in the vertical from stage 5
                  particle%zpos = 0.0_rsh
                  particle%w = 0.0_rsh
                  particle%dayjuv = jjulien
                  update = .FALSE.
               END IF
            END IF ! end of stage 4

            ! -------------------------------------------------------------------------
            ! -----    STAGE 5  : Horizontal swimming, distribution from file     -----
            !--------------------------------------------------------------------------
            ! Juvenile
            IF (particle%stage == 5 .AND. update) THEN
               ! Vertical position
               night = .FALSE.
               IF (srflx(NINT(pos%idx_r), NINT(pos%idy_r))*rho0*Cp == 0.0_rsh) THEN
                  night = .TRUE.
               END IF
               ! if deb_use should be added, but min and maxdepth needed for temperature
               IF (particle%H < particle%Hp .AND. jjulien >= particle%dayjuv .AND. jjulien < 330) THEN
                  IF (night) THEN ! Juvenile Nuit
                     mindepth = 0.0_rsh
                     maxdepth = 30.0_rsh
                  ELSE! Juvenile day
                     mindepth = min(30.0_rsh, 2.27_rsh*particle%size) ! Boyra, 2013
                     maxdepth = 30.0_rsh + (120.0_rsh - 30.0_rsh)*(1.0_rsh - (330.0_rsh - REAL(jjulien, rsh)) &
                                                                   /(330.0_rsh - REAL(particle%dayjuv, rsh)))
                  END IF
               ELSE
                  IF (jjulien <= 90 .OR. jjulien >= 330) THEN !winter
                     mindepth = 40.0_rsh
                     maxdepth = 120.0_rsh
                  ELSE
                     IF (night) THEN ! spring/summer
                        ! Adulte Nuit
                        mindepth = 0.0_rsh
                        maxdepth = 40.0_rsh
                     ELSE ! Adult day
                        mindepth = 30.0_rsh
                        maxdepth = 120.0_rsh
                     END IF
                  END IF
               END IF

               !PRINT*, 'Min max Depth :', particle%num, particle%stage,mindepth,maxdepth,jjulien,particle%dayjuv,particle%H,Hp
               particle%temp = ibm_proftraint(temp, mindepth, maxdepth, px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)

               ! Growth
               IF (debuse) CALL deb_cycle(particle, dtm, aaaa, mm_clock, jj, patch%species)

               ! Active MOVEMENT
               IF (adult_move) THEN

                  ! Time step to calculate fish movement, depending on size of the fish
                  dh = NINT((100.0/(1.5*particle%size*3600.0))* &
                            MAX(om_r(nint(pos%idx_r), nint(pos%idy_r)), on_r(nint(pos%idx_r), nint(pos%idy_r))))

                  ! Initialize the movement clock
                  IF (particle%hmove == 0) particle%hmove = current_hour

                  IF (current_hour >= particle%hmove + dh) THEN

                     CALL fish_move(particle, ind_species, xe, active_move_min_depth)
                     particle%hmove = current_hour

                     pos_ad%xp = particle%xpos; pos_ad%yp = particle%ypos
                     CALL define_pos(pos_ad)

                     ! total depth at particle s location
                     CALL loc_h0(pos_ad%idx_r, pos_ad%idy_r, px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                 Istr, Iend, Jstr, Jend)
                     particle%xe = xeint(xe, px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                         Istr, Iend, Jstr, Jend)
                     particle%h0 = h0int(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                     particle%d3 = particle%h0 + particle%xe
                     particle%hc = hc_sigint(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)

                  END IF

               END IF ! adult_move

               ! SI le super individu n'atteint pas le stade 6 et que jjulien = dayjuv,
               ! alors mindepth = maxdepth et l'interpolation de la temperature plante.
               IF (particle%H >= particle%Hp .or. particle%age == 364) THEN
                  particle%stage = 6
                  update = .FALSE.
               END IF
            END IF ! end of stage 5

            ! -------------------------------------------------------------------------
            ! -----    STAGE 6  : Horizontal swimming, distribution from file     -----
            !--------------------------------------------------------------------------
            ! Adult
            IF (particle%stage == 6) THEN
               ! Vertical position
               night = .FALSE.

               IF (srflx(NINT(pos%idx_r), NINT(pos%idy_r))*rho0*Cp <= 0.0_rsh) THEN
                  ! Valeur seuil de radiation pour l'alternance jour/nuit
                  night = .TRUE.
               END IF
               IF (jjulien <= 90 .OR. jjulien >= 330) THEN !winter
                  mindepth = 40.0_rsh
                  maxdepth = 120.0_rsh
               ELSE
                  IF (night) THEN ! spring/summer
                     ! Adulte Nuit
                     mindepth = 0.0_rsh
                     maxdepth = 40.0_rsh
                  ELSE ! Adult day
                     mindepth = 30.0_rsh
                     maxdepth = 120.0_rsh
                  END IF
               END IF

               particle%temp = ibm_proftraint(temp, mindepth, maxdepth, px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)

               IF (debuse) CALL deb_cycle(particle, dtm, aaaa, mm_clock, jj, patch%species)

               ! Active MOVEMENT
               IF (adult_move) THEN

                  ! Time step to calculate fish movement, depending on size of the fish
                  dh = NINT((100.0/(1.5*particle%size*3600.0))* &
                            MAX(om_r(nint(pos%idx_r), nint(pos%idy_r)), on_r(nint(pos%idx_r), nint(pos%idy_r))))

                  ! Initialize the movement clock
                  IF (particle%hmove == 0) particle%hmove = current_hour

                  IF (current_hour >= particle%hmove + dh) THEN

                     CALL fish_move(particle, ind_species, xe, active_move_min_depth)
                     particle%hmove = current_hour

                     pos_ad%xp = particle%xpos; pos_ad%yp = particle%ypos
                     CALL define_pos(pos_ad)

                     ! total depth at particle s location
                     CALL loc_h0(pos_ad%idx_r, pos_ad%idy_r, px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                 Istr, Iend, Jstr, Jend)
                     particle%xe = xeint(xe, px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                         Istr, Iend, Jstr, Jend)
                     particle%h0 = h0int(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                     particle%d3 = particle%h0 + particle%xe
                     particle%hc = hc_sigint(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)

                  END IF

               END IF ! adult_move

            END IF ! end of stage 6

            ! ==================================================================================
            ! Vertical movement and check for bottom and surface boundaries
            zlag = -particle%zpos + particle%xe                ! switch from immersion to real z
            zlag = zlag + particle%w*dtm                       ! update position
            zlag = MIN(MAX(zlag, -particle%h0), particle%xe)   ! check boundaries
            particle%zpos = -zlag + particle%xe                ! immersion
            CALL ztosiggen(zlag, slag, particle%xe, particle%h0, particle%hc)
            particle%spos = slag

            ! ===========================================
            ! ===    Different sources of mortality
            !---------------------------------------------------------------
            ! Natural Mortality - size dependent (Menu et al.)
            Z1(ind_species) = 0.0_rlg
            IF (patch%species == 'anchovy') THEN        ! Equivalent to (ind_species == 1)
               Z1(ind_species) = Z0_species(ind_species) + &
                                 (Ze_species(ind_species) - Z0_species(ind_species))* &
                                 exp(-z_decay_species(ind_species)*(particle%size - 0.0855_rlg)) ! size egg EN DUR
            ELSE IF (patch%species == 'sardine') THEN   ! Equivalent to (ind_species == 2)
               Z1(ind_species) = Z0_species(ind_species) + &
                                 (Ze_species(ind_species) - Z0_species(ind_species))* &
                                 exp(-z_decay_species(ind_species)*(particle%size - 0.1608_rlg)) ! size egg EN DUR
            END IF

            ! The mortality of Somarakis is daily, so 86400 is OK
            particle%Death_NAT = particle%Death_NAT + particle%super*(1 - exp(-(Z1(ind_species)*dtm/86400_rlg)))
            particle%super = particle%super*exp(-Z1(ind_species)*dtm/86400_rlg)

            ! ================================================
            ! ===                                          ===
            ! ===             FISHING MORTALITY            ===
            IF (fish_mort) CALL death_by_fishing(particle, patch%species, aaaa, mm_clock, dtm)

            ! Some variables on whole population to calculate fishing.
            ! Accumulated into this particle's own contrib_number/weight slot
            ! rather than directly into number_tot/weight_tot (see the
            ! reduction site after "END DO ! particle" below).
            IF (particle%stage >= 5 .and. particle%AgeClass >= 1) THEN
               IF (patch%species == 'anchovy') THEN
                  contrib_number(p_contrib) = contrib_number(p_contrib) + particle%super* &
                                            selec_dome_or_asymp(particle%size, alpha_sel(ind_species), &
                                                                beta_sel(ind_species))
                  contrib_weight(p_contrib) = contrib_weight(p_contrib) + (particle%Wdeb*particle%super)* &
                                            selec_dome_or_asymp(particle%size, alpha_sel(ind_species), &
                                                                beta_sel(ind_species))
               ELSE IF (patch%species == 'sardine') THEN
                  contrib_number(p_contrib) = contrib_number(p_contrib) + particle%super* &
                                            selec_dome_or_asymp(particle%size, alpha_sel(ind_species), &
                                                                beta_sel(ind_species))
                  contrib_weight(p_contrib) = contrib_weight(p_contrib) + (particle%Wdeb*particle%super)* &
                                            selec_dome_or_asymp(particle%size, alpha_sel(ind_species), &
                                                                beta_sel(ind_species))
               END IF
            END IF

            IF (ind_species == 1 .and. jjulien == 135 .and. fishing_strategy == 'HCR' .and. particle%AgeClass >= 1) THEN
               contrib_number(p_contrib) = contrib_number(p_contrib) + particle%super
               contrib_weight(p_contrib) = contrib_weight(p_contrib) + (particle%Wdeb*particle%super)
            END IF

            !---------------------------------------------------------------
            ! Density dependance, name struc_ad misleading, we take everybody (Menu et al. 2023)
            IF (particle%stage >= 3) contrib_struc(p_contrib) = contrib_struc(p_contrib) + (particle%WV*particle%super)

            !---------------------------------------------------------------
            ! Add all eggs in mat_eggs, matrix for spawn, looking at the species
            IF (repro) THEN
               ! When time to spawn comes, particle releases all accumulated eggs (Neggs) in mat_eggs where it is
               pos%xp = particle%xpos
               pos%yp = particle%ypos
               CALL define_pos(pos)

               IF (time_to_spawn .and. particle%Neggs > 0.0_rsh .and. &
                   rmask(NINT(pos%idx_r), NINT(pos%idy_r)) > 0.5_rsh) THEN
                  mat_eggs(NINT(particle%xpos), NINT(particle%ypos), ind_species) = &
                     mat_eggs(NINT(particle%xpos), NINT(particle%ypos), ind_species) + particle%Neggs
                  particle%Neggs = 0.0_rsh
               END IF
            END IF

         END DO ! particle

         ! Gather this patch's contributions to MASTER sorted by NUM (like
         ! the file writer below) and sum them there, deterministically.
         ! Valid on MASTER only until the broadcast after the patch loop.
#ifdef MPI
         CALL MPI_gather_sort_counts(p_contrib, counts_contrib, displs_contrib, nb_contrib_total)
         CALL MPI_gather_sort_perm(p_contrib, contrib_num(1:p_contrib), counts_contrib, displs_contrib, &
                                   nb_contrib_total, iperm_contrib)
         CALL MPI_gather_sort_var(p_contrib, contrib_number(1:p_contrib), counts_contrib, displs_contrib, &
                                  nb_contrib_total, iperm_contrib, contrib_number_glob)
         CALL MPI_gather_sort_var(p_contrib, contrib_weight(1:p_contrib), counts_contrib, displs_contrib, &
                                  nb_contrib_total, iperm_contrib, contrib_weight_glob)
         CALL MPI_gather_sort_var(p_contrib, contrib_struc(1:p_contrib), counts_contrib, displs_contrib, &
                                  nb_contrib_total, iperm_contrib, contrib_struc_glob)
         IF (MASTER) THEN
            DO i_contrib = 1, nb_contrib_total
               number_tot(ind_species) = number_tot(ind_species) + contrib_number_glob(i_contrib)
               weight_tot(ind_species) = weight_tot(ind_species) + contrib_weight_glob(i_contrib)
               struc_ad(ind_species) = struc_ad(ind_species) + contrib_struc_glob(i_contrib)
            END DO
         END IF
         DEALLOCATE (iperm_contrib, contrib_number_glob, contrib_weight_glob, contrib_struc_glob)
#else
         DO i_contrib = 1, p_contrib
            number_tot(ind_species) = number_tot(ind_species) + contrib_number(i_contrib)
            weight_tot(ind_species) = weight_tot(ind_species) + contrib_weight(i_contrib)
            struc_ad(ind_species) = struc_ad(ind_species) + contrib_struc(i_contrib)
         END DO
#endif
         DEALLOCATE (contrib_number, contrib_weight, contrib_struc, contrib_num)

         patch => patch%next

      END DO ! patch

      ! ===================================================================================================
      ! =====                                                                                         =====
      ! =====                                     REPRODUCTION                                        =====
      ! =====                                                                                         =====
      ! ===================================================================================================

      IF (repro) THEN

         ! Init des objets avant MPI pour eviter toute valeur par defaut
         mat_all_eggs = 0._rsh

         ! If time to spawn, partage des informations de reproduction obtenus par chaque proc
         IF (time_to_spawn) THEN
#ifdef MPI
            ! Somme tous les oeufs relaches dans mat_all_eggs et partage cette matrice a tous les procs
            CALL MPI_ALLREDUCE(mat_eggs, mat_all_eggs, (imax + 2)*(jmax + 2)*nb_species, MPI_DOUBLE_PRECISION, &
                               MPI_SUM, MPI_COMM_WORLD, ierr_mpi)
#else
            mat_all_eggs = mat_eggs
#endif
         END IF  ! time_to_spawn

         DO ind = 1, nb_species
            spawn(ind) = (time_to_spawn .AND. SUM(mat_all_eggs(:, :, ind)) > 0.0_rlg) ! Some eggs were spawn by the given species
            first_spawn(ind) = spawn(ind) .AND. new_cohort(ind)                        ! ... and this is the first time .

            ! --- Create new patch and new file to store new patch (at each first spawn of each year for each species)
            IF (first_spawn(ind)) THEN
               new_cohort(ind) = .FALSE.

               ! If spawning happen for the first time, we have to create an appropriate data structure :
               ! it is a new patch (a child one).
               child_patch => patch_list_append(patches)
               child_patch%t_beg = time
               child_patch%t_end = child_patch%t_beg + duration(ind)*24.0_rlg*3600.0_rlg
               child_patch%t_save = time
               child_patch%parent_id = patches%nb + 1                ! keep track of the childs parent
               child_patch%yearref = current_year
               ! At the first time step of a new year, current_year still contains the
               ! previous year until it is updated at the end of ibm_3d. 
               IF (current_year /= aaaa) child_patch%yearref = current_year + 1
               call read_run_info(child_patch%run_id)  ! read file FOIL.info

               ! Inherit default values for new particles
               IF (ind == 1) THEN
                  child_patch%init_particle = init_anchovy_egg
                  WRITE (fileout_suffix, '("_",i0,".nc")') current_year  ! child_patch % generation
                  child_patch%file_out = trim(dir_pathout)//"anchovy"//fileout_suffix
                  child_patch%species = "anchovy"    ! Initialize species of the patch
               ELSE IF (ind == 2) THEN
                  child_patch%init_particle = init_sardine_egg
                  WRITE (fileout_suffix, '("_",i0,".nc")') current_year  ! child_patch % generation
                  child_patch%file_out = trim(dir_pathout)//"sardine"//fileout_suffix
                  child_patch%species = "sardine"    ! Initialize species of the patch
               END IF

               ! Allocate memory for new particles
               CALL init_patch(child_patch, 0)               ! No allocation yet
               child_patch%nb_part_max = max_part           ! Initialize max part allowed in patch
               first_spawn(ind) = .FALSE.

            END IF    ! first_spawn

            ! --- Create new particles in the patch
            IF (spawn(ind)) THEN
               ! Look for the child patch
               child_patch => patches%first
               SELECT CASE (TRIM(child_patch%species))
               CASE ('anchovy')
                  child_ind_species = 1
               CASE ('sardine')
                  child_ind_species = 2
               CASE DEFAULT
                  PRINT *, 'ERROR: Unknown child patch species: ', TRIM(child_patch%species)
                  CALL_MPI MPI_FINALIZE(ierr_mpi)
                  STOP
               END SELECT

               DO WHILE ((child_patch%yearref /= aaaa) .or. (child_ind_species /= ind))
                  child_patch => child_patch%next
                  IF (.NOT. ASSOCIATED(child_patch)) THEN
                     ! This shall never happen !
                     PRINT *, " ERROR: child patch not found."
                     CALL_MPI MPI_FINALIZE(ierr_mpi)
                     STOP
                  END IF

                  SELECT CASE (TRIM(child_patch%species))
                  CASE ('anchovy')
                     child_ind_species = 1
                  CASE ('sardine')
                     child_ind_species = 2
                  CASE DEFAULT
                     PRINT *, 'ERROR: Unknown child patch species: ', TRIM(child_patch%species)
                     CALL_MPI MPI_FINALIZE(ierr_mpi)
                     STOP
                  END SELECT
               END DO

               ! This yearly container receives newborns at several spawning
               ! events. Keep it active until the youngest cohort reaches its
               ! own maximum lifespan; death itself is handled per particle.
               child_patch%t_end = MAX(child_patch%t_end, &
                                       time + REAL(duration(ind), rlg)*86400.0_rlg)

               ! Determination du nombre d'individus qui vont apparaitre, selon le nombre vise et le nombre d'oeufs pondus
               target_particles = target_particles_per_spawn(ind)
               ratio = REAL(target_particles, kind=rsh)/SUM(mat_all_eggs(:, :, ind))
               MAT_particle_quota = mat_all_eggs(:, :, ind)*ratio
               MAT_new_indv = FLOOR(MAT_particle_quota)

               ! Assign the remaining particles to the largest fractional quotas
               remaining_particles = target_particles - SUM(MAT_new_indv)
               DO k = 1, remaining_particles
                  remainder_location = MAXLOC(MAT_particle_quota - REAL(MAT_new_indv, kind=rsh), &
                                              MASK=mat_all_eggs(:, :, ind) > 0.0_rsh)
                  i = remainder_location(1)
                  j = remainder_location(2)
                  MAT_new_indv(i, j) = MAT_new_indv(i, j) + 1
               END DO

               ! Recherche du nombre de particules a creer ( avec condition dans le domaine du proc si MPI)
               nb_new_particle = 0
               DO i = 1, imax + 2
                  DO j = 1, jmax + 2
                     IF (MAT_new_indv(i, j) .ne. 0.0_rsh) THEN
                        IF (is_local_position(REAL(i, rsh), REAL(j, rsh), &
                                              Istr, Iend, Jstr, Jend)) THEN
                           nb_new_particle = nb_new_particle + MAT_new_indv(i, j)
                        END IF
                     END IF
                  END DO
               END DO

               !! Compute start index (array slot, per-rank, non-overlapping) for new particles
#ifdef MPI
               CALL MPI_gather_sort_counts(nb_new_particle, counts, displs, nb_part_total_dummy)
               idx_s = child_patch%nb_part_total + displs(mynode)
#else
               idx_s = child_patch%nb_part_total
#endif
               idx_e = idx_s - 1 + nb_new_particle

               ! Cumulative particle count before each (i,j) cell, in the same
               ! canonical order used below to assign NUM -- see cum_before's
               ! declaration comment.
               nb_part_total_before = child_patch%nb_part_total
               cum_running = 0
               DO i = 1, imax + 2
                  DO j = 1, jmax + 2
                     cum_before(i, j) = cum_running
                     cum_running = cum_running + MAT_new_indv(i, j)
                  END DO
               END DO

               ! Add number of new particles proc per proc if MPI, all at once otherwise
               CALL_MPI ADD_ALL_MPI_INT(nb_new_particle)

               child_patch%nb_part_total = nb_new_particle + child_patch%nb_part_total

               ! --- Increase size of child patch
               new_size = child_patch%nb_part_total
               CALL resize_patch(child_patch, new_size)

               ! Si aucune nouvelle particule (notamment si MPI proc sans nouveau super indv), alors on passe au proc suivant
               IF (nb_new_particle == 0) CYCLE

               part_num = 0    ! Initialisation pour le calcul de NUM de la particule

               ! Calcul du nombre d'indv par super, egal pour tous les nouveaux supers sur un pas de temps
               ! Cond. IF Juste in case, ne devrait jamais se produire.
               IF (nb_new_particle > 0) new_super = SUM(mat_all_eggs(:, :, ind))/nb_new_particle

               ! Parcours de MAT_new_indv pour avoir les nouvelles particules
               DO i = 1, imax + 2
                  DO j = 1, jmax + 2
                     IF (MAT_new_indv(i, j) .ne. 0.d0) THEN
                        ! Check if inside good MPI proc or if inside the domain (if not MPI)
                        IF (is_local_position(REAL(i, rsh), REAL(j, rsh), &
                                              Istr, Iend, Jstr, Jend)) THEN
                           ! Boucle sur le nombre d'indv a creer selon la valeur de MAT_new_indv
                           DO k = 1, MAT_new_indv(i, j)
                              ! New particle number
                              part_num = part_num + 1
                              last_ind = idx_s + part_num

                              ! Check if we have not reached the limit allowed by NetCDF output (+10%)
                              IF (child_patch%nb_part_total > child_patch%nb_part_max + child_patch%nb_part_max*0.1) THEN
                                 PRINT *, " ERROR: Not enough space in NetCDF file to store additional particles."// &
                                    " We have", child_patch%nb_part_max, " and need", child_patch%nb_part_total + &
                                    child_patch%nb_part_total*0.1, &
                                    " Please consider increasing nb_part_max."
                                 CALL_MPI MPI_FINALIZE(ierr_mpi)
                                 STOP
                              END IF

                              ! --- Initialize bio from patch save info
                              new_particle => child_patch%particles(last_ind)
                              new_particle = child_patch%init_particle
                              new_particle%active = .True.
                              ! NUM is derived from (i, j, k), this particle's position in the
                              ! spawn grid, rather than last_ind (a rank-cumulative array slot),
                              ! so it does not depend on which MPI rank ends up owning the
                              ! particle -- keeping NUM (and therefore trajectory identity)
                              ! reproducible across MPI decompositions. last_ind itself must stay
                              ! rank-dependent: it is this rank's private, non-overlapping slot in
                              ! child_patch%particles, not a particle identity.
                              new_particle%num = nb_part_total_before + cum_before(i, j) + k
                              new_particle%date_orig = time
                              ! hadv set in paralag.txt constrain all particles of a simulation
                              ! except if modified within the IBM depending on stage
                              new_particle%hadv = hadv

                              ! Initialize spawn position of the particle randomly in the new cell
                              draw_id = 0
                              CALL lag_random_number(reproducibility, new_particle%num, draw_id, harvest)
                              new_particle%xpos = min(real(i, kind=rsh) + harvest - 0.49_rsh, real(i, kind=rsh) + 0.49_rsh)
                              CALL lag_random_number(reproducibility, new_particle%num, draw_id, harvest)
                              new_particle%ypos = min(real(j, kind=rsh) + harvest - 0.49_rsh, real(j, kind=rsh) + 0.49_rsh)

                              ! Randomly place the particle between 0 and 20m
                              CALL lag_random_number(reproducibility, new_particle%num, draw_id, harvest)
                              new_particle%zpos = 20*abs(harvest)

                              new_particle%stage = 1

                              ! New particle global position
                              new_pos%xp = new_particle%xpos; new_pos%yp = new_particle%ypos
                              ! Convert to local position inside proc if MPI, doesn't change anything in sequential
                              call define_pos(new_pos)

                              ! Get bathymetry information for ztosiggen function
                              CALL loc_h0(new_pos%idx_r, new_pos%idy_r, px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                          Istr, Iend, Jstr, Jend)
                              new_particle%h0 = h0int(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                              new_particle%xe = xeint(xe, px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt, &
                                                      Istr, Iend, Jstr, Jend)
                              new_particle%hc = hc_sigint(px, py, igg, idd, jbb, jhh, hlb, hrb, hlt, hrt)
                              new_particle%d3 = new_particle%xe + new_particle%h0

                              ! Convert the particle's immersion depth (zpos) to its sigma
                              ! position (spos), as done for initial particles in LAGRANGIAN_init
                              zlag = -new_particle%zpos + new_particle%xe ! switch from immersion to real z
                              CALL ztosiggen(zlag, slag, new_particle%xe, new_particle%h0, new_particle%hc)
                              new_particle%spos = slag

                              ! Init IBM parameters of the particle
                              IF (debuse) CALL ibm_parameter_init(new_particle, child_patch%species, xe, sal, temp, &
                                                                  Istr, Iend, Jstr, Jend)

                              new_particle%super = new_super

                              ! Init DEB parameters
                              IF (debuse) CALL deb_egg_init(new_particle, child_patch%species)

                              ! Biological parameters
                              IF (debuse) new_particle%yearspawn = aaaa + 1  ! on ne pond qu'a 1 an minimum
                              CALL_MPI init_mpi_type_particle                   ! Init created particle for MPI

                           END DO
                        END IF   ! localisation in domain
                     END IF   ! Mat_new_eggs
                  END DO
               END DO   ! End do on new_eggs_sum matrix

            END IF      ! spawn
            spawn(ind) = .false.
         END DO   ! Nb species

         ! Remise a 0 de la matrice des oeufs pondus avant fin de ce pas de temps
         mat_eggs = 0._rsh

      END IF ! repro

      !!! Partie commentee dans le code de Clara
      !IF (jjulien == 135 .and. fishing_strategy == 'HCR') THEN
      !
      !    IF (weight_tot <= 24000000000.0_rlg) THEN
      !       Zfishing =  0.0_rlg
      !    ENDIF
      !
      !    IF (weight_tot > 24000000000.0_rlg .AND. weight_tot <= 89000000000.0_rlg) THEN
      !       allowed_catch_g = (-2600000000.0_rlg + (0.40 * weight_tot)) / 365.0_rlg
      !       allowed_catch_g = allowed_catch_g * multiplier_tac
      !       mean_individual_weight = weight_tot / number_tot
      !       allowed_catch_n = allowed_catch_g / mean_individual_weight
      !       Zfishing = -log ( (number_tot - allowed_catch_n) / number_tot)
      !    ENDIF
      !
      !    IF (weight_tot > 89000000000.0_rlg) THEN
      !       allowed_catch_g = 33000000000.0_rlg / 365.0_rlg
      !       allowed_catch_g = allowed_catch_g * multiplier_tac
      !       mean_individual_weight = weight_tot / number_tot
      !       allowed_catch_n = allowed_catch_g / mean_individual_weight
      !       Zfishing = -log ( (number_tot - allowed_catch_n) / number_tot)
      !    ENDIF
      !
      !    print*, weight_tot, allowed_catch_n, number_tot, mean_individual_weight, Zfishing, situation, year
      !
      !ENDIF

      ! Update current day and year once all particles were updated
      current_year = aaaa
      current_day = jj
      IF (yearclass == aaaa) yearclass = yearclass + 1

      ! For catches
      DO i = 1, nb_species

         CALL_MPI BCAST_MPI_REAL(struc_ad(i))
         ! Parametre pour mortalite et densite-dependance
         struc_ad_dd_DEB(i) = struc_ad(i)
         struc_ad(i) = 0._rlg

         CALL_MPI BCAST_MPI_REAL(number_tot(i))
         CALL_MPI BCAST_MPI_REAL(weight_tot(i))
         IF (number_tot(i) > 0._rlg) THEN
            Wdeb_mean(i) = weight_tot(i)/number_tot(i)
            biom_tot(i) = weight_tot(i)

            weight_tot(i) = 0._rlg
            number_tot(i) = 0._rlg
         END IF
      END DO

#ifdef MPI
      ! Exchange particles if it changed proc domain, because of fish_move
      CALL ex_traj(down_give, up_give, right_give, left_give)
#endif

   ! Save particle properties
   CALL ibm_save

   END SUBROUTINE ibm_3d

   !!======================================================================
   SUBROUTINE ibm_save
      !&E---------------------------------------------------------------------
      !&E                 ***  ROUTINE ibm_save  ***
      !&E
      !&E ** Purpose : Save trajectories and DEB-IBM variables
      !&E
      !&E ** Description    :
      !&E ** Called by      : ibm_init, ibm_3d
      !&E ** External calls : ionc4_createfile_traj,ionc4_createvar_traj
      !&E                     ionc4_write_trajt,ionc4_write_time,ionc4_sync
      !&E                     tool_ind2lat,tool_ind2lon
      !&E                     MPI_gather_sort_counts,MPI_gather_sort_perm,
      !&E                     MPI_gather_sort_var
      !&E ** Reference :
      !&E
      !&E ** History :
      !&E       !  2011-01 (M. Huret)
      !&E       !  2011-10 (M. Huret) Introduction of MPI
      !&E       !  2014-12 (M. Honnorat) Adapt for IBM upgrade
      !&E       !  2024    (M. Caillaud, D. Gourves, M. Huret) Coupled with CROCO
      !&E---------------------------------------------------------------------

      !! * Modules used
      USE ionc4, ONLY: ionc4_createfile_traj, ionc4_createvar_traj, &
                       ionc4_write_trajt, &
                       ionc4_write_time, ionc4_sync, ionc4_gatt_char, &
                       ionc4_gatt_char_read, ionc4_gatt, ionc4_open, ionc4_close, &
                       ionc4_var_exists
      USE lagr_comtraj, ONLY: patches, type_patch, type_particle, dtsave_traj, ierrorlog
      USE lagr_trajectools, ONLY: tool_ind2lat, tool_ind2lon
#ifdef MPI
      USE lagr_trajmpi, ONLY: MPI_gather_sort_counts, MPI_gather_sort_perm, MPI_gather_sort_var
#endif

      !! * Arguments

      !! * Local declarations
      CHARACTER(LEN=lchain)                       :: file_out
      LOGICAL                                     :: l_out_nc4par
      INTEGER                                     :: n, m, num1, num2, nb_part, nb_part_nc, p, ierr_mpi
      REAL(kind=out)                              :: fillval
      REAL(kind=rsh)                               :: fillval_rsh
      INTEGER, ALLOCATABLE, DIMENSION(:)   :: num_out, stage_out
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)   :: lat_out, lon_out
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: dateo_out
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: temp_out
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: flag_out, spos_out, zpos_out, xpos_out, ypos_out
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: w_out
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: tot_depth_out
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: dens_out
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: size_out, nb_out, Drate_out
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: xe_out
      INTEGER, ALLOCATABLE, DIMENSION(:)   :: age_out, AgeClass_out
      INTEGER, ALLOCATABLE, DIMENSION(:)   :: hmove_out
      INTEGER, ALLOCATABLE, DIMENSION(:)   :: itypevert_out, hadv_out
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: food_out, f_out, Wdeb_out, Denspawn_out
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: NRJ_out
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: E_out, H_out, R_out, Neggs_out, Gam_out, L_out
      INTEGER, ALLOCATABLE, DIMENSION(:)   :: dayjuv_out, dayspawn_out, yearspawn_out, season_out, nbatch_out
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: neggs_tot_out
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: deaddeb_out
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: deadfishing_out, deadnatural_out
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: zoom_out
      TYPE(type_patch), POINTER    :: patch
      TYPE(type_particle), POINTER    :: particle
      LOGICAL                                     :: out_ex
      character(len=64) :: run_id_out
#ifdef MPI
      ! Used to gather all particles on MASTER, sorted by NUM, so that the
      ! record order in the file does not depend on the MPI domain decomposition
      ! and matches the sequential (non-MPI) output byte-for-byte.
      INTEGER, DIMENSION(0:NNODES - 1)            :: counts, displs
      INTEGER                                     :: nb_part_total
      INTEGER, ALLOCATABLE, DIMENSION(:)          :: iperm
      INTEGER, ALLOCATABLE, DIMENSION(:)          :: num_glob, stage_glob
      REAL(KIND=rlg), ALLOCATABLE, DIMENSION(:)   :: lat_glob, lon_glob
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: dateo_glob
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: temp_glob
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: flag_glob, zpos_glob, spos_glob
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: w_glob
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: xpos_glob, ypos_glob
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: tot_depth_glob
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: dens_glob
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: size_glob, nb_glob, Drate_glob
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: xe_glob
      INTEGER, ALLOCATABLE, DIMENSION(:)          :: age_glob, AgeClass_glob
      INTEGER, ALLOCATABLE, DIMENSION(:)          :: hmove_glob
      INTEGER, ALLOCATABLE, DIMENSION(:)          :: itypevert_glob, hadv_glob
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: food_glob, f_glob, Wdeb_glob, Denspawn_glob
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: E_glob, H_glob, R_glob, Neggs_glob, Neggs_tot_glob, Gam_glob, L_glob
      INTEGER, ALLOCATABLE, DIMENSION(:)          :: dayjuv_glob, dayspawn_glob, yearspawn_glob, season_glob, nbatch_glob
      REAL(KIND=out), ALLOCATABLE, DIMENSION(:)   :: deaddeb_glob
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: deadfishing_glob, deadnatural_glob
      REAL(KIND=rsh), ALLOCATABLE, DIMENSION(:)   :: zoom_glob
#endif

      !!----------------------------------------------------------------------
      !! * Executable part

      fillval = dg_valmanq_io
      fillval_rsh = dg_valmanq_io
#ifdef MPI
      l_out_nc4par = .true.
#else
      l_out_nc4par = .false.
#endif

      patch => patches%first

      DO n = 1, patches%nb
         IF ((time < patch%t_save) .OR. (time > patch%t_end)) THEN
            patch => patch%next
            CYCLE
         END IF

         IF (patch%nb_part_total == 0) THEN
            patch => patch%next
            CYCLE
         END IF

         file_out = trim(patch%file_out)

         IF (.NOT. patch%file_out_init) THEN
#ifdef MPI
            out_ex = .FALSE.
            IF (mynode == 0) INQUIRE (file=file_out, exist=out_ex)
            CALL MPI_BCAST(out_ex, 1, MPI_LOGICAL, 0, MPI_COMM_WORLD, ierr_mpi)
#else
            INQUIRE (file=file_out, exist=out_ex)
#endif

            IF (out_ex) THEN
               CALL ionc4_open(file_out, l_out_nc4par)
               CALL ionc4_gatt_char_read(file_out, 'run_id', run_id_out)

               IF (trim(run_id_out) /= trim(patch%run_id)) THEN
                  IF_MPI(MASTER) THEN
                  PRINT *, 'File ', trim(file_out), ' belongs to run ', trim(run_id_out)
                  PRINT *, 'Recreating it for run ', trim(patch%run_id)
                  ENDIF_MPI
                  CALL ionc4_close(file_out)
                  out_ex = .FALSE.
               END IF

               IF (trim(run_id_out) == trim(patch%run_id)) THEN
                  IF (file_out /= trim(patch%file_inp)) THEN
                     WRITE (ierrorlog, *) 'You want to write on an existing file in FOIL' 
                     WRITE (ierrorlog, *) 'which is not the restart file while doing a restart.'
                     WRITE (ierrorlog, *) 'The simulation is stopped for safety.'
                     CALL_MPI MPI_FINALIZE(ierr_mpi)
                     STOP
                  ENDIF
               END IF
            END IF

            IF (.NOT. out_ex) THEN
               ! Create output file
               nb_part_nc = patch%nb_part_max

               CALL ionc4_createfile_traj(file_out, nb_part_nc, 0, 0, l_out_nc4par=l_out_nc4par)
               CALL ionc4_gatt_char(file_out, 'run_id', trim(patch%run_id)) ! Add a global attribute run_id
               CALL ionc4_createvar_traj(file_out, "latitude", "degrees_north", "latitude", &
                                         fill_value=dg_valmanq_io, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "longitude", "degrees_east", "longitude", &
                                         fill_value=dg_valmanq_io, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "DEPTH", "m", "depth as immersion", &
                                         fill_value=-fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "SPOS", "", "sigma coordinate position", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "XPOS", "", "global i grid-index position", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "YPOS", "", "global j grid-index position", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "TOTAL_DEPTH", "m", "Total depth of the water column", &
                                         fill_value=-fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "XE", "m", "free surface height", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "NUM", "", "number of the particle", &
                                         fill_value=0, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "flag", "nbr", "flag", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "TEMP", "degrees_Celsius", "temperature", &
                                         fill_value=fillval, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "W", "m/s", "vertical swim speed", &
                                         fill_value=fillval, l_out_nc4par=l_out_nc4par)
               ! SIZE/NUMBER/DRATE: written in double precision, like XE/SPOS above.
               ! Each is fed back into itself (or into L, which feeds SIZE) every
               ! step, so a single-precision restart gap keeps compounding instead
               ! of staying bounded.
               CALL ionc4_createvar_traj(file_out, "SIZE", "Centimeters", "Size", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "STAGE", "", "Stage", &
                                         fill_value=-1, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "NUMBER", "Number", "Number of individuals", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "DENSITY", "sigma", "Density", &
                                         fill_value=fillval, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "DRATE", "", "Development rate of egg or larva", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "DAYBIRTH", "", "Date of birth", &
                                         fill_value=REAL(dg_valmanq_io, kind=out), l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "AGE", "", "Age in days", &
                                         fill_value=-1, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "AGECLASS", "", "Age in year of fish", &
                                         fill_value=-1, l_out_nc4par=l_out_nc4par)

               CALL ionc4_createvar_traj(file_out, "HMOVE", "model hour", &
                                         "Absolute model hour of the previous fish movement", &
                                         fill_value=-1, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "ITYPEVERT", "", "Type of vertical transport", &
                                         fill_value=-1, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "HADV", "", "Horizontal transport flag (0/1)", &
                                         fill_value=-1, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "FOOD", "mg/m3", "food", &
                                         fill_value=fillval, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "F", "", "f", &
                                         fill_value=fillval, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "EDEB", "Joules", "Energy", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "HDEB", "Joules", "Maturity", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "RDEB", "Joules", "Repro", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "L", "Centimeters", "DEB structural length", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "GAM", "Joules", "Energy gametes", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "WEIGHT", "g", "weight", &
                                         fill_value=fillval, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "NEGGS", "Number", "Number of eggs", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "NEGGS_TOT", "Number", "Cumulative number of spawned eggs", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               !CALL ionc4_createvar_traj(file_out, "NRJ","J/g","Energy Density",                              &
               !                                    fill_value=fillval,  l_out_nc4par=l_out_nc4par)

               CALL ionc4_createvar_traj(file_out, "YEARSPAWN", "", "Year authorised to spawn", &
                                         fill_value=0, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "DAYSPAWN", "", "Julian day start spawning", &
                                         fill_value=0, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "DAYJUV", "", "Julien day at metamorphosis", &
                                         fill_value=0, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "ZOOM", "", "Zoom value", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "SEASON", "", "Whether within spawning season", &
                                         fill_value=-1, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "NBATCH", "", "Cumulative number of spawned batches", &
                                         fill_value=-1, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "DENSPAWN", "sigma", "Density of egg at spawning", &
                                         fill_value=fillval, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "Death_DEB", "", "Number dead by starvation", &
                                         fill_value=fillval, l_out_nc4par=l_out_nc4par)
               ! Death_FISH/Death_NAT accumulate every step (particle%Death_NAT =
               ! particle%Death_NAT + ...): same reasoning as SIZE/NUMBER above.
               CALL ionc4_createvar_traj(file_out, "Death_FISH", "", "Number dead by fishing", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)
               CALL ionc4_createvar_traj(file_out, "Death_NAT", "", "Number dead by natural mortality", &
                                         fill_value=fillval_rsh, l_out_nc4par=l_out_nc4par)

            END IF  ! (.NOT. out_ex)

            patch%file_out_init = .TRUE.
         END IF  ! (.NOT. patch%file_out_init)

         ! Save the patch-level spawning schedule needed for an exact restart.
         CALL ionc4_gatt(file_out, 'yearref', patch%yearref)

         nb_part = patch%nb_part_alloc
         ALLOCATE (lat_out(nb_part), lon_out(nb_part))
         ALLOCATE (xpos_out(nb_part), ypos_out(nb_part))
         ALLOCATE (spos_out(nb_part), zpos_out(nb_part))
         ALLOCATE (num_out(nb_part), tot_depth_out(nb_part), xe_out(nb_part))
         ALLOCATE (flag_out(nb_part), dens_out(nb_part))
         ALLOCATE (temp_out(nb_part), Drate_out(nb_part))
         ALLOCATE (w_out(nb_part))
         ALLOCATE (size_out(nb_part), dateo_out(nb_part))
         ALLOCATE (stage_out(nb_part), nb_out(nb_part))
         ALLOCATE (age_out(nb_part), AgeClass_out(nb_part))

         lat_out(:) = dg_valmanq_io; lon_out(:) = dg_valmanq_io
         dateo_out(:) = REAL(dg_valmanq_io, kind=out)
         xpos_out(:) = fillval_rsh; ypos_out(:) = fillval_rsh; spos_out(:) = fillval_rsh; zpos_out(:) = -fillval_rsh
         tot_depth_out(:) = -fillval_rsh; flag_out(:) = fillval_rsh; num_out(:) = 0; xe_out(:) = fillval_rsh
         size_out(:) = fillval_rsh; stage_out(:) = -1; dens_out(:) = fillval; Drate_out(:) = fillval_rsh
         temp_out(:) = fillval; nb_out(:) = fillval_rsh; age_out(:) = -1; AgeClass_out(:) = -1
         w_out(:) = fillval

         ALLOCATE (hmove_out(nb_part))
         ALLOCATE (itypevert_out(nb_part), hadv_out(nb_part))
         ALLOCATE (dayjuv_out(nb_part), dayspawn_out(nb_part))
         ALLOCATE (yearspawn_out(nb_part), season_out(nb_part), nbatch_out(nb_part))
         ALLOCATE (neggs_tot_out(nb_part))
         ALLOCATE (zoom_out(nb_part))
         ALLOCATE (Denspawn_out(nb_part))
         ALLOCATE (food_out(nb_part))
         ALLOCATE (H_out(nb_part), E_out(nb_part), Gam_out(nb_part), R_out(nb_part), L_out(nb_part))
         ALLOCATE (Wdeb_out(nb_part))
         ALLOCATE (Neggs_out(nb_part))
         ALLOCATE (f_out(nb_part))
         ALLOCATE (deaddeb_out(nb_part))
         ALLOCATE (deadfishing_out(nb_part))
         ALLOCATE (deadnatural_out(nb_part))

         dayjuv_out(:) = 0; dayspawn_out(:) = 0; yearspawn_out(:) = 0
         season_out(:) = -1; nbatch_out(:) = -1; neggs_tot_out(:) = fillval_rsh
         Denspawn_out(:) = fillval; food_out(:) = fillval; Wdeb_out(:) = fillval
         H_out(:) = fillval_rsh; E_out(:) = fillval_rsh; R_out(:) = fillval_rsh; Gam_out(:) = fillval_rsh
         L_out(:) = fillval_rsh
         f_out(:) = fillval; zoom_out(:) = 0.0_rsh; Neggs_out(:) = fillval_rsh
         deaddeb_out(:) = fillval; deadfishing_out(:) = fillval_rsh; deadnatural_out(:) = fillval_rsh
         hmove_out(:) = -1
         itypevert_out(:) = -1; hadv_out(:) = -1

         p = 0
         DO m = 1, nb_part
            particle => patch%particles(m)
            IF (.NOT. particle%active) CYCLE
            p = p + 1
            lat_out(p) = tool_ind2lat(particle%xpos, particle%ypos)
            lon_out(p) = tool_ind2lon(particle%xpos, particle%ypos)
            xpos_out(p) = particle%xpos
            ypos_out(p) = particle%ypos
            dateo_out(p) = REAL(particle%date_orig, kind=out)
            spos_out(p) = particle%spos
            zpos_out(p) = particle%zpos ! for output as immersion
            tot_depth_out(p) = particle%d3
            xe_out(p) = particle%xe
            flag_out(p) = particle%flag
            temp_out(p) = REAL(particle%temp, kind=out)
            w_out(p) = REAL(particle%w, kind=out)
            size_out(p) = particle%size
            stage_out(p) = REAL(particle%stage, kind=out)
            dens_out(p) = REAL(particle%density, kind=out)
            nb_out(p) = particle%super
            num_out(p) = REAL(particle%num, kind=out)
            Drate_out(p) = particle%Drate
            age_out(p) = REAL(particle%age, kind=out)
            AgeClass_out(p) = REAL(particle%AgeClass, kind=out)
            hmove_out(p) = particle%hmove
            itypevert_out(p) = particle%itypevert
            hadv_out(p) = MERGE(1, 0, particle%hadv)
            food_out(p) = REAL(particle%X, kind=out)
            f_out(p) = REAL(particle%f, kind=out)
            E_out(p) = particle%E
            H_out(p) = particle%H
            R_out(p) = particle%R
            L_out(p) = particle%L
            Gam_out(p) = particle%Gam
            Wdeb_out(p) = REAL(particle%Wdeb, kind=out)
            Neggs_out(p) = particle%Neggs
            Neggs_tot_out(p) = particle%Neggs_tot
            yearspawn_out(p) = REAL(particle%yearspawn, kind=out)
            dayspawn_out(p) = REAL(particle%dayspawn, kind=out)
            season_out(p) = MERGE(1, 0, particle%season)
            nbatch_out(p) = particle%Nbatch
            dayjuv_out(p) = REAL(particle%dayjuv, kind=out)
            denspawn_out(p) = REAL(particle%denspawn, kind=out)
            zoom_out(p) = particle%zoom
            deaddeb_out(p) = REAL(particle%Death_DEB, kind=out)
            deadfishing_out(p) = particle%Death_FISH
            deadnatural_out(p) = particle%Death_NAT
         END DO

         CALL ionc4_write_time(file_out, 0, time)

         nb_part = count(patch%particles(:)%active)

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
         CALL MPI_gather_sort_var(nb_part, spos_out(1:nb_part), counts, displs, nb_part_total, iperm, spos_glob)
         CALL MPI_gather_sort_var(nb_part, xpos_out(1:nb_part), counts, displs, nb_part_total, iperm, xpos_glob)
         CALL MPI_gather_sort_var(nb_part, ypos_out(1:nb_part), counts, displs, nb_part_total, iperm, ypos_glob)
         CALL MPI_gather_sort_var(nb_part, tot_depth_out(1:nb_part), counts, displs, nb_part_total, iperm, tot_depth_glob)
         CALL MPI_gather_sort_var(nb_part, xe_out(1:nb_part), counts, displs, nb_part_total, iperm, xe_glob)
         CALL MPI_gather_sort_var(nb_part, num_out(1:nb_part), counts, displs, nb_part_total, iperm, num_glob)
         CALL MPI_gather_sort_var(nb_part, flag_out(1:nb_part), counts, displs, nb_part_total, iperm, flag_glob)
         CALL MPI_gather_sort_var(nb_part, temp_out(1:nb_part), counts, displs, nb_part_total, iperm, temp_glob)
         CALL MPI_gather_sort_var(nb_part, w_out(1:nb_part), counts, displs, nb_part_total, iperm, w_glob)
         CALL MPI_gather_sort_var(nb_part, stage_out(1:nb_part), counts, displs, nb_part_total, iperm, stage_glob)
         CALL MPI_gather_sort_var(nb_part, size_out(1:nb_part), counts, displs, nb_part_total, iperm, size_glob)
         CALL MPI_gather_sort_var(nb_part, nb_out(1:nb_part), counts, displs, nb_part_total, iperm, nb_glob)
         CALL MPI_gather_sort_var(nb_part, dens_out(1:nb_part), counts, displs, nb_part_total, iperm, dens_glob)
         CALL MPI_gather_sort_var(nb_part, Drate_out(1:nb_part), counts, displs, nb_part_total, iperm, Drate_glob)
         CALL MPI_gather_sort_var(nb_part, dateo_out(1:nb_part), counts, displs, nb_part_total, iperm, dateo_glob)
         CALL MPI_gather_sort_var(nb_part, age_out(1:nb_part), counts, displs, nb_part_total, iperm, age_glob)
         CALL MPI_gather_sort_var(nb_part, AgeClass_out(1:nb_part), counts, displs, nb_part_total, iperm, AgeClass_glob)
         CALL MPI_gather_sort_var(nb_part, hmove_out(1:nb_part), counts, displs, nb_part_total, iperm, hmove_glob)
         CALL MPI_gather_sort_var(nb_part, itypevert_out(1:nb_part), counts, displs, nb_part_total, iperm, itypevert_glob)
         CALL MPI_gather_sort_var(nb_part, hadv_out(1:nb_part), counts, displs, nb_part_total, iperm, hadv_glob)
         CALL MPI_gather_sort_var(nb_part, food_out(1:nb_part), counts, displs, nb_part_total, iperm, food_glob)
         CALL MPI_gather_sort_var(nb_part, f_out(1:nb_part), counts, displs, nb_part_total, iperm, f_glob)
         CALL MPI_gather_sort_var(nb_part, E_out(1:nb_part), counts, displs, nb_part_total, iperm, E_glob)
         CALL MPI_gather_sort_var(nb_part, H_out(1:nb_part), counts, displs, nb_part_total, iperm, H_glob)
         CALL MPI_gather_sort_var(nb_part, R_out(1:nb_part), counts, displs, nb_part_total, iperm, R_glob)
         CALL MPI_gather_sort_var(nb_part, L_out(1:nb_part), counts, displs, nb_part_total, iperm, L_glob)
         CALL MPI_gather_sort_var(nb_part, Gam_out(1:nb_part), counts, displs, nb_part_total, iperm, Gam_glob)
         CALL MPI_gather_sort_var(nb_part, Wdeb_out(1:nb_part), counts, displs, nb_part_total, iperm, Wdeb_glob)
         CALL MPI_gather_sort_var(nb_part, Neggs_out(1:nb_part), counts, displs, nb_part_total, iperm, Neggs_glob)
         CALL MPI_gather_sort_var(nb_part, Neggs_tot_out(1:nb_part), counts, displs, nb_part_total, iperm, Neggs_tot_glob)
         CALL MPI_gather_sort_var(nb_part, yearspawn_out(1:nb_part), counts, displs, nb_part_total, iperm, yearspawn_glob)
         CALL MPI_gather_sort_var(nb_part, dayspawn_out(1:nb_part), counts, displs, nb_part_total, iperm, dayspawn_glob)
         CALL MPI_gather_sort_var(nb_part, season_out(1:nb_part), counts, displs, nb_part_total, iperm, season_glob)
         CALL MPI_gather_sort_var(nb_part, nbatch_out(1:nb_part), counts, displs, nb_part_total, iperm, nbatch_glob)
         CALL MPI_gather_sort_var(nb_part, dayjuv_out(1:nb_part), counts, displs, nb_part_total, iperm, dayjuv_glob)
         CALL MPI_gather_sort_var(nb_part, Denspawn_out(1:nb_part), counts, displs, nb_part_total, iperm, Denspawn_glob)
         CALL MPI_gather_sort_var(nb_part, zoom_out(1:nb_part), counts, displs, nb_part_total, iperm, zoom_glob)
         CALL MPI_gather_sort_var(nb_part, deaddeb_out(1:nb_part), counts, displs, nb_part_total, iperm, deaddeb_glob)
         CALL MPI_gather_sort_var(nb_part, deadfishing_out(1:nb_part), counts, displs, nb_part_total, iperm, deadfishing_glob)
         CALL MPI_gather_sort_var(nb_part, deadnatural_out(1:nb_part), counts, displs, nb_part_total, iperm, deadnatural_glob)

         num1 = 1
         IF (MASTER) THEN
            num2 = nb_part_total
         ELSE
            num2 = 0
         END IF

         CALL ionc4_write_trajt(file_out, 'latitude', lat_glob(1:num2), num1, num2, 0, dg_valmanq_io)
         CALL ionc4_write_trajt(file_out, 'longitude', lon_glob(1:num2), num1, num2, 0, dg_valmanq_io)
         CALL ionc4_write_trajt(file_out, 'DEPTH', zpos_glob(1:num2), num1, num2, 0, -fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'SPOS', spos_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'XPOS', xpos_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'YPOS', ypos_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'TOTAL_DEPTH', tot_depth_glob(1:num2), num1, num2, 0, -fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'XE', xe_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'NUM', num_glob(1:num2), num1, num2, 0, 0)
         CALL ionc4_write_trajt(file_out, 'flag', flag_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'TEMP', temp_glob(1:num2), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'W', w_glob(1:num2), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'STAGE', stage_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'SIZE', size_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'NUMBER', nb_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'DENSITY', dens_glob(1:num2), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'DRATE', Drate_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'DAYBIRTH', dateo_glob(1:num2), num1, num2, 0, &
                                REAL(dg_valmanq_io, kind=out))
         CALL ionc4_write_trajt(file_out, 'AGE', age_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'AGECLASS', AgeClass_glob(1:num2), num1, num2, 0, -1)

         CALL ionc4_write_trajt(file_out, 'HMOVE', hmove_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'ITYPEVERT', itypevert_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'HADV', hadv_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'FOOD', food_glob(1:num2), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'F', f_glob(1:num2), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'EDEB', E_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'HDEB', H_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'RDEB', R_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'L', L_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'GAM', Gam_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'WEIGHT', Wdeb_glob(1:num2), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'NEGGS', Neggs_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'NEGGS_TOT', Neggs_tot_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'YEARSPAWN', yearspawn_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'DAYSPAWN', dayspawn_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'SEASON', season_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'NBATCH', nbatch_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'DAYJUV', dayjuv_glob(1:num2), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'DENSPAWN', Denspawn_glob(1:num2), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'ZOOM', zoom_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'Death_DEB', deaddeb_glob(1:num2), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'Death_FISH', deadfishing_glob(1:num2), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'Death_NAT', deadnatural_glob(1:num2), num1, num2, 0, fillval_rsh)

         DEALLOCATE (iperm)
         DEALLOCATE (lat_glob, lon_glob, zpos_glob, spos_glob, tot_depth_glob, num_glob, flag_glob, xe_glob)
         DEALLOCATE (xpos_glob, ypos_glob)
         DEALLOCATE (temp_glob, stage_glob, size_glob, nb_glob, dens_glob, Drate_glob, w_glob)
         DEALLOCATE (dateo_glob, age_glob, AgeClass_glob, hmove_glob)
         DEALLOCATE (itypevert_glob, hadv_glob)
         DEALLOCATE (food_glob, f_glob, E_glob, H_glob, R_glob, L_glob, Gam_glob, Wdeb_glob, Neggs_glob, Neggs_tot_glob)
         DEALLOCATE (yearspawn_glob, dayspawn_glob, season_glob, nbatch_glob)
         DEALLOCATE (dayjuv_glob, Denspawn_glob, zoom_glob)
         DEALLOCATE (deaddeb_glob, deadfishing_glob, deadnatural_glob)
#else
         num1 = 1
         num2 = nb_part

         CALL ionc4_write_trajt(file_out, 'latitude', lat_out(1:nb_part), num1, num2, 0, dg_valmanq_io)
         CALL ionc4_write_trajt(file_out, 'longitude', lon_out(1:nb_part), num1, num2, 0, dg_valmanq_io)
         CALL ionc4_write_trajt(file_out, 'DEPTH', zpos_out(1:nb_part), num1, num2, 0, -fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'SPOS', spos_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'XPOS', xpos_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'YPOS', ypos_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'TOTAL_DEPTH', tot_depth_out(1:nb_part), num1, num2, 0, -fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'XE', xe_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'NUM', num_out(1:nb_part), num1, num2, 0, 0)
         CALL ionc4_write_trajt(file_out, 'flag', flag_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'TEMP', temp_out(1:nb_part), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'W', w_out(1:nb_part), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'STAGE', stage_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'SIZE', size_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'NUMBER', nb_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'DENSITY', dens_out(1:nb_part), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'DRATE', Drate_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'DAYBIRTH', dateo_out(1:nb_part), num1, num2, 0, &
                                REAL(dg_valmanq_io, kind=out))
         CALL ionc4_write_trajt(file_out, 'AGE', age_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'AGECLASS', AgeClass_out(1:nb_part), num1, num2, 0, -1)

         CALL ionc4_write_trajt(file_out, 'HMOVE', hmove_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'ITYPEVERT', itypevert_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'HADV', hadv_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'FOOD', food_out(1:nb_part), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'F', f_out(1:nb_part), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'EDEB', E_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'HDEB', H_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'RDEB', R_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'L', L_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'GAM', Gam_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'WEIGHT', Wdeb_out(1:nb_part), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'NEGGS', Neggs_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'NEGGS_TOT', Neggs_tot_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'YEARSPAWN', yearspawn_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'DAYSPAWN', dayspawn_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'SEASON', season_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'NBATCH', nbatch_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'DAYJUV', dayjuv_out(1:nb_part), num1, num2, 0, -1)
         CALL ionc4_write_trajt(file_out, 'DENSPAWN', denspawn_out(1:nb_part), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'ZOOM', zoom_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'Death_DEB', deaddeb_out(1:nb_part), num1, num2, 0, fillval)
         CALL ionc4_write_trajt(file_out, 'Death_FISH', deadfishing_out(1:nb_part), num1, num2, 0, fillval_rsh)
         CALL ionc4_write_trajt(file_out, 'Death_NAT', deadnatural_out(1:nb_part), num1, num2, 0, fillval_rsh)
#endif

         ! To write the data on the disk and not loose data in case of run crash
         CALL ionc4_sync(file_out)
         DEALLOCATE (lat_out, lon_out, xpos_out, ypos_out, spos_out, zpos_out)
         DEALLOCATE (num_out, tot_depth_out, flag_out, dens_out, temp_out, Drate_out, w_out, xe_out)
         DEALLOCATE (size_out, dateo_out, stage_out, nb_out, age_out, AgeClass_out)
         DEALLOCATE (hmove_out)
         DEALLOCATE (itypevert_out, hadv_out)
         DEALLOCATE (dayjuv_out, dayspawn_out, yearspawn_out, season_out, nbatch_out)
         DEALLOCATE (Denspawn_out, food_out, Wdeb_out, zoom_out)
         DEALLOCATE (Gam_out, H_out, E_out, R_out, L_out, Neggs_out, Neggs_tot_out)!, NRJ_out)
         DEALLOCATE (f_out)
         DEALLOCATE (deaddeb_out, deadfishing_out, deadnatural_out)

         patch%t_save = time + dtsave_traj

         MPI_master_only write(stdout,*) '      IBM_SAVE -- wrote netcdf file for patch ',n

         patch => patch%next

      END DO

   END SUBROUTINE ibm_save

   !!======================================================================
   !&E-----------------------------------------------------------------------
   !&E                 ***  ROUTINE generate_run_id  ***
   !&E
   !&E ** Purpose :
   !&E     Generates a unique run identifier (RUN_ID) for each model execution.
   !&E     The identifier is based on the system date, time, and clock counter
   !&E     to ensure uniqueness across multiple simulation launches.
   !&E
   !&E ** Called by      : ibm_init
   !&E ** External calls : date_and_time, system_clock
   !&E
   !&E ** Output:
   !&E     run_id : character string like 'RUN_20251023_070234_000123456789'
   !&E
   !&E ** History :
   !&E     2025-10-21  (C. Menu)  First version
   !&E-----------------------------------------------------------------------
   FUNCTION generate_run_id() RESULT(run_id)
      implicit none
      !-----------------------------------------------------------------------
      !> Purpose:
      !>   Generate a unique run identifier based on current date, time,
      !>   and system clock count, ensuring uniqueness across runs.
      !>
      !> Output:
      !>   run_id : character string like 'RUN_20251023_070234_000123456789'
      !-----------------------------------------------------------------------
      character(len=64) :: run_id             ! generated run identifier
      character(len=8)  :: date_str           ! date string: YYYYMMDD
      character(len=10) :: time_str           ! time string: HHMMSS.SS
      character(len=12) :: count_str          ! formatted system clock count
      integer           :: count              ! system clock count (for uniqueness)
      integer           :: count_rate, count_max
      !-----------------------------------------------------------------------
      !> Get current system date and time
      call date_and_time(date=date_str, time=time_str)

      !-----------------------------------------------------------------------
      !> Get system clock counter for additional uniqueness
      call system_clock(count=count, count_rate=count_rate, count_max=count_max)

      !-----------------------------------------------------------------------
      !> Convert the clock count to string safely
      write (count_str, '(I12.12)') count

      !-----------------------------------------------------------------------
      !> Build the RUN_ID string safely
      run_id = 'RUN_'//trim(date_str)//'_'//time_str(1:6)//'_'//trim(count_str)

   END FUNCTION generate_run_id
   !!======================================================================

   !&E-----------------------------------------------------------------------
   !&E                 ***  ROUTINE write_run_info  ***
   !&E
   !&E ** Purpose :
   !&E     Creates or updates a 'FOIL.info' file in the working directory.
   !&E     Stores the RUN_ID and optionally the last model step written.
   !&E
   !&E ** Called by      : ibm_init
   !&E ** External calls : none
   !&E
   !&E ** History :
   !&E     2025-10-21  (C. Menu)  First version
   !&E-----------------------------------------------------------------------
   SUBROUTINE write_run_info(run_id, last_step)
      implicit none
      character(len=*), intent(in) :: run_id
      integer, intent(in), optional :: last_step
      integer :: unit

      open (newunit=unit, file='FOIL.info', status='replace', action='write')

      write (unit, '(A,1X,A)') 'RUN_ID=', trim(run_id)
      if (present(last_step)) write (unit, '(A,I10)') 'LAST_STEP=', last_step

      close (unit)
   END SUBROUTINE write_run_info
   !&E-----------------------------------------------------------------------

   !&E-----------------------------------------------------------------------
   !&E                 ***  ROUTINE read_run_info  ***
   !&E
   !&E ** Purpose :
   !&E     Reads an existing 'FOIL.info' file if available, to retrieve
   !&E     the RUN_ID and (optionally) the last written model step.
   !&E
   !&E ** Called by      : ibm_init, ibm_3d
   !&E ** External calls : generate_run_id
   !&E
   !&E ** Output:
   !&E     run_id : character string like 'RUN_20251023_070234_000123456789'
   !&E
   !&E ** History :
   !&E     2025-10-21  (C. Menu)  First version
   !&E-----------------------------------------------------------------------
   SUBROUTINE read_run_info(run_id, last_step)
      implicit none
      !-----------------------------------------------------------------------
      !> Declarations
      character(len=*), intent(out) :: run_id
      integer, intent(out), optional :: last_step
      integer :: unit, ios, separator
      character(len=128) :: line
      !-----------------------------------------------------------------------
      !> Try to open existing FOIL.info file
      open (newunit=unit, file='FOIL.info', status='old', action='read', iostat=ios)
      if (ios /= 0) then
         print *, 'No existing FOIL.info found.'
      end if

      !-----------------------------------------------------------------------
      !> Read RUN_ID
      read (unit, '(A)', iostat=ios) line
      if (ios == 0) then
         separator = index(line, '=')
         if (separator > 0) then
            run_id = adjustl(line(separator + 1:))
         else
            ios = 1
         end if
      end if

      !-----------------------------------------------------------------------
      !> Read LAST_STEP if available
      if (present(last_step)) then
         read (unit, '(A)', iostat=ios) line
         if (ios == 0) then
            read (line, '(10X,I10)', iostat=ios) last_step
            if (ios /= 0) last_step = 0
         else
            last_step = 0
         end if
      end if

      close (unit)
   END SUBROUTINE read_run_info
!&E-----------------------------------------------------------------------

#endif /* FOIL */

END MODULE
