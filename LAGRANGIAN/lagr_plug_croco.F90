! Copyright (C) 2024-2026 IFREMER
! License: CeCILL-C
! See LICENSES/LICENSE_LAGRANGIAN_FOIL.txt

#include "cppdefs.h"

#if defined LAGRANGIAN

MODULE lagr_plug_croco
   ! interface between croco and lagrangian module

   USE lagr_hydro_interface
   USE lagr_trajinitsave, ONLY: LAGRANGIAN_init
   USE lagr_traject3d, ONLY: LAGRANGIAN_update
   USE lagr_comtraj, ONLY: lagrangian_restart
#ifdef MPI
   USE lagr_trajmpi, ONLY: MPI_SETUP_LAG
#endif

   IMPLICIT NONE

   PRIVATE

   PUBLIC lagrangian_update_main
   PUBLIC lagrangian_init_main
#ifdef MPI
   PUBLIC lagrangian_mpi_setup_main
#endif

contains
!
!-----------------------------------------------------------------------
   SUBROUTINE lagrangian_update_main(tile)

      INTEGER :: tile
# include "compute_tile_bounds.h"
      ! Skip CROCO's exact-restart "redo" of iic=ntstart's transition
      ! (FIRST_RST_TIME_STEP, set_global_definitions.h): the Eulerian fields
      ! already hold this transition's result, loaded from the restart file,
      ! so step.F recomputing it is harmless for them but LAGRANGIAN_update
      ! would advect every particle through this same transition a second time.
      IF (FIRST_RST_TIME_STEP .AND. lagrangian_restart) RETURN
      ! Zt_avg1: by this point pre_step3d has set zeta(:,:,knew)=Zt_avg1
      ! nstp for u/v: `time` (used below and by traj_save3d for
      ! the output timestamp) is still t here - iic only increments after
      ! this call (step.F) - same instant as nstp, not t+dt (nnew).
      CALL LAGRANGIAN_update(Zt_avg1, u(:, :, :, nstp), v(:, :, :, nstp), Istr, Iend, Jstr, Jend)

   END SUBROUTINE

!-----------------------------------------------------------------------
   SUBROUTINE lagrangian_init_main(tile)

      INTEGER :: tile
# include "compute_tile_bounds.h"
      ! zeta(:,:,knew), NOT Zt_avg1: LAGRANGIAN_init runs once at init time,
      ! before Zt_avg1 is refreshed from the real initial conditions - see
      ! lagrangian_update_main's counterpart in FOIL/foil_plug_croco.F90.
      CALL LAGRANGIAN_init(zeta(:, :, knew), Istr, Iend, Jstr, Jend)
   END SUBROUTINE

#ifdef MPI
!-----------------------------------------------------------------------
   SUBROUTINE lagrangian_mpi_setup_main(tile)

      INTEGER :: tile
# include "compute_tile_bounds.h"
      !init mpi params
      !----------------
      CALL MPI_SETUP_LAG(i_X, j_E)

   END SUBROUTINE
#endif

END MODULE lagr_plug_croco

#else

MODULE lagr_plug_croco
END MODULE lagr_plug_croco

#endif /* LAGRANGIAN */
