! Copyright (C) 2024-2026 IFREMER
! License: CeCILL-C
! See LICENSES/LICENSE_LAGRANGIAN_FOIL.txt

#include "cppdefs.h"

!!! give access to dimensions, variables, parameters from hydro model to lagrangian

#if defined LAGRANGIAN

      MODULE lagr_hydro_interface

         ! pass from fix (F) to free format (F90)
         USE croco_namelist, ONLY: theta_s, theta_b, hc, dt, lagrangianname

#include "param.h"
#include "ncscrum.h"
#include "scalars.h"
#include "forces.h"
#include "grid.h"
#include "ocean3d.h"
#include "ocean2d.h"
#include "mixing.h"
#include "coupling.h"

      END MODULE lagr_hydro_interface
#else
      MODULE lagr_hydro_interface
      END MODULE lagr_hydro_interface

#endif /* LAGRANGIAN */
