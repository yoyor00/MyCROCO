! Copyright (C) 2024-2026 IFREMER
! License: CeCILL-C
! See LICENSES/LICENSE_LAGRANGIAN_FOIL.txt

#include "cppdefs.h"

!!! give access to dimensions, variables, parameters from hydro model to ibm

#ifdef FOIL

      MODULE foil_hydro_interface

         ! pass from fix (F) to free format (F90)
         USE croco_namelist, ONLY: foilname, theta_s, theta_b, hc, dt, rho0

#include "param.h"
#include "ncscrum.h"
#include "scalars.h"
#include "forces.h"
#include "grid.h"
#include "ocean3d.h"
#include "ocean2d.h"
#include "mixing.h"
#include "coupling.h"

      END MODULE foil_hydro_interface
#else
      MODULE foil_hydro_interface
      END MODULE foil_hydro_interface

#endif /* FOIL */
