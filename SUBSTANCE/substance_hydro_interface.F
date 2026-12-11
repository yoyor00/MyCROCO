! Copyright (C) 2022-2026 IFREMER
! License: CeCILL-C
! See LICENSES/LICENSE_SUBSTANCE_MUSTANG.txt

#include "cppdefs.h"

!!! give access to dimensions, variables, parameters from hydro model to substance

#if defined SUBSTANCE

      module substance_hydro_interface

   ! pass from fix (F) to free format (F90)

#include "param.h"
#include "ncscrum.h"
#include "scalars.h"
#include "forces.h"
#include "grid.h"
#include "sources.h"
#include "ocean2d.h"
#include "ocean3d.h"  
      ! ocean3d needed for Hz

      end module substance_hydro_interface
#else
      module substance_hydro_interface
      end module substance_hydro_interface
      
#endif /* SUBSTANCE */
