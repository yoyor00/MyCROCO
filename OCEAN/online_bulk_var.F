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
!
!  This is the "online_bulk_var.F" script
!------------------------------------------------------------------------------
!  This file contains the subfunctions enabling the specificatin of the files
!  names and variables names for the ONLINE tool:
!------------------------------------------------------------------------------
#include "cppdefs.h"
#if defined BULK_FLUX
# if defined ONLINE /* JG ONLINE */

!*******************************************************************************
      subroutine get_bulknetcdf_names(bvar)
!------------------------------------------------------------------------------
!  This subfunction specify the path and netcdf file name of the forcing field
!  used to ensure the online bulk forcing in the ONLINE tool. This
!  name depends on the considered variable as well as the year (Y) and the month
!  (M) of the ongoing computation
!------------------------------------------------------------------------------
!  The names are adapted using:
!  - the path name: pathbulk
!  - the variable name: blk_vname(1,bvar)
!  - the year Y: bulkyear
!  - the month M: bulkmonth1/2
!
!  INPUT
!  bvar (index of the considered variable)
!  OUTPUT
!  bulkfilename(bvar) (path and file name of the considered variable)
      USE tools_string, ONLY : to_uppercase
      use croco_namelist, only: pathbulk
      use tools_calendar, only: tool_sectodat
      implicit none
#  include "param.h"
#  include "scalars.h"
#  include "online.h"
      integer, intent(in) :: bvar
      character bulkyear*4, bulkmonth1*1, bulkmonth2*2
      integer lenstr
      character(len=19) :: cdate
      logical :: file_exists
      ! If first iteration, Y and M from the current model time
      ! (start or restart date of the run)
      if(itbulkO(bvar).eq.0) then
        cdate=tool_sectodat(time)
        read(cdate(1:4),fmt='(I4)') bulkyearnum(bvar)
        read(cdate(6:7),fmt='(I2)') bulkmonthnum(bvar)
      endif

      ! Variable to add the year in the name
      write(unit=bulkyear,fmt='(I4)') bulkyearnum(bvar)

      if(bulkmonthnum(bvar).lt.10) then
        ! Variable to add the month in the name (month<10)
        write(unit=bulkmonth1,fmt='(I1)') bulkmonthnum(bvar)
        ! Filename
        bulkfilename(bvar)=pathbulk(1:lenstr(pathbulk))//
     &  blk_vname(1,bvar)(1:lenstr(blk_vname(1,bvar)))//
     &  '_Y'//bulkyear//'M0'//bulkmonth1//'.nc'
      else
        ! Variable to add the month in the name (month>10)
        write(unit=bulkmonth2,fmt='(I2)') bulkmonthnum(bvar)
        ! Filename
        bulkfilename(bvar)=pathbulk(1:lenstr(pathbulk))//
     &  blk_vname(1,bvar)(1:lenstr(blk_vname(1,bvar)))//
     &  '_Y'//bulkyear//'M'//bulkmonth2//'.nc'
      endif

      ! Check existence of file
      inquire(file=bulkfilename(bvar), exist=file_exists)
      ! Try uppercase of variable name if file does not exists
      if (.not. file_exists) then
        if(bulkmonthnum(bvar).lt.10) then
          bulkfilename(bvar)=pathbulk(1:lenstr(pathbulk))//
     &    to_uppercase(blk_vname(1,bvar)(1:lenstr(blk_vname(1,bvar))))//
#  if defined BULK_MONTH_1DIGIT
     &    '_Y'//bulkyear//'M'//bulkmonth1//'.nc'
#  else
     &    '_Y'//bulkyear//'M0'//bulkmonth1//'.nc'
#  endif
        else
          bulkfilename(bvar)=pathbulk(1:lenstr(pathbulk))//
     &    to_uppercase(blk_vname(1,bvar)(1:lenstr(blk_vname(1,bvar))))//
     &    '_Y'//bulkyear//'M'//bulkmonth2//'.nc'
        endif
        inquire(file=bulkfilename(bvar), exist=file_exists)
      endif
      ! NB : error raise at the opening of file in online_get_bulk.F

      return
      end


!*******************************************************************************
      subroutine get_bulkvar_names
!------------------------------------------------------------------------------
!  This subfunction specify the variables names and caracteristics associated
!  with the various forcing fields used to generate online bulk forcing in the
!  ONLINE tool:
!------------------------------------------------------------------------------
!  For each variable:
!  - blk_vname(1,X)=netcdf variable name
!  - blk_vname(2,X)=details regarding the variable
!  - blk_vname(3,X)=units of the variable
!
! OUTPUT
!  Variables names and characteristics in "blk_vname"
      implicit none
#  include "param.h"
#  include "online.h"

#  ifdef ABL1D
      ! Air temperature
      blk_vname(1,1)='T                                        '
      blk_vname(2,1)='Temperature                              '
      blk_vname(3,1)='K                                        '

      ! Specific humidity
      blk_vname(1,2)='Q                                        '
      blk_vname(2,2)='Specific_humidity                        '
      blk_vname(3,2)='kg/kg                                    '
#  else
      ! 2m air temperature
      blk_vname(1,1)='T2M                                      '
      blk_vname(2,1)='2m_temperature                           '
      blk_vname(3,1)='Celsius                                  '

      ! 2m relative_humidity
      blk_vname(1,2)='RH2M                                     '
      blk_vname(2,2)='2m_relative_humidity                     '
      blk_vname(3,2)='Fraction                                 '
#  endif

      ! Precipitation_rate
      blk_vname(1,3)='TP                                       '
      blk_vname(2,3)='Precipitation_rate                       '
      blk_vname(3,3)='cm/day                                   '

      ! Net_Short-Wave_Rad_Flux_surface
      blk_vname(1,4)='SSR                                      '
      blk_vname(2,4)='Net_Short-Wave_Rad_Flux                  '
      blk_vname(3,4)='W/m^2                                    '

#  ifndef BULK_LW
      ! Net_Downward_Long-Wave_Rad_Flux
      blk_vname(1,5)='STR                                      '
      blk_vname(2,5)='Net_Downward_Long-Wave_Rad_Flux          '
      blk_vname(3,5)='W/m^2                                    '
#  else
      ! Incoming_Downward_Long-Wave_Rad_Flux
      blk_vname(1,5)='STRD                                     '
      blk_vname(2,5)='Incoming_Downward_Long-Wave_Rad_Flux     '
      blk_vname(3,5)='W/m^2                                    '
#  endif

#  ifdef ABL1D
      ! U-component_of_wind
      blk_vname(1,6)='U                                        '
      blk_vname(2,6)='U-component_of_wind                      '
      blk_vname(3,6)='m/s                                      '

      ! V-component_of_wind
      blk_vname(1,7)='V                                        '
      blk_vname(2,7)='V-component_of_wind                      '
      blk_vname(3,7)='m/s                                      '
#  else
      ! 10m U-component_of_wind
      blk_vname(1,6)='U10M                                     '
      blk_vname(2,6)='10m_U-component_of_wind                  '
      blk_vname(3,6)='m/s                                      '

      ! 10m V-component_of_wind
      blk_vname(1,7)='V10M                                     '
      blk_vname(2,7)='10m_V-component_of_wind                  '
      blk_vname(3,7)='m/s                                      '
#  endif

#  ifdef READ_PATM
      ! Atm pressure
      blk_vname(1,8)='MSL                                     '
      blk_vname(2,8)='Sea_level_pressure_pressure             '
      blk_vname(3,8)='Pa                                      '
#  endif

#  ifdef ABL1D
      ! U-geostrophic wind
      blk_vname(1,9)='UHPG                                     '
      blk_vname(2,9)='U-geostrophic_wind                       '
      blk_vname(3,9)='m/s                                      '

      ! V-component_of_wind
      blk_vname(1,10)='VHPG                                     '
      blk_vname(2,10)='V-geostrophic_wind                       '
      blk_vname(3,10)='m/s                                      '
#  endif

      return
      end

# endif /* JG ONLINE */
#endif /* BULK_FLUX */

