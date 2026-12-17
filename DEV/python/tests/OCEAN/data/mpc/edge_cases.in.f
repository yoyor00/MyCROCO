C ordinary comment
c ordinary comment
! ordinary comment

123456
      program edge
      INTEGER I
      integer*8 J
      INTEGER(4) K
      integer :: M
      integer N, O
      integer
      x=1.
      y=.1
      z=1.2e+14
      a=1.0_r8
      b=2.4_e8+3
      c=1.0_4
      d=9.81 ! trailing comment
      e=1.eq.i
      f=.5e-8
      g=1.2d+3
   10 format(F8.4, e12.5)
      s='a!b. 1.'
      t="a!b"
      u='it''s 2.'
!$AGRIF_DO_NOT_TREAT
!$acc parallel loop collapse(2)
C$ACC kernels
!$OMP PARALLEL DO
C$OMP BARRIER
C$OMP PARALLEL SHARED(a,b) PRIVATE(tile)
      do tile=0,NSUB_X*NSUB_E-1
        x=1.
      enddo
C$OMP PARALLEL PRIVATE(tile) SHARED(a)
      do tile=0,NSUB_X*NSUB_E-1
        x=2.
      enddo
C$OMP PARALLEL LOCAL(tile)
      do tile=0,NSUB_X*NSUB_E-1
      enddo
C$OMP PARALLEL PRIVATE(tile) SHARED(v000,v001,v002,v003,v004,v005,v006,v007)
C$OMP PARALLEL LOCAL(tile
C$OMP PARALLEL SHARED(a
      do tile=my_first,my_last
      enddo
      do tile = my_tile_range
      enddo
      call long_routine_name(argument_one, argument_two, argument_three, 1.5, 2.)
      x = aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa
      x=1                                                                                                                    TAIL
      print *, 'unclosed
      end
