      program edge
      INTEGER*4 I
      integer*8 J
      INTEGER(4) K
      integer*4 :: M
      integer*4 N, O
      integer*4
      x=1.D0
      y=.1D0
      z=1.2D+14
      a=1.0D0
      b=2.4D+3
      c=1.0_4
      d=9.81D0
      e=1.eq.i
      f=.5D-8
      g=1.2D+3
   10 format(F8.4, e12.5)
      s='a!b. 1.'
      t="a
      u='it''s 2.'
!$AGRIF_DO_NOT_TREAT
!$acc parallel loop collapse(2)
C$ACC kernels
C$OMP BARRIER
C$OMP PARALLEL SHARED(numthreads, a,b) PRIVATE(trd,subs, tile)
       do trd=0,numthreads-1
        subs=NSUB_X*NSUB_E/numthreads
         do tile=subs*trd,subs*(trd+1)-1,+1
        x=1.D0
         enddo
       enddo
C$OMP PARALLEL PRIVATE(trd,subs, tile) SHARED(numthreads, a)
       do trd=0,numthreads-1
        subs=NSUB_X*NSUB_E/numthreads
         do tile=subs*(trd+1)-1,subs*trd,-1
        x=2.D0
         enddo
       enddo
C$OMP PARALLEL LOCAL(trd,subs, tile), SHARED(numthreads)
       do trd=0,numthreads-1
        subs=NSUB_X*NSUB_E/numthreads
         do tile=subs*trd,subs*(trd+1)-1,+1
         enddo
       enddo
C$OMP PARALLEL PRIVATE(trd,subs, tile) SHARED(numthreads, 
C$&               v000,v001,v002,v003,v004,v005,v006,v007)
### ERROR: No closing bracket in local/private list.
C$OMP PARALLEL LOCAL(tile
### ERROR: No closing bracket in shared list.
C$OMP PARALLEL SHARED(a
      do tile=my_last,my_first,-1
      enddo
      do tile = my_first,my_last,+1
      enddo
      call long_routine_name(argument_one, argument_two, 
     &                                      argument_three, 1.5D0, 2.D0)
      x = aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa
     &                 aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa
      x=1

      ERROR: unmatched quote on line  53 in .i file.

      print *, 'unclosed
      end
