! math_bit_identical.F90
!
! Origin: https://gitlab.inria.fr/mule/math_bit_identical
! Vendored into CROCO as a single self-contained file (the upstream
! 'src/helper/' module and the separate compatibility module are merged in).
!
! Pure-Fortran math module; no C compiler is needed.
!
! Two modes, selected at build time by CROCO_BIT_IDENTICAL_RUN:
!
!   not defined   (normal build) export only 'pow', as a thin wrapper over
!                 the '**' operator.  The model writes every non-integer
!                 '**' as pow(base, exponent) because '**' is an operator and
!                 cannot be resolved to a module; forwarding it here keeps a
!                 normal build compiling and the compiler intrinsics for
!                 sin/cos/... in effect.  A real-exponent ** then takes the
!                 general real-power path instead of the compiler's strength
!                 reduction, which may move the last bits.
!
!   defined       (jobcomp --bit-identical-run) export the deterministic
!                 implementations of sin, cos, tan, asin, acos, atan, atan2,
!                 sinh, cosh, tanh, exp, log, log10, sqrt and pow, which
!                 shadow the intrinsics.  Program units pick them up with
!
!                     use math_bit_identical
!
!                 which is injected after every subroutine/function/program
!                 by inject_math_bit_identical.py.  The same code is compiled
!                 for the host and, with OpenACC, for the device, so host and
!                 GPU evaluate identical instructions.
!
! The algorithm-independent helpers (IEEE-754 bit masks, NaN/Inf construction
! and classification, the error-free transformations two_prod()/two_sum() and
! the integer-valued predicates used by pow()) are private to this module and
! sit at the top of its 'contains' section, ahead of the approximations.
!
! Two kinds are supported:
!
!   real(real64)   sin_r8, cos_r8, ...  the approximations below
!   real(real32)   sin_r4, cos_r4, ...  promote to real64, call the real64
!                                       approximation, round back to real32
!
! Each public name is a generic interface that hides the intrinsic and
! accepts both kinds:
!
!     interface sin
!       module procedure sin_r8
!       module procedure sin_r4
!     end interface
!
! All wrappers are 'elemental', exactly like the intrinsics, so array
! actual arguments work (the model passes array sections to sin/cos).
!
! Build-time opt-out (both kinds are enabled by default):
!
!     -DMATH_BIT_IDENTICAL_NO_REAL32   omit the real(4) specifics
!     -DMATH_BIT_IDENTICAL_NO_REAL64   omit the real(8) specifics
!
! Only the macro used to build the module (and therefore the .mod file on
! the include path) matters; macros in the consumer program unit have no
! effect on the generic it sees.  If a kind is omitted, a call of that kind is a *compile
! error*: the generic name still hides the intrinsic, but has no specific of
! that kind.  If both kinds are omitted the module exports nothing, the
! 'use' statement is a no-op and the intrinsics stay in effect (note that
! 'pow' has no intrinsic, so 'pow' then simply does not exist).

module math_bit_identical
  use iso_fortran_env, only: real32, real64, int64
  implicit none
  private

#ifndef CROCO_BIT_IDENTICAL_RUN
  ! ------------------------------------------------------------------
  ! Normal build: export 'pow' only.
  !
  ! The model's sources call pow(base, exponent) for every non-integer
  ! '**', because '**' is an operator and cannot be resolved to a module.
  ! Here pow simply forwards to it, so a normal build is unchanged and
  ! still compiles; all transcendental intrinsics stay in effect.
  ! ------------------------------------------------------------------
  public :: pow

  interface pow
    module procedure pow_r8
    module procedure pow_r4
  end interface pow

contains

  elemental function pow_r8(x, y) result(z)
    !$acc routine seq
    real(real64), intent(in) :: x, y
    real(real64) :: z
    z = x**y
  end function pow_r8

  elemental function pow_r4(x, y) result(z)
    !$acc routine seq
    real(real32), intent(in) :: x, y
    real(real32) :: z
    z = x**y
  end function pow_r4

#else
  ! ------------------------------------------------------------------
  ! --bit-identical-run: export the deterministic approximations.
  ! ------------------------------------------------------------------

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32) || !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  public :: sin, cos, tan, asin, acos, atan, atan2
  public :: sinh, cosh, tanh, exp, log, log10, sqrt, pow
#endif

  real(real64), parameter :: PI     = 3.14159265358979323846264338327950288_real64
  real(real64), parameter :: PIO2   = 1.57079632679489661923132169163975144_real64
  real(real64), parameter :: PIO4   = 0.78539816339744830961566084581987572_real64
  real(real64), parameter :: TWOPI  = 6.28318530717958647692528676655900577_real64
  real(real64), parameter :: LN2_HI = 0.6931471805599453_real64
  real(real64), parameter :: LN2_LO = 2.3190468138462996e-17_real64
  real(real64), parameter :: INV_LN2= 1.44269504088896340735992468100189214_real64
  real(real64), parameter :: INV_LN10=0.43429448190325182765112891891660508_real64
  real(real64), parameter :: SQRT_HALF = 0.70710678118654752440084436210484904_real64
  real(real64), parameter :: MIN_NORMAL = 2.2250738585072014e-308_real64
  real(real64), parameter :: MAX_EXP_ARG = 709.782712893384_real64
  real(real64), parameter :: MIN_EXP_ARG = -745.1332191019411_real64
  real(real64), parameter :: TWO_M20 = 9.5367431640625e-7_real64

  ! IEEE-754 double-precision bit layout.
  integer(int64), parameter :: B_SIGN = int(z'8000000000000000', int64)
  integer(int64), parameter :: B_ABS  = int(z'7FFFFFFFFFFFFFFF', int64)
  integer(int64), parameter :: B_EXP  = int(z'7FF0000000000000', int64)
  integer(int64), parameter :: B_MANT = int(z'000FFFFFFFFFFFFF', int64)
  integer(int64), parameter :: TWO52  = int(z'0010000000000000', int64)

  ! floor((2/pi) * 2^3072), base 2^16, little-endian.
  integer, parameter :: PIO2_N = 192
  integer, parameter :: PIO2_K = 3072
  integer, parameter :: PIO2_DIGITS(0:PIO2_N-1) = [ &
    49126, 12896, 35304, 25890, 32439, 55423, 64428, 39239, &
    24919, 7782, 40810, 65329, 52761, 61919, 6922, 7936, &
    23225, 9044, 35542, 9335, 52003, 33959, 15160, 55766, &
    18880, 5974, 59157, 45178, 25431, 63612, 55152, 25771, &
    10909, 30285, 41980, 6160, 16087, 14326, 54613, 42932, &
    46231, 31954, 25139, 39680, 39622, 29155, 34349, 18045, &
    12, 11357, 16717, 50349, 50114, 40217, 5301, 5574, &
    17211, 11568, 54647, 64110, 9322, 31868, 8592, 34801, &
    32541, 51954, 7989, 40762, 24312, 27422, 9967, 49981, &
    32187, 38962, 56911, 12994, 13288, 16254, 1797, 42495, &
    1342, 22297, 17617, 56751, 7334, 35734, 50294, 33625, &
    2346, 56552, 26573, 6595, 18372, 35947, 31680, 24802, &
    43209, 51827, 5462, 1542, 10033, 19827, 55424, 36351, &
    26688, 5280, 34143, 26009, 6920, 24294, 37217, 43491, &
    13853, 39668, 48160, 61647, 27563, 64635, 12358, 22019, &
    23816, 8077, 24497, 27643, 37610, 35410, 14839, 15623, &
    61819, 60389, 47815, 29991, 59949, 40543, 16230, 20294, &
    2487, 10187, 32463, 27958, 27935, 23050, 4491, 61231, &
    38927, 56837, 38911, 8184, 10299, 48633, 24459, 40068, &
    14836, 33619, 54841, 14737, 32321, 46175, 28710, 59804, &
    17540, 11963, 13813, 59522, 42814, 45353, 60188, 65053, &
    37404, 2513, 12010, 1609, 53984, 16973, 28218, 46884, &
    50529, 57019, 25515, 65105, 36929, 15427, 38297, 56162, &
    56768, 62772, 22481, 64551, 5417, 20036, 33646, 41721 ]

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32) || !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  interface sin
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure sin_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure sin_r4
#endif
  end interface sin

  interface cos
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure cos_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure cos_r4
#endif
  end interface cos

  interface tan
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure tan_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure tan_r4
#endif
  end interface tan

  interface asin
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure asin_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure asin_r4
#endif
  end interface asin

  interface acos
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure acos_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure acos_r4
#endif
  end interface acos

  interface atan
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure atan_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure atan_r4
#endif
  end interface atan

  interface atan2
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure atan2_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure atan2_r4
#endif
  end interface atan2

  interface sinh
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure sinh_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure sinh_r4
#endif
  end interface sinh

  interface cosh
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure cosh_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure cosh_r4
#endif
  end interface cosh

  interface tanh
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure tanh_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure tanh_r4
#endif
  end interface tanh

  interface exp
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure exp_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure exp_r4
#endif
  end interface exp

  interface log
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure log_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure log_r4
#endif
  end interface log

  interface log10
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure log10_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure log10_r4
#endif
  end interface log10

  interface sqrt
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure sqrt_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure sqrt_r4
#endif
  end interface sqrt

  interface pow
#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
    module procedure pow_r8
#endif
#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
    module procedure pow_r4
#endif
  end interface pow
#endif

contains

  ! ------------------------------------------------------------------
  ! Algorithm-independent helpers: IEEE-754 bit masks, NaN/Inf
  ! construction and classification, error-free transformations and the
  ! integer-valued predicates used by pow().  They decide no
  ! approximation, so they are kept together, ahead of the maths.
  ! ------------------------------------------------------------------


  pure function make_nan() result(y)
    !$acc routine seq
    real(real64) :: y
    y = transfer(int(z'7FF8000000000000', int64), 0.0_real64)
  end function make_nan

  pure function make_inf() result(y)
    !$acc routine seq
    real(real64) :: y
    y = transfer(int(z'7FF0000000000000', int64), 0.0_real64)
  end function make_inf

  pure logical function is_nan(x)
    !$acc routine seq
    real(real64), intent(in) :: x
    integer(int64) :: b
    b = transfer(x, 0_int64)
    is_nan = (iand(b, B_EXP) == B_EXP) .and. (iand(b, B_MANT) /= 0_int64)
  end function is_nan

  pure logical function is_inf(x)
    !$acc routine seq
    real(real64), intent(in) :: x
    integer(int64) :: b
    b = transfer(x, 0_int64)
    is_inf = (iand(b, B_EXP) == B_EXP) .and. (iand(b, B_MANT) == 0_int64)
  end function is_inf

  pure logical function is_neg(x)
    !$acc routine seq
    real(real64), intent(in) :: x
    is_neg = (iand(transfer(x, 0_int64), B_SIGN) /= 0_int64)
  end function is_neg

  pure subroutine two_prod(a, b, p, e)
    !$acc routine seq
    real(real64), intent(in) :: a, b
    real(real64), intent(out) :: p, e
    real(real64) :: ah, al, bh, bl, c
    real(real64), parameter :: SPLIT = 134217729.0_real64

    p = a * b
    c = SPLIT * a
    ah = c - (c - a)
    al = a - ah
    c = SPLIT * b
    bh = c - (c - b)
    bl = b - bh
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl
  end subroutine two_prod

  pure subroutine two_sum(a, b, s, e)
    !$acc routine seq
    real(real64), intent(in) :: a, b
    real(real64), intent(out) :: s, e
    real(real64) :: bb

    s = a + b
    bb = s - a
    e = (a - (s - bb)) + (b - bb)
  end subroutine two_sum

  pure logical function is_integer_val(x)
    !$acc routine seq
    real(real64), intent(in) :: x
    integer(int64) :: k

    if (is_nan(x) .or. is_inf(x)) then
      is_integer_val = .false.
      return
    end if
    if (abs(x) > 9.007199254740992e15_real64) then
      is_integer_val = .true.
      return
    end if
    k = int(x, int64)
    is_integer_val = (real(k, real64) == x)
  end function is_integer_val

  pure logical function is_odd_integer(x)
    !$acc routine seq
    real(real64), intent(in) :: x
    integer(int64) :: k

    if (.not. is_integer_val(x)) then
      is_odd_integer = .false.
      return
    end if
    if (abs(x) > 9.007199254740992e15_real64) then
      is_odd_integer = .false.
      return
    end if
    k = int(x, int64)
    is_odd_integer = (mod(k, 2_int64) /= 0_int64)
  end function is_odd_integer

  ! ------------------------------------------------------------------
  ! The approximations.
  ! ------------------------------------------------------------------
  pure function approx_sqrt(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    intrinsic :: sqrt

    if (is_nan(x)) then
      y = x
    else if (x < 0.0_real64) then
      y = make_nan()
    else if (x == 0.0_real64) then
      y = x
    else if (is_inf(x)) then
      y = x
    else
      y = sqrt(x)
    end if
  end function approx_sqrt

  pure function approx_exp(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, r, p, ph, pl
    integer :: k

    if (is_nan(x)) then
      y = x
      return
    end if
    if (x > MAX_EXP_ARG) then
      y = make_inf()
      return
    end if
    if (x < MIN_EXP_ARG) then
      y = 0.0_real64
      return
    end if

    k = nint(x * INV_LN2)
    call two_prod(real(k, real64), LN2_HI, ph, pl)
    r = (x - ph) - pl - real(k, real64) * LN2_LO

    p = 1.0_real64 / 20922789888000.0_real64
    p = p * r + 1.0_real64 / 1307674368000.0_real64
    p = p * r + 1.0_real64 / 87178291200.0_real64
    p = p * r + 1.0_real64 / 6227020800.0_real64
    p = p * r + 1.0_real64 / 479001600.0_real64
    p = p * r + 1.0_real64 / 39916800.0_real64
    p = p * r + 1.0_real64 / 3628800.0_real64
    p = p * r + 1.0_real64 / 362880.0_real64
    p = p * r + 1.0_real64 / 40320.0_real64
    p = p * r + 1.0_real64 / 5040.0_real64
    p = p * r + 1.0_real64 / 720.0_real64
    p = p * r + 1.0_real64 / 120.0_real64
    p = p * r + 1.0_real64 / 24.0_real64
    p = p * r + 1.0_real64 / 6.0_real64
    p = p * r + 0.5_real64
    p = p * r + 1.0_real64
    p = p * r + 1.0_real64

    if (k > 1023) then
      if (k > 1024) then
        y = make_inf()
      else
        y = scale(p, 1023) * 2.0_real64
      end if
    else if (k < -1022) then
      ! scale() flushes subnormals; split the scaling.
      y = scale(p, k + 1022) * MIN_NORMAL
    else
      y = scale(p, k)
    end if
  end function approx_exp

  pure function approx_log(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, xs, m, u, u2, p, log_m, ph, pl, lo, s, e
    integer :: i, ie, efield
    integer(int64) :: b, mant

    if (is_nan(x)) then
      y = x
      return
    end if
    if (x < 0.0_real64) then
      y = make_nan()
      return
    end if
    if (x == 0.0_real64) then
      y = -make_inf()
      return
    end if
    if (is_inf(x)) then
      y = x
      return
    end if

    xs = x
    ie = 0
    if (x < MIN_NORMAL) then
      xs = scale(x, 54)
      ie = -54
    end if
    b = transfer(xs, 0_int64)
    efield = int(iand(ishft(b, -52), 2047_int64))
    mant = iand(b, B_MANT)
    m = 0.5_real64 + real(mant, real64) * 1.1102230246251565e-16_real64
    ie = ie + efield - 1022
    if (m < SQRT_HALF) then
      m = 2.0_real64 * m
      ie = ie - 1
    end if

    u = (m - 1.0_real64) / (m + 1.0_real64)
    u2 = u * u
    p = 1.0_real64 / 23.0_real64
    p = p * u2 + 1.0_real64 / 21.0_real64
    p = p * u2 + 1.0_real64 / 19.0_real64
    p = p * u2 + 1.0_real64 / 17.0_real64
    p = p * u2 + 1.0_real64 / 15.0_real64
    p = p * u2 + 1.0_real64 / 13.0_real64
    p = p * u2 + 1.0_real64 / 11.0_real64
    p = p * u2 + 1.0_real64 / 9.0_real64
    p = p * u2 + 1.0_real64 / 7.0_real64
    p = p * u2 + 1.0_real64 / 5.0_real64
    p = p * u2 + 1.0_real64 / 3.0_real64
    p = p * u2 + 1.0_real64
    log_m = 2.0_real64 * u * p

    call two_prod(real(ie, real64), LN2_HI, ph, pl)
    lo = pl + real(ie, real64) * LN2_LO + log_m
    call two_sum(ph, lo, s, e)
    y = s + e
  end function approx_log

  pure function approx_log10(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_log(x) * INV_LN10
  end function approx_log10

  pure function sin_poly(r) result(y)
    !$acc routine seq
    real(real64), intent(in) :: r
    real(real64) :: y, z, p

    z = r * r
    p = 1.0_real64 / 51090942171709440000.0_real64
    p = p * z - 1.0_real64 / 121645100408832000.0_real64
    p = p * z + 1.0_real64 / 355687428096000.0_real64
    p = p * z - 1.0_real64 / 1307674368000.0_real64
    p = p * z + 1.0_real64 / 6227020800.0_real64
    p = p * z - 1.0_real64 / 39916800.0_real64
    p = p * z + 1.0_real64 / 362880.0_real64
    p = p * z - 1.0_real64 / 5040.0_real64
    p = p * z + 1.0_real64 / 120.0_real64
    p = p * z - 1.0_real64 / 6.0_real64
    p = p * z + 1.0_real64
    y = r * p
  end function sin_poly

  pure function cos_poly(r) result(y)
    !$acc routine seq
    real(real64), intent(in) :: r
    real(real64) :: y, z, p

    z = r * r
    p = 1.0_real64 / 2432902008176640000.0_real64
    p = p * z - 1.0_real64 / 6402373705728000.0_real64
    p = p * z + 1.0_real64 / 20922789888000.0_real64
    p = p * z - 1.0_real64 / 87178291200.0_real64
    p = p * z + 1.0_real64 / 479001600.0_real64
    p = p * z - 1.0_real64 / 3628800.0_real64
    p = p * z + 1.0_real64 / 40320.0_real64
    p = p * z - 1.0_real64 / 720.0_real64
    p = p * z + 1.0_real64 / 24.0_real64
    p = p * z - 0.5_real64
    p = p * z + 1.0_real64
    y = p
  end function cos_poly

  pure subroutine reduce_pio2(x, r, q)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64), intent(out) :: r
    integer, intent(out) :: q

    integer(int64) :: b, m, m0, m1, m2, m3, prod, carry
    integer(int64) :: c(0:PIO2_N+7)
    integer :: e, i, j, k, idx, p, ib, imax, sshift
    real(real64) :: f, fcomp, term, y, t

    b = iand(transfer(x, 0_int64), B_ABS)
    e = int(iand(ishft(b, -52), 2047_int64))
    m = iand(b, B_MANT)
    if (e == 0) then
      e = -1074
    else
      m = m + TWO52
      e = e - 1075
    end if

    c = 0_int64
    m0 = iand(m, int(z'FFFF', int64))
    m1 = iand(ishft(m, -16), int(z'FFFF', int64))
    m2 = iand(ishft(m, -32), int(z'FFFF', int64))
    m3 = iand(ishft(m, -48), int(z'FFFF', int64))

    do i = 0, PIO2_N - 1
      do j = 0, 3
        select case (j)
        case (0); prod = int(PIO2_DIGITS(i), int64) * m0
        case (1); prod = int(PIO2_DIGITS(i), int64) * m1
        case (2); prod = int(PIO2_DIGITS(i), int64) * m2
        case default; prod = int(PIO2_DIGITS(i), int64) * m3
        end select
        idx = i + j
        prod = prod + c(idx)
        c(idx) = iand(prod, int(z'FFFF', int64))
        carry = ishft(prod, -16)
        k = idx + 1
        do while (carry /= 0_int64)
          prod = c(k) + carry
          c(k) = iand(prod, int(z'FFFF', int64))
          carry = ishft(prod, -16)
          k = k + 1
        end do
      end do
    end do

    sshift = PIO2_K - e

    q = 0
    p = sshift
    ib = p / 16
    if (ib <= PIO2_N + 7) q = q + int(iand(ishft(c(ib), -mod(p, 16)), 1_int64))
    p = sshift + 1
    ib = p / 16
    if (ib <= PIO2_N + 7) q = q + 2 * int(iand(ishft(c(ib), -mod(p, 16)), 1_int64))

    ! Compensated summation avoids cancellation when f is close to 1.
    f = 0.0_real64
    fcomp = 0.0_real64
    imax = min(PIO2_N + 7, sshift / 16)
    do i = imax, 0, -1
      prod = c(i)
      if (i == imax) then
        if (mod(sshift, 16) == 0) cycle
        prod = iand(prod, ishft(1_int64, mod(sshift, 16)) - 1_int64)
      end if
      term = scale(real(prod, real64), 16 * i - sshift)
      y = term - fcomp
      t = f + y
      fcomp = (t - f) - y
      f = t
    end do

    if (f > 0.5_real64) then
      f = f - 1.0_real64
      q = q + 1
    end if
    r = (f - fcomp) * PIO2
    q = mod(q, 4)
  end subroutine reduce_pio2

  pure subroutine approx_sin_cos(x, s, c)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64), intent(out) :: s, c
    real(real64) :: ax, r, sr, cr
    integer :: q
    logical :: neg

    if (is_nan(x)) then
      s = x
      c = x
      return
    end if
    if (is_inf(x)) then
      s = make_nan()
      c = make_nan()
      return
    end if
    if (x == 0.0_real64) then
      s = x
      c = 1.0_real64
      return
    end if

    neg = is_neg(x)
    ax = abs(x)
    if (ax < TWO_M20) then
      r = ax
      q = 0
    else
      call reduce_pio2(ax, r, q)
    end if

    sr = sin_poly(r)
    cr = cos_poly(r)
    select case (q)
    case (0)
      s = sr
      c = cr
    case (1)
      s = cr
      c = -sr
    case (2)
      s = -sr
      c = -cr
    case default
      s = -cr
      c = sr
    end select
    if (neg) s = -s
  end subroutine approx_sin_cos

  pure function approx_sin(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, c
    call approx_sin_cos(x, y, c)
  end function approx_sin

  pure function approx_cos(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, s
    call approx_sin_cos(x, s, y)
  end function approx_cos

  pure function approx_tan(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, s, c
    if (x == 0.0_real64) then
      y = x
    else
      call approx_sin_cos(x, s, c)
      y = s / c
    end if
  end function approx_tan

  pure function approx_atan(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, a, z, p
    logical :: neg, invert
    integer :: i

    if (is_nan(x)) then
      y = x
      return
    end if
    if (is_inf(x)) then
      y = sign(PIO2, x)
      return
    end if
    if (x == 0.0_real64) then
      y = x
      return
    end if
    if (abs(x) < 1.0e-30_real64) then
      y = x
      return
    end if

    neg = is_neg(x)
    a = abs(x)
    invert = .false.
    if (a > 1.0_real64) then
      a = 1.0_real64 / a
      invert = .true.
    end if

    do i = 1, 4
      a = a / (1.0_real64 + approx_sqrt(1.0_real64 + a * a))
    end do

    z = a * a
    p = 1.0_real64 / 25.0_real64
    p = p * z - 1.0_real64 / 23.0_real64
    p = p * z + 1.0_real64 / 21.0_real64
    p = p * z - 1.0_real64 / 19.0_real64
    p = p * z + 1.0_real64 / 17.0_real64
    p = p * z - 1.0_real64 / 15.0_real64
    p = p * z + 1.0_real64 / 13.0_real64
    p = p * z - 1.0_real64 / 11.0_real64
    p = p * z + 1.0_real64 / 9.0_real64
    p = p * z - 1.0_real64 / 7.0_real64
    p = p * z + 1.0_real64 / 5.0_real64
    p = p * z - 1.0_real64 / 3.0_real64
    p = p * z + 1.0_real64
    y = 16.0_real64 * a * p
    if (invert) y = PIO2 - y
    if (neg) y = -y
  end function approx_atan

  pure function approx_atan2(y, x) result(a)
    !$acc routine seq
    real(real64), intent(in) :: y, x
    real(real64) :: a
    logical :: yneg, xneg, yzero, xzero

    if (is_nan(x) .or. is_nan(y)) then
      a = make_nan()
      return
    end if

    yneg = is_neg(y)
    xneg = is_neg(x)
    yzero = (y == 0.0_real64)
    xzero = (x == 0.0_real64)

    if (yzero .and. xzero) then
      if (xneg) then
        if (yneg) then
          a = -PI
        else
          a = PI
        end if
      else
        a = y
      end if
      return
    end if

    if (yzero) then
      if (xneg) then
        if (yneg) then
          a = -PI
        else
          a = PI
        end if
      else
        a = y
      end if
      return
    end if

    if (xzero) then
      if (yneg) then
        a = -PIO2
      else
        a = PIO2
      end if
      return
    end if

    if (is_inf(x) .or. is_inf(y)) then
      if (is_inf(x) .and. is_inf(y)) then
        if (xneg) then
          if (yneg) then
            a = -3.0_real64 * PIO4
          else
            a = 3.0_real64 * PIO4
          end if
        else
          if (yneg) then
            a = -PIO4
          else
            a = PIO4
          end if
        end if
      else if (is_inf(x)) then
        if (xneg) then
          if (yneg) then
            a = -PI
          else
            a = PI
          end if
        else
          a = sign(0.0_real64, y)
        end if
      else
        if (yneg) then
          a = -PIO2
        else
          a = PIO2
        end if
      end if
      return
    end if

    a = approx_atan(y / x)
    if (xneg) then
      if (yneg) then
        a = a - PI
      else
        a = a + PI
      end if
    end if
  end function approx_atan2

  pure function approx_asin(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, t

    if (is_nan(x)) then
      y = x
      return
    end if
    if (x > 1.0_real64 .or. x < -1.0_real64) then
      y = make_nan()
      return
    end if
    if (x == 1.0_real64) then
      y = PIO2
      return
    end if
    if (x == -1.0_real64) then
      y = -PIO2
      return
    end if
    if (x == 0.0_real64) then
      y = x
      return
    end if

    t = approx_sqrt((1.0_real64 - x) * (1.0_real64 + x))
    y = approx_atan2(x, t)
  end function approx_asin

  pure function approx_acos(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, t

    if (is_nan(x)) then
      y = x
      return
    end if
    if (x > 1.0_real64 .or. x < -1.0_real64) then
      y = make_nan()
      return
    end if
    if (x == 1.0_real64) then
      y = 0.0_real64
      return
    end if
    if (x == -1.0_real64) then
      y = PI
      return
    end if

    t = approx_sqrt((1.0_real64 - x) * (1.0_real64 + x))
    y = approx_atan2(t, x)
  end function approx_acos

  pure function sinh_poly(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, z, p

    z = x * x
    p = 1.0_real64 / 39916800.0_real64
    p = p * z + 1.0_real64 / 362880.0_real64
    p = p * z + 1.0_real64 / 5040.0_real64
    p = p * z + 1.0_real64 / 120.0_real64
    p = p * z + 1.0_real64 / 6.0_real64
    p = p * z + 1.0_real64
    y = x * p
  end function sinh_poly

  pure function cosh_poly(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, z, p

    z = x * x
    p = 1.0_real64 / 3628800.0_real64
    p = p * z + 1.0_real64 / 40320.0_real64
    p = p * z + 1.0_real64 / 720.0_real64
    p = p * z + 1.0_real64 / 24.0_real64
    p = p * z + 0.5_real64
    p = p * z + 1.0_real64
    y = p
  end function cosh_poly

  pure function tanh_poly(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, z, p

    z = x * x
    p = -113927491862.0_real64 / 2900518163668125.0_real64
    p = p * z + 18888466084.0_real64 / 194896477400625.0_real64
    p = p * z - 443861162.0_real64 / 1856156927625.0_real64
    p = p * z + 6404582.0_real64 / 10854718875.0_real64
    p = p * z - 929569.0_real64 / 638512875.0_real64
    p = p * z + 21844.0_real64 / 6081075.0_real64
    p = p * z - 1382.0_real64 / 155925.0_real64
    p = p * z + 62.0_real64 / 2835.0_real64
    p = p * z - 17.0_real64 / 315.0_real64
    p = p * z + 2.0_real64 / 15.0_real64
    p = p * z - 1.0_real64 / 3.0_real64
    p = p * z + 1.0_real64
    y = x * p
  end function tanh_poly

  pure function approx_sinh(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, ax, ex, em

    if (is_nan(x)) then
      y = x
      return
    end if
    if (x == 0.0_real64) then
      y = x
      return
    end if
    if (is_inf(x)) then
      y = x
      return
    end if
    ax = abs(x)
    if (ax < 0.5_real64) then
      y = sinh_poly(x)
    else
      ex = approx_exp(ax)
      em = approx_exp(-ax)
      y = 0.5_real64 * (ex - em)
      if (is_neg(x)) y = -y
    end if
  end function approx_sinh

  pure function approx_cosh(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, ax, ex, em

    if (is_nan(x)) then
      y = x
      return
    end if
    if (x == 0.0_real64) then
      y = 1.0_real64
      return
    end if
    if (is_inf(x)) then
      y = make_inf()
      return
    end if
    ax = abs(x)
    if (ax < 0.5_real64) then
      y = cosh_poly(x)
    else
      ex = approx_exp(ax)
      em = approx_exp(-ax)
      y = 0.5_real64 * (ex + em)
    end if
  end function approx_cosh

  pure function approx_tanh(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y, ax, e2

    if (is_nan(x)) then
      y = x
      return
    end if
    if (x == 0.0_real64) then
      y = x
      return
    end if
    if (is_inf(x)) then
      y = sign(1.0_real64, x)
      return
    end if
    ax = abs(x)
    if (ax < 0.5_real64) then
      y = tanh_poly(x)
      return
    end if
    if (ax > 20.0_real64) then
      y = sign(1.0_real64, x)
      return
    end if
    e2 = approx_exp(2.0_real64 * ax)
    y = (e2 - 1.0_real64) / (e2 + 1.0_real64)
    if (is_neg(x)) y = -y
  end function approx_tanh

  pure function approx_pow(x, y) result(z)
    !$acc routine seq
    real(real64), intent(in) :: x, y
    real(real64) :: z, ax
    logical :: xneg, yint, yodd

    if (x == 1.0_real64) then
      z = 1.0_real64
      return
    end if
    if (y == 0.0_real64) then
      z = 1.0_real64
      return
    end if
    if (is_nan(x) .or. is_nan(y)) then
      z = make_nan()
      return
    end if

    if (is_inf(y)) then
      ax = abs(x)
      if (ax > 1.0_real64) then
        if (y > 0.0_real64) then
          z = make_inf()
        else
          z = 0.0_real64
        end if
      else if (ax < 1.0_real64) then
        if (y > 0.0_real64) then
          z = 0.0_real64
        else
          z = make_inf()
        end if
      else
        z = 1.0_real64
      end if
      return
    end if

    if (y == 1.0_real64) then
      z = x
      return
    end if
    if (y == -1.0_real64) then
      if (is_inf(x)) then
        z = sign(0.0_real64, x)
      else
        z = 1.0_real64 / x
      end if
      return
    end if

    xneg = is_neg(x)
    yint = is_integer_val(y)
    yodd = is_odd_integer(y)

    if (x == 0.0_real64) then
      if (y > 0.0_real64) then
        if (xneg .and. yodd) then
          z = -0.0_real64
        else
          z = 0.0_real64
        end if
      else
        if (xneg .and. yodd) then
          z = -make_inf()
        else
          z = make_inf()
        end if
      end if
      return
    end if

    ! y = 0.5: sqrt avoids exp(log(x)/2) error amplification.
    if (y == 0.5_real64) then
      if (x < 0.0_real64) then
        if (is_inf(x)) then
          z = make_inf()
        else
          z = make_nan()
        end if
      else
        z = approx_sqrt(x)
      end if
      return
    end if

    if (x < 0.0_real64) then
      if (is_inf(x) .and. .not. yint) then
        if (y > 0.0_real64) then
          z = make_inf()
        else
          z = 0.0_real64
        end if
        return
      end if
      if (.not. yint) then
        z = make_nan()
        return
      end if
      z = approx_exp(y * approx_log(abs(x)))
      if (yodd) z = -z
    else
      z = approx_exp(y * approx_log(x))
    end if
  end function approx_pow

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function sin_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_sin(x)
  end function sin_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function sin_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_sin(real(x, real64)), real32)
  end function sin_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function cos_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_cos(x)
  end function cos_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function cos_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_cos(real(x, real64)), real32)
  end function cos_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function tan_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_tan(x)
  end function tan_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function tan_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_tan(real(x, real64)), real32)
  end function tan_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function asin_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_asin(x)
  end function asin_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function asin_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_asin(real(x, real64)), real32)
  end function asin_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function acos_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_acos(x)
  end function acos_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function acos_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_acos(real(x, real64)), real32)
  end function acos_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function atan_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_atan(x)
  end function atan_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function atan_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_atan(real(x, real64)), real32)
  end function atan_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function atan2_r8(y, x) result(a)
    !$acc routine seq
    real(real64), intent(in) :: y, x
    real(real64) :: a
    a = approx_atan2(y, x)
  end function atan2_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function atan2_r4(y, x) result(a)
    !$acc routine seq
    real(real32), intent(in) :: y, x
    real(real32) :: a
    a = real(approx_atan2(real(y, real64), real(x, real64)), real32)
  end function atan2_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function sinh_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_sinh(x)
  end function sinh_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function sinh_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_sinh(real(x, real64)), real32)
  end function sinh_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function cosh_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_cosh(x)
  end function cosh_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function cosh_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_cosh(real(x, real64)), real32)
  end function cosh_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function tanh_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_tanh(x)
  end function tanh_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function tanh_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_tanh(real(x, real64)), real32)
  end function tanh_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function exp_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_exp(x)
  end function exp_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function exp_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_exp(real(x, real64)), real32)
  end function exp_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function log_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_log(x)
  end function log_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function log_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_log(real(x, real64)), real32)
  end function log_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function log10_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_log10(x)
  end function log10_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function log10_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_log10(real(x, real64)), real32)
  end function log10_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function sqrt_r8(x) result(y)
    !$acc routine seq
    real(real64), intent(in) :: x
    real(real64) :: y
    y = approx_sqrt(x)
  end function sqrt_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function sqrt_r4(x) result(y)
    !$acc routine seq
    real(real32), intent(in) :: x
    real(real32) :: y
    y = real(approx_sqrt(real(x, real64)), real32)
  end function sqrt_r4
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  elemental function pow_r8(x, y) result(z)
    !$acc routine seq
    real(real64), intent(in) :: x, y
    real(real64) :: z
    z = approx_pow(x, y)
  end function pow_r8
#endif

#if !defined(MATH_BIT_IDENTICAL_NO_REAL32)
  elemental function pow_r4(x, y) result(z)
    !$acc routine seq
    real(real32), intent(in) :: x, y
    real(real32) :: z
    z = real(approx_pow(real(x, real64), real(y, real64)), real32)
  end function pow_r4
#endif

#if defined(MATH_PRELOAD) && !defined(MATH_BIT_IDENTICAL_NO_REAL64)
  ! Host bind(C) wrappers for LD_PRELOAD.

  function preload_sin(x) bind(C, name="__mth_i_dsin_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_sin(x)
  end function preload_sin

  function preload_cos(x) bind(C, name="__mth_i_dcos_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_cos(x)
  end function preload_cos

  function preload_tan(x) bind(C, name="__mth_i_dtan_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_tan(x)
  end function preload_tan

  function preload_asin(x) bind(C, name="__mth_i_dasin") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_asin(x)
  end function preload_asin

  function preload_acos(x) bind(C, name="__mth_i_dacos") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_acos(x)
  end function preload_acos

  function preload_atan(x) bind(C, name="__mth_i_datan_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_atan(x)
  end function preload_atan

  function preload_atan2(y, x) bind(C, name="__mth_i_datan2_avx2") result(a)
    real(real64), value :: y, x
    real(real64) :: a
    a = approx_atan2(y, x)
  end function preload_atan2

  function preload_sinh(x) bind(C, name="__mth_i_dsinh_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_sinh(x)
  end function preload_sinh

  function preload_cosh(x) bind(C, name="__mth_i_dcosh_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_cosh(x)
  end function preload_cosh

  function preload_tanh(x) bind(C, name="__mth_i_dtanh_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_tanh(x)
  end function preload_tanh

  function preload_exp(x) bind(C, name="__mth_i_dexp_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_exp(x)
  end function preload_exp

  function preload_log(x) bind(C, name="__mth_i_dlog_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_log(x)
  end function preload_log

  function preload_log10(x) bind(C, name="__mth_i_dlog10_avx2") result(y)
    real(real64), value :: x
    real(real64) :: y
    y = approx_log10(x)
  end function preload_log10

  function preload_pow(x, y) bind(C, name="__mth_i_dpowd") result(z)
    real(real64), value :: x, y
    real(real64) :: z
    z = approx_pow(x, y)
  end function preload_pow
#endif

#endif

end module math_bit_identical
