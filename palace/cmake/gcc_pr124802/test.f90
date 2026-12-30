! Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
! SPDX-License-Identifier: Apache-2.0

! Stops with 1 if the compiler, with the flags of the build, has GCC PR 124802
! (https://gcc.gnu.org/PR124802): get tests the basic-block vectorizer, mul the loop one.

module pr124802
  implicit none
  type :: pencil
    complex(8) :: a0, a1, a2, a3
  end type pencil
contains
  function get(w) result(p)
    !GCC$ ATTRIBUTES noinline :: get
    complex(8), intent(in) :: w
    type(pencil) :: p
    p = pencil((1.0d0, 0.0d0), (0.0d0, 1.0d0) * w, -w * w, -w * w)
  end function get

  subroutine mul(c, a, b, n)
    !GCC$ ATTRIBUTES noinline :: mul
    integer, intent(in) :: n
    real(8), intent(out) :: c(4, n)
    real(8), intent(in) :: a(2, n), b(2, n)
    integer :: i
    real(8) :: re, im
    do i = 1, n
      re = a(1, i) * b(1, i) - a(2, i) * b(2, i)
      im = a(1, i) * b(2, i) + a(2, i) * b(1, i)
      c(1, i) = re
      c(2, i) = im
      c(3, i) = re
      c(4, i) = im
    end do
  end subroutine mul

  logical function differ(x, y)
    real(8), intent(in) :: x, y
    differ = abs(x - y) > 1.0d-12 * (1.0d0 + abs(y))
  end function differ
end module pr124802

program test
  use pr124802
  implicit none
  integer, parameter :: n = 16
  real(8), volatile :: wr, wi, ar, ai, br, bi
  real(8) :: a(2, n), b(2, n), c(4, n), re, im, mr, mi
  type(pencil) :: p
  logical :: bad
  integer :: i
  wr = 1.3d0
  wi = 0.05d0
  p = get(cmplx(wr, wi, kind=8))
  re = wi * wi - wr * wr
  im = -2.0d0 * wr * wi
  bad = differ(real(p%a2), re) .or. differ(aimag(p%a2), im) .or. &
        differ(real(p%a3), re) .or. differ(aimag(p%a3), im)
  do i = 1, n
    a(1, i) = wr + 0.2d0 * i
    a(2, i) = wr + 0.2d0 * i + 0.1d0
    b(1, i) = wi - 0.4d0 * i
    b(2, i) = wi - 0.4d0 * i - 0.2d0
  end do
  call mul(c, a, b, n)
  do i = 1, n
    ar = a(1, i)
    ai = a(2, i)
    br = b(1, i)
    bi = b(2, i)
    mr = ar * br - ai * bi
    mi = ar * bi + ai * br
    bad = bad .or. differ(c(1, i), mr) .or. differ(c(2, i), mi) .or. &
          differ(c(3, i), mr) .or. differ(c(4, i), mi)
  end do
  if (bad) stop 1
end program test
