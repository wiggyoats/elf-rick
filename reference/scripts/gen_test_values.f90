program gen
  use, intrinsic :: iso_fortran_env, only : real64
  implicit none
  integer, allocatable :: seed(:)
  integer :: n, i
  real(real64) :: x(6), v(9)
  call random_seed(size=n)
  allocate(seed(n)); seed = 123456789
  call random_seed(put=seed)
  call random_number(x)
  print '(A,I0)', 'seed size ', n
  do i = 1, 6
    print '(Z16.16,1X,ES25.17)', x(i), x(i)
  end do
  v = [ -565.65478_real64, 280.00149_real64, 0.0_real64, 0.98171038_real64, 1.0e-5_real64, &
        1.3195497e140_real64, -0.999999996_real64, 99999999.6_real64, 1.0_real64 ]
  do i = 1, 9
    print '("[",E16.8,"]")', v(i)
  end do
end program gen
