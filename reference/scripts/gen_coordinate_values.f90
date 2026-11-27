program drv
  use, intrinsic :: iso_fortran_env, only : real64
  use constants_mod, only : r_def, degrees_to_radians, rmdi
  use coord_transform_mod, only : inverse_schmidt_transform_xyz, xyz2alphabetar, alphabetar2xyz, xyz2ll, llr2xyz
  use sci_coordinate_jacobian_mod, only : jacobian_stretched
  implicit none
  real(r_def) :: e, s, p(3), n(3), a, b, r, x, y, z, lon, lat, js(3,3)
  integer :: panel, i, j, t
  real(r_def), parameter :: lons(4) = [0.3_r_def, 2.1_r_def, -1.2_r_def, 3.0_r_def]
  real(r_def), parameter :: lats(4) = [0.4_r_def, -0.7_r_def, 1.3_r_def, -1.5_r_def]
  e = degrees_to_radians * rmdi
  s = sqrt( (1.0_r_def - sin(e)) / (1.0_r_def + sin(e)) )
  print '(A,Z16.16,1X,Z16.16)', 'e_s ', e, s
  do t = 1, 4
    call llr2xyz(lons(t), lats(t), 50969.832_r_def, p(1), p(2), p(3))
    n = inverse_schmidt_transform_xyz(p, s)
    print '(A,3(Z16.16,1X))', 'inv ', n
    panel = mod(t, 6) + 1
    call xyz2alphabetar(n(1), n(2), n(3), panel, a, b, r)
    print '(A,3(Z16.16,1X))', 'abr ', a, b, r
    a = 0.2_r_def*t - 0.5_r_def; b = 0.3_r_def - 0.15_r_def*t; r = 50969.832_r_def + 100.0_r_def*t
    call alphabetar2xyz(a, b, r, panel, x, y, z)
    print '(A,3(Z16.16,1X))', 'xyz ', x, y, z
    call xyz2ll(x, y, z, lon, lat)
    print '(A,2(Z16.16,1X))', 'll  ', lon, lat
    js = jacobian_stretched(lon, lat, r, s)
    print '(A,9(Z16.16,1X))', 'js  ', ((js(i,j), j=1,3), i=1,3)
  end do
end program drv
