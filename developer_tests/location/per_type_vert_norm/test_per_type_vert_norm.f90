! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download

! threed_sphere get_dist with per-type vertical normalization
! (location_nml special_vert_normalization_*).
!
! work/input.nml makes RADIOSONDE_TEMPERATURE special (height 1000 m, pressure 5000 Pa per radian)
! and leaves AIRCRAFT_TEMPERATURE at the defaults (height 10000 m, pressure 100000 Pa per radian).
! The locations share a longitude, so the horizontal distance is exactly |dlat|.

program test_per_type_vert_norm

use types_mod,     only : r8, deg2rad
use utilities_mod, only : initialize_utilities, finalize_utilities
use location_mod,  only : location_type, set_location, get_dist, VERTISHEIGHT, VERTISPRESSURE
use obs_kind_mod,  only : get_index_for_type_of_obs
use test           ! fortran-testanything

implicit none

real(r8), parameter :: tol = 1.0e-12_r8
real(r8), parameter :: lon = 260.0_r8, lat = 40.0_r8    ! degrees
real(r8), parameter :: dlat = 0.003_r8                  ! radians

type(location_type) :: low, high, high_north, p_low, p_high
integer  :: special, default
real(r8) :: d, expected

call initialize_utilities('test_per_type_vert_norm')
call plan(7)

special = get_index_for_type_of_obs('RADIOSONDE_TEMPERATURE')
default = get_index_for_type_of_obs('AIRCRAFT_TEMPERATURE')
call ok(special > 0 .and. default > 0, 'obs types known to obs_kind_mod')

low        = set_location(lon, lat,                   0.0_r8, VERTISHEIGHT)
high       = set_location(lon, lat,                1000.0_r8, VERTISHEIGHT)
high_north = set_location(lon, lat + dlat/deg2rad, 1000.0_r8, VERTISHEIGHT)

! 1000 m apart vertically: 1000/1000 for the special type, 1000/10000 for the default one
d = get_dist(low, high, special)
call isrel(d, 1.0_r8, tol, 'height, special type: 1000 m / 1000 m')

d = get_dist(low, high, default)
call isrel(d, 0.1_r8, tol, 'height, default type: 1000 m / 10000 m')

! horizontal and vertical combined: sqrt(dlat**2 + vert**2)
expected = sqrt(dlat**2 + 1.0_r8**2)
d = get_dist(low, high_north, special)
call isrel(d, expected, tol, 'height + horizontal, special type')

! no_vert: horizontal only, and no type is needed
d = get_dist(low, high_north, no_vert=.true.)
call isrel(d, dlat, tol, 'no_vert, no type: horizontal only')

! pressure uses the per-type pressure normalization: 2500 Pa apart
p_low  = set_location(lon, lat, 85000.0_r8, VERTISPRESSURE)
p_high = set_location(lon, lat, 82500.0_r8, VERTISPRESSURE)

d = get_dist(p_low, p_high, special)
call isrel(d, 0.5_r8, tol, 'pressure, special type: 2500 Pa / 5000 Pa')

d = get_dist(p_low, p_high, default)
call isrel(d, 0.025_r8, tol, 'pressure, default type: 2500 Pa / 100000 Pa')

call finalize_utilities()

end program test_per_type_vert_norm
