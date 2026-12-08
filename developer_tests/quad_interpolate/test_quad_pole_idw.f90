! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download

program test_quad_pole_idw

! Self-checking test of quad_utils_mod for global, dipole-like grids:
!
!  - two handles (a "T" and a "U" grid) are live at the same time, and each
!    keeps its own pole information.
!  - each geographic pole is inside one T quad and on the side of two U
!    quads.  With exclude_pole_quads=.true. a location next to a pole must
!    fail with QUAD_STATUS_POLE_INTERIOR (T) and QUAD_STATUS_POLE_EDGE (U).
!  - inverse distance weighting (QUAD_INTERP_IDW) matches a reference that uses
!    location_mod get_dist (the calculation CICE did in its own model_mod).
!  - a masked grid point stops interpolation in the quads that use it.
!  - on a grid with a node exactly on a pole, the quads around that node are
!    pole quads (QUAD_STATUS_POLE_EDGE), whatever longitude the node has.
!
! The grids are regular in a rotated lon/lat frame whose pole is at
! geographic (lon=0, lat=LAT_P).  The geographic North Pole is then at rotated
! (lon=180, lat=LAT_P) and the South Pole at rotated (lon=0, lat=-LAT_P).

use      types_mod, only : r8, MISSING_R8, deg2rad, rad2deg
use  utilities_mod, only : initialize_utilities, finalize_utilities
use random_seq_mod, only : random_seq_type, init_random_seq, random_uniform
use   location_mod, only : location_type, set_location, get_dist, VERTISUNDEF

use quad_utils_mod, only : quad_interp_handle, init_quad_interp, finalize_quad_interp, &
                           set_quad_coords, quad_lon_lat_locate, quad_lon_lat_evaluate, &
                           GRID_QUAD_FULLY_IRREGULAR, QUAD_LOCATED_CELL_CENTERS,        &
                           QUAD_LOCATED_CELL_CORNERS, QUAD_INTERP_IDW,                   &
                           QUAD_STATUS_POLE_EDGE, QUAD_STATUS_POLE_INTERIOR

implicit none

integer,  parameter :: nx = 36, ny = 34            ! 10 x 5 degree rotated grid
real(r8), parameter :: dlon = 10.0_r8, dlat = 5.0_r8
real(r8), parameter :: LAT_P = 60.0_r8             ! geographic lat of the rotated pole
integer,  parameter :: ens_size = 3
integer,  parameter :: num_samples = 20000

type(quad_interp_handle) :: t_h, u_h, t_bilin, t_mask, p_h

real(r8) :: tlon(nx, ny), tlat(nx, ny), ulon(nx, ny), ulat(nx, ny)
real(r8) :: plon(nx, ny), plat(nx, ny)
integer  :: npole_nodes
real(r8) :: tdata(nx, ny, ens_size)
logical  :: mask(nx, ny)

integer  :: i, j, k, n, istatus, istatus2, nfail, ngood, nmatch
integer  :: four_lons(4), four_lats(4), four_lons2(4), four_lats2(4)
real(r8) :: lon, lat, theta
real(r8) :: corner_vals(4, ens_size), vals(ens_size), ref(ens_size)
real(r8) :: x_corners(4), y_corners(4)
type(random_seq_type) :: ran

call initialize_utilities('test_quad_pole_idw')
call init_random_seq(ran, 1)

nfail = 0
theta = (90.0_r8 - LAT_P) * deg2rad

! T points at cell centers, U points on the cell corners in longitude.
! The U column at rotated lon=180 goes over the geographic North Pole.
do i = 1, nx
   do j = 1, ny
      call rot2geo((i - 0.5_r8)*dlon, -82.5_r8 + j*dlat, theta, tlon(i,j), tlat(i,j))
      call rot2geo( i         *dlon, -82.5_r8 + j*dlat, theta, ulon(i,j), ulat(i,j))
   enddo
enddo

! smooth test data: a function of position on the sphere, different per member
do k = 1, ens_size
   do i = 1, nx
      do j = 1, ny
         tdata(i, j, k) = k + cos(tlat(i,j)*deg2rad) * cos(tlon(i,j)*deg2rad) &
                            + 2.0_r8 * sin(tlat(i,j)*deg2rad)
      enddo
   enddo
enddo

! ------------------------------------------------------------------
! two handles live at once, both excluding pole quads, both IDW
! ------------------------------------------------------------------
call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, nx, ny, QUAD_LOCATED_CELL_CENTERS, &
                      global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                      interp_handle=t_h, interp_method=QUAD_INTERP_IDW, &
                      exclude_pole_quads=.true.)
call set_quad_coords(t_h, tlon, tlat)

call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, nx, ny, QUAD_LOCATED_CELL_CORNERS, &
                      global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                      interp_handle=u_h, interp_method=QUAD_INTERP_IDW, &
                      exclude_pole_quads=.true.)
call set_quad_coords(u_h, ulon, ulat)

! ------------------------------------------------------------------
! test 1: locations next to the poles.  The rotated grid covers both
! geographic poles (the South Pole is at rotated lon=0, lat=-LAT_P).
! ------------------------------------------------------------------
do n = 0, 7
   lon = n * 45.0_r8
   do k = -1, 1, 2
      lat = k * 89.99_r8
      call quad_lon_lat_locate(t_h, lon, lat, four_lons, four_lats, istatus)
      call check(istatus == QUAD_STATUS_POLE_INTERIOR, 'T grid, near pole: status 5', istatus)
      call quad_lon_lat_locate(u_h, lon, lat, four_lons, four_lats, istatus)
      call check(istatus == QUAD_STATUS_POLE_EDGE, 'U grid, near pole: status 4', istatus)
   enddo
enddo

! ------------------------------------------------------------------
! test 2: the holes around the rotated poles are not in any quad
! ------------------------------------------------------------------
call quad_lon_lat_locate(t_h, 0.0_r8, LAT_P, four_lons, four_lats, istatus)
call check(istatus == 1, 'T grid, rotated north pole hole: status 1', istatus)
call quad_lon_lat_locate(t_h, 180.0_r8, -LAT_P, four_lons, four_lats, istatus)
call check(istatus == 1, 'T grid, rotated south pole hole: status 1', istatus)

! ------------------------------------------------------------------
! test 3: random locations.  IDW matches the location_mod reference,
! values stay in the corner range, and the bilinear handle finds the
! same quad.
! ------------------------------------------------------------------
call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, nx, ny, QUAD_LOCATED_CELL_CENTERS, &
                      global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                      interp_handle=t_bilin)
call set_quad_coords(t_bilin, tlon, tlat)

ngood  = 0
nmatch = 0
do n = 1, num_samples
   lon = 360.0_r8 * random_uniform(ran)
   lat = asin(2.0_r8 * random_uniform(ran) - 1.0_r8) * rad2deg

   call quad_lon_lat_locate(t_h, lon, lat, four_lons, four_lats, istatus)
   if (istatus /= 0) cycle
   ngood = ngood + 1

   do k = 1, 4
      corner_vals(k, :) = tdata(four_lons(k), four_lats(k), :)
      x_corners(k) = tlon(four_lons(k), four_lats(k))
      y_corners(k) = tlat(four_lons(k), four_lats(k))
   enddo

   call quad_lon_lat_evaluate(t_h, lon, lat, four_lons, four_lats, ens_size, &
                              corner_vals, vals, istatus)
   call check(istatus == 0, 'IDW evaluate status 0', istatus)

   ref = reference_idw(lon, lat, x_corners, y_corners, corner_vals)
   if (all(vals == ref)) then
      nmatch = nmatch + 1
   else
      call check(.false., 'IDW equals location_mod reference', 0)
      print *, '   lon, lat, vals, ref: ', lon, lat, vals, ref
   endif

   do k = 1, ens_size
      call check(vals(k) >= minval(corner_vals(:,k)) .and. vals(k) <= maxval(corner_vals(:,k)), &
                 'IDW value within corner range', k)
   enddo

   call quad_lon_lat_locate(t_bilin, lon, lat, four_lons2, four_lats2, istatus2)
   call check(istatus2 == 0 .and. all(four_lons2 == four_lons) .and. all(four_lats2 == four_lats), &
              'bilinear handle finds the same quad', istatus2)
enddo

print *, 'random locations found in a quad: ', ngood, ' of ', num_samples
print *, 'IDW values equal to the reference: ', nmatch, ' of ', ngood
call check(ngood > num_samples / 2, 'most random locations are found', ngood)

! ------------------------------------------------------------------
! test 4: IDW at a corner returns the corner value exactly
! ------------------------------------------------------------------
lon = tlon(5, 10)
lat = tlat(5, 10)
call quad_lon_lat_locate(t_h, lon, lat, four_lons, four_lats, istatus)
call check(istatus == 0, 'locate at a grid point', istatus)
do k = 1, 4
   corner_vals(k, :) = tdata(four_lons(k), four_lats(k), :)
enddo
call quad_lon_lat_evaluate(t_h, lon, lat, four_lons, four_lats, ens_size, &
                           corner_vals, vals, istatus)
call check(all(vals == tdata(5, 10, :)), 'IDW at a grid point returns its value', istatus)

! ------------------------------------------------------------------
! test 5: the pole status still comes from the T handle after the U
! handle (and a third handle) were set up
! ------------------------------------------------------------------
call quad_lon_lat_locate(t_h, 10.0_r8, 89.995_r8, four_lons, four_lats, istatus)
call check(istatus == QUAD_STATUS_POLE_INTERIOR, 'T grid pole status after other handles', istatus)

! ------------------------------------------------------------------
! test 6: a masked point (mask .true. = invalid) blocks its 4 quads
! ------------------------------------------------------------------
mask = .false.
mask(20, 10) = .true.
call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, nx, ny, QUAD_LOCATED_CELL_CENTERS, &
                      global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                      interp_handle=t_mask, interp_method=QUAD_INTERP_IDW)
call set_quad_coords(t_mask, tlon, tlat, mask)

! center of each of the 4 quads that use point (20,10)
do i = 19, 20
   do j = 9, 10
      call quad_center(i, j, lon, lat)
      call quad_lon_lat_locate(t_mask, lon, lat, four_lons, four_lats, istatus)
      call check(istatus == 1, 'location in a masked quad: status 1', istatus)
      call quad_lon_lat_locate(t_h, lon, lat, four_lons, four_lats, istatus)
      call check(istatus == 0 .and. four_lons(1) == i .and. four_lats(1) == j, &
                 'same location, unmasked handle finds the quad', istatus)
   enddo
enddo

! ------------------------------------------------------------------
! test 7: a grid with a node exactly on each geographic pole.  The North
! Pole is at rotated (180, LAT_P) and the South Pole at rotated
! (0, -LAT_P), so a grid with nodes at rotated lat -90 + j*dlat has a node
! on each pole.  The longitude of a node at a pole is arbitrary: set it to
! an odd value to check that the classification does not depend on it.
! The 4 quads around each pole node must be pole quads (status 4).
! ------------------------------------------------------------------
do i = 1, nx
   do j = 1, ny
      call rot2geo(i*dlon, -90.0_r8 + j*dlat, theta, plon(i,j), plat(i,j))
   enddo
enddo

npole_nodes = 0
do i = 1, nx
   do j = 1, ny
      if (abs(plat(i,j)) > 89.9999_r8) then
         npole_nodes = npole_nodes + 1
         plon(i,j) = 123.0_r8 + 100.0_r8 * npole_nodes   ! meaningless at a pole
      endif
   enddo
enddo
call check(npole_nodes == 2, 'node-on-pole grid has a node on each pole', npole_nodes)

call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, nx, ny, QUAD_LOCATED_CELL_CENTERS, &
                      global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                      interp_handle=p_h, interp_method=QUAD_INTERP_IDW, &
                      exclude_pole_quads=.true.)
call set_quad_coords(p_h, plon, plat)

do n = 0, 7
   lon = n * 45.0_r8 + 5.0_r8
   do k = -1, 1, 2
      lat = k * 89.99_r8
      call quad_lon_lat_locate(p_h, lon, lat, four_lons, four_lats, istatus)
      call check(istatus == QUAD_STATUS_POLE_EDGE, 'node on pole, near pole: status 4', istatus)
      lat = k * 88.0_r8
      call quad_lon_lat_locate(p_h, lon, lat, four_lons, four_lats, istatus)
      call check(istatus == QUAD_STATUS_POLE_EDGE, 'node on pole, 2 deg from pole: status 4', istatus)
   enddo
enddo

! away from the poles the grid works as usual
call quad_lon_lat_locate(p_h, 30.0_r8, 20.0_r8, four_lons, four_lats, istatus)
call check(istatus == 0, 'node-on-pole grid, mid latitude: status 0', istatus)

call finalize_quad_interp(t_h)
call finalize_quad_interp(u_h)
call finalize_quad_interp(t_bilin)
call finalize_quad_interp(t_mask)
call finalize_quad_interp(p_h)

if (nfail == 0) then
   print *, 'test_quad_pole_idw: PASS'
else
   print *, 'test_quad_pole_idw: FAIL, number of failed checks = ', nfail
endif

call finalize_utilities('test_quad_pole_idw')

if (nfail /= 0) stop 1

contains

!------------------------------------------------------------

subroutine check(ok, label, val)
logical,          intent(in) :: ok
character(len=*), intent(in) :: label
integer,          intent(in) :: val

if (.not. ok) then
   nfail = nfail + 1
   if (nfail <= 20) print *, 'FAIL: ', label, '  (value ', val, ')'
endif

end subroutine check

!------------------------------------------------------------
! rotated lon/lat (degrees) to geographic lon/lat (degrees).
! rotation by theta about the y axis: the rotated pole goes to
! geographic (lon=0, lat=90-theta).

subroutine rot2geo(lonr, latr, theta, lon, lat)
real(r8), intent(in)  :: lonr, latr, theta
real(r8), intent(out) :: lon, lat

real(r8) :: vx, vy, vz, x, y, z

vx = cos(latr*deg2rad) * cos(lonr*deg2rad)
vy = cos(latr*deg2rad) * sin(lonr*deg2rad)
vz = sin(latr*deg2rad)

x =  cos(theta)*vx + sin(theta)*vz
y =  vy
z = -sin(theta)*vx + cos(theta)*vz

lat = asin(max(-1.0_r8, min(1.0_r8, z))) * rad2deg
lon = atan2(y, x) * rad2deg
if (lon <    0.0_r8) lon = lon + 360.0_r8
if (lon >= 360.0_r8) lon = lon - 360.0_r8

end subroutine rot2geo

!------------------------------------------------------------
! geographic location of the center of T quad (i,j), found in the
! rotated frame so it is always inside the quad.

subroutine quad_center(i, j, lon, lat)
integer,  intent(in)  :: i, j
real(r8), intent(out) :: lon, lat

call rot2geo(i*dlon, -82.5_r8 + (j + 0.5_r8)*dlat, theta, lon, lat)

end subroutine quad_center

!------------------------------------------------------------
! IDW as it was done in the CICE model_mod: location_mod distances,
! 1/d**2 weights, nearest corner within 1.56e-11 radians, clamped.

function reference_idw(lon, lat, x_corners, y_corners, p)
real(r8), intent(in) :: lon, lat, x_corners(4), y_corners(4), p(4, ens_size)
real(r8)             :: reference_idw(ens_size)

real(r8), parameter :: power = 2.0_r8
real(r8), parameter :: epsilon_radians = 1.56e-11_r8

type(location_type) :: corner(4), point
real(r8) :: distances(4), inv_power_dist(4)
integer  :: c, e

point = set_location(lon, lat, MISSING_R8, VERTISUNDEF)
do c = 1, 4
   corner(c) = set_location(x_corners(c), y_corners(c), MISSING_R8, VERTISUNDEF)
   distances(c) = get_dist(point, corner(c), no_vert=.true.)
enddo

do e = 1, ens_size
   if (minval(distances) < epsilon_radians) then
      reference_idw(e) = p(minloc(distances, 1), e)
   else
      inv_power_dist = 1.0_r8 / (distances ** power)
      reference_idw(e) = sum(inv_power_dist * p(:, e)) / sum(inv_power_dist)
   endif
   reference_idw(e) = max(reference_idw(e), minval(p(:, e)))
   reference_idw(e) = min(reference_idw(e), maxval(p(:, e)))
enddo

end function reference_idw

end program test_quad_pole_idw
