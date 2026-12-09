! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download
!
! DART $Id$

!> Interpolation routines for longitude/latitude grids which are logically 
!> rectangular and either fully regular, partially regular or fully deformed.
!>
!> This module includes initialization, search, interpolation, and finalization 
!> routines. 
!> 
!> The size of the grid is specified by a count of the longitudes and latitudes.
!>
!> The actual coordinates of the grid can be specified in one of 3 ways:
!>
!>    fully regular grid, evenly spaced and fully orthogonal:
!>     (origin, delta) each for lon and lat.
!>
!>    fully orthogonal but possibly irregularly spaced along the axes:
!>     1D array(counts) each for lon and lat.
!>
!>    logically rectangular but corners of quads are fully irregular:
!>     2D array(lon counts, lat counts) each for lon and lat.
!>
!> To search for a given location and return the (i,j) indices of the
!> corners of the enclosing quad:
!>
!>    for the fully regular grid the enclosing quad is found by computing
!>    the corresponding (i,j) indices.
!>
!>    for the irregularly spaced grid, the enclosing quad is found by searching
!>    each of the 1D arrays for the enclosing (i,j) indices.
!>
!>    For the fully irregular grid, the enclosing quad is found by this process:
!>     At setup time:
!>     1) create a coarse fully regular grid.
!>     2) compute the intersection of each regular grid box with the target grid quads
!>     3) keep a list of which target grid quads overlap for each regular grid box.
!>     At search time:
!>     4) find the location in the fully regular grid (which can be done quickly)
!>     5) do an exhaustive search of the target grid quads which overlap that 
!>        regular grid box, returning when one of the target grid quads encloses 
!>        the given location.
!>
!> Interpolation inside a fully irregular quad is bilinear (the default) or
!> inverse distance weighted (IDW), selected per handle with the optional
!> interp_method argument to init_quad_interp().
!>
!> Pole quads (fully irregular grids only): a quad whose sides wind around a
!> geographic pole (the pole is inside the quad), that has a side passing
!> over a pole (adjacent corners 180 degrees apart in longitude), or that has
!> a corner at a pole (where the corner longitude is meaningless), cannot be
!> handled by the lon/lat-space search or the bilinear interpolation.  If the
!> handle is created with exclude_pole_quads=.true., these quads are left out of
!> the search, and a location inside one fails with QUAD_STATUS_POLE_EDGE or
!> QUAD_STATUS_POLE_INTERIOR instead of returning an unreliable answer.
!> The pole information is kept in each handle, so several handles (e.g. T and
!> U grids) can be used at the same time.
!>
!> quad_lon_lat_locate() return codes for fully irregular grids:
!>    0  success
!>    1  location is not inside any valid quad
!>    2  no neighbor quad index (grid edge of a regional grid)
!>    4  location is inside a quad with a pole on one of its sides or at a
!>       corner (QUAD_STATUS_POLE_EDGE)
!>    5  location is inside a quad which contains a pole (QUAD_STATUS_POLE_INTERIOR)

module quad_utils_mod

use        types_mod, only : r8, i8, MISSING_R8, PI, deg2rad

use     location_mod, only : location_type, get_location

use    utilities_mod, only : register_module, error_handler,              &
                             E_ERR, E_WARN, E_MSG, E_ALLMSG, nmlfileunit, &
                             do_output, do_nml_file, do_nml_term,         &
                             find_namelist_in_file, check_namelist_read,  &
                             log_it, array_dump

use      options_mod, only : get_missing_ok_status

implicit none
private

public :: quad_interp_handle,              & ! derived type which holds the grid and option info
          init_quad_interp,                & ! pass in grid type and counts here
          finalize_quad_interp,            & ! release storage 
          set_quad_coords,                 & ! overload these 3: set_reg_xx, set_1d_xx, set_2d_xx
          quad_lon_lat_locate,             & ! given lat,lon return above and below Is and Js
          quad_lon_lat_evaluate,           & ! given i,j and all 4 corner values, return interp val
          GRID_QUAD_FULLY_REGULAR,         &
          GRID_QUAD_IRREG_SPACED_REGULAR,  &
          GRID_QUAD_FULLY_IRREGULAR,       &
          GRID_QUAD_UNKNOWN_TYPE,          &
          QUAD_LOCATED_UNKNOWN,            &
          QUAD_LOCATED_CELL_CENTERS,       &
          QUAD_LOCATED_LON_EDGES,          &
          QUAD_LOCATED_LAT_EDGES,          &
          QUAD_LOCATED_CELL_CORNERS,       &
          QUAD_INTERP_BILINEAR,            &
          QUAD_INTERP_IDW,                 &
          QUAD_STATUS_POLE_EDGE,           &
          QUAD_STATUS_POLE_INTERIOR,       &
          get_quad_grid_size,              &
          get_quad_global


! version controlled file description for error handling, do not edit
character(len=*), parameter :: source   = &
   "$URL$"
character(len=*), parameter :: revision = "$Revision$"
character(len=*), parameter :: revdate  = "$Date$"

! message strings
character(len=512) :: string1, string2, string3

logical, save :: module_initialized = .false.

logical :: missing_ok_in_state

integer  :: debug = 0               ! turn up for more and more debug messages
logical  :: do_rotate = .false.     ! rotate edge from pts 1,2 to horizontal before interp

namelist /quad_interpolate_nml/ do_rotate, debug

! Two-pass CSR build: target this many candidate quads per coarse box on average.
! num_reg ≈ sqrt(nx*ny / TARGET_CANDIDATES), clamped to [10, min(nx,ny)].
integer, parameter :: TARGET_CANDIDATES = 8

!> @todo FIXME internal routines could use h for the handle; externally callable
!> routines should use interp_handle for clarity in the interface.

! the grid must always be logically rectangular, so knowing the i and j of a
! quad corner, the next quad starts at index i+1 and j+1.

! 2d grid types:
!  can lats/lons be defined by giving only start, delta?  type 1
!  are they each 1d arrays and the grid is defined by the cross product?  type 2
!  are lat and lon both full 2d arrays, so completely irregular?  type 3
integer, parameter :: GRID_QUAD_FULLY_REGULAR        =  1
integer, parameter :: GRID_QUAD_IRREG_SPACED_REGULAR =  2
integer, parameter :: GRID_QUAD_FULLY_IRREGULAR      =  3
integer, parameter :: GRID_QUAD_UNKNOWN_TYPE         = -1

! where the locations are relative to each grid cell
integer, parameter :: QUAD_LOCATED_UNKNOWN       =  -1
integer, parameter :: QUAD_LOCATED_CELL_CENTERS  =   1
integer, parameter :: QUAD_LOCATED_LON_EDGES     =   2
integer, parameter :: QUAD_LOCATED_LAT_EDGES     =   3
integer, parameter :: QUAD_LOCATED_CELL_CORNERS  =   4

! how values are interpolated inside a fully irregular quad
integer, parameter :: QUAD_INTERP_BILINEAR = 1
integer, parameter :: QUAD_INTERP_IDW      = 2

! where a geographic pole is relative to a quad (see classify_pole_quad)
integer, parameter :: POLE_OUTSIDE_QUAD = 0  ! not a pole quad
integer, parameter :: POLE_ON_QUAD_EDGE = 1  ! a pole is on a side or at a corner
integer, parameter :: POLE_INSIDE_QUAD  = 2  ! a pole is inside the quad

! quad_lon_lat_locate return codes for locations in pole quads
integer, parameter :: QUAD_STATUS_POLE_EDGE     = 4
integer, parameter :: QUAD_STATUS_POLE_INTERIOR = 5

! a side whose ends differ by at least this much less than 180 degrees
! in longitude is treated as passing over a pole
real(r8), parameter :: POLE_EDGE_TOLERANCE = 1.0e-4_r8

! IDW: a location closer than this many radians (about 1 mm) to a corner
! gets the value at that corner
real(r8), parameter :: IDW_EPSILON_RADIANS = 1.56e-11_r8

! options that control how the interpolation handles specific cases
type quad_grid_options
   private

   ! interpolation method for fully irregular grids
   integer :: interp_method = QUAD_INTERP_BILINEAR

   ! leave quads containing or touching a pole out of the search (fully irregular only)
   logical :: exclude_pole_quads = .false.

   ! if any corner of the cell is masked to false, fail to find the location.
   logical :: uses_mask = .false.
   logical, allocatable :: grid_mask(:,:)

   ! global grid?  if yes, both spans_lon_zero and pole_wrap are true as well.
   ! if not, either or both could still be true but we can't assume.
   logical :: global_grid = .false.

   ! separate out the single logical 'spans' flag into two cases?
   ! case 1:  the longitude grid is cyclic; either a global grid or a band between 
   !  two latitude lines that circles the globe.  all longitude values are valid.
   ! case 2: a regional grid that crosses the prime meridian.
   !  this will contain a discontinuity around 360 -> 0 that should be a valid region.
   ! can a single flag handle both of these cases?  

   ! are there valid values between array(N) and array(1) that should be interpolated?
   ! always true for global grids. 
   logical :: lon_cyclic = .false.  

   ! are there valid values between array(X) and array(X+1) in the interior of
   ! the longitude array where a(X) > a(X+1) (e.g. around where a(X) is near 360 
   ! and a(X+1) is near 0) that should be interpolated?

   ! always true for global grids. 
   ! for partially regular grids (1D lon and 1D lat arrays) this can be
   ! true if a regional grid crosses the prime meridian.
   ! for irregular grids (2D lons and 2D lats) this is true if 
   ! any lon(:,1) > lon(:,nlons)
   logical :: spans_lon_zero = .false.   

   ! do we handle wrap over the poles?  
   ! (complicated for interpolating vector values.)
   logical :: pole_wrap = .false.

   ! are the latitudes specified from smallest (south) to largest (north)
   ! or largest (north) to smallest (south)?
   logical :: north_to_south = .false.

   ! i don't want to know this, but apparently we might
   ! have to know if the points given are cell-centered or
   ! on the edges.  (god forbid we need to know U stagger vs V stagger!)
   ! (for detecting if we are at the poles, for example)
   integer :: cell_relative = QUAD_LOCATED_CELL_CENTERS
   ! or should default be UNKNOWN, or CORNERS ?

end type quad_grid_options


! fully regular grid, evenly spaced and fully orthogonal
type quad_reg_grid_coords
   private

   real(r8) :: lat_start = MISSING_R8
   real(r8) :: lat_delta = MISSING_R8
   real(r8) :: lon_start = MISSING_R8
   real(r8) :: lon_delta = MISSING_R8

end type quad_reg_grid_coords

! fully orthorgonal but irregularly spaced along the axis
type quad_irregspaced_grid_coords
   private

   real(r8), allocatable :: lats_1D(:)
   real(r8), allocatable :: lons_1D(:)

end type quad_irregspaced_grid_coords

! logically rectangular but corners of quads are fully irregular
type quad_irreg_grid_coords
   private

   ! These arrays store the longitude and latitude of the lower left corner of
   ! each of the quadrilaterals and must be set by the user.

   real(r8), allocatable :: lats_2D(:,:)
   real(r8), allocatable :: lons_2D(:,:)

   ! the sizes of these depend on the grid size.  these are good defaults for ?
   integer  :: num_reg_x = 180
   integer  :: num_reg_y = 180
   real(r8) :: min_lon =     0.0_r8
   real(r8) :: max_lon =   360.0_r8
   real(r8) :: lon_width = 360.0_r8
   real(r8) :: min_lat =   -90.0_r8
   real(r8) :: max_lat =    90.0_r8
   real(r8) :: lat_width = 180.0_r8

   ! these next 2 should be allocated num_reg_x, num_reg_y
   integer, allocatable :: grid_start(:,:)
   integer, allocatable :: grid_num  (:,:)
   integer, allocatable :: grid_lon_list(:)
   integer, allocatable :: grid_lat_list(:)
   ! these replace u_dipole_xxx and t_dipole_xxx

   ! quads left out of the search because they contain or touch a pole
   ! (only filled if exclude_pole_quads is true): lower left indices, and
   ! where the pole is (POLE_ON_QUAD_EDGE or POLE_INSIDE_QUAD).
   integer :: num_pole_quads = 0
   integer, allocatable :: pole_quad_lon(:)
   integer, allocatable :: pole_quad_lat(:)
   integer, allocatable :: pole_position(:)

end type quad_irreg_grid_coords


! public type -- derived type to hold search and interp info
type quad_interp_handle
   private

   integer :: grid_type = GRID_QUAD_UNKNOWN_TYPE

   integer :: nlat = -1   ! grid sizes in each dim
   integer :: nlon = -1

   ! which ones of these are allocated/used depends on the grid type

   type(quad_reg_grid_coords)         :: rr
   type(quad_irregspaced_grid_coords) :: ir
   type(quad_irreg_grid_coords)       :: ii

   type(quad_grid_options) :: opt

end type quad_interp_handle

interface quad_lon_lat_locate
   module procedure quad_lon_lat_locate_ii
   module procedure quad_lon_lat_locate_ir    ! handles both ir and rr
end interface

interface quad_lon_lat_evaluate
   module procedure quad_lon_lat_evaluate_ii_single
   module procedure quad_lon_lat_evaluate_ii_array
   module procedure quad_lon_lat_evaluate_ir_single  ! handles both ir and rr
   module procedure quad_lon_lat_evaluate_ir_array   ! handles both ir and rr
end interface

interface set_quad_coords
   module procedure set_reg_quad_coords
   module procedure set_irregspaced_quad_coords
   module procedure set_irreg_quad_coords
end interface


!------------------------------------------------

! NOTE (dipole/tripole grids): since both of the dipole and tripole
! grids are logically rectangular they are handled as fully irregular grids.
!
! For fully irregular grids the coarse regular lon-lat grid has
! num_reg_x by num_reg_y boxes, sized from the grid in init_quad_interp().
! For each coarse box, grid_num and grid_start give the count of overlapping
! quads and where their (i,j) indices start in grid_lon_list/grid_lat_list.

contains

!------------------------------------------------------------------
!------------------------------------------------------------------

!> Called to do one time initialization of the module.

subroutine initialize_module()

integer :: iunit, io

if (module_initialized) return

module_initialized = .true.

! Read the DART namelist for this model
call find_namelist_in_file('input.nml', 'quad_interpolate_nml', iunit)
read(iunit, nml = quad_interpolate_nml, iostat = io)
call check_namelist_read(iunit, io, 'quad_interpolate_nml')

if (do_nml_file()) write(nmlfileunit, nml=quad_interpolate_nml)
if (do_nml_term()) write(     *     , nml=quad_interpolate_nml)

! are MISSING_R8 values possible in the model state?
missing_ok_in_state = get_missing_ok_status()

end subroutine initialize_module

!------------------------------------------------------------------

!> initialize a grid handle with the grid type and the sizes of each axis.
!> after this other routines are called based on the grid type to specify
!> the actual lat/lon arrays.

!>
!> Optional arguments, used only for GRID_QUAD_FULLY_IRREGULAR grids:
!>   interp_method       QUAD_INTERP_BILINEAR (default) or QUAD_INTERP_IDW
!>   exclude_pole_quads  .true. leaves quads which contain or touch a pole
!>                       out of the search; locations inside them fail with
!>                       QUAD_STATUS_POLE_EDGE or QUAD_STATUS_POLE_INTERIOR.
!>                       default .false.

!>@todo FIXME cell_relative matters for poles and longitude wrap - should
!> it be optional since regional areas not near 0 lon don't care?  maybe it
!> is better to be explicit and just say CELL_CENTERS is a good default.

subroutine init_quad_interp(grid_type, num_lons, num_lats, cell_relative, &
                            global, spans_lon_zero, pole_wrap, interp_handle, &
                            interp_method, exclude_pole_quads)

integer,                  intent(in)  :: grid_type
integer,                  intent(in)  :: num_lons
integer,                  intent(in)  :: num_lats
integer,                  intent(in)  :: cell_relative
logical,                  intent(in)  :: global, spans_lon_zero, pole_wrap
type(quad_interp_handle), intent(out) :: interp_handle
integer,  optional,       intent(in)  :: interp_method
logical,  optional,       intent(in)  :: exclude_pole_quads

if (.not. module_initialized) call initialize_module()

if (present(interp_method)) then
   select case (interp_method)
      case (QUAD_INTERP_BILINEAR, QUAD_INTERP_IDW)
         interp_handle%opt%interp_method = interp_method
      case default
         write(string1, *) 'unrecognized interp_method: ', interp_method
         write(string2, *) 'should be one of: QUAD_INTERP_BILINEAR, QUAD_INTERP_IDW'
         call error_handler(E_ERR, 'init_quad_interp', string1, &
                            source, revision, revdate, text2=string2)
   end select
endif

if (present(exclude_pole_quads)) interp_handle%opt%exclude_pole_quads = exclude_pole_quads

interp_handle%nlat = num_lats
interp_handle%nlon = num_lons

!>@todo  : add sanity checking between global, spans_lon_zero, pole_wrap settings

if (global) then
   interp_handle%opt%global_grid = .true.
   interp_handle%opt%spans_lon_zero = .true.
   interp_handle%opt%pole_wrap = .true.
else
   if (spans_lon_zero) interp_handle%opt%spans_lon_zero = .true.
   if (pole_wrap) interp_handle%opt%pole_wrap = .true.
endif

interp_handle%grid_type = grid_type

select case (grid_type)
   case(GRID_QUAD_FULLY_REGULAR)
      ! nothing to do for this case

   case(GRID_QUAD_IRREG_SPACED_REGULAR)
      allocate(interp_handle%ir%lats_1D(num_lats), &
               interp_handle%ir%lons_1D(num_lons))
      interp_handle%ir%lats_1D(:) = MISSING_R8
      interp_handle%ir%lons_1D(:) = MISSING_R8
      if (debug > 10) then
         write(string1, *) 'nlats, nlons: ', num_lats, num_lons
         call log_it(string1)
         write(string1, *) 'first lat: ', interp_handle%ir%lats_1D(1)
         call log_it(string1)
         write(string1, *) 'first lon: ', interp_handle%ir%lons_1D(1)
         call log_it(string1)
      endif

   case(GRID_QUAD_FULLY_IRREGULAR)
      allocate(interp_handle%ii%lats_2D(num_lons, num_lats), &
               interp_handle%ii%lons_2D(num_lons, num_lats))
      interp_handle%ii%lats_2D(:,:) = MISSING_R8
      interp_handle%ii%lons_2D(:,:) = MISSING_R8

      ! Dynamic coarse grid sizing: target ~TARGET_CANDIDATES quads per coarse box.
      ! num_reg ≈ sqrt(nx*ny / TARGET_CANDIDATES), clamped to [10, min(nx,ny)].
      interp_handle%ii%num_reg_x = max(10, min(num_lons, &
            int(sqrt(real(num_lons * num_lats, r8) / real(TARGET_CANDIDATES, r8)))))
      interp_handle%ii%num_reg_y = max(10, min(num_lats, &
            int(sqrt(real(num_lons * num_lats, r8) / real(TARGET_CANDIDATES, r8)))))

      if (debug > 0) then
         write(string1, *) 'two-pass num_reg_x, num_reg_y: ', &
               interp_handle%ii%num_reg_x, interp_handle%ii%num_reg_y
         call log_it(string1)
      endif

      allocate(interp_handle%ii%grid_start(interp_handle%ii%num_reg_x, &
                                           interp_handle%ii%num_reg_y))
      allocate(interp_handle%ii%grid_num(  interp_handle%ii%num_reg_x, &
                                           interp_handle%ii%num_reg_y))

      interp_handle%ii%grid_num = 0

   case default
      write(string1, *) 'unrecognized grid type: ', grid_type
      write(string2, *) 'should be one of: GRID_QUAD_FULLY_REGULAR, ', &
                        'GRID_QUAD_IRREG_SPACED_REGULAR, GRID_QUAD_FULLY_IRREGULAR'
      call error_handler(E_ERR, 'init_quad_interp', string1, &
                         source, revision, revdate, text2=string2)

end select

select case (cell_relative)
   case (QUAD_LOCATED_CELL_CENTERS, QUAD_LOCATED_LON_EDGES, QUAD_LOCATED_LAT_EDGES, &
         QUAD_LOCATED_CELL_CORNERS)
      interp_handle%opt%cell_relative = cell_relative

   case default
      write(string1, *) 'unrecognized cell_relative type: ', cell_relative
      write(string2, *) 'should be one of: QUAD_LOCATED_CELL_CENTERS, ', &
            'QUAD_LOCATED_LON_EDGES, QUAD_LOCATED_LAT_EDGES, QUAD_LOCATED_CELL_CORNERS'
      write(string3, *) 'important if handling poles and/or longitude wrap across prime meridian'
      call error_handler(E_ERR, 'init_quad_interp', string1, &
                         source, revision, revdate, text2=string2, text3=string3)

end select

if (debug > 2) then
   write(string1, *) 'calling init for nlons/nlats/type = ', num_lons, num_lats, grid_type
   call log_it(string1)
endif

end subroutine init_quad_interp

!------------------------------------------------------------------

subroutine print_quad_handle(interp_handle)
type(quad_interp_handle), intent(in) :: interp_handle

if (debug > 10) then
   write(string1, *) 'nlat, nlon, grid type: ', interp_handle%nlat, interp_handle%nlon, &
                      interp_handle%grid_type
   call log_it(string1)
endif

select case (interp_handle%grid_type)
   case(GRID_QUAD_FULLY_REGULAR)
      call log_it('fully regular quad grid')
      write(string1, *) 'lon start, delta, count: ', interp_handle%rr%lon_start, &
                         interp_handle%rr%lon_delta, interp_handle%nlon
      call log_it(string1)
      write(string1, *) 'lat start, delta, count: ', interp_handle%rr%lat_start, &
                         interp_handle%rr%lat_delta, interp_handle%nlat
      call log_it(string1)

   case(GRID_QUAD_IRREG_SPACED_REGULAR)
      call log_it('irregularly spaced but orthogonal quad grid')
      write(string1, *) 'nlons: ', interp_handle%nlon
      call log_it(string1)
      call array_dump(interp_handle%ir%lons_1D, label = 'lon values')
      write(string1, *) 'nlats: ', interp_handle%nlat
      call log_it(string1)
      call array_dump(interp_handle%ir%lats_1D, label = 'lat values')

   case(GRID_QUAD_FULLY_IRREGULAR)
      call log_it('fully irregular quad grid')
      write(string1, *) 'nlons: ', interp_handle%nlon
      call log_it(string1)
      call array_dump(interp_handle%ii%lons_2D, label = 'lon values')
      write(string1, *) 'nlats: ', interp_handle%nlat
      call log_it(string1)
      call array_dump(interp_handle%ii%lats_2D, label = 'lat values')

   case default
      write(string1, *) 'unrecognized grid type: ', interp_handle%grid_type
      write(string2, *) 'should be one of: GRID_QUAD_FULLY_REGULAR, '&
                        &'GRID_QUAD_IRREG_SPACED_REGULAR, GRID_QUAD_FULLY_IRREGULAR'
      call error_handler(E_ERR, 'print_quad_handle', string1, &
                         source, revision, revdate, text2=string2)

end select

if (debug > 10) then
   write(string1, *) 'cell relative flag: ', interp_handle%opt%cell_relative
   call log_it(string1)
endif

end subroutine print_quad_handle

!------------------------------------------------------------------

subroutine finalize_quad_interp(interp_handle)

type(quad_interp_handle), intent(inout) :: interp_handle

! reset vals and deallocate storage

!>@todo FIXME: make this call individual subtype destructors?

interp_handle%nlat = -1
interp_handle%nlon = -1

interp_handle%grid_type = GRID_QUAD_UNKNOWN_TYPE

if (allocated(interp_handle%ir%lats_1D)) deallocate(interp_handle%ir%lats_1D)
if (allocated(interp_handle%ir%lons_1D)) deallocate(interp_handle%ir%lons_1D)

if (allocated(interp_handle%ii%lats_2D)) deallocate(interp_handle%ii%lats_2D)
if (allocated(interp_handle%ii%lons_2D)) deallocate(interp_handle%ii%lons_2D)
if (allocated(interp_handle%ii%grid_start)) deallocate(interp_handle%ii%grid_start)
if (allocated(interp_handle%ii%grid_num)) deallocate(interp_handle%ii%grid_num)
if (allocated(interp_handle%ii%grid_lon_list)) deallocate(interp_handle%ii%grid_lon_list)
if (allocated(interp_handle%ii%grid_lat_list)) deallocate(interp_handle%ii%grid_lat_list)
if (allocated(interp_handle%ii%pole_quad_lon))  deallocate(interp_handle%ii%pole_quad_lon)
if (allocated(interp_handle%ii%pole_quad_lat))  deallocate(interp_handle%ii%pole_quad_lat)
if (allocated(interp_handle%ii%pole_position)) deallocate(interp_handle%ii%pole_position)
interp_handle%ii%num_pole_quads = 0

if (allocated(interp_handle%opt%grid_mask)) deallocate(interp_handle%opt%grid_mask)
interp_handle%opt%uses_mask = .false.

interp_handle%opt%cell_relative = QUAD_LOCATED_UNKNOWN

end subroutine finalize_quad_interp

!------------------------------------------------------------

subroutine set_reg_quad_coords(interp_handle, lon_start, lon_delta, &
                                              lat_start, lat_delta)

type(quad_interp_handle), intent(inout) :: interp_handle
real(r8),                 intent(in)    :: lon_start, lon_delta
real(r8),                 intent(in)    :: lat_start, lat_delta

interp_handle%rr%lon_start = lon_start
interp_handle%rr%lon_delta = lon_delta
interp_handle%rr%lat_start = lat_start
interp_handle%rr%lat_delta = lat_delta

if (lon_delta == 0.0_r8 .or. lat_delta == 0.0_r8) then
   write(string1, *) 'neither lon_delta nor lat_delta can equal 0'
   write(string2, *) 'lon_delta: ', lon_delta, ' lat_delta: ', lat_delta
   call error_handler(E_ERR, 'set_quad_coords', string1, &
                      source, revision, revdate, text2=string2)
endif

end subroutine set_reg_quad_coords

!------------------------------------------------------------

subroutine set_irregspaced_quad_coords(interp_handle, lons, lats)

type(quad_interp_handle), intent(inout) :: interp_handle
real(r8),                 intent(in)    :: lons(:)
real(r8),                 intent(in)    :: lats(:)

if (size(lons) /= interp_handle%nlon) then
   write(string1, *) 'longitude count in handle: ', interp_handle%nlon, &
                       ' must match length of 1D lons array: ', size(lons)
   call error_handler(E_ERR, 'set_irregspaced_quad_coords', string1, &
                      source, revision, revdate)
endif

if (size(lats) /= interp_handle%nlat) then
   write(string1, *) 'latitude count in handle: ', interp_handle%nlat, &
                       ' must match length of 1D lats array: ', size(lats)
   call error_handler(E_ERR, 'set_irregspaced_quad_coords', string1, &
                      source, revision, revdate)
endif

! lons and lats are declared intent(in).  any code that just needs to
! test values can use them.  any code that is going to modify values
! has to use the xxx_1D arrays in the structures.

interp_handle%ir%lons_1D(:) = lons
interp_handle%ir%lats_1D(:) = lats

! inverted order for latitudes?
if (lats(1) > lats(interp_handle%nlat)) then
   interp_handle%opt%north_to_south = .true.
endif

! -180 to 180 instead of 0 to 360?  add 360, which makes all
! the values valid (we require longitudes to be between 0 and 360)
! but it also makes a partially regular grid start at 180, go up
! to 360, then back to 0, then up to 180.  set the 'spans 0' flag.
if (any(lons < 0.0_r8)) then
  where(interp_handle%ir%lons_1D < 0.0_r8) &
     interp_handle%ir%lons_1D = interp_handle%ir%lons_1D + 360.0_r8
     interp_handle%opt%spans_lon_zero = .true. 
endif

! validate ranges 
if (any(interp_handle%ir%lats_1D < -90.0_r8) .or. any(interp_handle%ir%lats_1D > 90.0_r8)) then
   write(string1, *) 'latitude values must be between -90 and 90.', &
                       ' out of range values found in latitude array. '
   write(string2, *) 'min, max values: ', minval(interp_handle%ir%lats_1D), &
                                          maxval(interp_handle%ir%lats_1D)
   call error_handler(E_ERR, 'set_irregspaced_quad_coords', string1, &
                      source, revision, revdate, text2=string2)
endif

if (any(interp_handle%ir%lons_1D < 0.0_r8) .or. any(interp_handle%ir%lons_1D > 360.0_r8)) then
   write(string1, *) 'longitude values must be between 0 and 360, or -180 and 180.', &
                       ' out of range values found in longitude array. '
   write(string2, *) 'min, max values: ', minval(interp_handle%ir%lons_1D), &
                                          maxval(interp_handle%ir%lons_1D)
   call error_handler(E_ERR, 'set_irregspaced_quad_coords', string1, &
                      source, revision, revdate, text2=string2)
endif

!>@todo FIXME i would like to put something like this to check
!>for degenerate grids, but i don't know how to avoid throwing
!>an error at the poles, for example.  i'm leaving this here
!>but commented out to remind me to try to add some way of 
!>catching bad values at init time.
!do i=1, nlons-1
!   lon_delta = interp_handle%ir%lons_1d(i+1) - interp_handle%ir%lons_1d(i)
!   if (lon_delta == 0.0_r8) then
!      write(string1, *) 'no lon_deltas can equal 0'
!      write(string2, *) 'i, lons_1d(i), lons_1d(i+1): ', i, lons_1d(i), lons_1d(i+1)
!      call error_handler(E_ERR, 'set_quad_coords', string1, &
!                         source, revision, revdate, text2=string2)
!   endif
!enddo
!do j=1, nlats-1
!   lat_delta = interp_handle%ir%lats_1d(j+1) - interp_handle%ir%lats_1d(j)
!   if (lat_delta == 0.0_r8) then
!      write(string1, *) 'no lat_deltas can equal 0'
!      wrjte(string2, *) 'j, lats_1d(j), lats_1d(j+1): ', j, lats_1d(j), lats_1d(j+1)
!      call error_handler(E_ERR, 'set_quad_coords', string1, &
!                         source, revision, revdate, text2=string2)
!   endif
!enddo

end subroutine set_irregspaced_quad_coords

!------------------------------------------------------------
!> Set the 2D longitude and latitude arrays for a fully irregular grid
!> and build the search structures.
!>
!> mask is optional.  NOTE the polarity: mask(i,j) = .true. means the point
!> is INVALID (e.g. land, or missing coordinates).  Any quad with an
!> invalid corner is left out of the search.

subroutine set_irreg_quad_coords(interp_handle, lons, lats, mask)

type(quad_interp_handle), intent(inout) :: interp_handle
real(r8),                 intent(in)    :: lons(:,:)
real(r8),                 intent(in)    :: lats(:,:)
logical, optional,        intent(in)    :: mask(:,:)

integer :: gridsize(2)

gridsize = shape(lons)
call shapecheck(interp_handle, gridsize, 'longitude')

gridsize = shape(lats)
call shapecheck(interp_handle, gridsize, 'latitude')

interp_handle%ii%lons_2D(:,:) = lons(:,:)
interp_handle%ii%lats_2D(:,:) = lats(:,:)

if (present(mask)) then
   interp_handle%opt%uses_mask = .true.
   gridsize = shape(mask)
   call shapecheck(interp_handle, gridsize, 'mask')

   allocate(interp_handle%opt%grid_mask(gridsize(1), gridsize(2)))
   interp_handle%opt%grid_mask(:,:) = mask(:,:)
endif

! Initialize the interpolation routines
call init_irreg_interp(interp_handle)

end subroutine set_irreg_quad_coords

!------------------------------------------------------------

subroutine shapecheck(h, gridsize, name)

type(quad_interp_handle), intent(in) :: h
integer,                  intent(in) :: gridsize(2)
character(len=*),         intent(in) :: name

if (gridsize(1) /= h%nlon .or. gridsize(2) /= h%nlat) then
   write(string1, *) 'longitude/latitude counts in handle: ', h%nlon, h%nlat, &
                       ' must match shape of 2D '//trim(name)//' array: ', gridsize
   call error_handler(E_ERR, 'shapecheck', string1, source, revision, revdate)
endif

end subroutine shapecheck

!------------------------------------------------------------
!> Build the data structure for interpolation for an irregular quad grid.
!> Two-pass CSR build: pass 1 counts, prefix sum allocates exact flat lists,
!> pass 2 fills.  No 3-D temporary arrays, no max_reg_list_num cap.

subroutine init_irreg_interp(h)

type(quad_interp_handle), intent(inout) :: h

character(len=*), parameter :: routine = 'init_irreg_interp'

integer, allocatable :: fill_pos(:,:)

real(r8) :: u_c_lons(4), u_c_lats(4)
integer  :: i, j, nx, ny, nrx, nry, npole, pole_pos
integer  :: reg_lon_ind(2), reg_lat_ind(2), u_total
logical  :: cyclic
integer  :: xlim

! span?
cyclic = h%opt%spans_lon_zero
nx  = h%nlon
ny  = h%nlat
nrx = h%ii%num_reg_x
nry = h%ii%num_reg_y

! for a global grid, the initial values have already been set in
! the derived type.  otherwise, find the min/max of lons and lats.
if (.not. h%opt%global_grid) then
   h%ii%min_lon = minval(h%ii%lons_2d)
   h%ii%max_lon = maxval(h%ii%lons_2d)
   h%ii%lon_width = h%ii%max_lon - h%ii%min_lon  ! FIXME: wrap?

   if (h%ii%lon_width < 0) then
      if(h%opt%spans_lon_zero) then
         h%ii%lon_width = h%ii%lon_width + 360.0_r8
      else
         write(string1,*)'min_lon, max_lon, lon_width, spans_lon_zero: ', &
                    h%ii%min_lon, h%ii%max_lon, h%ii%lon_width, h%opt%spans_lon_zero
         call error_handler(E_ERR,routine,'regional grid with bad longitudes', &
                          source, revision, revdate, text2=string1)
      endif
   endif

   h%ii%min_lat = minval(h%ii%lats_2d)
   h%ii%max_lat = maxval(h%ii%lats_2d)
   h%ii%lat_width = h%ii%max_lat - h%ii%min_lat
endif

! Loop through each of the grid quads
if (cyclic) then
   xlim = nx
else
   xlim = nx - 1
endif

! ---------------------------------------------------------------
! Pole quads: if requested, record the quads that contain or touch
! a pole.  They are left out of the search lists built below.
! ---------------------------------------------------------------
h%ii%num_pole_quads = 0
if (h%opt%exclude_pole_quads) then
   npole = 0
   do i = 1, xlim
      do j = 1, ny - 1
         if (.not. valid_quad(h, i, j, u_c_lons, u_c_lats, pole_pos)) cycle
         if (pole_pos /= POLE_OUTSIDE_QUAD) npole = npole + 1
      enddo
   enddo

   allocate(h%ii%pole_quad_lon(npole), h%ii%pole_quad_lat(npole), h%ii%pole_position(npole))

   do i = 1, xlim
      do j = 1, ny - 1
         if (.not. valid_quad(h, i, j, u_c_lons, u_c_lats, pole_pos)) cycle
         if (pole_pos == POLE_OUTSIDE_QUAD) cycle
         h%ii%num_pole_quads = h%ii%num_pole_quads + 1
         h%ii%pole_quad_lon( h%ii%num_pole_quads) = i
         h%ii%pole_quad_lat( h%ii%num_pole_quads) = j
         h%ii%pole_position(h%ii%num_pole_quads) = pole_pos
         if (debug > 0) then
            write(string1,*)'pole quad (i, j, pole_pos): ', i, j, pole_pos
            call error_handler(E_MSG, routine, string1)
         endif
      enddo
   enddo

   write(string1,*)'number of pole quads excluded from the search = ', h%ii%num_pole_quads
   call error_handler(E_MSG, routine, string1)
endif

! ---------------------------------------------------------------
! PASS 1: count how many quads overlap each coarse box.
! No storage of quad indices — just increment grid_num.
! ---------------------------------------------------------------
h%ii%grid_num = 0

do i = 1, xlim
   ! There's no wraparound in y, one box less than grid boundaries
   do j = 1, ny - 1
      if (.not. searchable_quad(h, i, j, u_c_lons, u_c_lats, pole_pos)) cycle
      call reg_box_overlap(h, u_c_lons, u_c_lats, pole_pos == POLE_INSIDE_QUAD, &
                           reg_lon_ind, reg_lat_ind)
      call count_reg_overlaps(h%ii%grid_num, reg_lon_ind, reg_lat_ind, nrx, nry)
   enddo
enddo

write(string1,*)'two-pass: max candidates per coarse box = ', maxval(h%ii%grid_num)
call error_handler(E_MSG, routine, string1)
write(string1,*)'two-pass: min candidates per coarse box = ', minval(h%ii%grid_num)
call error_handler(E_MSG, routine, string1)
write(string1,*)'two-pass: empty coarse boxes = ', count(h%ii%grid_num == 0), ' of ', nrx*nry
call error_handler(E_MSG, routine, string1)

! ---------------------------------------------------------------
! Prefix sum: build grid_start from grid_num; get u_total.
! Iteration order matches the original (lon outer, lat inner).
! ---------------------------------------------------------------
u_total = 0
do i = 1, nrx
   do j = 1, nry
      h%ii%grid_start(i, j) = u_total + 1
      u_total = u_total + h%ii%grid_num(i, j)
   enddo
enddo

write(string1,*)'two-pass: total coarse-index entries = ', u_total
call error_handler(E_MSG, routine, string1)
write(string1,'(A,F6.1)')'two-pass: mean candidates per coarse box = ', &
   real(u_total, r8) / real(nrx*nry, r8)
call error_handler(E_MSG, routine, string1)
write(string1,*)'two-pass: boxes with >2x mean = ', &
   count(h%ii%grid_num > 2*(u_total/(nrx*nry))), ' of ', nrx*nry
call error_handler(E_MSG, routine, string1)

! Allocate exact-sized flat lists (no waste, no cap).
allocate(h%ii%grid_lon_list(u_total), h%ii%grid_lat_list(u_total))

! ---------------------------------------------------------------
! PASS 2: fill flat lists.
! fill_pos(i,j) is a cursor that starts at grid_start(i,j) and
! advances by 1 each time a quad is stored for box (i,j).
! ---------------------------------------------------------------
allocate(fill_pos(nrx, nry))
fill_pos = h%ii%grid_start

do i = 1, xlim
   do j = 1, ny - 1
      if (.not. searchable_quad(h, i, j, u_c_lons, u_c_lats, pole_pos)) cycle
      call reg_box_overlap(h, u_c_lons, u_c_lats, pole_pos == POLE_INSIDE_QUAD, &
                           reg_lon_ind, reg_lat_ind)
      call fill_reg_lists(fill_pos, h%ii%grid_lon_list, h%ii%grid_lat_list, &
                          reg_lon_ind, reg_lat_ind, nrx, nry, i, j)
   enddo
enddo

do i = 1, nrx
   do j = 1, nry
      if (fill_pos(i, j) /= h%ii%grid_start(i, j) + h%ii%grid_num(i, j)) then
         write(string1, *) 'CSR mismatch at coarse box (', i, ',', j, '): ', &
            'filled=', fill_pos(i,j) - h%ii%grid_start(i,j), &
            ' counted=', h%ii%grid_num(i,j)
         call error_handler(E_ERR, routine, &
            'CSR invariant broken: pass 2 fill count /= pass 1 count', &
             source, text2=string1)
      endif
   enddo
enddo

deallocate(fill_pos)

end subroutine init_irreg_interp

!------------------------------------------------------------
!> Returns .true. if quad (i,j) has all corners valid (not masked) and
!> its corner locations can be found.  Also returns the corner lons/lats
!> and where a pole is relative to the quad (POLE_OUTSIDE_QUAD,
!> POLE_ON_QUAD_EDGE or POLE_INSIDE_QUAD).

function valid_quad(h, i, j, x_corners, y_corners, pole_pos)

type(quad_interp_handle), intent(in)  :: h
integer,                  intent(in)  :: i, j
real(r8),                 intent(out) :: x_corners(4), y_corners(4)
integer,                  intent(out) :: pole_pos
logical                               :: valid_quad

integer :: istatus

valid_quad = .false.
pole_pos = POLE_OUTSIDE_QUAD

if (.not. all_corners_valid(h%opt, i, j, h%nlon)) return

call get_quad_corners(h%ii%lons_2d, i, j, h%opt%spans_lon_zero, h%opt%pole_wrap, &
                      h%nlon, h%nlat, x_corners, istatus)
if (istatus /= 0) return
call get_quad_corners(h%ii%lats_2d, i, j, h%opt%spans_lon_zero, h%opt%pole_wrap, &
                      h%nlon, h%nlat, y_corners, istatus)
if (istatus /= 0) return

pole_pos = classify_pole_quad(x_corners, y_corners)
valid_quad = .true.

end function valid_quad

!------------------------------------------------------------
!> Returns .true. if quad (i,j) goes in the search lists: it must be valid,
!> and not a pole quad if the handle excludes pole quads.
!> Used by both passes of init_irreg_interp so they always agree.

function searchable_quad(h, i, j, x_corners, y_corners, pole_pos)

type(quad_interp_handle), intent(in)  :: h
integer,                  intent(in)  :: i, j
real(r8),                 intent(out) :: x_corners(4), y_corners(4)
integer,                  intent(out) :: pole_pos
logical                               :: searchable_quad

searchable_quad = valid_quad(h, i, j, x_corners, y_corners, pole_pos)
if (.not. searchable_quad) return

if (h%opt%exclude_pole_quads .and. pole_pos /= POLE_OUTSIDE_QUAD) searchable_quad = .false.

end function searchable_quad

!------------------------------------------------------------
!> Returns where a geographic pole is relative to a quad.
!>
!> POLE_ON_QUAD_EDGE: a pole is on the boundary of the quad: either a corner
!>                    is at the pole (latitude within POLE_EDGE_TOLERANCE of
!>                    +/-90), or two adjacent corners are (within
!>                    POLE_EDGE_TOLERANCE) 180 degrees apart in longitude,
!>                    so that side passes over a pole.
!> POLE_INSIDE_QUAD:  going around the corners the longitude changes by a
!>                    full turn (winding number not zero), so a pole is
!>                    inside the quad.
!> POLE_OUTSIDE_QUAD: otherwise.
!>
!> The corner-at-pole check comes first: the longitude of a node at the pole
!> is arbitrary, so the longitude tests below are meaningless for that quad.

function classify_pole_quad(x_corners, y_corners)

real(r8), intent(in) :: x_corners(4)   ! corner longitudes
real(r8), intent(in) :: y_corners(4)   ! corner latitudes
integer              :: classify_pole_quad

integer  :: i, ip1
real(r8) :: dlon, winding

classify_pole_quad = POLE_OUTSIDE_QUAD
winding = 0.0_r8

if (any(abs(y_corners) >= 90.0_r8 - POLE_EDGE_TOLERANCE)) then
   classify_pole_quad = POLE_ON_QUAD_EDGE
   return
endif

do i = 1, 4
   ip1 = mod(i, 4) + 1
   dlon = lon_dist(x_corners(i), x_corners(ip1))
   if (abs(dlon) >= 180.0_r8 - POLE_EDGE_TOLERANCE) then
      classify_pole_quad = POLE_ON_QUAD_EDGE
      return
   endif
   winding = winding + dlon
enddo

if (abs(winding) > 180.0_r8) classify_pole_quad = POLE_INSIDE_QUAD

end function classify_pole_quad

!------------------------------------------------------------
!> For a location that was not found in any searchable quad, check the
!> pole quads.  Returns QUAD_STATUS_POLE_EDGE or QUAD_STATUS_POLE_INTERIOR
!> if the location is inside one of them, otherwise 1 (not found).

function pole_quad_status(h, lon, lat)

type(quad_interp_handle), intent(in) :: h
real(r8),                 intent(in) :: lon, lat
integer                              :: pole_quad_status

integer  :: k
real(r8) :: x_corners(4), y_corners(4)
integer  :: pole_pos

pole_quad_status = 1

do k = 1, h%ii%num_pole_quads
   if (.not. valid_quad(h, h%ii%pole_quad_lon(k), h%ii%pole_quad_lat(k), &
                        x_corners, y_corners, pole_pos)) cycle

   if (in_pole_quad(lon, lat, x_corners, y_corners)) then
      if (h%ii%pole_position(k) == POLE_INSIDE_QUAD) then
         pole_quad_status = QUAD_STATUS_POLE_INTERIOR
      else
         pole_quad_status = QUAD_STATUS_POLE_EDGE
      endif
      return
   endif
enddo

end function pole_quad_status

!------------------------------------------------------------
!> Point-in-quad test that works for quads containing or touching a pole.
!> Projects the corners and the location onto a polar stereographic plane
!> centered on the pole nearest the quad, then uses a 2D crossing-number
!> test with straight sides between the projected corners.

function in_pole_quad(lon, lat, x_corners, y_corners)

real(r8), intent(in) :: lon, lat, x_corners(4), y_corners(4)
logical              :: in_pole_quad

real(r8) :: hemi, px(4), py(4), x0, y0
integer  :: i, j

in_pole_quad = .false.

! +1 north pole, -1 south pole
hemi = sign(1.0_r8, sum(y_corners))

! location in the other hemisphere cannot be in this quad
if (lat * hemi < 0.0_r8) return

call polar_stereographic(lon, lat, hemi, x0, y0)
do i = 1, 4
   call polar_stereographic(x_corners(i), y_corners(i), hemi, px(i), py(i))
enddo

j = 4
do i = 1, 4
   if ((py(i) > y0) .neqv. (py(j) > y0)) then
      if (x0 < (px(j) - px(i)) * (y0 - py(i)) / (py(j) - py(i)) + px(i)) &
         in_pole_quad = .not. in_pole_quad
   endif
   j = i
enddo

end function in_pole_quad

!------------------------------------------------------------
!> Polar stereographic projection (unit sphere) of a lon/lat in degrees,
!> centered on the north pole (hemi = 1) or south pole (hemi = -1).

subroutine polar_stereographic(lon, lat, hemi, x, y)

real(r8), intent(in)  :: lon, lat, hemi
real(r8), intent(out) :: x, y

real(r8) :: r

! distance from the pole, mapped to the plane
r = tan(0.5_r8 * (90.0_r8 - hemi * lat) * deg2rad)
x = r * cos(lon * deg2rad)
y = r * sin(lon * deg2rad)

end subroutine polar_stereographic

!------------------------------------------------------------
!>@todo FIXME if i'm doing this right, we shouldn't have
!> to have this routine or the next one.

subroutine get_quad_grid_size(interp_handle, nlon, nlat)

type(quad_interp_handle), intent(in)  :: interp_handle
integer,                  intent(out) :: nlon, nlat

nlon = interp_handle%nlon
nlat = interp_handle%nlat

end subroutine get_quad_grid_size

!------------------------------------------------------------

function get_quad_global(interp_handle)

type(quad_interp_handle), intent(in)  :: interp_handle
logical                               :: get_quad_global

get_quad_global = interp_handle%opt%global_grid

end function get_quad_global

!------------------------------------------------------------
!> Given a longitude and latitude in degrees returns the index of the regular
!> lon-lat box that contains the point.  if this a global grid it cannot fail.
!> if this is a regional grid, the given (lon,lat) might be outside of the region.
!> if istatus=0, good return.  istatus=1 bad box numbers.

subroutine get_reg_box_indices(h, lon, lat, x_ind, y_ind, istatus)

type(quad_interp_handle), intent(in)  :: h
real(r8),                 intent(in)  :: lon, lat
integer,                  intent(out) :: x_ind, y_ind
integer,                  intent(out) :: istatus

istatus = 0

call get_reg_lon_box(h, lon, x_ind)
call get_reg_lat_box(h, lat, y_ind)

if ( (.not. get_quad_global(h)) .and. &
     (x_ind < 1 .or. x_ind > h%ii%num_reg_x .or. &
      y_ind < 1 .or. y_ind > h%ii%num_reg_y)) then
      istatus = 1
endif

end subroutine get_reg_box_indices

!------------------------------------------------------------
!> Determine which regular longitude box contains the longitude of interest

subroutine get_reg_lon_box(h, lon, x_ind)

type(quad_interp_handle), intent(in)  :: h
real(r8),                 intent(in)  :: lon
integer,                  intent(out) :: x_ind

x_ind = int(h%ii%num_reg_x * (lon - h%ii%min_lon) / h%ii%lon_width) + 1
!print *, 'get_reg_lon_box: ', h%ii%num_reg_x, lon, h%ii%min_lon, h%ii%lon_width, ((lon - h%ii%min_lon) / h%ii%lon_width), x_ind

! Watch out for exactly at top; assume all lats and lons in legal range
if(lon == h%ii%max_lon) x_ind = h%ii%num_reg_x

end subroutine get_reg_lon_box

!------------------------------------------------------------
!> Determine which regular latitude box contains the latitude of interest

subroutine get_reg_lat_box(h, lat, y_ind)

type(quad_interp_handle), intent(in)  :: h
real(r8),                 intent(in)  :: lat
integer,                  intent(out) :: y_ind

y_ind = int(h%ii%num_reg_y * (lat - h%ii%min_lat) / h%ii%lat_width) + 1
!print *, 'get_reg_lat_box: ', h%ii%num_reg_y, lat, h%ii%min_lat, h%ii%lat_width, ((lat - h%ii%min_lat) / h%ii%lat_width), y_ind

! Watch out for exactly at top; assume all lats and lons in legal range
if(lat == h%ii%max_lat)  y_ind = h%ii%num_reg_y

end subroutine get_reg_lat_box

!------------------------------------------------------------
!> Find a set of regular lat lon boxes that covers all of the area covered by
!> a distorted grid quad whose corners are given by the dimension four x_corners
!> and y_corners arrays.

subroutine reg_box_overlap(h, x_corners, y_corners, is_pole, &
                           reg_lon_ind, reg_lat_ind)

type(quad_interp_handle), intent(in) :: h
real(r8),                 intent(in)  :: x_corners(4), y_corners(4)
logical,                  intent(in)  :: is_pole
integer,                  intent(out) :: reg_lon_ind(2), reg_lat_ind(2)

! The two dimensional arrays reg_lon_ind and reg_lat_ind
! return the first and last indices of the regular boxes in latitude and
! longitude respectively. These indices may wraparound for reg_lon_ind.
! A special computation is needed for a dipole quad that has the true north
! pole in its interior. The logical is_pole is set to true if this is the case.
! This can only happen for the t grid.  If the longitude boxes overlap 0
! degrees, the indices returned are adjusted by adding the total number of
! boxes to the second index (e.g. the indices might be 88 and 93 for a case
! with 90 longitude boxes).

real(r8) :: lat_min, lat_max, lon_min, lon_max
integer  :: i, nrx, nry

nrx = h%ii%num_reg_x
nry = h%ii%num_reg_y

!  A quad containing the pole is fundamentally different
if(is_pole) then
   ! Need all longitude boxes
   reg_lon_ind(1) = 1
   reg_lon_ind(2) = nrx
   if (sum(y_corners) >= 0.0_r8) then
      ! North pole: cover from lowest latitude to top box
      lat_min = minval(y_corners)
      call get_reg_lat_box(h, lat_min, reg_lat_ind(1))
      reg_lat_ind(2) = nry
   else
      ! South pole: cover from bottom box to highest latitude
      lat_max = maxval(y_corners)
      reg_lat_ind(1) = 1
      call get_reg_lat_box(h, lat_max, reg_lat_ind(2))
   endif
else
   ! All other quads do not contain pole (pole could be on edge but no problem)
   ! This is specific to the dipole POP grids that do not go to the south pole
   ! Finding the range of latitudes is cake
   lat_min = minval(y_corners)
   lat_max = maxval(y_corners)

   ! Figure out the indices of the regular boxes for min and max lats
   call get_reg_lat_box(h, lat_min, reg_lat_ind(1))
   call get_reg_lat_box(h, lat_max, reg_lat_ind(2))

   ! Lons are much trickier. Need to make sure to wraparound the
   ! right way. There is no guarantee on direction of lons in the
   ! high latitude dipole rows.
   ! All longitudes for non-pole rows have to be within 180 degrees
   ! of one another.
   lon_min = minval(x_corners)
   lon_max = maxval(x_corners)
   if((lon_max - lon_min) > 180.0_r8) then
      ! If the max longitude value is more than 180
      ! degrees larger than the min, then there must be wraparound.
      ! Then, find the smallest value > 180 and the largest < 180 to get range.
      lon_min = 360.0_r8
      lon_max =   0.0_r8
      do i=1, 4
         if(x_corners(i) > 180.0_r8 .and. x_corners(i) < lon_min) lon_min = x_corners(i)
         if(x_corners(i) < 180.0_r8 .and. x_corners(i) > lon_max) lon_max = x_corners(i)
      enddo
   endif

   ! Get the indices for the extreme longitudes
   call get_reg_lon_box(h, lon_min, reg_lon_ind(1))
   call get_reg_lon_box(h, lon_max, reg_lon_ind(2))

   ! Watch for wraparound again; make sure that second index is greater than first
   if(reg_lon_ind(2) < reg_lon_ind(1)) reg_lon_ind(2) = reg_lon_ind(2) + nrx
endif

end subroutine reg_box_overlap

!------------------------------------------------------------
!> Grabs the corners for a given quadrilateral from the global array of lower
!> right corners. Note that corners go counterclockwise around the quad.

subroutine get_quad_corners(x, i, j, cyclic, pole, nx, ny, corners, istatus)

real(r8), intent(in)  :: x(:, :)
integer,  intent(in)  :: i, j
logical,  intent(in)  :: cyclic, pole
integer,  intent(in)  :: nx, ny
real(r8), intent(out) :: corners(4)
integer,  intent(out) :: istatus

integer :: ip1, jp1

! for global grids have to worry about wrapping.
! for regional grids you might be at the grid edge.
istatus = 1
corners(:) = MISSING_R8

! find the other indices for this quad, respecting cyclic and pole settings.
call quad_index_neighbors(i, j, nx, ny, cyclic, pole, ip1, jp1)
if (ip1 < 0 .or. jp1 < 0) then
   istatus = -1
   return
endif

corners(1) = x(i,   j  )
corners(2) = x(ip1, j  )
corners(3) = x(ip1, jp1)
corners(4) = x(i,   jp1)

istatus = 0

end subroutine get_quad_corners

!-----------------------------------------------------------------------
!> given lon/lat indices, add one to lon and lat.
!> check for wraparound in lon, and pole for lat.

subroutine quad_index_neighbors(lon_index, lat_index, nx, ny, cyclic, pole, &
                                next_lon, next_lat)
integer, intent(in)  :: lon_index
integer, intent(in)  :: lat_index
integer, intent(in)  :: nx, ny
logical, intent(in)  :: cyclic, pole
integer, intent(out) :: next_lon
integer, intent(out) :: next_lat

! if cyclic, wrap back to 1
next_lon = lon_index+1
if (next_lon > nx) then
   if (cyclic) then
      next_lon = 1
   else
      ! FIXME: is this expected for a regional grid?
      ! or have we already bounds checked the edges?
      write(string1, *) ' next_lon > nx and not cyclic', &
                          lon_index, lat_index, cyclic, nx, next_lon
      call error_handler(E_MSG, 'quad_index_neighbors', string1)
      next_lon = -1
   endif
endif

! if over poles, subtract one to continue down the other side
next_lat = lat_index+1
if (next_lat > ny) then
   if (pole) then
      next_lat = ny - 1
   else
      ! FIXME: is this expected for a regional grid?
      ! or have we already bounds checked the edges?
      write(string1, *) ' next_lat > ny and not polar', &
                          lon_index, lat_index, pole, ny, next_lat
      call error_handler(E_MSG, 'quad_index_neighbors', string1)
      next_lat = -1
   endif
endif

end subroutine quad_index_neighbors


!------------------------------------------------------------
!> Pass 1 of the two-pass CSR build.
!> For each coarse box overlapped by the quad with corners described by
!> reg_lon_ind / reg_lat_ind, increment grid_num by 1.
!> No storage of quad indices, no cap on list size.

subroutine count_reg_overlaps(grid_num, reg_lon_ind, reg_lat_ind, nrx, nry)

integer, intent(inout) :: grid_num(:, :)
integer, intent(inout) :: reg_lon_ind(2)
integer, intent(inout) :: reg_lat_ind(2)
integer, intent(in)    :: nrx, nry

integer :: ind_x, index_x, ind_y, index_y

! Handle longitude wraparound: ensure second index >= first.
if(reg_lon_ind(2) < reg_lon_ind(1)) reg_lon_ind(2) = reg_lon_ind(2) + nrx

do ind_x = reg_lon_ind(1), reg_lon_ind(2)
   index_x = ind_x
   if(index_x > nrx) index_x = index_x - nrx
   do ind_y = reg_lat_ind(1), reg_lat_ind(2)
      index_y = ind_y
      if(index_y > nry) index_y = index_y - nry

      if ((index_x < 1 .or. index_x > nrx) .or. (index_y < 1 .or. index_y > nry)) then
         string1 = 'unable to find right box'
         write(string2,*) 'index_x may be out-of-range: ', 1, index_x, nrx
         write(string3,*) 'index_y may be out-of-range: ', 1, index_y, nry
         call error_handler(E_ERR,'count_reg_overlaps',string1, &
                 source, revision, revdate, text2=string2, text3=string3)
      endif

      grid_num(index_x, index_y) = grid_num(index_x, index_y) + 1
   enddo
enddo

end subroutine count_reg_overlaps

!------------------------------------------------------------
!> Pass 2 of the two-pass CSR build.
!> For each coarse box overlapped by quad (grid_lon_index, grid_lat_index),
!> write the quad's i/j into the flat lists at fill_pos(ix,iy) and advance
!> the cursor.  fill_pos must be initialised to grid_start before the pass.

subroutine fill_reg_lists(fill_pos, grid_lon_list, grid_lat_list, &
                          reg_lon_ind, reg_lat_ind, nrx, nry, &
                          grid_lon_index, grid_lat_index)

integer, intent(inout) :: fill_pos(:, :)
integer, intent(inout) :: grid_lon_list(:)
integer, intent(inout) :: grid_lat_list(:)
integer, intent(inout) :: reg_lon_ind(2)
integer, intent(inout) :: reg_lat_ind(2)
integer, intent(in)    :: nrx, nry
integer, intent(in)    :: grid_lon_index, grid_lat_index

integer :: ind_x, index_x, ind_y, index_y, pos

! Handle longitude wraparound: ensure second index >= first.
if(reg_lon_ind(2) < reg_lon_ind(1)) reg_lon_ind(2) = reg_lon_ind(2) + nrx

do ind_x = reg_lon_ind(1), reg_lon_ind(2)
   index_x = ind_x
   if(index_x > nrx) index_x = index_x - nrx
   do ind_y = reg_lat_ind(1), reg_lat_ind(2)
      index_y = ind_y
      if(index_y > nry) index_y = index_y - nry
      pos = fill_pos(index_x, index_y)
      grid_lon_list(pos) = grid_lon_index
      grid_lat_list(pos) = grid_lat_index
      fill_pos(index_x, index_y) = pos + 1
   enddo
enddo

end subroutine fill_reg_lists

!------------------------------------------------------------------
!> Subroutine to locate the given lon lat location and return the
!> longitude/latitude indices for the 4 corners.  This routine is
!> for irregular grids only.
!>
!> Two different types of grids are used here. The irregular grid
!> regions are referred to as quads (short for quadrilateral).
!> The lon/lat regular grid regions are called boxes.
!> All grids are referenced by the index of the lower left corner
!> of the quad or box.
!>

subroutine quad_lon_lat_locate_ii(interp_handle, lon, lat, &
                                  four_lon_indices, four_lat_indices, istatus)
type(quad_interp_handle), intent(in)  :: interp_handle
real(r8),                 intent(in)  :: lon, lat
integer,                  intent(out) :: four_lon_indices(4), four_lat_indices(4)
integer,                  intent(out) :: istatus

! Local storage
integer  :: num_inds, start_ind
integer  :: x_ind, y_ind, nx, ny
integer  :: lon_bot, lat_bot, lon_top, lat_top
logical  :: cyclic, pole
real(r8) :: x_corners(4), y_corners(4)

character(len=*), parameter :: routine = 'quad_lon_lat_locate:quad_lon_lat_locate_ii'

! Succesful return has istatus of 0
istatus = 0

! shorter var names for ease in reading the code
nx = interp_handle%nlon
ny = interp_handle%nlat
cyclic = interp_handle%opt%spans_lon_zero
pole   = interp_handle%opt%pole_wrap

select case (interp_handle%grid_type)

 case (GRID_QUAD_FULLY_IRREGULAR)
   ! Figure out which of the regular grid boxes this is in
   call get_reg_box_indices(interp_handle, lon, lat, x_ind, y_ind, istatus)
   if (istatus /= 0) return

   num_inds =  interp_handle%ii%grid_num  (x_ind, y_ind)
   start_ind = interp_handle%ii%grid_start(x_ind, y_ind)

   if(num_inds == 0) then
      ! No quads overlapping this coarse box
      istatus = 1
   else
      ! Search the list of quads to see if (lon, lat) is in one
      call get_grid_quad(lon, lat, interp_handle%ii%lons_2d, interp_handle%ii%lats_2d, &
                         num_inds, start_ind, interp_handle%ii%grid_lon_list, &
                         interp_handle%ii%grid_lat_list, cyclic, pole, nx, ny, &
                         lon_bot, lat_bot, istatus)
      if (debug > 10) print *, 'get_grid_quad returns lon/lat bot: ', lon_bot, lat_bot
   endif

   ! Not found: is it in one of the pole quads left out of the search?
   if (istatus == 1 .and. interp_handle%ii%num_pole_quads > 0) &
      istatus = pole_quad_status(interp_handle, lon, lat)

   if (istatus /= 0) return

   ! Getting corners for accurate interpolation
   call get_quad_corners(interp_handle%ii%lons_2d, lon_bot, lat_bot, cyclic, pole, &
                         nx, ny, x_corners, istatus)
   if (debug > 10) print *, 'get_quad_corners returns x_corners: ', x_corners
   if (istatus /= 0) return
   call get_quad_corners(interp_handle%ii%lats_2d, lon_bot, lat_bot, cyclic, pole, &
                         nx, ny, y_corners, istatus)
   if (debug > 10) print *, 'get_quad_corners returns y_corners: ', y_corners
   if (istatus /= 0) return

   ! this test shouldn't be needed
   if ( .not. all_corners_valid(interp_handle%opt, lon_bot, lat_bot, nx)) then
      string1 = 'got into a quad where at least one of the corners is not valid. should not happen'
      write(string2,*) 'lon/lat bot, nx, lon/lat', lon_bot, lat_bot, nx, lon, lat
      call error_handler(E_ERR, routine, string1, &
                         source, revision, revdate, text2=string2)
   endif

 case (GRID_QUAD_IRREG_SPACED_REGULAR, GRID_QUAD_FULLY_REGULAR)
   string1 = 'this version of the call only work on fully irregular grids'
   call error_handler(E_ERR, routine, string1, source, revision, revdate)

 case default
   call error_handler(E_ERR, routine, 'unrecognized grid type', &
                      source, revision, revdate)
end select

call quad_index_neighbors(lon_bot, lat_bot, nx, ny, cyclic, pole, &
                          lon_top, lat_top)

if (lon_top < 0 .or. lat_top < 0) then
   istatus = 2
   return
endif

!! Find the indices to get the values for interpolating
!lat_top = lat_bot + 1
!if(lat_top > ny) then
!   istatus = 2
!   return
!endif
!
!! Watch for wraparound in longitude
!lon_top = lon_bot + 1
!if(lon_top > nx) then
!   if (cyclic) then
!      lon_top = 1
!   else
!      istatus = 2
!      return
!   endif
!endif

! the 4 return values set here are:  lon_bot, lat_bot, lon_top, lat_top
four_lon_indices(1) = lon_bot
four_lon_indices(2) = lon_top
four_lon_indices(3) = lon_top
four_lon_indices(4) = lon_bot

four_lat_indices(1) = lat_bot
four_lat_indices(2) = lat_bot
four_lat_indices(3) = lat_top
four_lat_indices(4) = lat_top

end subroutine quad_lon_lat_locate_ii

!------------------------------------------------------------------
!> Subroutine to interpolate to a lon lat location given the state vector
!> for that level, x. This works just on one horizontal slice.
!> This routine works for either the dipole or a regular lat-lon grid.
!> Successful interpolation returns istatus=0.

!>@todo FIXME should this still return lon_fract, lat_fract?
!>(thinking yes)
subroutine quad_lon_lat_locate_ir(interp_handle, lon, lat, &
                four_lons, four_lats, lon_fract, lat_fract, istatus)

type(quad_interp_handle), intent(in)  :: interp_handle
real(r8),                 intent(in)  :: lon, lat
integer,                  intent(out) :: four_lons(4), four_lats(4)
real(r8),                 intent(out) :: lon_fract, lat_fract
integer,                  intent(out) :: istatus

! Local storage
integer  :: nx, ny
logical  :: cyclic
integer  :: lon_bot, lat_bot, lon_top, lat_top

character(len=*), parameter :: routine = 'quad_lon_lat_locate:quad_lon_lat_locate_ir'

! Succesful return has istatus of 0
istatus = 0

! shorter var names for ease in reading the code
nx = interp_handle%nlon
ny = interp_handle%nlat
cyclic = interp_handle%opt%spans_lon_zero

select case (interp_handle%grid_type)

 case (GRID_QUAD_FULLY_IRREGULAR)
   string1 = 'this version of the call only work on partially or fully regular grids'
   call error_handler(E_ERR, routine, string1, source, revision, revdate)

 case (GRID_QUAD_IRREG_SPACED_REGULAR)
   ! This is an irregular grid (irregular == spacing; still completely orthogonal)
   call get_semireg_box(lon, lat, nx, ny, &
         interp_handle%ir%lons_1d, interp_handle%ir%lats_1d, &
         interp_handle%opt%north_to_south, &
         lon_bot, lat_bot, lon_fract, lat_fract, istatus)

 case (GRID_QUAD_FULLY_REGULAR)
   ! evenly spaced and orthogonal
   call get_reg_box(lon, lat, nx, ny, &
         interp_handle%rr%lon_start, interp_handle%rr%lat_start, &
         interp_handle%rr%lon_delta, interp_handle%rr%lat_delta, &
         lon_bot, lat_bot, lon_fract, lat_fract, istatus)

 case default
   call error_handler(E_ERR, routine, 'unrecognized grid type', &
                      source, revision, revdate)
end select

if (istatus /= 0) return

! Find the indices to get the values for interpolating
lat_top = lat_bot + 1
if(lat_top > ny) then
   istatus = 2
   return
endif

! Watch for wraparound in longitude
lon_top = lon_bot + 1
if(lon_top > nx) then
   if (cyclic) then
      lon_top = 1
   else
      istatus = 2
      return
   endif
endif

! the 6 values set so far in this routine are:
!    lon_bot, lat_bot, lon_top, lat_top, lon_fract, lat_fract
!
! now fill arrays so they are easy to process in the calling
! code in the right order, which is counterclockwise around the quad:
!
!  (lon_bot, lat_bot), (lon_top, lat_bot), (lon_top, lat_top), (lon_bot, lat_top)

four_lons(1) = lon_bot
four_lons(2) = lon_top
four_lons(3) = lon_top
four_lons(4) = lon_bot

four_lats(1) = lat_bot
four_lats(2) = lat_bot
four_lats(3) = lat_top
four_lats(4) = lat_top

end subroutine quad_lon_lat_locate_ir

!------------------------------------------------------------
!> Given a longitude and latitude of a point (lon and lat) and the
!> longitudes and latitudes of the lower left corner of the regular grid
!> boxes, gets the indices of the grid box that contains the point and
!> the fractions along each direction for interpolation.

subroutine get_irreg_box(lon, lat, nx, ny, lon_array, lat_array, cyclic, &
                         found_x, found_y, lon_fract, lat_fract, istatus)

real(r8),  intent(in)  :: lon, lat
integer,   intent(in)  :: nx, ny
real(r8),  intent(in)  :: lon_array(nx, ny), lat_array(nx, ny)
logical,   intent(in)  :: cyclic
real(r8),  intent(out) :: lon_fract, lat_fract
integer,   intent(out) :: found_x, found_y, istatus

! Local storage
integer  :: lat_status, lon_top, lat_top

! Succesful return has istatus of 0
istatus = 0

! Get latitude box boundaries and fraction
! lat_bounds() is called for both the fully irregular case and for
! the partially regular case.  for irreg, we don't need the options
! for covering the poles or inverted latitude arrays, so hardcode
! those to false.
call lat_bounds(lat, ny, lat_array(1,:), .false., .false., &
                found_y, lat_top, lat_fract, lat_status)

! Check for error on the latitude interpolation
if(lat_status /= 0) then
   istatus = 1
   return
endif

call lon_bounds(lon, nx, lon_array(1,:), cyclic, &
                found_x, lon_top, lon_fract, istatus)

end subroutine get_irreg_box

!------------------------------------------------------------
!> Given a longitude and latitude of a point (lon and lat) and the
!> start and deltas of the lons and lats, get the lower left indicies
!> of the grid box that contains the point and
!> the fractions along each direction for interpolation.

subroutine get_reg_box(lon, lat, nx, ny, lon_min, lat_min, lon_del, lat_del, &
                       found_x, found_y, lon_fract, lat_fract, istatus)

real(r8),   intent(in) :: lon, lat
integer,    intent(in) :: nx, ny
real(r8),   intent(in) :: lon_min, lat_min, lon_del, lat_del
integer,   intent(out) :: found_x, found_y
real(r8),  intent(out) :: lon_fract, lat_fract
integer,   intent(out) :: istatus

! Local storage
integer  :: lat_status, lon_top, lat_top, i
real(r8) :: lon_array(nx), lat_array(ny)

! Succesful return has istatus of 0
istatus = 0

!>@todo  FIXME: hack to get code running.  don't expand arrays - slow.
! search directly in a loop w/ deltas.
do i=1, nx
   lon_array(i) = lon_min + (i-1)*lon_del
enddo
do i=1, ny
   lat_array(i) = lat_min + (i-1)*lat_del
enddo

! Get latitude box boundaries
call lat_bounds(lat, ny, lat_array, .false., .false., &
                found_y, lat_top, lat_fract, lat_status)

! Check for error on the latitude interpolation
if(lat_status /= 0) then
   istatus = 1
   return
endif

! Find out what longitude box and fraction - FIXME: cyclic flag
call lon_bounds(lon, nx, lon_array, .true., found_x, lon_top, lon_fract, istatus)

end subroutine get_reg_box


!------------------------------------------------------------
!> Given a longitude and latitude array for irregular spaced,
!> orthogonal grids, get the lower left indices of the grid box
!> that contains the point and the fractions along each direction
!> for interpolation.

subroutine get_semireg_box(lon, lat, nx, ny, lon_array, lat_array, invert_lat, &
                           found_x, found_y, lon_fract, lat_fract, istatus)

real(r8),  intent(in)  :: lon, lat
integer,   intent(in)  :: nx, ny
real(r8),  intent(in)  :: lon_array(:), lat_array(:)
logical,   intent(in)  :: invert_lat
integer,   intent(out) :: found_x, found_y
real(r8),  intent(out) :: lon_fract, lat_fract
integer,   intent(out) :: istatus

! Local storage
integer  :: lat_status, lon_top, lat_top, i

! Succesful return has istatus of 0
istatus = 0

! Get latitude box boundaries
!>@todo FIXME check on the pole wrap and cyclic flags
call lat_bounds(lat, ny, lat_array, .false., invert_lat, &
                found_y, lat_top, lat_fract, lat_status)

! Check for error on the latitude interpolation
if(lat_status /= 0) then
   istatus = 1
   return
endif

! Find out what longitude box and fraction - FIXME: cyclic flag
call lon_bounds(lon, nx, lon_array, .true., found_x, lon_top, lon_fract, istatus)

end subroutine get_semireg_box

!------------------------------------------------------------
!> assumes longitudes can be described by a single 1D array.
!> Given a longitude lon, the array of longitudes for grid boundaries, and the
!> number of longitudes in the grid, returns the indices of the longitude
!> below and above the location longitude and the fraction of the distance
!> between. if 'cyclic=.true' the longitude wraps around for a global grid.
!> Algorithm fails for a silly grid that has only two longitudes separated by 180 degrees.

subroutine lon_bounds(lon, nlons, lon_array, cyclic, bot, top, fract, istatus)

real(r8),   intent(in)  :: lon
integer,    intent(in)  :: nlons
real(r8),   intent(in)  :: lon_array(nlons)
logical,    intent(in)  :: cyclic
integer,    intent(out) :: bot, top
real(r8),   intent(out) :: fract
integer,    intent(out) :: istatus

! Local storage
integer  :: i
real(r8) :: dist_bot, dist_top
logical  :: span ! FIXME: unneeded?

! Success should return 0, failure a positive number.
istatus = 0

! If not cyclic, check for too far west or east
! span is true if the longitude array crosses the prime meridian
if (.not. cyclic) then
   if(lon < lon_array(1)) then
      istatus = 1
      return
   else if(lon > lon_array(nlons)) then
      istatus = 2
      return
   endif
   span = (lon_array(1) > lon_array(nlons))
else
   span = .true.
endif


! search through middle
do i = 2, nlons
   dist_bot = lon_dist(lon, lon_array(i - 1))
   dist_top = lon_dist(lon, lon_array(i))
   if (debug > 3) print *, 'lon: i, lon_array(i-1), lon_array(i), bot, top: ', &
                            i, lon_array(i-1), lon_array(i), dist_bot, dist_top
   if(dist_bot <= 0.0_r8 .and. dist_top > 0.0_r8) then
      bot = i - 1
      top = i
      if ((abs(dist_bot) + dist_top) == 0.0_r8) then
         istatus = 2
         return
      endif
      fract = abs(dist_bot) / (abs(dist_bot) + dist_top)
      if (debug > 3) print *, 'lon: returning bot, top, fract', bot, top, fract
      return
   endif
enddo


! Falling off the end means it's in between; wraparound
if (cyclic) then
   bot = nlons
   top = 1
   dist_bot = lon_dist(lon, lon_array(bot))
   dist_top = lon_dist(lon, lon_array(top))
   if ((abs(dist_bot) + dist_top) == 0.0_r8) then
      istatus = 2
      return
   endif
   fract = abs(dist_bot) / (abs(dist_bot) + dist_top)
else
   string1 = 'end reached. internal error, should not happen'
   write(string2,*)'lon of interest is ',lon
   call error_handler(E_ERR, 'lon_bounds', string1, &
                      source, revision, revdate, text2=string2)
endif


end subroutine lon_bounds

!-------------------------------------------------------------
!> assumes latitudes can be described by a single 1D array.
!> Given a latitude lat, the array of latitudes for grid boundaries, and the
!> number of latitudes in the grid, returns the indices of the latitude
!> below and above the location latitude and the fraction of the distance
!> between. istatus is returned as 0 unless the location latitude is
!> south of the southernmost grid point (1 returned) or north of the
!> northernmost (2 returned). If one really had lots of polar obs would
!> want to worry about interpolating around poles.

subroutine lat_bounds(lat, nlats, lat_array, polar, invert_lat, bot, top, fract, istatus)

real(r8),  intent(in)  :: lat
integer,   intent(in)  :: nlats
real(r8),  intent(in)  :: lat_array(nlats)
logical,   intent(in)  :: polar
logical,   intent(in)  :: invert_lat
integer,   intent(out) :: bot, top
real(r8),  intent(out) :: fract
integer,   intent(out) :: istatus

! Local storage
integer :: i, north, south, start, end, increment

! Success should return 0, failure a positive number.
istatus = 0

! FIXME: polar is for future expansion, ignored for now

! normally grids start at -90 and go to 90 (south to north).
! but some grids start at 90 and go to -90 (north to south).
! try to handle both with a minimum of replicated code.
if (invert_lat) then
  north = lat_array(1)
  south = lat_array(nlats)
  start = nlats - 1
  end = 1
  increment = -1
else
  north = lat_array(nlats)
  south = lat_array(1)
  start = 2
  end = nlats
  increment = 1
endif

! Check for too far south or north
if(lat < south) then
   istatus = 1
   return
else if(lat > north) then
   istatus = 2
   return
endif

! In the middle, search through
do i = start, end, increment
   if (debug > 3) print *, 'lat: i, lat, lat(i): ', i, lat, lat_array(i)
   if(lat <= lat_array(i)) then
      if (invert_lat) then
         bot = i
         top = i + 1
      else
         bot = i - 1
         top = i
      endif
      if (lat_array(top) - lat_array(bot) == 0.0_r8) then
         istatus = 2
         return
      endif
      fract = (lat - lat_array(bot)) / (lat_array(top) - lat_array(bot))
      if (debug > 3) print *, 'lat: returning bot, top, fract', bot, top, fract
      return
   endif
enddo

string1 = 'end reached. internal error, should not happen'
write(string2,*)'lat of interest is ',lat
call error_handler(E_ERR, 'lat_bounds', string1, &
                   source, revision, revdate, text2=string2)

end subroutine lat_bounds

!------------------------------------------------------------------
!> Returns the smallest signed distance between lon1 and lon2 on the sphere

function lon_dist(lon1, lon2)

real(r8), intent(in) :: lon1, lon2
real(r8)             :: lon_dist

! If lon1 is less than 180 degrees east of lon2 the distance is negative
! If lon1 is less than 180 degrees west of lon2 the distance is positive

lon_dist = lon2 - lon1
if(lon_dist >= -180.0_r8 .and. lon_dist <= 180.0_r8) then
   return
else if(lon_dist< -180.0_r8) then
   lon_dist = lon_dist + 360.0_r8
else
   lon_dist = lon_dist - 360.0_r8
endif

end function lon_dist

!------------------------------------------------------------
!> Given the lon and lat of a point, and a list of the
!> indices of the quads that might contain a point at (lon, lat), determines
!> which quad contains the point.  istatus is returned as 0 if all went
!> well and 1 if the point was not found to be in any of the quads.

subroutine get_grid_quad(lon, lat, qlons, qlats, num_inds, start_ind, &
                         x_inds, y_inds, cyclic, pole, nx, ny, found_x, found_y, istatus)

real(r8), intent(in)  :: lon, lat, qlons(:, :), qlats(:, :)
integer,  intent(in)  :: num_inds, start_ind, x_inds(:), y_inds(:)
logical,  intent(in)  :: cyclic, pole
integer,  intent(in)  :: nx, ny
integer,  intent(out) :: found_x, found_y, istatus


integer :: i, my_index
real(r8) :: x_corners(4), y_corners(4)

! Loop through all the quads and see if the point is inside
do i = 1, num_inds
   my_index = start_ind + i - 1
   call get_quad_corners(qlons, x_inds(my_index), y_inds(my_index), &
                         cyclic, pole, nx, ny, x_corners, istatus)
   if (istatus /= 0) return

   call get_quad_corners(qlats, x_inds(my_index), y_inds(my_index), &
                         cyclic, pole, nx, ny, y_corners, istatus)
   if (istatus /= 0) return

   ! Ssearch in this individual quad
   if(in_quad(lon, lat, x_corners, y_corners)) then
      found_x = x_inds(my_index)
      found_y = y_inds(my_index)
      return
   endif
enddo

! Falling off the end means search failed, return istatus 1
istatus = 1

end subroutine get_grid_quad

!------------------------------------------------------------
!> Return in_quad true if the point (lon, lat) is in the quad with
!> the given corners.

function in_quad(lon, lat, x_corners, y_corners)

real(r8), intent(in)  :: lon
real(r8), intent(in)  :: lat
real(r8), intent(in)  :: x_corners(4)
real(r8), intent(in)  :: y_corners(4)
logical               :: in_quad

! Do this by line tracing in latitude for now. For non-pole point, want a vertical
! line from the lon, lat point to intersect a side of the quad both above
! and below the point.

real(r8) :: x(2), y(2)
logical  :: cant_be_in_box, in_box
integer  :: intercepts_above(4), intercepts_below(4), i
integer  :: num_above, num_below

! Default answer is point is not in quad
in_quad = .false.

! Loop through the sides and compute intercept (if any) with a vertical line
! from the point. This line has equation x=lon.
do i = 1, 4
   ! Load up the sides endpoints
   if(i <= 3) then
      x(1:2) = x_corners(i:i+1)
      y(1:2) = y_corners(i:i+1)
   else
      x(1) = x_corners(4)
      x(2) = x_corners(1)
      y(1) = y_corners(4)
      y(2) = y_corners(1)
   endif

   ! Check to see how a vertical line from the point is related to this side
   call line_intercept(x, y, lon, lat, cant_be_in_box, in_box, &
                       intercepts_above(i), intercepts_below(i))

   ! If cant_be_in_box is true, can return right away
   if(cant_be_in_box) then
      in_quad = .false.
      return
   ! Return true if on a side
   else if(in_box) then
      in_quad = .true.
      return
   endif

enddo

! See if the line intercepted a side of the quad both above and below
num_above = sum(intercepts_above)
num_below = sum(intercepts_below)

if(num_above > 0 .and. num_below > 0) then
   in_quad = .true.
endif

end function in_quad

!------------------------------------------------------------
!> Find the intercept of a vertical line from point (x_point, y_point) and
!> a line segment with endpoints side_x and side_y.

subroutine line_intercept(side_x_in, side_y, x_point_in, y_point, &
                          cant_be_in_box, in_box, intercept_above, intercept_below)

real(r8), intent(in)  :: side_x_in(2)
real(r8), intent(in)  :: side_y(2)
real(r8), intent(in)  :: x_point_in
real(r8), intent(in)  :: y_point
logical,  intent(out) :: cant_be_in_box
logical,  intent(out) :: in_box
integer,  intent(out) :: intercept_above
integer,  intent(out) :: intercept_below

! For a given side have endpoints (side_x1, side_y1) and (side_x2, side_y2)
! so equation of segment is y = side_y1 + m(x-side_x1) for y
! between side_y1 and side_y2.
! Intersection of vertical line and line containing side
! occurs at y = side_y1 + m(x_point - side_x1); need this
! y to be between side_y1 and side_y2.
! If the vertical line is colinear with the side but the point is not on the side, return
! cant_be_in_box as true. If the point is on the side, return in_box true.
! If the intersection of the vertical line and the side occurs at a point above
! the given point, return 1 for intercept_above. If the intersection occurs
! below, return 1 for intercept_below. If the vertical line does not intersect
! the segment, return false and 0 for all intent out arguments.

! WARNING: CERTAINLY A PROBLEM FOR THE POLE BOX!!! POLE BOX COULD
! HAVE SIDES THAT ARE LONGER THAN 180. For now pole boxes are excluded.

! This can probably be made much cleaner and more efficient.

real(r8) :: slope, y_intercept, side_x(2), x_point

! May have to adjust the longitude intent in values, so copy
side_x = side_x_in
x_point = x_point_in

! See if the side wraps around in longitude
if(maxval(side_x) - minval(side_x) > 180.0_r8) then
   if(side_x(1) < 180.0_r8)  side_x(1) = side_x(1) + 360.0_r8
   if(side_x(2) < 180.0_r8)  side_x(2) = side_x(2) + 360.0_r8
   if(x_point   < 180.0_r8)  x_point   = x_point   + 360.0_r8
endif

! Initialize the default returns
cant_be_in_box  = .false.
in_box          = .false.
intercept_above = 0
intercept_below = 0

! First easy check, if x_point is not between endpoints of segment doesn't intersect
if(x_point < minval(side_x) .or. x_point > maxval(side_x)) return

! Otherwise line must intersect the segment

! First subblock, slope is undefined
if(side_x(2) == side_x(1)) then
   ! The line is colinear with the side
   ! If y_point is between endpoints then point is on this side
   if(y_point <= maxval(side_y) .and. y_point >= minval(side_y)) then
      in_box = .true.
      return
   ! If not on side but colinear with side, point cant be in quad
   else
      cant_be_in_box = .true.
      return
   endif

else

   ! Second possibility; slope is defined
   ! FIXME: watch out for numerical instability.
   ! near-zero x's and large side_y's may cause overflow
   slope = (side_y(2) - side_y(1)) / (side_x(2) - side_x(1))

   ! Intercept of vertical line through is at x_point and...
   y_intercept = side_y(1) + slope * (x_point - side_x(1))

   ! Intersects the segment, is it above, below, or at the point
   if(y_intercept == y_point) then
      in_box = .true.
      return
   else if(y_intercept > y_point) then
      intercept_above = 1
      return
   else
      intercept_below = 1
      return
   endif
endif

end subroutine line_intercept

!------------------------------------------------------------
! Given a longitude and latitude (lon_in, lat_in), the longitude and
! latitude of the 4 corners of a quadrilateral and the values at the
! four corners, interpolates to (lon_in, lat) which is assumed to
! be in the quad. This is done by bilinear interpolation, fitting
! a function of the form a + bx + cy + dxy to the four points and
! then evaluating this function at (lon, lat). The fit is done by
! solving the 4x4 system of equations for a, b, c, and d. The system
! is reduced to a 3x3 by eliminating a from the first three equations
! and then solving the 3x3 before back substituting. 

subroutine quad_bilinear_interp(lon_in, lat_in, x_corners_in, y_corners_in, cyclic, &
                                p, expected_obs, gep_stat)

real(r8),  intent(in) :: lon_in, lat_in, x_corners_in(4), y_corners_in(4), p(4)
logical,   intent(in) :: cyclic
real(r8), intent(out) :: expected_obs
integer,  intent(out) :: gep_stat

integer :: i
real(r8) :: m(3, 3), v(3), r(3), a, b(2), c(2), d
real(r8) :: x_corners(4), lon, y_corners(4), lat
real(r8) :: lon_mean, lat_mean, interp_val, angle

! Watch out for wraparound on x_corners.
lon = lon_in
x_corners = x_corners_in
lat = lat_in
y_corners = y_corners_in

if (debug > 10) write(*,'(A,4F12.3)') 'corner data values: ', p
if (debug > 10) write(*,'(A,4F12.3)') 'original x_corners: ', x_corners
if (debug > 10) write(*,'(A,4F12.3)') 'original y_corners: ', y_corners

!> @todo FIXME does this depend on cyclic or span flag???

! See if the side wraps around in longitude. If the corners longitudes
! wrap around 360, then the corners and the point to interpolate to
! must be adjusted to be in the range from 180 to 540 degrees.
if(maxval(x_corners) - minval(x_corners) > 180.0_r8) then
   if(lon < 180.0_r8) lon = lon + 360.0_r8
   do i = 1, 4
      if(x_corners(i) < 180.0_r8) x_corners(i) = x_corners(i) + 360.0_r8
   enddo
endif

!>@todo FIXME here is where can select and test various interpolation types

!*******
! Problems with extremes in polar cell interpolation can be reduced
! by this block, but it is not clear that it is needed for actual
! ocean grid data
!! Find the mean longitude of corners and remove
!lon_mean = sum(x_corners) / 4.0_r8
!lat_mean = sum(y_corners) / 4.0_r8
!
!x_corners = x_corners - lon_mean
!lon = lon - lon_mean
!! Multiply everybody by the cos of the latitude - why?
!do i = 1, 4
!   !x_corners(i) = x_corners(i) * cos(y_corners(i) * deg2rad)
!enddo
!!lon = lon * cos(lat * deg2rad)
!!lon_mean = lon_mean * cos(lat * deg2rad)
!
!y_corners = y_corners - lat_mean
!lat = lat - lat_mean

! try something else.  compute offsets from lower left,
! rotate so line segment 1-2 is horizontal, and then
! compute values.

if (do_rotate) then
   !print *, 'rotating quads before interp'
   !do i=1, 4
   !   print *,  'before', i, x_corners(i), y_corners(i)
   !enddo
   !print *, lat, lon
   do i = 2, 4
      x_corners(i) = x_corners(i) - x_corners(1)
      y_corners(i) = y_corners(i) - y_corners(1)
   enddo
   lon = lon - x_corners(1)
   lat = lat - y_corners(1)
   x_corners(1) = 0.0_r8
   y_corners(1) = 0.0_r8

   !do i=1, 4
   !   print *,  'xform ', i, x_corners(i), y_corners(i)
   !enddo
   !print *, lat, lon

   b(1) = x_corners(2)
   b(2) = y_corners(2)
   ! avoid degenerate cases where grid rotated
   ! exactly +/- 90 degrees.
   if (abs(x_corners(2)) > 0.001_r8) then
      c(1) = x_corners(2)
      c(2) = 0.0_r8
   else
      c(1) = 0.0_r8
      c(2) = y_corners(2)
   endif

!print *, b, c
   angle = angle2(b, c)
   !print *, 'angle = ', angle

   if (abs(angle) > 0.001_r8) then
   do i = 2, 4
     b(1) = x_corners(i)
     b(2) = y_corners(i)
     b = rotate2(b, angle)
     x_corners(i) = b(1)
     y_corners(i) = b(2)
   enddo
   b(1) = lon
   b(2) = lat
   b = rotate2(b, angle)
   lon = b(1)
   lat = b(2)
   endif
else
   !print *, 'NOT rotating quads before interp'
endif

! now everything is in degrees relative to the lower left and rotated.

if (debug > 10) write(*,'(A,5F15.5)') 'xformed x_corners, lon: ', x_corners, lon
if (debug > 10) write(*,'(A,5F15.5)') 'xformed y_corners, lat: ', y_corners, lat

!*******

! Fit a surface and interpolate; solve for 3x3 matrix
do i = 1, 3
   ! Eliminate a from the first 3 equations
   m(i, 1) = x_corners(i) - x_corners(i + 1)
   m(i, 2) = y_corners(i) - y_corners(i + 1)
   m(i, 3) = x_corners(i)*y_corners(i) - x_corners(i + 1)*y_corners(i + 1)
   v(i) = p(i) - p(i + 1)
if (debug > 10) write(*,'(A,I3,7F12.3)') 'i, m(3), p(2), v: ', i, m(i,:), p(i), p(i+1), v(i)
enddo

! Solve the matrix for b, c and d
call gauss_elim_pivot(m, v, r, gep_stat)

if (gep_stat /= 0) then 
   if (debug > 0) then 
      write(string1, '(2A)') 'The Gaussian Elimination with Partial Pivoting Scheme ', &
                             'failed. It could be a singularity or a very tiny pivot'
      write(string2, '(2(A, F10.4))') 'Obs location -> lon: ', lon, ', lat: ', lat  
      write(string3, '(2(A, 4F10.4))') 'Quad corners -> x: ', x_corners, ', y: ', y_corners
      call error_handler(E_ALLMSG, 'quad_bilinear_interp', string1, &
                         source, revision, revdate, text2 = string2, text3 = string3)
    endif

    expected_obs = MISSING_R8
    return
endif

! r contains b, c, and d; solve for a
a = p(4) - r(1) * x_corners(4) - &
           r(2) * y_corners(4) - &
           r(3) * x_corners(4)*y_corners(4)


!----------------- Implementation test block
! When interpolating on dipole x3 never exceeded 1e-9 error in this test
if (debug > 10)  write(*,'(A,8F12.3)') 'test corners: a, r(1), r(2), r(3)', a, r(1), r(2), r(3)
do i = 1, 4
   interp_val = a + r(1)*x_corners(i) + r(2)*y_corners(i)+ r(3)*x_corners(i)*y_corners(i)

   if(debug > 0 .and. abs(interp_val - p(i)) > 1e-9) &
      write(*, *) 'large interp residual ', i, interp_val, p(i), interp_val - p(i)
if (debug > 10)  write(*,'(A,I3,8F12.5)') 'test corner: i, interp_val, x_corn, y_corn: ',  &
                                                        i, interp_val, x_corners(i), y_corners(i)
enddo

!----------------- Implementation test block


! Now do the interpolation

expected_obs = a + r(1)*lon + r(2)*lat + r(3)*lon*lat

if (debug > 10)  write(*,'(A,8F15.5)') 'poly: expected,     lon, lat, a,  r(1)*lon,  r(2)*lat,  r(3)*lon*lat: ', &
                                              expected_obs, lon, lat, a,  r(1)*lon,  r(2)*lat,  r(3)*lon*lat


!********
! Avoid exceeding maxima or minima as stopgap for poles problem
! When doing bilinear interpolation in quadrangle, can get interpolated
! values that are outside the range of the corner values
if(expected_obs > maxval(p)) then
!   expected_obs = maxval(p)
if (debug > 10)  write(*,'(A,3F12.3)') 'expected obs > maxval (diff): ', expected_obs, maxval(p), abs(expected_obs - maxval(p))
else if(expected_obs < minval(p)) then
!   expected_obs = minval(p)
if (debug > 10)  write(*,'(A,3F12.3)') 'expected obs < minval (diff): ', expected_obs, minval(p), abs(expected_obs - minval(p))
endif
!********

end subroutine quad_bilinear_interp

!------------------------------------------------------------
!> Inverse distance weighted (IDW) interpolation on a quad, using
!> great-circle distances from (lon, lat) to the 4 corners.  The
!> distances are computed once and used for all nitems values.
!>
!> Weights are 1/distance**2.  If the location is within
!> IDW_EPSILON_RADIANS (about 1 mm) of a corner, that corner's value is
!> returned.  Results are kept within the range of the corner values.

subroutine quad_idw_interp(lon, lat, x_corners, y_corners, nitems, p, outvals)

real(r8), intent(in)  :: lon, lat                 ! location, degrees
real(r8), intent(in)  :: x_corners(4), y_corners(4) ! corner lons, lats, degrees
integer,  intent(in)  :: nitems
real(r8), intent(in)  :: p(4, nitems)              ! values at the corners
real(r8), intent(out) :: outvals(nitems)

real(r8), parameter :: power = 2.0_r8

real(r8) :: distances(4), inv_power_dist(4)
integer  :: i, n

do i = 1, 4
   distances(i) = great_circle_distance(lon, lat, x_corners(i), y_corners(i))
enddo

if (minval(distances) < IDW_EPSILON_RADIANS) then
   ! avoid round off issues: use the value at the closest corner
   outvals(:) = p(minloc(distances, 1), :)
   return
endif

inv_power_dist = 1.0_r8 / (distances ** power)

do n = 1, nitems
   outvals(n) = sum(inv_power_dist * p(:, n)) / sum(inv_power_dist)

   ! round off could, in principle, put the result outside the corner values
   if (debug > 0 .and. &
       (outvals(n) < minval(p(:, n)) .or. outvals(n) > maxval(p(:, n)))) then
      write(string1, *) 'IDW interpolation result is outside of range of grid point values'
      write(string2, *) 'Interpolated value, min and max are: ', &
                        outvals(n), minval(p(:, n)), maxval(p(:, n))
      call error_handler(E_MSG, 'quad_idw_interp', string1, source, text2=string2)
   endif

   outvals(n) = max(outvals(n), minval(p(:, n)))
   outvals(n) = min(outvals(n), maxval(p(:, n)))
enddo

end subroutine quad_idw_interp

!------------------------------------------------------------
!> Great-circle distance in radians between two points given in degrees.
!> Same calculation as the threed_sphere location_mod get_dist()
!> (horizontal only, approximate_distance = .false.), done here so that
!> this module does not depend on a particular location module.

function great_circle_distance(lon1, lat1, lon2, lat2)

real(r8), intent(in) :: lon1, lat1, lon2, lat2
real(r8)             :: great_circle_distance

real(r8) :: rlat1, rlat2, lon_dif, rtemp

rlat1   = lat1 * deg2rad
rlat2   = lat2 * deg2rad
lon_dif = lon1 * deg2rad - lon2 * deg2rad

if (abs(rlat1) >= PI/2.0_r8 .or. abs(rlat2) >= PI/2.0_r8 .or. lon_dif == 0.0_r8) then
   great_circle_distance = abs(rlat2 - rlat1)
else
   rtemp = sin(rlat2) * sin(rlat1) + cos(rlat2) * cos(rlat1) * cos(lon_dif)
   if (rtemp < -1.0_r8) then
      great_circle_distance = PI
   else if (rtemp > 1.0_r8) then
      great_circle_distance = 0.0_r8
   else
      great_circle_distance = acos(rtemp)
   endif
endif

end function great_circle_distance


!----------------------------------------------------------------------
subroutine gauss_elim_pivot(A, b, x, stat)
! Solve A x = b for a 3x3 system using Gaussian elimination
! with partial pivoting.
!
! Input:
!   A(3,3)  coefficient matrix
!   b(3)    right-hand side
!
! Output:
!   x(3)    solution
!   stat    0 = success
!           1 = singular or nearly singular system

real(r8), intent(in)  :: A(3,3)
real(r8), intent(in)  :: b(3)
real(r8), intent(out) :: x(3)
integer,  intent(out) :: stat

integer  :: i, j, k, pivot
real(r8) :: AA(3,3), bb(3)
real(r8) :: pivot_max, factor, temp
real(r8) :: scale, tiny

AA = A
bb = b
x  = MISSING_R8
stat = 0

scale = maxval(abs(AA))

! Can we compute a unique solution?
if (scale == 0.0_r8) then
   stat = 1
   return
endif

! Need to know if the pivot is effectively zero
! i.e., system is singular or so ill-conditioned 
! that solving is unreliable. 
! Choosing this so it scales with the magnitude of A
! In a sense, larger matrix will have larger 
! acceptable pivot threshold. Similarly, 
! smaller matrix gets tighter tolerance.
! Adding 100 as a safety buffer (not to be close 
! to machine precision) 
tiny = 100.0_r8 * epsilon(1.0_r8) * scale

! Forward elimination with partial pivoting
do k = 1, 2

   pivot = k
   pivot_max = abs(AA(k,k))
   do i = k+1,3
      if (abs(AA(i,k)) > pivot_max) then
         pivot_max = abs(AA(i,k))
         pivot     = i
      endif
   enddo

   ! If pivot is so small, then we 
   ! cannot divide by it
   if (pivot_max < tiny) then
      stat = 1
      return
   endif

   if (pivot /= k) then
      do j = 1,3
         temp        = AA(k,j)
         AA(k,j)     = AA(pivot,j)
         AA(pivot,j) = temp
      enddo
      temp      = bb(k)
      bb(k)     = bb(pivot)
      bb(pivot) = temp
   endif

   do i = k+1,3
      factor  = AA(i,k) / AA(k,k)
      AA(i,k) = 0.0_r8
      do j = k+1,3
         AA(i,j) = AA(i,j) - factor * AA(k,j)
      enddo
      bb(i) = bb(i) - factor * bb(k)
   enddo

enddo

! Check final pivot. All previous pivots 
! have been checked during elimination
if (abs(AA(3,3)) < tiny) then
   stat = 1
   return
endif

! By now, we should have an upper triangular 
! matrix:
! a11 x1 + a12 x2 + a13 x3 = b1
!          a22 x2 + a23 x3 = b2
!                   a33 x3 = b3
! We can solve by back substitution
x(3) =  bb(3) / AA(3,3)
x(2) = (bb(2) - AA(2,3)*x(3)) / AA(2,2)
x(1) = (bb(1) - AA(1,2)*x(2)  - AA(1,3)*x(3)) / AA(1,1)

end subroutine gauss_elim_pivot


!------------------------------------------------------------
! Computes dot product of two 2-vectors

function dot2(a, b)
 real(r8), intent(in) :: a(2), b(2)
 real(r8)             :: dot2

dot2 = a(1)*b(1) + a(2)*b(2)

end function dot2

!------------------------------------------------------------
! compute the magnitude of a 2-vector

function mag2(a)
 real(r8), intent(in) :: a(2)
 real(r8)             :: mag2

mag2 = sqrt(a(1)*a(1) + a(2)*a(2))

end function mag2

!------------------------------------------------------------
! compute the angle between two 2-vectors

function angle2(a, b)
 real(r8), intent(in) :: a(2), b(2)
 real(r8)             :: angle2

angle2 = acos(dot2(a,b) / (mag2(a) * mag2(b)))

end function angle2

!------------------------------------------------------------
! rotate vector a counterclockwise by angle theta (in radians)

function rotate2(a, theta)
 real(r8), intent(in) :: a(2)
 real(r8), intent(in) :: theta
 real(r8)             :: rotate2(2)

real(r8) :: r(2,2)

r(1,1) = cos(theta)
r(1,2) = sin(theta)
r(2,1) = sin(-theta)
r(2,2) = cos(theta)

rotate2(1) = r(1,1)*a(1) + r(1,2)*a(2)
rotate2(2) = r(2,1)*a(1) + r(2,2)*a(2)

end function rotate2

!------------------------------------------------------------------

!> masked locations are invalid and cannot be the corner of any quad

function is_masked(opt, lon_index, lat_index)

type(quad_grid_options), intent(in) :: opt
integer,                 intent(in) :: lon_index, lat_index
logical                             :: is_masked

if (.not. opt%uses_mask) then
   is_masked = .false.
else
   is_masked = opt%grid_mask(lon_index, lat_index)
endif

end function is_masked

!------------------------------------------------------------------

function all_corners_valid(opt, lon_ind, lat_ind, nx)

type(quad_grid_options), intent(in) :: opt
integer,                 intent(in) :: lon_ind, lat_ind
integer,                 intent(in) :: nx
logical                             :: all_corners_valid

integer :: lon_ind_p1

! set to fail so we can return early.
all_corners_valid = .false.

! Might have to worry about wrapping in longitude but not in latitude
lon_ind_p1 = lon_ind + 1
if (opt%spans_lon_zero .and. lon_ind_p1 > nx) lon_ind_p1 = 1

if (is_masked(opt, lon_ind,    lat_ind  )) return
if (is_masked(opt, lon_ind_p1, lat_ind  )) return
if (is_masked(opt, lon_ind_p1, lat_ind+1)) return
if (is_masked(opt, lon_ind,    lat_ind+1)) return

all_corners_valid = .true.

end function all_corners_valid

!------------------------------------------------------------

! single item wrapper

subroutine quad_lon_lat_evaluate_ii_single(interp_handle, lon, lat, &
                      four_lons, four_lats, invals, outval, istatus)

type(quad_interp_handle), intent(in)  :: interp_handle
real(r8),                 intent(in)  :: lon, lat
integer,                  intent(in)  :: four_lons(4), four_lats(4)
real(r8),                 intent(in)  :: invals(4)
real(r8),                 intent(out) :: outval
integer,                  intent(out) :: istatus

real(r8) :: in_array(4, 1), out_array(1)

in_array(:, 1) = invals
call quad_lon_lat_evaluate_ii_array(interp_handle, lon, lat, four_lons, four_lats, &
                                    1, in_array, out_array, istatus)
outval = out_array(1)

end subroutine quad_lon_lat_evaluate_ii_single

!------------------------------------------------------------

!> This is a different interface because you don't need fractions for the
!> irregular case.

subroutine quad_lon_lat_evaluate_ii_array(interp_handle, lon, lat, &
             four_lons, four_lats, nitems, invals, outvals, istatus)

type(quad_interp_handle), intent(in)  :: interp_handle
real(r8),                 intent(in)  :: lon, lat
integer,                  intent(in)  :: four_lons(4), four_lats(4)
integer,                  intent(in)  :: nitems
real(r8),                 intent(in)  :: invals(4, nitems)
real(r8),                 intent(out) :: outvals(nitems)
integer,                  intent(out) :: istatus

real(r8) :: x_corners(4), y_corners(4)
integer  :: e

character(len=*), parameter :: routine = 'quad_lon_lat_evaluate:quad_lon_lat_evaluate_ii_array'

! Bilinear or inverse distance weighted interpolation for quads
if(interp_handle%grid_type == GRID_QUAD_FULLY_IRREGULAR) then

   ! lons and lats are integer indices.  x_corners and y_corners are the real*8 locations.
   ! Get corner grid locations for accurate interpolation
   call get_quad_corners(interp_handle%ii%lons_2D, four_lons(1), four_lats(1), &
                         interp_handle%opt%spans_lon_zero, interp_handle%opt%pole_wrap, &
                         interp_handle%nlon, interp_handle%nlat, x_corners, istatus)
   if (istatus /= 0) return

   call get_quad_corners(interp_handle%ii%lats_2D, four_lons(1), four_lats(1), &
                         interp_handle%opt%spans_lon_zero, interp_handle%opt%pole_wrap, &
                         interp_handle%nlon, interp_handle%nlat, y_corners, istatus)
   if (istatus /= 0) return

   if (debug > 10) write(*,'(A,8F12.3)') 'evaluate: x_corners = ', x_corners
   if (debug > 10) write(*,'(A,8F12.3)') 'evaluate: y_corners = ', y_corners

   if (debug > 10) write(*,'(A,8F12.3)') 'evaluate: invals ens1 = ', invals(:, 1)
   select case (interp_handle%opt%interp_method)
      case (QUAD_INTERP_IDW)
         call quad_idw_interp(lon, lat, x_corners, y_corners, nitems, invals, outvals)
      case default
         do e = 1, nitems
            call quad_bilinear_interp(lon, lat, x_corners, y_corners, &
                              interp_handle%opt%spans_lon_zero, invals(:,e), outvals(e), istatus)
            if (istatus /= 0) return
         enddo
   end select
   if (debug > 10) write(*,'(A,8F12.3)') 'evaluate: outvals ens1 = ', outvals(1)
else
   string1 = 'wrong interface for this grid'
   write(string2,*)'grid type is ',interp_handle%grid_type
   write(string3,*)'expected     ',GRID_QUAD_FULLY_IRREGULAR
   call error_handler(E_ERR, routine, string1, &
              source, revision, revdate, text2=string2, text3=string3)
endif

istatus = 0

end subroutine quad_lon_lat_evaluate_ii_array

!------------------------------------------------------------------
!> single item wrapper

subroutine quad_lon_lat_evaluate_ir_single(interp_handle, lon_fract, lat_fract, &
                                           invals, outval, istatus)

type(quad_interp_handle), intent(in)  :: interp_handle
real(r8),                 intent(in)  :: lon_fract, lat_fract
real(r8),                 intent(in)  :: invals(4)
real(r8),                 intent(out) :: outval
integer,                  intent(out) :: istatus

real(r8) :: in_array(4, 1), out_array(1)
integer  :: stat(1)

in_array(:, 1) = invals
call quad_lon_lat_evaluate_ir_array(interp_handle, lon_fract, lat_fract, &
                                    1, in_array, out_array, stat)
outval = out_array(1)
istatus = stat(1)

end subroutine quad_lon_lat_evaluate_ir_single

!------------------------------------------------------------

!> In the regular, orthogonal case you only need the fractions
!> across the quad at this point.

subroutine quad_lon_lat_evaluate_ir_array(interp_handle, lon_fract, lat_fract, &
                                          nitems, invals, outvals, istatus)

type(quad_interp_handle), intent(in)  :: interp_handle
real(r8),                 intent(in)  :: lon_fract, lat_fract
integer,                  intent(in)  :: nitems
real(r8),                 intent(in)  :: invals(4, nitems)
real(r8),                 intent(out) :: outvals(nitems)
integer,                  intent(out) :: istatus(nitems)

real(r8) :: xbot(nitems), xtop(nitems)
real(r8) :: x_corners(4), y_corners(4)
integer  :: i

character(len=*), parameter :: routine = 'quad_lon_lat_evaluate:quad_lon_lat_evaluate_ir_array'

! Full bilinear interpolation for quads
if(interp_handle%grid_type == GRID_QUAD_FULLY_IRREGULAR) then

   string1 = 'wrong interface for this grid'
   write(string2,*)'grid type is ',interp_handle%grid_type
   write(string3,*)'cannot be    ',GRID_QUAD_FULLY_IRREGULAR
   call error_handler(E_ERR, routine, string1, &
              source, revision, revdate, text2=string2, text3=string3)
endif

! Rectangular bilinear interpolation
!>@todo FIXME should this code check invals(:) for MISSING_R8?
!> it costs time and for grids that don't have missing data it is
!> not needed.  should it call allow_missing_in_state() on init and
!> key off that?  (i think yes.)

if (missing_ok_in_state) then

   ! have to do the items individually because some items might
   ! have missing and others not.
   do i=1, nitems
      if (any(invals(:, i) == MISSING_R8)) then
         outvals(i) = MISSING_R8
         istatus(i) = 1
      else
         xbot(1) = invals(1, i) + lon_fract * (invals(2, i) - invals(1, i))
         xtop(1) = invals(4, i) + lon_fract * (invals(3, i) - invals(4, i))
         outvals(i) = xbot(1) + lat_fract * (xtop(1) - xbot(1))
         istatus(i) = 0
      endif
   enddo
   return

else

   ! can use array syntax and do them all at once.  no missing vals.
   xbot = invals(1, :) + lon_fract * (invals(2, :) - invals(1, :))
   xtop = invals(4, :) + lon_fract * (invals(3, :) - invals(4, :))

   outvals(:) = xbot + lat_fract * (xtop - xbot)
   istatus(:) = 0

endif

end subroutine quad_lon_lat_evaluate_ir_array

!------------------------------------------------------------------

end module quad_utils_mod


! <next few lines under version control, do not edit>
! $URL$
! $Id$
! $Revision$
! $Date$
