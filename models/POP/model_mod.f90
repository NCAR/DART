! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download
!

module model_mod

! This is the interface between the POP ocean model and DART.

! Modules that are absolutely required for use are listed
use        types_mod, only : r4, r8, i4, i8, SECPERDAY, MISSING_R8, rad2deg, PI, &
                             vtablenamelength
use time_manager_mod, only : time_type, set_time, set_date, get_date, get_time,&
                             print_time, print_date,                           &
                             operator(*),  operator(+), operator(-),           &
                             operator(>),  operator(<), operator(/),           &
                             operator(/=), operator(<=)
use     location_mod, only : location_type, get_dist, set_location, get_location, &
                             VERTISHEIGHT, is_vertical, get_close_obs,      &
                             loc_get_close_state => get_close_state, get_close_type,  &
                             convert_vertical_obs, convert_vertical_state
use    utilities_mod, only : register_module, error_handler, get_unit,         &
                             E_ERR, E_WARN, E_MSG, logfileunit, nmlfileunit,   &
                             do_output, to_upper, do_nml_file, do_nml_term,    &
                             find_namelist_in_file, check_namelist_read,       &
                             file_exist, find_textfile_dims, file_to_text
use netcdf_utilities_mod, only : nc_add_global_attribute, nc_get_global_attribute,    &
                                 nc_synchronize_file, nc_add_global_creation_time,    &
                                 nc_begin_define_mode, nc_end_define_mode,            &
                                 nc_add_attribute_to_variable, nc_define_dimension,   & 
                                 nc_define_real_variable, nc_define_integer_variable, &
                                 nc_put_variable, nc_open_file_readonly,              &
                                 nc_create_file, nc_close_file
use     obs_kind_mod, only : QTY_TEMPERATURE, QTY_SALINITY, QTY_DRY_LAND,      &
                             QTY_U_CURRENT_COMPONENT,QTY_V_CURRENT_COMPONENT,  &
                             QTY_SEA_SURFACE_HEIGHT, QTY_SEA_SURFACE_PRESSURE, &
                             QTY_POTENTIAL_TEMPERATURE, QTY_SEA_SURFACE_ANOMALY, &
                             get_index_for_quantity, get_name_for_quantity
use mpi_utilities_mod, only: my_task_id, task_count
use    random_seq_mod, only: random_seq_type, init_random_seq, random_gaussian
use      dart_pop_mod, only: set_model_time_step,                              &
                             get_horiz_grid_dims, get_vert_grid_dim,           &
                             read_horiz_grid, read_topography, read_vert_grid, &
                             get_pop_restart_filename, set_binary_file_conversion, &
                             read_mean_dynamic_topography
use ensemble_manager_mod,  only : ensemble_type
use distributed_state_mod, only : get_state
use state_structure_mod,   only : add_domain, get_model_variable_indices, &
                                  get_num_variables, get_num_dims, &
                                  get_dim_lengths, get_variable_name, &
                                  get_domain_size, &
                                  get_dart_vector_index, get_varid_from_kind, &
                                  get_kind_index
use default_model_mod,     only : adv_1step, init_time, init_conditions, &
                                  nc_write_model_vars, parse_variables, &
                                  MAX_STATE_VARIABLE_FIELDS
use quad_utils_mod,        only : quad_interp_handle, init_quad_interp, &
                                  finalize_quad_interp, set_quad_coords, &
                                  quad_lon_lat_locate, quad_lon_lat_evaluate, &
                                  GRID_QUAD_FULLY_IRREGULAR, &
                                  GRID_QUAD_IRREG_SPACED_REGULAR, &
                                  QUAD_LOCATED_CELL_CENTERS, &
                                  QUAD_LOCATED_CELL_CORNERS

use typesizes
use netcdf 

implicit none
private

! these routines must be public and you cannot change
! the arguments - they will be called *from* the DART code.

!> required routines with code in this module
public :: get_model_size,                &
          get_state_meta_data,           &
          model_interpolate,             &
          shortest_time_between_assimilations, &
          static_init_model,             &
          end_model,                     &
          pert_model_copies,             &
          get_close_state,               &
          nc_write_model_atts,           &
          read_model_time,               &
          write_model_time

!> required routines where code is in other modules
public :: adv_1step,                     &
          init_time,                     &
          init_conditions,               &
          get_close_obs,                 &
          nc_write_model_vars,           &
          convert_vertical_obs,          &
          convert_vertical_state


! generally useful routines for various support purposes.
! the interfaces here can be changed as appropriate.
public :: get_gridsize, &
          get_pop_restart_filename, &
          test_interpolation

! version controlled file description for error handling, do not edit
character(len=256), parameter :: source   = &
   "$URL$"
character(len=32 ), parameter :: revision = "$Revision$"
character(len=128), parameter :: revdate  = "$Date$"

! message strings
character(len=512) :: string1
character(len=512) :: string2
character(len=512) :: string3

logical, save :: module_initialized = .false.

! Storage for a random sequence for perturbing a single initial state
type(random_seq_type) :: random_seq

! things which can/should be in the model_nml
integer  :: assimilation_period_days = -1
integer  :: assimilation_period_seconds = -1
real(r8) :: model_perturbation_amplitude = 0.2
logical  :: update_dry_cell_walls = .false.
character(len=vtablenamelength) :: model_state_variables(MAX_STATE_VARIABLE_FIELDS) = ' '
integer  :: debug = 0   ! turn up for more and more debug messages

! only valid values:  native, big_endian, little_endian
character(len=32)  :: binary_grid_file_format = 'big_endian'
character(len=256) :: mdt_reference_file_name = 'none'

! FIXME: currently the update_dry_cell_walls namelist value DOES
! NOTHING.  it needs additional code to detect the cells which are
! wet, but within 1 cell of the bottom/sides/etc.  

namelist /model_nml/  &
   assimilation_period_days,    &  ! for now, this is the timestep
   assimilation_period_seconds, &
   model_perturbation_amplitude,&
   update_dry_cell_walls,       &
   model_state_variables,       &
   binary_grid_file_format,     &
   mdt_reference_file_name,     &
   debug

!------------------------------------------------------------------
!
! The default DART state vector (control vector) will consist of:  S, T, U, V, PSURF
! (Salinity, Temperature, U velocity, V velocity, Sea Surface Height).
! S, T are 3D arrays, located at cell centers.  U,V are at grid cell corners.
! PSURF is a 2D field (X,Y only).  The Z direction is downward. 
! 
! Additional variables can be read into the state vector using the 
! model_state_variables namelist by specifying the netcdf variable name
! dart kind string and an update string.  Currently the update string
! is not being used.
!------------------------------------------------------------------

! Grid parameters - the values will be read from a
! standard POP namelist and filled in here.

! nx, ny and nz are the size of the dipole (or irregular) grids. 
integer :: Nx=-1, Ny=-1, Nz=-1    ! grid counts for each field

! locations of cell centers (C) and edges (G) for each axis.
real(r8), allocatable :: ZC(:), ZG(:)

! These arrays store the longitude and latitude of the lower left corner of
! each of the dipole u quadrilaterals and t quadrilaterals.
real(r8), allocatable :: ULAT(:,:), ULON(:,:), TLAT(:,:), TLON(:,:)

! integer, lowest valid cell number in the vertical
integer, allocatable  :: KMT(:, :), KMU(:, :)

! real 'mean' dynamic sea surface topography
!>@todo only allocate if we need it ... 
real(r8), allocatable :: MDT(:,:)

! compute pressure based on depth - can do once upfront.
real(r8), allocatable :: pressure(:)

real(r8)        :: endTime
real(r8)        :: ocean_dynamics_timestep = 900.0_r4
integer         :: timestepcount = 0
type(time_type) :: model_time, model_timestep

integer(i8) :: model_size    ! the state vector length

!------------------------------------------------

! Horizontal interpolation is done by quad_utils_mod. There is one
! interpolation handle for the T grid (S, T, PSURF) and one for the
! U grid (U, V). Dipole and tripole grids use GRID_QUAD_FULLY_IRREGULAR;
! a regular lon-lat grid uses GRID_QUAD_IRREG_SPACED_REGULAR.
type(quad_interp_handle), target :: interp_t_grid, interp_u_grid

! Need to check for pole quads: for now we are not interpolating in them
integer :: pole_x, t_pole_y, u_pole_y

! Have a global variable saying whether this is dipole or regular lon-lat grid
! This should be initialized static_init_model. Code to do this is below.
logical :: dipole_grid

! global domain id to be used by routines in state_structure_mod
integer :: domain_id

contains

!------------------------------------------------------------------
!------------------------------------------------------------------

subroutine static_init_model()

! Called to do one time initialization of the model. In this case,
! it reads in the grid information.

integer :: iunit, io
integer :: ss, dd

! The Plan:
!
!   read in the grid sizes from the horiz grid file and the vert grid file
!   horiz is netcdf, vert is ascii
!  
!   allocate space, and read in actual grid values
!
!   figure out model timestep.  FIXME: from where?
!
!   Compute the model size.
!
!   set the index numbers where the field types change
!

if ( module_initialized ) return ! only need to do this once.

! Print module information to log file and stdout.
call register_module(source, revision, revdate)

! Since this routine calls other routines that could call this routine
! we'll say we've been initialized pretty dang early.
module_initialized = .true.

! Read the DART namelist for this model
call find_namelist_in_file('input.nml', 'model_nml', iunit)
read(iunit, nml = model_nml, iostat = io)
call check_namelist_read(iunit, io, 'model_nml')

! Record the namelist values used for the run
call error_handler(E_MSG,'static_init_model','model_nml values are',' ',' ',' ')
if (do_nml_file()) write(nmlfileunit, nml=model_nml)
if (do_nml_term()) write(     *     , nml=model_nml)

! Set the time step ... causes POP namelists to be read.
! Ensures model_timestep is multiple of 'ocean_dynamics_timestep'

model_timestep = set_model_time_step(assimilation_period_seconds, assimilation_period_days)

call get_time(model_timestep,ss,dd) ! set_time() assures the seconds [0,86400)

write(string1,*)'assimilation period is ',dd,' days ',ss,' seconds'
call error_handler(E_MSG,'static_init_model',string1,source,revision,revdate)

! BEFORE calling grid routines, set the endian-ness of the binary files if needed.
call set_binary_file_conversion(binary_grid_file_format)

! get data dimensions, then allocate space, then open the files
! and actually fill in the arrays.

call get_horiz_grid_dims(Nx, Ny)
call get_vert_grid_dim(Nz)

! Allocate space for grid variables. 
allocate(ULAT(Nx,Ny), ULON(Nx,Ny), TLAT(Nx,Ny), TLON(Nx,Ny))
allocate( KMT(Nx,Ny),  KMU(Nx,Ny))
allocate(     ZC(Nz),      ZG(Nz))

! Fill them in.
! horiz grid initializes ULAT/LON, TLAT/LON as well.
call read_horiz_grid(Nx, Ny, ULAT, ULON, TLAT, TLON)
call read_topography(Nx, Ny,  KMT,  KMU)
call read_vert_grid( Nz, ZC, ZG)

if (mdt_reference_file_name /= 'none') then
   allocate( MDT(Nx,Ny))
   call read_mean_dynamic_topography(mdt_reference_file_name, MDT)
endif

if (debug > 2) call write_grid_netcdf() ! DEBUG only
if (debug > 2) call write_grid_interptest() ! DEBUG only

! in spite of the staggering, all grids are the same size
! and offset by half a grid cell.  4 are 3D and 1 is 2D.
!  e.g. S,T,U,V = 256 x 225 x 70
!  e.g. PSURF = 256 x 225

if (do_output()) write(logfileunit, *) 'Using grid : Nx, Ny, Nz = ', &
                                                     Nx, Ny, Nz
if (do_output()) write(     *     , *) 'Using grid : Nx, Ny, Nz = ', &
                                                     Nx, Ny, Nz
! initialize the pressure array - pressure in bars
allocate(pressure(Nz))
call dpth2pres(Nz, ZC, pressure)

! Initialize the interpolation routines
call init_interp()

if ( model_state_variables(1) == ' ' ) then ! no model_state_variables namelist provided
   call use_default_state_variables( model_state_variables )
   string1 = 'model_nml:model_state_variables not specified - using default variables'
   call error_handler(E_MSG,'static_init_model',string1,source,revision,revdate)
endif

!> @todo 'pop.r.nc' is hardcoded in dart_pop_mod.f90
! parse_variables converts the character table that was read in from
! model_nml:model_state_variables and returns a state_var_type that
! can be passed to add_domain
domain_id = add_domain('pop.r.nc', parse_variables(model_state_variables))

model_size = get_domain_size(domain_id)
if (do_output()) write(*,*) 'model_size = ', model_size

call check_state_dimensions()

end subroutine static_init_model

!------------------------------------------------------------
! POP restart files do not have grid information. 
! Assert that every state variable is laid out (Nx, Ny) or (Nx, Ny, Nz),
! matching the grid read from the POP grid files. The forward operators
! index the state with (lon, lat, level) and the land masks KMT/KMU, so a
! restart file whose dimensions are in another order, or of another size,
! must stop here rather than silently give wrong values.

subroutine check_state_dimensions()

integer :: ivar, ndims
integer :: dsize(3)
logical :: ok

do ivar = 1, get_num_variables(domain_id)

   ndims = get_num_dims(domain_id, ivar)

   if (ndims == 2) then
      dsize(1:2) = get_dim_lengths(domain_id, ivar)
      ok = (dsize(1) == Nx .and. dsize(2) == Ny)
   elseif (ndims == 3) then
      dsize(1:3) = get_dim_lengths(domain_id, ivar)
      ok = (dsize(1) == Nx .and. dsize(2) == Ny .and. dsize(3) == Nz)
   else
      ok = .false.
   endif

   if (.not. ok) then
      write(string1,*) 'state variable ', trim(get_variable_name(domain_id, ivar)), &
                       ' has ', ndims, ' dimensions'
      if (ndims == 2 .or. ndims == 3) then
         write(string2,*) 'dimension lengths ', dsize(1:ndims)
      else
         write(string2,*) 'only 2D and 3D state variables are supported'
      endif
      write(string3,*) 'expected (Nx, Ny) or (Nx, Ny, Nz) = ', Nx, Ny, Nz
      call error_handler(E_ERR, 'check_state_dimensions', string1, &
                         source, revision, revdate, text2=string2, text3=string3)
   endif

enddo

end subroutine check_state_dimensions


!------------------------------------------------------------
!> Initializes the quad_utils_mod interpolation handles for the T grid
!> and the U grid, for either a dipole/tripole grid or a regular
!> lon-lat grid.
!> This should be called at static_init_model time to avoid
!> having all this temporary storage in the middle of a run.


subroutine init_interp()

integer :: i

! this is the level threshold for deciding whether we are over land
! or water.  to be valid all 4 corners of the quad must have a level
! number greater than or equal to this index.  (so 1 excludes all land points.)
! if you wanted to assimilate only in regions where the water depth is
! deeper than some threshold, set this index to N and only quads where
! all the level numbers are N or deeper will be used.
integer, parameter :: surf_index = 1

! Determine whether this is a irregular lon-lat grid or a dipole.
! Do this by seeing if the lons have the same values at both
! the first and last latitude row; this is not the case for dipole.

dipole_grid = .false.
do i = 1, nx
   if(ulon(i, 1) /= ulon(i, ny)) then
      dipole_grid = .true.
      exit
   endif
enddo

if (dipole_grid) then

   call find_dipole_poles()

   ! A quad is only used if all 4 corners are wet at the surface.
   ! quad_utils_mod masks are .true. where the point is NOT valid.
   !  KMT|U < surf_index
   ! Set up the U grid last: quad_utils_mod keeps a single set of pole
   ! indices (from the last grid set up) and applies its U pole check
   ! to every handle. @todo HK this is a problem in quad_utils_mod
   call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, nx, ny, &
                         QUAD_LOCATED_CELL_CENTERS, &
                         global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                         interp_handle=interp_t_grid)
   call set_quad_coords(interp_t_grid, TLON, TLAT, KMT < surf_index)

   call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, nx, ny, &
                         QUAD_LOCATED_CELL_CORNERS, &
                         global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                         interp_handle=interp_u_grid)
   call set_quad_coords(interp_u_grid, ULON, ULAT, KMU < surf_index)

else

   ! Regular lon-lat grid: the longitudes are the same down each column
   ! and the latitudes are the same along each row.
   call init_quad_interp(GRID_QUAD_IRREG_SPACED_REGULAR, nx, ny, &
                         QUAD_LOCATED_CELL_CENTERS, &
                         global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                         interp_handle=interp_t_grid)
   call set_quad_coords(interp_t_grid, TLON(:, 1), TLAT(1, :))

   call init_quad_interp(GRID_QUAD_IRREG_SPACED_REGULAR, nx, ny, &
                         QUAD_LOCATED_CELL_CORNERS, &
                         global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                         interp_handle=interp_u_grid)
   call set_quad_coords(interp_u_grid, ULON(:, 1), ULAT(1, :))

endif

end subroutine init_interp


!------------------------------------------------------------
!> Find the indices of the dipole quads that touch the displaced
!> north pole. These quads are not used for interpolation.


subroutine find_dipole_poles()

real(r8) :: pole_row_lon
integer  :: i, pindex

! Begin by finding the quad that contains the pole for the dipole t_grid.
! To do this locate the u quad with the pole on its right boundary. This is on
! the row that is opposite the shifted pole and exactly follows a lon circle.
pole_x = nx / 2
! Search for the row at which the longitude flips over the pole
pole_row_lon = ulon(pole_x, 1)
do i = 1, ny
   pindex = i
   if(ulon(pole_x, i) /= pole_row_lon) exit
enddo

! Pole boxes for u have indices pole_x or pole_x-1 and index - 1;
! (it's right before the flip).
u_pole_y = pindex - 1

! Locate the T dipole quad that contains the pole.
! We know it is in either the same lat quad as the u pole edge or one higher.
! Figure out if the pole is more or less than halfway along
! the u quad edge to find the right one.
if(ulat(pole_x, u_pole_y) > ulat(pole_x, u_pole_y + 1)) then
   t_pole_y = u_pole_y
else
   t_pole_y = u_pole_y + 1
endif

end subroutine find_dipole_poles


!------------------------------------------------------------------
!> Returns the size of the model as an integer.
!> Required for all applications.


function get_model_size()

integer(i8) :: get_model_size

if ( .not. module_initialized ) call static_init_model

get_model_size = model_size

end function get_model_size


!------------------------------------------------------------------
!> Model interpolate will interpolate any state variable (i.e. S, T, U, V, PSURF) to
!> the given location given a state vector. The type of the variable being
!> interpolated is obs_type since normally this is used to find the expected
!> value of an observation at some location. The interpolated value is 
!> returned in interp_val and istatus is 0 for success.

subroutine model_interpolate(state_handle, ens_size, location, obs_type, expected_obs, istatus)

type(ensemble_type), intent(in) :: state_handle
integer,             intent(in) :: ens_size
type(location_type), intent(in) :: location
integer,             intent(in) :: obs_type
integer,            intent(out) :: istatus(ens_size)
real(r8),           intent(out) :: expected_obs(ens_size) !< array of interpolated values

! Local storage
real(r8)       :: loc_array(3), llon, llat, lheight
integer        :: var_id
integer        :: ind
integer        :: hgt_bot, hgt_top
real(r8)       :: hgt_fract
integer        :: hstatus
logical        :: convert_to_ssh
integer        :: e
real(r8)       :: expected_mdt

if ( .not. module_initialized ) call static_init_model

! Let's assume failure.  Set return val to missing, then the code can
! just set istatus to something indicating why it failed, and return.
! If the interpolation is good, the interp_val will be set to the 
! good value, and the last line here sets istatus to 0.
! make any error codes set here be in the 10s

expected_obs(:) = MISSING_R8   ! the DART bad value flag
istatus(:) = 99                ! unknown error

! Get the individual locations values
loc_array = get_location(location)
llon    = loc_array(1)
llat    = loc_array(2)
lheight = loc_array(3)

if (debug > 1) print *, 'requesting interpolation of ', obs_type, ' at ', llon, llat, lheight

if (is_vertical(location, "LEVEL")) then
   ! convert the level index to an actual depth 
   ind = nint(loc_array(3))
   if ( (ind < 1) .or. (ind > size(zc)) ) then 
      istatus = 11
      return
   else
      lheight = zc(ind)
   endif
elseif (is_vertical(location, "HEIGHT") .or. is_vertical(location, "SURFACE")) then
   ! Nothing to do and it's ok
else   
   ! a vertical coordinate of pressure or undefined isn't supported
   istatus = 17
   return
endif

! kind (in-situ) temperature is a combination of potential temp,
! salinity, and pressure based on depth.  call a routine that
! interpolates all three, does the conversion, and returns the
! sensible/in-situ temperature.
if(obs_type == QTY_TEMPERATURE) then
   ! we know how to interpolate this from potential temp,
   ! salinity, and pressure based on depth.
   call compute_temperature(state_handle, ens_size, llon, llat, lheight, expected_obs, istatus)
   if (debug > 1) print *, 'interp val, istatus = ', expected_obs, istatus
   return
endif

!>@todo put all these into the CASE statement ...
! POP's sea surface height and the mean dynamic topography for this location
! are needed to calculate the SSA. The mean dynamic topography can be 
! extracted by providing the optional argument to lon_lat_interpolate()
! The POP SSH can be derived by converting the SEA SURFACE PRESSURE
! The POP state is CGS, the observations (and mdt) are SI.

if(obs_type == QTY_SEA_SURFACE_ANOMALY) then

   if (mdt_reference_file_name == 'none') then
      string1 = 'Mean Dynamic Topography unavailable.'
      string2 = 'Forward Operator for QTY_SEA_SURFACE_ANOMALY observations unavailable.'  
      string3 = 'This filename is specified by input.nml:model_nml:mdt_reference_file_name'
      call error_handler(E_ERR,'model_interpolate', string1, &
                   source, revision, revdate, text2=string2, text3=string3)
   endif

   var_id = get_varid_from_kind(domain_id, QTY_SEA_SURFACE_PRESSURE)
   if (var_id < 0) then
      istatus = 16
      return
   endif
   call lon_lat_interpolate(state_handle, ens_size, var_id, llon, llat, &
           QTY_SEA_SURFACE_HEIGHT, 1, expected_obs, istatus, expected_mdt)

   where(istatus == 0) expected_obs = expected_obs/98060.0_r8 - expected_mdt ! use meters

   return
endif

! The following kinds are either in the state vector (so you
! can simply interpolate to find the value) or they are a simple
! transformation of something in the state vector.

convert_to_ssh = .FALSE.

SELECT CASE (obs_type)
   CASE (QTY_SALINITY,              &
         QTY_POTENTIAL_TEMPERATURE, &
         QTY_U_CURRENT_COMPONENT,   &
         QTY_V_CURRENT_COMPONENT,   &
         QTY_SEA_SURFACE_PRESSURE)
      var_id = get_varid_from_kind(domain_id, obs_type)

   CASE (QTY_SEA_SURFACE_HEIGHT)
      var_id = get_varid_from_kind(domain_id, QTY_SEA_SURFACE_PRESSURE)
      convert_to_ssh = .TRUE. ! simple linear transform of PSURF

   CASE DEFAULT
      ! Not a legal type for interpolation, return istatus error
      istatus = 15
      return

END SELECT

! The quantity needed is not in the state vector
if (var_id < 0) then
   istatus = 16
   return
endif

! For Sea Surface Height or Pressure don't need the vertical coordinate
! SSP needs to be converted to a SSH if height is required.
if( is_vertical(location, "SURFACE") ) then
   !>@todo HK CHECK surface observations
   call lon_lat_interpolate(state_handle, ens_size, var_id, llon, llat, obs_type, 1, expected_obs, istatus)

   if (convert_to_ssh) where(istatus == 0) expected_obs = expected_obs/980.6_r8 ! POP uses CGS units

   return
endif

! Get the bounding vertical levels and the fraction between bottom and top
call height_bounds(lheight, Nz, ZC, hgt_bot, hgt_top, hgt_fract, hstatus)
if(hstatus /= 0) then
   istatus = 12
   return
endif

! do a 2d interpolation for the value at the bottom level, then again for
! the top level, then do a linear interpolation in the vertical to get the
! final value.  this sets both interp_val and istatus.
call do_interp(state_handle, ens_size, var_id, hgt_bot, hgt_top, hgt_fract, &
               llon, llat, obs_type, expected_obs, istatus)

if (debug > 1) print *, 'interp val, istatus = ', expected_obs, istatus

end subroutine model_interpolate


!------------------------------------------------------------------
!> Interpolate a single horizontal level of a state variable to (lon, lat).
!>
!> The search for the enclosing quad and the bilinear interpolation are
!> done by quad_utils_mod. The POP dipole grid (and tripole grid) uses the
!> fully irregular quad search; a regular lon-lat grid uses the
!> irregularly-spaced orthogonal search.
!> All grids are referenced by the index of the lower left corner
!> of the quad.
!>
!> Successful interpolation returns istatus=0. Failures:
!>   1  location not in any quad (or outside a regular grid) quad_status = 1
!>   2  no neighbouring quad corner (top row of the grid) quad_status = 2
!>   3  at least one corner is land or below the ocean floor at this level
!>   4  location is in one of the U quads that touch the dipole pole @todo HK quad_utils is tryting to check this too
!>   5  location is in the T quad that contains the dipole pole
!>   6  the bilinear interpolation failed (degenerate quad)
!>
!> The dipole grid is assumed to be global for all applications.
!> The irregular grid is also assumed to be global east
!> west for all applications.

subroutine lon_lat_interpolate(state_handle, ens_size, var_id, lon, lat, var_type, &
             height, expected_obs, istatus, expected_mdt)

type(ensemble_type), intent(in)  :: state_handle
integer,             intent(in)  :: ens_size
integer,             intent(in)  :: var_id   ! state variable in domain_id
real(r8),            intent(in)  :: lon, lat
integer,             intent(in)  :: var_type ! quantity, selects the grid and land mask
integer,             intent(in)  :: height   ! vertical level index
real(r8),            intent(out) :: expected_obs(ens_size)
integer,             intent(out) :: istatus(ens_size)
real(r8), optional,  intent(out) :: expected_mdt  ! Mean Dynamic Topography

! Local storage
type(quad_interp_handle), pointer :: interp
integer  :: four_lons(4), four_lats(4)
real(r8) :: lon_fract, lat_fract
real(r8) :: p(4,ens_size), pmdt(4,1), mdt_out(1)
logical  :: masked, on_ugrid
integer  :: quad_status, icorner
integer  :: ens_status(ens_size), mdt_status(1)

if ( .not. module_initialized ) call static_init_model

! Succesful return has istatus of 0
istatus = 0
expected_obs = MISSING_R8

on_ugrid = is_on_ugrid(var_type)
if (on_ugrid) then
   interp => interp_u_grid
else
   interp => interp_t_grid
endif

! Find the indices of the 4 corners of the quad (counterclockwise
! from the lower left) that contains the location.
if (dipole_grid) then
   call quad_lon_lat_locate(interp, lon, lat, four_lons, four_lats, quad_status)
else
   call quad_lon_lat_locate(interp, lon, lat, four_lons, four_lats, &
                            lon_fract, lat_fract, quad_status)
endif

! Fail on bad istatus return
if (quad_status /= 0) then
   istatus = quad_status
   return
endif

if (dipole_grid) then
   if (on_ugrid) then
      ! Fail if point is in one of the U boxes that go through the
      ! pole (this could be fixed up if necessary)
      if (four_lats(1) == u_pole_y .and. &
          (four_lons(1) == pole_x - 1 .or. four_lons(1) == pole_x)) then
         istatus = 4
         return
      endif
   else
      ! Fail if point is in T box that covers pole
      if (four_lons(1) == pole_x .and. four_lats(1) == t_pole_y) then
         istatus = 5
         return
      endif
   endif
endif

! Get the values at the four corners of the box or quad.
! The quad search only uses quads that are wet at the surface; at
! this level a corner may still be below the ocean floor.
do icorner = 1, 4
   p(icorner, :) = get_val(four_lons(icorner), four_lats(icorner), height, state_handle, &
                           var_id, ens_size, var_type, masked)
   if (masked) then
      istatus = 3
      return
   endif
enddo

! Find the matching Mean Dynamic Topography (sea surface height reference)
if (present(expected_mdt)) then
   do icorner = 1, 4
      pmdt(icorner, 1) = MDT(four_lons(icorner), four_lats(icorner))
   enddo
endif

if (dipole_grid) then
   ! Full bilinear interpolation for quads
   call quad_lon_lat_evaluate(interp, lon, lat, four_lons, four_lats, &
                              ens_size, p, expected_obs, quad_status)
   if (quad_status /= 0) then
      expected_obs = MISSING_R8
      istatus = 6
      return
   endif

   if (present(expected_mdt)) then
      call quad_lon_lat_evaluate(interp, lon, lat, four_lons, four_lats, &
                                 1, pmdt, mdt_out, quad_status)
      if (quad_status /= 0) then
         expected_obs = MISSING_R8
         istatus = 6
         return
      endif
      expected_mdt = mdt_out(1)
   endif

else
   ! Rectangular bilinear interpolation
   call quad_lon_lat_evaluate(interp, lon_fract, lat_fract, ens_size, p, &
                              expected_obs, ens_status)
   where (ens_status /= 0) istatus = 6

   if (present(expected_mdt)) then
      call quad_lon_lat_evaluate(interp, lon_fract, lat_fract, 1, pmdt, &
                                 mdt_out, mdt_status)
      if (mdt_status(1) /= 0) istatus = 6
      expected_mdt = mdt_out(1)
   endif
endif

end subroutine lon_lat_interpolate


!------------------------------------------------------------
!> Returns the value from a single level array given the lat and lon indices
!> 'masked' returns true if this is NOT a valid grid location (e.g. land, or
!> below the ocean floor in shallower areas).


function get_val(lon_index, lat_index, height, state_handle, var_id, ens_size, var_type, masked)

integer,             intent(in)  :: lon_index, lat_index, height
type(ensemble_type), intent(in)  :: state_handle
integer,             intent(in)  :: var_id    ! state variable in domain_id
integer,             intent(in)  :: ens_size
integer,             intent(in)  :: var_type  ! quantity, selects the land mask
logical,             intent(out) :: masked

real(r8)    :: get_val(ens_size)
integer(i8) :: state_index

if ( .not. module_initialized ) call static_init_model

! check the land/ocean bottom map and return if not valid water cell.
if(is_dry_land(var_type, lon_index, lat_index, height)) then
   masked = .true.
   get_val = MISSING_R8
   return
endif

! level index is ignored for 2D variables
state_index = get_dart_vector_index(lon_index, lat_index, height, domain_id, var_id)

get_val = get_state(state_index, state_handle)

! this is a valid ocean water cell, not land or below ocean floor
masked = .false.

end function get_val


!------------------------------------------------------------


subroutine height_bounds(lheight, nheights, hgt_array, bot, top, fract, istatus)

real(r8),    intent(in) :: lheight
integer,     intent(in) :: nheights
real(r8),    intent(in) :: hgt_array(nheights)
integer,    intent(out) :: bot, top
real(r8),   intent(out) :: fract
integer,    intent(out) :: istatus

! Local variables
integer   :: i

if ( .not. module_initialized ) call static_init_model

! Succesful istatus is 0
! Make any failure here return istatus in the 20s
istatus = 0

! The zc array contains the depths of the center of the vertical grid boxes
! In this case (unlike how we handle the MIT depths), positive is really down.
! FIXME: in the MIT model, we're given box widths and we compute the centers,
! and we computed them with larger negative numbers being deeper.  Here,
! larger positive numbers are deeper.

! It is assumed that the top box is shallow and any observations shallower
! than the depth of this box's center are just given the value of the
! top box.
if(lheight <= hgt_array(1)) then
   top = 1
   bot = 2
   ! NOTE: the fract definition is the relative distance from bottom to top
   fract = 1.0_r8 
if (debug > 7) print *, 'above first level in height'
if (debug > 7) print *, 'hgt_array, top, bot, fract=', hgt_array(1), top, bot, fract
   return
endif

! Search through the boxes
do i = 2, nheights
   ! If the location is shallower than this entry, it must be in this box
   if(lheight < hgt_array(i)) then
      top = i -1
      bot = i
      fract = (hgt_array(bot) - lheight) / (hgt_array(bot) - hgt_array(top))
if (debug > 7) print *, 'i, hgt_array, top, bot, fract=', i, hgt_array(i), top, bot, fract
      return
   endif
enddo

! Falling off the end means the location is lower than the deepest height
istatus = 20

end subroutine height_bounds


!------------------------------------------------------------------
!> Returns the smallest increment in time that the model is capable 
!> of advancing the state in a given implementation. (Or the shortest
!> run time you want the model to advance between assimilations.)

function shortest_time_between_assimilations()

type(time_type) :: shortest_time_between_assimilations

if ( .not. module_initialized ) call static_init_model

shortest_time_between_assimilations = model_timestep

end function shortest_time_between_assimilations


!------------------------------------------------------------------
!> Given an integer index into the state vector structure, returns the
!> associated location. A second intent(out) optional argument kind
!> can be returned if the model has more than one type of field (for
!> instance temperature and zonal wind component). This interface is
!> required for all filter applications as it is required for computing
!> the distance between observations and state variables.


subroutine get_state_meta_data(index_in, location, var_type)

integer(i8),         intent(in)  :: index_in
type(location_type), intent(out) :: location
integer,             intent(out), optional :: var_type

real(r8) :: lat, lon, depth
integer :: lon_index, lat_index, depth_index, local_var, var_id

if ( .not. module_initialized ) call static_init_model

call get_model_variable_indices(index_in, lon_index, lat_index, depth_index, var_id=var_id)
local_var = get_kind_index(domain_id, var_id)

if (is_on_ugrid(local_var)) then
   lon = ULON(lon_index, lat_index)
   lat = ULAT(lon_index, lat_index)
else
   lon = TLON(lon_index, lat_index)
   lat = TLAT(lon_index, lat_index)
endif

if (local_var == QTY_SEA_SURFACE_HEIGHT) then
   depth = 0.0_r8
else
   depth = ZC(depth_index)
endif

if (debug > 5) print *, 'lon, lat, depth = ', lon, lat, depth

location = set_location(lon, lat, depth, VERTISHEIGHT)

if (present(var_type)) then
   var_type = local_var
   if(is_dry_land(var_type, lon_index, lat_index, depth_index)) then
      var_type = QTY_DRY_LAND
   endif
endif

end subroutine get_state_meta_data


!------------------------------------------------------------------
!> Given an integer index into the state vector structure, returns the
!> type, taking into account the ocean bottom and dry land.


subroutine get_state_kind_inc_dry(index_in, var_type)

integer(i8), intent(in)  :: index_in
integer,     intent(out) :: var_type

integer :: lon_index, lat_index, depth_index, var_id

if ( .not. module_initialized ) call static_init_model

call get_model_variable_indices(index_in, lon_index, lat_index, depth_index, var_id=var_id)
var_type = get_kind_index(domain_id, var_id)

! if on land or below ocean floor, replace type with dry land.
if(is_dry_land(var_type, lon_index, lat_index, depth_index)) then
   var_type = QTY_DRY_LAND
endif

end subroutine get_state_kind_inc_dry


!------------------------------------------------------------------
!> Shutdown and clean-up.


subroutine end_model()

! assume if one is allocated, they all were.  if no one ever
! called the init routine, don't try to dealloc something that
! was never alloc'd.
if (allocated(ULAT)) deallocate(ULAT, ULON, TLAT, TLON, KMT, KMU)
if (allocated(ZC))   deallocate(ZC, ZG, pressure)
if (allocated(MDT))  deallocate(MDT)

call finalize_quad_interp(interp_t_grid)
call finalize_quad_interp(interp_u_grid)

end subroutine end_model


!------------------------------------------------------------------
!> Writes the model-specific attributes to a netCDF file.
!> This includes coordinate variables and some metadata, but NOT
!> the model state vector.


subroutine nc_write_model_atts( ncid, domain_id ) 

integer, intent(in)  :: ncid      ! netCDF file identifier
integer, intent(in) :: domain_id

character(len=*), parameter :: routine = 'nc_write_model_atts'

if ( .not. module_initialized ) call static_init_model

! Write Global Attributes 

call nc_begin_define_mode(ncid)

call nc_add_global_creation_time(ncid)

call nc_add_global_attribute(ncid, "model_source",   source)
call nc_add_global_attribute(ncid, "model_revision", revision)
call nc_add_global_attribute(ncid, "model_revdate",  revdate)

call nc_add_global_attribute(ncid, "model", "POP")

! Write the Grid - at some point make this optional to save
! output file space.
if (.true.) then
   call output_grid(ncid)
endif

call nc_synchronize_file(ncid)

end subroutine nc_write_model_atts


!------------------------------------------------------------------
!> Perturbs state copies for generating initial ensembles.
!> A model may choose to provide a NULL INTERFACE by returning
!> .false. for the interf_provided argument. This indicates to
!> the filter that if it needs to generate perturbed states, it
!> may do so by adding a perturbation to each model state 
!> variable independently. The interf_provided argument
!> should be returned as .true. if the model wants to do its own
!> perturbing of states.
!>@todo FIXME pert_amp is not used ... should it be? Seems like there are 
!>multiple places where model_perturbation_amplitude or some equivalent is specified.


subroutine pert_model_copies(state_ens_handle, ens_size, pert_amp, interf_provided)

type(ensemble_type), intent(inout) :: state_ens_handle
integer,             intent(in)    :: ens_size
real(r8),            intent(in)    :: pert_amp
logical,             intent(out)   :: interf_provided

integer     :: var_type
integer     :: j,i 
integer(i8) :: dart_index

! Storage for a random sequence for perturbing a single initial state
type(random_seq_type) :: random_seq

if ( .not. module_initialized ) call static_init_model

interf_provided = .true.

! Initialize random number sequence
call init_random_seq(random_seq, my_task_id())

! only perturb the actual ocean cells; leave the land and
! ocean floor values alone.
do i=1,state_ens_handle%my_num_vars
   dart_index = state_ens_handle%my_vars(i)
   call get_state_kind_inc_dry(dart_index, var_type)
   do j=1, ens_size
      if (var_type /= QTY_DRY_LAND) then
         state_ens_handle%copies(j,i) = random_gaussian(random_seq, &
            state_ens_handle%copies(j,i), &
            model_perturbation_amplitude)

      endif
   enddo
enddo

end subroutine pert_model_copies


!------------------------------------------------------------------


subroutine get_gridsize(num_x, num_y, num_z)
integer, intent(out) :: num_x, num_y, num_z

! public utility routine.

if ( .not. module_initialized ) call static_init_model

 num_x = Nx
 num_y = Ny
 num_z = Nz

end subroutine get_gridsize


!------------------------------------------------------------------
!> returns true if this point is below the ocean floor or if it is
!> on land.


function is_dry_land(obs_type, lon_index, lat_index, hgt_index)

integer, intent(in)  :: obs_type
integer, intent(in)  :: lon_index, lat_index, hgt_index
logical              :: is_dry_land

logical :: is_ugrid

if ( .not. module_initialized ) call static_init_model

is_dry_land = .FALSE.    ! start out thinking everything is wet.

is_ugrid = is_on_ugrid(obs_type)
if ((      is_ugrid .and. hgt_index > KMU(lon_index, lat_index)) .or. &
    (.not. is_ugrid .and. hgt_index > KMT(lon_index, lat_index))) then
   is_dry_land = .TRUE.
   return
endif

end function is_dry_land


!------------------------------------------------------------------
!> returns true if U, V -- everything else is on T grid


function is_on_ugrid(obs_type)

integer, intent(in) :: obs_type
logical             :: is_on_ugrid

if ( .not. module_initialized ) call static_init_model

is_on_ugrid = .FALSE.

if ((obs_type == QTY_U_CURRENT_COMPONENT)  .or.  &
    (obs_type == QTY_V_CURRENT_COMPONENT)) is_on_ugrid = .TRUE.

end function is_on_ugrid


!------------------------------------------------------------------
!> Write the grid to a netcdf file for checking.


subroutine write_grid_netcdf()

integer :: ncid
character(len=*), parameter :: routine = 'write_grid_netcdf'

if ( .not. module_initialized ) call static_init_model

ncid = nc_create_file('dart_grid.nc', routine)

call output_grid(ncid)

call nc_close_file(ncid, routine)

end subroutine write_grid_netcdf


!------------------------------------------------------------------
!> code that actually writes the grid info to a netcdf file

subroutine output_grid(ncid)

integer, intent(in) :: ncid

character(len=*), parameter :: routine = 'output_grid'

! Define the new dimensions IDs

call nc_define_dimension(ncid, 'i', Nx, routine)   ! Nlon
call nc_define_dimension(ncid, 'j', Ny, routine)   ! Nlat
call nc_define_dimension(ncid, 'k', Nz, routine)   ! Ndepth

! Create the Coordinate Variables and the Attributes
! The contents will be written in a later block of code.

! U,V Grid Longitudes
call nc_define_real_variable(ncid, 'ULON', (/ 'i', 'j' /), routine)

call nc_add_attribute_to_variable(ncid, 'ULON', 'long_name', 'longitudes of U,V grid', routine)
call nc_add_attribute_to_variable(ncid, 'ULON', 'cartesian_axis', 'X', routine)
call nc_add_attribute_to_variable(ncid, 'ULON', 'units', 'degrees_east', routine)
call nc_add_attribute_to_variable(ncid, 'ULON', 'valid_range', (/ 0.0_r8, 360.0_r8 /), routine)

! U,V Grid Latitudes
call nc_define_real_variable(ncid, 'ULAT', (/ 'i', 'j' /), routine)

call nc_add_attribute_to_variable(ncid, 'ULAT', 'long_name', 'latitudes of U,V grid', routine)
call nc_add_attribute_to_variable(ncid, 'ULAT', 'cartesian_axis', 'Y', routine)
call nc_add_attribute_to_variable(ncid, 'ULAT', 'units', 'degrees_north', routine)
call nc_add_attribute_to_variable(ncid, 'ULAT', 'valid_range', (/ -90.0_r8, 90.0_r8 /), routine)

! S,T,PSURF Grid Longitudes
call nc_define_real_variable(ncid, 'TLON', (/ 'i', 'j' /), routine)

call nc_add_attribute_to_variable(ncid, 'TLON', 'long_name', 'longitudes of S,T,... grid', routine)
call nc_add_attribute_to_variable(ncid, 'TLON', 'cartesian_axis', 'X', routine)
call nc_add_attribute_to_variable(ncid, 'TLON', 'units', 'degrees_east', routine)
call nc_add_attribute_to_variable(ncid, 'TLON', 'valid_range', (/ 0.0_r8, 360.0_r8 /), routine)

! S,T,PSURF Grid Latitudes
call nc_define_real_variable(ncid, 'TLAT', (/ 'i', 'j' /), routine)

call nc_add_attribute_to_variable(ncid, 'TLAT', 'long_name', 'latitudes of S,T,... grid', routine)
call nc_add_attribute_to_variable(ncid, 'TLAT', 'cartesian_axis', 'Y', routine)
call nc_add_attribute_to_variable(ncid, 'TLAT', 'units', 'degrees_north', routine)
call nc_add_attribute_to_variable(ncid, 'TLAT', 'valid_range', (/ -90.0_r8, 90.0_r8 /), routine)

! Depths
call nc_define_real_variable(ncid, 'ZG', 'k', routine)

call nc_add_attribute_to_variable(ncid, 'ZG', 'long_name', 'depth at grid edges', routine)
call nc_add_attribute_to_variable(ncid, 'ZG', 'cartesian_axis', 'Z', routine)
call nc_add_attribute_to_variable(ncid, 'ZG', 'units', 'meters', routine)
call nc_add_attribute_to_variable(ncid, 'ZG', 'positive', 'down', routine)
call nc_add_attribute_to_variable(ncid, 'ZG', 'comment', &
               'more positive is closer to the center of the earth', routine)

call nc_define_real_variable(ncid, 'ZC', 'k', routine)

call nc_add_attribute_to_variable(ncid, 'ZC', 'long_name', 'depth at grid centroids', routine)
call nc_add_attribute_to_variable(ncid, 'ZC', 'cartesian_axis', 'Z', routine)
call nc_add_attribute_to_variable(ncid, 'ZC', 'units', 'meters', routine)
call nc_add_attribute_to_variable(ncid, 'ZC', 'positive', 'down', routine)
call nc_add_attribute_to_variable(ncid, 'ZC', 'comment', &
               'more positive is closer to the center of the earth', routine)

! Depth masks
call nc_define_integer_variable(ncid, 'KMT', (/ 'i', 'j' /), routine)
              
call nc_add_attribute_to_variable(ncid, 'KMT', 'long_name', 'lowest valid depth index at grid centroids', routine)
call nc_add_attribute_to_variable(ncid, 'KMT', 'cartesian_axis', 'Z', routine)
call nc_add_attribute_to_variable(ncid, 'KMT', 'units', 'levels', routine)
call nc_add_attribute_to_variable(ncid, 'KMT', 'positive', 'down', routine)
call nc_add_attribute_to_variable(ncid, 'KMT', 'comment', &
               'more positive is closer to the center of the earth', routine)

call nc_define_integer_variable(ncid, 'KMU', (/ 'i', 'j' /), routine)
              
call nc_add_attribute_to_variable(ncid, 'KMU', 'long_name', 'lowest valid depth index at grid corners', routine)
call nc_add_attribute_to_variable(ncid, 'KMU', 'cartesian_axis', 'Z', routine)
call nc_add_attribute_to_variable(ncid, 'KMU', 'units', 'levels', routine)
call nc_add_attribute_to_variable(ncid, 'KMU', 'positive', 'down', routine)
call nc_add_attribute_to_variable(ncid, 'KMU', 'comment', &
               'more positive is closer to the center of the earth', routine)

! Finished with dimension/variable definitions, must end 'define' mode to fill.

call nc_end_define_mode(ncid)

! Fill the coordinate variables

call nc_put_variable(ncid, 'ULON', ULON, routine)
call nc_put_variable(ncid, 'ULAT', ULAT, routine)
call nc_put_variable(ncid, 'TLON', TLON, routine)
call nc_put_variable(ncid, 'TLAT', TLAT, routine)
call nc_put_variable(ncid, 'ZG',   ZG,   routine)
call nc_put_variable(ncid, 'ZC',   ZC,   routine)
call nc_put_variable(ncid, 'KMT',  KMT,   routine)
call nc_put_variable(ncid, 'KMU',  KMU,   routine)

end subroutine output_grid

!------------------------------------------------------------------


!------------------------------------------------------------------
!> Given a DART location (referred to as "base") and a set of candidate
!> locations & kinds (obs, obs_kind), returns the subset close to the
!> "base", their indices, and their distances to the "base" .
!>
!> This code doesn't use the default for the state because it wants to
!> mark state vector points which are dry land as 'far away' so they
!> aren't changed by the assimilation.

subroutine get_close_state(gc, base_loc, base_type, locs, loc_qtys, loc_indx, &
                          num_close, close_ind, dist, state_handle)

type(get_close_type),          intent(in)     :: gc
type(location_type),           intent(inout)  :: base_loc, locs(:)
integer,                       intent(in)     :: base_type, loc_qtys(:)
integer(i8),                   intent(in)     :: loc_indx(:)
integer,                       intent(out)    :: num_close, close_ind(:)
real(r8),            optional, intent(out)    :: dist(:)
type(ensemble_type), optional, intent(in)     :: state_handle

integer :: t_ind, k

! Initialize variables to missing status

num_close = 0
close_ind = -99
if (present(dist)) dist = 1.0e9   !something big and positive (far away)

! Get all the potentially close states but no dist (optional argument dist(:)
! is not present) This way, we are decreasing the number of distance
! computations that will follow.  This is a horizontal-distance operation and
! we don't need to have the relevant vertical coordinate information yet.

call loc_get_close_state(gc, base_loc, base_type, locs, loc_qtys, loc_indx, &
                         num_close, close_ind)

if (.not. present(dist)) return

! Loop over potentially close subset of state variables
do k = 1, num_close

   t_ind = close_ind(k)

   ! if dry land, leave original 1e9 value.  otherwise, compute real dist.
   if (loc_qtys(t_ind) /= QTY_DRY_LAND) then
      dist(k) = get_dist(base_loc, locs(t_ind), base_type, loc_qtys(t_ind))
   endif

enddo

end subroutine get_close_state


!------------------------------------------------------------------
!> Write the grid to an ascii file - in a format suitable for
!> subsequent use in the 'test_interpolation()' code.
!> write_grid_interptest is only possible after reading a real POP grid,
!> so static_init_model() must be called to gather the real POP grid.


subroutine write_grid_interptest()

integer  :: i, j
real(r8) :: rowmat(Nx,1), colmat(1,Ny), dmat(Nx,Ny)
real(r8) :: rtlon, rulon, rtlat, rulat, u_val, t_val

if ( .not. module_initialized ) call static_init_model

!----------------------------------------------------------------------
! Generate a 'Regular' grid with the same rough 'shape' as the dipole grid
!----------------------------------------------------------------------

open(unit=12, position='rewind', action='write', file='regular_grid_u')
open(unit=13, position='rewind', action='write', file='regular_grid_t')
open(unit=14, position='rewind', action='write', file='regular_grid_u_data')
open(unit=15, position='rewind', action='write', file='regular_grid_t_data')

write(12, *) Nx, Ny
write(13, *) Nx, Ny

! Have T-grid starting at 0 and U grid offset by half
do i = 1, Nx
   rtlon = (i - 1.0_r8) * 360.0_r8 / Nx
   rulon = (i - 0.5_r8) * 360.0_r8 / Nx
   do j = 1, Ny
      rtlat = -90.0_r8 + (j - 1.0_r8) * 180.0_r8 / Ny
      rulat = -90.0_r8 + (j - 0.5_r8) * 180.0_r8 / Ny
      write(12, *) i, j, rulon, rulat
      write(13, *) i, j, rtlon, rtlat
      ! Now add some wave pattern data 
      u_val = sin(3.0_r8*(rulat + 11.0_r8)*2.0_r8*PI/360.0_r8) * &
              sin(4.0_r8*(rulon + 17.0_r8)*2.0_r8*PI/360.0_r8)
      t_val = sin(3.0_r8*(rtlat + 11.0_r8)*2.0_r8*PI/360.0_r8) * &
              sin(4.0_r8*(rtlon + 17.0_r8)*2.0_r8*PI/360.0_r8)
      write(14, *) rulon, rulat, u_val
      write(15, *) rtlon, rtlat, t_val
   enddo
enddo

close(unit=12)
close(unit=13)
close(unit=14)
close(unit=15)

!----------------------------------------------------------------------
! POP grid (dipole) next
!----------------------------------------------------------------------

open(unit=12, position='rewind', action='write', file='dipole_grid_u')
open(unit=13, position='rewind', action='write', file='dipole_grid_t')
open(unit=14, position='rewind', action='write', file='dipole_grid_u_data')
open(unit=15, position='rewind', action='write', file='dipole_grid_t_data')

write(12, *) Nx, Ny
write(13, *) Nx, Ny

rowmat(:,1) = cos(PI * real((/ (i,i=0,Nx-1) /),r8) / Nx);
colmat(1,:) = sin(PI * real((/ (i,i=0,Ny-1) /),r8) / Ny);
dmat        = matmul(rowmat,colmat)

do i = 1, Nx
   do j = 1, Ny
      write(12, *) i, j, ULON(i,j), ULAT(i,j)
      write(13, *) i, j, TLON(i,j), TLAT(i,j)
      write(14, *)       ULON(i,j), ULAT(i,j), dmat(i, j)
      write(15, *)       TLON(i,j), TLAT(i,j), dmat(i, j)
   enddo
enddo

close(unit=12)
close(unit=13)
close(unit=14)
close(unit=15)

end subroutine write_grid_interptest


!------------------------------------------------------------------


subroutine test_interpolation(test_casenum)
 integer, intent(in) :: test_casenum

! Helen has destroyed this for now.


end subroutine test_interpolation


!------------------------------------------------------------------
!> use potential temp, depth, and salinity to compute a sensible (in-situ)
!> temperature


subroutine compute_temperature(state_handle, ens_size, llon, llat, lheight, expected_obs, istatus)

type(ensemble_type), intent(in)  :: state_handle
integer,             intent(in)  :: ens_size
real(r8),            intent(in)  :: llon, llat, lheight
real(r8),            intent(out) :: expected_obs(ens_size)
integer,             intent(out) :: istatus(ens_size)

integer  :: hstatus, hgt_bot, hgt_top
real(r8) :: hgt_fract
real(r8) :: salinity_val(ens_size), potential_temp(ens_size), pres_val(ens_size)
integer  :: temp_status(ens_size)
integer  :: e
integer  :: varid_salt, varid_temp

expected_obs(:) = MISSING_R8
istatus = 99

! Get the bounding vertical levels and the fraction between bottom and top
!> @todo are the heights different for each ensemble member?
call height_bounds(lheight, Nz, ZC, hgt_bot, hgt_top, hgt_fract, hstatus)
if(hstatus /= 0) then
   istatus = 12
   return
endif

varid_salt = get_varid_from_kind(domain_id, QTY_SALINITY)
varid_temp = get_varid_from_kind(domain_id, QTY_POTENTIAL_TEMPERATURE)

! salinity and potential temperature must both be in the state vector
if (varid_salt < 0 .or. varid_temp < 0) then
   istatus = 16
   return
endif

! salinity - in msu (kg/kg).  converter will want psu (g/kg).
call do_interp(state_handle, ens_size, varid_salt, hgt_bot, hgt_top, hgt_fract, llon, llat, &
               QTY_SALINITY, salinity_val, temp_status)
 istatus = temp_status

if(all(istatus /= 0)) return
if (debug > 8) print *, 'salinity: ', salinity_val

! potential temperature - degrees C.
call do_interp(state_handle, ens_size, varid_temp, hgt_bot, hgt_top, hgt_fract, llon, llat, &
               QTY_POTENTIAL_TEMPERATURE, potential_temp, temp_status)
do e = 1, ens_size
   if(temp_status(e) /= 0) istatus(e) = temp_status(e)
enddo

if(all(istatus /= 0)) return
if (debug > 8) print *, 'potential temp: ', potential_temp

! compute pressure at location between given levels.  these values are in bars;
! the convert routine wants decibars as pressure input.  hgt_fract is 0 at bottom, 1 at top
pres_val = pressure(hgt_bot) + hgt_fract * (pressure(hgt_top) - pressure(hgt_bot))
if (debug > 8) then
   print *, 'local pressure: ', pres_val
   print *, 'bot, top, press: ', hgt_bot, pressure(hgt_bot), &
                                 hgt_top, pressure(hgt_top), pres_val
endif

! and finally, convert to sensible (in-situ) temperature.
! potential temp in degrees C, pressure in decibars, salinity in psu or pss (g/kg).

!> @todo should this vectorize inside insitu_temp?
do e = 1, ens_size
   call insitu_temp(potential_temp(e), salinity_val(e)*1000.0_r8, pres_val(e)*10.0_r8, expected_obs(e))
   if (debug > 2) print *, 's,pt,pres,t: ', salinity_val(e), potential_temp(e), pres_val(e), expected_obs(e)
enddo

end subroutine compute_temperature


!------------------------------------------------------------------
!> do a 2d horizontal interpolation for the value at the bottom level, 
!> then again for the top level, then do a linear interpolation in the 
!> vertical to get the final value.


subroutine do_interp(state_handle, ens_size, var_id, hgt_bot, hgt_top, hgt_fract, &
                     llon, llat, obs_type, expected_obs, istatus)

type(ensemble_type), intent(in) :: state_handle
integer,             intent(in) :: ens_Size
integer,             intent(in) :: var_id  ! state variable in domain_id
integer,             intent(in) :: hgt_bot, hgt_top
real(r8),            intent(in) :: hgt_fract, llon, llat
integer,             intent(in) :: obs_type
real(r8),           intent(out) :: expected_obs(ens_size)
integer,            intent(out) :: istatus(ens_size)

real(r8)    :: bot_val(ens_size), top_val(ens_size)
integer     :: e
integer     :: temp_status(ens_size)


! Interpolate horizontally on the bottom level.  Do bottom first in case
!  it is below the ocean floor; can avoid the second horizontal interpolation.

call lon_lat_interpolate(state_handle, ens_size, var_id, llon, llat, obs_type, hgt_bot, bot_val, temp_status)
! Failed istatus from interpolate means give up
istatus = temp_status
if(all(istatus /= 0)) return
if (debug > 6) &
   print *, 'bot_val = ', bot_val

! Interpolate horizontally on the top level.

call lon_lat_interpolate(state_handle, ens_size, var_id, llon, llat, obs_type, hgt_top, top_val, temp_status)
do e = 1, ens_size
   if(temp_status(e) /= 0) istatus(e) = temp_status(e)
enddo
! Failed istatus from interpolate means give up
if(all(istatus /= 0)) return
if (debug > 6) &
   print *, 'top_val = ', top_val

! Then weight them by the vertical fraction and return
expected_obs = bot_val + hgt_fract * (top_val - bot_val)
if (debug > 2) print *, 'do_interp: interp val = ',expected_obs


end subroutine do_interp


!------------------------------------------------------------------


subroutine insitu_temp(potemp, s, lpres, insitu_t)

real(r8), intent(in)  :: potemp, s, lpres
real(r8), intent(out) :: insitu_t

! CODE FROM POP MODEL -
! nsc 1 nov 2012:  i have taken the original subroutine with call:
!  subroutine dpotmp(press,temp,s,rp,potemp)
! and removed the original 'press' argument (setting it to 0.0 below)
! and renamed temp -> potemp, and potemp -> insitu_t
! i also reordered the args to be a bit more logical.  now you specify:
! potential temp, salinity, local pressure in decibars, and you get
! back in-situ temperature (called sensible temperature in the atmosphere;
! what a thermometer would measure).  the original (F77 fixed format) code
! had a computed goto which is deprecated/obsolete.  i replaced it with 
! a set of 'if() then else if()' lines.  i did try to not alter the original
! code so much it wasn't recognizable anymore.
!
!  aliciak note: rp = 0 and press = local pressure as function of depth
!  will return potemp given temp.
!  the trick here that if you make rp = local pressure and press = 0.0, 
!  and put potemp in the "temp" variable , it will return insitu temp in the 
!  potemp variable.

! an example figure of the relationship of potential temp and in-situ temp
! at depth:  http://oceanworld.tamu.edu/resources/ocng_textbook/chapter06/chapter06_05.htm
! see the 'potential temperature' section (note graph starts at -1000m)

!     title:
!     *****

!       insitu_temp  -- calculate sensible (in-situ) temperature from 
!                       local pressure, salinity, and potential temperature

!     purpose:
!     *******

!       to calculate sensible temperature, taken from a converter that
!       went from sensible/insitu temperature to potential temperature
!
!       ref: N.P. Fofonoff
!            Deep Sea Research
!            in press Nov 1976

!     arguments:
!     **********

!       potemp     -> potential temperature in celsius degrees
!       s          -> salinity pss 78
!       lpres      -> local pressure in decibars
!       insitu_t   <- in-situ (sensible) temperature (deg c)


!     local variables:
!     *********

integer  :: i,j,n
real(r8) :: dp,p,q,r1,r2,r3,r4,r5,s1,t,x

!     code:
!     ****

      s1 = s - 35.0_r8
      p  = 0.0_r8
      t  = potemp

      dp = lpres - p
      n  = int (abs(dp)/1000.0_r8) + 1
      dp = dp/n

      do i=1,n
         do j=1,4

            r1 = ((-2.1687e-16_r8 * t + 1.8676e-14_r8) * t - 4.6206e-13_r8) * p
            r2 = (2.7759e-12_r8*t - 1.1351e-10_r8) * s1
            r3 = ((-5.4481e-14_r8 * t + 8.733e-12_r8) * t - 6.7795e-10_r8) * t
            r4 = (r1 + (r2 + r3 + 1.8741e-8_r8)) * p + (-4.2393e-8_r8 * t+1.8932e-6_r8) * s1
            r5 = r4 + ((6.6228e-10_r8 * t-6.836e-8_r8) * t + 8.5258e-6_r8) * t + 3.5803e-5_r8

            x  = dp*r5

            if (j == 1) then
               t = t + 0.5_r8 * x
               q = x
               p = p + 0.5_r8 * dp
          
            else if (j == 2) then
               t = t + 0.29298322_r8 * (x-q)
               q = 0.58578644_r8 * x + 0.121320344_r8 * q
   
            else if (j == 3) then
               t = t + 1.707106781_r8 * (x-q)
               q = 3.414213562_r8*x - 4.121320344_r8*q
               p = p + 0.5_r8*dp

            else ! j must == 4
               t = t + (x - 2.0_r8 * q) / 6.0_r8

            endif
   
         enddo ! j loop
      enddo ! i loop

      insitu_t = t

if (debug > 2) print *, 'potential temp, salinity, local pressure -> sensible temp'
if (debug > 2) print *, potemp, s, lpres, insitu_t

!       potemp     -> potential temperature in celsius degrees
!       s          -> salinity pss 78
!       lpres      -> local pressure in decibars
!       insitu_t   <- in-situ (sensible) temperature (deg c)

end subroutine insitu_temp


!------------------------------------------------------------------


subroutine dpth2pres(nd, depth, pressure)

integer,  intent(in)  :: nd
real(r8), intent(in)  :: depth(nd)
real(r8), intent(out) :: pressure(nd)

!  description:
!  this function computes pressure in bars from depth in meters
!  using a mean density derived from depth-dependent global 
!  average temperatures and salinities from levitus 1994, and 
!  integrating using hydrostatic balance.
! 
!  references:
! 
!  levitus, s., r. burgett, and t.p. boyer, world ocean atlas 
!  volume 3: salinity, noaa atlas nesdis 3, us dept. of commerce, 1994.
! 
!  levitus, s. and t.p. boyer, world ocean atlas 1994, volume 4:
!  temperature, noaa atlas nesdis 4, us dept. of commerce, 1994.
! 
!  dukowicz, j. k., 2000: reduction of pressure and pressure
!  gradient errors in ocean simulations, j. phys. oceanogr., submitted.

!  input parameters:
!  nd     - size of arrays
!  depth  - depth in meters. no units check is made

!  output parameters:
!  pressure - pressure in bars 

!  local variables & parameters:
integer :: n
real(r8), parameter :: c1 = 1.0_r8

! -----------------------------------------------------------------------
!  convert depth in meters to pressure in bars
! -----------------------------------------------------------------------

      do n=1,nd
         pressure(n) = 0.059808_r8*(exp(-0.025_r8*depth(n)) - c1)  &
                     + 0.100766_r8*depth(n) + 2.28405e-7_r8*depth(n)**2
      end do

if (debug > 2 .and. do_output()) then
   print *, 'depth->pressure conversion table.  cols are: N, depth(m), pressure(bars)'
   do n=1,nd
      print *, n, depth(n), pressure(n)
   enddo
endif

end subroutine dpth2pres


!--------------------------------------------------------------------
!> read the time from the input file
!> Stolen from pop model_mod.f90 restart_to_sv

function read_model_time(filename)

character(len=*), intent(in) :: filename
type(time_type) :: read_model_time

integer :: ncid !< netcdf file id
integer :: iyear, imonth, iday, ihour, iminute, isecond
character(len=*), parameter :: routine = "read_model_time"

if ( .not. module_initialized ) call static_init_model

if ( .not. file_exist(filename) ) then
   write(string1,*) 'cannot open file ', trim(filename),' for reading.'
   call error_handler(E_ERR,'read_model_time',string1,source,revision,revdate)
endif

ncid = nc_open_file_readonly(filename, routine)

call nc_get_global_attribute(ncid, 'iyear',   iyear,   routine)
call nc_get_global_attribute(ncid, 'imonth',  imonth,  routine)
call nc_get_global_attribute(ncid, 'iday',    iday,    routine)
call nc_get_global_attribute(ncid, 'ihour',   ihour,   routine)
call nc_get_global_attribute(ncid, 'iminute', iminute, routine)
call nc_get_global_attribute(ncid, 'isecond', isecond, routine)

! FIXME: we don't allow a real year of 0 - add one for now, but
! THIS MUST BE FIXED IN ANOTHER WAY!
if (iyear == 0) then
  call error_handler(E_MSG, 'read_model_time', &
                     'WARNING!!!   year 0 not supported; setting to year 1')
  iyear = 1
endif

read_model_time = set_date(iyear, imonth, iday, ihour, iminute, isecond)

call nc_close_file(ncid)

end function read_model_time


!--------------------------------------------------------------------
!> write time to the output file
!> this is only called when creating a file from scratch


subroutine write_model_time(ncid, dart_time)

integer,         intent(in) :: ncid
type(time_type), intent(in) :: dart_time

integer :: iyear, imonth, iday, ihour, iminute, isecond
character(len=*), parameter :: routine = "write_model_time"

if ( .not. module_initialized ) call static_init_model

call get_date(dart_time, iyear, imonth, iday, ihour, iminute, isecond)

call nc_begin_define_mode(ncid, routine)

call nc_add_global_attribute(ncid, 'iyear',   iyear,   routine)
call nc_add_global_attribute(ncid, 'imonth',  imonth,  routine)
call nc_add_global_attribute(ncid, 'iday',    iday,    routine)
call nc_add_global_attribute(ncid, 'ihour',   ihour,   routine)
call nc_add_global_attribute(ncid, 'iminute', iminute, routine)
call nc_add_global_attribute(ncid, 'isecond', isecond, routine)

call nc_end_define_mode(ncid, routine)

end subroutine write_model_time


!--------------------------------------------------------------------
!> pass the vertical localization coordinate to assim_tools_mod


function query_vert_localization_coord()

integer :: query_vert_localization_coord

!>@todo FIXME ... pass the right value ... VERTISHEIGHT
query_vert_localization_coord = 1 ! any old value

end function query_vert_localization_coord


!--------------------------------------------------------------------
!> This is used in the filter_assim. The vertical conversion is done using the 
!> mean state.
!> Calling this is a waste of time


subroutine vert_convert(state_handle, location, obs_kind, istatus)

type(ensemble_type), intent(in)  :: state_handle
type(location_type), intent(in)  :: location
integer,             intent(in)  :: obs_kind
integer,             intent(out) :: istatus

istatus = 0

end subroutine vert_convert


!------------------------------------------------------------------
!> Default state_variables from the original pop model_mod.  Must
!> keep in the same order to be consistent with previous versions.


subroutine use_default_state_variables( state_variables )

character(len=*),  intent(inout) :: state_variables(:)

! strings must all be the same length for the gnu compiler
state_variables( 1:15 ) = &
   (/ 'SALT_CUR                  ', 'QTY_SALINITY              ', 'UPDATE                    ', &
      'TEMP_CUR                  ', 'QTY_POTENTIAL_TEMPERATURE ', 'UPDATE                    ', &
      'UVEL_CUR                  ', 'QTY_U_CURRENT_COMPONENT   ', 'UPDATE                    ', &
      'VVEL_CUR                  ', 'QTY_V_CURRENT_COMPONENT   ', 'UPDATE                    ', &
      'PSURF_CUR                 ', 'QTY_SEA_SURFACE_PRESSURE  ', 'UPDATE                    ' /)

end subroutine use_default_state_variables

!------------------------------------------------------------------
! End of model_mod
!------------------------------------------------------------------

end module model_mod

