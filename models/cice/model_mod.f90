! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download

module model_mod

! This is the interface between the CICE ocean model and DART.
! author: C Bitz June 2016

! Modules that are absolutely required for use are listed
use              types_mod, only : r4, r8, i4, i8, SECPERDAY, MISSING_R8, rad2deg, &
                                   PI, metadatalength

use      time_manager_mod, only : time_type, set_time, set_date, get_date, get_time, &
                                  print_time, print_date, set_calendar_type, &
                                  operator(*),  operator(+), operator(-), &
                                  operator(>),  operator(<), operator(/), &
                                  operator(/=), operator(<=)

! location_mod is at rma-cice/location/xxx/location_mod.f90
! with the specific subdir set in path_names_xxx
! in our case, threed_sphere is the most appropriate choice
use          location_mod, only : location_type, get_dist, get_close_type,      &
                                  set_location, get_location,                   &
                                  get_close_obs,                                &
                                  loc_get_close_state => get_close_state,       &
                                  convert_vertical_obs, convert_vertical_state, &
                                  VERTISLEVEL  ! treat cat as vert level

use netcdf_utilities_mod, only : nc_add_global_attribute, nc_synchronize_file, nc_check, &
                                 nc_add_global_creation_time, nc_begin_define_mode, &
                                 nc_end_define_mode

use location_io_mod,      only :  nc_write_location_atts, nc_get_location_varids, &
                                  nc_write_location

use default_model_mod,     only : init_time, init_conditions, adv_1step, &
                                  nc_write_model_vars, parse_variables, &
                                  MAX_STATE_VARIABLE_FIELDS

use         utilities_mod, only : register_module, error_handler,               &
                                  E_ERR, E_MSG, nmlfileunit, get_unit,  &
                                  do_output, to_upper, logfileunit,   &
                                  find_namelist_in_file, check_namelist_read,   &
                                  file_exist, find_textfile_dims, file_to_text, &
                                  do_nml_file, do_nml_term

! to add more kinds, edit ../../obs_kind/DEFAULT_obs_kind_mod.F90
use          obs_kind_mod, only : QTY_SEAICE_AGREG_CONCENTR  , &  
                                  QTY_SEAICE_AGREG_VOLUME    , &
                                  QTY_SEAICE_AGREG_SNOWVOLUME, &
                                  QTY_SEAICE_AGREG_THICKNESS , &
                                  QTY_SEAICE_AGREG_SNOWDEPTH , &
                                  QTY_SEAICE_CATEGORY        , &
                                  QTY_U_SEAICE_COMPONENT     , &
                                  QTY_V_SEAICE_COMPONENT     , &
                                  QTY_SEAICE_ALBEDODIRVIZ    , &
                                  QTY_SEAICE_ALBEDODIRNIR    , &
                                  QTY_SEAICE_ALBEDOINDVIZ    , &
                                  QTY_SEAICE_ALBEDOINDNIR    , &
                                  QTY_SEAICE_CONCENTR        , &
                                  QTY_SEAICE_VOLUME          , &
                                  QTY_SEAICE_SNOWVOLUME      , &
                                  QTY_SEAICE_SURFACETEMP     , &
                                  QTY_SEAICE_FIRSTYEARAREA   , &
                                  QTY_SEAICE_ICEAGE          , &
                                  QTY_SEAICE_LEVELAREA       , &
                                  QTY_SEAICE_LEVELVOLUME     , &
                                  QTY_SEAICE_MELTPONDAREA    , &
                                  QTY_SEAICE_MELTPONDDEPTH   , &
                                  QTY_SEAICE_MELTPONDLID     , &
                                  QTY_SEAICE_MELTPONDSNOW    , &
                                  QTY_SEAICE_SALINITY001     , &
                                  QTY_SEAICE_SALINITY002     , &
                                  QTY_SEAICE_SALINITY003     , &
                                  QTY_SEAICE_SALINITY004     , &
                                  QTY_SEAICE_SALINITY005     , &
                                  QTY_SEAICE_SALINITY006     , &
                                  QTY_SEAICE_SALINITY007     , &
                                  QTY_SEAICE_SALINITY008     , &
                                  QTY_SEAICE_ICEENTHALPY001  , &
                                  QTY_SEAICE_ICEENTHALPY002  , &
                                  QTY_SEAICE_ICEENTHALPY003  , &
                                  QTY_SEAICE_ICEENTHALPY004  , &
                                  QTY_SEAICE_ICEENTHALPY005  , &
                                  QTY_SEAICE_ICEENTHALPY006  , &
                                  QTY_SEAICE_ICEENTHALPY007  , &
                                  QTY_SEAICE_ICEENTHALPY008  , &
                                  QTY_SEAICE_SNOWENTHALPY001 , &
                                  QTY_SEAICE_SNOWENTHALPY002 , &
                                  QTY_SEAICE_SNOWENTHALPY003 , &
                                  QTY_DRY_LAND               , &
                                  QTY_SOM_TEMPERATURE        , &
                                  QTY_SEAICE_FY              , &
                                  QTY_SEAICE_AGREG_FY        , &
                                  QTY_SEAICE_AGREG_SURFACETEMP,&
                                  get_index_for_quantity     , &
                                  get_name_for_quantity

use     mpi_utilities_mod, only : my_task_id, task_count

use        random_seq_mod, only : random_seq_type, init_random_seq, random_gaussian

use         dart_cice_mod, only : set_model_time_step,               &
                                  get_horiz_grid_dims,               &
                                  get_ncat_dim,                      &
                                  read_horiz_grid, read_topography,  &
                                  get_cice_restart_filename,         &
                                  set_binary_file_conversion

use  ensemble_manager_mod, only : ensemble_type

use distributed_state_mod, only : get_state

use   state_structure_mod, only : add_domain, get_model_variable_indices, &
                                  get_num_variables, get_index_start, &
                                  get_num_dims, get_domain_size, state_structure_info, &
                                  get_varid_from_kind, get_kind_index

use        quad_utils_mod, only : quad_interp_handle, init_quad_interp, set_quad_coords, &
                                  finalize_quad_interp, quad_lon_lat_locate, &
                                  quad_lon_lat_evaluate, GRID_QUAD_FULLY_IRREGULAR, &
                                  QUAD_LOCATED_CELL_CENTERS, QUAD_LOCATED_CELL_CORNERS, &
                                  QUAD_INTERP_IDW

use typesizes
use netcdf 

implicit none
private

! these routines must be public and you cannot change
! the arguments - they will be called *from* the DART code.
! these routines have code in this module
public :: get_model_size,                &
          adv_1step,                     &
          get_state_meta_data,           &
          model_interpolate,             &
          shortest_time_between_assimilations, &
          static_init_model,             &
          read_model_time,               &
          nc_write_model_atts,           &
          write_model_time,              &
          get_close_state,               &
          end_model

! the code for these routines are in other modules
public :: init_time,                     &
          init_conditions,               &
          nc_write_model_vars,           &
          pert_model_copies,             &
          get_close_obs,                 &
          convert_vertical_obs,          &
          convert_vertical_state

! generally useful routines for various support purposes.
! the interfaces here can be changed as appropriate.

public :: get_cice_restart_filename, test_interpolation

! version controlled file description for error handling, do not edit
character(len=*), parameter :: source   = "$URL$"
character(len=*), parameter :: revision = "$Revision$"
character(len=*), parameter :: revdate  = "$Date$"

! message strings
character(len=512) :: string1
character(len=512) :: string2
character(len=512) :: string3

logical, save :: module_initialized = .false.

! Storage for a random sequence for perturbing a single initial state
type(random_seq_type) :: random_seq

! things which can/should be in the model_nml
integer  :: assimilation_period_days = 1
integer  :: assimilation_period_seconds = 0
real(r8) :: model_perturbation_amplitude = 0.2
logical  :: update_dry_cell_walls = .false.
character(len=metadatalength) :: model_state_variables(MAX_STATE_VARIABLE_FIELDS) = ' '
integer  :: debug = 0   ! turn up for more and more debug messages

! valid values:  native, big_endian, little_endian
character(len=64) :: binary_grid_file_format = 'big_endian'


! FIXME: currently the update_dry_cell_walls namelist value DOES
! NOTHING.  it needs additional code to detect the cells which are
! wet, but within 1 cell of the bottom/sides/etc.  

namelist /model_nml/  &
   assimilation_period_days,     &  ! for now, this is the timestep
   assimilation_period_seconds,  &
   model_perturbation_amplitude, &
   update_dry_cell_walls,        &
   model_state_variables,        &
   binary_grid_file_format,      &
   debug

!------------------------------------------------------------------
!
! The DART state vector (control vector) will consist of (from cice restart):  
! uvel(i,j), vvel(i,j)     ice velocity
! aicen(i,j,n)             area of ice (unitless, also called as conc. or frac.)
! vicen(i,j,n)             volume of ice (volume per unit area)
! vsnon(i,j,n)             volume of snow (volume per unit area)
! Tsfcn(i,j,n)             ice/snow surface temperature
! iage(i,j,n)              ice age (purely diagnostic)
! FY(i,j,n)                firstyear ice fraction of each cat area (purely diag.)
! alvl(i,j,n)    area of level ice (purely diagnostic)
! vlvl(i,j,n)    volume of level ice (purely diagnostic)
! swvdr(i,j)
! swvdf(i,j)
! swidr(i,j)
! swidf(i,j)
! apnd(i,j,n)    melt pond area fraction
! hpnd(i,j,n)    melt pond depth
! ipnd(i,j,n)    melt pond refrozen lid thickness
! dhs(i,j,n)     depth difference for snow on sea ice and pond ice
! sice001(i,j,n)           sea ice salinity per volume in each cat, layers 001-008
! qice001(i,j,n)           sea ice enthalpy per volume in each cat, layers 001-008
! qsno001(i,j,n)           snow enthalpy per snovol, layers 001-003

! The 4 main thermo variable names have 'ice' or 'sno' or 'sfc'
! with an 'n' at the end to indicate they are per category
! All are located at cell centers, except uvel, vvel are at grid cell corners.
!
! consider the 3 dimensions lat, lon, and cat
! so starting from POP code had to change vert dimension to cat throughout 
! 
! Additional variables can be read into the state vector using the 
! model_state_variables namelist by specifying the netcdf variable name
! dart kind string and an update string.  Currently the update string
! is not being used.
!------------------------------------------------------------------

! Grid parameters - the values will be read from a
! standard cice namelist and filled in here.

! grid counts for each field
! We should also make sure we never
! hardwire the value '5' anywhere - always refer to Ncat in loops.
integer :: Nx=-1, Ny=-1   ! size of the dipole (or irregular) grids. 
integer :: Ncat=-1        ! number of categories in ice-thickness dist

! These arrays store the longitude and latitude of the lower left corner of
! each of the dipole u quadrilaterals and t quadrilaterals.
real(r8), allocatable :: ULAT(:,:), ULON(:,:), TLAT(:,:), TLON(:,:)

! integer, lowest valid cell number in the vertical
integer, allocatable  :: KMT(:, :), KMU(:, :)

! real, depth of lowest valid cell (0 = land).  use only if KMT/KMU not avail.
real(r8), allocatable :: HT(:,:), HU(:,:)

real(r8)        :: endTime
real(r8)        :: ice_thermo_timestep = 3600.0_r4   ! hardwired in cice 
integer         :: timestepcount = 0
type(time_type) :: model_time, model_timestep

integer(i8) :: model_size    ! the state vector length

! Interpolation handles for the T grid (cell centers) and the U grid (cell
! corners).  Dipole and tripole grids are logically rectangular, so both are
! treated as fully irregular grids by quad_utils_mod.
type(quad_interp_handle), target :: interp_t_grid, interp_u_grid

! global domain id to be used by routines in state_structure_mod
integer :: domain_id


!------------------------------------------------------------------
contains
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
!   figure out model timestep (not really used in cice)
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
if (do_nml_file())  write(nmlfileunit, nml=model_nml)
if (do_nml_term()) write(     *     , nml=model_nml)

call set_calendar_type('Gregorian')

! Set the time step ... causes cice namelists to be read.
! Ensures model_timestep is multiple of 'ice_thermo_timestep'

model_timestep = set_model_time_step()

call get_time(model_timestep,ss,dd) ! set_time() assures the seconds [0,86400)

write(string1,*)'assimilation period is ',dd,' days ',ss,' seconds'
call error_handler(E_MSG,'static_init_model',string1,source,revision,revdate)

! BEFORE calling grid routines, set the endian-ness of the binary files if needed.
call set_binary_file_conversion(binary_grid_file_format)

! get data dimensions, then allocate space, then open the files
! and actually fill in the arrays.

call get_horiz_grid_dims(Nx, Ny)
call get_ncat_dim(Ncat)

! Allocate space for grid variables. 
allocate(ULAT(Nx,Ny), ULON(Nx,Ny), TLAT(Nx,Ny), TLON(Nx,Ny))
allocate( KMT(Nx,Ny),  KMU(Nx,Ny))
allocate(  HT(Nx,Ny),   HU(Nx,Ny))

! Fill them in.
! horiz grid initializes ULAT/LON, TLAT/LON as well.
! kmt initializes HT/HU if present in input file.

call read_horiz_grid(Nx, Ny, ULAT, ULON, TLAT, TLON)
call read_topography(Nx, Ny,  KMT,  KMU)

if (debug > 2) call write_grid_netcdf()     ! DEBUG only
if (debug > 2) call write_grid_interptest() ! DEBUG only

! in spite of the staggering, all grids are the same size
! and offset by half a grid cell.  4 are 3D and 2 are 2D.
!  e.g. aicen,vicen,vsnon = 256 x 225 x 5
!  e.g. uvel,vvel = 256 x 225 

if (do_output()) write(logfileunit, *) 'Using grid : Nx, Ny, Ncat = ', &
                                                     Nx, Ny, Ncat
if (do_output()) write(     *     , *) 'Using grid : Nx, Ny, Ncat = ', &
                                                     Nx, Ny, Ncat

! Initialize the interpolation routines
call setup_interpolation()

if ( model_state_variables(1) == ' ' ) then ! no model_state_variables namelist provided
   call use_default_state_variables( model_state_variables )
   string1 = 'model_nml:model_state_variables not specified - using default variables'
   call error_handler(E_MSG,'static_init_model',string1,source,revision,revdate)
endif

! Determine the shape of the variables from "cice.r.nc"
! The assimilate.csh, perfect_model.csh must ensure the cice restart file
! is linked to this filename.
! parse_variables converts the character table that was read in from
! model_nml:model_state_variables and returns a state_var_type that can be
! passed to add_domain
domain_id = add_domain('cice.r.nc', parse_variables(model_state_variables))

if (debug > 2) call state_structure_info(domain_id)

model_size = get_domain_size(domain_id)
if (do_output()) write(*,*) 'model_size = ', model_size

end subroutine static_init_model

!------------------------------------------------------------
! Set up the quad_utils_mod interpolation handles for the T and U grids.
!
! Both grids are treated as fully irregular (this covers dipole, tripole and
! regular lat/lon CICE grids) and use inverse distance weighting.
! Quads with a land corner are left out of the search: the mask passed to
! set_quad_coords is .true. for INVALID (land) points.
! Quads that contain or touch the North Pole are also left out; a location
! in one fails with QUAD_STATUS_POLE_EDGE (4) or QUAD_STATUS_POLE_INTERIOR (5).

subroutine setup_interpolation()

! T grid: tracer points at the cell centers
call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, Nx, Ny, QUAD_LOCATED_CELL_CENTERS, &
                      global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                      interp_handle=interp_t_grid, interp_method=QUAD_INTERP_IDW, &
                      exclude_pole_quads=.true.)
call set_quad_coords(interp_t_grid, TLON, TLAT, KMT == 0)

! U grid: velocity points at the cell corners
call init_quad_interp(GRID_QUAD_FULLY_IRREGULAR, Nx, Ny, QUAD_LOCATED_CELL_CORNERS, &
                      global=.true., spans_lon_zero=.true., pole_wrap=.true., &
                      interp_handle=interp_u_grid, interp_method=QUAD_INTERP_IDW, &
                      exclude_pole_quads=.true.)
call set_quad_coords(interp_u_grid, ULON, ULAT, KMU == 0)

end subroutine setup_interpolation

!------------------------------------------------------------------
!> Returns the number of items in the state vector

function get_model_size()
 integer(i8) :: get_model_size

if ( .not. module_initialized ) call static_init_model

get_model_size = model_size

end function get_model_size

!------------------------------------------------------------------

subroutine model_interpolate(state_handle, ens_size, location, obs_type, expected_obs, istatus)

 type(ensemble_type), intent(in) :: state_handle
 integer,             intent(in) :: ens_size
 type(location_type), intent(in) :: location
 integer,             intent(in) :: obs_type
 integer,            intent(out) :: istatus(ens_size)
 real(r8),           intent(out) :: expected_obs(ens_size) !< array of interpolated values

! Model interpolate will interpolate any state variable (all on tracer grid for now) to
! the given location given a state vector. The type of the variable being
! interpolated is obs_type since normally this is used to find the expected
! value of an observation at some location. The interpolated value is 
! returned in interp_val and istatus is 0 for success.

! Local storage
real(r8)       :: loc_array(3), llon, llat
integer(i8)    :: base_offset
integer        :: cat_index, cat_signal, icat, cat_signal_interm
real(r8)       :: expected_aggr_conc(ens_size) ! array of interpolated values

!Fei---need aicen*fyn to calculate the aggregate FY concentration------------
real(r8)       :: expected_conc(ens_size)
real(r8)       :: expected_fy(ens_size)
real(r8)       :: expected_tsfc(ens_size)
real(r8)       :: temp(ens_size)
real(r8)       :: temp1(ens_size)
!----------------------------------------------------------------------------

if ( .not. module_initialized ) call static_init_model

! Let's assume failure.  Set return val to missing, then the code can
! just set istatus to something indicating why it failed, and return.
! If the interpolation is good, the interp_val will be set to the 
! good value, and the last line here sets istatus to 0.
! make any error codes set here be in the 10s

expected_obs(:) = MISSING_R8     ! the DART bad value flag
istatus(:) = 99                ! unknown error

! Get the individual locations values
loc_array = get_location(location)
llon    = loc_array(1)
llat    = loc_array(2)
cat_index = int(loc_array(3))

! Special case. Only used when trying to determine the number of ice categories.
! Note the early return. The actual lat/lon is unimportant.

if (obs_type == QTY_SEAICE_CATEGORY) then
   if (cat_index <= Ncat) then
      istatus      = 0
      expected_obs = cat_index
      RETURN
   endif
endif

if (debug > 1) then
   print *, 'requesting interpolation of ', obs_type, ' at ', llon, llat, cat_index
endif

! The base_offset is the index of state vector that corresponds to 
! a variable block without regard to level or location, so it can be 
! viewed as pointing to first cat for cice 3d vars

! set the base_offset. for aggregate quantities set it to the start of the first
! category of the appropriate kind. set the cat_signal that will be passed into 
! the lon_lat_interpolate() routine
! cat_signal says whether to aggregate multiple categories into a sum, interpolate a 3d var 
! on a particular level, or interpolate a simple 2d variable.
SELECT CASE (obs_type)
   CASE (QTY_SEAICE_AGREG_THICKNESS )  ! these kinds require aggregating 3D vars to make a 2D var
      cat_signal = -1 ! for extra special procedure to aggregate
      base_offset = get_index_start(domain_id, get_varid_from_kind(domain_id, QTY_SEAICE_VOLUME))  
   CASE (QTY_SEAICE_AGREG_SNOWDEPTH )  ! these kinds require aggregating 3D vars to make a 2D var
      cat_signal = -1 ! for extra special procedure to aggregate
      base_offset = get_index_start(domain_id, get_varid_from_kind(domain_id, QTY_SEAICE_SNOWVOLUME))  
   CASE (QTY_SEAICE_AGREG_CONCENTR )   ! these kinds require aggregating a 3D var to make a 2D var
      cat_signal = 0 ! for aggregate variable, send signal to lon_lat_interp
      base_offset = get_index_start(domain_id, get_varid_from_kind(domain_id, QTY_SEAICE_CONCENTR))  
   CASE (QTY_SEAICE_AGREG_VOLUME   )   ! these kinds require aggregating a 3D var to make a 2D var
      cat_signal = 0 ! for aggregate variable, send signal to lon_lat_interp
      base_offset = get_index_start(domain_id, get_varid_from_kind(domain_id, QTY_SEAICE_VOLUME))  
   CASE (QTY_SEAICE_AGREG_SNOWVOLUME ) ! these kinds require aggregating a 3D var to make a 2D var
      cat_signal = 0 ! for aggregate variable, send signal to lon_lat_interp
      base_offset = get_index_start(domain_id, get_varid_from_kind(domain_id, QTY_SEAICE_SNOWVOLUME))  
   CASE (QTY_SEAICE_AGREG_SURFACETEMP) ! FEI need aicen to average the temp, have not considered open water temp yet
      cat_signal = -3
      base_offset = get_index_start(domain_id, get_varid_from_kind(domain_id, QTY_SEAICE_SURFACETEMP))
   CASE (QTY_SOM_TEMPERATURE) ! these kinds are 1d variables
      cat_signal = 3
      base_offset = get_index_start(domain_id,get_varid_from_kind(domain_id, QTY_SOM_TEMPERATURE))
   CASE (QTY_SEAICE_CONCENTR       , &  ! these kinds have an additional dim for category
         QTY_SEAICE_FY       , & 
         QTY_SEAICE_VOLUME         , &
         QTY_SEAICE_SNOWVOLUME     , &
         QTY_SEAICE_SURFACETEMP    , &
         QTY_SEAICE_FIRSTYEARAREA  , &
         QTY_SEAICE_ICEAGE         , &
         QTY_SEAICE_LEVELAREA      , &
         QTY_SEAICE_LEVELVOLUME    , &
         QTY_SEAICE_MELTPONDAREA   , &
         QTY_SEAICE_MELTPONDDEPTH  , &
         QTY_SEAICE_MELTPONDLID    , &
         QTY_SEAICE_MELTPONDSNOW   , &
         QTY_SEAICE_SALINITY001    , &
         QTY_SEAICE_SALINITY002    , &
         QTY_SEAICE_SALINITY003    , &
         QTY_SEAICE_SALINITY004    , &
         QTY_SEAICE_SALINITY005    , &
         QTY_SEAICE_SALINITY006    , &
         QTY_SEAICE_SALINITY007    , &
         QTY_SEAICE_SALINITY008    , &
         QTY_SEAICE_ICEENTHALPY001 , &
         QTY_SEAICE_ICEENTHALPY002 , &
         QTY_SEAICE_ICEENTHALPY003 , &
         QTY_SEAICE_ICEENTHALPY004 , &
         QTY_SEAICE_ICEENTHALPY005 , &
         QTY_SEAICE_ICEENTHALPY006 , &
         QTY_SEAICE_ICEENTHALPY007 , &
         QTY_SEAICE_ICEENTHALPY008 , &
         QTY_SEAICE_SNOWENTHALPY001, &
         QTY_SEAICE_SNOWENTHALPY002, &
         QTY_SEAICE_SNOWENTHALPY003  )
      ! move pointer to the particular category
      ! then treat as 2d field in lon_lat_interp
      base_offset = get_index_start(domain_id, get_varid_from_kind(domain_id, obs_type))
      base_offset = base_offset + (cat_index-1) * Nx * Ny 
      cat_signal = 1 ! now same as boring 2d field
   CASE ( QTY_U_SEAICE_COMPONENT    , &   ! these kinds are just 2D vars
          QTY_V_SEAICE_COMPONENT    , &
          QTY_SEAICE_ALBEDODIRVIZ   , &
          QTY_SEAICE_ALBEDODIRNIR   , &
          QTY_SEAICE_ALBEDOINDVIZ   , &
          QTY_SEAICE_ALBEDOINDNIR   )
      base_offset = get_index_start(domain_id, get_varid_from_kind(domain_id, obs_type))
      cat_signal = 2 ! also boring 2d field (treat same as cat_signal 1)
   CASE DEFAULT
      ! Not a legal type for interpolation, return istatus error
      istatus = 15
      return
END SELECT

! finally the interpolation for all sea ice kinds

!Fei--------need aicen and fyn-----------------------------------
!special treatment to calculate the aggregate fy = sum(aicen*fyn)/aice
if (cat_signal == -2) then
   temp = 0.0_r8
   temp1= 0.0_r8
   do icat = 1,Ncat
      !reads in aicen 
      cat_signal_interm = 1
      base_offset = get_index_start(domain_id,get_varid_from_kind(domain_id, QTY_SEAICE_CONCENTR))
      base_offset = base_offset + (icat-1) * Nx * Ny
      call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, obs_type, cat_signal_interm, expected_conc, istatus)
      !reads in fyn
      cat_signal_interm = 1
      base_offset = get_index_start(domain_id,get_varid_from_kind(domain_id, QTY_SEAICE_FY))
      base_offset = base_offset + (icat-1) * Nx * Ny
      call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, obs_type, cat_signal_interm, expected_fy, istatus)
   temp = temp + expected_conc * expected_fy  !sum(aicen*fyn) = FY % over ice
   temp1= temp1+ expected_conc                        !sum(aicen) = aice
  
      if (any(expected_conc<0.0) .or. any(expected_conc>1.0))then
      print*,'obstype FY expected sicn:',expected_conc
      print*,'FY sicn lat lon:',llat,llon
      endif
      if (any(expected_fy>1.0) .or. any(expected_fy<0.0)) then
      print*,'obstype FY expected fyn:',expected_fy,llat,llon
      print*,'FY fyn lat lon:',llat,llon
      endif

   end do 
   expected_obs = temp/max(temp1,1.0e-8)  !sum(aicen*fyn)/aice = FY % in the gridcell
else if (cat_signal == -3 ) then
   temp = 0.0_r8
   temp1= 0.0_r8
   do icat = 1,Ncat
      !reads in aicen 
      cat_signal_interm = 1
      base_offset = get_index_start(domain_id,get_varid_from_kind(domain_id, QTY_SEAICE_CONCENTR))
      base_offset = base_offset + (icat-1) * Nx * Ny
      call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, obs_type, cat_signal_interm, expected_conc, istatus)
      !reads in Tsfcn
      cat_signal_interm = 1
      base_offset = get_index_start(domain_id,get_varid_from_kind(domain_id, QTY_SEAICE_SURFACETEMP))
      base_offset = base_offset + (icat-1) * Nx * Ny
      call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, obs_type, cat_signal_interm, expected_tsfc, istatus)
      if (any(expected_conc<0.0) .or. any(expected_conc>1.0))then
      print*,'obstype TSFC expected sicn:',expected_conc
      print*,'TSFC sicn lat lon:',llat,llon
      endif
      if (any(expected_tsfc>50.0) .or. any(expected_tsfc<-100.0)) then
      print*,'obstype TSFC expected tsfcn:',expected_tsfc
      print*,'TSFC tsfcn lat lon:',llat,llon
      endif
      temp = temp + expected_conc * expected_tsfc  !sum(aicen*Tsfcn)
      temp1= temp1+ expected_conc                  !sum(aicen) = aice
   end do
   expected_obs = temp/max(temp1,1.0e-8)  !sum(aicen*Tsfcn)/aice = Tsfc ;averaged temperature over sea-ice covered portion
   if (any(expected_obs>50.0) .or. any(expected_obs<-100.0)) then
      print*,'obstype TSFC expected obs:',expected_obs
      print*,'TSFC tsfc lat lon:' ,llat,llon
      print*,'temp:',temp
      print*,'temp1:',temp1
   endif

else
    call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, obs_type, cat_signal, expected_obs, istatus)
      if (any(expected_obs<0.0))then
      print*,'obstype SIC expected concs:',expected_obs
      print*,'SIC sic negative lat lon:',llat,llon 
      endif
      if (any(expected_obs>1.0))then
      print*,'obstype SIC expected concs:',expected_obs
      print*,'SIC sic positive lat lon:',llat,llon 
      endif
endif

   

if (cat_signal == -1) then
      ! we need to know the aggregate sea ice concentration for these special cases
      base_offset = get_index_start(domain_id, get_varid_from_kind(domain_id, QTY_SEAICE_CONCENTR))  
      call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, obs_type, cat_signal, expected_aggr_conc, istatus)
      expected_obs = expected_obs/max(expected_aggr_conc,1.0e-8)  ! hope this is allowed so we never divide by zero
      
      if (any(expected_aggr_conc<0.0) .or. any(expected_aggr_conc>1.0))then
      print*,'obstype SIT expected conc:',expected_aggr_conc
      print*,'SIT sic lat lon:',llat,llon
      endif
    
endif

if (debug > 1) print *, 'interp val, istatus = ', expected_obs, istatus

end subroutine model_interpolate


!------------------------------------------------------------------
! CMB notes: changed to deal with need to aggregate over categories
! offset is index of variable block w/o regard to lon, lat, or cat
!
! The enclosing quad is found with quad_utils_mod, on the U grid for
! velocities and on the T grid for everything else.  Interpolation inside
! the quad is inverse distance weighting (IDW).

subroutine lon_lat_interpolate(state_handle, ens_size, offset, lon, lat, var_type, cat_signal, expected_obs, istatus)
type(ensemble_type), intent(in)  :: state_handle
integer,             intent(in)  :: ens_size
integer(i8),         intent(in)  :: offset
real(r8),            intent(in)  :: lon, lat
integer,             intent(in)  :: var_type
integer,             intent(in)  :: cat_signal
real(r8),            intent(out) :: expected_obs(ens_size)
integer,             intent(out) :: istatus(ens_size)

! Subroutine to interpolate to a lon lat location given the state vector
! via state_handle. This works just on one horizontal slice.

! Local storage
type(quad_interp_handle), pointer :: interp
integer  :: four_lons(4), four_lats(4)
real(r8) :: p(4,ens_size)
real(r8) :: work_expected_obs(ens_size)
logical  :: masked
integer  :: quad_status
integer  :: c, iterations, Niterations
integer(i8) :: next_offset

if ( .not. module_initialized ) call static_init_model

! Succesful return has istatus of 0
istatus = 0

! Is this on the U or T grid?
if (is_on_ugrid(var_type)) then
   interp => interp_u_grid
else
   interp => interp_t_grid
endif

! Find the quad that contains (lon, lat).  quad_status is
!  1 not in any valid quad, 2 top row of the grid,
!  4 quad with the pole on a side or at a corner, 5 quad which contains the pole
call quad_lon_lat_locate(interp, lon, lat, four_lons, four_lats, quad_status)
if (quad_status /= 0) then
   istatus = quad_status
   return
endif

if ( cat_signal < 1 )  then
   Niterations = Ncat ! only iterate if aggregating over all types
else
   Niterations = 1 ! no need to iterate
endif

work_expected_obs = 0.0_r8
expected_obs = 0.0_r8

do iterations = 1, Niterations

   ! FIXME: this should use the state structure routine 'get_dart_vector_index'
   ! to get the start of the next category layer.  this code assumes it knows
   ! exactly how the state vector is laid out (reasonable, but might not be true
   ! in future versions of dart.)
   next_offset = offset + (iterations-1) * Nx * Ny

   ! Get the values at the four corners of the quad
   ! Corners go around counterclockwise from lower left
   do c = 1, 4
      p(c, :) = get_val(four_lons(c), four_lats(c), nx, state_handle, next_offset, &
                        ens_size, var_type, masked)
      if(masked) then
         istatus = 3
         return
      endif
   enddo

   ! Inverse distance weighted interpolation in the quad
   call quad_lon_lat_evaluate(interp, lon, lat, four_lons, four_lats, ens_size, &
                              p, work_expected_obs, quad_status)
   if (quad_status /= 0) then
      istatus = quad_status
      return
   endif

   expected_obs = expected_obs+work_expected_obs

enddo

end subroutine lon_lat_interpolate

!------------------------------------------------------------
! CMB changed so bathymetry check is land check only, height was only used 
! for masking below bathymetry, not needed in sea ice so removed

function get_val(lon_index, lat_index, nlon, state_handle, offset, &
                 ens_size, var_type, masked)

! Returns the index in state vecture structure of a variable at a single level 
! given the lat and lon indices. Used by lon_lat_interpolate only
! 'masked' returns true if this is NOT a valid grid location (e.g. land)
 integer,             intent(in)  :: lon_index, lat_index, nlon, var_type
 type(ensemble_type), intent(in)  :: state_handle
 integer(i8),         intent(in)  :: offset  ! index of the variable block
 integer,             intent(in)  :: ens_size
 logical,             intent(out) :: masked  ! T = land, F = ocean

 real(r8)    :: get_val(ens_size)
 integer(i8) :: state_index

if ( .not. module_initialized ) call static_init_model

! check for land and return if not valid water cell.
if(is_dry_land(var_type, lon_index, lat_index)) then
   masked = .true. ! cell is land
   get_val = MISSING_R8
   return
endif

masked = .false.  ! cell is water

!>@todo FIXME: this should call get_dart_vector_index() to convert from lat,lon,cat
! to offset in the state vector.
! this code assumes it knows the layout (lons varying most rapidly)
! state index must be 8byte integer
state_index = int(lat_index - 1,i8)*int(nlon,i8) + int(lon_index,i8) + int(offset-1,i8)

! this function gets the state vector value for each ensemble member
get_val = get_state(state_index, state_handle) 

end function get_val

!------------------------------------------------------------------
!> Returns the the time step of the model; the smallest increment
!> in time that the model is capable of advancing the state in a given
!> implementation. This interface is required for all applications.

function shortest_time_between_assimilations()
 type(time_type) :: shortest_time_between_assimilations

if ( .not. module_initialized ) call static_init_model

shortest_time_between_assimilations = model_timestep

end function shortest_time_between_assimilations

!------------------------------------------------------------------
!> Given an integer index (index_in) to point in state vector structure, returns the
!> associated location, which is an array of indices for lat, lon, and cat. 
!> A second intent(out) optional argument kind
!> can be returned if the model has more than one type of field (for
!> instance temperature and zonal wind component). This interface is
!> required for all filter applications as it is required for computing
!> the distance between observations and state variables.

subroutine get_state_meta_data(index_in, location, var_type)

integer(i8),         intent(in)  :: index_in
type(location_type), intent(out) :: location
integer,             intent(out), optional :: var_type

real(r8) :: lat, lon, rcat
integer  :: lon_index, lat_index, cat_index, local_var, var_id

if ( .not. module_initialized ) call static_init_model

call get_model_variable_indices(index_in, lon_index, lat_index, cat_index, var_id=var_id)
local_var = get_kind_index(domain_id, var_id)

if (is_on_ugrid(local_var)) then
   lon = ULON(lon_index, lat_index)
   lat = ULAT(lon_index, lat_index)
else
   lon = TLON(lon_index, lat_index)
   lat = TLAT(lon_index, lat_index)
endif

if (debug > 5) print *, 'lon, lat, cat_index = ', lon, lat, cat_index
rcat     = cat_index*1.0_r8
location = set_location(lon, lat, rcat, VERTISLEVEL)

if (present(var_type)) then
   var_type = local_var
   if(is_dry_land(var_type, lon_index, lat_index)) then
      var_type = QTY_DRY_LAND  
   endif
endif

end subroutine get_state_meta_data

!--------------------------------------------------------------------

subroutine get_state_kind_inc_dry(index_in, var_type)
 integer(i8), intent(in)  :: index_in
 integer,     intent(out) :: var_type

! Given an integer index into the state vector structure, returns the
! type, taking into account the ocean bottom and dry land.

integer :: lon_index, lat_index, depth_index, var_id

if ( .not. module_initialized ) call static_init_model

call get_model_variable_indices(index_in, lon_index, lat_index, depth_index, var_id=var_id)
var_type = get_kind_index(domain_id, var_id)

! if on land, replace type with dry land.
if(is_dry_land(var_type, lon_index, lat_index)) then
   var_type = QTY_DRY_LAND
endif

end subroutine get_state_kind_inc_dry

!------------------------------------------------------------------

subroutine end_model()

! Shutdown and clean-up.

! assume if one is allocated, they all were.  if no one ever
! called the init routine, don't try to dealloc something that
! was never alloc'd.
if (allocated(ULAT)) deallocate(ULAT, ULON, TLAT, TLON, KMT, KMU, HT, HU)

call finalize_quad_interp(interp_t_grid)
call finalize_quad_interp(interp_u_grid)

end subroutine end_model

!------------------------------------------------------------------
!> Writes the model-specific attributes to a netCDF file.
!> This includes coordinate variables and some metadata, but NOT
!> the model state vector.

subroutine nc_write_model_atts( ncid, domain_id ) 

integer, intent(in) :: ncid      ! netCDF file identifier
integer, intent(in) :: domain_id

! for the dimensions and coordinate variables
integer :: NlonDimID, NlatDimID, NcatDimID
integer :: ulonVarID, ulatVarID, tlonVarID, tlatVarID
integer :: KMTVarID, KMUVarID

! variables for the namelist output
integer, parameter :: MAXLINELEN = 128
character(len=8), parameter :: cice_namelist_file = 'cice_in'
character(len=MAXLINELEN), allocatable, dimension(:) :: textblock
integer :: LineLenDimID, nlinesDimID, nmlVarID
integer :: nlines, linelen
logical :: has_cice_namelist

integer :: i
character(len=256) :: filename

if ( .not. module_initialized ) call static_init_model

!--------------------------------------------------------------------
! we only have a netcdf handle here so we do not know the filename
! or the fortran unit number.  but construct a string with at least
! the netcdf handle, so in case of error we can trace back to see
! which netcdf file is involved.
!--------------------------------------------------------------------

write(filename,*) 'ncid', ncid

!-------------------------------------------------------------------------------
! make sure ncid refers to an open netCDF file, 
! and then put into define mode.
!-------------------------------------------------------------------------------

call nc_begin_define_mode(ncid)

!-------------------------------------------------------------------------------
! Write Global Attributes 
!-------------------------------------------------------------------------------

call nc_add_global_creation_time(ncid)

!-------------------------------------------------------------------------------
! Determine shape of auxiliary namelist
!-------------------------------------------------------------------------------

call find_textfile_dims(cice_namelist_file, nlines, linelen)
if (nlines > 0) then
  has_cice_namelist = .true.
else
  has_cice_namelist = .false.
endif

if (debug > 0) print *, 'cice namelist: nlines, linelen = ', nlines, linelen
  
if (has_cice_namelist) then 
   allocate(textblock(nlines))
   textblock = ''

   call nc_check(nf90_def_dim(ncid=ncid, name='linelength', &
                 len = MAXLINELEN, dimid = LineLenDimID), &
                 'nc_write_model_atts', 'def_dim linelength ')

   call nc_check(nf90_def_dim(ncid=ncid, name='nlines', &
                 len = nlines, dimid = nlinesDimID), &
                 'nc_write_model_atts', 'def_dim nlines ')

   call nc_check(nf90_def_var(ncid,name=cice_namelist_file, xtype=nf90_char,    &
                 dimids = (/ linelenDimID, nlinesDimID /),  varid=nmlVarID), &
                 'nc_write_model_atts', 'def_var cice_in')

   call nc_check(nf90_put_att(ncid, nmlVarID, 'long_name',       &
                 'contents of cice_in namelist'), 'nc_write_model_atts', 'put_att cice_in long_name')
   call nc_check(nf90_put_att(ncid, nmlVarID, 'original file name',       &
                 cice_namelist_file), 'nc_write_model_atts', 'put_att cice_in filename')

endif

call nc_add_global_attribute(ncid, "model_source"  , source )
call nc_add_global_attribute(ncid, "model_revision", revision )
call nc_add_global_attribute(ncid, "model_revdate" , revdate )
call nc_add_global_attribute(ncid, "model"         , "CICE")

!----------------------------------------------------------------------------
! Define the new dimensions IDs
!----------------------------------------------------------------------------

call nc_check(nf90_def_dim(ncid, name='i', &
       len = Nx, dimid = NlonDimID),'nc_write_model_atts', 'i def_dim '//trim(filename))
call nc_check(nf90_def_dim(ncid, name='j', &
       len = Ny, dimid = NlatDimID),'nc_write_model_atts', 'j def_dim '//trim(filename))
call nc_check(nf90_def_dim(ncid, name='k', &
       len = Ncat, dimid = NcatDimID),'nc_write_model_atts', 'k def_dim '//trim(filename))

!----------------------------------------------------------------------------
! Create the (empty) Coordinate Variables and the Attributes
!----------------------------------------------------------------------------

! U,V Grid Longitudes
call nc_check(nf90_def_var(ncid,name='ULON', xtype=nf90_real, &
              dimids=(/ NlonDimID, NlatDimID /), varid=ulonVarID),&
              'nc_write_model_atts', 'ULON def_var '//trim(filename))
call nc_check(nf90_put_att(ncid,  ulonVarID, 'long_name', 'longitudes of U,V grid'), &
              'nc_write_model_atts', 'ULON long_name '//trim(filename))
call nc_check(nf90_put_att(ncid,  ulonVarID, 'cartesian_axis', 'X'),  &
              'nc_write_model_atts', 'ULON cartesian_axis '//trim(filename))
call nc_check(nf90_put_att(ncid,  ulonVarID, 'units', 'degrees_east'), &
              'nc_write_model_atts', 'ULON units '//trim(filename))
call nc_check(nf90_put_att(ncid,  ulonVarID, 'valid_range', (/ 0.0_r8, 360.0_r8 /)), &
              'nc_write_model_atts', 'ULON valid_range '//trim(filename))

! U,V Grid Latitudes
call nc_check(nf90_def_var(ncid,name='ULAT', xtype=nf90_real, &
              dimids=(/ NlonDimID, NlatDimID /), varid=ulatVarID),&
              'nc_write_model_atts', 'ULAT def_var '//trim(filename))
call nc_check(nf90_put_att(ncid,  ulatVarID, 'long_name', 'latitudes of U,V grid'), &
              'nc_write_model_atts', 'ULAT long_name '//trim(filename))
call nc_check(nf90_put_att(ncid,  ulatVarID, 'cartesian_axis', 'Y'),   &
              'nc_write_model_atts', 'ULAT cartesian_axis '//trim(filename))
call nc_check(nf90_put_att(ncid,  ulatVarID, 'units', 'degrees_north'),  &
              'nc_write_model_atts', 'ULAT units '//trim(filename))
call nc_check(nf90_put_att(ncid,  ulatVarID,'valid_range',(/ -90.0_r8, 90.0_r8 /)), &
              'nc_write_model_atts', 'ULAT valid_range '//trim(filename))

! Tracer Grid Longitudes
call nc_check(nf90_def_var(ncid,name='TLON', xtype=nf90_real, &
              dimids=(/ NlonDimID, NlatDimID /), varid=tlonVarID),&
              'nc_write_model_atts', 'TLON def_var '//trim(filename))
call nc_check(nf90_put_att(ncid, tlonVarID, 'long_name', 'longitudes of tracer grid'), &
              'nc_write_model_atts', 'TLON long_name '//trim(filename))
call nc_check(nf90_put_att(ncid, tlonVarID, 'cartesian_axis', 'X'),   &
              'nc_write_model_atts', 'TLON cartesian_axis '//trim(filename))
call nc_check(nf90_put_att(ncid, tlonVarID, 'units', 'degrees_east'),  &
              'nc_write_model_atts', 'TLON units '//trim(filename))
call nc_check(nf90_put_att(ncid, tlonVarID, 'valid_range', (/ 0.0_r8, 360.0_r8 /)), &
              'nc_write_model_atts', 'TLON valid_range '//trim(filename))

! Tracer Grid (center) Latitudes
call nc_check(nf90_def_var(ncid,name='TLAT', xtype=nf90_real, &
              dimids= (/ NlonDimID, NlatDimID /), varid=tlatVarID), &
              'nc_write_model_atts', 'TLAT def_var '//trim(filename))
call nc_check(nf90_put_att(ncid, tlatVarID, 'long_name', 'latitudes of tracer grid'), &
              'nc_write_model_atts', 'TLAT long_name '//trim(filename))
call nc_check(nf90_put_att(ncid, tlatVarID, 'cartesian_axis', 'Y'),   &
              'nc_write_model_atts', 'TLAT cartesian_axis '//trim(filename))
call nc_check(nf90_put_att(ncid, tlatVarID, 'units', 'degrees_north'),  &
              'nc_write_model_atts', 'TLAT units '//trim(filename))
call nc_check(nf90_put_att(ncid, tlatVarID, 'valid_range', (/ -90.0_r8, 90.0_r8 /)), &
              'nc_write_model_atts', 'TLAT valid_range '//trim(filename))

! Depth mask
call nc_check(nf90_def_var(ncid,name='KMT',xtype=nf90_int, &
              dimids= (/ NlonDimID, NlatDimID /), varid=KMTVarID), &
              'nc_write_model_atts', 'KMT def_var '//trim(filename))
call nc_check(nf90_put_att(ncid, KMTVarID, 'long_name', 'lowest valid depth index at grid centroids'), &
              'nc_write_model_atts', 'KMT long_name '//trim(filename))
call nc_check(nf90_put_att(ncid, KMTVarID, 'units', 'levels'),  &
              'nc_write_model_atts', 'KMT units '//trim(filename))
call nc_check(nf90_put_att(ncid, KMTVarID, 'positive', 'down'),  &
              'nc_write_model_atts', 'KMT units '//trim(filename))
call nc_check(nf90_put_att(ncid, KMTVarID, 'comment', &
               'more positive is closer to the center of the earth'),  &
              'nc_write_model_atts', 'KMT comment '//trim(filename))

! Depth mask
call nc_check(nf90_def_var(ncid,name='KMU',xtype=nf90_int, &
              dimids= (/ NlonDimID, NlatDimID /), varid=KMUVarID), &
              'nc_write_model_atts', 'KMU def_var '//trim(filename))
call nc_check(nf90_put_att(ncid, KMUVarID, 'long_name', 'lowest valid depth index at grid corners'), &
              'nc_write_model_atts', 'KMU long_name '//trim(filename))
call nc_check(nf90_put_att(ncid, KMUVarID, 'units', 'levels'),  &
              'nc_write_model_atts', 'KMU units '//trim(filename))
call nc_check(nf90_put_att(ncid, KMUVarID, 'positive', 'down'),  &
              'nc_write_model_atts', 'KMU units '//trim(filename))
call nc_check(nf90_put_att(ncid, KMUVarID, 'comment', &
               'more positive is closer to the center of the earth'),  &
              'nc_write_model_atts', 'KMU comment '//trim(filename))

! Finished with dimension/variable definitions, must end 'define' mode to fill.

call nc_end_define_mode(ncid)

!----------------------------------------------------------------------------
! Fill the coordinate variables
!----------------------------------------------------------------------------

call nc_check(nf90_put_var(ncid, ulonVarID, ULON ), &
             'nc_write_model_atts', 'ULON put_var '//trim(filename))
call nc_check(nf90_put_var(ncid, ulatVarID, ULAT ), &
             'nc_write_model_atts', 'ULAT put_var '//trim(filename))
call nc_check(nf90_put_var(ncid, tlonVarID, TLON ), &
             'nc_write_model_atts', 'TLON put_var '//trim(filename))
call nc_check(nf90_put_var(ncid, tlatVarID, TLAT ), &
             'nc_write_model_atts', 'TLAT put_var '//trim(filename))
call nc_check(nf90_put_var(ncid, KMTVarID, KMT ), &
             'nc_write_model_atts', 'KMT put_var '//trim(filename))
call nc_check(nf90_put_var(ncid, KMUVarID, KMU ), &
             'nc_write_model_atts', 'KMU put_var '//trim(filename))

!-------------------------------------------------------------------------------
! Record the cice_in namelist
!-------------------------------------------------------------------------------

if (has_cice_namelist) then
   call file_to_text(cice_namelist_file, textblock)
   call nc_check(nf90_put_var(ncid, nmlVarID, textblock ), &
                 'nc_write_model_atts', 'put_var nmlVarID')
   deallocate(textblock)
endif

!-------------------------------------------------------------------------------
! Flush the buffer and leave netCDF file open
!-------------------------------------------------------------------------------
call nc_synchronize_file(ncid)

end subroutine nc_write_model_atts


!-----------------------------------------------------------------------
!> writes the time of the current state  and (optionally) the time
!> that dictates the length of the forecast.
!>
!> @param ncfile_out name of the file
!> @param model_time the current time of the model state
!> @param adv_to_time the time in the future of the next assimilation.
!>

subroutine write_model_time(ncid, model_time, adv_to_time)

integer,         intent(in)           :: ncid
type(time_type), intent(in)           :: model_time
type(time_type), intent(in), optional :: adv_to_time

character(len=16), parameter :: routine = 'write_model_time'

integer :: io, varid, iyear, imonth, iday, ihour, imin, isec
integer :: seconds

if ( .not. module_initialized ) call static_init_model

if (present(adv_to_time)) then
   call get_date(adv_to_time, iyear, imonth, iday, ihour, imin, isec)
   write(string1,*)'CICE/DART not configured to advance CICE.'
   write(string2,*)'called with optional advance_to_time of'
   write(string3,'(i4.4,5(1x,i2.2))')iyear,imonth,iday,ihour,imin, isec
   call error_handler(E_ERR, routine, string1, &
              source, revision, revdate, text2=string2,text3=string3)
endif

call get_date(model_time, iyear, imonth, iday, ihour, imin, isec)

seconds = (ihour*60 + imin)*60 + isec

call nc_begin_define_mode(ncid)
call nc_add_global_attribute(ncid, 'nyr'   , iyear)
call nc_add_global_attribute(ncid, 'month' , imonth)
call nc_add_global_attribute(ncid, 'mday'  , iday)
call nc_add_global_attribute(ncid, 'sec'   , seconds)
call nc_end_define_mode(ncid)

end subroutine write_model_time


!------------------------------------------------------------------

subroutine pert_model_copies(state_ens_handle, ens_size, pert_amp, interf_provided)

 type(ensemble_type), intent(inout) :: state_ens_handle
 integer,             intent(in)    :: ens_size
 real(r8),            intent(in)    :: pert_amp
 logical,             intent(out)   :: interf_provided

! Perturbs state copies for generating initial ensembles.
! A model may choose to provide a NULL INTERFACE by returning
! .false. for the interf_provided argument. This indicates to
! the filter that if it needs to generate perturbed states, it
! may do so by adding a perturbation to each model state 
! variable independently. The interf_provided argument
! should be returned as .true. if the model wants to do its own
! perturbing of states.

integer     :: var_type
integer     :: j,i 
integer(i8) :: dart_index
real(r8)    :: random_number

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

! CMB took out bathymetry assuming KMU>0 and KMT>0 for ocn

function is_dry_land(obs_type, lon_index, lat_index)  
 integer, intent(in)  :: obs_type
 integer, intent(in)  :: lon_index, lat_index
 logical              :: is_dry_land

! returns true if this point is land

logical :: is_ugrid

if ( .not. module_initialized ) call static_init_model

is_dry_land = .FALSE.    ! start out thinking everything is wet.

is_ugrid = is_on_ugrid(obs_type)
if ((      is_ugrid .and. 0 == KMU(lon_index, lat_index)) .or. &
    (.not. is_ugrid .and. 0 == KMT(lon_index, lat_index))) then
   is_dry_land = .TRUE.
   return
endif

end function is_dry_land

!------------------------------------------------------------------

function is_on_ugrid(obs_type)

integer, intent(in) :: obs_type
logical             :: is_on_ugrid

!  returns true if U, V -- everything else is on T grid

if ( .not. module_initialized ) call static_init_model

is_on_ugrid = .FALSE.

if ((obs_type == QTY_U_SEAICE_COMPONENT)  .or.  &
    (obs_type == QTY_V_SEAICE_COMPONENT)) is_on_ugrid = .TRUE.

end function is_on_ugrid

!------------------------------------------------------------------
!>  Write the grid to a netcdf file for checking.

subroutine write_grid_netcdf()

integer :: ncid, NlonDimID, NlatDimID, NcatDimID
integer :: nlon, nlat
integer :: ulatVarID, ulonVarID, TLATvarid, TLONvarid
integer :: KMTvarid, KMUvarid

integer :: dimids(2);

if ( .not. module_initialized ) call static_init_model

nlon = size(ULAT,1)
nlat = size(ULAT,2)

call nc_check(nf90_create('dart_grid.nc', NF90_CLOBBER, ncid),'write_grid_netcdf')

! define dimensions

call nc_check(nf90_def_dim(ncid, 'i', nlon, NlonDimID),'write_grid_netcdf')
call nc_check(nf90_def_dim(ncid, 'j', nlat, NlatDimID),'write_grid_netcdf')
call nc_check(nf90_def_dim(ncid, 'k', Ncat, NcatDimID),'write_grid_netcdf')

dimids(1) = NlonDimID 
dimids(2) = NlatDimID 

! define variables

! FIXME: we should add attributes to say what units the grids are in (degrees).
call nc_check(nf90_def_var(ncid,  'KMT', nf90_int,     dimids,  KMTvarid),'write_grid_netcdf')
call nc_check(nf90_def_var(ncid,  'KMU', nf90_int,     dimids,  KMUvarid),'write_grid_netcdf')
call nc_check(nf90_def_var(ncid, 'ULON', nf90_double,  dimids, ulonVarID),'write_grid_netcdf')
call nc_check(nf90_def_var(ncid, 'ULAT', nf90_double,  dimids, ulatVarID),'write_grid_netcdf')
call nc_check(nf90_def_var(ncid, 'TLON', nf90_double,  dimids, TLONvarid),'write_grid_netcdf')
call nc_check(nf90_def_var(ncid, 'TLAT', nf90_double,  dimids, TLATvarid),'write_grid_netcdf')

call nc_check(nf90_put_att(ncid,ulonVarID,'long_name','U,V grid lons'), &
                                                     'write_grid_netcdf')
call nc_check(nf90_put_att(ncid,ulatVarID,'long_name','U,V grid lats'), &
                                                     'write_grid_netcdf')
call nc_check(nf90_put_att(ncid,tlonVarID,'long_name','T grid lons'), &
                                                     'write_grid_netcdf')
call nc_check(nf90_put_att(ncid,tlatVarID,'long_name','T grid lats'), &
                                                    'write_grid_netcdf')

call nc_check(nf90_enddef(ncid),'write_grid_netcdf')

! fill variables

call nc_check(nf90_put_var(ncid,  KMTvarid,  KMT),'write_grid_netcdf')
call nc_check(nf90_put_var(ncid,  KMUvarid,  KMU),'write_grid_netcdf')
call nc_check(nf90_put_var(ncid, ulatVarID, ULAT),'write_grid_netcdf')
call nc_check(nf90_put_var(ncid, ulonVarID, ULON),'write_grid_netcdf')
call nc_check(nf90_put_var(ncid, TLATvarid, TLAT),'write_grid_netcdf')
call nc_check(nf90_put_var(ncid, TLONvarid, TLON),'write_grid_netcdf')

call nc_check(nf90_close(ncid),'write_grid_netcdf')

end subroutine write_grid_netcdf

!------------------------------------------------------------------

subroutine get_close_state(filt_gc, base_loc, base_type, locs, loc_qtys, loc_indx, &
                         num_close, close_indices, distances, state_handle)

type(get_close_type), intent(in)    :: filt_gc
type(location_type),  intent(inout) :: base_loc
integer,              intent(in)    :: base_type
type(location_type),  intent(inout) :: locs(:)
integer,              intent(in)    :: loc_qtys(:)
integer(i8),          intent(in)    :: loc_indx(:)
integer,              intent(out)   :: num_close
integer,              intent(out)   :: close_indices(:)
real(r8),             intent(out), optional :: distances(:)
type(ensemble_type),  intent(in),  optional :: state_handle

! Given a DART location (referred to as "base") and a set of candidate
! locations & kinds (locs, loc_qtys/indx), returns the subset close to the
! "base", their indices, and their distances to the "base" ...

integer :: t_ind, k

! Initialize variables to missing status

num_close = 0
close_indices = -99
if (present(distances)) distances(:) = 1.0e9   !something big and positive (far away)

! Get all the potentially close obs but no dist (optional argument dist(:)
! is not present) This way, we are decreasing the number of distance
! computations that will follow.  This is a horizontal-distance operation and
! we don't need to have the relevant vertical coordinate information yet 
! (for obs).

call loc_get_close_state(filt_gc, base_loc, base_type, locs, loc_qtys, loc_indx, &
                         num_close, close_indices)

! Loop over potentially close subset of obs priors or state variables
if (present(distances)) then
   do k = 1, num_close

      t_ind = close_indices(k)

      ! if dry land, leave original 1e9 value.  otherwise, compute real dist.
      if (loc_qtys(t_ind) /= QTY_DRY_LAND) then
         distances(k) = get_dist(base_loc,      locs(t_ind), &
                                 base_type, loc_qtys(t_ind))
      endif
   
   enddo
endif

end subroutine get_close_state

!------------------------------------------------------------------

subroutine write_grid_interptest()

! Write the grid to an ascii file - in a format suitable for
! subsequent use in the 'test_interpolation()' code.
! write_grid_interptest is only possible after reading a real CICE grid,
! so static_init_model() must be called to gather the real CICE grid.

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
! CICE grid (dipole) next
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

!--------------------------------------------------------------------

function read_model_time(filename)

character(len=256) :: filename
type(time_type) :: read_model_time

integer :: ncid         !< netcdf file id
integer :: nyr      , & ! year number, in cice restart
           month    , & ! month number, 1 to 12, in cice restart
           mday     , & ! day of the month, in cice restart
           sec          ! elapsed seconds into date, in cice restart
integer :: hour     , & ! hour of the day, needed for dart set_date
           minute   , & ! minute of the hour, needed for dart set_date
           secthismin 

if ( .not. module_initialized ) call static_init_model

if ( .not. file_exist(filename) ) then
   write(string1,*) 'cannot open file ', trim(filename),' for reading.'
   call error_handler(E_ERR,'read_model_time',string1,source,revision,revdate)
endif

call nc_check( nf90_open(trim(filename), NF90_NOWRITE, ncid), &
                  'read_model_time', 'open '//trim(filename))
call nc_check( nf90_get_att(ncid, NF90_GLOBAL, 'nyr'  , nyr), &
                  'read_model_time', 'get_att nyr')
call nc_check( nf90_get_att(ncid, NF90_GLOBAL, 'month' , month), &
                  'read_model_time', 'get_att month')
call nc_check( nf90_get_att(ncid, NF90_GLOBAL, 'mday'   , mday), &
                  'read_model_time', 'get_att mday')
call nc_check( nf90_get_att(ncid, NF90_GLOBAL, 'sec', sec), &
                  'read_model_time', 'get_att sec')

! FIXME: we don't allow a real year of 0 - add one for now, but
! THIS MUST BE FIXED IN ANOTHER WAY!
if (nyr == 0) then
  call error_handler(E_MSG, 'read_model_time', &
                     'WARNING!!!   year 0 not supported; setting to year 1')
  nyr = 1
endif

hour       = int(sec/3600) 
minute     = int((sec-hour*3600)/60)
secthismin = int(sec-hour*3600-minute*60) 

read_model_time = set_date(nyr, month, mday, hour, minute, secthismin)

end function read_model_time

!------------------------------------------------------------------
!> Default state_variables from model_mod.
!>@todo DEPRECATE

subroutine use_default_state_variables( state_variables )

character(len=*),  intent(inout) :: state_variables(:)

! strings must all be the same length for the gnu compiler
state_variables( 1:15 ) = &
   (/ 'CONCENTRATION             ', 'QTY_SEAICE_CONCENTR       ', 'UPDATE                    ', &
      'ICEVOLUME                 ', 'QTY_SEAICE_VOLUME         ', 'UPDATE                    ', &
      'SNOWVOLUME                ', 'QTY_SEAICE_SNOWVOLUME     ', 'UPDATE                    ', &
      'UICE                      ', 'QTY_U_SEAICE_COMPONENT    ', 'UPDATE                    ', &
      'VICE                      ', 'QTY_V_SEAICE_COMPONENT    ', 'UPDATE                    '/)

end subroutine use_default_state_variables

!------------------------------------------------------------------
! End of model_mod
!------------------------------------------------------------------

end module model_mod

