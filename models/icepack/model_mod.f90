! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download

module model_mod

use        types_mod, only : i4, r8, i8, MISSING_R8, metadatalength
use time_manager_mod, only : time_type, set_calendar_type, get_time, set_date, get_date
use     location_mod, only : location_type, get_close_type, get_close_obs, get_close_state, &
                             convert_vertical_obs, convert_vertical_state, &
                             set_location, VERTISLEVEL, get_location
use    utilities_mod, only : error_handler, E_ERR, E_MSG, logfileunit, &
                             nmlfileunit, do_output, do_nml_file, do_nml_term, &
                             find_namelist_in_file, check_namelist_read
use netcdf_utilities_mod, only : nc_add_global_attribute, nc_synchronize_file, &
                                 nc_add_global_creation_time, nc_begin_define_mode, &
                                 nc_end_define_mode, nc_define_dimension, &
                                 nc_define_real_variable, nc_put_variable, &
                                 nc_open_file_readonly, nc_get_global_attribute, &
                                 nc_close_file
use ensemble_manager_mod, only : ensemble_type
use distributed_state_mod, only : get_state
use default_model_mod, only : pert_model_copies, nc_write_model_vars, init_conditions, &
                              init_time, adv_1step, shortest_time_between_assimilations, &
                              parse_variables, state_var_type, MAX_STATE_VARIABLE_FIELDS
use         dart_cice_mod, only : get_horiz_grid_dims, get_ncat_dim, read_horiz_grid
use   state_structure_mod, only : state_structure_info,get_index_start, get_num_variables, &
                                  get_dart_vector_index, get_model_variable_indices, &
                                  get_varid_from_kind, add_domain, get_domain_size, &
                                  get_varid_from_varname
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
                                  get_name_for_quantity

implicit none
private

! required routines by DART code - will be called from filter and other
! DART executables. interfaces to these routines are fixed and cannot
! be changed in any way.
public :: get_model_size,         &
          adv_1step,              &
          get_state_meta_data,    &
          model_interpolate,      &
          shortest_time_between_assimilations, &
          end_model,              &
          static_init_model,      &
          nc_write_model_atts, &
          init_time, &
          init_conditions

! required routines where code is in other modules
public :: nc_write_model_vars,    &
          pert_model_copies,      &
          get_close_obs,          &
          get_close_state,        &
          convert_vertical_obs,   &
          convert_vertical_state, &
          read_model_time, &
          write_model_time

character(len=256), parameter :: source   = 'icepack/model_mod.f90'

logical, save :: module_initialized = .false.

! message strings
character(len=512) :: string1
character(len=512) :: string2
character(len=512) :: string3

integer(i8) :: model_size

real(r8), allocatable :: TLAT(:), TLON(:)

type(time_type) :: model_time, model_timestep

integer :: Nx=-1
integer :: Ncat=-1
integer :: domain_id

! Items in the model_nml
! DART state vector contents are specified in the input.nml:&model_nml namelist.
real(r8) :: model_perturbation_amplitude = 0.01
character(len=metadatalength) :: model_state_variables(MAX_STATE_VARIABLE_FIELDS) = ' '
integer  :: debug = 1
integer  :: grid_oi = 3

namelist /model_nml/  &
   model_perturbation_amplitude, &
   model_state_variables,        &
   debug,                        &
   grid_oi

contains

!------------------------------------------------------------------
! Called to do one time initialization of the model. Reads the
! namelist, defines information about the model size and model
! timestep, initializes module variables, and calls add_domain()
! to set what data should be read into the state

subroutine static_init_model()

integer  :: iunit, io, ss, dd
type(state_var_type) :: state_vars

if ( module_initialized ) return ! only need to do this once
 
module_initialized = .true.

call find_namelist_in_file("input.nml", "model_nml", iunit)
read(iunit, nml = model_nml, iostat = io)
call check_namelist_read(iunit, io, "model_nml")

if (do_nml_file()) write(nmlfileunit, nml=model_nml)
if (do_nml_term()) write(*, nml=model_nml)

call set_calendar_type('Gregorian')

model_timestep = shortest_time_between_assimilations()

call get_time(model_timestep,ss,dd)

write(string1, *) 'assimilation period is ', dd,' days ', ss,' seconds'
call error_handler(E_MSG, 'static_init_model', string1, source)

call get_horiz_grid_dims(Nx)
call get_ncat_dim(Ncat)

state_vars = parse_variables(model_state_variables)
if (state_vars%nvars < 1) then
   string1 = 'model_nml:model_state_variables not specified'
   call error_handler(E_ERR, 'static_init_model', string1, source)
endif

allocate(TLAT(Nx), TLON(Nx))

call read_horiz_grid(Nx, TLAT, TLON)
 
if (do_output()) write(logfileunit, *) 'Using grid : Nx, Ncat = ', Nx, Ncat
if (do_output()) write(*, *) 'Using grid : Nx, Ncat = ', Nx, Ncat

domain_id = add_domain('cice.r.nc', state_vars)

if (debug > 2) call state_structure_info(domain_id)

model_size = get_domain_size(domain_id)
if (do_output()) write(*, *) 'model_size = ', model_size


end subroutine static_init_model

!------------------------------------------------------------------
! Returns the number of items in the state vector as an integer. 

function get_model_size()

integer(i8) :: get_model_size

get_model_size = model_size

end function get_model_size

!------------------------------------------------------------------
! Given a state handle, a location, and a model state variable type,
! interpolates the state variable fields to that location and returns
! the values in expected_obs. The istatus variables should be
! returned as 0 unless there is some problem in computing the 
! interpolation, in which case an alternate value should be returned.

subroutine model_interpolate(state_handle, ens_size, location, obs_qty, expected_obs, istatus)

type(ensemble_type), intent(in) :: state_handle
integer,             intent(in) :: ens_size
type(location_type), intent(in) :: location
integer,             intent(in) :: obs_qty
real(r8),           intent(out) :: expected_obs(ens_size) ! array of interpolated values
integer,            intent(out) :: istatus(ens_size)

!local vars
real(r8)       :: loc_array(3), llon, llat
integer(i8)    :: base_offset
integer        :: cat_index, cat_signal, icat, cat_signal_interm
real(r8)       :: expected_aggr_conc(ens_size)
integer        :: set_obsqty, set_obsqty_aicen

real(r8)       :: expected_conc(ens_size)
real(r8)       :: expected_tsfc(ens_size)
real(r8)       :: temp(ens_size)
real(r8)       :: temp1(ens_size)

if ( .not. module_initialized ) call static_init_model

expected_obs(:) = MISSING_R8 ! represents a bad value in DART
istatus(:) = 99

loc_array = get_location(location)
llon    = loc_array(1)
llat    = loc_array(2)
cat_index = int(loc_array(3))

set_obsqty_aicen = QTY_SEAICE_CONCENTR

if (obs_qty == QTY_SEAICE_CATEGORY) then
   if (cat_index <= Ncat) then
      istatus      = 0
      expected_obs = cat_index
      return
   endif
endif
if (debug > 1) then
   print *, 'requesting interpolation of ', obs_qty, ' at ', llon, llat, cat_index
endif

! kinds assigned a cat_signal < 0 require aggregating a 2D var to make a 1D var
! base_offset is then set to 1 or to cat_index, depending on whether the obs_qty below is an
! aggregate quantity or not (cat_signal < 1 for aggregate quantities)
select case (obs_qty)
   case (QTY_SEAICE_AGREG_THICKNESS )
      if (get_varid_from_varname(domain_id, 'hi') > 0) then
        cat_signal = 1 ! If hi is a state variable, treat as simple 2D var
        set_obsqty = obs_qty
        base_offset = cat_index
      else
        cat_signal = -1 ! Special aggregation procedure
        set_obsqty = QTY_SEAICE_VOLUME
        base_offset = 1
      endif
   case (QTY_SEAICE_AGREG_SNOWDEPTH )
      if (get_varid_from_varname(domain_id, 'hs') > 0) then
        cat_signal = 1 ! If hs is a state variable, treat as simple 2D var
        set_obsqty = obs_qty
        base_offset = cat_index
      else
        cat_signal = -1 ! Special aggregation procedure
        set_obsqty = QTY_SEAICE_SNOWVOLUME
        base_offset = 1
      endif
   case (QTY_SEAICE_AGREG_CONCENTR )
      cat_signal = 0 ! Basic aggregate variable (simple sums over categories)
      set_obsqty = obs_qty
      base_offset = 1
   case (QTY_SEAICE_AGREG_VOLUME   )
      cat_signal = 0 ! Basic aggregate variable (simple sums over categories)
      set_obsqty = obs_qty
      base_offset = 1
   case (QTY_SEAICE_AGREG_SNOWVOLUME )
      cat_signal = 0 ! Basic aggregate variable (simple sums over categories)
      set_obsqty = obs_qty
      base_offset = 1
   case (QTY_SEAICE_AGREG_SURFACETEMP)
      if (get_varid_from_varname(domain_id, 'Tsfc') > 0) then
        cat_signal = 1 ! If Tsfc is a state variable, treat as simple 2D var
        set_obsqty = obs_qty
        base_offset = cat_index
      else
        cat_signal = -3 ! Special aggregation procedure; need aicen to average the temp, have not considered open water temp yet
        set_obsqty = QTY_SEAICE_SURFACETEMP
        base_offset = 1
      endif
   case (QTY_SEAICE_CONCENTR       , & ! These kinds are simple 2D variables
         QTY_SEAICE_FY             , &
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
         QTY_SEAICE_SNOWENTHALPY003, &
         QTY_SOM_TEMPERATURE         )
      cat_signal = 1
      set_obsqty = obs_qty
      base_offset = cat_index
   case default
      ! Not a legal type for interpolation, return istatus error
      istatus = 15
      return
end select

if (cat_signal == -3 ) then !obs_qty = QTY_SEAICE_AGREG_SURFACETEMP, set_obsqty = QTY_SEAICE_SURFACETEMP (Tsfcn)
   ! Tsfc = sum(aicen*Tsfcn)/aice = sum(aicen*Tsfcn)/sum(aicen)
   temp = 0.0_r8
   temp1= 0.0_r8

   ! We need to do the iteration manually here as opposed to just using the lon_lat_interpolate subroutine because 
   ! we need to also sum(aicen*Tsfcn) over each category
   do icat = 1,Ncat
      !reads in aicen
      cat_signal_interm = 1
      base_offset = icat
      call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, set_obsqty_aicen, cat_signal_interm, expected_conc, istatus)

      !reads in Tsfcn
      cat_signal_interm = 1
      base_offset = icat
      call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, set_obsqty, cat_signal_interm, expected_tsfc, istatus)

      if ((any(expected_conc<0.0) .or. any(expected_conc>1.0)) .and. (debug > 1)) then
      print*,'obstype TSFC expected sicn:',expected_conc
      endif
      if ((any(expected_tsfc>50.0) .or. any(expected_tsfc<-100.0)) .and. (debug > 1)) then
      print*,'obstype TSFC expected tsfcn:',expected_tsfc
      endif

      temp = temp + (expected_conc * expected_tsfc)  !temp = sum(aicen*Tsfcn)
      temp1= temp1+ expected_conc                  !temp1 = sum(aicen) = aice 
   end do

   expected_obs = temp/max(temp1,1.0e-8)  !sum(aicen*Tsfcn)/aice = Tsfc ;averaged temperature over sea-ice covered portion

   if ((any(expected_obs>50.0) .or. any(expected_obs<-100.0)) .and. (debug > 1)) then
      print*,'obstype TSFC expected obs:',expected_obs
      print*,'TSFC tsfc lat lon:' ,llat,llon
      print*,'temp:',temp
      print*,'temp1:',temp1
   endif

else ! cat_signal = -1, 0, or 1
    call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, set_obsqty, cat_signal, expected_obs, istatus)
    
      if ((any(expected_obs<0.0) .or. any(expected_obs>1.0)) .and. (debug > 1)) then
      print*,'obstype ', set_obsqty, ' expected obs:',expected_obs
      endif
endif

if (cat_signal == -1) then ! obs_qty = QTY_SEAICE_AGREG_THICKNESS or QTY_SEAICE_AGREG_SNOWDEPTH, 
                           ! set_obsqty = QTY_SEAICE_VOLUME or QTY_SEAICE_SNOWVOLUME
      ! we also need to know the aggregate sea ice concentration for these special cases
      base_offset = 1 ! to aggregate over all categories
      call lon_lat_interpolate(state_handle, ens_size, base_offset, llon, llat, set_obsqty_aicen, cat_signal, expected_aggr_conc, istatus)
      ! expected_obs already determined for either QTY_SEAICE_VOLUME or QTY_SEAICE_SNOWVOLUME
      expected_obs = expected_obs/max(expected_aggr_conc,1.0e-8)  ! hope this is allowed so we never divide by zero
      ! MS address this comment, see also same thing done in cat_signal == -3 ^^

      if ((any(expected_aggr_conc<0.0) .or. any(expected_aggr_conc>1.0)) .and. (debug > 1)) then
      print*,'expected aggregate conc:',expected_aggr_conc
      endif

endif

if (debug > 1) print *, 'interp val, istatus = ', expected_obs, istatus, size(expected_obs)

! This should be the result of the interpolation of a
! given obs_qty of variable at the given location.

! The return code for successful return should be 0. 
! Any positive number is an error.
! Negative values are reserved for use by the DART framework.

end subroutine model_interpolate

!------------------------------------------------------------------

subroutine lon_lat_interpolate(state_handle, ens_size, offset, lon, lat, qty, cat_signal, expected_obs, istatus)
type(ensemble_type), intent(in)  :: state_handle
integer,             intent(in)  :: ens_size
integer(i8),         intent(in)  :: offset
real(r8),            intent(in)  :: lon, lat
integer,             intent(in)  :: qty
integer,             intent(in)  :: cat_signal
real(r8),            intent(out) :: expected_obs(ens_size)
integer,             intent(out) :: istatus(ens_size)

real(r8) :: work_expected_obs(ens_size)
integer  :: var_id, iterations, Niterations, next_offset
integer(i8) :: state_index

if ( .not. module_initialized ) call static_init_model

istatus = 0

var_id = get_varid_from_kind(domain_id, qty)
if (var_id < 0) then
   istatus = 16   ! QTY not in state
   return
endif

if ( cat_signal < 1 )  then
   Niterations = Ncat ! only iterate if aggregating over all categories
else
   Niterations = 1 ! no need to iterate
endif

work_expected_obs = 0.0_r8
expected_obs = 0.0_r8
next_offset = offset

do iterations = 1, Niterations

   ! Get the dart index for the given var at the specified iloc (grid_oi) and jloc (category (offset))
   state_index = get_dart_vector_index(grid_oi,int(next_offset,i4),1, domain_id, var_id)
   
   work_expected_obs = get_state(state_index,state_handle)
   expected_obs = expected_obs+work_expected_obs

   next_offset = iterations + 1 ! increment offset to next category layer for aggregation

enddo
end subroutine lon_lat_interpolate

!------------------------------------------------------------------
! Given an integer index into the state vector structure, returns 
! the associated location.

subroutine get_state_meta_data(index_in, location, qty)

integer(i8),         intent(in)  :: index_in
type(location_type), intent(out) :: location
integer,             intent(out), optional :: qty

real(r8) :: lat, lon, rcat
integer  :: ni_index, hold_index, cat_index, local_var, var_id
! these should be set to the actual location and state quantity

if ( .not. module_initialized ) call static_init_model

call get_model_variable_indices(index_in, ni_index, cat_index, hold_index, kind_index=local_var)

lon = TLON(ni_index)
lat = TLAT(ni_index)

if (debug > 5) print *, 'lon, lat, cat_index = ', lon, lat, cat_index
rcat     = cat_index*1.0_r8
location = set_location(lon, lat, rcat, VERTISLEVEL)

if (present(qty)) then
   qty = local_var
endif

end subroutine get_state_meta_data

!------------------------------------------------------------------
! Does any shutdown and clean-up needed for model

subroutine end_model()

deallocate(TLAT,TLON)

end subroutine end_model

!------------------------------------------------------------------
! write any additional attributes to the output and diagnostic files

subroutine nc_write_model_atts(ncid, domain_id)

integer, intent(in) :: ncid      ! netCDF file identifier
integer, intent(in) :: domain_id

character(len=*), parameter :: routine = 'nc_write_model_atts'

if ( .not. module_initialized ) call static_init_model

call nc_begin_define_mode(ncid)

call nc_add_global_creation_time(ncid)

call nc_add_global_attribute(ncid, "model_source", source )
call nc_add_global_attribute(ncid, "model", "CICE-SCM")

call nc_define_dimension(ncid, 'ni', Nx, routine)
call nc_define_real_variable(ncid, 'TLON', 'ni', routine)
call nc_define_real_variable(ncid, 'TLAT', 'ni', routine)

call nc_end_define_mode(ncid)

call nc_put_variable(ncid, 'TLON', TLON, routine)
call nc_put_variable(ncid, 'TLAT', TLAT, routine)

! Flush the buffer and leave netCDF file open
call nc_synchronize_file(ncid)

end subroutine nc_write_model_atts

!------------------------------------------------------------------

function read_model_time(filename)

character(len=256) :: filename
type(time_type) :: read_model_time

integer :: ncid         ! netcdf file id
integer :: nyr      , & ! year number, in cice restart
           month    , & ! month number, 1 to 12, in cice restart
           mday     , & ! day of the month, in cice restart
           sec          ! elapsed seconds into date, in cice restart
integer :: hour     , & ! hour of the day, needed for dart set_date
           minute   , & ! minute of the hour, needed for dart set_date
           secthismin

character(len=*), parameter :: routine = 'read_model_time'

if ( .not. module_initialized ) call static_init_model

ncid = nc_open_file_readonly(filename, routine)

call nc_get_global_attribute(ncid, 'nyr',   nyr,   routine, filename)
call nc_get_global_attribute(ncid, 'month', month, routine, filename)
call nc_get_global_attribute(ncid, 'mday',  mday,  routine, filename)
call nc_get_global_attribute(ncid, 'sec',   sec,   routine, filename)

call nc_close_file(ncid, routine, filename)

if (nyr == 0) then
  call error_handler(E_ERR, 'read_model_time', &
                     'A model time with year 0 is not supported', & 
                     source)
endif

hour       = int(sec/3600)
minute     = int((sec-hour*3600)/60)
secthismin = int(sec-hour*3600-minute*60)

read_model_time = set_date(nyr, month, mday, hour, minute, secthismin)

end function read_model_time

!------------------------------------------------------------------

subroutine write_model_time(ncid, model_time, adv_to_time)

integer,         intent(in)           :: ncid
type(time_type), intent(in)           :: model_time
type(time_type), intent(in), optional :: adv_to_time

character(len=16), parameter :: routine = 'write_model_time'

integer :: iyear, imonth, iday, ihour, imin, isec
integer :: seconds

if ( .not. module_initialized ) call static_init_model

if (present(adv_to_time)) then
   call get_date(adv_to_time, iyear, imonth, iday, ihour, imin, isec)
   write(string1,*)'CICE/DART not configured to advance CICE.'
   write(string2,*)'called with optional advance_to_time of'
   write(string3,'(i4.4,5(1x,i2.2))')iyear,imonth,iday,ihour,imin, isec
   call error_handler(E_ERR, routine, string1, source, text2=string2, &
                      text3=string3)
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

!===================================================================
! End of model_mod
!===================================================================

end module model_mod
