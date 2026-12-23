! DART software - Copyright UCAR. This open source software is provided
! by UCAR, "as is", without charge, subject to all terms of use at
! http://www.image.ucar.edu/DAReS/DART/DART_download

! threed_sphere get_dist WITHOUT an obs type while per-type vertical normalization is on.
!
! get_dist requires type1 in this case, but only issues E_MSG ("obs type required ...")
! and then indexes per_type_vert_norm(which_vert, type1) with type1 absent: undefined behaviour.
! Expected today: the message, then a crash or an arbitrary distance.
! If the check were E_ERR, the program would stop with the message instead.

program test_missing_type

use types_mod,     only : r8
use utilities_mod, only : initialize_utilities, finalize_utilities
use location_mod,  only : location_type, set_location, get_dist, VERTISHEIGHT

implicit none

type(location_type) :: low, high
real(r8) :: d

call initialize_utilities('test_missing_type')

low  = set_location(260.0_r8, 40.0_r8,    0.0_r8, VERTISHEIGHT)
high = set_location(260.0_r8, 40.0_r8, 1000.0_r8, VERTISHEIGHT)

d = get_dist(low, high)   ! no type1

print *, 'get_dist returned without stopping: ', d
print *, '(valid answers would be 1.0 for the special type or 0.1 for a default type)'

call finalize_utilities()

end program test_missing_type
