! The four mHM process modules only require these kinds and constants from FORCES.
module mo_kind
  use iso_fortran_env, only: dp => real64, i4 => int32
  implicit none
end module

module mo_constants
  use mo_kind, only: dp
  implicit none
  real(kind=dp), parameter :: eps_dp = epsilon(1._dp), twothird_dp = 2._dp / 3._dp

end module
