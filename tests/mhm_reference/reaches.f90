! Controlled confluence, nodes 1 and 3 drain to the outlet at node 2.
! The build imports the coefficient and link-update statements from the mRM checkout.
program reach_reference
  use mo_kind, only: dp, i4
  implicit none
  type coefficients
    real(kind=dp) :: routing_substep
    real(kind=dp), dimension(3) :: nu1, nu2
  end type
  type link_state
    real(kind=dp), dimension(3) :: current_routed
  end type
  type(coefficients) :: self
  type(link_state) :: state
  include 'cadence.inc'
  real(kind=dp), dimension(3) :: k
  real(kind=dp) :: xi, inflow, prev_routed, prev_inflow, nu1, nu2
  real(kind=dp), dimension(3) :: sums, depth, area
  real(kind=dp), dimension(3) :: lateral, previous_input, last_out
  real(kind=dp) :: shortest, control_step
  integer(kind=i4) :: n, t, iterations, s, hours

  read(*,*) hours, area, k(1), k(3), control_step
  shortest = min(k(1), k(3))
  self%routing_substep = min(3600._dp, max(routing_steps(1), maxval(routing_steps, mask=routing_steps <= shortest)))
  if (control_step > 0._dp) self%routing_substep = control_step
  iterations = nint(3600._dp/self%routing_substep)
  xi = routing_space_weight
  previous_input = 0._dp
  last_out = 0._dp
  do n = 1, 3, 2
    include 'coefficients.inc'
  end do
  do t = 1, hours
    read(*,*) depth
    lateral = depth * area * 0.001_dp / 3600._dp
    sums = 0._dp
    do s = 1, iterations
      do n = 1, 3, 2
        inflow = lateral(n)
        prev_inflow = previous_input(n)
        prev_routed = last_out(n)
        nu1 = self%nu1(n)
        nu2 = self%nu2(n)
        include 'link_update.inc'
        previous_input(n) = inflow
        last_out(n) = state%current_routed(n)
        sums(n) = sums(n) + inflow
      end do
      sums(2) = sums(2) + (lateral(2) + state%current_routed(1) + state%current_routed(3))
    end do
    write(*,'(*(ES24.16E3,1X))') self%routing_substep, sums / iterations
  end do
end program
