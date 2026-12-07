module discharge_output
  use typy, only: ikind, rkind
  use globals, only: nodes, elements, dt_hours, steps_per_day
  use routing, only: node_discharge_field
  use model_config, only: profile_elements
  implicit none
  private
  public :: open_discharge_output, record_discharge, close_discharge_output

  type :: discharge_files
    integer(kind=ikind) :: profiles, mesh
    real(kind=rkind), dimension(:), allocatable :: hourly, daily_sum
  end type discharge_files
  type(discharge_files) :: output

contains

  subroutine open_discharge_output()
    integer(kind=ikind) :: i, gmsh_type

    if (any(profile_elements > elements%kolik)) error stop 'Closure-profile element ID exceeds mesh size'
    allocate(output%hourly(elements%kolik), output%daily_sum(elements%kolik), source=0.0_rkind)
    open(newunit=output%profiles, file='closure_profiles.csv', status='replace', action='write')
    write(output%profiles,'(a)') 'hour_ending,element,discharge_m3s'
    open(newunit=output%mesh, file='daily_routed_runoff.msh', status='replace', action='write')
    write(output%mesh,'(a)') '$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes'
    write(output%mesh,'(i0)') nodes%kolik
    do i = 1, nodes%kolik
      write(output%mesh,'(i0,3(1x,es24.16e3))') i, nodes%data(i,:), nodes%altitude(i)
    end do
    write(output%mesh,'(a)') '$EndNodes', '$Elements'
    write(output%mesh,'(i0)') elements%kolik
    gmsh_type = merge(3_ikind, 2_ikind, elements%sides == 4)
    do i = 1, elements%kolik
      write(output%mesh,'(*(i0,1x))') i, gmsh_type, 2, elements%material(i), 1, elements%data(i,:elements%sides)
    end do
    write(output%mesh,'(a)') '$EndElements'
  end subroutine open_discharge_output


  subroutine record_discharge(step)
    integer(kind=ikind), intent(in) :: step
    integer(kind=ikind) :: i, el, day

    output%hourly = node_discharge_field(1_ikind)
    do i = 1, size(profile_elements)
      el = profile_elements(i)
      write(output%profiles,'(f0.3,",",i0,",",es24.16e3)') step * dt_hours, el, output%hourly(el)
    end do
    output%daily_sum = output%daily_sum + output%hourly
    if (mod(step,steps_per_day) /= 0) return

    ! One scalar per surface element. View time is elapsed days at the
    ! interval end; Gmsh time-step indices are zero-based.
    day = step / steps_per_day
    write(output%mesh,'(a)') '$ElementData', '1', '"Daily mean routed discharge [m3/s]"', '1'
    write(output%mesh,'(i0)') day, 3, day-1, 1, elements%kolik
    write(output%mesh,'(i0,1x,es24.16e3)') (el, output%daily_sum(el)/steps_per_day, el=1,elements%kolik)
    write(output%mesh,'(a)') '$EndElementData'
    flush(output%profiles)
    flush(output%mesh)
    output%daily_sum = 0.0_rkind
  end subroutine record_discharge


  subroutine close_discharge_output()
    close(output%profiles)
    close(output%mesh)
    deallocate(output%hourly, output%daily_sum)
  end subroutine close_discharge_output

end module discharge_output
