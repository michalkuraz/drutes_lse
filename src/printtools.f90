! Copyright 2008 Michal Kuraz, Petr Mayer, Copyright 2016  Michal Kuraz, Petr Mayer, Johanna Bloecher

! This file is part of DRUtES.
! DRUtES is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
! DRUtES is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
! GNU General Public License for more details.
! You should have received a copy of the GNU General Public License
! along with DRUtES. If not, see <http://www.gnu.org/licenses/>.

!> \file printtools.f90
!! \brief Terminal print functions.
!<


!> \file printtools.f90
!! \brief Terminal print functions.
!<

module printtools
  use typy, only: stdikind, ikind, rkind
  private
  public :: progressbar
  public :: time2finish
  public :: printtime
  public :: print_logo
  public :: print_logo_small
  public :: start_run_log, start_solve_log, report_solve_progress, finish_run_log

  type :: run_clock
    integer(kind=ikind) :: started, solve_started, rate, bucket
  end type run_clock
  type(run_clock), private :: clock

contains

  subroutine start_run_log()
    use core_tools, only: logfile, write_log
    implicit none

    open(newunit=logfile, file='DRUtES.log', action='write', status='replace')
    call system_clock(clock%started, clock%rate)
    call print_logo()
    call print_logo(logfile)
    call write_log('DRUtES LSE is initializing, reading input files')
  end subroutine start_run_log


  subroutine start_solve_log()
    use core_tools, only: write_log
    implicit none

    call system_clock(clock%solve_started)
    clock%bucket = -1
    call write_log('Starting hydrological simulation...')
  end subroutine start_solve_log


  subroutine report_solve_progress(step)
    use globals, only: n_steps, dt_hours
    use core_tools, only: write_log
    implicit none

    integer(kind=ikind), intent(in) :: step
    integer(kind=ikind) :: tick, bucket
    real(kind=rkind) :: elapsed
    character(len=192) :: message

    bucket = floor(20.0_rkind * step / n_steps, kind=ikind)
    if (bucket == clock%bucket) return
    clock%bucket = bucket
    call system_clock(tick)
    elapsed = real(tick - clock%solve_started, rkind) / clock%rate
    write(message,'(a,i0,a,i0,a,f0.1,a,f5.1,a,f0.1,a)') 'Step ', step, '/', n_steps, &
      ' | simulation time ', step * dt_hours, ' h | ', 100.0_rkind * step / n_steps, &
      '% done | estimated solve time remaining ', elapsed * (n_steps - step) / step, ' s'
    call write_log(trim(message))
  end subroutine report_solve_progress


  subroutine finish_run_log()
    use core_tools, only: write_log, logfile
    implicit none

    integer(kind=ikind) :: tick, unit, status
    character(len=160) :: line

    call system_clock(tick)
    write(line,'(a,f0.2,a)') 'Elapsed wall time = ', real(tick - clock%started, rkind) / clock%rate, ' s'
    call write_log(trim(line))
    open(newunit=unit, file='/proc/self/status', status='old', action='read', iostat=status)
    if (status == 0) then
      do
        read(unit,'(a)',iostat=status) line
        if (status /= 0) exit
        if (index(line,'VmHWM:') == 1) then
          call write_log('Peak resident memory (Linux VmHWM) '//trim(adjustl(line(7:))))
          exit
        end if
      end do
      close(unit)
    end if
    call write_log('Model run completed successfully.')
    close(logfile)
  end subroutine finish_run_log

  !> if default output is stdout, then this procedure prints nice progress bar

  subroutine progressbar(j)

    use globals
    implicit none

    integer(kind=stdikind), intent(in) :: j
    integer(kind=stdikind), save :: print_pos
    integer(kind=stdikind) :: k
    character(len=62) :: bar

    if (j < 1) then
      print_pos = -1
    end if

    if (terminal == 6) then
      if (j > print_pos) then
        bar = "???% |                                                  |"
        write(unit=bar(1:3), fmt="(i3)") j
        do k = 1, nint(j/2.0)
          bar(6+k:6+k) = "*"
        end do

        write(unit=terminal, fmt="(a1,a1,a63)", advance="no") "+", char(13), bar
        flush(terminal)

        print_pos = print_pos + 1
        if (j >= 100) then
          write(unit=terminal, fmt=*) "  "
          print_pos = 0
        end if
      end if
      return
    else
      return
    end if

  end subroutine progressbar


  subroutine printtime(message, t)

    use globals
    implicit none

    character(len=*), intent(in) :: message
    real(kind=4), intent(in) :: t

    select case (int(t))
      case (0:60)
        write(unit=terminal, fmt="(a, F10.2, a)") trim(message), t, " s"
      case (61:3600)
        write(unit=terminal, fmt="(a, F10.2, a)") trim(message), t/60, " min"
      case (3601:86400)
        write(unit=terminal, fmt="(a, F10.2, a)") trim(message), t/3600, " hrs"
      case (86401:2592000)
        write(unit=terminal, fmt="(a, F10.2, a)") trim(message), t/86400, " days"
      case (2592001:31536000)
        write(unit=terminal, fmt="(a, F10.2, a)") trim(message), t/2592000, " months"
      case default
        write(unit=terminal, fmt=*) trim(message), t/31536000, " " // achar(27)//'[43m', &
             " YEARS !!!!...:)" // achar(27)//'[0m'
    end select

  end subroutine printtime


  subroutine time2finish()

  use globals
  use core_tools
  use debug_tools
  implicit none

  ! tmp, tmp1, sim_time, start_time, end_time, time, www
  ! are taken from module globals

  real(kind=rkind) :: now
  integer(kind=stdikind) :: fileid, ierrtime

  ! Try to read system uptime (Linux); fall back to CPU_TIME otherwise
  open(newunit=fileid, file="/proc/uptime", action="read", status="old", iostat=ierrtime)

  if (ierrtime /= 0) then
    call cpu_time(now)
  else
    read(unit=fileid, fmt=*) now
    close(fileid)
  end if

  ! Progress percentage
  tmp1 = min(100.0, time/end_time*100.0)

  ! Estimated time to finish
  tmp  = max(0.0, (end_time - time) / (time / (now - start_time)))

  select case (int(tmp))
    case (0:60)
      write(unit=terminal, fmt="(a, F10.2, a)") " #time to finish =", tmp, " s"
    case (61:3600)
      write(unit=terminal, fmt="(a, F10.2, a)") " #time to finish =", tmp/60, " min"
    case (3601:86400)
      write(unit=terminal, fmt="(a, F10.2, a)") " #time to finish =", tmp/3600, " hrs"
    case (86401:2592000)
      write(unit=terminal, fmt="(a, F10.2, a)") " #time to finish =", tmp/86400, " days"
    case (2592001:31536000)
      write(unit=terminal, fmt="(a, F10.2, a)") " #time to finish =", tmp/2592000, " months"
    case default
      write(unit=terminal, fmt=*) " #time to finish =", tmp/31536000, " " // achar(27)//'[43m', &
           " YEARS !!!!...:)" // achar(27)//'[0m'
  end select

  write(unit=terminal, fmt="(F10.2, a)") tmp1, "% done"

  if (www) then
    call find_unit(fileid, 1000)
    open(unit=fileid, file="4www/progress", status="replace", action="write")
    write(unit=fileid, fmt=*) tmp1

    select case (nint(tmp))
      case (0:60)
        write(unit=fileid, fmt="(a, F10.2, a)") " #time to finish =", tmp, " s"
      case (61:3600)
        write(unit=fileid, fmt="(a, F10.2, a)") " #time to finish =", tmp/60, " min"
      case (3601:86400)
        write(unit=fileid, fmt="(a, F10.2, a)") " #time to finish =", tmp/3600, " hrs"
      case (86401:2592000)
        write(unit=fileid, fmt="(a, F10.2, a)") " #time to finish =", tmp/86400, " days"
      case (2592001:31536000)
        write(unit=fileid, fmt="(a, F10.2, a)") " #time to finish =", tmp/2592000, " months"
      case default
        write(unit=fileid, fmt=*) " #time to finish =", tmp/31536000, " " // achar(27)//'[43m', &
             " YEARS !!!!...:)" // achar(27)//'[0m'
    end select

    close(fileid)
  end if

end subroutine time2finish


  subroutine print_logo(fileid)

    use globals
    implicit none

    integer(kind=stdikind), intent(in), optional :: fileid
    integer(kind=stdikind) :: iunit

    if (present(fileid)) then
      iunit = fileid
    else
      iunit = terminal
    end if

    write(unit=iunit, fmt=*) "#              _____________________  _______________________             #"
    write(unit=iunit, fmt=*) "#              ___  __ \__  __ \_  / / /_  /___  ____/_  ___/             #"
    write(unit=iunit, fmt=*) "#              __  / / /_  /_/ /  / / /_  __/_  __/  _____ \              #"
    write(unit=iunit, fmt=*) "#              _  /_/ /_  _, _// /_/ / / /_ _  /___  ____/ /              #"
    write(unit=iunit, fmt=*) "#              /_____/ /_/ |_| \____/  \__/ /_____/  /____/               #"
    write(unit=iunit, fmt=*) "#                                                                         #"
    write(unit=iunit, fmt=*) " "

  end subroutine print_logo


  subroutine print_logo_small(fileid)

    use globals
    implicit none

    integer(kind=stdikind), intent(in), optional :: fileid
    integer(kind=stdikind) :: iunit

    if (present(fileid)) then
      iunit = fileid
    else
      iunit = terminal
    end if

    write(unit=iunit, fmt=*) "#              +-++-++-++-++-++-+                                         #"
    write(unit=iunit, fmt=*) "#              |D||R||U||t||E||S|                                         #"
    write(unit=iunit, fmt=*) "#              +-++-++-++-++-++-+                                         #"

  end subroutine print_logo_small

end module printtools
