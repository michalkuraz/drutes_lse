! Copyright 2008 Michal Kuraz, Petr Mayer, Copyright 2016  Michal Kuraz,
! Petr Mayer, Johanna Bloecher
!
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

!> \file readtools.f90
!! \brief Tools for reading input config files.
!<

module readtools
  use typy, only: stdikind, ikind
  private :: check_record_length
  public :: file_error
  public :: fileread
  private :: read_int, read_int_std, read_int_array, read_real,  read_real_array, read_char, read_char_array
  public :: comment, reverse_comment
  public :: next_conf_record, require_conf_record, conf_error
!  public :: readbcvals
!  public :: set_tensor
  public :: read_sep

  interface fileread
    module procedure read_int
    module procedure read_int_std
    module procedure read_int_array
    module procedure read_real
    module procedure read_real_quad
    module procedure read_real_array
    module procedure read_real_quad_array
    module procedure read_char
    module procedure read_logical
    module procedure read_char_array
    module procedure read_logical_array
  end interface fileread

contains

  ! DRUtES configuration records are positional, with blank and # comment lines.

  subroutine next_conf_record(unit, line, line_number, status)

    use, intrinsic :: iso_fortran_env, only: iostat_end, iostat_eor
    integer(kind=ikind), intent(in) :: unit
    character(len=*), intent(out) :: line
    integer(kind=ikind), intent(inout) :: line_number
    integer(kind=ikind), intent(out) :: status
    integer(kind=ikind) :: first, last
    character(len=*), parameter :: whitespace = ' '//achar(9)

    do
      read(unit, '(A)', advance='no', iostat=status) line
      if (status == iostat_end) then
        backspace(unit)
        return
      end if
      line_number = line_number + 1
      if (status /= iostat_eor) return
      first = verify(line, whitespace)
      if (first == 0) cycle
      if (line(first:first) == '#') cycle
      last = verify(line, whitespace, back=.true.)
      line = line(first:last)
      return
    end do
  end subroutine next_conf_record

  subroutine require_conf_record(unit, filename, line_number, line, description, field_count, alternative_count)

    use, intrinsic :: iso_fortran_env, only: iostat_eor
    integer(kind=ikind), intent(in) :: unit
    integer(kind=ikind), intent(inout) :: line_number
    character(len=*), intent(in) :: filename, description
    character(len=*), intent(out) :: line
    integer(kind=stdikind), intent(in), optional :: field_count, alternative_count
    integer(kind=ikind) :: status, fields, i
    logical :: in_field, in_space

    call next_conf_record(unit, line, line_number, status)
    if (status /= iostat_eor) call conf_error(filename, line_number, 'expected '//description)
    if (.not. present(field_count)) return
    fields = 0
    in_field = .false.
    do i = 1, len_trim(line)
      in_space = line(i:i) == ' ' .or. line(i:i) == achar(9)
      if (.not. in_space .and. .not. in_field) fields = fields + 1
      in_field = .not. in_space
    end do
    if (present(alternative_count)) then
      if (fields == alternative_count) fields = field_count
    end if
    if (fields /= field_count .or. scan(line, ',/*') /= 0) &
      call conf_error(filename, line_number, 'invalid '//description)
  end subroutine require_conf_record

  subroutine conf_error(filename, line_number, message)

    use, intrinsic :: iso_fortran_env, only: error_unit
    character(len=*), intent(in) :: filename, message
    integer(kind=ikind), intent(in) :: line_number

    write(error_unit,'(A,A,A,I0,A,A)') 'Invalid configuration ', trim(filename), ', line ', line_number, ': ', trim(message)
    error stop 1
  end subroutine conf_error

  subroutine read_int(i, fileid, errmsg, ranges, minimal, maximal, noexit)

    use typy
    use globals
    integer(kind=ikind), intent(out) :: i
    integer(kind=stdikind), intent(in) :: fileid
    character(len=*), intent(in), optional :: errmsg
    integer(kind=ikind), dimension(:), intent(in), optional :: ranges
    integer(kind=stdikind), intent(in), optional :: minimal, maximal
    logical, intent(in), optional :: noexit

    logical :: go4exit = .false.
    integer(kind=stdikind) :: ierr

    call comment(fileid)
    read(unit=fileid, fmt=*, iostat=ierr) i

    if (ierr /= 0) then
      if (present(errmsg)) then
        call file_error(fileid, errmsg)
      end if
      call file_error(fileid)
    end if

    ! --- Range checks using 'ranges' OR minimal/maximal ---
    if (present(ranges)) then
      if (i < ranges(1) .or. i > ranges(2)) then
        write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
        if (.not. present(noexit)) then
          go4exit = .true.
        else
          if (.not. noexit) then
            go4exit = .true.
          end if
        end if
        if (go4exit) then
          if (present(errmsg)) then
            call file_error(fileid,errmsg)
          else
            call file_error(fileid)
          end if
        end if
      end if
    else
      ! Fallback: use minimal/maximal if supplied
      if (present(minimal)) then
        if (i < minimal) then
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "input value is below minimal allowed" //achar(27)//'[0m'
          if (.not. present(noexit)) then
            go4exit = .true.
          else
            if (.not. noexit) go4exit = .true.
          end if
          if (go4exit) then
            if (present(errmsg)) then
              call file_error(fileid,errmsg)
            else
              call file_error(fileid)
            end if
          end if
        end if
      end if

      if (present(maximal)) then
        if (i > maximal) then
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "input value is above maximal allowed" //achar(27)//'[0m'
          if (.not. present(noexit)) then
            go4exit = .true.
          else
            if (.not. noexit) go4exit = .true.
          end if
          if (go4exit) then
            if (present(errmsg)) then
              call file_error(fileid,errmsg)
            else
              call file_error(fileid)
            end if
          end if
        end if
      end if
    end if

  end subroutine read_int


  subroutine read_int_std(i, fileid, errmsg, ranges, noexit)

    use typy
    use globals
    integer(kind=lowikind), intent(out) :: i
    integer(kind=stdikind), intent(in) :: fileid
    character(len=*), intent(in), optional :: errmsg
    integer(kind=ikind), dimension(:), intent(in), optional :: ranges
    logical, intent(in), optional :: noexit

    integer(kind=stdikind) :: ierr

    call comment(fileid)
    read(unit=fileid, fmt=*, iostat=ierr) i

    if (ierr /= 0) then
      if (.not. present(noexit)) then
        if (present(errmsg)) then
          call file_error(fileid,errmsg)
        else
          call file_error(fileid)
        end if
      end if
    end if

    if (present(ranges)) then
      if (i < ranges(1) .or. i > ranges(2)) then
        write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
        if (.not. present(noexit)) then
          if (present(errmsg)) then
            call file_error(fileid,errmsg)
          else
            call file_error(fileid)
          end if
        end if
      end if
    end if

  end subroutine read_int_std


  subroutine check_record_length(unit, count, errmsg)

    use iso_fortran_env, only: iostat_eor, iostat_end
    use typy, only: qprec
    integer(kind=stdikind), intent(in) :: unit
    integer(kind=ikind), intent(in) :: count
    character(len=*), intent(in), optional :: errmsg
    character(len=:), allocatable :: record
    character(len=256) :: chunk
    real(kind=qprec), dimension(count) :: values
    real(kind=qprec) :: extra
    integer(kind=ikind) :: status, used

    record = ''
    do
      read(unit, '(A)', advance='no', size=used, iostat=status) chunk
      record = record // chunk(:used)
      if (status == iostat_eor) exit
      if (status /= 0) call file_error(unit, errmsg)
    end do
    read(record, *, iostat=status) values
    if (status == 0) then
      read(record, *, iostat=status) values, extra
      if (status == iostat_end) then
        backspace(unit)
        return
      end if
    end if
    write(*,*) 'Incorrect number of values in input record. Expected ', count
    call file_error(unit, errmsg)
  end subroutine check_record_length


  subroutine read_int_array(r, fileid, ranges, errmsg, checklen, noexit)

    use typy
    use globals
    integer(kind=ikind), dimension(:), intent(out) :: r
    integer(kind=stdikind), intent(in) :: fileid
    integer(kind=ikind), dimension(:), optional :: ranges
    character(len=*), intent(in), optional :: errmsg
    logical, intent(in), optional :: checklen
    logical, intent(in), optional :: noexit

    integer(kind=stdikind) :: ierr
    integer(kind=ikind) :: i
    logical :: terminate = .false.

    call comment(fileid)

    if (present(checklen)) then
      if (checklen) call check_record_length(fileid, size(r, kind=ikind), errmsg)
    end if

    call comment(fileid)
    read(unit=fileid, fmt=*, iostat=ierr) r

    if (ierr /= 0) then
      if (.not. present(noexit)) then
        terminate = .true.
      else
        if (noexit) then
          terminate = .false.
        else
          terminate = .true.
        end if
      end if
    end if

    if (terminate) then
      if (present(errmsg)) then
        call file_error(fileid,errmsg)
      end if
      if (.not. present(noexit)) then
        if (present(errmsg)) then
          call file_error(fileid,errmsg)
        else
          call file_error(fileid)
        end if
      end if
    end if

    if (present(ranges)) then
      do i = 1, ubound(r,1)
        if (r(i) < ranges(1) .or. r(i) > ranges(2)) then
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
          call file_error(fileid, errmsg)
        end if
      end do
    end if

  end subroutine read_int_array


  subroutine read_real(r, fileid, ranges, errmsg, noexit)

    use typy
    use globals
    real(kind=rkind), intent(out) :: r
    integer(kind=stdikind), intent(in) :: fileid
    real(kind=rkind), dimension(:), optional :: ranges
    character(len=*), intent(in), optional :: errmsg
    logical, intent(in), optional :: noexit

    integer(kind=stdikind) :: ierr
    logical :: terminate = .false.

    call comment(fileid)
    read(unit=fileid, fmt=*, iostat=ierr) r

    if (present(ranges)) then
      if (r < ranges(1) .or. r > ranges(2)) then
        write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
        ierr = -1
      end if
    end if

    if (ierr /= 0) then
      if (.not. present(noexit)) then
        terminate = .true.
      else
        if (noexit) then
          terminate = .false.
        else
          terminate = .true.
        end if
      end if
    end if

    if (terminate) then
      if (present(errmsg)) then
        call file_error(fileid,errmsg)
      else
        call file_error(fileid)
      end if
    end if

  end subroutine read_real


  subroutine read_real_quad(r, fileid, ranges, errmsg, noexit)

    use typy
    use globals
    real(kind=qprec), intent(out) :: r
    integer(kind=stdikind), intent(in) :: fileid
    real(kind=qprec), dimension(:), optional :: ranges
    character(len=*), intent(in), optional :: errmsg
    logical, intent(in), optional :: noexit

    integer(kind=stdikind) :: ierr
    logical :: terminate = .false.

    call comment(fileid)
    read(unit=fileid, fmt=*, iostat=ierr) r

    if (present(ranges)) then
      if (r < ranges(1) .or. r > ranges(2)) then
        write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
        ierr = -1
      end if
    end if

    if (ierr /= 0) then
      if (.not. present(noexit)) then
        terminate = .true.
      else
        if (noexit) then
          terminate = .false.
        else
          terminate = .true.
        end if
      end if
    end if

    if (terminate) then
      if (present(errmsg)) then
        call file_error(fileid,errmsg)
      else
        call file_error(fileid)
      end if
    end if

  end subroutine read_real_quad


  subroutine read_real_array(r, fileid, ranges, errmsg, checklen, noexit, eof)

    use typy
    use globals
    real(kind=rkind), dimension(:), intent(out) :: r
    integer(kind=stdikind), intent(in) :: fileid
    real(kind=rkind), dimension(:), optional :: ranges
    character(len=*), intent(in), optional :: errmsg
    logical, intent(in), optional :: checklen
    logical, intent(in), optional :: noexit
    logical, intent(out), optional :: eof

    integer(kind=stdikind) :: ierr
    integer(kind=ikind) :: i
    logical :: terminate = .false.
    logical :: noexit_local

    call comment(fileid)

    if (present(noexit)) then
      noexit_local = noexit
    else
      noexit_local = .false.
    end if

    if (present(checklen)) then
      if (checklen) call check_record_length(fileid, size(r, kind=ikind), errmsg)
    end if

    call comment(fileid)
    read(unit=fileid, fmt=*, iostat=ierr) r
    if (present(eof)) then
      eof = .false.
    end if

    if (ierr /= 0) then
      terminate = .true.
    end if

    if (terminate) then
      if (present(errmsg)) then
        if (.not. noexit_local) call file_error(fileid,errmsg)
      else
        if (.not. noexit_local) call file_error(fileid)
      end if
    end if

    if (present(ranges)) then
      do i = 1, ubound(r,1)
        if (r(i) < ranges(1) .or. r(i) > ranges(2)) then
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
          if (.not. noexit_local) then
            call file_error(fileid, errmsg)
          else
            if (present(eof)) eof = .true.
          end if
        end if
      end do
    end if

  end subroutine read_real_array


  subroutine read_real_quad_array(r, fileid, ranges, errmsg, checklen, noexit, eof)

    use typy
    use globals
    real(kind=qprec), dimension(:), intent(out) :: r
    integer(kind=stdikind), intent(in) :: fileid
    real(kind=qprec), dimension(:), optional :: ranges
    character(len=*), intent(in), optional :: errmsg
    logical, intent(in), optional :: checklen
    logical, intent(in), optional :: noexit
    logical, intent(out), optional :: eof

    integer(kind=stdikind) :: ierr
    integer(kind=ikind) :: i
    logical :: terminate = .false.
    logical :: noexit_local

    call comment(fileid)

    if (present(noexit)) then
      noexit_local = noexit
    else
      noexit_local = .false.
    end if

    if (present(checklen)) then
      if (checklen) call check_record_length(fileid, size(r, kind=ikind), errmsg)
    end if

    call comment(fileid)
    read(unit=fileid, fmt=*, iostat=ierr) r
    if (present(eof)) then
      eof = .false.
    end if

    if (ierr /= 0) then
      terminate = .true.
    end if

    if (terminate) then
      if (present(errmsg)) then
        if (.not. noexit_local) call file_error(fileid,errmsg)
      else
        if (.not. noexit_local) call file_error(fileid)
      end if
    end if

    if (present(ranges)) then
      do i = 1, ubound(r,1)
        if (r(i) < ranges(1) .or. r(i) > ranges(2)) then
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "incorrect ranges of input parameter(s)" //achar(27)//'[0m'
          if (.not. noexit_local) then
            call file_error(fileid, errmsg)
          else
            if (present(eof)) eof = .true.
          end if
        end if
      end do
    end if

  end subroutine read_real_quad_array


  subroutine read_char(ch, fileid, errmsg, options, noexit)

    use debug_tools
    use core_tools

    character(len=*), intent(out) :: ch
    integer(kind=stdikind), intent(in) :: fileid
    character(len=*), intent(in), optional :: errmsg
    character(len=*), dimension(:), intent(in), optional :: options
    logical, intent(in), optional :: noexit

    integer(kind=stdikind) :: ierr, i
    logical :: ok = .true.
    logical :: terminate = .false.

    call comment(fileid)
    read(unit=fileid, fmt="(a)", iostat=ierr) ch

    if (present(options)) then
      ok = .false.
      do i = 1, ubound(options, 1)
        if (cut(ch) == cut(options(i))) then
          ok = .true.
          exit
        end if
      end do
    end if

    if (ierr /= 0 .or. .not. ok) then
      if (.not. present(noexit)) then
        terminate = .true.
      else
        if (noexit) then
          terminate = .false.
        else
          terminate = .true.
        end if
      end if
    end if

    if (terminate) then
      if (.not. ok) then
        print *, "the value in your input file was: ", trim(ch)
        print *, "however the allowed options for this field are:"
        do i = 1, ubound(options,1)
          print *, "-  ", cut(options(i))
        end do
      end if
      if (present(errmsg)) then
        call file_error(fileid,errmsg)
      else
        call file_error(fileid)
      end if
    end if

  end subroutine read_char


  subroutine read_char_array(r, fileid, options, errmsg, noexit)

    use typy
    character(len=*), dimension(:), intent(out) :: r
    integer(kind=stdikind), intent(in) :: fileid
    character(len=*), dimension(:), optional :: options
    character(len=*), intent(in), optional :: errmsg
    logical, intent(in), optional :: noexit

    integer(kind=stdikind) :: ierr
    integer(kind=ikind) :: i, j
    logical :: ok
    logical :: terminate = .false.

    call comment(fileid)
    read(unit=fileid, fmt=*, iostat=ierr) r

    if (ierr /= 0) then
      terminate = .true.
      if (present(noexit)) then
        if (noexit) then
          terminate = .false.
        else
          terminate = .true.
        end if
      end if
    end if

    if (terminate) then
      if (present(errmsg)) then
        call file_error(fileid,errmsg)
      else
        call file_error(fileid)
      end if
    end if

    if (present(options)) then
      do i = 1, ubound(r,1)
        ok = .false.
        optcheck: do j = 1, ubound(options,1)
          if (r(i) == options(j)) then
            ok = .true.
            exit optcheck
          end if
        end do optcheck
        if (.not. ok) then
          call file_error(fileid, errmsg)
        end if
      end do
    end if

  end subroutine read_char_array


  subroutine read_logical(l, fileid, errmsg, noexit, defaultval, success)

    use globals
    logical, intent(out) :: l
    integer(kind=stdikind), intent(in) :: fileid
    character(len=*), intent(in), optional :: errmsg
    logical, intent(in), optional :: noexit
    logical, intent(in), optional :: defaultval
    logical, intent(out), optional :: success

    integer(kind=stdikind) :: ierr
    character(len=1) :: ch
    logical :: terminate = .false.

    call comment(fileid)
    read(unit=fileid, fmt=*, iostat=ierr) ch

    if (ierr == 0) then
      if (present(success)) success = .true.
      select case(ch)
        case("y")
          l = .true.
        case("n")
          l = .false.
        case default
          ierr = -1
          write(unit=terminal, fmt=*) " " //achar(27)//'[43m', "You have defined incorrect value for logical parameter" &
             //achar(27)//'[0m'
      end select
    end if

    if  (ierr /= 0 ) then
      if (.not. present(noexit)) then
        terminate = .true.
      else
        if (noexit) then
          terminate = .false.
        else
          terminate = .true.
        end if
      end if

      if (.not. present(defaultval)) then
        if (terminate) then
          if (present(errmsg)) then
            call file_error(fileid,errmsg)
          else
            call file_error(fileid)
          end if
        end if
      else
        l = defaultval
        if (present(success)) success = .false.
      end if
    end if

  end subroutine read_logical


  subroutine read_logical_array(yes, fileid,  errmsg, noexit)

    use typy
    use globals
    logical, dimension(:), intent(out) :: yes
    integer(kind=stdikind), intent(in) :: fileid
    character(len=*), intent(in), optional :: errmsg
    logical, intent(in), optional :: noexit

    integer(kind=ikind) :: i
    character(len=1), dimension(:), allocatable :: tmpdata
    logical :: noexit_loc

    if (present(noexit)) then
      noexit_loc = noexit
    else
      noexit_loc = .false.
    end if

    allocate(tmpdata(ubound(yes,1)))
    call read_char_array(tmpdata, fileid, NOEXIT=.true.)

    do i = 1, ubound(tmpdata,1)
      if (tmpdata(i) /= "y" .and. tmpdata(i) /= "n") then
        if (.not. noexit_loc) then
          if (present(errmsg)) then
            call file_error(fileid, errmsg)
          else
            call file_error(fileid, errmsg="Incorrect inputs, have you set all required [y/n] values?")
          end if
        end if
      else
        if (tmpdata(i) == "y") yes(i)=.true.
        if (tmpdata(i) == "n") yes(i)=.false.
      end if
    end do

  end subroutine read_logical_array


  subroutine read_sep(fileid)

    integer(kind=stdikind), intent(in) :: fileid
    character(len=3) :: separator

    call fileread(separator, fileid, options=(/"---"/), errmsg="Missing block separator. Check your inputs.")

  end subroutine read_sep


  subroutine file_error(iunit, errmsg)

    use core_tools
    use globals

    integer(kind=stdikind), intent(in) :: iunit
    character(len=*), intent(in), optional :: errmsg

    character(len=512) :: filename
    character(len=256) :: iaction
    integer(kind=stdikind) :: line, i_err, err_read
    integer(kind=likind) :: i1
    character(len=4096) :: string

    string = "last value"
    inquire(unit=iunit, name=filename, action=iaction)
    backspace(unit=iunit, iostat = i_err)

    read(unit=iunit, fmt=*, iostat = err_read) string

    ! Count records after the offending record, then count from the beginning.
    i1 = 0
    do
      read(iunit, '(A)', iostat=i_err)
      if (i_err /= 0) exit
      i1 = i1 + 1
    end do
    rewind(iunit)
    line = 0
    do
      read(iunit, '(A)', iostat=i_err)
      if (i_err /= 0) exit
      line = line + 1
    end do
    line = max(1_ikind, int(line, ikind) - i1)

    print *, "-------------------------------------------------------------------"
    print *, "  "
    print *, " " //achar(27)//'[43m', "!!ERROR!!" //achar(27)//'[0m', &
             "  in reading from file: ", trim(filename), " near line: ", line, &
             " opened with status: ", trim(iaction),  " -> exiting DRUtES"
    print *, "  "

    if (err_read == 0) write(unit=terminal, fmt=*) "the value you have typed is: ", trim(string)
    write(unit=terminal, fmt=*) "--------------------------------"

    if (present(errmsg)) then
      write(unit=terminal, fmt=*) " " //achar(27)//'[43m', cut(errmsg) //achar(27)//'[0m'
    end if

    stop

  end subroutine file_error


  subroutine comment(Unit, mark)

    integer(kind=stdikind), intent(in) :: Unit
    character(len=1), intent(in), optional :: mark
    character(len=1) :: symbol
    character(len=1) :: String
    integer(kind=stdikind) :: i_err

    if (present(mark)) then
      symbol = mark
    else
      symbol = "#"
    end if

    do
      read(unit=Unit,fmt = *, iostat = i_err ) String
      if (i_err /= 0) then
        return
      end if
      if (String == symbol) then
        cycle
      else
        backspace Unit
        return
      endif
    end do

  end subroutine comment


  subroutine reverse_comment(Unit,mark)

    use debug_tools
    integer(kind=stdikind), intent(in) :: Unit
    character(len=1), intent(in), optional :: mark
    character(len=1) :: symbol
    character(len=1) :: String
    integer(kind=stdikind) :: i_err

    if (present(mark)) then
      symbol = mark
    else
      symbol = "#"
    end if

    do
      read(unit=Unit,fmt = *, iostat = i_err ) String
      print *, String , i_err
      call wait()

      if (i_err /= 0) then
        return
      end if

      if (String == symbol) then
        print *, "vifu", String, symbol
        backspace Unit
        backspace Unit
      else
        backspace Unit
        return
      end if
    end do

  end subroutine reverse_comment

end module readtools
