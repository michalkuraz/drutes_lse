module terrain_dem
  use typy, only: ikind, rkind
  use globals, only: nodes_str
  use readtools, only: require_conf_record
  use iso_fortran_env, only: error_unit, iostat_end, iostat_eor
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: sample_dem
contains

  subroutine sample_dem(filename, mesh)

    character(*), intent(in) :: filename
    type(nodes_str), intent(inout) :: mesh
    integer(kind=ikind) :: unit, status, line_number, i, field, code
    integer(kind=ikind), dimension(2) :: dims, lower, upper
    integer(kind=ikind) :: south, north
    integer(kind=ikind) :: node
    logical, dimension(6) :: seen
    logical, dimension(2) :: corner
    character(64) :: key
    character(1024) :: line
    character(512) :: message
    real(kind=rkind), dimension(2) :: origin
    real(kind=rkind) :: cellsize, nodata
    real(kind=rkind), dimension(2) :: pos, fraction
    real(kind=rkind) :: bottom, top
    real(kind=rkind), dimension(:,:), allocatable :: grid

    open(newunit=unit, file=filename, status='old', action='read', iostat=status, iomsg=message)
    if (status /= 0) call fail('cannot open DEM: '//trim(message))
    line_number = 0
    seen = .false.
    nodata = -9999.0_rkind
    do
      read(unit,*,iostat=status) key
      if (status /= 0) call fail('missing DEM raster data')
      backspace(unit)
      do i = 1, len_trim(key)
        code = iachar(key(i:i))
        if (code >= 65 .and. code <= 90) key(i:i) = achar(code + 32)
      end do
      select case (key)
      case ('ncols')
        field = 1
      case ('nrows')
        field = 2
      case ('xllcorner','xllcenter')
        field = 3
      case ('yllcorner','yllcenter')
        field = 4
      case ('cellsize')
        field = 5
      case ('nodata_value')
        field = 6
      case default
        exit
      end select
      if (seen(field)) call fail('duplicate DEM header field '//trim(key))
      seen(field) = .true.
      call require_conf_record(unit, filename, line_number, line, 'DEM header field', 2)
      select case (field)
      case (1,2)
        read(line,*,iostat=status) key, dims(field)
      case (3,4)
        corner(field-2) = index(key,'corner') /= 0
        read(line,*,iostat=status) key, origin(field-2)
      case (5)
        read(line,*,iostat=status) key, cellsize
      case (6)
        read(line,*,iostat=status) key, nodata
      end select
      if (status /= 0) call fail('invalid DEM header value')
    end do
    if (.not. all(seen(:5))) call fail('missing DEM header field')
    if (corner(1) .neqv. corner(2)) call fail('DEM origins must both use corner or both use center')
    if (.not. all(ieee_is_finite([origin,cellsize,nodata]))) call fail('nonfinite DEM header value')
    if (any(dims < 1) .or. cellsize <= 0) call fail('DEM dimensions and cell size must be positive')
    if (corner(1)) origin = origin + 0.5_rkind * cellsize  ! Lower-left cell centre

    allocate(grid(dims(1),dims(2)), stat=status)
    if (status /= 0) call fail('cannot allocate DEM raster')
    call read_values(grid, size(grid,kind=ikind))
    close(unit)

    do node = 1, mesh%kolik
      pos = (mesh%data(node,:) - origin) / cellsize
      if (.not. all(ieee_is_finite(pos)) .or. any(pos < -0.5_rkind) .or. any(pos > dims-0.5_rkind)) &
        call fail_node('node is outside the DEM extent')
      ! Within the outer half-cell, extend the nearest cell centre to the raster edge.
      pos = max(0.0_rkind, min(real(dims-1,rkind), pos))
      where (abs(pos-anint(pos)) <= 8*epsilon(cellsize)*max(1.0_rkind,abs(pos))) pos = anint(pos)
      lower = floor(pos) + 1
      upper = ceiling(pos) + 1
      fraction = pos - (lower-1)
      ! ESRI ASCII Grid stores the northernmost row first.
      south = dims(2) - lower(2) + 1
      north = dims(2) - upper(2) + 1
      if (any(grid(lower(1):upper(1),north:south) == nodata)) call fail_node('NoData in DEM interpolation')
      bottom = grid(lower(1),south) + fraction(1) * (grid(upper(1),south) - grid(lower(1),south))
      top = grid(lower(1),north) + fraction(1) * (grid(upper(1),north) - grid(lower(1),north))
      mesh%altitude(node) = bottom + fraction(2) * (top-bottom)
      if (.not. ieee_is_finite(mesh%altitude(node))) call fail_node('nonfinite interpolated elevation')
    end do
  contains
    ! Read complete numeric tokens in blocks. ASCII Grid permits arbitrary row wrapping.

    subroutine read_values(values, total)

      integer(kind=ikind), intent(in) :: total
      real(kind=rkind), dimension(total), intent(out) :: values
      character(8192) :: block
      character(:), allocatable :: text, remainder
      character(*), parameter :: whitespace = ' '//achar(9)
      integer(kind=ikind) :: used
      integer(kind=ikind) :: count, last, received, read_status, j
      logical :: in_value, is_space

      remainder = ''
      used = 0
      do
        read(unit,'(A)',advance='no',size=received,iostat=read_status) block
        if (read_status == iostat_end) exit
        if (read_status /= 0 .and. read_status /= iostat_eor) call fail('cannot read DEM raster data')
        text = remainder // block(:received)
        last = len(text)
        if (read_status /= iostat_eor) last = scan(text, whitespace, back=.true.)
        remainder = text(last+1:)
        if (verify(text(:last),whitespace//'0123456789.EeDd+-') /= 0) call fail('invalid DEM raster value')
        count = 0
        in_value = .false.
        do j = 1, last
          is_space = index(whitespace,text(j:j)) /= 0
          if (.not. is_space .and. .not. in_value) count = count + 1
          in_value = .not. is_space
        end do
        if (count == 0) cycle
        if (count > total-used) call fail('extra raster data')
        read(text(:last),*,iostat=status) values(used+1:used+count)
        if (status /= 0) call fail('invalid DEM raster value')
        if (.not. all(ieee_is_finite(values(used+1:used+count)))) call fail('nonfinite DEM raster value')
        used = used + count
      end do
      if (used /= total) call fail('missing DEM raster values')
    end subroutine

    subroutine fail(reason)

      character(*), intent(in) :: reason

      write(error_unit,'(3A)') trim(filename), ': ', reason
      error stop 1
    end subroutine

    subroutine fail_node(reason)

      character(*), intent(in) :: reason

      write(error_unit,'(A,I0,A,2(1X,G0))') 'Mesh node ', node, ' at x,y', mesh%data(node,:)
      call fail(reason)
    end subroutine
  end subroutine
end module
