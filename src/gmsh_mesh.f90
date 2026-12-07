module gmsh_mesh
  use typy, only: ikind, rkind, stdikind
  use globals, only: nodes_str
  use iso_fortran_env, only: error_unit, iostat_eor
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: read_gmsh_v2

  ! Map positive Gmsh tags to dense indices without allocating up to the largest tag.
  type :: tag_map
    integer(kind=ikind), dimension(:), allocatable :: head, link, tags
  end type
  character(*), parameter :: spaces = ' ' // achar(9)

contains

  subroutine init_map(map, count)

    type(tag_map), intent(out) :: map
    integer(kind=ikind), intent(in) :: count

    allocate(map%head(count), map%link(count), map%tags(count))
    map%head = 0
  end subroutine

  function lookup(map, tag) result(row)

    type(tag_map), intent(in) :: map
    integer(kind=ikind), intent(in) :: tag
    integer(kind=ikind) :: row

    row = map%head(1 + modulo(tag, size(map%head,kind=ikind)))
    do while (row > 0)
      if (map%tags(row) == tag) return
      row = map%link(row)
    end do
  end function

  subroutine insert(map, tag, row)

    type(tag_map), intent(inout) :: map
    integer(kind=ikind), intent(in) :: tag, row
    integer(kind=ikind) :: bucket

    bucket = 1 + modulo(tag, size(map%head,kind=ikind))
    map%tags(row) = tag
    map%link(row) = map%head(bucket)
    map%head(bucket) = row
  end subroutine

  function field_count(line) result(n)

    integer(kind=ikind) :: n
    character(*), intent(in) :: line
    integer(kind=ikind) :: i
    logical :: in_field, previous

    previous = .false.
    n = 0
    do i = 1, len(line)
      in_field = index(spaces, line(i:i)) == 0
      if (in_field .and. .not. previous) n = n + 1
      previous = in_field
    end do
  end function

  ! Adapted from drutes-dev, src/tools/read_inputs.f90, read_2dmesh_gmsh.
  ! Unit is positioned immediately after $MeshFormat.

  subroutine read_gmsh_v2(unit, filename, mesh_nodes, cells, cell_count)

    integer(kind=stdikind), intent(in) :: unit
    character(*), intent(in) :: filename
    type(nodes_str), intent(out) :: mesh_nodes
    integer(kind=ikind), dimension(:,:), allocatable, intent(out) :: cells
    integer(kind=ikind), intent(out) :: cell_count
    type(tag_map) :: node_map, element_map
    character(:), allocatable :: line
    integer(kind=ikind) :: total, row, id, tag_count, physical
    integer(kind=ikind), dimension(4) :: vertices
    integer(kind=ikind), dimension(:), allocatable :: fields
    integer(kind=ikind) :: line_no, ios, binary, data_size, n, vertex_count, k
    real(kind=rkind) :: version
    real(kind=rkind), dimension(3) :: xyz

    line_no = 1
    call next_line()
    read(line,*,iostat=ios) version, binary, data_size
    if (ios /= 0 .or. field_count(line) /= 3 .or. verify(line,spaces//'0123456789.') /= 0) call fail('invalid format header')
    if (.not.(version >= 2 .and. version < 3)) call fail('expected Gmsh MSH version 2; export with -format msh2')
    if (binary /= 0) call fail('binary MSH is unsupported; export MSH2 in ASCII')
    if (data_size /= 8) call fail('expected MSH2 data size 8')
    call expect('$EndMeshFormat')
    call seek_section('$Nodes')
    call read_count(mesh_nodes%kolik)
    if (mesh_nodes%kolik < 3) call fail('mesh needs at least three nodes')
    allocate(mesh_nodes%data(mesh_nodes%kolik,2), mesh_nodes%altitude(mesh_nodes%kolik), mesh_nodes%edge(mesh_nodes%kolik))
    mesh_nodes%edge = 0
    call init_map(node_map, mesh_nodes%kolik)
    do row = 1, mesh_nodes%kolik
      call next_line()
      read(line,*,iostat=ios) id, xyz
      if (ios /= 0 .or. field_count(line) /= 4 .or. verify(line,spaces//'0123456789+-.eEdD') /= 0) call fail('invalid node')
      if (id <= 0 .or. lookup(node_map,id) /= 0) call fail('invalid or duplicate node ID')
      if (.not. all(ieee_is_finite(xyz))) call fail('nonfinite node coordinate')
      call insert(node_map, id, row)
      mesh_nodes%data(row,:) = xyz(:2)
      mesh_nodes%altitude(row) = xyz(3)
    end do
    call expect('$EndNodes')
    call seek_section('$Elements')
    call read_count(total)
    if (total < 1) call fail('mesh contains no elements')
    call init_map(element_map, total)
    allocate(cells(5,total), fields(8))
    cell_count = 0
    do row = 1, total
      call next_line()
      n = field_count(line)
      if (n < 3 .or. verify(line,spaces//'0123456789+-') /= 0) call fail('invalid element record')
      if (n > size(fields)) then
        deallocate(fields)
        allocate(fields(n))
      end if
      read(line,*,iostat=ios) fields(:n)
      if (ios /= 0) call fail('invalid element record')
      id = fields(1)
      if (id <= 0 .or. lookup(element_map,id) /= 0) call fail('invalid or duplicate element ID')
      call insert(element_map, id, row)
      select case (fields(2))
      case (15) ! Gmsh point
        vertex_count = 1
      case (1)  ! Two-node boundary line
        vertex_count = 2
      case (2)  ! Three-node triangle
        vertex_count = 3
      case (3)  ! Four-node quadrilateral
        vertex_count = 4
      case default
        call fail('unsupported element type; export first-order surface elements')
      end select
      tag_count = fields(3)
      if (tag_count /= n-3-vertex_count .or. tag_count < 0) call fail('wrong tag or vertex count')
      physical = 0
      if (tag_count > 0) physical = fields(4)
      if (physical < 0) call fail('negative physical tag')
      vertices = 0
      do k = 1, vertex_count
        vertices(k) = lookup(node_map, fields(n-vertex_count+k))
        if (vertices(k) == 0) call fail('element references an unknown node ID')
      end do
      select case (vertex_count)
      case (2)
        mesh_nodes%edge(vertices(1)) = physical
        mesh_nodes%edge(vertices(2)) = physical
      case (3,4)
        if (cell_count > 0) then
          if ((cells(4,1) == 0) .neqv. (vertex_count == 3)) call fail("unsupported element type mixture")
        end if
        cell_count = cell_count + 1
        cells(:,cell_count) = [vertices, physical]
      end select
    end do
    call expect('$EndElements')
    if (cell_count == 0) call fail('mesh contains no surface cells')
  contains

    subroutine fail(message)

      character(*), intent(in) :: message

      write(error_unit,'(A,A,I0,2A)') trim(filename), ':', line_no, ': ', message
      error stop 'Invalid Gmsh mesh'
    end subroutine

    subroutine next_line()

      character(256) :: chunk
      integer(kind=ikind) :: status, used

      line_no = line_no + 1
      line = ''
      do
        read(unit,'(A)',advance='no',size=used,iostat=status) chunk
        if (status /= 0 .and. status /= iostat_eor) call fail('unexpected end of mesh or read error')
        line = line // chunk(:used)
        if (status == iostat_eor) exit
      end do
      line = trim(adjustl(line))
    end subroutine

    subroutine expect(marker)

      character(*), intent(in) :: marker

      call next_line()
      if (line /= marker) call fail('expected '//marker)
    end subroutine

    subroutine seek_section(marker)

      character(*), intent(in) :: marker
      character(:), allocatable :: closing

      do
        call next_line()
        if (line == marker) return
        if (line == '') cycle
        if (index(line,'$') /= 1 .or. index(line,'$End') == 1) call fail('expected '//marker)
        if (line == '$Nodes' .or. line == '$Elements') call fail('expected '//marker)
        closing = '$End'//line(2:)
        do while (line /= closing)
          call next_line()
        end do
      end do
    end subroutine

    subroutine read_count(count)

      integer(kind=ikind), intent(out) :: count

      call next_line()
      read(line,*,iostat=ios) count
      if (ios /= 0 .or. field_count(line) /= 1 .or. verify(line,spaces//'0123456789') /= 0) call fail('invalid record count')
    end subroutine
  end subroutine
end module
