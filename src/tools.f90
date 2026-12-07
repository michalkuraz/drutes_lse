module tools
  use typy
  use globals
  implicit none
contains


  ! -----------------------------------------------------
  ! Find neighbours: elements that share an edge
  ! -----------------------------------------------------

  subroutine find_neighbours(elems, nodes_loc)

    type(elements_str), intent(inout) :: elems
    type(nodes_str), intent(in) :: nodes_loc

    integer(kind=ikind) :: el, side, edge, candidate, first, last, other, other_side
    integer(kind=ikind), dimension(:), allocatable :: head, next_edge, end_node

    ! Index an undirected edge by its smaller node ID, then match its other end.
    ! Each mesh side has at most one neighbour.
    allocate(head(nodes_loc%kolik), next_edge(elems%sides*elems%kolik), end_node(elems%sides*elems%kolik))
    head = 0
    elems%neighbours = 0
    do el = 1, elems%kolik
      do side = 1, elems%sides
        first = elems%data(el,side)
        last = elems%data(el,mod(side,elems%sides)+1)
        edge = elems%sides*(el-1) + side
        end_node(edge) = max(first,last)
        first = min(first,last)
        candidate = head(first)
        do while (candidate > 0)
          if (end_node(candidate) == end_node(edge)) exit
          candidate = next_edge(candidate)
        end do
        if (candidate == 0) then
          next_edge(edge) = head(first)
          head(first) = edge
        else
          other = (candidate-1)/elems%sides + 1
          other_side = mod(candidate-1,elems%sides) + 1
          if (elems%neighbours(other,other_side) /= 0) error stop 'Nonmanifold mesh edge'
          if (count(elems%neighbours(el,:) == other) /= 0) error stop 'Duplicate mesh triangle'
          elems%neighbours(el,side) = other
          elems%neighbours(other,other_side) = el
        end if
      end do
    end do
  end subroutine find_neighbours


  function avg(r) result(avgval)

    real(kind=rkind), dimension(:), intent(in) :: r
    real(kind=rkind) :: avgval
    integer(kind=ikind) :: i

   avgval = 0.0_rkind
    do i = 1, size(r)
     avgval = avgval + r(i)
    end do
    avgval = avgval / real(size(r), kind=rkind)
  end function avg


  !==============================================================
  !   COMPUTE ELEMENT AREAS
  !==============================================================

  subroutine compute_areas()

    integer(kind=ikind) :: i
    integer(kind=ikind) :: n1, n2, n3
    real(kind=rkind), dimension(2) :: a, b, c
    real(kind=rkind) :: total_area, turn, previous_turn
    integer(kind=ikind) :: side, next_side, last_side

    total_area = 0.0_rkind

    do i = 1_ikind, elements%kolik
      n1 = elements%data(i,1)
      n2 = elements%data(i,2)
      n3 = elements%data(i,3)
      a  = nodes%data(n1,:)
      b  = nodes%data(n2,:)
      c  = nodes%data(n3,:)
      elements%area(i) = area_triangle(a,b,c)
      if (elements%sides == 4) then
        ! Require cyclic vertex order and a strictly convex quadrilateral.
        previous_turn = 0.0_rkind
        do side = 1, 4
          next_side = mod(side,4_ikind) + 1
          last_side = mod(next_side,4_ikind) + 1
          a = nodes%data(elements%data(i,side),:)
          b = nodes%data(elements%data(i,next_side),:)
          c = nodes%data(elements%data(i,last_side),:)
          turn = (b(1)-a(1))*(c(2)-b(2)) - (b(2)-a(2))*(c(1)-b(1))
          if (turn == 0 .or. turn*previous_turn < 0) error stop 'Invalid quadrilateral vertex order or geometry'
          previous_turn = turn
        end do
        elements%area(i) = elements%area(i) + area_triangle(nodes%data(n1,:),nodes%data(n3,:), &
          nodes%data(elements%data(i,4),:))
      end if
      if (elements%area(i) <= 0.0_rkind) error stop 'Degenerate mesh triangle'
      total_area       = total_area + elements%area(i)
    end do

    print *, " Total mesh area = ", total_area
  end subroutine compute_areas


  pure function area_triangle(a,b,c) result(area)

    real(kind=rkind), dimension(2), intent(in) :: a, b, c
    real(kind=rkind) :: area

    area = 0.5_rkind * abs((b(1)-a(1))*(c(2)-a(2)) - (b(2)-a(2))*(c(1)-a(1)))
  end function area_triangle


  !==============================================================
  !   COMPUTE average altitude per element
  !==============================================================

  subroutine compute_avgalt()

    integer(kind=ikind) :: i, n1, n2, n3
    real(kind=rkind) :: z1, z2, z3

    do i = 1_ikind, elements%kolik
      n1 = elements%data(i,1)
      n2 = elements%data(i,2)
      n3 = elements%data(i,3)

      if (allocated(nodes%altitude)) then
        z1 = nodes%altitude(n1)
        z2 = nodes%altitude(n2)
        z3 = nodes%altitude(n3)
      else
        z1 = nodes%data(n1,2)
        z2 = nodes%data(n2,2)
        z3 = nodes%data(n3,2)
      end if

      elements%avgalt(i) = (z1 + z2 + z3) / 3.0_rkind
      if (elements%sides == 4) elements%avgalt(i) = sum(nodes%altitude(elements%data(i,:))) / 4.0_rkind
    end do
  end subroutine compute_avgalt


  function setlines(el, nd) result(pts)

    integer(kind=ikind), intent(in) :: el, nd
    integer(kind=ikind), dimension(2) :: pts
    integer(kind=ikind), dimension(elements%sides) :: neighnds, elnds
    integer(kind=ikind) :: pos, i, j

    elnds    = elements%data(el,:elements%sides)
    neighnds = elements%data(nd,:elements%sides)

    pts = 0_ikind
    pos = 0

    do i = 1, elements%sides
      do j = 1, elements%sides
        if (neighnds(i) == elnds(j)) then
          pos = pos + 1
          if (pos <= 2) then
            pts(pos) = neighnds(i)
          else
            print *, "Error in setlines: two elements share all three nodes."
            error stop
          end if
        end if
      end do
    end do
  end function setlines


  function matchlines(l1, l2) result(true)

    integer(kind=ikind), dimension(2), intent(in) :: l1, l2
    logical :: true

    true = .false.
    if (l1(1) == l2(1) .and. l1(2) == l2(2)) then
      true = .true.
      return
    end if

    if (l1(1) == l2(2) .and. l1(2) == l2(1)) then
      true = .true.
      return
    end if
  end function matchlines


  function getcenter(el) result(xy)

    integer(kind=ikind), intent(in) :: el
    real(kind=rkind), dimension(2) :: xy

    xy(1) = avg(nodes%data(elements%data(el,:elements%sides),1))
    xy(2) = avg(nodes%data(elements%data(el,:elements%sides),2))
  end function getcenter


  function dist(A,B) result(l)

    real(kind=rkind), dimension(:), intent(in) :: A, B
    real(kind=rkind) :: l

    l = sqrt((A(1)-B(1))*(A(1)-B(1)) + (A(2)-B(2))*(A(2)-B(2)))
  end function dist

    !==============================================================
  !   COMPUTE local element slope from triangle plane
  !   slope = sqrt( (dz/dx)^2 + (dz/dy)^2 )   [m/m]
  !==============================================================

  subroutine compute_element_slopes()

    integer(kind=ikind) :: i, n1, n2, n3
    real(kind=rkind) :: x1, y1, z1
    real(kind=rkind) :: x2, y2, z2
    real(kind=rkind) :: x3, y3, z3
    real(kind=rkind) :: ux, uy, uz1
    real(kind=rkind) :: vx, vy, vz1
    real(kind=rkind) :: nx, ny, nz
    real(kind=rkind) :: dzdx, dzdy

    do i = 1_ikind, elements%kolik
      n1 = elements%data(i,1)
      n2 = elements%data(i,2)
      n3 = elements%data(i,3)

      x1 = nodes%data(n1,1); y1 = nodes%data(n1,2); z1 = nodes%altitude(n1)
      x2 = nodes%data(n2,1); y2 = nodes%data(n2,2); z2 = nodes%altitude(n2)
      x3 = nodes%data(n3,1); y3 = nodes%data(n3,2); z3 = nodes%altitude(n3)

      ux  = x2 - x1
      uy  = y2 - y1
      uz1 = z2 - z1

      vx  = x3 - x1
      vy  = y3 - y1
      vz1 = z3 - z1

      if (elements%sides == 4) then
        ! Use both diagonals to estimate the cell-centre gradient.
        n2 = elements%data(i,4)
        ux = x3 - x1
        uy = y3 - y1
        uz1 = z3 - z1
        vx = nodes%data(n2,1) - x2
        vy = nodes%data(n2,2) - y2
        vz1 = nodes%altitude(n2) - z2
      end if

      nx = uy  * vz1 - uz1 * vy
      ny = uz1 * vx  - ux  * vz1
      nz = ux  * vy  - uy  * vx

      dzdx = -nx / nz
      dzdy = -ny / nz
      elements%slope(i) = sqrt(dzdx*dzdx + dzdy*dzdy)
    end do
  end subroutine compute_element_slopes


end module tools
