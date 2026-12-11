program test_reorder_padding
  !! Checks that reorder, sum_yintox and sum_zintox write zero to the x/y
  !! padding of their output (#519). The input blocks are filled with 1
  !! everywhere, padding included, and the output blocks start out holding
  !! a stale value. Afterwards every output entry must be 0 or the expected
  !! value, and the expected value must appear exactly once per point of the
  !! unpadded grid. That count does not depend on how a backend lays out
  !! each direction in memory.

  use m_common, only: dp, DIR_X, DIR_Y, DIR_Z, DIR_C, VERT, &
                      get_rdr_from_dirs

  use m_allocator
  use m_base_backend
  use m_backend_runtime, only: backend_runtime_t
  use m_test_utils, only: initialise_mpi, finalise_test, global_all

  implicit none

  ! nx and ny are not multiples of any SZ, so both are padded, and they
  ! span several SZ blocks, so both the interior blocks and the partly
  ! padded last block of each direction are exercised
  integer, parameter :: nx = 81, ny = 70
  real(dp), parameter :: stale = 7._dp

  type(backend_runtime_t), target :: runtime
  class(base_backend_t), pointer :: backend

  type(mesh_t), target :: mesh

  character(len=20) :: BC_x(2), BC_y(2), BC_z(2)
  integer, parameter :: dirs(4) = [DIR_X, DIR_Y, DIR_Z, DIR_C]
  character(len=1), parameter :: names(4) = ['X', 'Y', 'Z', 'C']
  integer :: nrank, nproc, n_real, i_from, i_to
  integer :: dims(3)

  logical :: test_pass = .true.

  call initialise_mpi(nrank, nproc)

  BC_x = ['periodic', 'periodic']
  BC_y = ['periodic', 'periodic']
  BC_z = ['periodic', 'periodic']

  mesh = mesh_t([nx, ny, 4*nproc], [1, 1, nproc], [1._dp, 1._dp, 1._dp], &
                BC_x, BC_y, BC_z)

  call runtime%init(mesh)
  backend => runtime%backend

  dims = mesh%get_dims(VERT)
  n_real = product(dims)

  do i_from = 1, 4
    do i_to = 1, 4
      if (i_from == i_to) cycle
      call check_reorder(dirs(i_from), dirs(i_to), &
                         'reorder '//names(i_from)//'2'//names(i_to))
    end do
  end do

  call check_sum_intox(DIR_Y, 'sum_yintox')
  call check_sum_intox(DIR_Z, 'sum_zintox')

  call finalise_test(test_pass, nrank)

contains

  subroutine fill_raw(f, val)
    !! Sets every entry of f, padding included, to val
    class(field_t), intent(inout) :: f
    real(dp), intent(in) :: val

    real(dp), allocatable :: data(:, :, :)
    integer :: d(3)

    d = backend%allocator%get_padded_dims(f%dir)
    allocate (data(d(1), d(2), d(3)))
    data = val
    call backend%set_field_data(f, data, f%dir)

  end subroutine fill_raw

  subroutine check_raw(f, expect, label)
    !! Every entry of f is 0 or expect, expect appears n_real times, and
    !! every point of the unpadded grid holds expect. Together these say
    !! that the grid points hold expect and the padding holds 0.
    class(field_t), intent(in) :: f
    real(dp), intent(in) :: expect
    character(len=*), intent(in) :: label

    real(dp), allocatable :: data(:, :, :), cart(:, :, :)
    integer :: d(3)
    logical :: check_pass

    d = backend%allocator%get_padded_dims(DIR_C)
    allocate (cart(d(1), d(2), d(3)))
    call backend%get_field_data(cart, f) ! in Cartesian order

    d = backend%allocator%get_padded_dims(f%dir)
    allocate (data(d(1), d(2), d(3)))
    call backend%get_field_data(data, f, f%dir)

    check_pass = all(data == 0._dp .or. data == expect) &
                 .and. count(data == expect) == n_real &
                 .and. all(cart(1:dims(1), 1:dims(2), 1:dims(3)) == expect)
    call global_all(check_pass)
    test_pass = test_pass .and. check_pass

    if (nrank == 0) then
      if (check_pass) then
        print *, label, ' - PASS'
      else
        print *, label, ' - FAIL'
      end if
    end if

  end subroutine check_raw

  subroutine check_reorder(dir_from, dir_to, label)
    integer, intent(in) :: dir_from, dir_to
    character(len=*), intent(in) :: label

    class(field_t), pointer :: u_in, u_out

    u_in => backend%allocator%get_block(dir_from)
    u_out => backend%allocator%get_block(dir_to)

    call fill_raw(u_in, 1._dp)
    call fill_raw(u_out, stale)

    call backend%reorder(u_out, u_in, get_rdr_from_dirs(dir_from, dir_to))
    call check_raw(u_out, 1._dp, label)

    call backend%allocator%release_block(u_in)
    call backend%allocator%release_block(u_out)

  end subroutine check_reorder

  subroutine check_sum_intox(dir_from, label)
    integer, intent(in) :: dir_from
    character(len=*), intent(in) :: label

    class(field_t), pointer :: u_x, u_d

    u_x => backend%allocator%get_block(DIR_X)
    u_d => backend%allocator%get_block(dir_from)

    call fill_raw(u_x, 1._dp)
    call fill_raw(u_d, 1._dp)

    if (dir_from == DIR_Y) then
      call backend%sum_yintox(u_x, u_d)
    else
      call backend%sum_zintox(u_x, u_d)
    end if
    call check_raw(u_x, 2._dp, label)

    call backend%allocator%release_block(u_x)
    call backend%allocator%release_block(u_d)

  end subroutine check_sum_intox

end program test_reorder_padding
