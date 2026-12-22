module m_mesh
  use m_mpi, only: MPI_COMM_WORLD, MPI_Comm_rank, MPI_Comm_size
  use m_common, only: dp, DIR_X, DIR_Y, DIR_Z, DIR_C, &
                      CELL, VERT, X_FACE, Y_FACE, Z_FACE, &
                      X_EDGE, Y_EDGE, Z_EDGE, &
                      BC_PERIODIC, BC_NEUMANN, BC_DIRICHLET, BC_HALO
  use m_field, only: field_t
  use m_logger, only: log_info, abort_run, check_mpi
  use m_mesh_content

  implicit none

  ! Class of the Poisson FFT boundary conditions, one code per periodicity
  ! pattern (0 = periodic, 1 = not, in the order x, y, z, as Incompact3d's
  ! poisson_xyz) of the supported cases.
  integer, parameter :: FFT_BC_000 = 0
  integer, parameter :: FFT_BC_010 = 10
  integer, parameter :: FFT_BC_100 = 100
  integer, parameter :: FFT_BC_110 = 110
  integer, parameter :: FFT_BC_111 = 111
  integer, parameter :: FFT_BC_UNSUPPORTED = -1

  ! The mesh class stores all the information about the global and local (due to domain decomposition) mesh
  ! It also includes getter functions to access some of its parameters
  type :: mesh_t
    type(geo_t), allocatable :: geo ! object containing geometry information
    class(grid_t), allocatable :: grid ! object containing grid information
    class(par_t), allocatable :: par ! object containing parallel domain decomposition information
  contains
    procedure :: get_dims
    procedure :: get_global_dims

    procedure :: get_n_dir
    procedure :: get_n_phi
    generic :: get_n => get_n_dir, get_n_phi

    procedure :: get_coordinates
    procedure :: y_stretched_weights
  end type mesh_t

  interface mesh_t
    module procedure mesh_init
  end interface mesh_t

contains

  function mesh_init(dims_global, nproc_dir, L_global, BC_x, BC_y, BC_z, &
                     stretching, beta, use_2decomp) result(mesh)
    use m_decomp, only: is_avail_2decomp, decomposition_2decomp
    !! Completely initialise the mesh object.
    !! Upon initialisation the mesh object can be read-only and shouldn't be edited
    !! Takes as argument global information about the mesh like its length, number of cells and decomposition in each direction
    integer, dimension(3), intent(in) :: dims_global
    integer, dimension(3), intent(in) :: nproc_dir ! Number of proc in each direction
    real(dp), dimension(3), intent(in) :: L_global
    character(len=*), dimension(2), intent(in) :: BC_x, BC_y, BC_z
    character(len=*), dimension(3), optional, intent(in) :: stretching
    real(dp), dimension(3), optional, intent(in) :: beta
    logical, optional, intent(in) :: use_2decomp
    class(mesh_t), allocatable :: mesh

    logical :: is_first_domain, is_last_domain
    integer :: dir
    integer :: ierr
    character(len=128) :: msg

    allocate (mesh)
    allocate (mesh%geo)
    allocate (mesh%grid)
    allocate (mesh%par)

    call classify_boundaries(BC_x, BC_y, BC_z, mesh%grid%periodic_BC, &
                             mesh%grid%bc_code, mesh%grid%BCs_global)

    ! Set global vertex dims
    mesh%grid%global_vert_dims(:) = dims_global

    ! Set global cell dims
    mesh%grid%global_cell_dims = global_cell_dims(dims_global, &
                                                  mesh%grid%periodic_BC)

    ! Parallel domain decomposition
    mesh%par%nproc_dir(:) = nproc_dir
    call MPI_Comm_rank(MPI_COMM_WORLD, mesh%par%nrank, ierr)
    call check_mpi(ierr, 'MPI_Comm_rank in mesh_init')
    call MPI_Comm_size(MPI_COMM_WORLD, mesh%par%nproc, ierr)
    call check_mpi(ierr, 'MPI_Comm_size in mesh_init')
    if (product(nproc_dir(:)) /= mesh%par%nproc) then
      write (msg, '(a,3(i0,1x),a,i0,a)') 'nproc_dir = ', nproc_dir, &
        'does not match the communicator size ', mesh%par%nproc, '.'
      call abort_run(trim(msg), collective=.true.)
    end if

    ! Either use 2decomp or the generic decomposition
    if (present(use_2decomp)) then
      if (is_avail_2decomp() .and. use_2decomp) then
        call decomposition_2decomp(mesh%grid, mesh%par)
      else
        call decomposition_generic(mesh%grid, mesh%par)
      end if
    else
      call decomposition_generic(mesh%grid, mesh%par)
    end if

    ! Set subdomain BCs
    do dir = 1, 3
      is_first_domain = mesh%par%nrank_dir(dir) == 0
      is_last_domain = mesh%par%nrank_dir(dir) + 1 == mesh%par%nproc_dir(dir)
      ! subdomain-subdomain boundaries are identical to periodic BCs
      if (is_first_domain .and. is_last_domain) then
        mesh%grid%BCs(dir, 1) = mesh%grid%BCs_global(dir, 1)
        mesh%grid%BCs(dir, 2) = mesh%grid%BCs_global(dir, 2)
      else if (is_first_domain) then
        mesh%grid%BCs(dir, 1) = mesh%grid%BCs_global(dir, 1)
        mesh%grid%BCs(dir, 2) = BC_HALO
      else if (is_last_domain) then
        mesh%grid%BCs(dir, 1) = BC_HALO
        mesh%grid%BCs(dir, 2) = mesh%grid%BCs_global(dir, 2)
      else
        mesh%grid%BCs(dir, :) = BC_HALO
      end if
    end do

    ! Geometry
    mesh%geo%L = L_global
    mesh%geo%d = mesh%geo%L/mesh%grid%global_cell_dims

    if (present(stretching)) then
      mesh%geo%stretching = stretching
    else
      mesh%geo%stretching(:) = 'uniform'
    end if

    if (present(beta)) then
      mesh%geo%beta = beta
    else
      mesh%geo%beta(:) = 1
    end if

    call mesh%geo%obtain_coordinates( &
      mesh%grid%vert_dims, mesh%grid%cell_dims, mesh%par%n_offset &
      )

  end function mesh_init

  subroutine decomposition_generic(grid, par)
    ! Generic decomposition used when 2decomp isn't used

    use m_mesh_content, only: par_t, grid_t

    class(grid_t), intent(inout) :: grid
    class(par_t), intent(inout) :: par
    integer, allocatable, dimension(:, :, :) :: global_ranks
    integer :: i, nproc_x, nproc_y, nproc_z

    call log_info("Domain decomposition by x3d2 (generic)")

    ! Number of processes on a direction basis
    nproc_x = par%nproc_dir(1)
    nproc_y = par%nproc_dir(2)
    nproc_z = par%nproc_dir(3)

    ! A 3D array corresponding to each region in the global domain
    allocate (global_ranks(nproc_x, nproc_y, nproc_z))

    ! set the corresponding global rank for each sub-domain
    global_ranks = reshape([(i, i=0, par%nproc - 1)], &
                           shape=[nproc_x, nproc_y, nproc_z])

    call par%compute_rank_pos_from_global(global_ranks)

    ! Split each direction as 2decomp does, so that both decompositions
    ! hand a rank the same range
    do i = 1, 3
      call split_points(grid%global_vert_dims(i), par%nproc_dir(i), &
                        par%nrank_dir(i), grid%periodic_BC(i), &
                        grid%vert_dims(i), par%n_offset(i))
    end do
    call grid%copy_vert2cell_dims(par)

  end subroutine

  pure subroutine split_points(n_vert, nproc, nrank, periodic, n_loc, offset)
    !! The vertices of rank nrank (0-based) when n_vert vertices are split
    !! over nproc ranks, and their offset, as 2decomp splits them. The cells
    !! are split as evenly as possible, the last mod(n_cell, nproc) ranks
    !! taking one more, and a non-periodic direction (one cell fewer than
    !! vertices) puts its extra vertex on the last rank. A non-periodic
    !! direction of P*m cells therefore gives every rank m cells.
    implicit none

    integer, intent(in) :: n_vert, nproc, nrank
    logical, intent(in) :: periodic
    integer, intent(out) :: n_loc, offset

    integer :: n_cell, n_base, n_short

    n_cell = n_vert
    if (.not. periodic) n_cell = n_vert - 1

    n_base = n_cell/nproc
    n_short = nproc - mod(n_cell, nproc) ! ranks with n_base cells
    if (nrank < n_short) then
      n_loc = n_base
      offset = nrank*n_base
    else
      n_loc = n_base + 1
      offset = n_short*n_base + (nrank - n_short)*(n_base + 1)
    end if
    if (.not. periodic .and. nrank == nproc - 1) n_loc = n_loc + 1

  end subroutine split_points

  pure function get_dims(self, data_loc) result(dims)
  !! Getter for local domain dimensions
    class(mesh_t), intent(in) :: self
    integer, intent(in) :: data_loc
    integer, dimension(3) :: dims

    dims = get_dims_dataloc(data_loc, self%grid%vert_dims, self%grid%cell_dims)
  end function

  pure function get_global_dims(self, data_loc) result(dims)
  !! Getter for local domain dimensions
    class(mesh_t), intent(in) :: self
    integer, intent(in) :: data_loc
    integer, dimension(3) :: dims

    dims = get_dims_dataloc(data_loc, self%grid%global_vert_dims, &
                            self%grid%global_cell_dims)
  end function

  pure function get_dims_dataloc(data_loc, vert_dims, cell_dims) result(dims)
  !! Getter for domain dimensions
    integer, intent(in) :: data_loc
    integer, dimension(3), intent(in) :: vert_dims, cell_dims
    integer, dimension(3) :: dims

    select case (data_loc)
    case (VERT)
      dims = vert_dims
    case (CELL)
      dims = cell_dims
    case (X_FACE)
      dims(1) = vert_dims(1)
      dims(2:3) = cell_dims(2:3)
    case (Y_FACE)
      dims(1) = cell_dims(1)
      dims(2) = vert_dims(2)
      dims(3) = cell_dims(3)
    case (Z_FACE)
      dims(1:2) = cell_dims(1:2)
      dims(3) = vert_dims(3)
    case (X_EDGE)
      dims(1) = cell_dims(1)
      dims(2:3) = vert_dims(2:3)
    case (Y_EDGE)
      dims(1) = vert_dims(1)
      dims(2) = cell_dims(2)
      dims(3) = vert_dims(3)
    case (Z_EDGE)
      dims(1:2) = vert_dims(1:2)
      dims(3) = cell_dims(3)
    case default
      error stop "Unknown location in get_dims_dataloc" ! logger-exempt: pure
    end select
  end function get_dims_dataloc

  pure function get_n_phi(self, phi) result(n)
  !! Getter for the main dimension of field phi
    class(mesh_t), intent(in) :: self
    class(field_t), intent(in) :: phi
    integer :: n

    n = self%get_n(phi%dir, phi%data_loc)

  end function

  pure function get_n_dir(self, dir, data_loc) result(n)
  !! Getter for the main dimension a field oriented along `dir` with data on `data_loc`
    class(mesh_t), intent(in) :: self
    integer, intent(in) :: dir
    integer, intent(in) :: data_loc
    integer :: n, n_cell, n_vert

    n_cell = self%grid%cell_dims(dir)
    n_vert = self%grid%vert_dims(dir)

    ! default to n_vert
    n = n_vert

    select case (data_loc)
    case (CELL)
      n = n_cell
    case (VERT)
      n = n_vert
    case (X_FACE)
      if (dir /= DIR_X) then
        n = n_cell
      end if
    case (Y_FACE)
      if (dir /= DIR_Y) then
        n = n_cell
      end if
    case (Z_FACE)
      if (dir /= DIR_Z) then
        n = n_cell
      end if
    case (X_EDGE)
      if (dir == DIR_X) then
        n = n_cell
      end if
    case (Y_EDGE)
      if (dir == DIR_Y) then
        n = n_cell
      end if
    case (Z_EDGE)
      if (dir == DIR_Z) then
        n = n_cell
      end if
    case default
      error stop "Unknown direction in get_n_dir" ! logger-exempt: pure
    end select
  end function get_n_dir

  pure function get_coordinates(self, i, j, k, data_loc_op) result(coords)
    !! Get the coordinates of a vertex with i, j, k local cartesian indices
    !! Avoid calling this in hot loops
    class(mesh_t), intent(in) :: self
    integer, intent(in) :: i, j, k
    integer, optional, intent(in) :: data_loc_op
    integer :: data_loc
    real(dp), dimension(3) :: coords

    if (present(data_loc_op)) then
      data_loc = data_loc_op
    else
      data_loc = VERT
    end if

    select case (data_loc)
    case (VERT)
      coords(1) = self%geo%vert_coords(i, 1)
      coords(2) = self%geo%vert_coords(j, 2)
      coords(3) = self%geo%vert_coords(k, 3)
    case (CELL)
      coords(1) = self%geo%midp_coords(i, 1)
      coords(2) = self%geo%midp_coords(j, 2)
      coords(3) = self%geo%midp_coords(k, 3)
    case (X_FACE)
      coords(1) = self%geo%vert_coords(i, 1)
      coords(2) = self%geo%midp_coords(j, 2)
      coords(3) = self%geo%midp_coords(k, 3)
    case (Y_FACE)
      coords(1) = self%geo%midp_coords(i, 1)
      coords(2) = self%geo%vert_coords(j, 2)
      coords(3) = self%geo%midp_coords(k, 3)
    case (Z_FACE)
      coords(1) = self%geo%midp_coords(i, 1)
      coords(2) = self%geo%midp_coords(j, 2)
      coords(3) = self%geo%vert_coords(k, 3)
    case (X_EDGE)
      coords(1) = self%geo%midp_coords(i, 1)
      coords(2) = self%geo%vert_coords(j, 2)
      coords(3) = self%geo%vert_coords(k, 3)
    case (Y_EDGE)
      coords(1) = self%geo%vert_coords(i, 1)
      coords(2) = self%geo%midp_coords(j, 2)
      coords(3) = self%geo%vert_coords(k, 3)
    case (Z_EDGE)
      coords(1) = self%geo%vert_coords(i, 1)
      coords(2) = self%geo%vert_coords(j, 2)
      coords(3) = self%geo%midp_coords(k, 3)
    case default
      error stop "Unknown data_loc in get_coordinates" ! logger-exempt: pure
    end select
  end function

  function y_stretched_weights(self) result(weights)
    !! Weights of this rank's local vertex y planes for a volume mean on a
    !! mesh with y stretching: plane j has the weight dy/(ppy*L(2)), with
    !! dy = d(2) and ppy = vert_ds the analytic derivative of the y
    !! stretching function, as in Incompact3d. The weight is not a cell
    !! width. With walls in y, the two wall planes have half the weight,
    !! the trapezoid rule, so the weights sum to 1 over the global y extent
    !! and they can be passed to
    !! [[m_base_backend(module):y_weighted_mean(function)]]. Without the
    !! halving they would sum to about 1 + (dy_1 + dy_ny)/(2*L(2)).
    !! Incompact3d's channel_cfr does not halve them, but the no-slip walls
    !! have u = 0, so its bulk velocity is the same.
    class(mesh_t), intent(in) :: self
    real(dp), allocatable :: weights(:)

    integer :: dims(3), global_dims(3), j_first, j_last

    if (.not. self%geo%stretched(2)) &
      call abort_run('y_stretched_weights needs a mesh with y stretching.')

    dims = self%get_dims(VERT)
    weights = self%geo%d(2)/(self%geo%L(2)*self%geo%vert_ds(1:dims(2), 2))

    if (.not. self%grid%periodic_BC(2)) then
      ! The local planes that are the global first and last vertex planes
      global_dims = self%get_global_dims(VERT)
      j_first = 1 - self%par%n_offset(2)
      j_last = global_dims(2) - self%par%n_offset(2)
      if (j_first >= 1 .and. j_first <= dims(2)) &
        weights(j_first) = 0.5_dp*weights(j_first)
      if (j_last >= 1 .and. j_last <= dims(2)) &
        weights(j_last) = 0.5_dp*weights(j_last)
    end if

  end function y_stretched_weights

  pure function global_cell_dims(vert_dims, periodic) result(cell_dims)
    !! Global number of cells per direction: a periodic direction has as many
    !! cells as vertices, any other has one less. Shared by mesh_init and
    !! callers with only the global vertex dims (no mesh_t).
    integer, intent(in) :: vert_dims(3)
    logical, intent(in) :: periodic(3)
    integer :: cell_dims(3)

    integer :: dir

    do dir = 1, 3
      if (periodic(dir)) then
        cell_dims(dir) = vert_dims(dir)
      else
        cell_dims(dir) = vert_dims(dir) - 1
      end if
    end do
  end function global_cell_dims

  subroutine classify_boundaries(bc_x, bc_y, bc_z, periodic, bc_code, &
                                 bcs_global)
    !! Parse the BC strings of the three directions. A direction is periodic
    !! only if both ends are 'periodic'. bc_code is the FFT_BC_* class of the
    !! resulting periodicity, or FFT_BC_UNSUPPORTED. Shared by mesh_init and
    !! callers with only BC strings (no mesh_t, e.g. static memory estimation).
    character(len=*), intent(in) :: bc_x(2), bc_y(2), bc_z(2)
    logical, intent(out) :: periodic(3)
    integer, intent(out) :: bc_code
    integer, optional, intent(out) :: bcs_global(3, 2)

    character(len=20) :: BC_all(3, 2)
    integer :: codes(3, 2)
    integer :: dir, j

    ! abort_run does not end the run as far as the compiler can tell.
    codes = BC_PERIODIC
    BC_all(1, 1) = BC_x(1); BC_all(1, 2) = BC_x(2)
    BC_all(2, 1) = BC_y(1); BC_all(2, 2) = BC_y(2)
    BC_all(3, 1) = BC_z(1); BC_all(3, 2) = BC_z(2)
    do dir = 1, 3
      do j = 1, 2
        select case (trim(BC_all(dir, j)))
        case ('periodic')
          codes(dir, j) = BC_PERIODIC
        case ('neumann')
          codes(dir, j) = BC_NEUMANN
        case ('dirichlet')
          codes(dir, j) = BC_DIRICHLET
        case default
          call abort_run('Unknown BC: '//trim(BC_all(dir, j)), &
                         collective=.true.)
        end select
      end do
    end do

    do dir = 1, 3
      if (any(codes(dir, :) == BC_PERIODIC) .and. &
          (.not. all(codes(dir, :) == BC_PERIODIC))) then
        call abort_run('BCs are incompatible: in a direction make sure to &
                       &have either both sides periodic or none.', &
                       collective=.true.)
      end if
      periodic(dir) = all(codes(dir, :) == BC_PERIODIC)
    end do

    if (present(bcs_global)) bcs_global = codes

    ! The classes the Poisson FFT solver supports: the four periodic in z,
    ! and 111, non-periodic everywhere.
    bc_code = FFT_BC_UNSUPPORTED
    if (periodic(3)) then
      if (periodic(1) .and. periodic(2)) bc_code = FFT_BC_000
      if (periodic(1) .and. (.not. periodic(2))) bc_code = FFT_BC_010
      if ((.not. periodic(1)) .and. periodic(2)) bc_code = FFT_BC_100
      if ((.not. periodic(1)) .and. (.not. periodic(2))) bc_code = FFT_BC_110
    else if (.not. any(periodic)) then
      bc_code = FFT_BC_111
    end if
  end subroutine classify_boundaries

  pure logical function fft_bc_is_11x(bc_code)
    !! Whether the FFT_BC_* class bc_code runs the 11x Poisson solver: 110
    !! and 111 share its spectral layout, plans and buffers, as in
    !! Incompact3d's poisson_11x.
    implicit none

    integer, intent(in) :: bc_code

    fft_bc_is_11x = bc_code == FFT_BC_110 .or. bc_code == FFT_BC_111
  end function fft_bc_is_11x

end module m_mesh
