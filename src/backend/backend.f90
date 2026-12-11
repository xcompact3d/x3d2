module m_base_backend
  use iso_c_binding, only: c_ptr

  use m_allocator, only: allocator_t
  use m_common, only: dp, DIR_C, DIR_X, VERT, NULL_LOC, X_FACE, MPI_X3D2_DP, &
                      BC_DIRICHLET, get_rdr_from_dirs
  use m_field, only: field_t
  use m_logger, only: abort_run
  use m_mesh, only: mesh_t
  use m_mpi, only: MPI_COMM_WORLD, MPI_STATUSES_IGNORE, MPI_Irecv, &
                   MPI_Isend, MPI_Waitall, MPI_IN_PLACE, MPI_SUM, &
                   MPI_Allreduce
  use m_poisson_fft, only: poisson_fft_t
  use m_tdsops, only: tdsops_t, dirps_t

  implicit none

  type, abstract :: base_backend_t
      !! base_backend class defines all the operations that the solver
      !! class requires.
      !!
      !! For example, transport equation in solver class evaluates the
      !! derivatives in x, y, and z directions, and reorders the input
      !! fields as required. Then finally, combines all the directional
      !! derivatives to obtain the divergence of U*.
      !!
      !! All these high level operations solver class executes are
      !! defined here. Every backend implementation extends the present
      !! backend class to define the specifics of these operations based
      !! on the target architecture.
      !!
      !! None of the operations is deferred: each one defaults to
      !! `not_implemented`, which stops the run naming the operation. A
      !! backend therefore overrides only what it actually implements, and
      !! an operation added for one backend does not force a stub into
      !! every other backend. A backend reaching an operation it does not
      !! override fails loudly at the call site instead of silently doing
      !! nothing.
      !!
      !! `supports_device_field_export` has a genuinely correct answer for
      !! a backend that does not override it (`.false.`), so it defaults to
      !! that rather than to an error.

    !> DistD2 implementation is hardcoded for 4 halo layers for all backends
    integer :: n_halo = 4
    type(mesh_t), pointer :: mesh
    class(allocator_t), pointer :: allocator
    class(poisson_fft_t), pointer :: poisson_fft
  contains
    procedure :: transeq_x => transeq_x_base
    procedure :: transeq_y => transeq_y_base
    procedure :: transeq_z => transeq_z_base
    procedure :: transeq_species => transeq_species_base
    procedure :: tds_solve => tds_solve_base
    procedure :: tds_solve_der2nd
    procedure :: stretch_correct_add => stretch_correct_add_base
    procedure :: thom_solve => thom_solve_base
    procedure :: reorder => reorder_base
    procedure :: sum_yintox => sum_yintox_base
    procedure :: sum_zintox => sum_zintox_base
    procedure :: veccopy => veccopy_base
    procedure :: vecadd => vecadd_base
    procedure :: vecmult => vecmult_base
    procedure :: scalar_product => scalar_product_base
    procedure :: vector_norm_squared => vector_norm_squared_base
    procedure :: field_labelled_sums => field_labelled_sums_base
    procedure :: field_labelled_axpy => field_labelled_axpy_base
    procedure :: field_sample_points => field_sample_points_base
    procedure :: field_add_gaussian_sources => &
      field_add_gaussian_sources_base
    procedure :: field_max_mean => field_max_mean_base
    procedure :: slice_max_sum => slice_max_sum_base
    procedure :: x_slice_weighted_sum => x_slice_weighted_sum_base
    procedure :: field_plane_sums => field_plane_sums_base
    procedure :: vector_norm_squared_plane_sums => &
      vector_norm_squared_plane_sums_base
    procedure :: plane_sums_dims
    procedure :: field_scale => field_scale_base
    procedure :: field_shift => field_shift_base
    procedure :: field_volume_integral => field_volume_integral_base
    procedure :: field_set_face => field_set_face_base
    procedure :: z_face_owned
    procedure :: field_set_y_plane => field_set_y_plane_base
    procedure :: field_set_abl_wall_stress => field_set_abl_wall_stress_base
    procedure :: field_shift_blend_x_band => field_shift_blend_x_band_base
    procedure :: field_set_face_from_field => field_set_face_from_field_base
    procedure :: set_field_face_data => set_field_face_data_base
    procedure :: field_add_face_from_field => field_add_face_from_field_base
    procedure :: field_add_const_x_face => field_add_const_x_face_base
    procedure :: field_set_x_inlet_plane => field_set_x_inlet_plane_base
    procedure :: compute_vorticity => compute_vorticity_base
    procedure :: compute_qcriterion => compute_qcriterion_base
    procedure :: compute_smagorinsky_nut => compute_smagorinsky_nut_base
    procedure :: compute_sgs_stress => compute_sgs_stress_base
    procedure :: copy_data_to_f => copy_data_to_f_base
    procedure :: copy_f_to_data => copy_f_to_data_base
    procedure :: alloc_tdsops => alloc_tdsops_base
    procedure :: init_poisson_fft => init_poisson_fft_base
    procedure :: sync => sync_base
    procedure :: get_device_bw_info => get_device_bw_info_base
    procedure :: base_init
    procedure :: get_field_data
    procedure :: set_field_data
    procedure :: supports_device_field_export
    procedure :: export_field_to_device
  end type base_backend_t

  private :: not_implemented

contains

  subroutine not_implemented(operation)
    !! Stops the run, naming the backend operation that has no
    !! implementation.
    implicit none

    character(*), intent(in) :: operation

    call abort_run(trim(operation)//': not implemented by the active backend')

  end subroutine not_implemented

  function abl_wall_upper_plane(sample_plane, sample_weight, ny) &
    result(upper_plane)
    !! The y-vertex above the ABL wall-model sample plane, checked against
    !! the interpolation weight. With a zero weight the upper plane is not
    !! read, so the sample may then sit on the last vertex.
    implicit none

    integer, intent(in) :: sample_plane, ny
    real(dp), intent(in) :: sample_weight
    integer :: upper_plane

    if (sample_weight < 0._dp .or. sample_weight >= 1._dp) &
      call abort_run('ABL wall stress sample weight must be in [0, 1).')
    upper_plane = min(sample_plane + 1, ny)
    if (sample_weight > 0._dp .and. upper_plane == sample_plane) &
      call abort_run('ABL wall stress interpolates above the domain.')

  end function abl_wall_upper_plane

  subroutine base_init(self)
    implicit none

    class(base_backend_t) :: self

  end subroutine base_init

  subroutine get_field_data(self, data, f, dir)
   !! Extract data from field `f` optionally reordering into `dir` orientation.
   !! To output in same orientation as `f`, use `call ...%get_field_data(data, f, f%dir)`
    implicit none

    class(base_backend_t) :: self
    real(dp), dimension(:, :, :), intent(out) :: data !! Output array
    class(field_t), intent(in) :: f !! Field
    integer, optional, intent(in) :: dir !! Desired orientation of output array (defaults to Cartesian)

    class(field_t), pointer :: f_temp
    integer :: direction, rdr_dir

    if (present(dir)) then
      direction = dir
    else
      direction = DIR_C
    end if

    ! Returns 0 if no reorder required
    rdr_dir = get_rdr_from_dirs(f%dir, direction)

    ! Carry out a reorder if we need, and copy from field to data array
    if (rdr_dir /= 0) then
      f_temp => self%allocator%get_block(direction)
      call self%reorder(f_temp, f, rdr_dir)
      call self%copy_f_to_data(data, f_temp)
      call self%allocator%release_block(f_temp)
    else
      call self%copy_f_to_data(data, f)
    end if

  end subroutine get_field_data

  subroutine set_field_data(self, f, data, dir)
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: f !! Field
    real(dp), dimension(:, :, :), intent(in) :: data !! Input array
    integer, optional, intent(in) :: dir !! Orientation of input array (defaults to Cartesian)

    class(field_t), pointer :: f_temp
    integer :: direction, rdr_dir

    if (present(dir)) then
      direction = dir
    else
      direction = DIR_C
    end if

    ! Returns 0 if no reorder required
    rdr_dir = get_rdr_from_dirs(direction, f%dir)

    ! Carry out a reorder if we need, and copy from data array to field
    if (rdr_dir /= 0) then
      f_temp => self%allocator%get_block(direction, f%data_loc)
      call self%copy_data_to_f(f_temp, data)
      call self%reorder(f, f_temp, rdr_dir)
      call self%allocator%release_block(f_temp)
    else
      call self%copy_data_to_f(f, data)
    end if

  end subroutine set_field_data

  logical function supports_device_field_export(self, f)
    !! Whether `export_field_to_device` can pack field `f` without staging
    !! it through host memory. Backends without device memory keep this
    !! default and report no support.
    implicit none

    class(base_backend_t), intent(in) :: self
    class(field_t), intent(in) :: f

    supports_device_field_export = .false.
  end function supports_device_field_export

  subroutine export_field_to_device(self, buffer, f, dims, to_sp)
    !! Pack the first `dims` Cartesian points of field `f` into a
    !! contiguous device buffer, in (i, j, k) order without padding.
    !!
    !! `buffer` is the device address of product(dims) elements, of kind
    !! `sp` when `to_sp` is true and `dp` otherwise. The buffer holds the
    !! complete result when this returns, so a library that reads device
    !! memory outside the backend's stream can consume it directly.
    !! Only called when `supports_device_field_export(f)` is true.
    implicit none

    class(base_backend_t) :: self
    type(c_ptr), intent(in) :: buffer
    class(field_t), intent(in) :: f
    integer, intent(in) :: dims(3)
    logical, intent(in) :: to_sp

    call not_implemented('export_field_to_device')
  end subroutine export_field_to_device

  subroutine sync_base(self)
    !! Waits for outstanding device work.
    implicit none

    class(base_backend_t) :: self

    call not_implemented('sync')
  end subroutine sync_base

  subroutine get_device_bw_info_base(self, mem_clock_rt, mem_bus_width, &
                                     available)
    !! Reports the memory clock rate and bus width of the target device,
    !! used to work out a theoretical peak bandwidth.
    implicit none

    class(base_backend_t) :: self
    integer, intent(out) :: mem_clock_rt
    integer, intent(out) :: mem_bus_width
    logical, intent(out) :: available

    call not_implemented('get_device_bw_info')
  end subroutine get_device_bw_info_base

  subroutine transeq_x_base(self, du, dv, dw, u, v, w, nu, dirps)
       !! transeq equation obtains the derivatives direction by
       !! direction, and the exact algorithm used to obtain these
       !! derivatives are decided at runtime. Backend implementations
       !! are responsible from directing calls to transeq_x into
       !! the correct algorithm.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: du, dv, dw
    class(field_t), intent(in) :: u, v, w
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps

    call not_implemented('transeq_x')

  end subroutine transeq_x_base

  subroutine transeq_y_base(self, du, dv, dw, u, v, w, nu, dirps)
       !! As transeq_x, for the y direction.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: du, dv, dw
    class(field_t), intent(in) :: u, v, w
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps

    call not_implemented('transeq_y')

  end subroutine transeq_y_base

  subroutine transeq_z_base(self, du, dv, dw, u, v, w, nu, dirps)
       !! As transeq_x, for the z direction.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: du, dv, dw
    class(field_t), intent(in) :: u, v, w
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps

    call not_implemented('transeq_z')

  end subroutine transeq_z_base

  subroutine transeq_species_base(self, dspec, uvw, spec, nu, dirps, sync)
       !! As transeq_x, for a scalar species transported by uvw.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: dspec
    class(field_t), intent(in) :: uvw, spec
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps
    logical, intent(in) :: sync

    call not_implemented('transeq_species')

  end subroutine transeq_species_base

  subroutine tds_solve_base(self, du, u, tdsops)
    !! Applies a tridiagonal operator to u, the exact algorithm used
    !! being decided at runtime. Backend implementations are responsible
    !! from directing calls to tds_solve to the correct algorithm.
    !!
    !! With a second derivative operator on a stretched grid, this applies
    !! only the `stretch` factor (vert_ds2) and omits the `stretch_correct`
    !! term (vert_d2s times the first derivative). Use `tds_solve_der2nd`
    !! for the physical second derivative on a stretched grid.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: du
    class(field_t), intent(in) :: u
    class(tdsops_t), intent(in) :: tdsops

    call not_implemented('tds_solve')

  end subroutine tds_solve_base

  subroutine tds_solve_der2nd(self, d2u, u, tdsops_d2, tdsops_d1)
    !! Second derivative of u on a possibly stretched grid. On a stretched
    !! grid d2u/dy2 = vert_ds2*d2u/dxi2 + vert_d2s*(vert_ds*du/dxi), but
    !! `tds_solve` with a second derivative operator applies only the
    !! vert_ds2 factor. This solves the first derivative with `tdsops_d1`,
    !! the second derivative with `tdsops_d2`, and adds the
    !! `stretch_correct` term of `tdsops_d2` times the first derivative.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: d2u
    class(field_t), intent(in) :: u
    class(tdsops_t), intent(in) :: tdsops_d2, tdsops_d1

    class(field_t), pointer :: du

    ! A uniform direction has no correction, so skip the first derivative.
    if (.not. tdsops_d2%has_stretch_correct) then
      call self%tds_solve(d2u, u, tdsops_d2)
      return
    end if

    du => self%allocator%get_block(u%dir)

    call self%tds_solve(du, u, tdsops_d1)
    call self%tds_solve(d2u, u, tdsops_d2)
    call self%stretch_correct_add(d2u, du, tdsops_d2)

    call self%allocator%release_block(du)

  end subroutine tds_solve_der2nd

  subroutine stretch_correct_add_base(self, d2u, du, tdsops)
    !! Adds the stretched grid correction of a second derivative:
    !! d2u(i, j, k) = d2u(i, j, k) + stretch_correct(j)*du(i, j, k),
    !! where j runs along the direction of the tridiagonal system.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: d2u
    class(field_t), intent(in) :: du
    class(tdsops_t), intent(in) :: tdsops

    call not_implemented('stretch_correct_add')

  end subroutine stretch_correct_add_base

  subroutine thom_solve_base(self, du, u, tdsops)
    !! As tds_solve, solving the tridiagonal system with the Thomas
    !! algorithm.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: du
    class(field_t), intent(in) :: u
    class(tdsops_t), intent(in) :: tdsops

    call not_implemented('thom_solve')

  end subroutine thom_solve_base

  subroutine reorder_base(self, u_, u, direction)
       !! reorder subroutines are straightforward, they rearrange
       !! data into our specialist data structure so that regardless
       !! of the direction tridiagonal systems are solved efficiently
       !! and fast.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: u_
    class(field_t), intent(in) :: u
    integer, intent(in) :: direction

    call not_implemented('reorder')

  end subroutine reorder_base

  subroutine sum_yintox_base(self, u, u_)
       !! sum_yintox combines a y directional field into the
       !! corresponding x directional field.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: u
    class(field_t), intent(in) :: u_

    call not_implemented('sum_yintox')

  end subroutine sum_yintox_base

  subroutine sum_zintox_base(self, u, u_)
       !! As sum_yintox, for a z directional field.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: u
    class(field_t), intent(in) :: u_

    call not_implemented('sum_zintox')

  end subroutine sum_zintox_base

  subroutine veccopy_base(self, dst, src)
       !! copy vectors: y = x
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: dst
    class(field_t), intent(in) :: src

    call not_implemented('veccopy')

  end subroutine veccopy_base

  subroutine vecadd_base(self, a, x, b, y)
       !! adds two vectors together: y = a*x + b*y
    implicit none

    class(base_backend_t) :: self
    real(dp), intent(in) :: a
    class(field_t), intent(in) :: x
    real(dp), intent(in) :: b
    class(field_t), intent(inout) :: y

    call not_implemented('vecadd')

  end subroutine vecadd_base

  subroutine vecmult_base(self, y, x)
      !! pointwise multiplication between two vectors: y(:) = y(:) * x(:)
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: y
    class(field_t), intent(in) :: x

    call not_implemented('vecmult')

  end subroutine vecmult_base

  real(dp) function scalar_product_base(self, x, y) result(s)
       !! Calculates the scalar product of two input fields
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(in) :: x, y

    s = 0._dp
    call not_implemented('scalar_product')

  end function scalar_product_base

  real(dp) function vector_norm_squared_base(self, a, b, c) &
    result(norm_squared)
    !! Computes the global discrete squared norm of a three-component field.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(in) :: a, b, c

    norm_squared = 0._dp
    call not_implemented('vector_norm_squared')

  end function vector_norm_squared_base

  subroutine field_labelled_sums_base(self, sums, g, label, a, b, c)
    !! Computes this rank's sums of g*a, g*b and g*c separately for each
    !! label in a single pass over DIR_X fields. `label` holds integer values
    !! stored as reals; points labelled l in 1..size(sums, 2) add to
    !! sums(:, l) and all other points are skipped. No MPI reduction is done,
    !! so the caller can reduce all labels together in one MPI call.
    implicit none

    class(base_backend_t) :: self
    real(dp), intent(out) :: sums(:, :)
    class(field_t), intent(in) :: g, label, a, b, c

    sums = 0._dp
    call not_implemented('field_labelled_sums')

  end subroutine field_labelled_sums_base

  subroutine field_labelled_axpy_base(self, coeffs, g, label, a, b, c)
    !! Adds coeffs(1, l)*g, coeffs(2, l)*g and coeffs(3, l)*g to a, b and c
    !! at every point of the DIR_X fields labelled l in 1..size(coeffs, 2).
    !! Points with any other label are left unchanged.
    implicit none

    class(base_backend_t) :: self
    real(dp), intent(in) :: coeffs(:, :)
    class(field_t), intent(in) :: g, label
    class(field_t), intent(inout) :: a, b, c

    call not_implemented('field_labelled_axpy')

  end subroutine field_labelled_axpy_base

  subroutine field_sample_points_base(self, vals, points, a, b, c)
    !! Computes this rank's part of the trilinear interpolation of the DIR_X
    !! VERT fields a, b and c at `points(1:3, p)`: vals(1:3, p) sums the
    !! interpolation weight times a, b and c over the corners of the cell
    !! holding point p that this rank owns. Every grid point is owned by one
    !! rank, so an MPI sum over ranks gives the full interpolation without a
    !! halo exchange. Corners beyond a periodic boundary wrap around; corners
    !! outside a non-periodic boundary are skipped. Needs a uniform grid.
    !! No MPI reduction is done, so the caller can reduce once for all points.
    implicit none

    class(base_backend_t) :: self
    real(dp), intent(out) :: vals(:, :)
    real(dp), intent(in) :: points(:, :)
    class(field_t), intent(in) :: a, b, c

    vals = 0._dp
    call not_implemented('field_sample_points')

  end subroutine field_sample_points_base

  subroutine field_add_gaussian_sources_base(self, a, b, c, points, coeffs, &
                                             eps, r_cut)
    !! Adds isotropic Gaussian sources to the DIR_X VERT fields a, b and c:
    !! at every grid point x within distance r_cut of points(1:3, s),
    !! a += coeffs(1, s)*exp(-|x - points(:, s)|^2/eps^2), and likewise b
    !! and c with coeffs(2, s) and coeffs(3, s). The kernel wraps across
    !! periodic boundaries, consistent with field_sample_points, and is cut
    !! at non-periodic ones. Needs a uniform grid.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: a, b, c
    real(dp), intent(in) :: points(:, :), coeffs(:, :)
    real(dp), intent(in) :: eps, r_cut

    call not_implemented('field_add_gaussian_sources')

  end subroutine field_add_gaussian_sources_base

  subroutine source_index_boxes(mesh, points, r_cut, lo, hi)
    !! Global zero-based VERT index box [lo, hi] of the grid points within
    !! r_cut of each point, on a uniform grid. In a periodic direction the
    !! box is left unclipped, so it may run past either end of the domain;
    !! the projection wraps those indices onto the grid, which keeps the
    !! whole kernel. In a non-periodic direction it is clipped to the domain,
    !! so a kernel crossing an inflow, outflow or wall loses that part, as in
    !! Incompact3d. Stops the run if a box is wider than a periodic
    !! direction, as the wrapped kernel would then cover points twice.
    implicit none

    type(mesh_t), intent(in) :: mesh
    real(dp), intent(in) :: points(:, :), r_cut
    integer, intent(out) :: lo(:, :), hi(:, :)

    integer :: gdims(3), dir, s

    gdims = mesh%get_global_dims(VERT)
    do s = 1, size(points, 2)
      do dir = 1, 3
        lo(dir, s) = ceiling((points(dir, s) - r_cut)/mesh%geo%d(dir))
        hi(dir, s) = floor((points(dir, s) + r_cut)/mesh%geo%d(dir))
        if (mesh%grid%periodic_BC(dir)) then
          if (hi(dir, s) - lo(dir, s) + 1 > gdims(dir)) &
            call abort_run('Gaussian source kernel wider than the periodic &
                           &domain: reduce eps_factor or refine the grid.')
        else
          lo(dir, s) = max(lo(dir, s), 0)
          hi(dir, s) = min(hi(dir, s), gdims(dir) - 1)
        end if
      end do
    end do

  end subroutine source_index_boxes

  subroutine check_point_fields(a, b, c)
    !! Checks the fields passed to the point sampling and source operations
    !! are DIR_X VERT fields.
    implicit none

    class(field_t), intent(in) :: a, b, c

    if (a%dir /= DIR_X .or. b%dir /= DIR_X .or. c%dir /= DIR_X) &
      call abort_run('Point sampling and sources need DIR_X fields.')
    if (a%data_loc /= VERT .or. b%data_loc /= VERT .or. c%data_loc /= VERT) &
      call abort_run('Point sampling and sources need VERT fields.')
  end subroutine check_point_fields

  subroutine check_labelled_fields(g, label, a, b, c)
    !! Checks the fields passed to the labelled field operations share a
    !! valid data location and the DIR_X layout.
    implicit none

    class(field_t), intent(in) :: g, label, a, b, c

    if (g%data_loc == NULL_LOC .or. label%data_loc == NULL_LOC .or. &
        a%data_loc == NULL_LOC .or. b%data_loc == NULL_LOC .or. &
        c%data_loc == NULL_LOC) then
      call abort_run('You must set data_loc before labelled field operations.')
    end if
    if (label%data_loc /= g%data_loc .or. a%data_loc /= g%data_loc .or. &
        b%data_loc /= g%data_loc .or. c%data_loc /= g%data_loc) then
      call abort_run('Labelled field operations need one data location.')
    end if
    if (g%dir /= DIR_X .or. label%dir /= DIR_X .or. a%dir /= DIR_X .or. &
        b%dir /= DIR_X .or. c%dir /= DIR_X) then
      call abort_run('Labelled field operations need DIR_X layout.')
    end if
  end subroutine check_labelled_fields

  subroutine field_max_mean_base(self, max_val, mean_val, f, &
                                 enforced_data_loc)
    !! Obtains maximum and mean values in a field
    implicit none

    class(base_backend_t) :: self
    real(dp), intent(out) :: max_val, mean_val
    class(field_t), intent(in) :: f
    integer, optional, intent(in) :: enforced_data_loc

    max_val = 0._dp
    mean_val = 0._dp
    call not_implemented('field_max_mean')

  end subroutine field_max_mean_base

  subroutine slice_max_sum_base(self, max_val, sum_val, f, &
                                i_slice, enforced_data_loc)
  !! Reduces a single slice of f at index i_slice along f's DIR axis.
  !! Returns signed max (not abs) and signed sum. No division by count.
  !! Caller is responsible for MPI_Allreduce across ranks.
    implicit none

    class(base_backend_t) :: self
    real(dp), intent(out) :: max_val, sum_val
    class(field_t), intent(in) :: f
    integer, intent(in) :: i_slice
    integer, optional, intent(in) :: enforced_data_loc

    max_val = 0._dp
    sum_val = 0._dp
    call not_implemented('slice_max_sum')

  end subroutine slice_max_sum_base

  subroutine x_slice_weighted_sum_base(self, sum_val, f, i_slice, y_weights, &
                                       z_weights)
  !! Weighted sum of the x slice f(i_slice, :, :) of a DIR_X field: the
  !! point with local indices (j, k) counts y_weights(j)*z_weights(k) times,
  !! with z_weights 1 when absent. Gives the flow rate through an x face as
  !! the discrete divergence sees it, whose y and z interpolations weight
  !! the boundary planes differently from the interior ones. Caller is
  !! responsible for MPI_Allreduce across ranks.
    implicit none

    class(base_backend_t) :: self
    real(dp), intent(out) :: sum_val
    class(field_t), intent(in) :: f
    integer, intent(in) :: i_slice
    real(dp), intent(in) :: y_weights(:)
    real(dp), optional, intent(in) :: z_weights(:)

    sum_val = 0._dp
    call not_implemented('x_slice_weighted_sum')

  end subroutine x_slice_weighted_sum_base

  subroutine field_plane_sums_base(self, sums, f)
    !! Sum a DIR_X field over x and z on every local y-plane:
    !! sums(j) is the sum over the plane of y index j. The order of
    !! summation is fixed, so the result is reproducible.
    implicit none

    class(base_backend_t) :: self
    real(dp), intent(out) :: sums(:)
    class(field_t), intent(in) :: f

    sums = 0._dp
    call not_implemented('field_plane_sums')

  end subroutine field_plane_sums_base

  function y_weighted_mean(backend, mesh, f, weights) result(mean)
    !! Sum over j of weights(j) times the x-z mean of plane j, reduced over
    !! all ranks. The size and indexing of weights follow the local y planes
    !! of the rank, so each rank passes the weights of its own planes.
    !!
    !! f must be a DIR_X field with data_loc set. weights has one entry per
    !! local y plane. The weights must already be normalised to sum to 1 over
    !! the global y extent for the result to be a mean.
    implicit none

    class(base_backend_t), intent(inout) :: backend
    type(mesh_t), intent(in) :: mesh
    class(field_t), intent(in) :: f
    real(dp), intent(in) :: weights(:)
    real(dp) :: mean

    real(dp), allocatable :: sums(:)
    integer :: dims(3)

    dims = mesh%get_dims(f%data_loc)
    allocate (sums(dims(2)))
    call backend%field_plane_sums(sums, f)
    mean = y_weighted_plane_mean(mesh, f%data_loc, sums, weights)

  end function y_weighted_mean

  function y_weighted_plane_mean(mesh, data_loc, sums, weights) result(mean)
    !! Sum over j of weights(j) times sums(j)/(nx*nz), reduced over all
    !! ranks: the y-weighted mean of
    !! [[m_base_backend(module):y_weighted_mean(function)]], from y-plane
    !! sums that are already computed, such as those of
    !! vector_norm_squared_plane_sums. sums and weights have one entry per
    !! local y plane at data_loc.
    implicit none

    type(mesh_t), intent(in) :: mesh
    integer, intent(in) :: data_loc
    real(dp), intent(in) :: sums(:), weights(:)
    real(dp) :: mean

    integer :: j, dims(3), global_dims(3), ierr
    real(dp) :: n_plane

    dims = mesh%get_dims(data_loc)
    global_dims = mesh%get_global_dims(data_loc)
    if (size(weights) /= dims(2)) then
      call abort_run('y_weighted_mean: weights size must match the local '// &
                     'number of y planes')
    end if
    n_plane = real(global_dims(1)*global_dims(3), dp)
    mean = 0._dp
    do j = 1, dims(2)
      mean = mean + weights(j)*(sums(j)/n_plane)
    end do
    call MPI_Allreduce(MPI_IN_PLACE, mean, 1, MPI_X3D2_DP, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)

  end function y_weighted_plane_mean

  subroutine vector_norm_squared_plane_sums_base(self, sums, a, b, c)
    !! Sum a**2 + b**2 + c**2 of three DIR_X fields over x and z on every
    !! local y-plane, in one pass: sums(j) is the sum over the plane of y
    !! index j. The order of summation is fixed, so the result is
    !! reproducible. No MPI reduction is done.
    implicit none

    class(base_backend_t) :: self
    real(dp), intent(out) :: sums(:)
    class(field_t), intent(in) :: a, b, c

    sums = 0._dp
    call not_implemented('vector_norm_squared_plane_sums')

  end subroutine vector_norm_squared_plane_sums_base

  function plane_sums_dims(self, operation, sums, a, b, c) result(dims)
    !! Checks the arguments of a y-plane sum and returns the local dims of
    !! the fields. The fields must be DIR_X with one valid data_loc, and
    !! sums must hold every local y-plane. Shared by every backend's
    !! field_plane_sums and vector_norm_squared_plane_sums.
    implicit none

    class(base_backend_t) :: self
    character(*), intent(in) :: operation
    real(dp), intent(in) :: sums(:)
    class(field_t), intent(in) :: a
    class(field_t), intent(in), optional :: b, c
    integer :: dims(3)

    call check_field(a)
    if (present(b)) call check_field(b)
    if (present(c)) call check_field(c)

    dims = self%mesh%get_dims(a%data_loc)
    if (size(sums) < dims(2)) &
      call abort_run(operation//': sums is smaller than the y extent.')

  contains

    subroutine check_field(f)
      class(field_t), intent(in) :: f

      if (f%dir /= DIR_X) &
        call abort_run(operation//' is only supported for DIR_X fields.')
      if (f%data_loc == NULL_LOC) &
        call abort_run(operation//' requires a valid data_loc.')
      if (f%data_loc /= a%data_loc) &
        call abort_run(operation//': the fields must share one data_loc.')
    end subroutine check_field

  end function plane_sums_dims

  subroutine field_scale_base(self, f, a)
    !! Scales a field by a
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(in) :: f
    real(dp), intent(in) :: a

    call not_implemented('field_scale')

  end subroutine field_scale_base

  subroutine field_shift_base(self, f, a)
    !! Shifts a field by a
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(in) :: f
    real(dp), intent(in) :: a

    call not_implemented('field_shift')

  end subroutine field_shift_base

  real(dp) function field_volume_integral_base(self, f) result(s)
    !! Reduces field to a scalar by integrating over the volume
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(in) :: f

    s = 0._dp
    call not_implemented('field_volume_integral')

  end function field_volume_integral_base

  subroutine field_set_face_base(self, f, c_start, c_end, face, &
                                 bc_start, bc_end, flow_rate_diff)
    !! A field is a subdomain with a rectangular cuboid shape.
    !! It has 6 faces, and these faces are either a subdomain boundary
    !! or a global domain boundary based on the location of the subdomain.
    !! This subroutine allows us to set any of these faces to a value,
    !! 'c_start' and 'c_end' for faces at opposite sides.
    !! 'face' is one of X_FACE, Y_FACE, Z_FACE from common.f90
    !! Optionally, bc_start/bc_end select the BC type (default BC_DIRICHLET).
    !! z is decomposed, so a Z_FACE is set only on the ranks that hold that
    !! global boundary (see z_face_owned).
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), intent(in) :: c_start, c_end
    integer, intent(in) :: face
    integer, optional, intent(in) :: bc_start
    integer, optional, intent(in) :: bc_end
    real(dp), optional, intent(in) :: flow_rate_diff

    call not_implemented('field_set_face')

  end subroutine field_set_face_base

  function z_weight_line(z_weights, nz) result(wz)
    !! The z weights of x_slice_weighted_sum on the nz local z points:
    !! z_weights when present, 1 otherwise.
    implicit none

    real(dp), optional, intent(in) :: z_weights(:)
    integer, intent(in) :: nz
    real(dp), allocatable :: wz(:)

    if (present(z_weights)) then
      if (size(z_weights) /= nz) &
        call abort_run('x_slice_weighted_sum: one weight per z point needed')
      wz = z_weights
    else
      allocate (wz(nz), source=1._dp)
    end if
  end function z_weight_line

  subroutine z_face_owned(self, bc_start, bc_end, set_start, set_end)
    !! Which global z faces this rank sets in field_set_face: a face that
    !! carries a prescribed value (bc_start, bc_end optional, default
    !! BC_DIRICHLET) and that this rank holds, the bottom face on the first
    !! rank along z and the top face on the last one.
    implicit none

    class(base_backend_t) :: self
    integer, optional, intent(in) :: bc_start, bc_end
    logical, intent(out) :: set_start, set_end

    set_start = self%mesh%par%nrank_dir(3) == 0
    set_end = self%mesh%par%nrank_dir(3) == self%mesh%par%nproc_dir(3) - 1
    if (present(bc_start)) &
      set_start = set_start .and. bc_start == BC_DIRICHLET
    if (present(bc_end)) set_end = set_end .and. bc_end == BC_DIRICHLET

  end subroutine z_face_owned

  subroutine field_set_y_plane_base(self, f, c, plane)
    !! Set one interior y-plane of a DIR_X field to a constant.
    !!
    !! field_set_face reaches only the two boundary planes. The neutral ABL
    !! wall model needs the first plane above a no-slip floor, where the
    !! resolved gradient would otherwise contribute a second, spurious
    !! stress on top of the modelled one.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), intent(in) :: c
    integer, intent(in) :: plane !! 1-based y-vertex index

    call not_implemented('field_set_y_plane')

  end subroutine field_set_y_plane_base

  subroutine field_set_abl_wall_stress_base(self, stress, u, w, &
                                            sample_plane, sample_weight, &
                                            stress_plane, drag_coeff, &
                                            component)
    !! Replace one SGS stress plane using the local sampled velocity.
    !! The velocity is interpolated linearly between y-vertices
    !! sample_plane and sample_plane + 1, with weight sample_weight on the
    !! upper one, as Incompact3d samples at a non-integer dsampling.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: stress
    class(field_t), intent(in) :: u, w
    integer, intent(in) :: sample_plane, stress_plane, component
    real(dp), intent(in) :: sample_weight !! in [0, 1)
    real(dp), intent(in) :: drag_coeff

    call not_implemented('field_set_abl_wall_stress')

  end subroutine field_set_abl_wall_stress_base

  subroutine field_shift_blend_x_band_base(self, f, lambda, i_start, &
                                           i_offset, nshift, z_plane_rank)
    !! Blend an x band of a DIR_X vertex field towards a spanwise-shifted
    !! copy of an upstream band (the ABL shifted periodic fringe):
    !! f(i + i_offset, j, k) = lambda*f(i, j, k - nshift)
    !!                         + (1 - lambda)*f(i + i_offset, j, k)
    !! for i = i_start, ..., i_start + size(lambda) - 1, with k circular over
    !! the global z planes. x and y must not be decomposed; z_plane_rank(kg)
    !! is the rank holding global z plane kg.
    !!
    !! This default works on the host through get_field_data and
    !! set_field_data, so it suits a host backend; a device backend should
    !! override it to keep the field on the device.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), intent(in) :: lambda(:)
    integer, intent(in) :: i_start, i_offset, nshift
    integer, intent(in) :: z_plane_rank(:)

    real(dp), allocatable :: host(:, :, :), band(:, :, :), shifted(:, :, :)
    integer, allocatable :: requests(:)
    integer :: dims(3), padded(3), nband, z_offset, nz, rank, k, k_src
    integer :: n_req, i, i_dst, j, ierr

    dims = self%mesh%get_dims(VERT)
    padded = self%allocator%get_padded_dims(DIR_C)
    nband = size(lambda)
    nz = size(z_plane_rank)
    z_offset = self%mesh%par%n_offset(3)
    rank = self%mesh%par%nrank

    allocate (host(padded(1), padded(2), padded(3)))
    call self%get_field_data(host, f)
    band = host(i_start:i_start + nband - 1, 1:dims(2), 1:dims(3))
    allocate (shifted(nband, dims(2), dims(3)))
    allocate (requests(2*dims(3)))

    n_req = 0
    do k = 1, dims(3)
      k_src = shifted_z_source(z_offset + k, nshift, nz)
      if (z_plane_rank(k_src) == rank) then
        shifted(:, :, k) = band(:, :, k_src - z_offset)
      end if
    end do
    call post_z_shift_exchange(band, shifted, nband*dims(2), dims(3), &
                               z_offset, nshift, z_plane_rank, rank, &
                               requests, n_req)
    if (n_req > 0) &
      call MPI_Waitall(n_req, requests, MPI_STATUSES_IGNORE, ierr)

    do k = 1, dims(3)
      do j = 1, dims(2)
        do i = 1, nband
          i_dst = i_start + i - 1 + i_offset
          host(i_dst, j, k) = lambda(i)*shifted(i, j, k) &
                              + (1._dp - lambda(i))*host(i_dst, j, k)
        end do
      end do
    end do

    call self%set_field_data(f, host)

  end subroutine field_shift_blend_x_band_base

  subroutine post_z_shift_exchange(band, shifted, n_plane, nz_local, &
                                   z_offset, nshift, z_plane_rank, rank, &
                                   requests, n_req)
    !! Post the sends and receives of a circular z shift by nshift planes
    !! for the planes held by other ranks; band(:, :, k) and
    !! shifted(:, :, k) are this rank's local plane k. The tag is the
    !! receiving global plane.
    implicit none

    real(dp), intent(in) :: band(:, :, :)
    real(dp), intent(inout) :: shifted(:, :, :)
    integer, intent(in) :: n_plane, nz_local, z_offset, nshift, rank
    integer, intent(in) :: z_plane_rank(:)
    integer, intent(inout) :: requests(:)
    integer, intent(out) :: n_req

    integer :: k, kg, k_src, k_dst, nz, ierr

    nz = size(z_plane_rank)
    n_req = 0
    do k = 1, nz_local
      kg = z_offset + k
      k_src = shifted_z_source(kg, nshift, nz)
      if (z_plane_rank(k_src) /= rank) then
        n_req = n_req + 1
        call MPI_Irecv(shifted(1, 1, k), n_plane, MPI_X3D2_DP, &
                       z_plane_rank(k_src), kg, MPI_COMM_WORLD, &
                       requests(n_req), ierr)
      end if
      k_dst = shifted_z_source(kg, -nshift, nz)
      if (z_plane_rank(k_dst) /= rank) then
        n_req = n_req + 1
        call MPI_Isend(band(1, 1, k), n_plane, MPI_X3D2_DP, &
                       z_plane_rank(k_dst), k_dst, MPI_COMM_WORLD, &
                       requests(n_req), ierr)
      end if
    end do

  end subroutine post_z_shift_exchange

  pure integer function shifted_z_source(kg, nshift, nz)
    !! Global z plane that global plane kg takes its value from in a
    !! circular shift by nshift planes
    integer, intent(in) :: kg, nshift, nz

    shifted_z_source = modulo(kg - 1 - nshift, nz) + 1
  end function shifted_z_source

  subroutine field_set_face_from_field_base(self, f, f_start, c_end, face, &
                                            bc_start, bc_end, flow_rate_diff)
    !! As field_set_face but with a spatially-varying inlet face field
    !! instead of a scalar c_start.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: f
    class(field_t), intent(in) :: f_start
    real(dp), intent(in) :: c_end
    integer, intent(in) :: face
    integer, optional, intent(in) :: bc_start
    integer, optional, intent(in) :: bc_end
    real(dp), optional, intent(in) :: flow_rate_diff

    call not_implemented('field_set_face_from_field')

  end subroutine field_set_face_from_field_base

  subroutine set_field_face_data_base(self, f, data_start, data_end, face)
    !! Write host 2D planes into the face planes of a DIR_X field and
    !! touch nothing else. For Y_FACE the planes are (nx, nz) and are
    !! written to y = 1 (data_start) and y = ny (data_end). For X_FACE
    !! the planes are (ny, nz) and are written to x = 1 (data_start)
    !! and x = nx (data_end). data_end is optional, when absent only
    !! the start face is written.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), dimension(:, :), intent(in) :: data_start
    real(dp), dimension(:, :), optional, intent(in) :: data_end
    integer, intent(in) :: face

    call not_implemented('set_field_face_data')

  end subroutine set_field_face_data_base

  subroutine field_add_face_from_field_base(self, f, g, face, bc_start, bc_end)
    !! Add the face planes of `g` onto those of `f`, on Dirichlet faces
    !! only. Both fields are DIR_X; X_FACE and Y_FACE are supported.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: f
    class(field_t), intent(in) :: g
    integer, intent(in) :: face, bc_start, bc_end

    call not_implemented('field_add_face_from_field')

  end subroutine field_add_face_from_field_base

  subroutine field_add_const_x_face_base(self, f, c, at_end)
    !! Adds a uniform constant `c` to one x-normal face plane of a DIR_X
    !! field, in place. Used to enforce exact outlet mass conservation:
    !! after the convective outflow update, the outlet-plane mean is
    !! shifted uniformly so that it matches the prescribed inlet mean
    !! (mirrors Incompact3d's `bxxn = bxxn - ut + ut1`).
    !! at_end = .true.  -> the x = nx plane (outlet)
    !! at_end = .false. -> the x = 1  plane (inlet)
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), intent(in) :: c
    logical, intent(in) :: at_end

    call not_implemented('field_add_const_x_face')

  end subroutine field_add_const_x_face_base

  subroutine field_set_x_inlet_plane_base(self, f, plane)
    !! Overwrites the x = 1 plane (pencil index 1) of a DIR_X field with
    !! the host array `plane(ny, nz)`, in local VERT dims. Only the plane
    !! crosses to the device, so a time-varying inlet can be refreshed
    !! without uploading and reordering a full 3D field.
    !! A thin wrapper on set_field_face_data with face = X_FACE.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), dimension(:, :), intent(in) :: plane

    call self%set_field_face_data(f, plane, face=X_FACE)

  end subroutine field_set_x_inlet_plane_base

  subroutine compute_vorticity_base( &
    self, field_out, dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz)
    !! Computes the vorticity magnitude from velocity gradients
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: field_out
    class(field_t), intent(in) :: dudx, dudy, dudz
    class(field_t), intent(in) :: dvdx, dvdy, dvdz
    class(field_t), intent(in) :: dwdx, dwdy, dwdz

    call not_implemented('compute_vorticity')

  end subroutine compute_vorticity_base

  subroutine compute_qcriterion_base( &
    self, field_out, dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz)
    !! Computes the Q-criterion from velocity gradients
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: field_out
    class(field_t), intent(in) :: dudx, dudy, dudz
    class(field_t), intent(in) :: dvdx, dvdy, dvdz
    class(field_t), intent(in) :: dwdx, dwdy, dwdz

    call not_implemented('compute_qcriterion')

  end subroutine compute_qcriterion_base

  subroutine compute_smagorinsky_nut_base( &
    self, nut, mixing_length_sq, dudx, dudy, dudz, dvdx, dvdy, dvdz, &
    dwdx, dwdy, dwdz)
    !! Computes nut=l_s^2*sqrt(2*S_ij*S_ij) from velocity gradients.
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: nut
    class(field_t), intent(in) :: mixing_length_sq
    class(field_t), intent(in) :: dudx, dudy, dudz
    class(field_t), intent(in) :: dvdx, dvdy, dvdz
    class(field_t), intent(in) :: dwdx, dwdy, dwdz

    call not_implemented('compute_smagorinsky_nut')

  end subroutine compute_smagorinsky_nut_base

  subroutine compute_sgs_stress_base( &
    self, stress, nut, gradient_a, gradient_b, scale_a, scale_b)
    !! Forms nut*(scale_a*gradient_a + scale_b*gradient_b).
    implicit none

    class(base_backend_t) :: self
    class(field_t), intent(inout) :: stress
    class(field_t), intent(in) :: nut, gradient_a, gradient_b
    real(dp), intent(in) :: scale_a, scale_b

    call not_implemented('compute_sgs_stress')

  end subroutine compute_sgs_stress_base

  subroutine copy_data_to_f_base(self, f, data)
       !! Copy a regular 3D array in host memory into the specialist
       !! data structure field that lives on device or host
    implicit none

    class(base_backend_t), intent(inout) :: self
    class(field_t), intent(inout) :: f
    real(dp), dimension(:, :, :), intent(in) :: data

    call not_implemented('copy_data_to_f')

  end subroutine copy_data_to_f_base

  subroutine copy_f_to_data_base(self, data, f)
       !! Copy the specialist data structure from device or host back
       !! to a regular 3D data array in host memory.
    implicit none

    class(base_backend_t), intent(inout) :: self
    real(dp), dimension(:, :, :), intent(out) :: data
    class(field_t), intent(in) :: f

    data = 0._dp
    call not_implemented('copy_f_to_data')

  end subroutine copy_f_to_data_base

  subroutine alloc_tdsops_base( &
    self, tdsops, n_tds, delta, operation, scheme, bc_start, bc_end, &
    stretch, stretch_correct, n_halo, from_to, sym, c_nu, nu0_nu, &
    filter_alpha &
    )
    !! Allocates the backend's own tdsops type and fills in the
    !! coefficients of the requested operation.
    implicit none

    class(base_backend_t) :: self
    class(tdsops_t), allocatable, intent(inout) :: tdsops
    integer, intent(in) :: n_tds
    real(dp), intent(in) :: delta
    character(*), intent(in) :: operation, scheme
    integer, intent(in) :: bc_start, bc_end
    real(dp), optional, intent(in) :: stretch(:), stretch_correct(:)
    integer, optional, intent(in) :: n_halo
    character(*), optional, intent(in) :: from_to
    logical, optional, intent(in) :: sym
    real(dp), optional, intent(in) :: c_nu, nu0_nu
    real(dp), optional, intent(in) :: filter_alpha

    call not_implemented('alloc_tdsops')

  end subroutine alloc_tdsops_base

  subroutine init_poisson_fft_base(self, mesh, xdirps, ydirps, zdirps, lowmem)
    !! Allocates and initialises the backend's FFT based Poisson solver.
    implicit none

    class(base_backend_t) :: self
    type(mesh_t), target, intent(in) :: mesh
    type(dirps_t), intent(in) :: xdirps, ydirps, zdirps
    logical, optional, intent(in) :: lowmem

    call not_implemented('init_poisson_fft')

  end subroutine init_poisson_fft_base

end module m_base_backend
