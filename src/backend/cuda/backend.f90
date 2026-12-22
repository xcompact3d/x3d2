module m_cuda_backend
  use iso_c_binding, only: c_ptr
  use cudafor
  use m_mpi, only: MPI_COMM_WORLD, MPI_IN_PLACE, MPI_MAX, MPI_SUM, &
                   MPI_STATUSES_IGNORE, MPI_Allreduce, MPI_Irecv, MPI_Isend, &
                   MPI_Waitall

  use m_allocator, only: allocator_t
  use m_base_backend, only: base_backend_t, source_index_boxes, &
                            check_point_fields, check_labelled_fields, &
                            abl_wall_upper_plane, shifted_z_source, &
                            z_weight_line, transeq_slot
  use m_common, only: dp, sp, MPI_X3D2_DP, move_data_loc, get_rdr_from_dirs, &
                      RDR_X2Y, RDR_X2Z, RDR_Y2X, RDR_Y2Z, RDR_Z2X, RDR_Z2Y, &
                      RDR_C2X, RDR_C2Y, RDR_C2Z, RDR_X2C, RDR_Y2C, RDR_Z2C, &
                      DIR_X, DIR_Y, DIR_Z, DIR_C, VERT, NULL_LOC, &
                      X_FACE, Y_FACE, Z_FACE, BC_DIRICHLET
  use m_field, only: field_t
  use m_mesh, only: mesh_t
  use m_tdsops, only: dirps_t, tdsops_t

  use m_cuda_allocator, only: cuda_allocator_t, cuda_field_t
  use m_cuda_common, only: SZ
  use m_cuda_exec_dist, only: exec_dist_transeq_3fused, exec_dist_tds_compact
  use m_cuda_exec_thom, only: exec_thom_tds_compact
  use m_cuda_poisson_fft, only: create_cuda_poisson_fft
  use m_cuda_sendrecv, only: sendrecv_fields, sendrecv_3fields
  use m_cuda_tdsops, only: cuda_tdsops_t
  use m_cuda_kernels_dist, only: transeq_3fused_dist, transeq_3fused_subs
  use m_cuda_kernels_fieldops, only: axpby, buffer_copy, field_scale, &
                                     field_shift, scalar_product, &
                                     stretch_correct_add, &
                                     vector_norm_squared, labelled_sums, &
                                     labelled_axpy, sample_points, &
                                     add_gaussian_sources, &
                                     field_max_sum, field_set_y_face, &
                                     field_set_z_face, &
                                     field_set_x_face, field_set_y_plane, &
                                     field_set_abl_wall_stress, &
                                     field_get_x_band, field_blend_x_band, &
                                     field_set_x_face_from_field, &
                                     field_set_y_face_from_field, &
                                     add_scalar_x_face, &
                                     field_add_x_face_from_field, &
                                     field_plane_partial_sums, &
                                     field_plane_sums_reduce, &
                                     field_add_y_face_from_field, &
                                     field_set_x_face_from_plane, &
                                     field_set_y_face_from_plane, &
                                     pwmul, volume_integral, &
                                     vorticity_from_gradients, &
                                     qcriterion_from_gradients, &
                                     smagorinsky_from_gradients, &
                                     sgs_stress_from_gradients
  use m_cuda_kernels_reorder, only: reorder_x2y, reorder_x2z, reorder_y2x, &
                                    reorder_y2z, reorder_z2x, reorder_z2y, &
                                    reorder_c2x, reorder_x2c, &
                                    reorder_x2y_edge, reorder_y2x_edge, &
                                    reorder_y2z_edge, reorder_z2y_edge, &
                                    reorder_c2x_edge, reorder_x2c_edge, &
                                    pack_x2c_dp, pack_x2c_sp, &
                                    pack_c_dp, pack_c_sp, &
                                    sum_yintox, sum_yintox_edge, sum_zintox, &
                                    TB, TB_PACK_Y
  use m_logger, only: abort_run
  use m_cuda_errors, only: check_cuda

  implicit none

  private :: transeq_halo_exchange, transeq_dist_component, &
             exchange_halo_buffers

  type, extends(base_backend_t) :: cuda_backend_t
    !character(len=*), parameter :: name = 'cuda'
    real(dp), device, allocatable, dimension(:, :, :) :: &
      u_recv_s_dev, u_recv_e_dev, u_send_s_dev, u_send_e_dev, &
      v_recv_s_dev, v_recv_e_dev, v_send_s_dev, v_send_e_dev, &
      w_recv_s_dev, w_recv_e_dev, w_send_s_dev, w_send_e_dev, &
      du_send_s_dev, du_send_e_dev, du_recv_s_dev, du_recv_e_dev, &
      dud_send_s_dev, dud_send_e_dev, dud_recv_s_dev, dud_recv_e_dev, &
      d2u_send_s_dev, d2u_send_e_dev, d2u_recv_s_dev, d2u_recv_e_dev
    type(dim3) :: xblocks, xthreads, yblocks, ythreads, zblocks, zthreads
  contains
    procedure :: alloc_tdsops => alloc_cuda_tdsops
    procedure :: transeq_x => transeq_x_cuda
    procedure :: transeq_y => transeq_y_cuda
    procedure :: transeq_z => transeq_z_cuda
    procedure :: transeq_species => transeq_species_cuda
    procedure :: transeq_halo => transeq_halo_cuda
    procedure :: transeq_component => transeq_component_cuda
    procedure :: tds_solve => tds_solve_cuda
    procedure :: thom_solve => thom_solve_cuda
    procedure :: stretch_correct_add => stretch_correct_add_cuda
    procedure :: reorder => reorder_cuda
    procedure :: sum_yintox => sum_yintox_cuda
    procedure :: sum_zintox => sum_zintox_cuda
    procedure :: veccopy => veccopy_cuda
    procedure :: vecadd => vecadd_cuda
    procedure :: vecmult => vecmult_cuda
    procedure :: scalar_product => scalar_product_cuda
    procedure :: vector_norm_squared => vector_norm_squared_cuda
    procedure :: field_labelled_sums => field_labelled_sums_cuda
    procedure :: field_labelled_axpy => field_labelled_axpy_cuda
    procedure :: field_sample_points => field_sample_points_cuda
    procedure :: field_add_gaussian_sources => &
      field_add_gaussian_sources_cuda
    procedure :: field_max_mean => field_max_mean_cuda
    procedure :: slice_max_sum => slice_max_sum_cuda
    procedure :: x_slice_weighted_sum => x_slice_weighted_sum_cuda
    procedure :: field_scale => field_scale_cuda
    procedure :: field_shift => field_shift_cuda
    procedure :: field_set_face => field_set_face_cuda
    procedure :: field_set_y_plane => field_set_y_plane_cuda
    procedure :: field_plane_sums => field_plane_sums_cuda
    procedure :: field_set_abl_wall_stress => field_set_abl_wall_stress_cuda
    procedure :: field_shift_blend_x_band => field_shift_blend_x_band_cuda
    procedure :: field_set_face_from_field => field_set_face_from_field_cuda
    procedure :: set_field_face_data => set_field_face_data_cuda
    procedure :: field_add_const_x_face => field_add_const_x_face_cuda
    procedure :: field_add_face_from_field => field_add_face_from_field_cuda
    procedure :: compute_vorticity => compute_vorticity_cuda
    procedure :: compute_qcriterion => compute_qcriterion_cuda
    procedure :: compute_smagorinsky_nut => compute_smagorinsky_nut_cuda
    procedure :: compute_sgs_stress => compute_sgs_stress_cuda
    procedure :: field_volume_integral => field_volume_integral_cuda
    procedure :: copy_data_to_f => copy_data_to_f_cuda
    procedure :: copy_f_to_data => copy_f_to_data_cuda
    procedure :: init_poisson_fft => init_cuda_poisson_fft
    procedure :: sync => sync_cuda
    procedure :: supports_device_field_export => &
      supports_device_field_export_cuda
    procedure :: export_field_to_device => export_field_to_device_cuda
    procedure :: get_device_bw_info => get_device_bw_info_cuda
    procedure :: transeq_cuda_dist
    procedure :: transeq_cuda_thom
    procedure :: tds_solve_dist
  end type cuda_backend_t

  interface cuda_backend_t
    module procedure init
  end interface cuda_backend_t

contains

  function init(mesh, allocator) result(backend)
    implicit none

    type(mesh_t), target, intent(inout) :: mesh
    class(allocator_t), target, intent(inout) :: allocator
    type(cuda_backend_t) :: backend

    integer :: n_groups

    call backend%base_init()

    select type (allocator)
    type is (cuda_allocator_t)
      ! class level access to the allocator
      backend%allocator => allocator
    end select
    backend%mesh => mesh

    backend%xthreads = dim3(SZ, 1, 1)
    backend%xblocks = dim3(backend%allocator%get_n_groups(DIR_X), 1, 1)
    backend%ythreads = dim3(SZ, 1, 1)
    backend%yblocks = dim3(backend%allocator%get_n_groups(DIR_Y), 1, 1)
    backend%zthreads = dim3(SZ, 1, 1)
    backend%zblocks = dim3(backend%allocator%get_n_groups(DIR_Z), 1, 1)

    ! Buffer size should be big enough for the largest MPI exchange.
    n_groups = maxval([backend%allocator%get_n_groups(DIR_X), &
                       backend%allocator%get_n_groups(DIR_Y), &
                       backend%allocator%get_n_groups(DIR_Z)])

    allocate (backend%u_send_s_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%u_send_e_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%u_recv_s_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%u_recv_e_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%v_send_s_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%v_send_e_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%v_recv_s_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%v_recv_e_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%w_send_s_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%w_send_e_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%w_recv_s_dev(SZ, backend%n_halo, n_groups))
    allocate (backend%w_recv_e_dev(SZ, backend%n_halo, n_groups))

    allocate (backend%du_send_s_dev(SZ, 1, n_groups))
    allocate (backend%du_send_e_dev(SZ, 1, n_groups))
    allocate (backend%du_recv_s_dev(SZ, 1, n_groups))
    allocate (backend%du_recv_e_dev(SZ, 1, n_groups))
    allocate (backend%dud_send_s_dev(SZ, 1, n_groups))
    allocate (backend%dud_send_e_dev(SZ, 1, n_groups))
    allocate (backend%dud_recv_s_dev(SZ, 1, n_groups))
    allocate (backend%dud_recv_e_dev(SZ, 1, n_groups))
    allocate (backend%d2u_send_s_dev(SZ, 1, n_groups))
    allocate (backend%d2u_send_e_dev(SZ, 1, n_groups))
    allocate (backend%d2u_recv_s_dev(SZ, 1, n_groups))
    allocate (backend%d2u_recv_e_dev(SZ, 1, n_groups))

  end function init

  subroutine alloc_cuda_tdsops( &
    self, tdsops, n_tds, delta, operation, scheme, bc_start, bc_end, &
    stretch, stretch_correct, n_halo, from_to, sym, c_nu, nu0_nu, &
    filter_alpha &
    )
    implicit none

    class(cuda_backend_t) :: self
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

    allocate (cuda_tdsops_t :: tdsops)

    select type (tdsops)
    type is (cuda_tdsops_t)
      tdsops = cuda_tdsops_t(n_tds, delta, operation, scheme, bc_start, &
                             bc_end, stretch, stretch_correct, n_halo, &
                             from_to, sym, c_nu, nu0_nu, filter_alpha)
    end select

  end subroutine alloc_cuda_tdsops

  subroutine sync_cuda(self)
    implicit none

    class(cuda_backend_t) :: self
    integer :: ierr

    ierr = cudaDeviceSynchronize()
    call check_cuda(ierr, 'cudaDeviceSynchronize')

  end subroutine sync_cuda

  logical function supports_device_field_export_cuda(self, f)
    implicit none

    class(cuda_backend_t), intent(in) :: self
    class(field_t), intent(in) :: f

    select type (f)
    type is (cuda_field_t)
      supports_device_field_export_cuda = .true.
    class default
      supports_device_field_export_cuda = .false.
    end select

  end function supports_device_field_export_cuda

  subroutine export_field_to_device_cuda(self, buffer, f, dims, to_sp)
    !! DIR_X fields are reordered and unpadded by a single kernel. DIR_C
    !! fields are unpadded directly, and DIR_Y/DIR_Z fields are reordered
    !! to DIR_C first. Precision conversion happens in the same kernel.
    implicit none

    class(cuda_backend_t) :: self
    type(c_ptr), intent(in) :: buffer
    class(field_t), intent(in) :: f
    integer, intent(in) :: dims(3)
    logical, intent(in) :: to_sp

    real(dp), device, pointer, dimension(:, :, :) :: f_d, out_dp
    real(sp), device, pointer, dimension(:, :, :) :: out_sp
    class(field_t), pointer :: f_c
    type(dim3) :: blocks, threads
    integer :: dims_padded(3), ierr

    dims_padded = self%allocator%get_padded_dims(DIR_C)
    if (any(dims < 1) .or. any(dims > dims_padded)) then
      call abort_run("export_field_to_device: dims exceed the field extent")
    end if

    if (to_sp) then
      call c_f_pointer(c_devptr(buffer), out_sp, dims)
    else
      call c_f_pointer(c_devptr(buffer), out_dp, dims)
    end if

    f_c => null()
    if (f%dir == DIR_X) then
      call resolve_field_t(f_d, f)
      blocks = dim3((dims(1) + SZ - 1)/SZ, (dims(2) + SZ - 1)/SZ, dims(3))
      ! The kernels stride over the SZ x SZ tile by blockDim, so a short
      ! block is enough; 32 x 32 exceeds the register budget per block.
      threads = dim3(TB, TB_PACK_Y, 1)
      if (to_sp) then
        call pack_x2c_sp<<<blocks, threads>>>(out_sp, f_d, dims(1), & !&
                                              dims(2), dims_padded(3))
      else
        call pack_x2c_dp<<<blocks, threads>>>(out_dp, f_d, dims(1), & !&
                                              dims(2), dims_padded(3))
      end if
    else
      if (f%dir == DIR_C) then
        call resolve_field_t(f_d, f)
      else
        f_c => self%allocator%get_block(DIR_C)
        call self%reorder(f_c, f, get_rdr_from_dirs(f%dir, DIR_C))
        call resolve_field_t(f_d, f_c)
      end if

      blocks = dim3((dims(1) + SZ - 1)/SZ, dims(2), dims(3))
      threads = dim3(SZ, 1, 1)
      if (to_sp) then
        call pack_c_sp<<<blocks, threads>>>(out_sp, f_d, dims(1), dims(2)) !&
      else
        call pack_c_dp<<<blocks, threads>>>(out_dp, f_d, dims(1), dims(2)) !&
      end if
    end if

    ierr = cudaGetLastError()
    call check_cuda(ierr, "export_field_to_device: kernel launch")

    ! Complete the pack before a consumer on another stream reads it.
    ierr = cudaStreamSynchronize(cudaforGetDefaultStream())
    call check_cuda(ierr, "export_field_to_device: stream synchronisation")

    if (associated(f_c)) call self%allocator%release_block(f_c)

  end subroutine export_field_to_device_cuda

  subroutine get_device_bw_info_cuda(self, mem_clock_rt, mem_bus_width, &
                                     available)
    implicit none

    class(cuda_backend_t) :: self
    integer, intent(out) :: mem_clock_rt
    integer, intent(out) :: mem_bus_width
    logical, intent(out) :: available
    integer :: ierr, devnum

    ierr = cudaGetDevice(devnum)
    ierr = cudaDeviceGetAttribute(mem_clock_rt, cudaDevAttrMemoryClockRate, &
                                  devnum)
    ierr = cudaDeviceGetAttribute(mem_bus_width, &
                                  cudaDevAttrGlobalMemoryBusWidth, devnum)
    available = .true.

  end subroutine get_device_bw_info_cuda

  subroutine transeq_x_cuda(self, du, dv, dw, u, v, w, nu, dirps)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: du, dv, dw
    class(field_t), intent(in) :: u, v, w
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps

    call self%transeq_cuda_dist(du, dv, dw, u, v, w, nu, dirps, &
                                self%xblocks, self%xthreads)

  end subroutine transeq_x_cuda

  subroutine transeq_y_cuda(self, du, dv, dw, u, v, w, nu, dirps)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: du, dv, dw
    class(field_t), intent(in) :: u, v, w
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps

    ! u, v, w is reordered so that we pass v, u, w
    call self%transeq_cuda_dist(dv, du, dw, v, u, w, nu, dirps, &
                                self%yblocks, self%ythreads)

  end subroutine transeq_y_cuda

  subroutine transeq_z_cuda(self, du, dv, dw, u, v, w, nu, dirps)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: du, dv, dw
    class(field_t), intent(in) :: u, v, w
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps

    ! u, v, w is reordered so that we pass w, u, v
    call self%transeq_cuda_dist(dw, du, dv, w, u, v, nu, dirps, &
                                self%zblocks, self%zthreads)

  end subroutine transeq_z_cuda

  subroutine transeq_halo_cuda(self, f, comp, dirps)
    !! Halo exchange of one velocity component, see transeq_halo_base.
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(in) :: f
    integer, intent(in) :: comp
    type(dirps_t), intent(in) :: dirps

    integer :: n, n_groups, dir
    real(dp), device, pointer, dimension(:, :, :) :: f_dev

    call resolve_field_t(f_dev, f)

    dir = dirps%dir
    n_groups = self%allocator%get_n_groups(dir)
    n = self%mesh%get_n(dir, VERT)

    select case (transeq_slot(comp, dir))
    case (1)
      call exchange_halo_buffers(self, f_dev, n, n_groups, dir, &
                                 self%u_send_s_dev, self%u_send_e_dev, &
                                 self%u_recv_s_dev, self%u_recv_e_dev)
    case (2)
      call exchange_halo_buffers(self, f_dev, n, n_groups, dir, &
                                 self%v_send_s_dev, self%v_send_e_dev, &
                                 self%v_recv_s_dev, self%v_recv_e_dev)
    case (3)
      call exchange_halo_buffers(self, f_dev, n, n_groups, dir, &
                                 self%w_send_s_dev, self%w_send_e_dev, &
                                 self%w_recv_s_dev, self%w_recv_e_dev)
    end select

  end subroutine transeq_halo_cuda

  subroutine exchange_halo_buffers(self, f_dev, n, n_groups, dir, &
                                   send_s, send_e, recv_s, recv_e)
    !! Copies the halo planes of one field into its send buffers and
    !! exchanges them with the neighbouring ranks.
    implicit none

    class(cuda_backend_t) :: self
    real(dp), device, dimension(:, :, :), intent(in) :: f_dev
    integer, intent(in) :: n, n_groups, dir
    real(dp), device, dimension(:, :, :), intent(inout) :: send_s, send_e, &
                                                           recv_s, recv_e

    call copy_into_buffers(send_s, send_e, f_dev, n)
    call sendrecv_fields(recv_s, recv_e, send_s, send_e, &
                         SZ*self%n_halo*n_groups, &
                         self%mesh%par%nproc_dir(dir), &
                         self%mesh%par%pprev(dir), &
                         self%mesh%par%pnext(dir))

  end subroutine exchange_halo_buffers

  subroutine transeq_component_cuda(self, df, f, conv, comp, nu, dirps)
    !! One velocity component of the transport equation, see
    !! transeq_component_base.
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: df
    class(field_t), intent(in) :: f, conv
    integer, intent(in) :: comp
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps

    real(dp), device, pointer, dimension(:, :, :) :: f_dev, conv_dev, df_dev
    type(cuda_tdsops_t), pointer :: der1st, der1st_sym, der2nd, der2nd_sym
    type(dim3) :: blocks, threads

    call resolve_field_t(f_dev, f)
    call resolve_field_t(conv_dev, conv)
    call resolve_field_t(df_dev, df)

    select type (tdsops => dirps%der1st)
    type is (cuda_tdsops_t); der1st => tdsops
    end select
    select type (tdsops => dirps%der1st_sym)
    type is (cuda_tdsops_t); der1st_sym => tdsops
    end select
    select type (tdsops => dirps%der2nd)
    type is (cuda_tdsops_t); der2nd => tdsops
    end select
    select type (tdsops => dirps%der2nd_sym)
    type is (cuda_tdsops_t); der2nd_sym => tdsops
    end select

    select case (dirps%dir)
    case (DIR_X)
      blocks = self%xblocks; threads = self%xthreads
    case (DIR_Y)
      blocks = self%yblocks; threads = self%ythreads
    case (DIR_Z)
      blocks = self%zblocks; threads = self%zthreads
    end select

    select case (transeq_slot(comp, dirps%dir))
    case (1)
      call transeq_dist_component(self, df_dev, f_dev, conv_dev, nu, &
                                  self%u_recv_s_dev, self%u_recv_e_dev, &
                                  self%u_recv_s_dev, self%u_recv_e_dev, &
                                  der1st, der1st_sym, der2nd, dirps%dir, &
                                  blocks, threads)
    case (2)
      call transeq_dist_component(self, df_dev, f_dev, conv_dev, nu, &
                                  self%v_recv_s_dev, self%v_recv_e_dev, &
                                  self%u_recv_s_dev, self%u_recv_e_dev, &
                                  der1st_sym, der1st, der2nd_sym, dirps%dir, &
                                  blocks, threads)
    case (3)
      call transeq_dist_component(self, df_dev, f_dev, conv_dev, nu, &
                                  self%w_recv_s_dev, self%w_recv_e_dev, &
                                  self%u_recv_s_dev, self%u_recv_e_dev, &
                                  der1st_sym, der1st, der2nd_sym, dirps%dir, &
                                  blocks, threads)
    end select

    call df%set_data_loc(f%data_loc)

  end subroutine transeq_component_cuda

  subroutine transeq_species_cuda(self, dspec, uvw, spec, nu, dirps, sync)
    !! Compute the convection and diffusion for the given field
    !! in the given direction.
    !! Halo exchange for the given field is necessary
    !! When sync is true, halo exchange of momentum is necessary
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: dspec
    class(field_t), intent(in) :: uvw, spec
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps
    logical, intent(in) :: sync

    integer :: n_groups
    type(cuda_tdsops_t), pointer :: der1st, der1st_sym, der2nd, der2nd_sym
    real(dp), device, pointer, dimension(:, :, :) :: u_dev, spec_dev, dspec_dev

    call resolve_field_t(u_dev, uvw)
    call resolve_field_t(spec_dev, spec)
    call resolve_field_t(dspec_dev, dspec)

    select type (tdsops => dirps%der1st)
    type is (cuda_tdsops_t); der1st => tdsops
    end select
    select type (tdsops => dirps%der1st_sym)
    type is (cuda_tdsops_t); der1st_sym => tdsops
    end select
    select type (tdsops => dirps%der2nd)
    type is (cuda_tdsops_t); der2nd => tdsops
    end select
    select type (tdsops => dirps%der2nd_sym)
    type is (cuda_tdsops_t); der2nd_sym => tdsops
    end select

    n_groups = self%allocator%get_n_groups(dirps%dir)

    ! Halo exchange for momentum if needed
    if (sync) then
      call copy_into_buffers(self%u_send_s_dev, self%u_send_e_dev, &
                             u_dev, self%mesh%get_n(dirps%dir, VERT))
      call sendrecv_fields(self%u_recv_s_dev, self%u_recv_e_dev, &
                           self%u_send_s_dev, self%u_send_e_dev, &
                           SZ*self%n_halo*n_groups, &
                           self%mesh%par%nproc_dir(dirps%dir), &
                           self%mesh%par%pprev(dirps%dir), &
                           self%mesh%par%pnext(dirps%dir))
    end if

    ! Copy halo data into buffer arrays
    call copy_into_buffers(self%v_send_s_dev, self%v_send_e_dev, &
                           spec_dev, self%mesh%get_n(dirps%dir, VERT))

    ! halo exchange
    call sendrecv_fields(self%v_recv_s_dev, self%v_recv_e_dev, &
                         self%v_send_s_dev, self%v_send_e_dev, &
                         SZ*self%n_halo*n_groups, &
                         self%mesh%par%nproc_dir(dirps%dir), &
                         self%mesh%par%pprev(dirps%dir), &
                         self%mesh%par%pnext(dirps%dir))

    call transeq_dist_component(self, dspec_dev, spec_dev, u_dev, nu, &
                                self%v_recv_s_dev, self%v_recv_e_dev, &
                                self%u_recv_s_dev, self%u_recv_e_dev, &
                                der1st, der1st_sym, der2nd, dirps%dir, &
                                self%xblocks, self%xthreads)

    call dspec%set_data_loc(spec%data_loc)

  end subroutine transeq_species_cuda

  subroutine transeq_cuda_dist(self, du, dv, dw, u, v, w, nu, dirps, &
                               blocks, threads)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: du, dv, dw
    class(field_t), intent(in) :: u, v, w
    real(dp), intent(in) :: nu
    type(dirps_t), intent(in) :: dirps
    type(dim3), intent(in) :: blocks, threads

    real(dp), device, pointer, dimension(:, :, :) :: u_dev, v_dev, w_dev, &
                                                     du_dev, dv_dev, dw_dev

    type(cuda_tdsops_t), pointer :: der1st, der1st_sym, der2nd, der2nd_sym

    call resolve_field_t(u_dev, u)
    call resolve_field_t(v_dev, v)
    call resolve_field_t(w_dev, w)

    call resolve_field_t(du_dev, du)
    call resolve_field_t(dv_dev, dv)
    call resolve_field_t(dw_dev, dw)

    select type (tdsops => dirps%der1st)
    type is (cuda_tdsops_t); der1st => tdsops
    end select
    select type (tdsops => dirps%der1st_sym)
    type is (cuda_tdsops_t); der1st_sym => tdsops
    end select
    select type (tdsops => dirps%der2nd)
    type is (cuda_tdsops_t); der2nd => tdsops
    end select
    select type (tdsops => dirps%der2nd_sym)
    type is (cuda_tdsops_t); der2nd_sym => tdsops
    end select

    call transeq_halo_exchange(self, u_dev, v_dev, w_dev, dirps%dir)

    call transeq_dist_component(self, du_dev, u_dev, u_dev, nu, &
                                self%u_recv_s_dev, self%u_recv_e_dev, &
                                self%u_recv_s_dev, self%u_recv_e_dev, &
                                der1st, der1st_sym, der2nd, dirps%dir, &
                                blocks, threads)
    call transeq_dist_component(self, dv_dev, v_dev, u_dev, nu, &
                                self%v_recv_s_dev, self%v_recv_e_dev, &
                                self%u_recv_s_dev, self%u_recv_e_dev, &
                                der1st_sym, der1st, der2nd_sym, dirps%dir, &
                                blocks, threads)
    call transeq_dist_component(self, dw_dev, w_dev, u_dev, nu, &
                                self%w_recv_s_dev, self%w_recv_e_dev, &
                                self%u_recv_s_dev, self%u_recv_e_dev, &
                                der1st_sym, der1st, der2nd_sym, dirps%dir, &
                                blocks, threads)

    call du%set_data_loc(u%data_loc)
    call dv%set_data_loc(v%data_loc)
    call dw%set_data_loc(w%data_loc)

  end subroutine transeq_cuda_dist

  subroutine transeq_halo_exchange(self, u_dev, v_dev, w_dev, dir)
    class(cuda_backend_t) :: self
    real(dp), device, dimension(:, :, :), intent(in) :: u_dev, v_dev, w_dev
    integer, intent(in) :: dir
    integer :: n, nproc_dir, pprev, pnext
    integer :: n_groups

    n_groups = self%allocator%get_n_groups(dir)
    n = self%mesh%get_n(dir, VERT)
    nproc_dir = self%mesh%par%nproc_dir(dir)
    pprev = self%mesh%par%pprev(dir)
    pnext = self%mesh%par%pnext(dir)

    ! Copy halo data into buffer arrays
    call copy_into_buffers(self%u_send_s_dev, self%u_send_e_dev, u_dev, n)
    call copy_into_buffers(self%v_send_s_dev, self%v_send_e_dev, v_dev, n)
    call copy_into_buffers(self%w_send_s_dev, self%w_send_e_dev, w_dev, n)

    ! halo exchange
    call sendrecv_3fields( &
      self%u_recv_s_dev, self%u_recv_e_dev, &
      self%v_recv_s_dev, self%v_recv_e_dev, &
      self%w_recv_s_dev, self%w_recv_e_dev, &
      self%u_send_s_dev, self%u_send_e_dev, &
      self%v_send_s_dev, self%v_send_e_dev, &
      self%w_send_s_dev, self%w_send_e_dev, &
      SZ*self%n_halo*n_groups, nproc_dir, pprev, pnext)

  end subroutine transeq_halo_exchange

  subroutine transeq_dist_component(self, rhs_du_dev, u_dev, conv_dev, nu, &
                                    u_recv_s_dev, u_recv_e_dev, &
                                    conv_recv_s_dev, conv_recv_e_dev, &
                                    tdsops_du, tdsops_dud, tdsops_d2u, &
                                    dir, blocks, threads)
    !! Computes RHS_x^u following:
    !!
    !! rhs_x^u = -0.5*(conv*du/dx + d(u*conv)/dx) + nu*d2u/dx2
    class(cuda_backend_t) :: self
    !> The result field, it is also used as temporary storage
    real(dp), device, dimension(:, :, :), intent(out) :: rhs_du_dev
    real(dp), device, dimension(:, :, :), intent(in) :: u_dev, conv_dev
    real(dp), intent(in) :: nu
    real(dp), device, dimension(:, :, :), intent(in) :: &
      u_recv_s_dev, u_recv_e_dev, &
      conv_recv_s_dev, conv_recv_e_dev
    class(cuda_tdsops_t), intent(in) :: tdsops_du, tdsops_dud, tdsops_d2u
    integer, intent(in) :: dir
    type(dim3), intent(in) :: blocks, threads

    class(field_t), pointer :: dud, d2u

    real(dp), device, pointer, dimension(:, :, :) :: dud_dev, d2u_dev

    ! Get some fields for storing the intermediate results
    dud => self%allocator%get_block(dir)
    d2u => self%allocator%get_block(dir)

    call resolve_field_t(dud_dev, dud)
    call resolve_field_t(d2u_dev, d2u)

    call exec_dist_transeq_3fused( &
      rhs_du_dev, &
      u_dev, u_recv_s_dev, u_recv_e_dev, &
      conv_dev, conv_recv_s_dev, conv_recv_e_dev, &
      dud_dev, d2u_dev, &
      self%du_send_s_dev, self%du_send_e_dev, &
      self%du_recv_s_dev, self%du_recv_e_dev, &
      self%dud_send_s_dev, self%dud_send_e_dev, &
      self%dud_recv_s_dev, self%dud_recv_e_dev, &
      self%d2u_send_s_dev, self%d2u_send_e_dev, &
      self%d2u_recv_s_dev, self%d2u_recv_e_dev, &
      tdsops_du, tdsops_dud, tdsops_d2u, nu, &
      self%mesh%par%nproc_dir(dir), self%mesh%par%pprev(dir), &
      self%mesh%par%pnext(dir), blocks, threads &
      )

    ! Release temporary blocks
    call self%allocator%release_block(dud)
    call self%allocator%release_block(d2u)

  end subroutine transeq_dist_component

  subroutine transeq_cuda_thom(self, du, dv, dw, u, v, w, dirps)
      !! Thomas algorithm implementation. So much more easier than the
      !! distributed algorithm. It is intended to work only on a single rank
      !! so there is no MPI communication.
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: du, dv, dw
    class(field_t), intent(in) :: u, v, w
    type(dirps_t), intent(in) :: dirps

  end subroutine transeq_cuda_thom

  subroutine tds_solve_cuda(self, du, u, tdsops)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: du
    class(field_t), intent(in) :: u
    class(tdsops_t), intent(in) :: tdsops

    type(dim3) :: blocks, threads

    ! Thomas is exact along an undecomposed line (see tdsops%prefer_thomas)
    if (tdsops%prefer_thomas) then
      call self%thom_solve(du, u, tdsops)
      return
    end if

    ! Check if direction matches for both in/out fields and dirps
    if (u%dir /= du%dir) then
      call abort_run('DIR mismatch between fields in tds_solve.')
    end if

    blocks = dim3(self%allocator%get_n_groups(u%dir), 1, 1)
    threads = dim3(SZ, 1, 1)

    if (u%data_loc /= NULL_LOC) then
      call du%set_data_loc(move_data_loc(u%data_loc, u%dir, tdsops%move))
    end if

    call tds_solve_dist(self, du, u, tdsops, blocks, threads)

  end subroutine tds_solve_cuda

  subroutine stretch_correct_add_cuda(self, d2u, du, tdsops)
    !! [[m_base_backend(module):stretch_correct_add(subroutine)]]
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: d2u
    class(field_t), intent(in) :: du
    class(tdsops_t), intent(in) :: tdsops

    real(dp), device, pointer, dimension(:, :, :) :: d2u_d, du_d
    type(dim3) :: blocks, threads

    call resolve_field_t(d2u_d, d2u)
    call resolve_field_t(du_d, du)

    blocks = dim3(self%allocator%get_n_groups(d2u%dir), 1, 1)
    threads = dim3(SZ, 1, 1)

    select type (tdsops)
    type is (cuda_tdsops_t)
      call stretch_correct_add<<<blocks, threads>>>( &
        d2u_d, du_d, tdsops%stretch_correct_dev, tdsops%n_tds) !&
    class default
      call abort_run('Expected cuda_tdsops_t in stretch_correct_add_cuda.')
    end select

  end subroutine stretch_correct_add_cuda

  subroutine thom_solve_cuda(self, du, u, tdsops)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: du
    class(field_t), intent(in) :: u
    class(tdsops_t), intent(in) :: tdsops

    real(dp), device, pointer, dimension(:, :, :) :: du_dev, u_dev
    type(cuda_tdsops_t), pointer :: tdsops_dev
    type(dim3) :: blocks, threads

    if (u%dir /= du%dir) then
      call abort_run('DIR mismatch between fields in thom_solve.')
    end if

    blocks = dim3(self%allocator%get_n_groups(u%dir), 1, 1)
    threads = dim3(SZ, 1, 1)

    if (u%data_loc /= NULL_LOC) then
      call du%set_data_loc(move_data_loc(u%data_loc, u%dir, tdsops%move))
    end if

    call resolve_field_t(du_dev, du)
    call resolve_field_t(u_dev, u)

    select type (tdsops)
    type is (cuda_tdsops_t)
      tdsops_dev => tdsops
    class default
      call abort_run('Expected cuda_tdsops_t in thom_solve_cuda.')
    end select

    call exec_thom_tds_compact(du_dev, u_dev, tdsops_dev, blocks, threads)

  end subroutine thom_solve_cuda

  subroutine tds_solve_dist(self, du, u, tdsops, blocks, threads)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: du
    class(field_t), intent(in) :: u
    class(tdsops_t), intent(in) :: tdsops
    type(dim3), intent(in) :: blocks, threads

    real(dp), device, pointer, dimension(:, :, :) :: du_dev, u_dev

    type(cuda_tdsops_t), pointer :: tdsops_dev

    integer :: n_groups, dir

    dir = u%dir
    n_groups = self%allocator%get_n_groups(u%dir)

    call resolve_field_t(du_dev, du)
    call resolve_field_t(u_dev, u)

    select type (tdsops)
    type is (cuda_tdsops_t); tdsops_dev => tdsops
    end select

    call copy_into_buffers(self%u_send_s_dev, self%u_send_e_dev, u_dev, &
                           tdsops_dev%n_tds)

    call sendrecv_fields(self%u_recv_s_dev, self%u_recv_e_dev, &
                         self%u_send_s_dev, self%u_send_e_dev, &
                         SZ*self%n_halo*n_groups, &
                         self%mesh%par%nproc_dir(dir), &
                         self%mesh%par%pprev(dir), &
                         self%mesh%par%pnext(dir))

    call exec_dist_tds_compact( &
      du_dev, u_dev, &
      self%u_recv_s_dev, self%u_recv_e_dev, &
      self%du_send_s_dev, self%du_send_e_dev, &
      self%du_recv_s_dev, self%du_recv_e_dev, &
      tdsops_dev, self%mesh%par, dir, blocks, threads &
      )

  end subroutine tds_solve_dist

  subroutine reorder_cuda(self, u_o, u_i, direction)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: u_o
    class(field_t), intent(in) :: u_i
    integer, intent(in) :: direction

    real(dp), device, pointer, dimension(:, :, :) :: u_o_d, u_i_d, u_temp_d
    class(field_t), pointer :: u_temp
    type(dim3) :: blocks, threads
    integer :: nx_padded, ny_padded, nz_padded, nx_real, ny_real
    integer, dimension(3) :: dims_padded, dims

    call resolve_field_t(u_o_d, u_o)
    call resolve_field_t(u_i_d, u_i)

    dims_padded = self%allocator%get_padded_dims(DIR_C)
    ! Unpadded extents: the kernels write zero to the x/y padding (#519)
    dims = self%mesh%get_dims(VERT)
    nx_real = dims(1)
    ny_real = dims(2)
    nx_padded = dims_padded(1)
    ny_padded = dims_padded(2)
    nz_padded = dims_padded(3)

    select case (direction)
    case (RDR_X2Y)
      blocks = dim3(nx_padded/SZ, nz_padded, ny_padded/SZ)
      call launch_tiled(RDR_X2Y, u_o_d, u_i_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)
    case (RDR_X2Z)
      blocks = dim3(nx_padded, ny_padded/SZ, 1)
      threads = dim3(SZ, 1, 1)
      call reorder_x2z<<<blocks, threads>>>(u_o_d, u_i_d, nz_padded, & !&
                                            nx_real, ny_real)
    case (RDR_Y2X)
      blocks = dim3(nx_padded/SZ, ny_padded/SZ, nz_padded)
      call launch_tiled(RDR_Y2X, u_o_d, u_i_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)
    case (RDR_Y2Z)
      blocks = dim3(nx_padded/SZ, ny_padded/SZ, nz_padded)
      call launch_tiled(RDR_Y2Z, u_o_d, u_i_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)
    case (RDR_Z2X)
      blocks = dim3(nx_padded, ny_padded/SZ, 1)
      threads = dim3(SZ, 1, 1)
      call reorder_z2x<<<blocks, threads>>>(u_o_d, u_i_d, nz_padded, & !&
                                            nx_real, ny_real)
    case (RDR_Z2Y)
      blocks = dim3(nx_padded/SZ, ny_padded/SZ, nz_padded)
      call launch_tiled(RDR_Z2Y, u_o_d, u_i_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)
    case (RDR_C2X)
      blocks = dim3(nx_padded/SZ, ny_padded/SZ, nz_padded)
      call launch_tiled(RDR_C2X, u_o_d, u_i_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)
    case (RDR_C2Y)
      ! First reorder from C to X, then from X to Y
      u_temp => self%allocator%get_block(DIR_X)
      call resolve_field_t(u_temp_d, u_temp)

      blocks = dim3(nx_padded/SZ, ny_padded/SZ, nz_padded)
      call launch_tiled(RDR_C2X, u_temp_d, u_i_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)

      blocks = dim3(nx_padded/SZ, nz_padded, ny_padded/SZ)
      call launch_tiled(RDR_X2Y, u_o_d, u_temp_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)

      call self%allocator%release_block(u_temp)
    case (RDR_C2Z)
      ! First reorder from C to X, then from X to Z
      u_temp => self%allocator%get_block(DIR_X)
      call resolve_field_t(u_temp_d, u_temp)

      blocks = dim3(nx_padded/SZ, ny_padded/SZ, nz_padded)
      call launch_tiled(RDR_C2X, u_temp_d, u_i_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)

      blocks = dim3(nx_padded, ny_padded/SZ, 1)
      threads = dim3(SZ, 1, 1)
      call reorder_x2z<<<blocks, threads>>>(u_o_d, u_temp_d, nz_padded, & !&
                                            nx_real, ny_real)

      call self%allocator%release_block(u_temp)
    case (RDR_X2C)
      blocks = dim3(nx_padded/SZ, ny_padded/SZ, nz_padded)
      call launch_tiled(RDR_X2C, u_o_d, u_i_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)
    case (RDR_Y2C)
      ! First reorder from Y to X, then from X to C
      u_temp => self%allocator%get_block(DIR_X)
      call resolve_field_t(u_temp_d, u_temp)

      blocks = dim3(nx_padded/SZ, ny_padded/SZ, nz_padded)
      call launch_tiled(RDR_Y2X, u_temp_d, u_i_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)

      call launch_tiled(RDR_X2C, u_o_d, u_temp_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)

      call self%allocator%release_block(u_temp)
    case (RDR_Z2C)
      ! First reorder from Z to X, then from X to C
      u_temp => self%allocator%get_block(DIR_X)
      call resolve_field_t(u_temp_d, u_temp)

      blocks = dim3(nx_padded, ny_padded/SZ, 1)
      threads = dim3(SZ, 1, 1)
      call reorder_z2x<<<blocks, threads>>>(u_temp_d, u_i_d, nz_padded, & !&
                                            nx_real, ny_real)

      blocks = dim3(nx_padded/SZ, ny_padded/SZ, nz_padded)
      call launch_tiled(RDR_X2C, u_o_d, u_temp_d, blocks, nx_padded, &
                        nz_padded, nx_real, ny_real)

      call self%allocator%release_block(u_temp)
    case default
      call abort_run('Reorder direction is undefined.')
    end select

    ! reorder keeps the data_loc the same
    call u_o%set_data_loc(u_i%data_loc)

  end subroutine reorder_cuda

  subroutine sum_yintox_cuda(self, u, u_y)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: u
    class(field_t), intent(in) :: u_y

    real(dp), device, pointer, dimension(:, :, :) :: u_d, u_y_d
    type(dim3) :: blocks
    integer, dimension(3) :: dims_padded, dims
    integer :: nx_real, ny_real

    call resolve_field_t(u_d, u)
    call resolve_field_t(u_y_d, u_y)

    dims_padded = self%allocator%get_padded_dims(DIR_C)
    dims = self%mesh%get_dims(VERT)
    nx_real = dims(1)
    ny_real = dims(2)

    blocks = dim3(dims_padded(1)/SZ, dims_padded(2)/SZ, dims_padded(3))
    call launch_tiled(RDR_Y2X, u_d, u_y_d, blocks, dims_padded(1), &
                      dims_padded(3), nx_real, ny_real, accumulate=.true.)

  end subroutine sum_yintox_cuda

  subroutine sum_zintox_cuda(self, u, u_z)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: u
    class(field_t), intent(in) :: u_z

    real(dp), device, pointer, dimension(:, :, :) :: u_d, u_z_d
    type(dim3) :: blocks, threads
    integer, dimension(3) :: dims_padded, dims
    integer :: nx_real, ny_real

    call resolve_field_t(u_d, u)
    call resolve_field_t(u_z_d, u_z)

    dims_padded = self%allocator%get_padded_dims(DIR_C)
    dims = self%mesh%get_dims(VERT)
    nx_real = dims(1)
    ny_real = dims(2)

    blocks = dim3(dims_padded(1), dims_padded(2)/SZ, 1)
    threads = dim3(SZ, 1, 1)
    call sum_zintox<<<blocks, threads>>>(u_d, u_z_d, dims_padded(3), & !&
                                         nx_real, ny_real)

  end subroutine sum_zintox_cuda

  subroutine launch_tiled(rdr, u_o_d, u_i_d, blocks, nx_padded, nz_padded, &
                          nx_real, ny_real, accumulate)
    !! Launches the tiled kernel for reorder rdr (with accumulate, rdr must
    !! be RDR_Y2X and the kernel is sum_yintox) over the grid `blocks`.
    !! The tiles clear of the x/y padding run the plain kernel; only the
    !! last tile column in x and the last tile row in y, which hold the
    !! padding, run its _edge variant, which writes zero to the padding
    !! (#519). Testing for the padding inside the plain kernel slowed every
    !! tile down by up to 10%, even with the test outside the stores.
    integer, intent(in) :: rdr
    real(dp), device, dimension(:, :, :), intent(inout) :: u_o_d
    real(dp), device, dimension(:, :, :), intent(in) :: u_i_d
    type(dim3), intent(in) :: blocks
    integer, intent(in) :: nx_padded, nz_padded, nx_real, ny_real
    logical, optional, intent(in) :: accumulate

    integer :: grid(3), g(3), off(3), iy, nx_in, ny_in
    logical :: acc

    acc = .false.
    if (present(accumulate)) acc = accumulate

    ! The x tile index is the grid's x; the y tile index its y, or its z
    ! for reorder_x2y, which runs (x tiles, z, y tiles).
    grid = [blocks%x, blocks%y, blocks%z]
    iy = 2
    if (rdr == RDR_X2Y) iy = 3
    nx_in = nx_real/SZ ! tiles with no x padding
    ny_in = ny_real/SZ ! tiles with no y padding

    g = grid; g(1) = nx_in; g(iy) = ny_in
    if (all(g > 0)) call launch_tile_kernel(rdr, acc, .false., g, [0, 0, 0], &
                                            u_o_d, u_i_d, nx_padded, &
                                            nz_padded, nx_real, ny_real)
    if (nx_in < grid(1)) then ! last tile column, every y tile
      g = grid; g(1) = grid(1) - nx_in
      off = 0; off(1) = nx_in
      call launch_tile_kernel(rdr, acc, .true., g, off, u_o_d, u_i_d, &
                              nx_padded, nz_padded, nx_real, ny_real)
    end if
    if (ny_in < grid(iy) .and. nx_in > 0) then ! last tile row, less corner
      g = grid; g(1) = nx_in; g(iy) = grid(iy) - ny_in
      off = 0; off(iy) = ny_in
      call launch_tile_kernel(rdr, acc, .true., g, off, u_o_d, u_i_d, &
                              nx_padded, nz_padded, nx_real, ny_real)
    end if

  end subroutine launch_tiled

  subroutine launch_tile_kernel(rdr, acc, edge, g, off, u_o_d, u_i_d, &
                                nx_padded, nz_padded, nx_real, ny_real)
    !! Launches one tiled kernel, or its _edge variant, on the grid g
    integer, intent(in) :: rdr, g(3), off(3)
    logical, intent(in) :: acc, edge
    real(dp), device, dimension(:, :, :), intent(inout) :: u_o_d
    real(dp), device, dimension(:, :, :), intent(in) :: u_i_d
    integer, intent(in) :: nx_padded, nz_padded, nx_real, ny_real

    type(dim3) :: blocks, threads

    blocks = dim3(g(1), g(2), g(3))
    threads = dim3(TB, TB, 1)

    if (acc) then
      if (edge) then
        call sum_yintox_edge<<<blocks, threads>>>( & !&
          u_o_d, u_i_d, nz_padded, nx_real, ny_real, off(1), off(2), off(3))
      else
        call sum_yintox<<<blocks, threads>>>(u_o_d, u_i_d, nz_padded) !&
      end if
      return
    end if

    select case (rdr)
    case (RDR_C2X)
      if (edge) then
        call reorder_c2x_edge<<<blocks, threads>>>( & !&
          u_o_d, u_i_d, nz_padded, nx_real, ny_real, off(1), off(2), off(3))
      else
        call reorder_c2x<<<blocks, threads>>>(u_o_d, u_i_d, nz_padded) !&
      end if
    case (RDR_X2C)
      if (edge) then
        call reorder_x2c_edge<<<blocks, threads>>>( & !&
          u_o_d, u_i_d, nz_padded, nx_real, ny_real, off(1), off(2), off(3))
      else
        call reorder_x2c<<<blocks, threads>>>(u_o_d, u_i_d, nz_padded) !&
      end if
    case (RDR_X2Y)
      if (edge) then
        call reorder_x2y_edge<<<blocks, threads>>>( & !&
          u_o_d, u_i_d, nz_padded, nx_real, ny_real, off(1), off(2), off(3))
      else
        call reorder_x2y<<<blocks, threads>>>(u_o_d, u_i_d, nz_padded) !&
      end if
    case (RDR_Y2X)
      if (edge) then
        call reorder_y2x_edge<<<blocks, threads>>>( & !&
          u_o_d, u_i_d, nz_padded, nx_real, ny_real, off(1), off(2), off(3))
      else
        call reorder_y2x<<<blocks, threads>>>(u_o_d, u_i_d, nz_padded) !&
      end if
    case (RDR_Y2Z)
      if (edge) then
        call reorder_y2z_edge<<<blocks, threads>>>( & !&
          u_o_d, u_i_d, nx_padded, nz_padded, nx_real, ny_real, &
          off(1), off(2), off(3))
      else
        call reorder_y2z<<<blocks, threads>>>( & !&
          u_o_d, u_i_d, nx_padded, nz_padded)
      end if
    case (RDR_Z2Y)
      if (edge) then
        call reorder_z2y_edge<<<blocks, threads>>>( & !&
          u_o_d, u_i_d, nx_padded, nz_padded, nx_real, ny_real, &
          off(1), off(2), off(3))
      else
        call reorder_z2y<<<blocks, threads>>>( & !&
          u_o_d, u_i_d, nx_padded, nz_padded)
      end if
    case default
      call abort_run('No tiled kernel for this reorder direction.')
    end select

  end subroutine launch_tile_kernel

  subroutine veccopy_cuda(self, dst, src)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: dst
    class(field_t), intent(in) :: src

    real(dp), device, pointer, dimension(:, :, :) :: dst_d, src_d
    type(dim3) :: blocks, threads
    integer :: n

    call resolve_field_t(dst_d, dst)
    call resolve_field_t(src_d, src)

    n = size(src_d, dim=2)
    blocks = dim3(size(src_d, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call copy<<<blocks, threads>>>(n, dst_d, src_d) !&

  end subroutine veccopy_cuda

  subroutine vecadd_cuda(self, a, x, b, y)
    implicit none

    class(cuda_backend_t) :: self
    real(dp), intent(in) :: a
    class(field_t), intent(in) :: x
    real(dp), intent(in) :: b
    class(field_t), intent(inout) :: y

    real(dp), device, pointer, dimension(:, :, :) :: x_d, y_d
    type(dim3) :: blocks, threads
    integer :: nx

    call resolve_field_t(x_d, x)
    call resolve_field_t(y_d, y)

    nx = size(x_d, dim=2)
    blocks = dim3(size(x_d, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call axpby<<<blocks, threads>>>(nx, a, x_d, b, y_d) !&

  end subroutine vecadd_cuda

  subroutine vecmult_cuda(self, y, x)
    !! [[m_base_backend(module):vecmult_base(subroutine)]]
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: y
    class(field_t), intent(in) :: x
    real(dp), device, pointer, dimension(:, :, :) :: x_d, y_d
    type(dim3) :: blocks, threads
    integer :: n

    call resolve_field_t(x_d, x)
    call resolve_field_t(y_d, y)

    n = size(y_d, dim=2)
    blocks = dim3(size(y_d, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call pwmul<<<blocks, threads>>>(y_d, x_d, n) !&

  end subroutine vecmult_cuda

  subroutine compute_vorticity_cuda( &
    self, field_out, dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: field_out
    class(field_t), intent(in) :: dudx, dudy, dudz
    class(field_t), intent(in) :: dvdx, dvdy, dvdz
    class(field_t), intent(in) :: dwdx, dwdy, dwdz

    real(dp), device, pointer, dimension(:, :, :) :: &
      vort_d, dudy_d, dudz_d, dvdx_d, dvdz_d, dwdx_d, dwdy_d
    type(dim3) :: blocks, threads
    integer :: n

    call resolve_field_t(vort_d, field_out)
    call resolve_field_t(dudy_d, dudy)
    call resolve_field_t(dudz_d, dudz)
    call resolve_field_t(dvdx_d, dvdx)
    call resolve_field_t(dvdz_d, dvdz)
    call resolve_field_t(dwdx_d, dwdx)
    call resolve_field_t(dwdy_d, dwdy)

    n = size(vort_d, dim=2)
    blocks = dim3(size(vort_d, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call vorticity_from_gradients<<<blocks, threads>>>( &
      vort_d, dudy_d, dudz_d, dvdx_d, dvdz_d, dwdx_d, dwdy_d, n) !&

  end subroutine compute_vorticity_cuda

  subroutine compute_qcriterion_cuda( &
    self, field_out, dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: field_out
    class(field_t), intent(in) :: dudx, dudy, dudz
    class(field_t), intent(in) :: dvdx, dvdy, dvdz
    class(field_t), intent(in) :: dwdx, dwdy, dwdz

    real(dp), device, pointer, dimension(:, :, :) :: &
      qcrit_d, dudx_d, dudy_d, dudz_d, dvdx_d, dvdy_d, dvdz_d, dwdx_d, &
      dwdy_d, dwdz_d
    type(dim3) :: blocks, threads
    integer :: n

    call resolve_field_t(qcrit_d, field_out)
    call resolve_field_t(dudx_d, dudx)
    call resolve_field_t(dudy_d, dudy)
    call resolve_field_t(dudz_d, dudz)
    call resolve_field_t(dvdx_d, dvdx)
    call resolve_field_t(dvdy_d, dvdy)
    call resolve_field_t(dvdz_d, dvdz)
    call resolve_field_t(dwdx_d, dwdx)
    call resolve_field_t(dwdy_d, dwdy)
    call resolve_field_t(dwdz_d, dwdz)

    n = size(qcrit_d, dim=2)
    blocks = dim3(size(qcrit_d, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call qcriterion_from_gradients<<<blocks, threads>>>( &
      qcrit_d, dudx_d, dudy_d, dudz_d, dvdx_d, dvdy_d, dvdz_d, dwdx_d, &
      dwdy_d, dwdz_d, n) !&

  end subroutine compute_qcriterion_cuda

  subroutine compute_smagorinsky_nut_cuda( &
    self, nut, mixing_length_sq, dudx, dudy, dudz, dvdx, dvdy, dvdz, &
    dwdx, dwdy, dwdz)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: nut
    class(field_t), intent(in) :: mixing_length_sq
    class(field_t), intent(in) :: dudx, dudy, dudz
    class(field_t), intent(in) :: dvdx, dvdy, dvdz
    class(field_t), intent(in) :: dwdx, dwdy, dwdz

    real(dp), device, pointer, dimension(:, :, :) :: &
      nut_d, mixing_length_sq_d, dudx_d, dudy_d, dudz_d, &
      dvdx_d, dvdy_d, dvdz_d, dwdx_d, dwdy_d, dwdz_d
    type(dim3) :: blocks, threads
    integer :: n

    call resolve_field_t(nut_d, nut)
    call resolve_field_t(mixing_length_sq_d, mixing_length_sq)
    call resolve_field_t(dudx_d, dudx)
    call resolve_field_t(dudy_d, dudy)
    call resolve_field_t(dudz_d, dudz)
    call resolve_field_t(dvdx_d, dvdx)
    call resolve_field_t(dvdy_d, dvdy)
    call resolve_field_t(dvdz_d, dvdz)
    call resolve_field_t(dwdx_d, dwdx)
    call resolve_field_t(dwdy_d, dwdy)
    call resolve_field_t(dwdz_d, dwdz)

    n = size(nut_d, dim=2)
    blocks = dim3(size(nut_d, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call smagorinsky_from_gradients<<<blocks, threads>>>( &
      nut_d, mixing_length_sq_d, dudx_d, dudy_d, dudz_d, &
      dvdx_d, dvdy_d, dvdz_d, dwdx_d, dwdy_d, dwdz_d, n) !&

  end subroutine compute_smagorinsky_nut_cuda

  subroutine compute_sgs_stress_cuda( &
    self, stress, nut, gradient_a, gradient_b, scale_a, scale_b)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: stress
    class(field_t), intent(in) :: nut, gradient_a, gradient_b
    real(dp), intent(in) :: scale_a, scale_b

    real(dp), device, pointer, dimension(:, :, :) :: &
      stress_d, nut_d, gradient_a_d, gradient_b_d
    type(dim3) :: blocks, threads
    integer :: n

    call resolve_field_t(stress_d, stress)
    call resolve_field_t(nut_d, nut)
    call resolve_field_t(gradient_a_d, gradient_a)
    call resolve_field_t(gradient_b_d, gradient_b)

    n = size(stress_d, dim=2)
    blocks = dim3(size(stress_d, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call sgs_stress_from_gradients<<<blocks, threads>>>( & !&
      stress_d, nut_d, gradient_a_d, gradient_b_d, &
      scale_a, scale_b, n) !&
  end subroutine compute_sgs_stress_cuda

  real(dp) function scalar_product_cuda(self, x, y) result(s)
    !! [[m_base_backend(module):scalar_product_base(function)]]
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(in) :: x, y

    real(dp), device, pointer, dimension(:, :, :) :: x_d, y_d
    real(dp), device, allocatable :: sum_d
    integer :: dims(3), dims_padded(3), n, n_i, n_i_pad, n_j, ierr
    type(dim3) :: blocks, threads

    if ((x%data_loc == NULL_LOC) .or. (y%data_loc == NULL_LOC)) then
      call abort_run("You must set the data_loc before calling scalar product")
    end if
    if ((x%data_loc /= y%data_loc) .or. (x%dir /= y%dir)) then
      call abort_run("Called scalar product with incompatible fields")
    end if

    call resolve_field_t(x_d, x)
    call resolve_field_t(y_d, y)

    allocate (sum_d)
    sum_d = 0._dp

    dims = self%mesh%get_dims(x%data_loc)
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    if (x%dir == DIR_X) then
      n = dims(1); n_j = dims(2); n_i = dims(3); n_i_pad = dims_padded(3)
    else if (x%dir == DIR_Y) then
      n = dims(2); n_j = dims(1); n_i = dims(3); n_i_pad = dims_padded(3)
    else if (x%dir == DIR_Z) then
      n = dims(3); n_j = dims(2); n_i = dims(1); n_i_pad = dims_padded(1)
    else
      call abort_run('scalar_product_cuda does not support DIR_C fields!')
    end if

    blocks = dim3(n_i, (n_j - 1)/SZ + 1, 1)
    threads = dim3(SZ, 1, 1)
    call scalar_product<<<blocks, threads>>>(sum_d, x_d, y_d, & !&
                                             n, n_i_pad, n_j)

    s = sum_d

    call MPI_Allreduce(MPI_IN_PLACE, s, 1, MPI_X3D2_DP, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)

  end function scalar_product_cuda

  real(dp) function vector_norm_squared_cuda(self, a, b, c) &
    result(norm_squared)
    !! Global sum of a**2 + b**2 + c**2, with one MPI reduction.
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(in) :: a, b, c

    real(dp), device, pointer, dimension(:, :, :) :: a_d, b_d, c_d
    real(dp), device, allocatable, dimension(:, :) :: partial_d
    real(dp), allocatable, dimension(:, :) :: partial
    real(dp) :: local_sum
    integer :: dims(3), dims_padded(3), ierr, i, j
    type(dim3) :: blocks, threads

    if (a%data_loc == NULL_LOC .or. b%data_loc == NULL_LOC .or. &
        c%data_loc == NULL_LOC) then
      call abort_run('You must set data_loc before computing a vector norm.')
    end if
    if (a%data_loc /= b%data_loc .or. a%data_loc /= c%data_loc) then
      call abort_run('Vector-norm fields must use the same data location.')
    end if
    if (a%dir /= DIR_X .or. b%dir /= DIR_X .or. c%dir /= DIR_X) then
      call abort_run('Vector-norm fields must use DIR_X layout.')
    end if

    call resolve_field_t(a_d, a)
    call resolve_field_t(b_d, b)
    call resolve_field_t(c_d, c)

    dims = self%mesh%get_dims(a%data_loc)
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    blocks = dim3(dims(3), (dims(2) - 1)/SZ + 1, 1)
    threads = dim3(SZ, 1, 1)
    allocate (partial_d(blocks%y*threads%x, blocks%x))
    call vector_norm_squared<<<blocks, threads>>>( & !&
      partial_d, a_d, b_d, c_d, dims(1), dims_padded(3), dims(2))

    ! Sum the per-thread partial sums in a fixed order so the result is
    ! identical from run to run.
    allocate (partial(blocks%y*threads%x, blocks%x))
    partial = partial_d
    local_sum = 0._dp
    do j = 1, size(partial, dim=2)
      do i = 1, size(partial, dim=1)
        local_sum = local_sum + partial(i, j)
      end do
    end do
    deallocate (partial_d, partial)

    call MPI_Allreduce(local_sum, norm_squared, 1, MPI_X3D2_DP, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)

  end function vector_norm_squared_cuda

  subroutine field_labelled_sums_cuda(self, sums, g, label, a, b, c)
    !! [[m_base_backend(module):field_labelled_sums_base(subroutine)]]
    implicit none

    class(cuda_backend_t) :: self
    real(dp), intent(out) :: sums(:, :)
    class(field_t), intent(in) :: g, label, a, b, c

    real(dp), device, pointer, dimension(:, :, :) :: g_d, label_d, a_d, &
                                                     b_d, c_d
    real(dp), device, allocatable :: sums_d(:, :)
    integer :: dims(3), dims_padded(3)
    type(dim3) :: blocks, threads

    call check_labelled_fields(g, label, a, b, c)

    call resolve_field_t(g_d, g)
    call resolve_field_t(label_d, label)
    call resolve_field_t(a_d, a)
    call resolve_field_t(b_d, b)
    call resolve_field_t(c_d, c)

    allocate (sums_d(3, size(sums, 2)))
    sums_d = 0._dp
    dims = self%mesh%get_dims(g%data_loc)
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    blocks = dim3(dims(3), (dims(2) - 1)/SZ + 1, 1)
    threads = dim3(SZ, 1, 1)
    call labelled_sums<<<blocks, threads>>>( & !&
      sums_d, g_d, label_d, a_d, b_d, c_d, size(sums, 2), &
      dims(1), dims_padded(3), dims(2))

    sums = sums_d

  end subroutine field_labelled_sums_cuda

  subroutine field_labelled_axpy_cuda(self, coeffs, g, label, a, b, c)
    !! [[m_base_backend(module):field_labelled_axpy_base(subroutine)]]
    implicit none

    class(cuda_backend_t) :: self
    real(dp), intent(in) :: coeffs(:, :)
    class(field_t), intent(in) :: g, label
    class(field_t), intent(inout) :: a, b, c

    real(dp), device, pointer, dimension(:, :, :) :: g_d, label_d, a_d, &
                                                     b_d, c_d
    real(dp), device, allocatable :: coeffs_d(:, :)
    integer :: dims(3), dims_padded(3)
    type(dim3) :: blocks, threads

    call check_labelled_fields(g, label, a, b, c)

    call resolve_field_t(g_d, g)
    call resolve_field_t(label_d, label)
    call resolve_field_t(a_d, a)
    call resolve_field_t(b_d, b)
    call resolve_field_t(c_d, c)

    coeffs_d = coeffs
    dims = self%mesh%get_dims(g%data_loc)
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    blocks = dim3(dims(3), (dims(2) - 1)/SZ + 1, 1)
    threads = dim3(SZ, 1, 1)
    call labelled_axpy<<<blocks, threads>>>( & !&
      coeffs_d, g_d, label_d, a_d, b_d, c_d, size(coeffs, 2), &
      dims(1), dims_padded(3), dims(2))

  end subroutine field_labelled_axpy_cuda

  subroutine field_sample_points_cuda(self, vals, points, a, b, c)
    !! [[m_base_backend(module):field_sample_points_base(subroutine)]]
    implicit none

    class(cuda_backend_t) :: self
    real(dp), intent(out) :: vals(:, :)
    real(dp), intent(in) :: points(:, :)
    class(field_t), intent(in) :: a, b, c

    real(dp), device, pointer, dimension(:, :, :) :: a_d, b_d, c_d
    real(dp), device, allocatable :: vals_d(:, :), points_d(:, :)
    integer :: dims(3), gdims(3), offset(3), dims_padded(3), n
    real(dp) :: d(3)
    type(dim3) :: blocks, threads

    call check_point_fields(a, b, c)

    n = size(points, 2)
    vals = 0._dp
    if (n == 0) return

    call resolve_field_t(a_d, a)
    call resolve_field_t(b_d, b)
    call resolve_field_t(c_d, c)

    allocate (vals_d(3, n))
    points_d = points
    d = self%mesh%geo%d
    dims = self%mesh%get_dims(VERT)
    gdims = self%mesh%get_global_dims(VERT)
    offset = self%mesh%par%n_offset
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    threads = dim3(64, 1, 1)
    blocks = dim3((n - 1)/64 + 1, 1, 1)
    call sample_points<<<blocks, threads>>>( & !&
      vals_d, points_d, a_d, b_d, c_d, n, d(1), d(2), d(3), &
      dims(1), dims(2), dims(3), gdims(1), gdims(2), gdims(3), &
      offset(1), offset(2), offset(3), self%mesh%grid%periodic_BC(1), &
      self%mesh%grid%periodic_BC(2), self%mesh%grid%periodic_BC(3), &
      dims_padded(3))

    vals = vals_d

  end subroutine field_sample_points_cuda

  subroutine field_add_gaussian_sources_cuda(self, a, b, c, points, coeffs, &
                                             eps, r_cut)
    !! [[m_base_backend(module):field_add_gaussian_sources_base(subroutine)]]
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: a, b, c
    real(dp), intent(in) :: points(:, :), coeffs(:, :)
    real(dp), intent(in) :: eps, r_cut

    real(dp), device, pointer, dimension(:, :, :) :: a_d, b_d, c_d
    real(dp), device, allocatable :: src_d(:, :)
    integer, device, allocatable :: box_d(:, :)
    integer :: box(6, size(points, 2)), offset(3), dims_padded(3), n, nz_box
    integer :: dims(3), gdims(3)
    real(dp) :: src(6, size(points, 2)), d(3)
    logical :: periodic(3)
    type(dim3) :: blocks, threads

    call check_point_fields(a, b, c)

    n = size(points, 2)
    if (n == 0) return
    call source_index_boxes(self%mesh, points, r_cut, box(1:3, :), &
                            box(4:6, :))
    nz_box = maxval(box(6, :) - box(3, :) + 1)
    if (nz_box < 1) return

    call resolve_field_t(a_d, a)
    call resolve_field_t(b_d, b)
    call resolve_field_t(c_d, c)

    ! One copy each for the sources and their boxes
    allocate (src_d(6, n), box_d(6, n))
    src(1:3, :) = points
    src(4:6, :) = coeffs
    src_d = src
    box_d = box
    d = self%mesh%geo%d
    dims = self%mesh%get_dims(VERT)
    gdims = self%mesh%get_global_dims(VERT)
    offset = self%mesh%par%n_offset
    periodic = self%mesh%grid%periodic_BC
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    threads = dim3(64, 1, 1)
    blocks = dim3(n, nz_box, 1)
    call add_gaussian_sources<<<blocks, threads>>>( & !&
      a_d, b_d, c_d, src_d, box_d, n, 1._dp/eps**2, r_cut**2, &
      d(1), d(2), d(3), dims(1), dims(2), dims(3), &
      gdims(1), gdims(2), gdims(3), offset(1), offset(2), offset(3), &
      periodic(1), periodic(2), periodic(3), dims_padded(3))

  end subroutine field_add_gaussian_sources_cuda

  subroutine copy_into_buffers(u_send_s_dev, u_send_e_dev, u_dev, n)
    implicit none

    real(dp), device, dimension(:, :, :), intent(out) :: u_send_s_dev, &
                                                         u_send_e_dev
    real(dp), device, dimension(:, :, :), intent(in) :: u_dev
    integer, intent(in) :: n

    type(dim3) :: blocks, threads
    integer :: n_halo = 4

    blocks = dim3(size(u_dev, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call buffer_copy<<<blocks, threads>>>(u_send_s_dev, u_send_e_dev, & !&
                                          u_dev, n, n_halo)

  end subroutine copy_into_buffers

  subroutine field_max_mean_cuda(self, max_val, mean_val, f, enforced_data_loc)
    !! [[m_base_backend(module):field_max_mean_base(subroutine)]]
    implicit none

    class(cuda_backend_t) :: self
    real(dp), intent(out) :: max_val, mean_val
    class(field_t), intent(in) :: f
    integer, optional, intent(in) :: enforced_data_loc

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    real(dp), device, allocatable :: max_d, sum_d
    integer :: data_loc, dims(3), dims_padded(3), n, n_i, n_i_pad, n_j, ierr
    type(dim3) :: blocks, threads

    if (f%data_loc == NULL_LOC .and. (.not. present(enforced_data_loc))) then
      call abort_run('The input field to cuda::field_max_mean does not have a &
                     &valid f%data_loc. You may enforce a data_loc of your &
                     &choice as last argument to carry on at your own risk!')
    end if

    if (present(enforced_data_loc)) then
      data_loc = enforced_data_loc
    else
      data_loc = f%data_loc
    end if

    dims = self%mesh%get_dims(data_loc)
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    call resolve_field_t(f_d, f)

    allocate (max_d, sum_d)
    max_d = 0._dp; sum_d = 0._dp

    if (f%dir == DIR_X) then
      n = dims(1); n_j = dims(2); n_i = dims(3); n_i_pad = dims_padded(3)
    else if (f%dir == DIR_Y) then
      n = dims(2); n_j = dims(1); n_i = dims(3); n_i_pad = dims_padded(3)
    else if (f%dir == DIR_Z) then
      n = dims(3); n_j = dims(2); n_i = dims(1); n_i_pad = dims_padded(1)
    else
      call abort_run('field_max_mean does not support DIR_C fields!')
    end if

    blocks = dim3(n_i, (n_j - 1)/SZ + 1, 1)
    threads = dim3(SZ, 1, 1)
    call field_max_sum<<<blocks, threads>>>(max_d, sum_d, f_d, & !&
                                            n, n_i_pad, n_j)

    ! rank-local values, copy them first from device to host
    max_val = max_d
    mean_val = sum_d
    mean_val = mean_val/product(self%mesh%get_global_dims(data_loc))

    ! make sure all ranks have final values
    call MPI_Allreduce(MPI_IN_PLACE, max_val, 1, MPI_X3D2_DP, &
                       MPI_MAX, MPI_COMM_WORLD, ierr)
    call MPI_Allreduce(MPI_IN_PLACE, mean_val, 1, MPI_X3D2_DP, &
                       MPI_SUM, MPI_COMM_WORLD, ierr)

  end subroutine field_max_mean_cuda

  attributes(global) subroutine slice_max_sum_kernel(max_f, sum_f, f, &
                                                     i_slice, n_i_pad, n_j)
    !! Reduces a single slice f(i_slice, :, :) (in the kernel's packed-pencil
    !! indexing). Signed max/sum, no abs. One thread per (y, z) point.
    implicit none
    real(dp), device, intent(inout) :: max_f, sum_f
    real(dp), device, intent(in), dimension(:, :, :) :: f
    integer, value, intent(in) :: i_slice, n_i_pad, n_j
    real(dp) :: val
    integer :: i, b, b_i, b_j, ierr

    i = threadIdx%x
    b_i = blockIdx%x
    b_j = blockIdx%y
    b = b_i + (b_j - 1)*n_i_pad

    if (i + (b_j - 1)*blockDim%x <= n_j) then
      val = f(i, i_slice, b)
      ierr = atomicadd(sum_f, val)
      ierr = atomicmax(max_f, val)
    end if
  end subroutine slice_max_sum_kernel

  subroutine slice_max_sum_cuda(self, max_val, sum_val, f, i_slice, &
                                enforced_data_loc)
    !! [[m_base_backend(module):slice_max_sum_base(subroutine)]]
    implicit none
    class(cuda_backend_t) :: self
    real(dp), intent(out) :: max_val, sum_val
    class(field_t), intent(in) :: f
    integer, intent(in) :: i_slice
    integer, optional, intent(in) :: enforced_data_loc

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    real(dp), device, allocatable :: max_d, sum_d
    integer :: data_loc, dims(3), dims_padded(3), n, n_i, n_i_pad, n_j
    type(dim3) :: blocks, threads

    if (f%data_loc == NULL_LOC .and. (.not. present(enforced_data_loc))) then
      call abort_run('The input field to cuda::slice_max_sum does not have a &
                     &valid f%data_loc. You may enforce a data_loc of your &
                     &choice as last argument to carry on at your own risk!')
    end if

    if (present(enforced_data_loc)) then
      data_loc = enforced_data_loc
    else
      data_loc = f%data_loc
    end if

    dims = self%mesh%get_dims(data_loc)
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    if (f%dir == DIR_X) then
      n = dims(1); n_j = dims(2); n_i = dims(3); n_i_pad = dims_padded(3)
    else if (f%dir == DIR_Y) then
      n = dims(2); n_j = dims(1); n_i = dims(3); n_i_pad = dims_padded(3)
    else if (f%dir == DIR_Z) then
      n = dims(3); n_j = dims(2); n_i = dims(1); n_i_pad = dims_padded(1)
    else
      call abort_run('slice_max_sum does not support DIR_C fields!')
    end if

    if (i_slice < 1 .or. i_slice > n) then
      call abort_run('slice_max_sum: i_slice out of range')
    end if

    call resolve_field_t(f_d, f)
    allocate (max_d, sum_d)
    max_d = -huge(1._dp); sum_d = 0._dp

    blocks = dim3(n_i, (n_j - 1)/SZ + 1, 1)
    threads = dim3(SZ, 1, 1)
    call slice_max_sum_kernel<<<blocks, threads>>>(max_d, sum_d, f_d, & !&
                                                   i_slice, n_i_pad, n_j)

    ! Rank-local values; caller is responsible for MPI_Allreduce.
    max_val = max_d
    sum_val = sum_d

  end subroutine slice_max_sum_cuda

  attributes(global) subroutine x_slice_weighted_sum_kernel( &
    sum_f, f, w, wz, i_slice, n_i_pad, n_j)
    !! Weighted sum of the x slice f(:, i_slice, :) of a DIR_X field,
    !! w(j)*wz(k) on the point of y index j and z index k. One thread per
    !! (y, z) point; z is the fast-varying component of the group index.
    implicit none
    real(dp), device, intent(inout) :: sum_f
    real(dp), device, intent(in), dimension(:, :, :) :: f
    real(dp), device, intent(in), dimension(:) :: w, wz
    integer, value, intent(in) :: i_slice, n_i_pad, n_j
    integer :: i, j, b, ierr

    i = threadIdx%x
    j = i + (blockIdx%y - 1)*blockDim%x
    b = blockIdx%x + (blockIdx%y - 1)*n_i_pad

    if (j <= n_j) &
      ierr = atomicadd(sum_f, w(j)*wz(blockIdx%x)*f(i, i_slice, b))
  end subroutine x_slice_weighted_sum_kernel

  subroutine x_slice_weighted_sum_cuda(self, sum_val, f, i_slice, y_weights, &
                                       z_weights)
    !! [[m_base_backend(module):x_slice_weighted_sum_base(subroutine)]]
    implicit none
    class(cuda_backend_t) :: self
    real(dp), intent(out) :: sum_val
    class(field_t), intent(in) :: f
    integer, intent(in) :: i_slice
    real(dp), intent(in) :: y_weights(:)
    real(dp), optional, intent(in) :: z_weights(:)

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    real(dp), device, allocatable :: sum_d, w_d(:), wz_d(:)
    integer :: dims(3), dims_padded(3)
    type(dim3) :: blocks, threads

    if (f%dir /= DIR_X) &
      call abort_run('x_slice_weighted_sum: only supported for DIR_X fields.')
    if (f%data_loc == NULL_LOC) &
      call abort_run('x_slice_weighted_sum: requires a valid data_loc.')

    dims = self%mesh%get_dims(f%data_loc)
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    if (i_slice < 1 .or. i_slice > dims(1)) &
      call abort_run('x_slice_weighted_sum: i_slice out of range')
    if (size(y_weights) /= dims(2)) &
      call abort_run('x_slice_weighted_sum: one weight per y point needed')

    call resolve_field_t(f_d, f)
    allocate (sum_d, w_d(dims(2)), wz_d(dims(3)))
    sum_d = 0._dp
    w_d = y_weights
    wz_d = z_weight_line(z_weights, dims(3))

    blocks = dim3(dims(3), (dims(2) - 1)/SZ + 1, 1)
    threads = dim3(SZ, 1, 1)
    call x_slice_weighted_sum_kernel<<<blocks, threads>>>( & !&
      sum_d, f_d, w_d, wz_d, i_slice, dims_padded(3), dims(2))

    ! Rank-local value; caller is responsible for MPI_Allreduce.
    sum_val = sum_d

  end subroutine x_slice_weighted_sum_cuda

  subroutine field_scale_cuda(self, f, a)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(in) :: f
    real(dp), intent(in) :: a

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    type(dim3) :: blocks, threads
    integer :: n

    call resolve_field_t(f_d, f)

    n = size(f_d, dim=2)
    blocks = dim3(size(f_d, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call field_scale<<<blocks, threads>>>(f_d, a, n) !&

  end subroutine field_scale_cuda

  subroutine field_shift_cuda(self, f, a)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(in) :: f
    real(dp), intent(in) :: a

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    type(dim3) :: blocks, threads
    integer :: n

    call resolve_field_t(f_d, f)

    n = size(f_d, dim=2)
    blocks = dim3(size(f_d, dim=3), 1, 1)
    threads = dim3(SZ, 1, 1)
    call field_shift<<<blocks, threads>>>(f_d, a, n) !&

  end subroutine field_shift_cuda

  subroutine field_set_face_cuda(self, f, c_start, c_end, face, &
                                 bc_start, bc_end, flow_rate_diff)
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), intent(in) :: c_start, c_end
    integer, intent(in) :: face
    integer, optional, intent(in) :: bc_start, bc_end
    real(dp), optional, intent(in) :: flow_rate_diff

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    type(dim3) :: blocks, threads
    integer :: dims(3), dims_padded(3)
    integer :: bc_s, bc_e
    real(dp) :: flow_rate_diff_val
    logical :: set_start, set_end

    if (f%dir /= DIR_X) then
      call abort_run('Setting a field face is only supported for DIR_X &
                     &fields.')
    end if
    if (f%data_loc == NULL_LOC) then
      call abort_run('field_set_face requires a valid data_loc.')
    end if

    ! --- Resolve optional arguments with safe defaults ---
    bc_s = BC_DIRICHLET
    bc_e = BC_DIRICHLET
    flow_rate_diff_val = 0._dp

    if (present(bc_start)) bc_s = bc_start
    if (present(bc_end)) bc_e = bc_end
    if (present(flow_rate_diff)) flow_rate_diff_val = flow_rate_diff

    call resolve_field_t(f_d, f)
    dims = self%mesh%get_dims(f%data_loc)

    select case (face)
    case (X_FACE)
      blocks = dim3((SZ - 1)/64 + 1, ((dims(2) - 1)/SZ + 1)*dims(3), 1)
      threads = dim3(64, 1, 1)
      call field_set_x_face<<<blocks, threads>>>( &              !&
          f_d, c_start, c_end, bc_s, bc_e, flow_rate_diff_val, &
          dims(1), dims(2), dims(3))

    case (Y_FACE)
      ! Only Dirichlet faces carry a prescribed value; a non-Dirichlet face
      ! is left untouched so the two y-faces can differ (ABL: no-slip floor,
      ! free-slip lid). Both default to Dirichlet, preserving the historical
      ! behaviour of writing both faces.
      dims_padded = self%allocator%get_padded_dims(DIR_C)
      blocks = dim3((dims(1) - 1)/64 + 1, dims(3), 1)
      threads = dim3(64, 1, 1)
      call field_set_y_face<<<blocks, threads>>>( &              !&
          f_d, c_start, c_end, bc_s == BC_DIRICHLET, &
          bc_e == BC_DIRICHLET, flow_rate_diff_val, &
          dims(1), dims(2), dims_padded(3))

    case (Z_FACE)
      ! z is decomposed: only the ranks holding a global z face set it
      call self%z_face_owned(bc_start, bc_end, set_start, set_end)
      dims_padded = self%allocator%get_padded_dims(DIR_C)
      blocks = dim3((dims(1) - 1)/64 + 1, (dims(2) - 1)/SZ + 1, 1)
      threads = dim3(64, 1, 1)
      call field_set_z_face<<<blocks, threads>>>( &              !&
          f_d, c_start, c_end, set_start, set_end, &
          dims(1), dims(2), dims(3), dims_padded(3))

    case default
      call abort_run('face is undefined.')
    end select

  end subroutine field_set_face_cuda

  subroutine field_set_y_plane_cuda(self, f, c, plane)
    !! [[m_base_backend(module):field_set_y_plane(subroutine)]]
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), intent(in) :: c
    integer, intent(in) :: plane

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    type(dim3) :: blocks, threads
    integer :: dims(3), y_block, i_in_block, group_offset

    if (f%dir /= DIR_X) &
      call abort_run('field_set_y_plane is only supported for DIR_X fields.')
    if (f%data_loc == NULL_LOC) &
      call abort_run('field_set_y_plane requires a valid data_loc.')

    call resolve_field_t(f_d, f)
    dims = self%mesh%get_dims(f%data_loc)
    if (plane < 1 .or. plane > dims(2)) &
      call abort_run('field_set_y_plane: plane outside the domain.')

    ! CUDA DIR_X ordering: group = nz*(y_block - 1) + z.
    y_block = (plane - 1)/SZ + 1
    i_in_block = mod(plane - 1, SZ) + 1
    group_offset = dims(3)*(y_block - 1)

    blocks = dim3((dims(1) - 1)/64 + 1, dims(3), 1)
    threads = dim3(64, 1, 1)
    call field_set_y_plane<<<blocks, threads>>>( &                !&
        f_d, c, i_in_block, group_offset, dims(1))

  end subroutine field_set_y_plane_cuda

  subroutine field_plane_sums_cuda(self, sums, f)
    !! [[m_base_backend(module):field_plane_sums(subroutine)]]
    implicit none

    class(cuda_backend_t) :: self
    real(dp), intent(out) :: sums(:)
    class(field_t), intent(in) :: f

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    real(dp), device, allocatable :: partial_d(:, :), sums_d(:)
    type(dim3) :: blocks, threads
    integer :: dims(3)

    if (f%dir /= DIR_X) &
      call abort_run('field_plane_sums is only supported for DIR_X fields.')
    if (f%data_loc == NULL_LOC) &
      call abort_run('field_plane_sums requires a valid data_loc.')

    dims = self%mesh%get_dims(f%data_loc)
    if (size(sums) < dims(2)) &
      call abort_run('field_plane_sums: sums is smaller than the y extent.')

    call resolve_field_t(f_d, f)
    allocate (partial_d(dims(2), dims(3)), sums_d(dims(2)))

    ! Sum along x for every (y, z) line, then over z for every y, each in a
    ! fixed order so the result is reproducible.
    blocks = dim3((dims(2) - 1)/SZ + 1, dims(3), 1)
    threads = dim3(SZ, 1, 1)
    call field_plane_partial_sums<<<blocks, threads>>>( &          !&
      partial_d, f_d, dims(1), dims(2), dims(3))
    blocks = dim3((dims(2) - 1)/64 + 1, 1, 1)
    threads = dim3(64, 1, 1)
    call field_plane_sums_reduce<<<blocks, threads>>>( &           !&
      sums_d, partial_d, dims(2), dims(3))

    sums(1:dims(2)) = sums_d
    deallocate (partial_d, sums_d)

  end subroutine field_plane_sums_cuda

  subroutine field_set_abl_wall_stress_cuda( &
    self, stress, u, w, sample_plane, sample_weight, stress_plane, &
    drag_coeff, component)
    !! [[m_base_backend(module):field_set_abl_wall_stress(subroutine)]]
    implicit none
    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: stress
    class(field_t), intent(in) :: u, w
    integer, intent(in) :: sample_plane, stress_plane, component
    real(dp), intent(in) :: sample_weight, drag_coeff
    real(dp), device, pointer, dimension(:, :, :) :: stress_d, u_d, w_d
    type(dim3) :: blocks, threads
    integer :: dims(3), upper_plane, sample_i, upper_i, stress_i
    integer :: sample_offset, upper_offset, stress_offset

    if (stress%dir /= DIR_X .or. u%dir /= DIR_X .or. w%dir /= DIR_X) &
      call abort_run('ABL wall stress requires DIR_X fields.')
    if (stress%data_loc /= VERT .or. u%data_loc /= VERT .or. &
        w%data_loc /= VERT) &
      call abort_run('ABL wall stress requires vertex fields.')
    dims = self%mesh%get_dims(VERT)
    if (min(sample_plane, stress_plane) < 1 .or. &
        max(sample_plane, stress_plane) > dims(2)) &
      call abort_run('ABL wall stress plane is outside the domain.')
    if (component /= 1 .and. component /= 3) &
      call abort_run('Invalid ABL wall stress component.')
    upper_plane = abl_wall_upper_plane(sample_plane, sample_weight, dims(2))

    call resolve_field_t(stress_d, stress)
    call resolve_field_t(u_d, u)
    call resolve_field_t(w_d, w)
    sample_i = mod(sample_plane - 1, SZ) + 1
    upper_i = mod(upper_plane - 1, SZ) + 1
    stress_i = mod(stress_plane - 1, SZ) + 1
    sample_offset = dims(3)*((sample_plane - 1)/SZ)
    upper_offset = dims(3)*((upper_plane - 1)/SZ)
    stress_offset = dims(3)*((stress_plane - 1)/SZ)
    blocks = dim3((dims(1) - 1)/64 + 1, dims(3), 1)
    threads = dim3(64, 1, 1)
    call field_set_abl_wall_stress<<<blocks, threads>>>( &      !&
      stress_d, u_d, w_d, drag_coeff, sample_weight, sample_i, upper_i, &
      stress_i, sample_offset, upper_offset, stress_offset, dims(1), &
      component)
  end subroutine field_set_abl_wall_stress_cuda

  subroutine field_shift_blend_x_band_cuda(self, f, lambda, i_start, &
                                           i_offset, nshift, z_plane_rank)
    !! [[m_base_backend(module):field_shift_blend_x_band(subroutine)]]
    !!
    !! The band stays on the device: it is gathered into a buffer, shifted
    !! in z with device-to-device copies and GPU-aware MPI for the planes
    !! held by other ranks, and blended back.
    implicit none
    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), intent(in) :: lambda(:)
    integer, intent(in) :: i_start, i_offset, nshift
    integer, intent(in) :: z_plane_rank(:)
    real(dp), device, pointer, dimension(:, :, :) :: f_d
    real(dp), device, allocatable :: band_d(:, :, :), shifted_d(:, :, :)
    real(dp), device, allocatable :: lambda_d(:)
    integer, allocatable :: requests(:)
    type(dim3) :: blocks, threads
    integer :: dims(3), nband, nz, z_offset, rank, k, kg, k_src, k_dst
    integer :: n_plane, n_req, ierr

    if (f%dir /= DIR_X .or. f%data_loc /= VERT) &
      call abort_run('Shifted x band blend requires a DIR_X vertex field.')
    dims = self%mesh%get_dims(VERT)
    nband = size(lambda)
    nz = size(z_plane_rank)
    z_offset = self%mesh%par%n_offset(3)
    rank = self%mesh%par%nrank
    n_plane = nband*dims(2)

    call resolve_field_t(f_d, f)
    allocate (band_d(nband, dims(2), dims(3)))
    allocate (shifted_d(nband, dims(2), dims(3)))
    allocate (lambda_d(nband))
    lambda_d = lambda

    threads = dim3(32, 1, 1)
    blocks = dim3((nband - 1)/32 + 1, dims(2), dims(3))
    call field_get_x_band<<<blocks, threads>>>( &      !&
      band_d, f_d, i_start, dims(3))

    do k = 1, dims(3)
      k_src = shifted_z_source(z_offset + k, nshift, nz)
      if (z_plane_rank(k_src) == rank) &
        shifted_d(:, :, k) = band_d(:, :, k_src - z_offset)
    end do

    allocate (requests(2*dims(3)))
    n_req = 0
#ifdef MPI
    ! The band must be complete before MPI reads device memory
    ierr = cudaDeviceSynchronize()
    call check_cuda(ierr, 'cudaDeviceSynchronize in field_shift_blend_x_band')
    do k = 1, dims(3)
      kg = z_offset + k
      k_src = shifted_z_source(kg, nshift, nz)
      if (z_plane_rank(k_src) /= rank) then
        n_req = n_req + 1
        call MPI_Irecv(shifted_d(:, :, k), n_plane, MPI_X3D2_DP, &
                       z_plane_rank(k_src), kg, MPI_COMM_WORLD, &
                       requests(n_req), ierr)
      end if
      k_dst = shifted_z_source(kg, -nshift, nz)
      if (z_plane_rank(k_dst) /= rank) then
        n_req = n_req + 1
        call MPI_Isend(band_d(:, :, k), n_plane, MPI_X3D2_DP, &
                       z_plane_rank(k_dst), k_dst, MPI_COMM_WORLD, &
                       requests(n_req), ierr)
      end if
    end do
    if (n_req > 0) &
      call MPI_Waitall(n_req, requests, MPI_STATUSES_IGNORE, ierr)
#else
    if (any(z_plane_rank /= rank)) &
      call abort_run('Shifted x band blend needs MPI for a decomposed z.')
#endif

    call field_blend_x_band<<<blocks, threads>>>( &      !&
      f_d, shifted_d, lambda_d, i_start + i_offset, dims(3))

    ! Keep the buffers alive until the blend has read them
    ierr = cudaDeviceSynchronize()
    call check_cuda(ierr, 'cudaDeviceSynchronize in field_shift_blend_x_band')
    deallocate (band_d, shifted_d, lambda_d)
  end subroutine field_shift_blend_x_band_cuda

  subroutine field_set_face_from_field_cuda(self, f, f_start, c_end, face, &
                                            bc_start, bc_end, flow_rate_diff)
    !! Set a face of `f` using values supplied by another field `f_start`.
    !! Both fields must be DIR_X VERT pencil-layout. X_FACE uses the inlet
    !! plane (pencil index 1) of f_start plus a convective outflow update
    !! at the right face. Y_FACE copies the bottom and top y-pencil planes
    !! of f_start onto the corresponding planes of f (Dirichlet only).
    implicit none
    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: f
    class(field_t), intent(in) :: f_start
    real(dp), intent(in) :: c_end
    integer, intent(in) :: face
    integer, optional, intent(in) :: bc_start, bc_end
    real(dp), optional, intent(in) :: flow_rate_diff

    real(dp), device, pointer, dimension(:, :, :) :: f_d, f_start_d
    type(dim3) :: blocks, threads
    integer :: dims(3)
    integer :: bc_s, bc_e
    real(dp) :: flow_rate_diff_val

    if (f%dir /= DIR_X) &
      call abort_run('field_set_face_from_field: only supported for DIR_X &
                     &fields.')
    if (f_start%dir /= DIR_X) &
      call abort_run('field_set_face_from_field: f_start must be DIR_X.')

    ! Defaults - same convention as field_set_face_cuda
    bc_s = BC_DIRICHLET
    bc_e = BC_DIRICHLET
    flow_rate_diff_val = 0._dp
    if (present(bc_start)) bc_s = bc_start
    if (present(bc_end)) bc_e = bc_end
    if (present(flow_rate_diff)) flow_rate_diff_val = flow_rate_diff

    call resolve_field_t(f_d, f)
    call resolve_field_t(f_start_d, f_start)

    ! The BC fields are always built as VERT in the case setup, so we
    ! query the dims with VERT unconditionally here (in common.f90
    ! NULL_LOC = -1 and VERT = 0, so the two are distinct).
    dims = self%mesh%get_dims(VERT)

    select case (face)
    case (X_FACE)
      ! Same launch shape as field_set_x_face - one thread per (i, b)
      ! in the inlet plane, padded out to 64 threads per block.
      blocks = dim3((SZ - 1)/64 + 1, ((dims(2) - 1)/SZ + 1)*dims(3), 1)
      threads = dim3(64, 1, 1)
      call field_set_x_face_from_field<<<blocks, threads>>>( &      !&
          f_d, f_start_d, c_end, bc_s, bc_e, flow_rate_diff_val, &
          dims(1), dims(2), dims(3))

    case (Y_FACE)
      if (bc_s /= BC_DIRICHLET .or. bc_e /= BC_DIRICHLET) then
        call abort_run( &
          'field_set_face_from_field: Y_FACE only supports BC_DIRICHLET.')
      end if
      blocks = dim3((dims(1) - 1)/64 + 1, dims(3), 1)
      threads = dim3(64, 1, 1)
      call field_set_y_face_from_field<<<blocks, threads>>>( &      !&
          f_d, f_start_d, dims(1), dims(2), dims(3))

    case (Z_FACE)
      call abort_run('field_set_face_from_field: Z_FACE is not yet supported.')

    case default
      call abort_run('field_set_face_from_field: face is undefined.')
    end select

  end subroutine field_set_face_from_field_cuda

  subroutine set_field_face_data_cuda(self, f, data_start, data_end, face)
    !! [[m_base_backend(module):set_field_face_data(subroutine)]]
    !! The host planes are copied to small device arrays and one kernel
    !! scatters them into the face planes of the DIR_X field.
    implicit none
    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), dimension(:, :), intent(in) :: data_start
    real(dp), dimension(:, :), optional, intent(in) :: data_end
    integer, intent(in) :: face

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    real(dp), device, allocatable, dimension(:, :) :: p_start_d, p_end_d
    type(dim3) :: blocks, threads
    integer :: dims(3), apply_end

    if (f%dir /= DIR_X) &
      call abort_run('set_field_face_data: only supported for DIR_X fields.')
    if (f%data_loc == NULL_LOC) &
      call abort_run('set_field_face_data: requires a valid data_loc.')

    call resolve_field_t(f_d, f)
    dims = self%mesh%get_dims(f%data_loc)

    apply_end = 0
    if (present(data_end)) apply_end = 1

    allocate (p_start_d(size(data_start, 1), size(data_start, 2)))
    p_start_d = data_start
    ! When data_end is absent the kernel never reads its end plane argument,
    ! so p_end_d is a 1x1 placeholder instead of a full plane.
    if (present(data_end)) then
      allocate (p_end_d(size(data_end, 1), size(data_end, 2)))
      p_end_d = data_end
    else
      allocate (p_end_d(1, 1))
    end if

    select case (face)
    case (X_FACE)
      if (size(data_start, 1) /= dims(2) .or. size(data_start, 2) /= dims(3)) &
        call abort_run('set_field_face_data: X_FACE planes must be (ny, nz).')
      if (present(data_end)) then
        if (size(data_end, 1) /= dims(2) .or. size(data_end, 2) /= dims(3)) &
          call abort_run('set_field_face_data: X_FACE planes must be &
                         &(ny, nz).')
      end if
      blocks = dim3((SZ - 1)/64 + 1, ((dims(2) - 1)/SZ + 1)*dims(3), 1)
      threads = dim3(64, 1, 1)
      call field_set_x_face_from_plane<<<blocks, threads>>>( &      !&
          f_d, p_start_d, p_end_d, apply_end, dims(1), dims(2), dims(3))

    case (Y_FACE)
      if (size(data_start, 1) /= dims(1) .or. size(data_start, 2) /= dims(3)) &
        call abort_run('set_field_face_data: Y_FACE planes must be (nx, nz).')
      if (present(data_end)) then
        if (size(data_end, 1) /= dims(1) .or. size(data_end, 2) /= dims(3)) &
          call abort_run('set_field_face_data: Y_FACE planes must be &
                         &(nx, nz).')
      end if
      blocks = dim3((dims(1) - 1)/64 + 1, dims(3), 1)
      threads = dim3(64, 1, 1)
      call field_set_y_face_from_plane<<<blocks, threads>>>( &      !&
          f_d, p_start_d, p_end_d, apply_end, dims(1), dims(2), dims(3))

    case default
      call abort_run('set_field_face_data: only X_FACE and Y_FACE supported.')
    end select

    ! Deallocation of the plane arrays synchronises with the kernel.
    deallocate (p_start_d, p_end_d)

  end subroutine set_field_face_data_cuda

  subroutine field_add_const_x_face_cuda(self, f, c, at_end)
    !! [[m_base_backend(module):field_add_const_x_face_base(subroutine)]]
    implicit none
    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: f
    real(dp), intent(in) :: c
    logical, intent(in) :: at_end

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    type(dim3) :: blocks, threads
    integer :: dims(3), i_plane

    if (f%dir /= DIR_X) &
      call abort_run('field_add_const_x_face: only supported for DIR_X &
                     &fields.')
    if (f%data_loc == NULL_LOC) &
      call abort_run('field_add_const_x_face: requires a valid data_loc.')

    call resolve_field_t(f_d, f)
    dims = self%mesh%get_dims(f%data_loc)

    if (at_end) then
      i_plane = dims(1)   ! global x = nx (outlet)
    else
      i_plane = 1         ! global x = 1  (inlet)
    end if

    ! Same launch shape as field_set_x_face - one thread per (i, b).
    blocks = dim3((SZ - 1)/64 + 1, ((dims(2) - 1)/SZ + 1)*dims(3), 1)
    threads = dim3(64, 1, 1)
    call add_scalar_x_face<<<blocks, threads>>>( &      !&
        f_d, c, i_plane, dims(1), dims(2), dims(3))

  end subroutine field_add_const_x_face_cuda

  subroutine field_add_face_from_field_cuda(self, f, g, face, bc_start, bc_end)
    !! [[m_base_backend(module):field_add_face_from_field(subroutine)]]
    implicit none
    class(cuda_backend_t) :: self
    class(field_t), intent(inout) :: f
    class(field_t), intent(in) :: g
    integer, intent(in) :: face, bc_start, bc_end

    real(dp), device, pointer, dimension(:, :, :) :: f_d, g_d
    type(dim3) :: blocks, threads
    integer :: dims(3)
    logical :: set_start, set_end

    if (f%dir /= DIR_X .or. g%dir /= DIR_X) &
      call abort_run('field_add_face_from_field: only supported for DIR_X &
                     &fields.')
    if (f%data_loc == NULL_LOC) &
      call abort_run('field_add_face_from_field: requires a valid data_loc.')

    set_start = (bc_start == BC_DIRICHLET)
    set_end = (bc_end == BC_DIRICHLET)

    call resolve_field_t(f_d, f)
    call resolve_field_t(g_d, g)

    dims = self%mesh%get_dims(f%data_loc)
    threads = dim3(64, 1, 1)

    select case (face)
    case (X_FACE)
      blocks = dim3((SZ - 1)/64 + 1, ((dims(2) - 1)/SZ + 1)*dims(3), 1)
      call field_add_x_face_from_field<<<blocks, threads>>>( &      !&
          f_d, g_d, set_start, set_end, dims(1), dims(2), dims(3))
    case (Y_FACE)
      blocks = dim3((dims(1) - 1)/64 + 1, dims(3), 1)
      call field_add_y_face_from_field<<<blocks, threads>>>( &      !&
          f_d, g_d, set_start, set_end, dims(1), dims(2), dims(3))
    case default
      call abort_run('field_add_face_from_field: only X_FACE and Y_FACE &
                     &supported.')
    end select

  end subroutine field_add_face_from_field_cuda

  real(dp) function field_volume_integral_cuda(self, f) result(s)
    !! volume integral of a field
    implicit none

    class(cuda_backend_t) :: self
    class(field_t), intent(in) :: f

    real(dp), device, pointer, dimension(:, :, :) :: f_d
    real(dp), device, allocatable :: integral_d
    integer :: dims(3), dims_padded(3), ierr
    type(dim3) :: blocks, threads

    if (f%data_loc == NULL_LOC) then
      call abort_run('You must set the data_loc before calling volume &
                     &integral.')
    end if
    if (f%dir /= DIR_X) then
      call abort_run('Volume integral can only be called on DIR_X fields.')
    end if

    call resolve_field_t(f_d, f)

    allocate (integral_d)
    integral_d = 0._dp

    dims = self%mesh%get_dims(f%data_loc)
    dims_padded = self%allocator%get_padded_dims(DIR_C)

    blocks = dim3(dims(3), (dims(2) - 1)/SZ + 1, 1)
    threads = dim3(SZ, 1, 1)
    call volume_integral<<<blocks, threads>>>(integral_d, f_d, & !&
                                              dims(1), dims_padded(3), dims(2))

    s = integral_d

    call MPI_Allreduce(MPI_IN_PLACE, s, 1, MPI_X3D2_DP, MPI_SUM, &
                       MPI_COMM_WORLD, ierr)

  end function field_volume_integral_cuda

  subroutine copy_data_to_f_cuda(self, f, data)
    class(cuda_backend_t), intent(inout) :: self
    class(field_t), intent(inout) :: f
    real(dp), dimension(:, :, :), intent(inout) :: data

    select type (f); type is (cuda_field_t); f%data_d = data; end select
  end subroutine copy_data_to_f_cuda

  subroutine copy_f_to_data_cuda(self, data, f)
    class(cuda_backend_t), intent(inout) :: self
    real(dp), dimension(:, :, :), intent(out) :: data
    class(field_t), intent(in) :: f

    select type (f); type is (cuda_field_t); data = f%data_d; end select
  end subroutine copy_f_to_data_cuda

  subroutine init_cuda_poisson_fft(self, mesh, xdirps, ydirps, zdirps, lowmem)
    implicit none

    class(cuda_backend_t) :: self
    type(mesh_t), target, intent(in) :: mesh
    type(dirps_t), intent(in) :: xdirps, ydirps, zdirps
    logical, optional, intent(in) :: lowmem

    call create_cuda_poisson_fft(self%poisson_fft, mesh, xdirps, ydirps, &
                                 zdirps, lowmem)

  end subroutine init_cuda_poisson_fft

  subroutine resolve_field_t(u_dev, u)
    real(dp), device, pointer, dimension(:, :, :), intent(out) :: u_dev
    class(field_t), intent(in) :: u

    select type (u)
    type is (cuda_field_t)
      u_dev => u%data_d
    end select

  end subroutine resolve_field_t

end module m_cuda_backend
