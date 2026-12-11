module m_cuda_dist_reduced
  !! Exact solve of the reduced system of the distributed solver on the
  !! device (see m_dist_reduced for the system and the window of ranks it
  !! solves). Each rank packs its first and last values after the first
  !! phase into one buffer and sends it to the ranks whose systems hold it,
  !! straight from device memory, as the halo exchange of m_cuda_sendrecv
  !! already relies on a GPU-aware MPI. The system is then solved with one
  !! thread per line, with the factorisation made when the operator was set
  !! up. Nothing goes through the host.
  use cudafor
  use m_mpi, only: MPI_STATUSES_IGNORE, MPI_Irecv, MPI_Isend, MPI_Waitall

  use m_common, only: dp, MPI_X3D2_DP
  use m_logger, only: abort_run, check_mpi
  use m_mesh_content, only: par_t
  use m_dist_reduced, only: direction_comm
  use m_cuda_errors, only: check_cuda
  use m_cuda_kernels_dist, only: pack_reduced_rows, solve_reduced_lines
  use m_cuda_tdsops, only: cuda_tdsops_t

  implicit none

  private
  public :: solve_reduced_exact_cuda

  !> This rank's packed rows and the gathered rows of every slot, kept
  !! between calls so that the solve every step does not allocate. Each only
  !! grows, on its own: one decomposed direction can have more lines and
  !! another more lines times ranks, and the kernels and the gather use only
  !! the first 2*nl and 2*nl*ns
  real(dp), device, allocatable, save :: send_rows(:), all_rows(:)
  !> The requests of the gather, kept for the same reason
  integer, allocatable, save :: req(:)

contains

  subroutine solve_reduced_exact_cuda(x_s, x_e, d_s, d_e, tdsops, par, &
                                      dir, blocks, threads)
    !! x_s and x_e get this rank's first and last unknowns of each line,
    !! from d_s and d_e, the first and last values after the first phase.
    !! Line l must be the same physical line on every rank along dir.
    implicit none

    !> Not declared contiguous: nvfortran 24.9 then copies a device actual
    !! into a temporary with a host memcpy and segfaults. The kernels still
    !! get the base address, with no descriptor copy
    real(dp), device, dimension(:, :, :), intent(out) :: x_s, x_e
    real(dp), device, dimension(:, :, :), intent(in) :: d_s, d_e
    type(cuda_tdsops_t), intent(in) :: tdsops
    type(par_t), intent(in) :: par
    integer, intent(in) :: dir
    !> The launch configuration of the first phase: one thread per line
    type(dim3), intent(in) :: blocks, threads

    integer, parameter :: tag = 0
    integer :: ns, nl, slot, comm, k, i, n_req, ierr

    nl = threads%x*blocks%x
    if (tdsops%reduced%nproc /= par%nproc_dir(dir) &
        .or. tdsops%reduced%me /= par%nrank_dir(dir)) &
      call abort_run('solve_reduced_exact_cuda: the reduced system was '// &
                     'not factorised for this rank layout.')
    ns = tdsops%reduced%m/2
    slot = tdsops%reduced%slot

    if (allocated(send_rows)) then
      if (size(send_rows) < 2*nl) deallocate (send_rows)
    end if
    if (.not. allocated(send_rows)) allocate (send_rows(2*nl))
    if (allocated(all_rows)) then
      if (size(all_rows) < 2*nl*ns) deallocate (all_rows)
    end if
    if (.not. allocated(all_rows)) allocate (all_rows(2*nl*ns))

    comm = direction_comm(par, dir)

    call pack_reduced_rows<<<blocks, threads>>>(send_rows, d_s, d_e, nl) !&

    ! The packing must be complete before MPI reads device memory
    ierr = cudaStreamSynchronize(0)
    call check_cuda(ierr, 'cudaStreamSynchronize in solve_reduced_exact_cuda')

    ! Slot k's rank's rows go to all_rows(2*nl*k + 1 : 2*nl*(k + 1))
    all_rows(2*nl*slot + 1:2*nl*(slot + 1)) = send_rows(1:2*nl)

#ifdef MPI
    if (allocated(req)) then
      if (size(req) < 2*ns) deallocate (req)
    end if
    if (.not. allocated(req)) allocate (req(2*ns))
    n_req = 0
    do k = 0, ns - 1
      if (k == slot) cycle
      n_req = n_req + 1
      call MPI_Irecv(all_rows(2*nl*k + 1:2*nl*(k + 1)), 2*nl, MPI_X3D2_DP, &
                     tdsops%reduced%src(k), tag, comm, req(n_req), ierr)
      call check_mpi(ierr, 'MPI_Irecv in solve_reduced_exact_cuda')
    end do
    do i = 1, size(tdsops%reduced%dst)
      n_req = n_req + 1
      call MPI_Isend(send_rows, 2*nl, MPI_X3D2_DP, tdsops%reduced%dst(i), &
                     tag, comm, req(n_req), ierr)
      call check_mpi(ierr, 'MPI_Isend in solve_reduced_exact_cuda')
    end do
    call MPI_Waitall(n_req, req, MPI_STATUSES_IGNORE, ierr)
    call check_mpi(ierr, 'MPI_Waitall in solve_reduced_exact_cuda')
#endif

    call solve_reduced_lines<<<blocks, threads>>>( & !&
      x_s, x_e, all_rows, &
      tdsops%reduced_lo_dev, tdsops%reduced_den_dev, &
      tdsops%reduced_cp_dev, tdsops%reduced_z_dev, &
      tdsops%reduced%corner_g, tdsops%reduced%zfac, ns, slot, nl &
      )

  end subroutine solve_reduced_exact_cuda

end module m_cuda_dist_reduced
