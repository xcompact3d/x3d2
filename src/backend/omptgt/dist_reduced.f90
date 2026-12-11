module m_omptgt_dist_reduced
  !! Exact solve of the reduced system of the distributed solver on the
  !! device for the OpenMP target backend, following
  !! cuda/dist_reduced.f90 (see m_dist_reduced for the system and the
  !! window of ranks it solves). Each rank packs its first and last values
  !! after the first phase into one buffer and sends it to the ranks whose
  !! systems hold it, straight from device memory. The messages are
  !! point-to-point, the same GPU-aware MPI path the halo exchange of
  !! m_omptgt_sendrecv takes, which also keeps them out of collectives:
  !! Open MPI's UCC collectives read omp_target_alloc buffers as host memory
  !! and crash, while UCX's point-to-point path recognises them with
  !! UCX_MEMTYPE_CACHE=n. The system is then solved one line per iteration,
  !! with the factorisation made when the operator was set up. Nothing goes
  !! through the host.
  use, intrinsic :: iso_c_binding, only: c_loc
  use m_mpi, only: MPI_STATUSES_IGNORE, MPI_Irecv, MPI_Isend, MPI_Waitall

  use m_common, only: dp, MPI_X3D2_DP
  use m_logger, only: abort_run, check_mpi
  use m_mesh_content, only: par_t
  use m_dist_reduced, only: direction_comm
  use m_omptgt_common, only: SZ, dev_alloc, dev_free, device_sync, &
                             memcpy_d2d
  use m_omptgt_kernels_dist, only: pack_reduced_rows, solve_reduced_lines
  use m_omptgt_tdsops, only: omptgt_tdsops_t

  implicit none

  private
  public :: solve_reduced_exact_omptgt

  !> This rank's packed rows and the gathered rows of every slot, kept
  !! between calls so that the solve every step does not allocate. Each only
  !! grows, on its own: one decomposed direction can have more lines and
  !! another more lines times ranks, and the kernels and the gather use only
  !! the first 2*nl and 2*nl*ns
  real(dp), pointer, contiguous, save :: send_rows(:) => null(), &
                                         all_rows(:) => null()
  !> The requests of the gather, kept for the same reason. An automatic
  !! array would not do: nvfortran puts those on the heap as well
  integer, allocatable, save :: req(:)

contains

  subroutine solve_reduced_exact_omptgt(x_s, x_e, d_s, d_e, tdsops, par, &
                                        dir, n_groups)
    !! x_s and x_e get this rank's first and last unknowns of the first
    !! n_groups groups of lines, from d_s and d_e, the first and last values
    !! after the first phase. Line l must be the same physical line on every
    !! rank along dir.
    implicit none

    real(dp), pointer, contiguous, dimension(:, :, :), intent(in) :: &
      x_s, x_e, d_s, d_e
    type(omptgt_tdsops_t), intent(in) :: tdsops
    type(par_t), intent(in) :: par
    integer, intent(in) :: dir, n_groups

    integer :: ns, nl, slot, comm, k, i, n_req, ierr
    logical :: grow_send, grow_all
    integer, parameter :: tag = 0

    nl = SZ*n_groups
    if (tdsops%reduced%nproc /= par%nproc_dir(dir) &
        .or. tdsops%reduced%me /= par%nrank_dir(dir)) &
      call abort_run('solve_reduced_exact_omptgt: the reduced system was '// &
                     'not factorised for this rank layout.')
    ns = tdsops%reduced%m/2
    slot = tdsops%reduced%slot

    grow_send = .not. associated(send_rows)
    if (.not. grow_send) grow_send = size(send_rows) < 2*nl
    grow_all = .not. associated(all_rows)
    if (.not. grow_all) grow_all = size(all_rows) < 2*nl*ns
    if (grow_send .or. grow_all) then
      ! The previous solve_reduced_lines may still be reading all_rows
      ! (see device_sync), and omp_target_free need not wait for it
      call device_sync()
      if (grow_send) then
        call dev_free(send_rows)
        call dev_alloc(send_rows, 2*nl)
      end if
      if (grow_all) then
        call dev_free(all_rows)
        call dev_alloc(all_rows, 2*nl*ns)
      end if
    end if

    comm = direction_comm(par, dir)

    call pack_reduced_rows(send_rows, d_s, d_e, n_groups)

    ! The packing must be complete before MPI reads device memory
    call device_sync()

    ! Slot k's rank's rows go to all_rows(2*nl*k + 1 : 2*nl*(k + 1))
    call memcpy_d2d(c_loc(all_rows(2*nl*slot + 1)), c_loc(send_rows), 2*nl)

#ifdef MPI
    if (allocated(req)) then
      if (size(req) < 2*ns) deallocate (req)
    end if
    if (.not. allocated(req)) allocate (req(2*ns))
    n_req = 0
    do k = 0, ns - 1
      if (k == slot) cycle
      n_req = n_req + 1
      call MPI_Irecv(all_rows(2*nl*k + 1), 2*nl, MPI_X3D2_DP, &
                     tdsops%reduced%src(k), tag, comm, req(n_req), ierr)
      call check_mpi(ierr, 'MPI_Irecv in solve_reduced_exact_omptgt')
    end do
    do i = 1, size(tdsops%reduced%dst)
      n_req = n_req + 1
      call MPI_Isend(send_rows, 2*nl, MPI_X3D2_DP, tdsops%reduced%dst(i), &
                     tag, comm, req(n_req), ierr)
      call check_mpi(ierr, 'MPI_Isend in solve_reduced_exact_omptgt')
    end do
    call MPI_Waitall(n_req, req, MPI_STATUSES_IGNORE, ierr)
    call check_mpi(ierr, 'MPI_Waitall in solve_reduced_exact_omptgt')
#endif

    call solve_reduced_lines( &
      x_s, x_e, all_rows, tdsops%reduced_lo_dev, tdsops%reduced_den_dev, &
      tdsops%reduced_cp_dev, tdsops%reduced_z_dev, tdsops%reduced%corner_g, &
      tdsops%reduced%zfac, ns, slot, n_groups &
      )

  end subroutine solve_reduced_exact_omptgt

end module m_omptgt_dist_reduced
