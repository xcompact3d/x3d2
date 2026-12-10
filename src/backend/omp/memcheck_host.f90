module m_omp_memcheck_device
  !! The OpenMP host device of x3d2-memcheck: the host memory readings of
  !! Linux, in the procedure set of m_cuda_memcheck_device. The 2decomp
  !! shape functions of the Poisson buffers are here too.
  use m_common, only: dp, i8, nbytes, get_argument, DIR_C
  use m_base_case, only: base_case_t
  use m_field, only: field_t
  use m_config, only: domain_config_t, solver_config_t
  use m_logger, only: log_info
  use m_mesh, only: mesh_t
  use m_backend_setup, only: backend_setup_t, poisson_uses_2decomp
  use m_tdsops, only: dirps_t
  use m_tdsops_setup, only: allocate_tdsops
  use m_poisson_fft, only: poisson_fft_t
#ifdef WITH_2DECOMPFFT
  use decomp_2d, only: decomp_2d_finalize
  use decomp_2d_fft, only: decomp_2d_fft_finalize
  use m_omp_poisson_fft, only: create_omp_poisson_fft
#endif
  use m_omp_common, only: SZ
  use m_memory_estimate, only: spectral_slab_bytes, stretched_y_matrix_bytes
  use m_poisson_fft, only: spectral_dirs
  implicit none

  private
  public :: omp_memcheck_device_t, omp_fft_decomp_reason, &
            omp_fft_spectral_dims, omp_poisson_buffer_bytes, &
            foreign_start_ok, foreign_start_nproc, foreign_start_bytes, &
            foreign_worst, foreign_nproc_last, foreign_valid

  !> The host has no other-process attribution: the values keep the report
  !> from skipping.
  logical, save, protected :: foreign_start_ok = .true.
  integer, save, protected :: foreign_start_nproc = 0, foreign_nproc_last = 0
  integer(i8), save, protected :: foreign_start_bytes = 0_i8, &
                                  foreign_worst = 0_i8
  logical, save, protected :: foreign_valid = .true.

  !> What the FFT probe returned. fft_bytes is the rise of the peak resident
  !> set size while the Poisson FFT object is built, without the Poisson
  !> buffers the estimate counts in its spectral term: the FFT work arrays
  !> and the FFTW plans.
  type :: probe_result_t
    logical :: ok = .false.
    integer(i8) :: fft_bytes = 0_i8
    integer(i8) :: worksize = 0_i8, heap = 0_i8, xtdesc = 0_i8, context = 0_i8
    logical :: used_cufftmp = .false.
  end type probe_result_t

  type :: omp_memcheck_device_t
    private
    type(probe_result_t), public :: probe
    logical, public :: full_failed = .false.
    integer, public :: full_failed_stat = 0
    integer(i8), public :: plan_need_bytes = 0_i8
    logical, public :: heap_predicted = .false.
    logical :: full_tried = .false.
    !> The resident set size at init.
    integer(i8) :: start_rss_bytes = 0_i8
  contains
    procedure :: init
    procedure :: mem_info
    procedure :: context_bytes
    procedure :: sz => pencil_size
    procedure :: overhead_floor_bytes
    procedure :: overhead_query_bytes
    procedure :: probe_ran
    procedure :: ensure_probe
    procedure :: query_plan_need
    procedure :: use_predicted_heap
    procedure :: heap_bytes
    procedure :: capture_solver_info
    procedure :: footprint_bytes
    procedure :: fft_path_known
    procedure :: uses_distributed_fft
  end type omp_memcheck_device_t

contains

  function read_proc_kb(path, key) result(nbytes8)
    !! The value in bytes of the line "key: N kB" of a /proc file, or -1 when
    !! the file or the key is missing.
    character(len=*), intent(in) :: path, key
    integer(i8) :: nbytes8

    character(len=256) :: line
    integer :: unit_n, ios
    integer(i8) :: kb

    nbytes8 = -1_i8
    open (newunit=unit_n, file=path, status='old', action='read', iostat=ios)
    if (ios /= 0) return
    do
      read (unit_n, '(a)', iostat=ios) line
      if (ios /= 0) exit
      if (line(1:len(key) + 1) == key//':') then
        read (line(len(key) + 2:), *, iostat=ios) kb
        if (ios == 0) nbytes8 = kb*1024_i8
        exit
      end if
    end do
    close (unit_n)
  end function read_proc_kb

  subroutine init(self, ok, msg)
    class(omp_memcheck_device_t), intent(inout) :: self
    logical, intent(out) :: ok
    character(len=*), intent(out) :: msg

    msg = ''
    self%start_rss_bytes = read_proc_kb('/proc/self/status', 'VmRSS')
    ok = self%start_rss_bytes >= 0_i8 .and. &
         read_proc_kb('/proc/self/status', 'VmHWM') >= 0_i8 .and. &
         read_proc_kb('/proc/meminfo', 'MemTotal') >= 0_i8
    if (.not. ok) msg = 'x3d2-memcheck: /proc/self/status or /proc/meminfo &
                        &is not readable (Linux only)'
  end subroutine init

  subroutine mem_info(self, total_bytes, free_bytes)
    !! The host RAM: MemTotal and MemAvailable.
    class(omp_memcheck_device_t), intent(in) :: self
    integer(i8), intent(out) :: total_bytes, free_bytes

    total_bytes = read_proc_kb('/proc/meminfo', 'MemTotal')
    free_bytes = read_proc_kb('/proc/meminfo', 'MemAvailable')
  end subroutine mem_info

  function context_bytes(self) result(nbytes8)
    !! The resident set size at init.
    class(omp_memcheck_device_t), intent(in) :: self
    integer(i8) :: nbytes8

    nbytes8 = self%start_rss_bytes
  end function context_bytes

  function pencil_size(self) result(n)
    class(omp_memcheck_device_t), intent(in) :: self
    integer :: n

    n = SZ
  end function pencil_size

  function overhead_floor_bytes(self, num_gpus, bc_is_110) result(nbytes8)
    !! The formula overhead: the resident set size at init, whatever the
    !! rank count.
    class(omp_memcheck_device_t), intent(in) :: self
    integer, intent(in) :: num_gpus
    logical, intent(in) :: bc_is_110
    integer(i8) :: nbytes8

    nbytes8 = self%start_rss_bytes
  end function overhead_floor_bytes

  function overhead_query_bytes(self, num_gpus) result(nbytes8)
    !! The overhead at num_ranks ranks from the full-grid probe, once
    !! probe_ran: the resident set size at init plus the FFT work arrays
    !! and FFTW plans of the probe, which shrink with the pencil as
    !! the heap of the CUDA probe does.
    class(omp_memcheck_device_t), intent(in) :: self
    integer, intent(in) :: num_gpus
    integer(i8) :: nbytes8

    nbytes8 = self%start_rss_bytes + &
              int(real(self%probe%fft_bytes, dp)/real(num_gpus, dp), i8)
  end function overhead_query_bytes

  function probe_ran(self) result(ran)
    class(omp_memcheck_device_t), intent(in) :: self
    logical :: ran

    ran = self%probe%ok
  end function probe_ran

  subroutine ensure_probe(self, bc_is_100, bc_is_110, cdims, try_full)
    !! Runs the FFT probe in this process, once, when try_full is set: the
    !! Poisson FFT object of the solver on the whole global grid, one rank.
    !! There is no calibration probe, the first call with try_full false does
    !! nothing. A probe that cannot read the peak resident set size leaves
    !! probe_ran false and sets full_failed.
    class(omp_memcheck_device_t), intent(inout) :: self
    logical, intent(in) :: bc_is_100, bc_is_110, try_full
    integer, intent(in) :: cdims(3)
    type(probe_result_t) :: res
    integer :: stat

    if (.not. try_full .or. self%full_tried) return
    self%full_tried = .true.
    call run_probe(self, bc_is_100, bc_is_110, cdims, res, stat)
    if (res%ok) then
      self%probe = res
    else
      self%full_failed = .true.
      self%full_failed_stat = stat
    end if
  end subroutine ensure_probe

  subroutine run_probe(self, bc_is_100, bc_is_110, cdims, res, stat)
    !! Builds the Poisson FFT object of the solver for the input file, as
    !! the solver does: the mesh of the real build, the tdsops and then
    !! create_omp_poisson_fft. The peak of the resident set size is reset
    !! just before the object is built and one solve on two zero blocks runs
    !! after it, so the rise of the peak over the resident set size at that
    !! point is what the object takes at its peak. The Poisson
    !! buffers of the spectral term of the estimate are part of that rise,
    !! and omp_poisson_buffer_bytes for one rank takes them out, so the
    !! estimate counts them once. The 2decomp state is finalised on return,
    !! the real build starts it again. stat is 1 when the peak cannot be
    !! reset or read, 2 when the build has no 2decomp and 3 when the
    !! Poisson solver is not FFT.
    class(omp_memcheck_device_t), intent(in) :: self
    logical, intent(in) :: bc_is_100, bc_is_110
    integer, intent(in) :: cdims(3)
    type(probe_result_t), intent(out) :: res
    integer, intent(out) :: stat
#ifdef WITH_2DECOMPFFT
    type(domain_config_t) :: domain_cfg
    type(solver_config_t) :: solver_cfg
    type(mesh_t), target :: mesh
    type(backend_setup_t), target :: setup
    type(dirps_t), target :: xdirps, ydirps, zdirps
    class(poisson_fft_t), pointer :: poisson
    class(field_t), pointer :: f, temp
    integer(i8) :: rss_before, peak, modelled
    logical :: bc_is_010, stretched_y
    character(len=160) :: msg
    integer :: unit_n, ios, ios_close

    stat = 0
    call domain_cfg%read(nml_file=get_argument(1))
    call solver_cfg%read(nml_file=get_argument(1))
    if (trim(solver_cfg%poisson_solver_type) /= 'FFT') then
      stat = 3
      return
    end if
    mesh = mesh_t(domain_cfg%dims_global, [1, 1, 1], &
                  domain_cfg%L_global, domain_cfg%BC_x, domain_cfg%BC_y, &
                  domain_cfg%BC_z, domain_cfg%stretching, domain_cfg%beta, &
                  use_2decomp=poisson_uses_2decomp( &
                  solver_cfg%poisson_solver_type))
    call setup%init(mesh)
    xdirps%dir = 1
    ydirps%dir = 2
    zdirps%dir = 3
    call allocate_tdsops(xdirps, setup%backend, mesh, &
                         solver_cfg%der1st_scheme, solver_cfg%der2nd_scheme, &
                         solver_cfg%interpl_scheme, &
                         solver_cfg%stagder_scheme, solver_cfg%c_nu, &
                         solver_cfg%nu0_nu)
    call allocate_tdsops(ydirps, setup%backend, mesh, &
                         solver_cfg%der1st_scheme, solver_cfg%der2nd_scheme, &
                         solver_cfg%interpl_scheme, &
                         solver_cfg%stagder_scheme, solver_cfg%c_nu, &
                         solver_cfg%nu0_nu)
    call allocate_tdsops(zdirps, setup%backend, mesh, &
                         solver_cfg%der1st_scheme, solver_cfg%der2nd_scheme, &
                         solver_cfg%interpl_scheme, &
                         solver_cfg%stagder_scheme, solver_cfg%c_nu, &
                         solver_cfg%nu0_nu)

    ! The two blocks of one solve, resident before the peak is reset: the
    ! estimate counts them in its fields term.
    f => setup%allocator%get_block(DIR_C)
    temp => setup%allocator%get_block(DIR_C)
    f%data = 0._dp
    temp%data = 0._dp

    ! The value 5 of clear_refs resets the peak resident set size.
    open (newunit=unit_n, file='/proc/self/clear_refs', status='old', &
          action='write', iostat=ios)
    if (ios == 0) then
      write (unit_n, '(a)', iostat=ios) '5'
      close (unit_n, iostat=ios_close)
      if (ios == 0) ios = ios_close
    end if
    rss_before = read_proc_kb('/proc/self/status', 'VmRSS')
    if (ios /= 0 .or. rss_before < 0_i8) then
      stat = 1
      call setup%allocator%release_block(f)
      call setup%allocator%release_block(temp)
      call setup%allocator%destroy()
      call decomp_2d_finalize()
      return
    end if

    call create_omp_poisson_fft(poisson, mesh, xdirps, ydirps, zdirps, &
                                solver_cfg%lowmem_fft)
    ! One solve makes the buffers of the object resident: the pages of an
    ! allocation count in the resident set size only once they are touched.
    call poisson%solve_poisson(f, temp)
    peak = read_proc_kb('/proc/self/status', 'VmHWM')
    call setup%allocator%release_block(f)
    call setup%allocator%release_block(temp)
    call setup%allocator%destroy()
    deallocate (poisson)
    call decomp_2d_fft_finalize()
    call decomp_2d_finalize()
    if (peak < 0_i8) then
      stat = 1
      return
    end if

    bc_is_010 = mesh%grid%periodic_BC(1) .and. &
                .not. mesh%grid%periodic_BC(2) .and. &
                mesh%grid%periodic_BC(3)
    stretched_y = bc_is_010 .and. trim(domain_cfg%stretching(2)) /= 'uniform'
    modelled = omp_poisson_buffer_bytes(bc_is_010, bc_is_100, bc_is_110, &
                                        stretched_y, cdims, 1)
    res%fft_bytes = max(peak - rss_before - modelled, 0_i8)
    res%context = self%start_rss_bytes
    res%ok = .true.
    write (msg, '(a,f0.2,a,f0.2,a,f0.2,a)') 'FFT probe: the peak rose by ', &
      real(peak - rss_before, dp)/1024._dp**3, ' GiB, the Poisson buffers &
      &are ', real(modelled, dp)/1024._dp**3, ' GiB, 2decomp and FFTW take ', &
      real(res%fft_bytes, dp)/1024._dp**3, ' GiB.'
    call log_info(trim(msg))
#else
    stat = 2
#endif
  end subroutine run_probe

  subroutine query_plan_need(self, bc_is_100, bc_is_110, cdims, &
                             spectral_bytes, stat)
    class(omp_memcheck_device_t), intent(inout) :: self
    logical, intent(in) :: bc_is_100, bc_is_110
    integer, intent(in) :: cdims(3)
    integer(i8), intent(in) :: spectral_bytes
    integer, intent(out) :: stat

    stat = 0
  end subroutine query_plan_need

  subroutine use_predicted_heap(self)
    class(omp_memcheck_device_t), intent(inout) :: self
  end subroutine use_predicted_heap

  function heap_bytes(self) result(nbytes8)
    class(omp_memcheck_device_t), intent(in) :: self
    integer(i8) :: nbytes8

    nbytes8 = 0_i8
  end function heap_bytes

  subroutine capture_solver_info(self, flow_case)
    class(omp_memcheck_device_t), intent(inout) :: self
    class(base_case_t), intent(in) :: flow_case
  end subroutine capture_solver_info

  function footprint_bytes(self, free_end_bytes) result(nbytes8)
    !! The peak resident set size of the process after the substep, the host
    !! RAM of the rank including what it held at init, as the CUDA footprint
    !! includes its context. free_end_bytes is not used: the host reads VmHWM.
    class(omp_memcheck_device_t), intent(in) :: self
    integer(i8), intent(in) :: free_end_bytes
    integer(i8) :: nbytes8

    nbytes8 = read_proc_kb('/proc/self/status', 'VmHWM')
  end function footprint_bytes

  function fft_path_known(self) result(known)
    class(omp_memcheck_device_t), intent(in) :: self
    logical :: known

    known = .false.
  end function fft_path_known

  function uses_distributed_fft(self) result(distributed)
    class(omp_memcheck_device_t), intent(in) :: self
    logical :: distributed

    distributed = .false.
  end function uses_distributed_fft

  pure function omp_fft_decomp_reason(bc_is_010, bc_is_11x, stretching_y, &
                                      cdims, num_ranks) result(reason)
    !! The reason the OpenMP solver cannot run the input on the z split
    !! nproc_dir = [1, 1, num_ranks] with the cell dimensions cdims, blank
    !! when it can. The 11x case needs the z cells to divide by the ranks, as
    !! the check in init_buffers_110 of backend/omp/poisson_fft.f90. The init
    !! of that file also aborts on a y stretching other than top-bottom, and
    !! on a stretched 010 case with an odd y cell count, and on a y stretching
    !! with any BC other than 010, as base_init of poisson_fft.f90.
    logical, intent(in) :: bc_is_010, bc_is_11x
    character(len=*), intent(in) :: stretching_y
    integer, intent(in) :: cdims(3), num_ranks
    character(len=96) :: reason

    reason = ''
    if (trim(stretching_y) /= 'uniform' .and. .not. bc_is_010) then
      reason = 'y stretching needs periodic x and z and non-periodic y &
               &(010)'
    else if (trim(stretching_y) /= 'uniform' .and. &
             trim(stretching_y) /= 'top-bottom') then
      reason = 'the OpenMP solver has only top-bottom y stretching'
    else if (trim(stretching_y) /= 'uniform' .and. bc_is_010 .and. &
             mod(cdims(2), 2) == 1) then
      reason = 'the OpenMP 010 solver needs an odd y vertex count when y &
               &is stretched'
    else if (bc_is_11x .and. num_ranks > 1 .and. &
             mod(cdims(3), num_ranks) /= 0) then
      reason = 'The 110 and 111 cases need the z cells to divide by the &
               &number of ranks.'
    end if
  end function omp_fft_decomp_reason

  pure function omp_fft_spectral_dims(bc_is_100, bc_is_11x, cdims, &
                                      num_ranks) result(n_spec)
    !! The z-pencil of the spectral slab of the 2decomp plan, for the z split
    !! [1, 1, num_ranks]. The plan runs on the cell grid permuted by
    !! spectral_dirs (m_poisson_fft), with r2c along dim1. The z-pencil keeps
    !! dim1 and dim3 whole and splits dim2 over the ranks, the largest share
    !! being the one that counts.
    logical, intent(in) :: bc_is_100, bc_is_11x
    integer, intent(in) :: cdims(3), num_ranks
    integer :: n_spec(3)
    integer :: f(3)

    f = cdims(bc_spectral_dirs(bc_is_100, bc_is_11x))
    n_spec = [f(1)/2 + 1, (f(2) + num_ranks - 1)/num_ranks, f(3)]
  end function omp_fft_spectral_dims

  pure function bc_spectral_dirs(bc_is_100, bc_is_11x) result(dirs)
    !! The spectral_dirs of m_poisson_fft for the BC class of the flags.
    logical, intent(in) :: bc_is_100, bc_is_11x
    integer :: dirs(3)

    if (bc_is_100) then
      dirs = spectral_dirs('100')
    else if (bc_is_11x) then
      dirs = spectral_dirs('110')
    else
      dirs = spectral_dirs('000')
    end if
  end function bc_spectral_dirs

  pure function omp_poisson_buffer_bytes(bc_is_010, bc_is_100, bc_is_11x, &
                                         stretched_y, cdims, num_ranks) &
    result(nbytes8)
    !! The Poisson buffers of the OpenMP solver for nproc_dir = [1, 1,
    !! num_ranks]: c_x and waves, the pair buffers of the y-pencil when the z
    !! split has more than one rank, and the real buffers of the BC. On more
    !! than one rank it holds the 2decomp work1_c and work2_c too, which the
    !! transposes skip on one rank. The FFTW plans stay out of this term.
    logical, intent(in) :: bc_is_010, bc_is_100, bc_is_11x, stretched_y
    integer, intent(in) :: cdims(3), num_ranks
    integer(i8) :: nbytes8

    integer :: n_spec(3), n_pair(3)
    integer(i8) :: slab, pair, real_slab, nz_loc
    integer :: y_whole, f(3)

    n_spec = omp_fft_spectral_dims(bc_is_100, bc_is_11x, cdims, num_ranks)
    slab = spectral_slab_bytes(n_spec)
    nbytes8 = 2_i8*slab
    if (num_ranks > 1) nbytes8 = nbytes8 + 2_i8*slab

    ! The y-pencil of the spectral slab: dim2 whole, dim3 split.
    ! dim2 of the spectral layout stays whole in the y-pencil.
    f = cdims(bc_spectral_dirs(bc_is_100, bc_is_11x))
    y_whole = f(2)
    n_pair = [n_spec(1), y_whole, &
              (n_spec(3) + num_ranks - 1)/num_ranks]
    pair = spectral_slab_bytes(n_pair)
    ! One rank slab of real cells, in the x-pencil of the cell grid.
    nz_loc = (cdims(3) + num_ranks - 1)/num_ranks
    real_slab = int(cdims(1), i8)*cdims(2)*nz_loc*nbytes

    if (bc_is_100) then
      if (num_ranks > 1) nbytes8 = nbytes8 + 2_i8*pair
      nbytes8 = nbytes8 + real_slab
    else if (bc_is_11x) then
      nbytes8 = nbytes8 + real_slab
      if (num_ranks > 1) nbytes8 = nbytes8 + pair + 3_i8*real_slab
    else if (bc_is_010) then
      if (num_ranks > 1) nbytes8 = nbytes8 + 2_i8*pair
      ! a_odd_re, a_odd_im, a_even_re and a_even_im, 5 diagonals, on the
      ! block of the stretched solve (the y-pencil on more than one rank).
      if (stretched_y) then
        if (num_ranks > 1) then
          nbytes8 = nbytes8 + stretched_y_matrix_bytes( &
                    .true., 'top-bottom', .true., n_pair)
        else
          nbytes8 = nbytes8 + stretched_y_matrix_bytes( &
                    .true., 'top-bottom', .true., n_spec)
        end if
      end if
    end if
  end function omp_poisson_buffer_bytes

end module m_omp_memcheck_device
