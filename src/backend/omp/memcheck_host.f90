module m_omp_memcheck_device
  !! The OpenMP host device of x3d2-memcheck: the host memory readings of
  !! Linux, in the procedure set of m_cuda_memcheck_device. The 2decomp
  !! shape functions of the Poisson buffers are here too.
  use m_common, only: i8, nbytes
  use m_base_case, only: base_case_t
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

  !> What one FFT probe returned. The OpenMP device has no probe yet.
  type :: probe_result_t
    logical :: ok = .false.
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
    class(omp_memcheck_device_t), intent(in) :: self
    integer, intent(in) :: num_gpus
    integer(i8) :: nbytes8

    nbytes8 = self%start_rss_bytes
  end function overhead_query_bytes

  function probe_ran(self) result(ran)
    class(omp_memcheck_device_t), intent(in) :: self
    logical :: ran

    ran = .false.
  end function probe_ran

  subroutine ensure_probe(self, bc_is_100, bc_is_110, cdims, try_full)
    class(omp_memcheck_device_t), intent(inout) :: self
    logical, intent(in) :: bc_is_100, bc_is_110, try_full
    integer, intent(in) :: cdims(3)
  end subroutine ensure_probe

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
    !! split has more than one rank, and the real buffers of the BC. The
    !! 2decomp transpose buffers and the FFTW plans stay out of this term.
    logical, intent(in) :: bc_is_010, bc_is_100, bc_is_11x, stretched_y
    integer, intent(in) :: cdims(3), num_ranks
    integer(i8) :: nbytes8

    integer :: n_spec(3), n_pair(3)
    integer(i8) :: slab, pair, real_slab, nz_loc
    integer :: y_whole, f(3)

    n_spec = omp_fft_spectral_dims(bc_is_100, bc_is_11x, cdims, num_ranks)
    slab = spectral_slab_bytes(n_spec)
    nbytes8 = 2_i8*slab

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
