module m_memcheck_report
  !! Printed report of x3d2-memcheck: header, tables and verdict lines.
  use m_common, only: dp, i8, is_sp
#ifdef CUDA
  use m_cuda_memcheck_device, only: foreign_start_ok, foreign_start_nproc, &
                                    foreign_start_bytes, foreign_worst, &
                                    foreign_nproc_last, foreign_valid
#else
  use m_omp_memcheck_device, only: foreign_start_ok, foreign_start_nproc, &
                                   foreign_start_bytes, foreign_worst, &
                                   foreign_nproc_last, foreign_valid
#endif
  use m_logger, only: log_info
  use m_memcheck_context, only: memcheck_ctx_t
  use m_memory_estimate, only: gpu_io_staging_bytes, gpu_io_staging_parts
  use m_memcheck_estimate, only: to_gib, num_gpus_unsupported_reason, &
                                 requested_unsupported_reason, &
                                 estimate_for_num_gpus, prepare_probe, &
                                 basis_extrapolated, &
                                 basis_formula, basis_predicted, basis_name
  implicit none

  private
  public :: report, n_gpu_list, print_rule, print_table_header, &
            print_table_row, print_requested_line, card_shared_skip

  !> The GPU counts of the table. The CUDA backend only supports nproc_dir =
  !> [1,1,num_gpus].
  integer, parameter :: n_gpu_list(4) = [1, 2, 4, 8]

  !> A change of the memory of the other processes on the card above this
  !> skips the measurement. 128 MiB is the plan decision for issue #458. It
  !> is above the NVML reporting noise and the idle CHECK error (0.01 to 0.04
  !> GiB), and below the 1.5 GiB churn seen on the typhoon runner.
  integer(i8), parameter :: FOREIGN_SKIP_BYTES = 128_i8*1024_i8*1024_i8
  logical, save :: skip_printed = .false.

  !> The words of the printed text: a GPU and its card on CUDA, a rank and
  !> the host RAM on OpenMP.
#ifdef CUDA
  character(len=*), parameter :: w_dev = 'GPU', w_mem = 'card'
  character(len=*), parameter :: w_mem_cap = 'Card memory'
#else
  character(len=*), parameter :: w_dev = 'rank', w_mem = 'host RAM'
  character(len=*), parameter :: w_mem_cap = 'Host RAM'
#endif

contains

  function card_shared_skip(emit_line) result(skipped)
    !! True when another process changes its card memory by more than 128 MiB
    !! or an NVML sample fails. Log the skip line once when emit_line is true
    logical, intent(in) :: emit_line
    logical :: skipped
    character(len=16) :: delta_buf
    character(len=256) :: line_buf

    skipped = .not. foreign_valid .or. abs(foreign_worst) > FOREIGN_SKIP_BYTES
    if (.not. skipped .or. .not. emit_line .or. skip_printed) return
    skip_printed = .true.
    if (.not. foreign_valid) then
      call log_info('CHECK skipped: GPU process attribution unavailable')
      return
    end if
    write (delta_buf, '(sp,f8.2)') to_gib(foreign_worst)
    write (line_buf, '(a,a,a,i0,a,i0,a)') &
      'CHECK skipped: card shared, other GPU processes changed by ', &
      trim(adjustl(delta_buf)), ' GiB (', foreign_start_nproc, &
      ' at start, ', foreign_nproc_last, ' at end)'
    call log_info(trim(line_buf))
  end function card_shared_skip

  subroutine print_rule(fill)
    !! A separator line of 60 characters.
    character(len=1), intent(in) :: fill

    call log_info(repeat(fill, 60))
  end subroutine print_rule

  subroutine print_table_header()
    character(len=14) :: hdr_grid
    character(len=12) :: hdr_basis
    character(len=256) :: line_buf

    ! Fixed-length variables left-justify the headers, as the rows do.
    hdr_grid = 'local grid'
    hdr_basis = 'basis'
    write (line_buf, '(a,a8,a,a14,a,a9,a,a8,a,a8,a,a6,a,a12,a,a)') &
      ' ', 'num_gpus', &
      ' | ', hdr_grid, ' | ', 'workspace', ' | ', 'overhead', ' | ', &
      'per-'//w_dev, ' | ', '%', ' | ', hdr_basis, ' | ', 'verdict'
    call log_info(trim(line_buf))
  end subroutine print_table_header

  subroutine print_table_row(num_gpus, local_dims, workspace_gib, &
                             overhead_gib, per_gpu_gib, pct_denominator_gib, &
                             basis, verdict)
    !! One table row. basis is the mark of the overhead (see basis_name).
    integer, intent(in) :: num_gpus, local_dims(3)
    real(dp), intent(in) :: workspace_gib, overhead_gib, per_gpu_gib, &
                            pct_denominator_gib
    character(*), intent(in) :: basis, verdict

    character(len=14) :: local_grid_str
    character(len=256) :: line_buf

    local_grid_str = ''
    write (local_grid_str, '(i0,a,i0,a,i0)') local_dims(1), 'x', &
      local_dims(2), 'x', local_dims(3)
    write (line_buf, '(a,i8,a,a,a,f9.2,a,f8.2,a,f8.2,a,f5.1,a,a12,a,a)') &
      ' ', num_gpus, &
      ' | ', adjustl(local_grid_str), ' | ', workspace_gib, ' | ', &
      overhead_gib, ' | ', per_gpu_gib, ' | ', &
      100._dp*per_gpu_gib/pct_denominator_gib, '% | ', basis, ' | ', &
      trim(verdict)
    call log_info(trim(line_buf))
  end subroutine print_table_row

  subroutine print_io_staging_line(ctx)
    !! The IO staging line of the header: the term at num_gpus=1, or why none.
    type(memcheck_ctx_t), intent(in) :: ctx
    real(dp) :: mib
    logical :: snapshot_active, checkpoint_active
    character(len=64) :: what, io_none_reason
    integer(i8) :: io_ng1_bytes
    character(len=256) :: line_buf

    io_ng1_bytes = gpu_io_staging_bytes(ctx%gdims, ctx%checkpoint_cfg, &
                                        ctx%gpu_io_device_write)
    call gpu_io_staging_parts(ctx%checkpoint_cfg, snapshot_active, &
                              checkpoint_active)
    if (io_ng1_bytes > 0_i8) then
      mib = to_gib(io_ng1_bytes)*1024._dp
      if (snapshot_active .and. checkpoint_active) then
        what = 'snapshot at unit stride + checkpoint'
      else if (checkpoint_active) then
        what = 'checkpoint'
      else
        what = 'snapshot at unit stride'
      end if
      if (.not. checkpoint_active .and. ctx%checkpoint_cfg%snapshot_sp .and. &
          .not. is_sp .and. snapshot_active) what = trim(what)//' (sp)'
      write (line_buf, '(a,f0.1,a,a,a,a,a)') &
        'GPU-aware IO staging: ', mib, &
        ' MiB/'//w_dev//' at num_gpus=1 (write mode ', &
        trim(ctx%gpu_io_mode_name), ', ', trim(what), ')'
      call log_info(trim(line_buf))
    else
      if (.not. ctx%gpu_io_device_write) then
        io_none_reason = trim(ctx%gpu_io_reason)
      else if (ctx%checkpoint_cfg%snapshot_freq > 0 .and. &
               .not. snapshot_active .and. .not. checkpoint_active) then
        io_none_reason = 'snapshot striding falls back to host path'
      else
        io_none_reason = 'no unit-stride snapshot and no checkpoint enabled'
      end if
      write (line_buf, '(a,a,a)') &
        'GPU-aware IO staging: none (', trim(io_none_reason), &
        ')'
      call log_info(trim(line_buf))
    end if
  end subroutine print_io_staging_line

  subroutine print_requested_line(ctx)
    !! The verdict line of the requested nproc_dir, or why it is not
    !! supported. Sets final_verdict.
    type(memcheck_ctx_t), intent(inout) :: ctx
    integer :: requested_num_gpus
    real(dp) :: requested_gib
    integer :: basis
    character(len=12) :: requested_verdict
    character(len=96) :: reason
    character(len=256) :: line_buf

    requested_num_gpus = ctx%domain_cfg%nproc_dir(3)
    reason = requested_unsupported_reason(ctx)
    if (len_trim(reason) == 0) then
      call estimate_for_num_gpus(ctx, requested_num_gpus, requested_gib, &
                                 basis, requested_verdict)
    end if
    if (len_trim(reason) > 0) then
      write (line_buf, '(a,i0,a,i0,a,i0,a,a,a)') &
        'Requested nproc_dir [', &
        ctx%domain_cfg%nproc_dir(1), ',', ctx%domain_cfg%nproc_dir(2), ',', &
        ctx%domain_cfg%nproc_dir(3), ']: not supported (', trim(reason), ')'
      call log_info(trim(line_buf))
      ctx%final_verdict = 'UNSUPPORTED'
    else
      ctx%final_verdict = requested_verdict
      write (line_buf, '(a,i0,a,f0.2,a,f0.1,a,a)') &
        'Requested nproc_dir gives num_gpus=', requested_num_gpus, ': ', &
        requested_gib, ' GiB/'//w_dev//' (', &
        100._dp*requested_gib/ctx%card_gib, '% of '//w_mem//') - ', &
        trim(ctx%final_verdict)
      call log_info(trim(line_buf))
      if (basis == basis_extrapolated) then
        call log_info('  (num_gpus>1 rows extrapolate the single-GPU probe by &
          &1/num_gpus.)')
      else if (basis == basis_predicted) then
        call log_info('  (FFT heap is predicted: the full-grid probe did not &
          &fit, the plan query gave the workspace size.)')
      else if (basis == basis_formula) then
#ifndef CUDA
        call log_info('  (Formula estimate only: the 2decomp FFT workspace &
          &is not probed.)')
#else
        if (trim(ctx%run_mode) == 'STATIC') then
          call log_info('  (Formula estimate only: --static runs no &
            &full-grid cuFFTMp probe, only a small calibration probe.)')
        else if (trim(requested_verdict) /= 'DOES_NOT_FIT') then
          call log_info('  (FFT workspace is formula-only: the single-GPU &
            &probe did not run or returned a failure status.)')
        else
          call log_info('  (Formula floor only: this input is well over &
            &the limit, no cuFFTMp probe was attempted.)')
        end if
#endif
      end if
    end if
  end subroutine print_requested_line

  subroutine print_num_gpus_table(ctx, smallest_fits)
    !! The estimate table, one row per GPU count. smallest_fits is 0 if
    !! none FITS.
    type(memcheck_ctx_t), intent(inout) :: ctx
    integer, intent(out) :: smallest_fits

    integer :: k, num_gpus, local_dims(3)
    real(dp) :: per_gpu_gib, workspace_gib, overhead_gib, io_gib
    integer :: basis
    logical :: any_extrapolated, any_formula, any_predicted
    character(len=12) :: verdict
    character(len=96) :: reason
    character(len=256) :: line_buf

    call print_table_header()
    smallest_fits = 0
    any_extrapolated = .false.
    any_formula = .false.
    any_predicted = .false.
    do k = 1, size(n_gpu_list)
      num_gpus = n_gpu_list(k)
      reason = num_gpus_unsupported_reason(ctx, num_gpus)
      if (len_trim(reason) > 0) then
        write (line_buf, '(a,i0,a,a,a)') &
          ' ', num_gpus, '     (skipped: ', &
          trim(reason), ')'
        call log_info(trim(line_buf))
        cycle
      end if
      local_dims = [ctx%gdims(1), ctx%gdims(2), ctx%gdims(3)/num_gpus]
      call estimate_for_num_gpus(ctx, num_gpus, per_gpu_gib, basis, verdict, &
                                 workspace_gib, overhead_gib, io_gib)
      ! The estimate can settle the FFT path: ask again.
      reason = num_gpus_unsupported_reason(ctx, num_gpus)
      if (len_trim(reason) > 0) then
        write (line_buf, '(a,i0,a,a,a)') &
          ' ', num_gpus, '     (skipped: ', &
          trim(reason), ')'
        call log_info(trim(line_buf))
        cycle
      end if
      if (num_gpus == 1) then
        ctx%estimate_ng1_gib = per_gpu_gib
        ctx%ng1_verdict = verdict
        ctx%io_staging_ng1_gib = io_gib
      end if
      call print_table_row(num_gpus, local_dims, workspace_gib, overhead_gib, &
                           per_gpu_gib, ctx%card_gib, basis_name(basis), &
                           verdict)
      if (basis == basis_extrapolated) any_extrapolated = .true.
      if (basis == basis_formula) any_formula = .true.
      if (basis == basis_predicted) any_predicted = .true.
      if (smallest_fits == 0 .and. trim(verdict) == 'FITS') &
        smallest_fits = num_gpus
    end do
    call print_rule('-')
    if (any_extrapolated) &
      call log_info('(num_gpus>1 rows extrapolate the single-GPU probe by &
        &1/num_gpus.)')
    if (any_formula) &
      call log_info('(formula-only rows use the formula estimate for the FFT &
        &overhead.)')
    if (any_predicted) &
      call log_info('(predicted rows use the heap predicted by the plan query &
        &for the FFT overhead.)')
  end subroutine print_num_gpus_table

  subroutine report(ctx)
    type(memcheck_ctx_t), intent(inout) :: ctx
    integer :: smallest_fits
    character(len=256) :: line_buf

    call prepare_probe(ctx)
    call print_rule('=')
    write (line_buf, '(a,i0,a,i0,a,i0,a)') &
      'Input grid: ', ctx%gdims(1), 'x', &
      ctx%gdims(2), 'x', ctx%gdims(3)
    call log_info(trim(line_buf))
    write (line_buf, '(a,f0.2,a,f0.2,a)') &
      w_mem_cap//': ', ctx%card_gib, ' GiB (', &
      ctx%card_free_gib, ' GiB free now)'
    call log_info(trim(line_buf))
#ifdef CUDA
    write (line_buf, '(a,f0.2,a)') &
      'CUDA context (used at start): ', &
      to_gib(ctx%device%context_bytes()), ' GiB'
#else
    write (line_buf, '(a,f0.2,a)') &
      'Resident memory at start: ', &
      to_gib(ctx%device%context_bytes()), ' GiB'
#endif
    call log_info(trim(line_buf))
#ifdef CUDA
    if (foreign_start_ok) then
      write (line_buf, '(a,i0,a,f0.2,a)') &
        'Other GPU processes at start: ', foreign_start_nproc, ', ', &
        to_gib(foreign_start_bytes), ' GiB'
    else
      line_buf = 'Other GPU processes at start: not checked (NVML gave no &
                 &usable process list)'
    end if
    call log_info(trim(line_buf))
    write (line_buf, '(a,f0.2,a,f0.2,a,a)') &
      'Calibration on this GPU: CUDA context ', &
      to_gib(ctx%device%probe%context), ' GiB, NVSHMEM heap ', &
      to_gib(ctx%device%heap_bytes()), ' GiB', &
      merge(' (predicted).', '.            ', ctx%device%heap_predicted)
    ! A change of the other processes since the start shifts these readings.
    if (.not. card_shared_skip(emit_line=ctx%run_mode /= 'BUILD')) &
      call log_info(trim(line_buf))
#endif
    write (line_buf, '(a,i0)') &
      'peak_fields (static estimate): ', ctx%peak_fields
    call log_info(trim(line_buf))
    call print_io_staging_line(ctx)
#ifdef CUDA
    select case (trim(ctx%run_mode))
    case ('STATIC')
      call log_info('Mode: static (formula estimate only, no full-grid &
        &cuFFTMp probe, one small calibration probe)')
    case ('BUILD')
      call log_info('Mode: build (formula estimate + cuFFTMp probe, then a &
        &real build)')
    case default
      call log_info('Mode: default (formula estimate + cuFFTMp probe)')
    end select
#else
    if (ctx%device%probe_ran()) then
      call log_info('Mode: '//trim(ctx%run_mode))
    else
      call log_info('Mode: '//trim(ctx%run_mode)//' (formula estimate only)')
    end if
#endif
    call print_rule('=')
    call print_requested_line(ctx)

    call print_rule('-')
    call print_num_gpus_table(ctx, smallest_fits)
    call log_info('Notes: workspace + overhead = per-'//w_dev//'. % is per-' &
                  //w_dev//' against this '//w_mem//'''s total memory.')
    call log_info('The estimate is approximate. A run can still run out of &
      &memory when the estimate is low.')

    if (smallest_fits > 0) then
      write (line_buf, '(a,i0,a)') &
        'Smallest '//w_dev//' count that fits: ', smallest_fits, '.'
      call log_info(trim(line_buf))
    else
      call log_info('No scanned '//w_dev//' count fits with headroom to &
        &spare.')
    end if

    if (trim(ctx%final_verdict) == 'BORDERLINE' .and. &
        trim(ctx%run_mode) /= 'BUILD') &
      call log_info('To confirm with a real measurement, re-run with --build.')
  end subroutine report

end module m_memcheck_report
