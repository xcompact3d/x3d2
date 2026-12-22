module m_cuda_kernels_reorder
  use cudafor

  use m_common, only: dp, sp
  use m_cuda_common, only: SZ

  !> Thread block shapes of the tiled kernels. The _edge and pack kernels
  !> step their tile loops by these constants rather than by blockDim, so
  !> the loops resolve at compile time (a runtime blockDim stride made the
  !> reorders up to 2.4x slower). Every launch must therefore use exactly
  !> these shapes: dim3(TB, TB, 1) for the tiled reorders, sum_yintox and
  !> their _edge kernels, and dim3(TB, TB_PACK_Y, 1) for pack_x2c_dp/sp.
  !> The TB x TB kernels carry launch_bounds(1024) so that the compiler
  !> keeps them within the register budget of a 1024 thread block; without
  !> it the -O0 Debug build used up to 66 registers and every launch failed
  !> with "too many resources requested for launch".
  integer, parameter :: TB = min(SZ, 32)
  integer, parameter :: TB_PACK_Y = min(SZ, 8)

contains

  attributes(global) launch_bounds(1024) subroutine reorder_c2x(u_x, u_c, nz)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_c
    integer, value, intent(in) :: nz

    real(dp), shared :: tile(SZ + 1, SZ)
    integer :: i, j, b_i, b_j, b_k

    i = threadIdx%x; j = threadIdx%y; 
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

    ! copy into shared
    tile(i, j) = u_c(i + (b_i - 1)*SZ, j + (b_j - 1)*SZ, b_k)
    if (SZ == 64) then
      tile(i + 32, j) = u_c(i + 32 + (b_i - 1)*SZ, j + (b_j - 1)*SZ, b_k)
      tile(i, j + 32) = u_c(i + (b_i - 1)*SZ, j + 32 + (b_j - 1)*SZ, b_k)
      tile(i + 32, j + 32) = &
        u_c(i + 32 + (b_i - 1)*SZ, j + 32 + (b_j - 1)*SZ, b_k)
    end if

    call syncthreads()

    ! copy into output array from shared
    u_x(i, j + (b_i - 1)*SZ, b_k + (b_j - 1)*nz) = tile(j, i)
    if (SZ == 64) then
      u_x(i + 32, j + (b_i - 1)*SZ, b_k + (b_j - 1)*nz) = tile(j, i + 32)
      u_x(i, j + 32 + (b_i - 1)*SZ, b_k + (b_j - 1)*nz) = tile(j + 32, i)
      u_x(i + 32, j + 32 + (b_i - 1)*SZ, b_k + (b_j - 1)*nz) = &
        tile(j + 32, i + 32)
    end if

  end subroutine reorder_c2x

  attributes(global) launch_bounds(1024) subroutine reorder_c2x_edge( &
    u_x, u_c, nz, nx_real, ny_real, &
    o_x, o_y, o_z)
    !! The tiles of reorder/sum kernel of the same name that hold part of the
    !! x/y padding: writes zero to the padding (#519). Launched with block
    !! offsets over the last tile column and row only.
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_c
    integer, value, intent(in) :: nz, nx_real, ny_real
    integer, value, intent(in) :: o_x, o_y, o_z ! block offsets

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x + o_x; b_j = blockIdx%y + o_y; b_k = blockIdx%z + o_z

    ! copy into shared
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        tile(i + ii, j + jj) = &
          u_c(i + ii + (b_i - 1)*SZ, j + jj + (b_j - 1)*SZ, b_k)
      end do
    end do

    call syncthreads()

    ! copy into output array from shared, zeroing the x/y padding
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        ic = j + jj + (b_i - 1)*SZ
        jc = i + ii + (b_j - 1)*SZ
        if (ic <= nx_real .and. jc <= ny_real) then
          u_x(i + ii, j + jj + (b_i - 1)*SZ, b_k + (b_j - 1)*nz) = &
            tile(j + jj, i + ii)
        else
          u_x(i + ii, j + jj + (b_i - 1)*SZ, b_k + (b_j - 1)*nz) = 0._dp
        end if
      end do
    end do

  end subroutine reorder_c2x_edge

  attributes(global) launch_bounds(1024) subroutine reorder_x2c(u_c, u_x, nz)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_c
    real(dp), device, intent(in), dimension(:, :, :) :: u_x
    integer, value, intent(in) :: nz

    real(dp), shared :: tile(SZ + 1, SZ)
    integer :: i, j, b_i, b_j, b_k

    i = threadIdx%x; j = threadIdx%y; 
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

    ! copy into shared
    tile(i, j) = u_x(i, j + (b_i - 1)*SZ, b_k + (b_j - 1)*nz)
    if (SZ == 64) then
      tile(i + 32, j) = u_x(i + 32, j + (b_i - 1)*SZ, b_k + (b_j - 1)*nz)
      tile(i, j + 32) = u_x(i, j + 32 + (b_i - 1)*SZ, b_k + (b_j - 1)*nz)
      tile(i + 32, j + 32) = &
        u_x(i + 32, j + 32 + (b_i - 1)*SZ, b_k + (b_j - 1)*nz)
    end if

    call syncthreads()

    ! copy into output array from shared
    u_c(i + (b_i - 1)*SZ, j + (b_j - 1)*SZ, b_k) = tile(j, i)
    if (SZ == 64) then
      u_c(i + 32 + (b_i - 1)*SZ, j + (b_j - 1)*SZ, b_k) = tile(j, i + 32)
      u_c(i + (b_i - 1)*SZ, j + 32 + (b_j - 1)*SZ, b_k) = tile(j + 32, i)
      u_c(i + 32 + (b_i - 1)*SZ, j + 32 + (b_j - 1)*SZ, b_k) = &
        tile(j + 32, i + 32)
    end if

  end subroutine reorder_x2c

  attributes(global) launch_bounds(1024) subroutine reorder_x2c_edge( &
    u_c, u_x, nz, nx_real, ny_real, &
    o_x, o_y, o_z)
    !! The tiles of reorder/sum kernel of the same name that hold part of the
    !! x/y padding: writes zero to the padding (#519). Launched with block
    !! offsets over the last tile column and row only.
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_c
    real(dp), device, intent(in), dimension(:, :, :) :: u_x
    integer, value, intent(in) :: nz, nx_real, ny_real
    integer, value, intent(in) :: o_x, o_y, o_z ! block offsets

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x + o_x; b_j = blockIdx%y + o_y; b_k = blockIdx%z + o_z

    ! copy into shared
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        tile(i + ii, j + jj) = &
          u_x(i + ii, j + jj + (b_i - 1)*SZ, b_k + (b_j - 1)*nz)
      end do
    end do

    call syncthreads()

    ! copy into output array from shared, zeroing the x/y padding
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        ic = i + ii + (b_i - 1)*SZ
        jc = j + jj + (b_j - 1)*SZ
        if (ic <= nx_real .and. jc <= ny_real) then
          u_c(i + ii + (b_i - 1)*SZ, j + jj + (b_j - 1)*SZ, b_k) = &
            tile(j + jj, i + ii)
        else
          u_c(i + ii + (b_i - 1)*SZ, j + jj + (b_j - 1)*SZ, b_k) = 0._dp
        end if
      end do
    end do

  end subroutine reorder_x2c_edge

  attributes(global) subroutine pack_x2c_dp(u_c, u_x, nx, ny, nz_padded)
    !! Reorder a DIR_X field into an unpadded (nx, ny, nz) Cartesian
    !! buffer in one pass: reorder_x2c followed by dropping the padding.
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_c
    real(dp), device, intent(in), dimension(:, :, :) :: u_x
    integer, value, intent(in) :: nx, ny, nz_padded

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

    ! Padded storage is always in range, so only the stores are guarded
    do jj = 0, SZ - 1, TB_PACK_Y
      do ii = 0, SZ - 1, TB
        tile(i + ii, j + jj) = &
          u_x(i + ii, j + jj + (b_i - 1)*SZ, b_k + (b_j - 1)*nz_padded)
      end do
    end do

    call syncthreads()

    do jj = 0, SZ - 1, TB_PACK_Y
      do ii = 0, SZ - 1, TB
        ic = i + ii + (b_i - 1)*SZ
        jc = j + jj + (b_j - 1)*SZ
        if (ic <= nx .and. jc <= ny) u_c(ic, jc, b_k) = tile(j + jj, i + ii)
      end do
    end do

  end subroutine pack_x2c_dp

  attributes(global) subroutine pack_x2c_sp(u_c, u_x, nx, ny, nz_padded)
    !! Single precision output variant of pack_x2c_dp
    implicit none

    real(sp), device, intent(out), dimension(:, :, :) :: u_c
    real(dp), device, intent(in), dimension(:, :, :) :: u_x
    integer, value, intent(in) :: nx, ny, nz_padded

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

    do jj = 0, SZ - 1, TB_PACK_Y
      do ii = 0, SZ - 1, TB
        tile(i + ii, j + jj) = &
          u_x(i + ii, j + jj + (b_i - 1)*SZ, b_k + (b_j - 1)*nz_padded)
      end do
    end do

    call syncthreads()

    do jj = 0, SZ - 1, TB_PACK_Y
      do ii = 0, SZ - 1, TB
        ic = i + ii + (b_i - 1)*SZ
        jc = j + jj + (b_j - 1)*SZ
        if (ic <= nx .and. jc <= ny) &
          u_c(ic, jc, b_k) = real(tile(j + jj, i + ii), sp)
      end do
    end do

  end subroutine pack_x2c_sp

  attributes(global) subroutine pack_c_dp(u_o, u_c, nx, ny)
    !! Copy the unpadded (nx, ny, nz) part of a DIR_C field
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_o
    real(dp), device, intent(in), dimension(:, :, :) :: u_c
    integer, value, intent(in) :: nx, ny

    integer :: i, j, k

    i = threadIdx%x + (blockIdx%x - 1)*blockDim%x
    j = blockIdx%y
    k = blockIdx%z

    if (i <= nx .and. j <= ny) u_o(i, j, k) = u_c(i, j, k)

  end subroutine pack_c_dp

  attributes(global) subroutine pack_c_sp(u_o, u_c, nx, ny)
    !! Single precision output variant of pack_c_dp
    implicit none

    real(sp), device, intent(out), dimension(:, :, :) :: u_o
    real(dp), device, intent(in), dimension(:, :, :) :: u_c
    integer, value, intent(in) :: nx, ny

    integer :: i, j, k

    i = threadIdx%x + (blockIdx%x - 1)*blockDim%x
    j = blockIdx%y
    k = blockIdx%z

    if (i <= nx .and. j <= ny) u_o(i, j, k) = real(u_c(i, j, k), sp)

  end subroutine pack_c_sp

  attributes(global) launch_bounds(1024) subroutine reorder_x2y(u_y, u_x, nz)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_y
    real(dp), device, intent(in), dimension(:, :, :) :: u_x
    integer, value, intent(in) :: nz

    real(dp), shared :: tile(SZ + 1, SZ)
    integer :: i, j, b_i, b_j, b_k

    i = threadIdx%x; j = threadIdx%y; 
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

    ! copy into shared
    tile(i, j) = u_x(i, j + (b_i - 1)*SZ, b_j + (b_k - 1)*nz)
    if (SZ == 64) then
      tile(i + 32, j) = u_x(i + 32, j + (b_i - 1)*SZ, b_j + (b_k - 1)*nz)
      tile(i, j + 32) = u_x(i, j + 32 + (b_i - 1)*SZ, b_j + (b_k - 1)*nz)
      tile(i + 32, j + 32) = &
        u_x(i + 32, j + 32 + (b_i - 1)*SZ, b_j + (b_k - 1)*nz)
    end if

    call syncthreads()

    ! copy into output array from shared
    u_y(i, j + (b_k - 1)*SZ, b_j + (b_i - 1)*nz) = tile(j, i)
    if (SZ == 64) then
      u_y(i + 32, j + (b_k - 1)*SZ, b_j + (b_i - 1)*nz) = tile(j, i + 32)
      u_y(i, j + 32 + (b_k - 1)*SZ, b_j + (b_i - 1)*nz) = tile(j + 32, i)
      u_y(i + 32, j + 32 + (b_k - 1)*SZ, b_j + (b_i - 1)*nz) = &
        tile(j + 32, i + 32)
    end if

  end subroutine reorder_x2y

  attributes(global) launch_bounds(1024) subroutine reorder_x2y_edge( &
    u_y, u_x, nz, nx_real, ny_real, &
    o_x, o_y, o_z)
    !! The tiles of reorder/sum kernel of the same name that hold part of the
    !! x/y padding: writes zero to the padding (#519). Launched with block
    !! offsets over the last tile column and row only.
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_y
    real(dp), device, intent(in), dimension(:, :, :) :: u_x
    integer, value, intent(in) :: nz, nx_real, ny_real
    integer, value, intent(in) :: o_x, o_y, o_z ! block offsets

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x + o_x; b_j = blockIdx%y + o_y; b_k = blockIdx%z + o_z

    ! copy into shared
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        tile(i + ii, j + jj) = &
          u_x(i + ii, j + jj + (b_i - 1)*SZ, b_j + (b_k - 1)*nz)
      end do
    end do

    call syncthreads()

    ! copy into output array from shared, zeroing the x/y padding
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        ic = i + ii + (b_i - 1)*SZ
        jc = j + jj + (b_k - 1)*SZ
        if (ic <= nx_real .and. jc <= ny_real) then
          u_y(i + ii, j + jj + (b_k - 1)*SZ, b_j + (b_i - 1)*nz) = &
            tile(j + jj, i + ii)
        else
          u_y(i + ii, j + jj + (b_k - 1)*SZ, b_j + (b_i - 1)*nz) = 0._dp
        end if
      end do
    end do

  end subroutine reorder_x2y_edge

  attributes(global) subroutine reorder_x2z(u_z, u_x, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_z
    real(dp), device, intent(in), dimension(:, :, :) :: u_x
    integer, value, intent(in) :: nz, nx_real, ny_real

    integer :: i, j, b_i, b_j, nx

    i = threadIdx%x; b_i = blockIdx%x; b_j = blockIdx%y
    nx = gridDim%x

    ! Data access pattern for reordering between x and z is quite nice
    ! thus we don't need to use shared memory for this operation.
    ! The point is at x = b_i, y = i + (b_j - 1)*SZ for every z.
    if (b_i <= nx_real .and. i + (b_j - 1)*SZ <= ny_real) then
      do j = 1, nz
        u_z(i, j, b_i + (b_j - 1)*nx) = u_x(i, b_i, j + (b_j - 1)*nz)
      end do
    else
      do j = 1, nz
        u_z(i, j, b_i + (b_j - 1)*nx) = 0._dp
      end do
    end if

  end subroutine reorder_x2z

  attributes(global) launch_bounds(1024) subroutine reorder_y2x(u_x, u_y, nz)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_y
    integer, value, intent(in) :: nz

    real(dp), shared :: tile(SZ + 1, SZ)
    integer :: i, j, b_i, b_j, b_k

    i = threadIdx%x; j = threadIdx%y; 
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

    ! copy into shared
    tile(i, j) = u_y(i, (b_j - 1)*SZ + j, (b_i - 1)*nz + b_k)
    if (SZ == 64) then
      tile(i + 32, j) = u_y(i + 32, (b_j - 1)*SZ + j, (b_i - 1)*nz + b_k)
      tile(i, j + 32) = u_y(i, (b_j - 1)*SZ + j + 32, (b_i - 1)*nz + b_k)
      tile(i + 32, j + 32) = &
        u_y(i + 32, (b_j - 1)*SZ + j + 32, (b_i - 1)*nz + b_k)
    end if

    call syncthreads()

    ! copy into output array from shared
    u_x(i, (b_i - 1)*SZ + j, (b_j - 1)*nz + b_k) = tile(j, i)
    if (SZ == 64) then
      u_x(i + 32, (b_i - 1)*SZ + j, (b_j - 1)*nz + b_k) = tile(j, i + 32)
      u_x(i, (b_i - 1)*SZ + j + 32, (b_j - 1)*nz + b_k) = tile(j + 32, i)
      u_x(i + 32, (b_i - 1)*SZ + j + 32, (b_j - 1)*nz + b_k) = &
        tile(j + 32, i + 32)
    end if

  end subroutine reorder_y2x

  attributes(global) launch_bounds(1024) subroutine reorder_y2x_edge( &
    u_x, u_y, nz, nx_real, ny_real, &
    o_x, o_y, o_z)
    !! The tiles of reorder/sum kernel of the same name that hold part of the
    !! x/y padding: writes zero to the padding (#519). Launched with block
    !! offsets over the last tile column and row only.
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_y
    integer, value, intent(in) :: nz, nx_real, ny_real
    integer, value, intent(in) :: o_x, o_y, o_z ! block offsets

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x + o_x; b_j = blockIdx%y + o_y; b_k = blockIdx%z + o_z

    ! copy into shared
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        tile(i + ii, j + jj) = &
          u_y(i + ii, (b_j - 1)*SZ + j + jj, (b_i - 1)*nz + b_k)
      end do
    end do

    call syncthreads()

    ! copy into output array from shared, zeroing the x/y padding
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        ic = j + jj + (b_i - 1)*SZ
        jc = i + ii + (b_j - 1)*SZ
        if (ic <= nx_real .and. jc <= ny_real) then
          u_x(i + ii, (b_i - 1)*SZ + j + jj, (b_j - 1)*nz + b_k) = &
            tile(j + jj, i + ii)
        else
          u_x(i + ii, (b_i - 1)*SZ + j + jj, (b_j - 1)*nz + b_k) = 0._dp
        end if
      end do
    end do

  end subroutine reorder_y2x_edge

  attributes(global) launch_bounds(1024) subroutine reorder_y2z( &
    u_z, u_y, nx, nz)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_z
    real(dp), device, intent(in), dimension(:, :, :) :: u_y
    integer, value, intent(in) :: nx, nz

    real(dp), shared :: tile(SZ + 1, SZ)
    integer :: i, j, b_i, b_j, b_k

    i = threadIdx%x; j = threadIdx%y; 
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

    ! copy into shared
    tile(i, j) = u_y(i, (b_j - 1)*SZ + j, (b_i - 1)*nz + b_k)
    if (SZ == 64) then
      tile(i + 32, j) = u_y(i + 32, (b_j - 1)*SZ + j, (b_i - 1)*nz + b_k)
      tile(i, j + 32) = u_y(i, (b_j - 1)*SZ + j + 32, (b_i - 1)*nz + b_k)
      tile(i + 32, j + 32) = &
        u_y(i + 32, (b_j - 1)*SZ + j + 32, (b_i - 1)*nz + b_k)
    end if

    call syncthreads()

    ! copy into output array from shared
    u_z(i, b_k, (b_i - 1)*SZ + j + (b_j - 1)*nx) = tile(j, i)
    if (SZ == 64) then
      u_z(i + 32, b_k, (b_i - 1)*SZ + j + (b_j - 1)*nx) = tile(j, i + 32)
      u_z(i, b_k, (b_i - 1)*SZ + j + 32 + (b_j - 1)*nx) = tile(j + 32, i)
      u_z(i + 32, b_k, (b_i - 1)*SZ + j + 32 + (b_j - 1)*nx) = &
        tile(j + 32, i + 32)
    end if

  end subroutine reorder_y2z

  attributes(global) launch_bounds(1024) subroutine reorder_y2z_edge( &
    u_z, u_y, nx, nz, nx_real, ny_real, &
    o_x, o_y, o_z)
    !! The tiles of reorder/sum kernel of the same name that hold part of the
    !! x/y padding: writes zero to the padding (#519). Launched with block
    !! offsets over the last tile column and row only.
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_z
    real(dp), device, intent(in), dimension(:, :, :) :: u_y
    integer, value, intent(in) :: nx, nz, nx_real, ny_real
    integer, value, intent(in) :: o_x, o_y, o_z ! block offsets

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x + o_x; b_j = blockIdx%y + o_y; b_k = blockIdx%z + o_z

    ! copy into shared
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        tile(i + ii, j + jj) = &
          u_y(i + ii, (b_j - 1)*SZ + j + jj, (b_i - 1)*nz + b_k)
      end do
    end do

    call syncthreads()

    ! copy into output array from shared, zeroing the x/y padding
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        ic = j + jj + (b_i - 1)*SZ
        jc = i + ii + (b_j - 1)*SZ
        if (ic <= nx_real .and. jc <= ny_real) then
          u_z(i + ii, b_k, (b_i - 1)*SZ + j + jj + (b_j - 1)*nx) = &
            tile(j + jj, i + ii)
        else
          u_z(i + ii, b_k, (b_i - 1)*SZ + j + jj + (b_j - 1)*nx) = 0._dp
        end if
      end do
    end do

  end subroutine reorder_y2z_edge

  attributes(global) subroutine reorder_z2x(u_x, u_z, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_z
    integer, value, intent(in) :: nz, nx_real, ny_real

    integer :: i, j, b_i, b_j, nx

    i = threadIdx%x; b_i = blockIdx%x; b_j = blockIdx%y
    nx = gridDim%x

    ! Data access pattern for reordering between x and z is quite nice
    ! thus we don't need to use shared memory for this operation.
    ! The point is at x = b_i, y = i + (b_j - 1)*SZ for every z.
    if (b_i <= nx_real .and. i + (b_j - 1)*SZ <= ny_real) then
      do j = 1, nz
        u_x(i, b_i, j + (b_j - 1)*nz) = u_z(i, j, b_i + (b_j - 1)*nx)
      end do
    else
      do j = 1, nz
        u_x(i, b_i, j + (b_j - 1)*nz) = 0._dp
      end do
    end if

  end subroutine reorder_z2x

  attributes(global) launch_bounds(1024) subroutine reorder_z2y( &
    u_y, u_z, nx, nz)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_y
    real(dp), device, intent(in), dimension(:, :, :) :: u_z
    integer, value, intent(in) :: nx, nz

    real(dp), shared :: tile(SZ + 1, SZ)
    integer :: i, j, b_i, b_j, b_k

    i = threadIdx%x; j = threadIdx%y; 
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

    ! copy into shared
    tile(i, j) = u_z(i, b_k, (b_i - 1)*SZ + j + (b_j - 1)*nx)
    if (SZ == 64) then
      tile(i + 32, j) = u_z(i + 32, b_k, (b_i - 1)*SZ + j + (b_j - 1)*nx)
      tile(i, j + 32) = u_z(i, b_k, (b_i - 1)*SZ + j + 32 + (b_j - 1)*nx)
      tile(i + 32, j + 32) = &
        u_z(i + 32, b_k, (b_i - 1)*SZ + j + 32 + (b_j - 1)*nx)
    end if

    call syncthreads()

    ! copy into output array from shared
    u_y(i, (b_j - 1)*SZ + j, (b_i - 1)*nz + b_k) = tile(j, i)
    if (SZ == 64) then
      u_y(i + 32, (b_j - 1)*SZ + j, (b_i - 1)*nz + b_k) = tile(j, i + 32)
      u_y(i, (b_j - 1)*SZ + j + 32, (b_i - 1)*nz + b_k) = tile(j + 32, i)
      u_y(i + 32, (b_j - 1)*SZ + j + 32, (b_i - 1)*nz + b_k) = &
        tile(j + 32, i + 32)
    end if

  end subroutine reorder_z2y

  attributes(global) launch_bounds(1024) subroutine reorder_z2y_edge( &
    u_y, u_z, nx, nz, nx_real, ny_real, &
    o_x, o_y, o_z)
    !! The tiles of reorder/sum kernel of the same name that hold part of the
    !! x/y padding: writes zero to the padding (#519). Launched with block
    !! offsets over the last tile column and row only.
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_y
    real(dp), device, intent(in), dimension(:, :, :) :: u_z
    integer, value, intent(in) :: nx, nz, nx_real, ny_real
    integer, value, intent(in) :: o_x, o_y, o_z ! block offsets

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x + o_x; b_j = blockIdx%y + o_y; b_k = blockIdx%z + o_z

    ! copy into shared
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        tile(i + ii, j + jj) = &
          u_z(i + ii, b_k, (b_i - 1)*SZ + j + jj + (b_j - 1)*nx)
      end do
    end do

    call syncthreads()

    ! copy into output array from shared, zeroing the x/y padding
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        ic = i + ii + (b_i - 1)*SZ
        jc = j + jj + (b_j - 1)*SZ
        if (ic <= nx_real .and. jc <= ny_real) then
          u_y(i + ii, (b_j - 1)*SZ + j + jj, (b_i - 1)*nz + b_k) = &
            tile(j + jj, i + ii)
        else
          u_y(i + ii, (b_j - 1)*SZ + j + jj, (b_i - 1)*nz + b_k) = 0._dp
        end if
      end do
    end do

  end subroutine reorder_z2y_edge

  attributes(global) launch_bounds(1024) subroutine sum_yintox(u_x, u_y, nz)
    implicit none

    real(dp), device, intent(inout), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_y
    integer, value, intent(in) :: nz

    real(dp), shared :: tile(SZ + 1, SZ)
    integer :: i, j, b_i, b_j, b_k

    i = threadIdx%x; j = threadIdx%y; 
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

    ! copy into shared
    tile(i, j) = u_y(i, (b_j - 1)*SZ + j, (b_k) + nz*(b_i - 1))
    if (SZ == 64) then
      tile(i + 32, j) = u_y(i + 32, (b_j - 1)*SZ + j, (b_k) + nz*(b_i - 1))
      tile(i, j + 32) = u_y(i, (b_j - 1)*SZ + j + 32, (b_k) + nz*(b_i - 1))
      tile(i + 32, j + 32) = &
        u_y(i + 32, (b_j - 1)*SZ + j + 32, (b_k) + nz*(b_i - 1))
    end if

    call syncthreads()

    ! copy into output array from shared
    u_x(i, (b_i - 1)*SZ + j, (b_j - 1)*nz + (b_k)) = &
      u_x(i, (b_i - 1)*SZ + j, (b_j - 1)*nz + (b_k)) + tile(j, i)
    if (SZ == 64) then
      u_x(i + 32, (b_i - 1)*SZ + j, (b_j - 1)*nz + (b_k)) = &
        u_x(i + 32, (b_i - 1)*SZ + j, (b_j - 1)*nz + (b_k)) + tile(j, i + 32)
      u_x(i, (b_i - 1)*SZ + j + 32, (b_j - 1)*nz + (b_k)) = &
        u_x(i, (b_i - 1)*SZ + j + 32, (b_j - 1)*nz + (b_k)) + tile(j + 32, i)
      u_x(i + 32, (b_i - 1)*SZ + j + 32, (b_j - 1)*nz + (b_k)) = &
        u_x(i + 32, (b_i - 1)*SZ + j + 32, (b_j - 1)*nz + (b_k)) + &
        tile(j + 32, i + 32)
    end if

  end subroutine sum_yintox

  attributes(global) launch_bounds(1024) subroutine sum_yintox_edge( &
    u_x, u_y, nz, nx_real, ny_real, &
    o_x, o_y, o_z)
    !! The tiles of reorder/sum kernel of the same name that hold part of the
    !! x/y padding: writes zero to the padding (#519). Launched with block
    !! offsets over the last tile column and row only.
    implicit none

    real(dp), device, intent(inout), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_y
    integer, value, intent(in) :: nz, nx_real, ny_real
    integer, value, intent(in) :: o_x, o_y, o_z ! block offsets

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x + o_x; b_j = blockIdx%y + o_y; b_k = blockIdx%z + o_z

    ! copy into shared
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        tile(i + ii, j + jj) = &
          u_y(i + ii, (b_j - 1)*SZ + j + jj, b_k + nz*(b_i - 1))
      end do
    end do

    call syncthreads()

    ! copy into output array from shared, zeroing the x/y padding
    do jj = 0, SZ - 1, TB
      do ii = 0, SZ - 1, TB
        ic = j + jj + (b_i - 1)*SZ
        jc = i + ii + (b_j - 1)*SZ
        if (ic <= nx_real .and. jc <= ny_real) then
          u_x(i + ii, (b_i - 1)*SZ + j + jj, (b_j - 1)*nz + b_k) = &
            u_x(i + ii, (b_i - 1)*SZ + j + jj, (b_j - 1)*nz + b_k) &
            + tile(j + jj, i + ii)
        else
          u_x(i + ii, (b_i - 1)*SZ + j + jj, (b_j - 1)*nz + b_k) = 0._dp
        end if
      end do
    end do

  end subroutine sum_yintox_edge

  attributes(global) subroutine sum_zintox(u_x, u_z, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(inout), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_z
    integer, value, intent(in) :: nz, nx_real, ny_real

    integer :: i, j, b_i, b_j, nx

    i = threadIdx%x; b_i = blockIdx%x; b_j = blockIdx%y
    nx = gridDim%x

    ! Data access pattern for reordering between x and z is quite nice
    ! thus we don't need to use shared memory for this operation.
    ! The point is at x = b_i, y = i + (b_j - 1)*SZ for every z.
    if (b_i <= nx_real .and. i + (b_j - 1)*SZ <= ny_real) then
      do j = 1, nz
        u_x(i, b_i, j + (b_j - 1)*nz) = &
          u_x(i, b_i, j + (b_j - 1)*nz) + u_z(i, j, b_i + (b_j - 1)*nx)
      end do
    else
      do j = 1, nz
        u_x(i, b_i, j + (b_j - 1)*nz) = 0._dp
      end do
    end if

  end subroutine sum_zintox

end module m_cuda_kernels_reorder
