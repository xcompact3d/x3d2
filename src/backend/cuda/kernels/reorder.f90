module m_cuda_kernels_reorder
  use cudafor

  use m_common, only: dp, sp
  use m_cuda_common, only: SZ

  !> Threads per block in x and y of the tiled reorder kernels, which every
  !> launch in reorder_cuda and sum_yintox_cuda uses. A compile-time stride
  !> lets the tile loops unroll; with the runtime blockDim stride the
  !> kernels ran up to 2.4x slower.
  integer, parameter :: TB = min(SZ, 32)

contains

  attributes(global) subroutine reorder_c2x(u_x, u_c, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_c
    integer, value, intent(in) :: nz, nx_real, ny_real

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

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

  end subroutine reorder_c2x

  attributes(global) subroutine reorder_x2c(u_c, u_x, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_c
    real(dp), device, intent(in), dimension(:, :, :) :: u_x
    integer, value, intent(in) :: nz, nx_real, ny_real

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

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

  end subroutine reorder_x2c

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
    do jj = 0, SZ - 1, blockDim%y
      do ii = 0, SZ - 1, blockDim%x
        tile(i + ii, j + jj) = &
          u_x(i + ii, j + jj + (b_i - 1)*SZ, b_k + (b_j - 1)*nz_padded)
      end do
    end do

    call syncthreads()

    do jj = 0, SZ - 1, blockDim%y
      do ii = 0, SZ - 1, blockDim%x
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

    do jj = 0, SZ - 1, blockDim%y
      do ii = 0, SZ - 1, blockDim%x
        tile(i + ii, j + jj) = &
          u_x(i + ii, j + jj + (b_i - 1)*SZ, b_k + (b_j - 1)*nz_padded)
      end do
    end do

    call syncthreads()

    do jj = 0, SZ - 1, blockDim%y
      do ii = 0, SZ - 1, blockDim%x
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

  attributes(global) subroutine reorder_x2y(u_y, u_x, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_y
    real(dp), device, intent(in), dimension(:, :, :) :: u_x
    integer, value, intent(in) :: nz, nx_real, ny_real

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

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

  end subroutine reorder_x2y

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

  attributes(global) subroutine reorder_y2x(u_x, u_y, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_y
    integer, value, intent(in) :: nz, nx_real, ny_real

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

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

  end subroutine reorder_y2x

  attributes(global) subroutine reorder_y2z(u_z, u_y, nx, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_z
    real(dp), device, intent(in), dimension(:, :, :) :: u_y
    integer, value, intent(in) :: nx, nz, nx_real, ny_real

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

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

  end subroutine reorder_y2z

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

  attributes(global) subroutine reorder_z2y(u_y, u_z, nx, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(out), dimension(:, :, :) :: u_y
    real(dp), device, intent(in), dimension(:, :, :) :: u_z
    integer, value, intent(in) :: nx, nz, nx_real, ny_real

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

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

  end subroutine reorder_z2y

  attributes(global) subroutine sum_yintox(u_x, u_y, nz, nx_real, ny_real)
    implicit none

    real(dp), device, intent(inout), dimension(:, :, :) :: u_x
    real(dp), device, intent(in), dimension(:, :, :) :: u_y
    integer, value, intent(in) :: nz, nx_real, ny_real

    real(dp), shared :: tile(SZ, SZ)
    integer :: i, j, b_i, b_j, b_k, ii, jj, ic, jc

    i = threadIdx%x; j = threadIdx%y
    b_i = blockIdx%x; b_j = blockIdx%y; b_k = blockIdx%z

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

  end subroutine sum_yintox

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
