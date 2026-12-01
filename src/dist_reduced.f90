module m_dist_reduced
  !! Exact solve of the reduced system of the distributed tridiagonal solver.
  !!
  !! The first phase of the distributed solve (der_univ_dist) reduces each
  !! rank's block of a line so that its interior depends only on the block's
  !! own first and last unknowns, x_s and x_e. What couples the ranks is then
  !! a reduced system in the x_s and x_e of every rank along the line, in the
  !! order x_s(0), x_e(0), x_s(1), x_e(1), ...:
  !!
  !!   sa_1(p)*x_e(p-1) + x_s(p) + sc_1(p)*x_e(p)   = d_s(p)
  !!   sa_n(p)*x_s(p)   + x_e(p) + sc_n(p)*x_s(p+1) = d_e(p)
  !!
  !! where sa_1, sc_1, sa_n and sc_n are rank p's dist_sa(1), dist_sc(1),
  !! dist_sa(n) and dist_sc(n), and d_s and d_e its first and last values
  !! after the first phase. The system is cyclic: its corners couple the last
  !! rank to the first. On a non-periodic line they vanish, because the
  !! boundary rows have no outside neighbour.
  !!
  !! The default second phase (der_univ_subs) solves this system only
  !! approximately: it drops sc_1 and sa_n and pairs each block boundary with
  !! its neighbour alone. The dropped entries decay geometrically with the
  !! points per rank, at a rate set by how diagonally dominant the system is.
  !! That is invisible for the derivative operators, but not for the low-pass
  !! filter near its sharp limit filter_alpha -> 0.5, whose gain it then gets
  !! wrong by about sa_n even at zero wavenumber, every time it is applied.
  !!
  !! Here each rank gathers the reduced rows of its lines from the ranks it
  !! needs and solves for its own x_s and x_e exactly. Each x_s is tied
  !! closely to the previous rank's x_e, but because sc_1 and sa_n are small
  !! the influence of ranks further away dies off by about sa_n per rank, so
  !! a rank rarely needs every other one. It solves the window of the w
  !! nearest ranks on each side, with the couplings out of the window
  !! dropped, where w is the smallest that changes its x_s and x_e by no
  !! more than round-off (window_halfwidth): one rank to hold the partners
  !! of its own unknowns, and as many more as the decay needs to reach
  !! epsilon. The messages then go to 2*w neighbours, and each line's solve
  !! has 2*(2*w + 1) rows, whatever the number of ranks. Where no window
  !! short of every rank is enough, it solves the whole cyclic system.
  !!
  !! factorise_reduced gathers the coefficients, picks the window and
  !! factorises the system once per operator, when it is set up;
  !! solve_reduced_exact gathers the rows and solves them on the host. The
  !! GPU backends solve on the device with the same factorisation
  !! (m_cuda_dist_reduced and m_omptgt_dist_reduced), gathering the rows in
  !! the same layout: the nl first values of slot k's rank, then its nl last
  !! values, at 2*nl*k.
  use m_common, only: dp, MPI_X3D2_DP
  use m_logger, only: abort_run, check_mpi, log_info, str
  use m_mesh_content, only: par_t
  use m_mpi, only: MPI_COMM_WORLD, MPI_COMM_NULL, MPI_Allgather, &
                   MPI_Allreduce, MPI_IN_PLACE, MPI_MAX, MPI_INTEGER, &
                   MPI_Comm_free, MPI_Comm_split, MPI_Irecv, MPI_Isend, &
                   MPI_Waitall, MPI_STATUSES_IGNORE

  implicit none

  private
  public :: reduced_lu_t, factorise_reduced, solve_reduced_exact, &
            direction_comm

  type :: reduced_lu_t
    !! Factorisation of one operator's reduced system along a decomposed
    !! direction. It depends only on the coefficients of the ranks along the
    !! direction, so it is made once and shared by every line and every call.
    !!
    !! The system holds the rows of m/2 slots, each the x_s and x_e of one
    !! rank: slot k (counted from 0) is rank src(k), in rows 2k + 1 and
    !! 2k + 2. It is either every rank in order, a cyclic system, or the
    !! window of ranks around this one, which is not.
    !!
    !! The cyclic system is solved by Sherman-Morrison: with the corners
    !! folded into the first and last diagonal entries it is tridiagonal,
    !! with sub-diagonal lo and Thomas factors den and cp, and its solution y
    !! of a right-hand side is corrected along z:
    !!
    !!   x = y - (y(1) + corner_g*y(m))/zfac*z
    !!
    !! A window is plain tridiagonal, and z = 0 leaves y as it is.
    integer :: m = 0 !! Size of the system, twice the number of slots
    integer :: nproc = 0 !! Ranks along the direction it was made for
    integer :: me = -1 !! This rank's position along the direction
    integer :: slot = -1 !! This rank's slot
    !> The rank of each slot, from 0, and the ranks this one's rows go to
    integer, allocatable :: src(:), dst(:)
    real(dp), allocatable :: lo(:), cp(:), den(:), z(:)
    real(dp) :: corner_g = 0._dp, zfac = 1._dp
  end type reduced_lu_t

  !> Communicator along each direction, made on first use
  integer, save :: dir_comm(3) = MPI_COMM_NULL
  !> The rank layout each communicator was made for
  integer, save :: comm_layout(6, 3) = -1

contains

  subroutine factorise_reduced(lu, sa_1, sc_1, sa_n, sc_n, par, dir)
    !! Gather the coefficients of every rank along dir, pick the window and
    !! factorise the system to solve. Collective over the ranks along dir.
    type(reduced_lu_t), intent(out) :: lu
    !> This rank's dist_sa(1), dist_sc(1), dist_sa(n) and dist_sc(n)
    real(dp), intent(in) :: sa_1, sc_1, sa_n, sc_n
    type(par_t), intent(in) :: par
    integer, intent(in) :: dir

    real(dp), allocatable :: coeffs(:), lo(:), up(:), lo_w(:), up_w(:)
    integer :: np, m, me, w, p, k, comm, ierr

    np = par%nproc_dir(dir)
    m = 2*np
    me = par%nrank_dir(dir)
    if (np < 2) &
      call abort_run('factorise_reduced needs a decomposed direction.')
    comm = direction_comm(par, dir)

    ! The coefficients can differ between ranks (boundary closures), so
    ! every rank's are gathered.
    allocate (coeffs(4*np))
    call MPI_Allgather([sa_1, sc_1, sa_n, sc_n], 4, MPI_X3D2_DP, &
                       coeffs, 4, MPI_X3D2_DP, comm, ierr)
    call check_mpi(ierr, 'MPI_Allgather in factorise_reduced')

    ! Row i of the whole system: lo(i)*x(i-1) + x(i) + up(i)*x(i+1), with
    ! x(0) = x(m) and x(m+1) = x(1) closing the cycle
    allocate (lo(m), up(m))
    do p = 0, np - 1
      lo(2*p + 1) = coeffs(4*p + 1)
      up(2*p + 1) = coeffs(4*p + 2)
      lo(2*p + 2) = coeffs(4*p + 3)
      up(2*p + 2) = coeffs(4*p + 4)
    end do

    ! A rank sends its rows to the ranks whose windows hold it, so every
    ! rank must use the same window: the widest any of them needs.
    w = window_halfwidth(lo, up, np, me)
    call MPI_Allreduce(MPI_IN_PLACE, w, 1, MPI_INTEGER, MPI_MAX, comm, ierr)
    call check_mpi(ierr, 'MPI_Allreduce in factorise_reduced')

    lu%nproc = np
    lu%me = me
    ! Slots count from 0, as ranks do
    if (2*w + 1 >= np) then
      allocate (lu%src(0:np - 1))
      lu%src(:) = [(p, p=0, np - 1)]
      lu%slot = me
      call factorise_cyclic(lu, lo, up)
      call log_info('Exact reduced solve along direction '//str(dir) &
                    //': all '//str(np)//' ranks')
    else
      allocate (lu%src(0:2*w))
      lu%src(:) = [(modulo(me - w + k, np), k=0, 2*w)]
      lu%slot = w
      lo_w = window_rows(lo, me, w, np)
      up_w = window_rows(up, me, w, np)
      call factorise_open(lu, lo_w, up_w)
      call log_info('Exact reduced solve along direction '//str(dir) &
                    //': '//str(w)//' ranks on each side of '//str(np))
    end if
    ! The ranks within reach of this one are the same both ways
    lu%dst = pack(lu%src, lu%src /= me)

  end subroutine factorise_reduced

  subroutine solve_reduced_exact(x_s, x_e, d_s, d_e, lu, par, dir)
    !! Solve the reduced system of every line exactly on the host. Line l of
    !! d_s and d_e must be the same physical line on every rank along dir, as
    !! it is for the neighbour exchange of the default second phase.
    real(dp), intent(out) :: x_s(:), x_e(:)
    real(dp), intent(in) :: d_s(:), d_e(:)
    !> The factorisation from factorise_reduced for this operator
    type(reduced_lu_t), intent(in) :: lu
    type(par_t), intent(in) :: par
    integer, intent(in) :: dir

    real(dp), allocatable :: rows(:), all_rows(:), y(:)
    integer, allocatable :: req(:)
    integer, parameter :: tag = 0
    integer :: ns, nl, comm, l, k, i, n_req, ierr

    if (lu%nproc /= par%nproc_dir(dir) .or. lu%me /= par%nrank_dir(dir)) &
      call abort_run('solve_reduced_exact: the reduced system was not '// &
                     'factorised for this rank layout.')
    ns = lu%m/2
    nl = size(d_s)
    comm = direction_comm(par, dir)

    allocate (rows(2*nl), all_rows(2*nl*ns))
    rows(1:nl) = d_s
    rows(nl + 1:2*nl) = d_e

    ! Slot k's rank's rows go to all_rows(2*nl*k + 1 : 2*nl*(k + 1))
    all_rows(2*nl*lu%slot + 1:2*nl*(lu%slot + 1)) = rows
    allocate (req(2*ns))
    n_req = 0
    do k = 0, ns - 1
      if (k == lu%slot) cycle
      n_req = n_req + 1
      call MPI_Irecv(all_rows(2*nl*k + 1), 2*nl, MPI_X3D2_DP, lu%src(k), &
                     tag, comm, req(n_req), ierr)
      call check_mpi(ierr, 'MPI_Irecv in solve_reduced_exact')
    end do
    do i = 1, size(lu%dst)
      n_req = n_req + 1
      call MPI_Isend(rows, 2*nl, MPI_X3D2_DP, lu%dst(i), tag, comm, &
                     req(n_req), ierr)
      call check_mpi(ierr, 'MPI_Isend in solve_reduced_exact')
    end do
    if (n_req > 0) then
      call MPI_Waitall(n_req, req, MPI_STATUSES_IGNORE, ierr)
      call check_mpi(ierr, 'MPI_Waitall in solve_reduced_exact')
    end if

    allocate (y(lu%m))
    do l = 1, nl
      do k = 0, ns - 1
        y(2*k + 1) = all_rows(2*nl*k + l)
        y(2*k + 2) = all_rows(2*nl*k + nl + l)
      end do
      call solve_factorised(lu, y)
      x_s(l) = y(2*lu%slot + 1)
      x_e(l) = y(2*lu%slot + 2)
    end do

  end subroutine solve_reduced_exact

  integer function window_halfwidth(lo, up, np, me) result(w)
    !! The fewest ranks w on each side of rank me whose window gives its x_s
    !! and x_e as the whole system does, to round-off; np if no window that
    !! leaves out a rank does.
    !!
    !! The whole system's solution x satisfies the window's rows but for the
    !! two couplings the window drops: lo_out*x(i_prev) in its first row and
    !! up_out*x(i_next) in its last, where i_prev and i_next are the unknowns
    !! just outside it. The window's own solution therefore differs from x at
    !! row i by
    !!
    !!   h(1)*lo_out*x(i_prev) + h(mw)*up_out*x(i_next)
    !!
    !! with h row i of the window's inverse. With data |d| <= 1, |x(j)| is at
    !! most sum(|g_j|), for g_j row j of the whole system's inverse, and the
    !! window is enough when that bound is within epsilon of the one on
    !! x_s or x_e itself. The bound has no differences of near-equal values,
    !! so it falls to zero with the window rather than to round-off. The rows
    !! of the inverses solve the transposed systems for a unit vector.
    real(dp), intent(in) :: lo(:), up(:)
    integer, intent(in) :: np, me

    type(reduced_lu_t) :: lu_t, lw_t
    real(dp), allocatable :: g(:), h(:), lo_w(:), up_w(:)
    real(dp) :: ref(2), err, lo_out, up_out, x_prev, x_next
    integer :: m, mw, a, i_prev, i_next
    logical :: enough

    m = 2*np
    ! The transpose has sub-diagonal up(i - 1) and super-diagonal lo(i + 1),
    ! cyclically
    call factorise_cyclic(lu_t, cshift(up, -1), cshift(lo, 1))
    do a = 1, 2
      ref(a) = inverse_row_sum(lu_t, 2*me + a)
    end do

    ! Only windows that leave out a rank, 2*w + 1 < np
    do w = 0, (np - 2)/2
      mw = 2*(2*w + 1)
      lo_w = window_rows(lo, me, w, np)
      up_w = window_rows(up, me, w, np)
      lo_out = lo_w(1)
      up_out = up_w(mw)
      lo_w(1) = 0._dp
      up_w(mw) = 0._dp
      call factorise_open(lw_t, cshift(up_w, -1), cshift(lo_w, 1))

      ! The unknowns just before and after the window, cyclically
      i_prev = modulo(2*modulo(me - w, np) - 1, m) + 1
      i_next = modulo(2*modulo(me + w, np) + 2, m) + 1
      x_prev = inverse_row_sum(lu_t, i_prev)
      x_next = inverse_row_sum(lu_t, i_next)

      enough = .true.
      do a = 1, 2
        allocate (h(mw))
        h = 0._dp
        h(2*w + a) = 1._dp
        call solve_factorised(lw_t, h)
        err = abs(h(1)*lo_out)*x_prev + abs(h(mw)*up_out)*x_next
        if (err > epsilon(1._dp)*ref(a)) enough = .false.
        deallocate (h)
      end do
      if (enough) return
    end do
    w = np

  contains

    real(dp) function inverse_row_sum(lu_tr, i) result(s)
      !! sum(|row i of the inverse|), from the transpose's factorisation
      type(reduced_lu_t), intent(in) :: lu_tr
      integer, intent(in) :: i

      allocate (g(lu_tr%m))
      g = 0._dp
      g(i) = 1._dp
      call solve_factorised(lu_tr, g)
      s = sum(abs(g))
      deallocate (g)
    end function inverse_row_sum

  end function window_halfwidth

  pure function window_rows(a, me, w, np) result(b)
    !! The entries of a, a vector over the rows of the whole system, for the
    !! rows of the window of w ranks on each side of rank me, in its order
    real(dp), intent(in) :: a(:)
    integer, intent(in) :: me, w, np
    real(dp) :: b(2*(2*w + 1))

    integer :: k, q

    do k = 0, 2*w
      q = modulo(me - w + k, np)
      b(2*k + 1) = a(2*q + 1)
      b(2*k + 2) = a(2*q + 2)
    end do
  end function window_rows

  subroutine factorise_cyclic(lu, lo, up)
    !! Factorise the cyclic system with row i lo(i)*x(i-1) + x(i) +
    !! up(i)*x(i+1), x(0) = x(m) and x(m+1) = x(1), by Sherman-Morrison.
    type(reduced_lu_t), intent(inout) :: lu
    real(dp), intent(in) :: lo(:), up(:)

    !> The unit diagonal makes gamma = -1 safe
    real(dp), parameter :: gamma = -1._dp
    real(dp) :: corner_tr, corner_bl
    integer :: m, i

    m = size(lo)
    lu%m = m
    lu%lo = lo
    corner_tr = lo(1)
    corner_bl = up(m)

    ! Sherman-Morrison with u = (gamma, 0, ..., 0, corner_bl): fold the
    ! corners into the first and last diagonal entries, then z solves the
    ! folded system for u.
    if (allocated(lu%cp)) deallocate (lu%cp, lu%den, lu%z)
    allocate (lu%cp(m), lu%den(m), lu%z(m))
    lu%den(1) = 1._dp - gamma
    lu%cp(1) = up(1)/lu%den(1)
    ! The corner correction of the last entry stays out of the loop: with it
    ! inside, nvfortran 25.3 at -O2 breaks the recurrence through cp(i - 1),
    ! and double precision builds solved a different system.
    do i = 2, m
      lu%den(i) = 1._dp - lu%lo(i)*lu%cp(i - 1)
      lu%cp(i) = up(i)/lu%den(i)
    end do
    lu%den(m) = lu%den(m) - corner_bl*corner_tr/gamma
    lu%cp(m) = up(m)/lu%den(m)
    lu%z = 0._dp
    lu%z(1) = gamma
    lu%z(m) = corner_bl
    call thomas_lu(lu, lu%z)
    lu%corner_g = corner_tr/gamma
    lu%zfac = 1._dp + lu%z(1) + lu%corner_g*lu%z(m)

  end subroutine factorise_cyclic

  subroutine factorise_open(lu, lo, up)
    !! Factorise the tridiagonal system with row i lo(i)*x(i-1) + x(i) +
    !! up(i)*x(i+1), with lo(1) and up(m) ignored. z = 0 makes the
    !! Sherman-Morrison correction of solve_factorised do nothing.
    type(reduced_lu_t), intent(inout) :: lu
    real(dp), intent(in) :: lo(:), up(:)

    integer :: m, i

    m = size(lo)
    lu%m = m
    lu%lo = lo
    if (allocated(lu%cp)) deallocate (lu%cp, lu%den, lu%z)
    allocate (lu%cp(m), lu%den(m), lu%z(m))
    lu%den(1) = 1._dp
    lu%cp(1) = up(1)
    do i = 2, m
      lu%den(i) = 1._dp - lu%lo(i)*lu%cp(i - 1)
      lu%cp(i) = up(i)/lu%den(i)
    end do
    lu%z = 0._dp
    lu%corner_g = 0._dp
    lu%zfac = 1._dp

  end subroutine factorise_open

  subroutine solve_factorised(lu, r)
    !! In place solve of the system factorised in lu, cyclic or not
    type(reduced_lu_t), intent(in) :: lu
    real(dp), intent(inout) :: r(:)

    real(dp) :: fact

    call thomas_lu(lu, r)
    fact = (r(1) + lu%corner_g*r(lu%m))/lu%zfac
    r = r - fact*lu%z
  end subroutine solve_factorised

  subroutine thomas_lu(lu, r)
    !! In place solve of the folded tridiagonal system
    type(reduced_lu_t), intent(in) :: lu
    real(dp), intent(inout) :: r(:)
    integer :: k

    r(1) = r(1)/lu%den(1)
    do k = 2, lu%m
      r(k) = (r(k) - lu%lo(k)*r(k - 1))/lu%den(k)
    end do
    do k = lu%m - 1, 1, -1
      r(k) = r(k) - lu%cp(k)*r(k + 1)
    end do
  end subroutine thomas_lu

  integer function direction_comm(par, dir) result(comm)
    !! The ranks sharing this rank's position in the other two directions,
    !! ordered along dir. Made collectively on first use, and again if the
    !! rank layout changes (a test building a second mesh, say).
    type(par_t), intent(in) :: par
    integer, intent(in) :: dir

    integer :: layout(6), d1, d2, color, ierr

    layout = [par%nrank_dir, par%nproc_dir]
    if (dir_comm(dir) == MPI_COMM_NULL &
        .or. any(comm_layout(:, dir) /= layout)) then
      d1 = modulo(dir, 3) + 1
      d2 = modulo(dir + 1, 3) + 1
      color = par%nrank_dir(d1) + par%nproc_dir(d1)*par%nrank_dir(d2)
      ! Every rank reaches here together, as the split is collective, so the
      ! communicator made for an earlier layout can be freed first.
      if (dir_comm(dir) /= MPI_COMM_NULL) &
        call MPI_Comm_free(dir_comm(dir), ierr)
      call MPI_Comm_split(MPI_COMM_WORLD, color, par%nrank_dir(dir), &
                          dir_comm(dir), ierr)
      comm_layout(:, dir) = layout
    end if
    comm = dir_comm(dir)
  end function direction_comm

end module m_dist_reduced
