module m_tdsops
   use m_common, only: dp, pi, VERT, CELL, &
                       BC_PERIODIC, BC_NEUMANN, BC_DIRICHLET
   use m_logger, only: log_warn, abort_run, str
   use m_dist_reduced, only: reduced_lu_t, factorise_reduced
   use m_mesh_content, only: par_t

   implicit none

   type :: tdsops_t
      !! Tridiagonal Solver Operators class.
      !!
      !! Operator arrays are preprocessed in this class based on the arguments
      !! provided. dist_fw and dist_bw are used in the first phase of the
      !! distributed tridiagonal solver algorithm. dist_sa and dist_sc are used
      !! in the final substitution phase. See the kernels_dist.f90 files in the
      !! relevant backend folders.
      !! coeff arrays define the specific rules of building the RHS
      !! corresponding to the tridiagonal system to be solved, and used only in
      !! the first phase of the distributed algorithm when building the RHS.
      !! If a boundary condition is defined then coeffs_s and coeffs_e differ
      !! from coeffs array and define the RHS rule for the first and last 4
      !! entries in the tridiagonal system (n_halo = 4).
      !!
      !! This class does not know about the current rank or its relative
      !! location among other ranks. All the operator arrays here are used when
      !! executing a distributed tridiagonal solver phase one or two.
      real(dp), allocatable, dimension(:) :: dist_fw, dist_bw, & !! fw/bw phase
                                             dist_sa, dist_sc, & !! back subs.
                                             dist_af !! the auxiliary factors
      real(dp), allocatable, dimension(:) :: thom_f, thom_s, thom_w, thom_p
      real(dp), allocatable :: stretch(:), stretch_correct(:)
      real(dp), allocatable :: coeffs(:), coeffs_s(:, :), coeffs_e(:, :)
      real(dp) :: alpha, a, b, c = 0._dp, d = 0._dp !! Compact scheme coeffs
      real(dp) :: beta = 0._dp !! LHS 2nd off-diagonal (pentadiag LHS only)
      real(dp) :: beta_lhs_s = 0._dp !! j=1 backward-sub beta (0/2β Neumann, β otherwise)
      logical :: periodic
      logical :: has_stretch_correct = .false. !! .true. if any stretch_correct /= 0
      logical :: pentadiag = .false. !! .true. for pentadiagonal LHS schemes
    !! Solve with the serial Thomas algorithm instead of the distributed one.
    !! The distributed solver truncates a neighbour's influence at the
    !! subdomain edge, which is invisible for the well-conditioned derivative
    !! operators but not for the low-pass filter, whose system is only
    !! marginally diagonally dominant as alpha approaches 0.5. Thomas is
    !! serial along the line, so this is only valid when the direction is not
    !! decomposed.
      logical :: prefer_thomas = .false.
    !! Where the direction is decomposed, solve the reduced system of the
    !! distributed solver exactly instead (m_dist_reduced) rather than with
    !! the neighbour-only approximation. It costs a gather along the
    !! direction, so it is kept for the operators that need it. Set it with
    !! set_dist_exact, which also factorises the reduced system.
      logical :: dist_exact = .false.
      !> Factorisation of the reduced system, made by set_dist_exact
      type(reduced_lu_t) :: reduced
      integer :: n_tds !! Tridiagonal system size
      integer :: n_rhs !! Right-hand-side builder size
      integer :: move = 0 !! move between vertices and cell centres
      integer :: n_halo !! number of halo points
   contains
      procedure :: deriv_1st, deriv_2nd, interpl_mid, stagder_1st, lowpass
      procedure :: preprocess_dist, preprocess_penta_dist, preprocess_thom
      procedure :: set_dist_exact
   end type tdsops_t

   interface tdsops_t
      module procedure tdsops_init
   end interface tdsops_t

   type :: dirps_t
    !! Directional tridiagonal solver container.
    !!
    !! This class contains the preprocessed tridiagonal solvers for operating
    !! in each coordinate direction.
      class(tdsops_t), allocatable :: der1st, der1st_sym, der2nd, der2nd_sym, &
         stagder_v2p, stagder_p2v, interpl_v2p, interpl_p2v, &
         lowpass, lowpass_sym
      integer :: dir
   end type dirps_t

contains

   function tdsops_init( &
      n_tds, delta, operation, scheme, bc_start, bc_end, &
      stretch, stretch_correct, n_halo, from_to, sym, c_nu, nu0_nu, &
      filter_alpha &
      ) result(tdsops)
    !! Constructor function for the tdsops_t class.
    !!
    !! 'n_tds', 'delta', 'operation', 'scheme', 'bc_start', and 'bc_end' are
    !! necessary arguments. The remaining arguments are optional.
    !!
    !! 'stretch' is for obtaining the correct derivations in a stretched mesh
    !! 'stretch_correct' is for correcting the second derivative with the first
    !!
    !! 'from_to' is necessary for interpolation and staggered derivative, and
    !! it can be 'v2p' or 'p2v'.
    !! If the specific region the instance is operating is not a boundary
    !! region, then 'bc_start' and 'bc_end' are BC_HALO.
    !!
    !! 'sym' is relevant when the BC is free-slip. If sym is .true. then it
    !! means the field we operate on is assumed to be an even function
    !! (symmetric, cos type) across the boundary. If it is .false. it means
    !! the field is assumed to be an odd function (anti-symmetric, sin type).
    !!
    !! 'c_nu', 'nu0_nu' are relevant when operation is second order
    !! derivative and scheme is compact6-hyperviscous.
      implicit none

      type(tdsops_t) :: tdsops !! return value of the function

      integer, intent(in) :: n_tds !! Tridiagonal system size
      real(dp), intent(in) :: delta !! Grid spacing
      character(*), intent(in) :: operation, scheme
      integer, intent(in) :: bc_start, bc_end !! Boundary Cond.
      real(dp), optional, intent(in) :: stretch(:) !! Stretching coefficients
      real(dp), optional, intent(in) :: stretch_correct(:) !! Stretch correction
      integer, optional, intent(in) :: n_halo !! Number of halo cells
      character(*), optional, intent(in) :: from_to !! 'v2p' or 'p2v'
      logical, optional, intent(in) :: sym !! (==npaire), only for Neumann BCs
      real(dp), optional, intent(in) :: c_nu, nu0_nu !! params for hypervisc.
      real(dp), optional, intent(in) :: filter_alpha !! low-pass filter parameter
#ifdef SINGLE_PREC
      real(dp) :: tol = 1e-12
#else
      real(dp) :: tol = 1e-16
#endif

      integer :: n, n_stencil

      tdsops%n_tds = n_tds

      ! we need special treatment in the right-hand-side build stage for
      ! the very last point in the domain if output length is smaller than
      ! the input length
      if (present(from_to)) then
         if ((bc_end == BC_NEUMANN .or. bc_end == BC_DIRICHLET) &
             .and. from_to == 'v2p') then
            tdsops%n_rhs = n_tds + 1
         else
            tdsops%n_rhs = n_tds
         end if
      else
         tdsops%n_rhs = n_tds
      end if

      if (present(n_halo)) then
         tdsops%n_halo = n_halo
         if (n_halo /= 4) then
            call log_warn('n_halo is set to '//str(n_halo)//', be careful! &
                          &The default is 4 and there are quite a few places &
                          &where things are hardcoded assuming n_halo is 4.')
         end if
      else
         tdsops%n_halo = 4
      end if

      ! n_rhs >= n_tds, n is used when its better to allocate a larger size
      n = tdsops%n_rhs

      ! preprocessed coefficient arrays for the distributed algorithm
      allocate (tdsops%dist_fw(n), tdsops%dist_bw(n))
      allocate (tdsops%dist_sa(n), tdsops%dist_sc(n))
      allocate (tdsops%dist_af(n))

      ! preprocessed coefficient arrays for the Thomas algorithm
      allocate (tdsops%thom_f(n), tdsops%thom_s(n))
      allocate (tdsops%thom_w(n), tdsops%thom_p(n))

      ! RHS coefficient arrays
      n_stencil = 2*tdsops%n_halo + 1
      allocate (tdsops%coeffs(n_stencil))
      allocate (tdsops%coeffs_s(n_stencil, tdsops%n_halo))
      allocate (tdsops%coeffs_e(n_stencil, tdsops%n_halo))

      allocate (tdsops%stretch(n_tds))
      if (present(stretch)) then
         tdsops%stretch(:) = stretch(:)
      else
         tdsops%stretch(:) = 1._dp
      end if

      allocate (tdsops%stretch_correct(n_tds))
      if (present(stretch_correct)) then
         tdsops%stretch_correct(:) = stretch_correct(:)
      else
         tdsops%stretch_correct(:) = 0._dp
      end if
      tdsops%has_stretch_correct = any(tdsops%stretch_correct /= 0._dp)

      tdsops%periodic = bc_start == BC_PERIODIC .and. bc_end == BC_PERIODIC

      if (operation == 'first-deriv') then
         call tdsops%deriv_1st(delta, scheme, bc_start, bc_end, sym)
      else if (operation == 'second-deriv') then
         call tdsops%deriv_2nd(delta, scheme, bc_start, bc_end, sym, &
                               c_nu, nu0_nu)
      else if (operation == 'interpolate') then
         call tdsops%interpl_mid(scheme, from_to, bc_start, bc_end, sym)
      else if (operation == 'stag-deriv') then
         call tdsops%stagder_1st(delta, scheme, from_to, bc_start, bc_end, sym)
      else if (operation == 'filter') then
         if (.not. present(filter_alpha)) &
            call abort_run('filter operation requires filter_alpha')
         call tdsops%lowpass(filter_alpha, bc_start, bc_end, sym)
      else
         call abort_run('operation is not defined')
      end if

      select case (from_to)
      case ('v2p')
         tdsops%move = 1
      case ('p2v')
         tdsops%move = -1
      case default
         tdsops%move = 0
      end select

      ! For pentadiag schemes, dist_sa holds the l2 (sub-2) LU factor, not the
      ! distributed-algorithm reduction coefficient. Skip the distributed-solver
      ! health check in that case. The filter is skipped too: it is solved with
      ! Thomas unless its direction is decomposed, which only the caller knows,
      ! so tdsops_setup reports its truncation there.
      if (.not. tdsops%pentadiag .and. operation /= 'filter' &
          .and. tdsops%dist_sa(n_tds) > tol) then
         ! The subdomain size can differ between ranks, so each reports its own.
         call log_warn('There are '//str(n_tds)//' points in a subdomain, ' &
                       //'it may be too few! The entry the distributed &
                         &solver ' &
                       //'disregards in the '//operation//' operation is: ' &
                       //str(tdsops%dist_sa(n_tds))//'. It may result in ' &
                       //'numerical errors with the distributed solver!', &
                       all_ranks=.true.)
      end if

   end function tdsops_init

   subroutine deriv_1st(self, delta, scheme, bc_start, bc_end, sym)
      implicit none

      class(tdsops_t), intent(inout) :: self
      real(dp), intent(in) :: delta
      character(*), intent(in) :: scheme
      integer, intent(in) :: bc_start, bc_end
      logical, optional, intent(in) :: sym

      real(dp), allocatable :: dist_b(:)
      real(dp) :: alpha, afi, bfi, cfi
      integer :: i, n, n_halo
      logical :: symmetry

      if (self%n_halo < 2) call abort_run('First derivative require &
              &n_halo >= 2')

      if (present(sym)) then
         symmetry = sym
      else
         symmetry = .false.
      end if

      ! alpha is alfa

      ! Every valid scheme overwrites these; abort_run stops the others.
      alpha = 0._dp; afi = 0._dp; bfi = 0._dp; cfi = 0._dp
      select case (scheme)
      case ('compact6')
         alpha = 1._dp/3._dp
         afi = 7._dp/9._dp/delta
         bfi = 1._dp/36._dp/delta
         cfi = 0._dp
      case ('compact10_penta')
         ! Lele (1992) Table 1, 10th-order pentadiagonal first derivative.
         ! LHS: beta*f'_{i-2} + alpha*f'_{i-1} + f'_i + alpha*f'_{i+1} + beta*f'_{i+2}
         ! RHS: a*(f_{i+1}-f_{i-1})/(2h) + b*(f_{i+2}-f_{i-2})/(4h) + c*(f_{i+3}-f_{i-3})/(6h)
         ! Coefficients match Compack3D (Song et al. 2022, COEF_A/B/C in benchmark).
         !
         ! BC_PERIODIC: coeffs_s/e stay as interior stencil (set above).
         ! preprocess_penta_dist falls through to the BC_DIRICHLET path, giving
         ! the correct non-cyclic interior factorisation reused by der_penta_periodic
         ! for the Sherman-Morrison-Woodbury cyclic correction.
         self%pentadiag = .true.
         alpha = 1._dp/2._dp
         self%beta = 1._dp/20._dp
         afi = 17._dp/24._dp/delta   ! a/(2h): a=17/12
         bfi = 101._dp/600._dp/delta ! b/(4h): b=101/150
         cfi = 1._dp/600._dp/delta   ! c/(6h): c=1/100
      case ('compact2')
         alpha = 0._dp
         afi = 0.5_dp/delta
         bfi = 0._dp
         cfi = 0._dp
      case default
         call abort_run('scheme is not defined')
      end select

      self%alpha = alpha
      self%a = afi; self%b = bfi; self%c = cfi

      self%coeffs(:) = [0._dp, -cfi, -bfi, -afi, &
                        0._dp, &
                        afi, bfi, cfi, 0._dp]

      do i = 1, self%n_halo
         self%coeffs_s(:, i) = self%coeffs(:)
         self%coeffs_e(:, i) = self%coeffs(:)
      end do

      if (.not. self%pentadiag) then
         self%dist_sa(:) = alpha; self%dist_sc(:) = alpha
      end if

      n = self%n_tds
      n_halo = self%n_halo

      allocate (dist_b(self%n_rhs))
      dist_b(:) = 1._dp

      select case (bc_start)
      case (BC_NEUMANN)
         if (.not. self%pentadiag) then
            if (symmetry) then
               ! sym == .true.; d(uu)/dx, dv/dx, dw/dx
               !                d(vv)/dy, du/dy, dw/dy
               !                d(ww)/dz, du/dz, dv/dz
               self%dist_sa(1) = 0._dp
               self%dist_sc(1) = 0._dp
               self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                      0._dp, &
                                      0._dp, 0._dp, 0._dp, 0._dp]
               self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, -afi, &
                                      -bfi, &
                                      afi, bfi, 0._dp, 0._dp]
            else
               ! sym == .false.; d(uv)/dx, d(uw)/dx, du/dx
               !                 d(vu)/dy, d(vw)/dy, dv/dy
               !                 d(wu)/dz, d(wv)/dz, dw/dz
               self%dist_sa(1) = 0._dp
               self%dist_sc(1) = 2*alpha
               self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                      0._dp, &
                                      2*afi, 2*bfi, 0._dp, 0._dp]
               self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, -afi, &
                                      bfi, &
                                      afi, bfi, 0._dp, 0._dp]
            end if
         end if
      case (BC_DIRICHLET)
         select case (scheme)
         case ('compact6')
            ! first line (compact6 tridiag)
            self%dist_sa(1) = 0._dp
            self%dist_sc(1) = 2._dp
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   -2.5_dp, &
                                   2._dp, 0.5_dp, 0._dp, 0._dp]
            self%coeffs_s(:, 1) = self%coeffs_s(:, 1)/delta
            ! second line
            self%dist_sa(2) = 0.25_dp
            self%dist_sc(2) = 0.25_dp
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, -0.75_dp, &
                                   0._dp, &
                                   0.75_dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_s(:, 2) = self%coeffs_s(:, 2)/delta
         case ('compact10_penta')
            ! TODO: This is not tested in the compact10_penta test, not flagged when an error was present.
            ! compact10_penta: rows 1-2 use compact one-sided closures (same α,β as
            ! interior; 4th-order). Ghost halos unused for Dirichlet (u_s=0).
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   -529._dp/240._dp, &
                                   71._dp/20._dp, -9._dp/4._dp, &
                                   67._dp/60._dp, -17._dp/80._dp]
            self%coeffs_s(:, 1) = self%coeffs_s(:, 1)/delta
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, &
                                   -301._dp/240._dp, 103._dp/120._dp, &
                                   -3._dp/40._dp, 13._dp/24._dp, &
                                   -17._dp/240._dp, 0._dp]
            self%coeffs_s(:, 2) = self%coeffs_s(:, 2)/delta
         case ('compact2')
            ! First line: The Dirichlet BC with second-order constraints as detailed in Lele, 1992, equation 4.1.1.
            ! TODO: Is there a better choice for these? Go through the Thomas and distributed algorithms to check.
            self%dist_sa(1) = 0._dp
            self%dist_sc(1) = 0._dp
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   0._dp, &
                                   -1.5_dp, 2._dp, -0.5_dp, 0._dp]
            self%coeffs_s(:, 1) = self%coeffs_s(:, 1)/delta
         end select
      end select

      select case (bc_end)
      case (BC_NEUMANN)
         if (.not. self%pentadiag) then
            if (symmetry) then
               ! sym == .true.; d(uu)/dx, dv/dx, dw/dx
               !                d(vv)/dy, du/dy, dw/dy
               !                d(ww)/dz, du/dz, dv/dz
               self%dist_sa(n) = 0._dp
               self%dist_sc(n) = 0._dp
               self%coeffs_e(:, n_halo) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                           0._dp, &
                                           0._dp, 0._dp, 0._dp, 0._dp]
               self%coeffs_e(:, n_halo - 1) = [0._dp, 0._dp, -bfi, -afi, &
                                               bfi, &
                                               afi, 0._dp, 0._dp, 0._dp]
            else
               ! sym == .false.; d(uv)/dx, d(uw)/dx, du/dx
               !                 d(vu)/dy, d(vw)/dy, dv/dy
               !                 d(wu)/dz, d(wv)/dz, dw/dz
               self%dist_sa(n) = 2*alpha
               self%dist_sc(n) = 0._dp
               self%coeffs_e(:, n_halo) = [0._dp, 0._dp, -2*bfi, -2*afi, &
                                           0._dp, &
                                           0._dp, 0._dp, 0._dp, 0._dp]
               self%coeffs_e(:, n_halo - 1) = [0._dp, 0._dp, -bfi, -afi, &
                                               -bfi, &
                                               afi, 0._dp, 0._dp, 0._dp]
            end if
         end if
      case (BC_DIRICHLET)
         select case (scheme)
         case ('compact6')
            ! last line (compact6 tridiag)
            self%dist_sa(n) = 2._dp
            self%dist_sc(n) = 0._dp
            self%coeffs_e(:, n_halo) = [0._dp, 0._dp, -0.5_dp, -2._dp, &
                                        2.5_dp, &
                                        0._dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, n_halo) = self%coeffs_e(:, n_halo)/delta
            ! second last line
            self%dist_sa(n - 1) = 0.25_dp
            self%dist_sc(n - 1) = 0.25_dp
            self%coeffs_e(:, n_halo - 1) = [0._dp, 0._dp, 0._dp, -0.75_dp, &
                                            0._dp, &
                                            0.75_dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, n_halo - 1) = self%coeffs_e(:, n_halo - 1)/delta
         case ('compact10_penta')
            ! compact10_penta: rows N, N-1 use compact one-sided closures (mirrored).
            self%coeffs_e(:, n_halo) = [17._dp/80._dp, -67._dp/60._dp, &
                                        9._dp/4._dp, -71._dp/20._dp, &
                                        529._dp/240._dp, &
                                        0._dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, n_halo) = self%coeffs_e(:, n_halo)/delta
            self%coeffs_e(:, n_halo - 1) = [0._dp, 17._dp/240._dp, &
                                            -13._dp/24._dp, 3._dp/40._dp, &
                                            -103._dp/120._dp, &
                                            301._dp/240._dp, 0._dp, 0._dp, &
                                            0._dp]
            self%coeffs_e(:, n_halo - 1) = self%coeffs_e(:, n_halo - 1)/delta
         case ('compact2')
            ! Last line: The Dirichlet BC with second-order constraints as detailed in Lele, 1992, equation 4.1.1.
            ! TODO: Is there a better choice for these? Go through the Thomas and distributed algorithms to check.
            self%dist_sa(n) = 0._dp
            self%dist_sc(n) = 0._dp
            self%coeffs_e(:, n_halo) = [0._dp, 0._dp, -1._dp/6._dp, &
                                        -2._dp/3._dp, &
                                        1._dp, &
                                        0._dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, n_halo) = self%coeffs_e(:, n_halo)/delta
         end select
      end select

      if (self%pentadiag) then
         call self%preprocess_penta_dist(bc_start, bc_end, symmetry)
      else
         call self%preprocess_thom(dist_b)
         call self%preprocess_dist(dist_b)
      end if

   end subroutine deriv_1st

   subroutine lowpass(self, af, bc_start, bc_end, sym)
    !! Tridiagonal low-pass filter, matching Incompact3d's `filter`.
    !!
    !! Motheau & Abraham (JCP 2016) tridiagonal filtering with the
    !! coefficients of Gaitonde & Visbal (1998):
    !!
    !!   af*fh(i-1) + fh(i) + af*fh(i+1) =
    !!     a*f(i) + b*(f(i+1)+f(i-1)) + c*(f(i+2)+f(i-2)) + d*(f(i+3)+f(i-3))
    !!
    !! where b, c and d already absorb the halving. The transfer function
    !! vanishes at k*dx = pi for any admissible af, so the 2*dx mode is
    !! removed outright; af controls only how sharply the cut-off is
    !! approached. af must lie in (-0.5, 0.5), and af -> 0.5 is the sharpest,
    !! leaving resolved scales essentially untouched.
    !!
    !! This is what keeps the collocated divergence small enough that the
    !! skew-symmetric convection conserves momentum: compact schemes cannot
    !! dissipate the 2*dx mode, and the staggered pressure projection cannot
    !! see it.
      implicit none

      class(tdsops_t), intent(inout) :: self
      real(dp), intent(in) :: af !! filter parameter, -0.5 < af < 0.5
      integer, intent(in) :: bc_start, bc_end
      logical, optional, intent(in) :: sym

      real(dp), allocatable :: dist_b(:)
      real(dp) :: ai, bi, ci, di
      real(dp) :: a2, b2, c2, d2, a3, b3, c3, d3, e3, f3
      real(dp) :: s
      integer :: i, n, n_halo
      logical :: symmetry

      if (self%n_halo < 3) call abort_run('Low-pass filter requires n_halo &
              &>= 3')
      if (abs(af) >= 0.5_dp) &
         call abort_run('Low-pass filter needs -0.5 < af < 0.5')

      if (present(sym)) then
         symmetry = sym
      else
         symmetry = .false.
      end if

      n = self%n_tds
      n_halo = self%n_halo

      ! Interior stencil (Gaitonde & Visbal); b, c, d carry the factor 1/2.
      ai = (11._dp + 10._dp*af)/16._dp
      bi = 0.5_dp*(15._dp + 34._dp*af)/32._dp
      ci = 0.5_dp*(-3._dp + 6._dp*af)/16._dp
      di = 0.5_dp*(1._dp - 2._dp*af)/32._dp

      self%alpha = af
      self%a = ai; self%b = bi; self%c = ci; self%d = di

      self%coeffs(:) = [0._dp, di, ci, bi, &
                        ai, &
                        bi, ci, di, 0._dp]

      do i = 1, n_halo
         self%coeffs_s(:, i) = self%coeffs(:)
         self%coeffs_e(:, i) = self%coeffs(:)
      end do

      self%dist_sa(:) = af; self%dist_sc(:) = af

      allocate (dist_b(self%n_rhs))
      dist_b(:) = 1._dp

      ! A free-slip boundary reflects the stencil: an even field folds points
      ! back with a plus sign, an odd field with a minus sign and vanishes on
      ! the boundary itself. s carries that sign.
      if (symmetry) then
         s = 1._dp
      else
         s = -1._dp
      end if

      select case (bc_start)
      case (BC_NEUMANN)
         if (symmetry) then
            ! f(0)=f(2), f(-1)=f(3), f(-2)=f(4)
            self%dist_sa(1) = 0._dp
            self%dist_sc(1) = 2._dp*af
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   ai, &
                                   2._dp*bi, 2._dp*ci, 2._dp*di, 0._dp]
         else
            ! An odd field is zero on the boundary, so row 1 states fh(1) = 0.
            self%dist_sa(1) = 0._dp
            self%dist_sc(1) = 0._dp
            self%coeffs_s(:, 1) = 0._dp
         end if
         self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, bi, &
                                ai + s*ci, &
                                bi + s*di, ci, di, 0._dp]
         self%coeffs_s(:, 3) = [0._dp, 0._dp, ci, bi + s*di, &
                                ai, &
                                bi, ci, di, 0._dp]
      case (BC_DIRICHLET)
         ! Boundary point unfiltered; points 2 and 3 use the one-sided third-
         ! and fifth-order closures.
         a2 = 1._dp/8._dp + 3._dp/4._dp*af
         b2 = 5._dp/8._dp + 3._dp/4._dp*af
         c2 = 3._dp/8._dp + af/4._dp
         d2 = -1._dp/8._dp + af/4._dp
         a3 = -1._dp/32._dp + af/16._dp
         b3 = 5._dp/32._dp + 11._dp/16._dp*af
         c3 = 11._dp/16._dp + 5._dp*af/8._dp
         d3 = 5._dp/16._dp + 3._dp*af/8._dp
         e3 = -5._dp/32._dp + 5._dp*af/16._dp
         f3 = 1._dp/32._dp - af/16._dp

         self%dist_sa(1) = 0._dp
         self%dist_sc(1) = 0._dp
         self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                1._dp, &
                                0._dp, 0._dp, 0._dp, 0._dp]
         self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, a2, &
                                b2, &
                                c2, d2, 0._dp, 0._dp]
         self%coeffs_s(:, 3) = [0._dp, 0._dp, a3, b3, &
                                c3, &
                                d3, e3, f3, 0._dp]
      end select

      select case (bc_end)
      case (BC_NEUMANN)
         if (symmetry) then
            self%dist_sa(n) = 2._dp*af
            self%dist_sc(n) = 0._dp
            self%coeffs_e(:, n_halo) = [0._dp, 2._dp*di, 2._dp*ci, 2._dp*bi, &
                                        ai, &
                                        0._dp, 0._dp, 0._dp, 0._dp]
         else
            self%dist_sa(n) = 0._dp
            self%dist_sc(n) = 0._dp
            self%coeffs_e(:, n_halo) = 0._dp
         end if
         self%coeffs_e(:, n_halo - 1) = [0._dp, di, ci, bi + s*di, &
                                         ai + s*ci, &
                                         bi, 0._dp, 0._dp, 0._dp]
         self%coeffs_e(:, n_halo - 2) = [0._dp, di, ci, bi, &
                                         ai, &
                                         bi + s*di, ci, 0._dp, 0._dp]
      case (BC_DIRICHLET)
         a2 = 1._dp/8._dp + 3._dp/4._dp*af
         b2 = 5._dp/8._dp + 3._dp/4._dp*af
         c2 = 3._dp/8._dp + af/4._dp
         d2 = -1._dp/8._dp + af/4._dp
         a3 = -1._dp/32._dp + af/16._dp
         b3 = 5._dp/32._dp + 11._dp/16._dp*af
         c3 = 11._dp/16._dp + 5._dp*af/8._dp
         d3 = 5._dp/16._dp + 3._dp*af/8._dp
         e3 = -5._dp/32._dp + 5._dp*af/16._dp
         f3 = 1._dp/32._dp - af/16._dp

         self%dist_sa(n) = 0._dp
         self%dist_sc(n) = 0._dp
         self%coeffs_e(:, n_halo) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                     1._dp, &
                                     0._dp, 0._dp, 0._dp, 0._dp]
         self%coeffs_e(:, n_halo - 1) = [0._dp, 0._dp, d2, c2, &
                                         b2, &
                                         a2, 0._dp, 0._dp, 0._dp]
         self%coeffs_e(:, n_halo - 2) = [0._dp, f3, e3, d3, &
                                         c3, &
                                         b3, a3, 0._dp, 0._dp]
      end select

      call self%preprocess_thom(dist_b)
      call self%preprocess_dist(dist_b)

   end subroutine lowpass

   subroutine deriv_2nd(self, delta, scheme, bc_start, bc_end, sym, &
                        c_nu, nu0_nu)
      implicit none

      class(tdsops_t), intent(inout) :: self
      real(dp), intent(in) :: delta
      character(*), intent(in) :: scheme
      integer, intent(in) :: bc_start, bc_end
      logical, optional, intent(in) :: sym
      real(dp), optional, intent(in) :: c_nu, nu0_nu

      real(dp), allocatable :: dist_b(:)
      real(dp) :: alpha, asi, bsi, csi, dsi
      real(dp) :: dpis3, xnpi2, xmpi2, den, d2, temp1, temp2
      integer :: i, n, n_halo
      logical :: symmetry

      if (self%n_halo < 4) &
         call abort_run('Second derivative require n_halo >= 4')

      if (present(sym)) then
         symmetry = sym
      else
         symmetry = .false.
      end if

      d2 = delta*delta

      ! alpha is alsa

      ! Every valid scheme overwrites these; abort_run stops the others.
      alpha = 0._dp; asi = 0._dp; bsi = 0._dp; csi = 0._dp; dsi = 0._dp
      select case (scheme)
      case ('compact6')
         alpha = 2._dp/11._dp
         asi = 12._dp/11._dp/d2
         bsi = 3._dp/44._dp/d2
         csi = 0._dp
         dsi = 0._dp
      case ('compact6-hyperviscous')
         if (present(c_nu) .and. present(nu0_nu)) then
            dpis3 = 2._dp*pi/3._dp
            xnpi2 = pi*pi*(1._dp + nu0_nu)
            xmpi2 = dpis3*dpis3*(1._dp + c_nu*nu0_nu)
            den = 405._dp*xnpi2 - 640._dp*xmpi2 + 144._dp
            alpha = 0.5_dp - (320._dp*xmpi2 - 1296._dp)/den
            asi = -(4329._dp*xnpi2/8._dp - 32._dp*xmpi2 &
                    - 140._dp*xnpi2*xmpi2 + 286._dp)/den/d2
            bsi = (2115._dp*xnpi2 - 1792._dp*xmpi2 &
                   - 280._dp*xnpi2*xmpi2 + 1328._dp)/den/(4._dp*d2)
            csi = -(7695._dp*xnpi2/8._dp + 288._dp*xmpi2 &
                    - 180._dp*xnpi2*xmpi2 - 2574._dp)/den/(9._dp*d2)
            dsi = (198._dp*xnpi2 + 128._dp*xmpi2 &
                   - 40._dp*xnpi2*xmpi2 - 736._dp)/den/(16._dp*d2)
         else
            call abort_run('compact6-hyperviscous requires c_nu and nu0_nu')
         end if
      case ('compact2')
         alpha = 0._dp
         asi = 1._dp/d2
         bsi = 0._dp
         csi = 0._dp
         dsi = 0._dp
      case default
         call abort_run('scheme is not defined')
      end select

      self%alpha = alpha
      self%a = asi; self%b = bsi; self%c = csi; self%d = dsi

      self%coeffs(:) = [dsi, csi, bsi, asi, &
                        -2._dp*(asi + bsi + csi + dsi), &
                        asi, bsi, csi, dsi]

      do i = 1, self%n_halo
         self%coeffs_s(:, i) = self%coeffs(:)
         self%coeffs_e(:, i) = self%coeffs(:)
      end do

      self%dist_sa(:) = alpha; self%dist_sc(:) = alpha

      n = self%n_tds
      n_halo = self%n_halo

      allocate (dist_b(self%n_rhs))
      dist_b(:) = 1._dp

      select case (bc_start)
      case (BC_NEUMANN)
         if (symmetry) then
            ! sym == .true.; d2v/dx2, d2w/dx2
            !                d2u/dy2, d2w/dy2
            !                d2u/dz2, d2v/dz2
            self%dist_sa(1) = 0._dp
            self%dist_sc(1) = 2*alpha
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   -2*asi - 2*bsi - 2*csi - 2*dsi, &
                                   2*asi, 2*bsi, 2*csi, 2*dsi]
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, asi, &
                                   -2*asi - bsi - 2*csi - 2*dsi, &
                                   asi + csi, bsi + dsi, csi, dsi]
            self%coeffs_s(:, 3) = [0._dp, 0._dp, bsi, asi + csi, &
                                   -2*asi - 2*bsi - 2*csi - dsi, &
                                   asi, bsi, csi, dsi]
            self%coeffs_s(:, 4) = [0._dp, csi, bsi + dsi, asi, &
                                   -2*asi - 2*bsi - 2*csi - 2*dsi, &
                                   asi, bsi, csi, dsi]
         else
            ! sym == .false.; d2u/dx2
            !                 d2v/dy2
            !                 d2w/dz2
            self%dist_sa(1) = 0._dp
            self%dist_sc(1) = 0._dp
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   0._dp, &
                                   0._dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, asi, &
                                   -2*asi - 3*bsi - 2*csi - 2*dsi, &
                                   asi - csi, bsi - dsi, csi, dsi]
            self%coeffs_s(:, 3) = [0._dp, 0._dp, bsi, asi - csi, &
                                   -2*asi - 2*bsi - 2*csi - 3*dsi, &
                                   asi, bsi, csi, dsi]
            self%coeffs_s(:, 4) = [0._dp, -csi, bsi - dsi, asi, &
                                   -2*asi - 2*bsi - 2*csi - 2*dsi, &
                                   asi, bsi, csi, dsi]
         end if
      case (BC_DIRICHLET)
         select case (scheme)
         case ('compact6')
            ! first line
            self%dist_sa(1) = 0._dp
            self%dist_sc(1) = 11._dp
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   13._dp/d2, &
                                   -27._dp/d2, 15._dp/d2, -1._dp/d2, 0._dp]
            ! second line
            self%dist_sa(2) = 0.1_dp
            self%dist_sc(2) = 0.1_dp
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, 1.2_dp/d2, &
                                   -2.4_dp/d2, &
                                   1.2_dp/d2, 0._dp, 0._dp, 0._dp]
            ! third line
            self%dist_sa(3) = 2._dp/11._dp
            self%dist_sc(3) = 2._dp/11._dp
            temp1 = 3._dp/44._dp/d2; temp2 = 12._dp/11._dp/d2
            self%coeffs_s(:, 3) = [0._dp, 0._dp, temp1, temp2, &
                                   -2._dp*(temp1 + temp2), &
                                   temp2, temp1, 0._dp, 0._dp]
            ! fourth line is same as third
            self%dist_sa(4) = 2._dp/11._dp
            self%dist_sc(4) = 2._dp/11._dp
            self%coeffs_s(:, 4) = self%coeffs_s(:, 3)
         case ('compact2')
            ! first line
            ! Using equation 4.3.2 as seen in Lele, 1992.
            self%dist_sa(1) = 0._dp
            self%dist_sc(1) = 0._dp
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   2._dp/d2, &
                                   -5._dp/d2, 4._dp/d2, -1._dp/d2, 0._dp]
         case ('compact10_penta')
            ! Note: In the absence of having seen an alternative formulation for the pentadiagonal case, this has been included.
            ! TODO: Check whether these are in fact correct.
            ! first line
            self%dist_sa(1) = 0._dp
            self%dist_sc(1) = 11._dp
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   13._dp/d2, &
                                   -27._dp/d2, 15._dp/d2, -1._dp/d2, 0._dp]
            ! second line
            self%dist_sa(2) = 0.1_dp
            self%dist_sc(2) = 0.1_dp
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, 1.2_dp/d2, &
                                   -2.4_dp/d2, &
                                   1.2_dp/d2, 0._dp, 0._dp, 0._dp]
            ! third line
            self%dist_sa(3) = 2._dp/11._dp
            self%dist_sc(3) = 2._dp/11._dp
            temp1 = 3._dp/44._dp/d2; temp2 = 12._dp/11._dp/d2
            self%coeffs_s(:, 3) = [0._dp, 0._dp, temp1, temp2, &
                                   -2._dp*(temp1 + temp2), &
                                   temp2, temp1, 0._dp, 0._dp]
            ! fourth line is same as third
            self%dist_sa(4) = 2._dp/11._dp
            self%dist_sc(4) = 2._dp/11._dp
            self%coeffs_s(:, 4) = self%coeffs_s(:, 3)
         end select
      end select

      select case (bc_end)
      case (BC_NEUMANN)
         if (symmetry) then
            ! sym == .true.; d2v/dx2, d2w/dx2
            !                d2u/dy2, d2w/dy2
            !                d2u/dz2, d2v/dz2
            self%dist_sa(n) = 2*alpha
            self%dist_sc(n) = 0._dp
            self%coeffs_e(:, 4) = [2*dsi, 2*csi, 2*bsi, 2*asi, &
                                   -2*asi - 2*bsi - 2*csi - 2*dsi, &
                                   0._dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, 3) = [dsi, csi, bsi + dsi, asi + csi, &
                                   -2*asi - bsi - 2*csi - 2*dsi, &
                                   asi, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, 2) = [dsi, csi, bsi, asi, &
                                   -2*asi - 2*bsi - 2*csi - dsi, &
                                   asi + csi, bsi, 0._dp, 0._dp]
            self%coeffs_e(:, 1) = [dsi, csi, bsi, asi, &
                                   -2*asi - 2*bsi - 2*csi - 2*dsi, &
                                   asi, bsi + dsi, csi, 0._dp]
         else
            ! sym == .false.; d2u/dx2
            !                 d2v/dy2
            !                 d2w/dz2
            self%dist_sa(n) = 0._dp
            self%dist_sc(n) = 0._dp
            self%coeffs_e(:, 4) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   0._dp, &
                                   0._dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, 3) = [dsi, csi, bsi - dsi, asi - csi, &
                                   -2*asi - 3*bsi - 2*csi - 2*dsi, &
                                   asi, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, 2) = [dsi, csi, bsi, asi, &
                                   -2*asi - 2*bsi - 2*csi - 3*dsi, &
                                   asi - csi, bsi, 0._dp, 0._dp]
            self%coeffs_e(:, 1) = [dsi, csi, bsi, asi, &
                                   -2*asi - 2*bsi - 2*csi - 2*dsi, &
                                   asi, bsi - dsi, -csi, 0._dp]
         end if
      case (BC_DIRICHLET)
         select case (scheme)
         case ('compact6')
            ! last line
            self%dist_sa(n) = 11._dp
            self%dist_sc(n) = 0._dp
            self%coeffs_e(:, 4) = [0._dp, -1._dp/d2, 15._dp/d2, -27._dp/d2, &
                                   13._dp/d2, &
                                   0._dp, 0._dp, 0._dp, 0._dp]
            ! second last line
            self%dist_sa(n - 1) = 0.1_dp
            self%dist_sc(n - 1) = 0.1_dp
            self%coeffs_e(:, 3) = [0._dp, 0._dp, 0._dp, 1.2_dp/d2, &
                                   -2.4_dp/d2, &
                                   1.2_dp/d2, 0._dp, 0._dp, 0._dp]
            ! third last line
            self%dist_sa(n - 2) = 2._dp/11._dp
            self%dist_sc(n - 2) = 2._dp/11._dp
            temp1 = 3._dp/44._dp/d2; temp2 = 12._dp/11._dp/d2
            self%coeffs_e(:, 2) = [0._dp, 0._dp, temp1, temp2, &
                                   -2._dp*(temp1 + temp2), &
                                   temp2, temp1, 0._dp, 0._dp]
            ! fourth last line is same as third last
            self%dist_sa(n - 3) = 2._dp/11._dp
            self%dist_sc(n - 3) = 2._dp/11._dp
            self%coeffs_e(:, 1) = self%coeffs_e(:, 2)
         case ('compact2')
            ! last line
            self%dist_sa(n) = 0._dp
            self%dist_sc(n) = 0._dp
            self%coeffs_e(:, 4) = [0._dp, -1._dp/d2, 14._dp/d2, -5._dp/d2, &
                                   2._dp/d2, &
                                   0._dp, 0._dp, 0._dp, 0._dp]
         case ('compact10_penta')
            ! TODO: This is not tested in the verification tests.
            ! last line
            self%dist_sa(n) = 11._dp
            self%dist_sc(n) = 0._dp
            self%coeffs_e(:, 4) = [0._dp, -1._dp/d2, 15._dp/d2, -27._dp/d2, &
                                   13._dp/d2, &
                                   0._dp, 0._dp, 0._dp, 0._dp]
            ! second last line
            self%dist_sa(n - 1) = 0.1_dp
            self%dist_sc(n - 1) = 0.1_dp
            self%coeffs_e(:, 3) = [0._dp, 0._dp, 0._dp, 1.2_dp/d2, &
                                   -2.4_dp/d2, &
                                   1.2_dp/d2, 0._dp, 0._dp, 0._dp]
            ! third last line
            self%dist_sa(n - 2) = 2._dp/11._dp
            self%dist_sc(n - 2) = 2._dp/11._dp
            temp1 = 3._dp/44._dp/d2; temp2 = 12._dp/11._dp/d2
            self%coeffs_e(:, 2) = [0._dp, 0._dp, temp1, temp2, &
                                   -2._dp*(temp1 + temp2), &
                                   temp2, temp1, 0._dp, 0._dp]
            ! fourth last line is same as third last
            self%dist_sa(n - 3) = 2._dp/11._dp
            self%dist_sc(n - 3) = 2._dp/11._dp
            self%coeffs_e(:, 1) = self%coeffs_e(:, 2)
         end select
      end select

      call self%preprocess_thom(dist_b)
      call self%preprocess_dist(dist_b)

   end subroutine deriv_2nd

   subroutine interpl_mid(self, scheme, from_to, bc_start, bc_end, sym)
      implicit none

      class(tdsops_t), intent(inout) :: self
      character(*), intent(in) :: scheme, from_to
      integer, intent(in) :: bc_start, bc_end
      logical, optional, intent(in) :: sym

      real(dp), allocatable :: dist_b(:)
      real(dp) :: alpha, aici, bici, cici, dici
      integer :: i, n, n_halo

      if (self%n_halo < 4) call abort_run('Interpolation require n_halo >= 4')

      ! alpha is ailcai

      ! Every valid scheme overwrites these; abort_run stops the others.
      alpha = 0._dp; aici = 0._dp; bici = 0._dp; cici = 0._dp; dici = 0._dp
      select case (scheme)
      case ('classic')
         alpha = 0.3_dp
         aici = 0.75_dp
         bici = 0.05_dp
         cici = 0._dp
         dici = 0._dp
      case ('optimised')
         alpha = 0.461658_dp
         dici = 0.00146508_dp
         aici = (75._dp + 70._dp*alpha - 640._dp*dici)/128._dp
         bici = (-25._dp + 126._dp*alpha + 2304._dp*dici)/256._dp
         cici = (3._dp - 10._dp*alpha - 1280._dp*dici)/256._dp
      case ('aggressive')
         alpha = 0.49_dp
         aici = (75._dp + 70._dp*alpha)/128._dp
         bici = (-25._dp + 126._dp*alpha)/256._dp
         cici = (3._dp - 10._dp*alpha)/256._dp
         dici = 0._dp
      case ('classic2')
         alpha = 0._dp
         aici = 0.5_dp
         bici = 0._dp
         cici = 0._dp
         dici = 0._dp
      case default
         call abort_run('scheme is not defined')
      end select

      self%alpha = alpha
      self%a = aici; self%b = bici; self%c = cici; self%d = dici

      select case (from_to)
      case ('v2p')
         self%coeffs(:) = [0._dp, dici, cici, bici, &
                           aici, &
                           aici, bici, cici, dici]
      case ('p2v')
         self%coeffs(:) = [dici, cici, bici, aici, &
                           aici, &
                           bici, cici, dici, 0._dp]
      end select

      do i = 1, self%n_halo
         self%coeffs_s(:, i) = self%coeffs(:)
         self%coeffs_e(:, i) = self%coeffs(:)
      end do

      self%dist_sa(:) = alpha; self%dist_sc(:) = alpha

      n = self%n_tds
      n_halo = self%n_halo

      allocate (dist_b(self%n_rhs))
      dist_b(:) = 1._dp

      select case (bc_start)
      case (BC_NEUMANN)
         self%dist_sa(1) = 0._dp

         select case (from_to)
         case ('v2p')
            ! sym is always .true.
            dist_b(1) = 1._dp + alpha
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   aici, &
                                   aici + bici, bici + cici, cici + dici, dici]
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, bici, &
                                   aici + cici, &
                                   aici + dici, bici, cici, dici]
            self%coeffs_s(:, 3) = [0._dp, 0._dp, cici, bici + dici, &
                                   aici, &
                                   aici, bici, cici, dici]
         case ('p2v')
            ! sym is always .true.
            self%dist_sc(1) = 2*alpha
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   2*aici, &
                                   2*bici, 2*cici, 2*dici, 0._dp]
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, aici + bici, &
                                   aici + cici, &
                                   bici + dici, cici, dici, 0._dp]
            self%coeffs_s(:, 3) = [0._dp, 0._dp, bici + cici, aici + dici, &
                                   aici, &
                                   bici, cici, dici, 0._dp]
            self%coeffs_s(:, 4) = [0._dp, cici + dici, bici, aici, &
                                   aici, &
                                   bici, cici, dici, 0._dp]
         end select
      case (BC_DIRICHLET)
         call abort_run('Dirichlet BC is not supported for midpoint &
                        &interpolations!')
      end select

      select case (bc_end)
      case (BC_NEUMANN)
         self%dist_sc(n) = 0._dp

         select case (from_to)
         case ('v2p')
            ! sym is always .true.
            dist_b(n) = 1._dp + alpha
            self%coeffs_e(:, 4) = 0._dp
            self%coeffs_e(:, 3) = [0._dp, dici, cici + dici, bici + cici, &
                                   aici + bici, &
                                   aici, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, 2) = [0._dp, dici, cici, bici, &
                                   aici + dici, &
                                   aici + cici, bici, 0._dp, 0._dp]
            self%coeffs_e(:, 1) = [0._dp, dici, cici, bici, &
                                   aici, &
                                   aici, bici + dici, cici, 0._dp]
         case ('p2v')
            ! sym is always .true.
            self%dist_sa(n) = 2*alpha
            self%coeffs_e(:, 4) = [2*dici, 2*cici, 2*bici, 2*aici, &
                                   0._dp, &
                                   0._dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, 3) = [dici, cici, bici + dici, aici + cici, &
                                   aici + bici, &
                                   0._dp, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, 2) = [dici, cici, bici, aici, &
                                   aici + dici, &
                                   bici + cici, 0._dp, 0._dp, 0._dp]
            self%coeffs_e(:, 1) = [dici, cici, bici, aici, &
                                   aici, &
                                   bici, cici + dici, 0._dp, 0._dp]
         end select
      case (BC_DIRICHLET)
         call abort_run('Dirichlet BC is not supported for midpoint &
                        &interpolations!')
      end select

      call self%preprocess_thom(dist_b)
      call self%preprocess_dist(dist_b)

   end subroutine interpl_mid

   subroutine stagder_1st(self, delta, scheme, from_to, bc_start, bc_end, sym)
      implicit none

      class(tdsops_t), intent(inout) :: self
      real(dp), intent(in) :: delta
      character(*), intent(in) :: scheme, from_to
      integer, intent(in) :: bc_start, bc_end
      logical, optional, intent(in) :: sym

      real(dp), allocatable :: dist_b(:)
      real(dp) :: alpha, aci, bci
      integer :: i, n, n_halo

      if (self%n_halo < 2) call abort_run('Staggared deriv require n_halo &
              &>= 2')

      ! alpha is alcai

      ! Every valid scheme overwrites these; abort_run stops the others.
      alpha = 0._dp; aci = 0._dp; bci = 0._dp
      select case (scheme)
      case ('compact6')
         alpha = 9._dp/62._dp
         aci = 63._dp/62._dp/delta
         bci = 17._dp/62._dp/3._dp/delta
      case ('compact2')
         alpha = 0._dp
         aci = 1._dp/delta
         bci = 0._dp
      case default
         call abort_run('scheme is not defined')
      end select

      self%alpha = alpha
      self%a = aci; self%b = bci

      select case (from_to)
      case ('v2p')
         self%coeffs(:) = [0._dp, 0._dp, 0._dp, -bci, &
                           -aci, &
                           aci, bci, 0._dp, 0._dp]
      case ('p2v')
         self%coeffs(:) = [0._dp, 0._dp, -bci, -aci, &
                           aci, &
                           bci, 0._dp, 0._dp, 0._dp]
      end select

      do i = 1, self%n_halo
         self%coeffs_s(:, i) = self%coeffs(:)
         self%coeffs_e(:, i) = self%coeffs(:)
      end do

      self%dist_sa(:) = alpha; self%dist_sc(:) = alpha

      n = self%n_tds
      n_halo = self%n_halo

      allocate (dist_b(self%n_rhs))
      dist_b(:) = 1._dp

      select case (bc_start)
      case (BC_NEUMANN)
         self%dist_sa(1) = 0._dp

         select case (from_to)
         case ('v2p')
            ! sym is always .false.
            dist_b(1) = 1._dp + alpha
            self%coeffs_s(:, 1) = [0._dp, 0._dp, 0._dp, 0._dp, &
                                   -aci - 2*bci, &
                                   aci + bci, bci, 0._dp, 0._dp]
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, -bci, &
                                   -aci, &
                                   aci, bci, 0._dp, 0._dp]
         case ('p2v')
            ! sym is always .true.
            self%dist_sc(1) = 0._dp
            self%coeffs_s(:, 1) = 0._dp
            self%coeffs_s(:, 2) = [0._dp, 0._dp, 0._dp, -aci - bci, &
                                   aci, &
                                   bci, 0._dp, 0._dp, 0._dp]
         end select
      case (BC_DIRICHLET)
         call abort_run('Dirichlet BC is not supported for midpoint &
                 &derivatives!')
      end select

      select case (bc_end)
      case (BC_NEUMANN)
         self%dist_sc(n) = 0._dp

         select case (from_to)
         case ('v2p')
            ! sym is always .false.
            dist_b(n) = 1._dp + alpha
            self%coeffs_e(:, n_halo) = 0._dp
            self%coeffs_e(:, n_halo - 1) = [0._dp, 0._dp, 0._dp, -bci, &
                                            -aci - bci, &
                                            aci + 2*bci, 0._dp, 0._dp, 0._dp]
         case ('p2v')
            ! sym is always .true.
            self%dist_sa(n) = 0._dp
            self%coeffs_e(:, n_halo) = 0._dp
            self%coeffs_e(:, n_halo - 1) = [0._dp, 0._dp, -bci, -aci, &
                                            aci + bci, &
                                            0._dp, 0._dp, 0._dp, 0._dp]
         end select
      case (BC_DIRICHLET)
         call abort_run('Dirichlet BC is not supported for &
                 &midpoint derivatives!')
      end select

      call self%preprocess_thom(dist_b)
      call self%preprocess_dist(dist_b)

   end subroutine stagder_1st

   subroutine preprocess_dist(self, dist_b)
      implicit none

      class(tdsops_t), intent(inout) :: self

      real(dp), dimension(:), intent(in) :: dist_b

      integer :: i

      ! Ref DOI: 10.1109/MCSE.2021.3130544
      ! Algorithm 3 in page 4
      ! First two lines first
      do i = 1, 2
         self%dist_sa(i) = self%dist_sa(i)/dist_b(i)
         self%dist_sc(i) = self%dist_sc(i)/dist_b(i)
         self%dist_bw(i) = self%dist_sc(i)
         self%dist_af(i) = 1._dp/dist_b(i)
      end do

      ! Then the remaining in the forward pass
      do i = 3, self%n_tds
         ! Algorithm 3 in ref obtains 'r' coeffs on the fly in line 7.
         ! As we have to solve many RHSs with the same tridiagonal system,
         ! it is better to do a preprocessing first.
         ! So lets store 'r' coeff in dist_fw array.
         self%dist_fw(i) = 1._dp/(dist_b(i) &
                                  - self%dist_sa(i)*self%dist_sc(i - 1))
         ! dist_af is 'a_i' in line 7 of Algorithm 3 in ref.
         self%dist_af(i) = self%dist_sa(i)
         ! We store a_i^* and c_i^* in dist_sa and dist_sc because
         ! we need them later in the substitution phase.
         self%dist_sa(i) = -self%dist_fw(i)*self%dist_sa(i) &
                           *self%dist_sa(i - 1)
         self%dist_sc(i) = self%dist_fw(i)*self%dist_sc(i)
      end do

      ! backward pass starting in line 12 of Algorithm 3.
      do i = self%n_tds - 2, 2, -1
         self%dist_sa(i) = self%dist_sa(i) &
                           - self%dist_sc(i)*self%dist_sa(i + 1)
         self%dist_bw(i) = self%dist_sc(i)
         self%dist_sc(i) = -self%dist_sc(i)*self%dist_sc(i + 1)
      end do

      ! Line 17 and 18 are tricky
      ! First we have a new 'r', we need it.
      ! And for 'r' we need c_0^*...
      ! Now examine closely, c_0^* is set in line 4 and never overwritten!
      ! So we can use dist_sc(1) as is in place of c_0^*.
      ! We need to store this new 'r' somewhere ...
      ! dist_fw(1) is never used, so store this extra 'r' factor here instead
      self%dist_fw(1) = 1._dp/(1._dp - self%dist_sc(1)*self%dist_sa(2))

      ! Finally Line 19 and 20 in Algorithm 3 in ref.
      self%dist_sa(1) = self%dist_fw(1)*self%dist_sa(1)
      self%dist_sc(1) = -self%dist_fw(1)*self%dist_sc(1)*self%dist_sc(2)

   end subroutine preprocess_dist

   subroutine preprocess_thom(self, b)
      implicit none

      class(tdsops_t), intent(inout) :: self
      real(dp), dimension(:), intent(in) :: b

      integer :: i, n

      n = self%n_tds

      self%thom_w = b
      self%thom_f = self%dist_sc
      if (self%periodic) then
         self%thom_w(1) = 2._dp
         self%thom_w(n) = 1._dp + self%alpha*self%alpha
      end if

      self%thom_s(1) = 0._dp
      do i = 2, n
         self%thom_s(i) = self%dist_sa(i)/self%thom_w(i - 1)
         self%thom_w(i) = self%thom_w(i) - self%thom_f(i - 1)*self%thom_s(i)
      end do
      do i = 1, n
         self%thom_w(i) = 1._dp/self%thom_w(i)
      end do

      self%thom_p = [-1._dp, (0._dp, i=2, n - 1), self%alpha]
      do i = 2, n
         self%thom_p(i) = self%thom_p(i) - self%thom_p(i - 1)*self%thom_s(i)
      end do
      self%thom_p(n) = self%thom_p(n)*self%thom_w(n)
      do i = n - 1, 1, -1
         self%thom_p(i) = self%thom_w(i)*(self%thom_p(i) &
                                          - self%thom_f(i)*self%thom_p(i + 1))
      end do

   end subroutine preprocess_thom

   subroutine preprocess_penta_dist(self, bc_start, bc_end, symmetry)
    !! LU preprocessing for non-periodic pentadiagonal Thomas algorithm.
    !!
    !! System: beta*x_{i-2} + alpha*x_{i-1} + x_i + alpha*x_{i+1} + beta*x_{i+2} = r_i
    !!
    !! After LU factorization, L has lower factors l1 (sub-1) and l2 (sub-2);
    !! U has diagonal d, upper-1 factor u1, and upper-2 = beta (constant).
    !!
    !! Array meanings (repurposed for pentadiag, differ from tridiag usage):
    !!   dist_fw(i) = 1/d_i   -- inverse pivot for forward substitution
    !!   dist_af(i) = l1_i    -- lower-1 (alpha) elimination factor
    !!   dist_sa(i) = l2_i    -- lower-2 (beta) elimination factor
    !!   dist_bw(i) = u1_i    -- upper-1 factor for backward substitution
    !!   self%beta  = const   -- upper-2 factor (beta, constant for interior rows)
    !!
    !! BC_NEUMANN modifications:
    !!   sym=True  start: row 1 → f'_1 = 0  (u1_1 = 0); beta_lhs_s = 0
    !!   sym=False start: row 1 → f'_1 + 2α*f'_2 + 2β*f'_3 (u1_1 = 2α); beta_lhs_s = 2β
    !!   sym=True  end:   row n → f'_n = 0  (l1_n = l2_n = 0, d_n = 1)
    !!   sym=False end:   row n → sub-diagonals doubled (2α, 2β)
      implicit none

      class(tdsops_t), intent(inout) :: self
      integer, intent(in) :: bc_start, bc_end
      logical, intent(in) :: symmetry

      integer :: i, n
      real(dp) :: alp, bet, u1_1, l2_i, l1_i, d_i

      alp = self%alpha
      bet = self%beta
      n = self%n_tds

      ! Determine effective upper-1 for row 1 and j=1 backward-sub beta.
      if (bc_start == BC_NEUMANN) then
         if (symmetry) then
            u1_1 = 0._dp           ! row 1 equation: f'_1 = 0
            self%beta_lhs_s = 0._dp
         else
            u1_1 = 2._dp*alp       ! row 1 LHS: f'_1 + 2α*f'_2 + 2β*f'_3
            self%beta_lhs_s = 2._dp*bet
         end if
      else  ! BC_DIRICHLET: compact one-sided closures use same α, β as interior
         u1_1 = alp
         self%beta_lhs_s = bet
      end if

      ! Row 1: no prior rows to eliminate
      self%dist_sa(1) = 0._dp
      self%dist_af(1) = 0._dp
      self%dist_fw(1) = 1._dp    ! d_1 = 1
      self%dist_bw(1) = u1_1     ! u1_1 = modified or alpha

      ! Row 2: eliminate u1_1*x_1 only (no beta row available yet)
      ! For BC_NEUMANN, the ghost f' extension modifies the diagonal at row 2:
      !   sym=T (f' odd extension: f'_0=-f'_2): A[2,2] = 1-β
      !   sym=F (f' even extension: f'_0=+f'_2): A[2,2] = 1+β
      !   Otherwise (Dirichlet or interior): A[2,2] = 1
      self%dist_sa(2) = 0._dp
      self%dist_af(2) = alp                    ! l1_2 = alpha/d_1 = alpha
      if (bc_start == BC_NEUMANN) then
         if (symmetry) then
            d_i = (1._dp - bet) - alp*u1_1
         else
            d_i = (1._dp + bet) - alp*u1_1
         end if
      else  ! BC_DIRICHLET: interior diagonal at row 2
         d_i = 1._dp - alp*u1_1
      end if
      self%dist_fw(2) = 1._dp/d_i
      self%dist_bw(2) = alp - alp*self%beta_lhs_s  ! u1_2 = alpha - l1_2*A[1,3]

      ! Row 3: U[1,3] = beta_lhs_s (not beta), so l2*U[1,3] uses beta_lhs_s here.
      l2_i = bet*self%dist_fw(1)
      l1_i = (alp - l2_i*self%dist_bw(1))*self%dist_fw(2)
      d_i = (1._dp - l2_i*self%beta_lhs_s) - l1_i*self%dist_bw(2)
      self%dist_sa(3) = l2_i
      self%dist_af(3) = l1_i
      self%dist_fw(3) = 1._dp/d_i
      self%dist_bw(3) = alp - l1_i*bet

      ! Rows 4..n: U[i-2,i] = beta (interior rows), standard formula.
      do i = 4, n
         l2_i = bet*self%dist_fw(i - 2)
         l1_i = (alp - l2_i*self%dist_bw(i - 2))*self%dist_fw(i - 1)
         d_i = (1._dp - l2_i*bet) - l1_i*self%dist_bw(i - 1)

         self%dist_sa(i) = l2_i
         self%dist_af(i) = l1_i
         self%dist_fw(i) = 1._dp/d_i
         self%dist_bw(i) = alp - l1_i*bet
      end do

      ! BC_NEUMANN end boundary: fix row n-1 diagonal, then override row n.
      ! The ghost at n+1 modifies A[n-1,n-1] symmetrically to the start boundary:
      !   sym=T (f'_{n+1}=-f'_{n-1}): A[n-1,n-1] = 1-β
      !   sym=F (f'_{n+1}=+f'_{n-1}): A[n-1,n-1] = 1+β
      if (bc_end == BC_NEUMANN) then
         i = n - 1
         l2_i = bet*self%dist_fw(i - 2)
         l1_i = (alp - l2_i*self%dist_bw(i - 2))*self%dist_fw(i - 1)
         if (symmetry) then
            d_i = (1._dp - bet - l2_i*bet) - l1_i*self%dist_bw(i - 1)
         else
            d_i = (1._dp + bet - l2_i*bet) - l1_i*self%dist_bw(i - 1)
         end if
         self%dist_sa(i) = l2_i
         self%dist_af(i) = l1_i
         self%dist_fw(i) = 1._dp/d_i
         self%dist_bw(i) = alp - l1_i*bet

         if (symmetry) then
            ! Row n → f'_n = 0: zero sub-diagonals, pivot=1.
            self%dist_sa(n) = 0._dp
            self%dist_af(n) = 0._dp
            self%dist_fw(n) = 1._dp
            self%dist_bw(n) = 0._dp
         else
            ! Row n sub-diagonals doubled: a_{n,n-2}=2β, a_{n,n-1}=2α.
            l2_i = 2._dp*bet*self%dist_fw(n - 2)
            l1_i = (2._dp*alp - l2_i*self%dist_bw(n - 2))*self%dist_fw(n - 1)
            d_i = 1._dp - l2_i*bet - l1_i*self%dist_bw(n - 1)
            self%dist_sa(n) = l2_i
            self%dist_af(n) = l1_i
            self%dist_fw(n) = 1._dp/d_i
            self%dist_bw(n) = alp - l1_i*bet
         end if
      end if

      ! dist_sc is not used in the pentadiag kernel path
      self%dist_sc(:) = 0._dp

   end subroutine preprocess_penta_dist

   subroutine set_dist_exact(self, par, dir)
    !! Solve the reduced system of the distributed solver exactly along the
    !! decomposed direction dir, and factorise it for that. Collective over
    !! the ranks along dir.
      implicit none

      class(tdsops_t), intent(inout) :: self
      type(par_t), intent(in) :: par
      integer, intent(in) :: dir

      integer :: n

      n = self%n_tds
      call factorise_reduced(self%reduced, self%dist_sa(1), self%dist_sc(1), &
                             self%dist_sa(n), self%dist_sc(n), par, dir)
      self%dist_exact = .true.

   end subroutine set_dist_exact

end module m_tdsops

