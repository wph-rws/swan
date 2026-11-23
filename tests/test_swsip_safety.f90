program test_swsip_safety
!  SWSIP_SAME_RANGE must never accept a blown-up or non-finite solution.
!
!  When frequency coupling is zero (SIG_MAX == 0), SWSIP_SAME_RANGE solves the
!  tridiagonal system along theta directly with a SIMD Thomas sweep. If a pivot
!  is near zero (for example at a blocking point with strong refraction) or if
!  the right-hand side has already grown past SIP's 1E8 residual ceiling,
!  taking the Thomas result without checking the residual writes huge or NaN
!  action densities into AC2, which then sweep across the whole domain.
!
!  These tests exercise SWSIP through its public interface on:
!    1. a well-conditioned tridiagonal system (SIG_MAX = 0), which must converge;
!    2. a near-singular / zero-pivot tridiagonal system (SIG_MAX = 0), which
!       must reject the blown-up solve, increment INOCNV, and keep AC2OLD;
!    3. a well-conditioned tridiagonal system whose initial residual exceeds
!       1E8, which must reject as upstream SIP does and keep AC2OLD;
!    4. a coupled 2D system (SIG_MAX > 0) with weak frequency coupling, which
!       must converge accurately via Line-Jacobi;
!    5. a coupled 2D system (SIG_MAX > 0) with a near-singular pivot and tiny
!       initial residual, which must never write a blown-up or NaN spectrum.
   use swan_computation, only: SWSIP, SWSIP_WORKSPACE, CLEAR_SWSIP_WORKSPACE
   use swan_source_workspaces, only: system_matrix_t
   use swan_spectral_grid, only: MDC, MSC, spectral_window_t
   use swan_computational_grid, only: MCGRD
   use swan_diagnostics_level, only: ITEST
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none

   integer, parameter :: ND_GRID = 12, NS_GRID = 8, NP_GRID = 2
   integer, target :: idcmin(NS_GRID), idcmax(NS_GRID), iscmin(ND_GRID), iscmax(ND_GRID)
   real, target :: imatla(ND_GRID, NS_GRID), imatda(ND_GRID, NS_GRID), &
                   imatua(ND_GRID, NS_GRID), imatra(ND_GRID, NS_GRID), &
                   imat5l(ND_GRID, NS_GRID), imat6u(ND_GRID, NS_GRID)
   real :: ac2(ND_GRID, NS_GRID, NP_GRID), ac2old(ND_GRID, NS_GRID)
   type(spectral_window_t) :: window
   type(system_matrix_t) :: smat

   call setup_problem

   call test_tridiagonal_well_conditioned
   call test_tridiagonal_near_singular_pivot_rejected
   call test_tridiagonal_exploded_rhs_rejected
   call test_coupled_weak_frequency_converges
   call test_coupled_singular_pivot_never_poisons

   call CLEAR_SWSIP_WORKSPACE()
   print *, 'SWSIP safety checks passed'

contains

subroutine setup_problem
   MDC = ND_GRID
   MSC = NS_GRID
   MCGRD = NP_GRID
   ITEST = 0

   idcmin = 2
   idcmax = 9
   iscmin = 1
   iscmax = NS_GRID

   window%idcmin => idcmin
   window%idcmax => idcmax
   window%iscmin => iscmin
   window%iscmax => iscmax
   window%isstop = NS_GRID
   window%iddlow = 2
   window%iddtop = 9
   window%exact_sector = .true.

   smat%imatla => imatla
   smat%imatda => imatda
   smat%imatua => imatua
   smat%imatra => imatra
   smat%imat5l => imat5l
   smat%imat6u => imat6u

   call SWSIP_WORKSPACE()
end subroutine setup_problem

subroutine clear_system
   imatla = 0.0
   imatda = 0.0
   imatua = 0.0
   imatra = 0.0
   imat5l = 0.0
   imat6u = 0.0
   ac2 = 0.0
   ac2old = 0.0
end subroutine clear_system

subroutine test_tridiagonal_well_conditioned
   integer :: id, is, inocnv
   real :: x_exact(ND_GRID, NS_GRID), max_err

   call clear_system
   do is = 1, NS_GRID
      do id = 2, 9
         x_exact(id, is) = 0.5 + 0.1 * real(id) + 0.05 * real(is)
         imatda(id, is) = 4.0
         if (id > 2) imatla(id, is) = -0.8
         if (id < 9) imatua(id, is) = -0.6
      end do
      do id = 2, 9
         imatra(id, is) = imatda(id, is) * x_exact(id, is)
         if (id > 2) imatra(id, is) = imatra(id, is) + imatla(id, is) * x_exact(id - 1, is)
         if (id < 9) imatra(id, is) = imatra(id, is) + imatua(id, is) * x_exact(id + 1, is)
         ac2(id, is, 2) = 0.1
         ac2old(id, is) = 0.1
      end do
   end do

   inocnv = 0
   call SWSIP(ac2, smat, ac2old, 1.0e-5, 20, 0, inocnv, window, 2, 1, 1, .false.)

   call require(inocnv == 0, 'well-conditioned tridiagonal system failed to converge')
   max_err = maxval(abs(ac2(2:9, :, 2) - x_exact(2:9, :)))
   call require(max_err < 1.0e-5, 'well-conditioned tridiagonal solution inaccurate')
end subroutine test_tridiagonal_well_conditioned

!  Build an inconsistent singular tridiagonal system (SIG_MAX = 0) whose
!  Thomas pivots cancel to SMALL = 1e-15:
!    tridiag(1, 1, 1) of size 8 is singular (rows 1,2,4,5,7 force x7+x8 = 1),
!    while row 8 asks for x7+x8 = 2. Direct Thomas divides by SMALL = 1e-15
!    and produces a massive blown-up spectrum (~1e+15) with residual ~1e+8.
!  SWSIP must detect this, increment INOCNV, and keep AC2 equal to AC2OLD.
subroutine test_tridiagonal_near_singular_pivot_rejected
   integer :: id, is, inocnv

   call clear_system
   do is = 1, NS_GRID
      do id = 2, 9
         imatda(id, is) = 1.0
         if (id > 2) imatla(id, is) = 1.0
         if (id < 9) imatua(id, is) = 1.0
         imatra(id, is) = 1.0
         ac2(id, is, 2) = 0.25
         ac2old(id, is) = 0.25
      end do
   end do
   !  Make frequency 3 inconsistent so the near-zero pivot blows X up to ~1e15:
   imatra(9, 3) = 2.0

   inocnv = 0
   call SWSIP(ac2, smat, ac2old, 1.0e-5, 20, 0, inocnv, window, 2, 1, 1, .false.)

   call require(inocnv == 1, 'near-singular tridiagonal blow-up was accepted instead of rejected')
   do is = 1, NS_GRID
      do id = 2, 9
         call require(ieee_is_finite(ac2(id, is, 2)), &
                      'non-finite value written to AC2 after tridiagonal blow-up')
         call require(ac2(id, is, 2) == ac2old(id, is), &
                      'AC2 was overwritten instead of keeping AC2OLD after blow-up')
      end do
   end do
end subroutine test_tridiagonal_near_singular_pivot_rejected

!  Even when the matrix is the identity, an initial residual with sum of
!  squares above 1E8 must be rejected (matching upstream SWSIP iteration 1).
subroutine test_tridiagonal_exploded_rhs_rejected
   integer :: id, is, inocnv

   call clear_system
   do is = 1, NS_GRID
      do id = 2, 9
         imatda(id, is) = 1.0
         imatra(id, is) = 1.0e6
         ac2(id, is, 2) = 0.5
         ac2old(id, is) = 0.5
      end do
   end do

   inocnv = 0
   call SWSIP(ac2, smat, ac2old, 1.0e-5, 20, 0, inocnv, window, 2, 1, 1, .false.)

   call require(inocnv == 1, 'exploded RHS (>1E8 residual) was accepted by direct Thomas')
   do is = 1, NS_GRID
      do id = 2, 9
         call require(ac2(id, is, 2) == ac2old(id, is), &
                      'AC2 was overwritten after exploded RHS rejection')
      end do
   end do
end subroutine test_tridiagonal_exploded_rhs_rejected

subroutine test_coupled_weak_frequency_converges
   integer :: id, is, inocnv
   real :: x_exact(ND_GRID, NS_GRID), max_err

   call clear_system
   do is = 1, NS_GRID
      do id = 2, 9
         x_exact(id, is) = 1.0 + 0.05 * real(id) + 0.02 * real(is)
         imatda(id, is) = 5.0
         if (id > 2) imatla(id, is) = -0.5
         if (id < 9) imatua(id, is) = -0.5
         if (is > 1) imat5l(id, is) = -0.05
         if (is < NS_GRID) imat6u(id, is) = -0.05
      end do
   end do
   do is = 1, NS_GRID
      do id = 2, 9
         imatra(id, is) = imatda(id, is) * x_exact(id, is)
         if (id > 2) imatra(id, is) = imatra(id, is) + imatla(id, is) * x_exact(id - 1, is)
         if (id < 9) imatra(id, is) = imatra(id, is) + imatua(id, is) * x_exact(id + 1, is)
         if (is > 1) imatra(id, is) = imatra(id, is) + imat5l(id, is) * x_exact(id, max(1, is - 1))
         if (is < NS_GRID) imatra(id, is) = imatra(id, is) + imat6u(id, is) * x_exact(id, min(NS_GRID, is + 1))
         ac2(id, is, 2) = 0.2
         ac2old(id, is) = 0.2
      end do
   end do

   inocnv = 0
   call SWSIP(ac2, smat, ac2old, 1.0e-5, 20, 0, inocnv, window, 2, 1, 1, .false.)

   call require(inocnv == 0, 'weakly coupled 2D system failed to converge')
   max_err = maxval(abs(ac2(2:9, :, 2) - x_exact(2:9, :)))
   call require(max_err < 1.0e-4, 'weakly coupled 2D solution inaccurate')
end subroutine test_coupled_weak_frequency_converges

!  Coupled 2D system (SIG_MAX > 0) with a zero pivot and a small non-zero
!  initial residual: neither Line-Jacobi nor the ILU(0) fallback may accept
!  NaN/Inf or a blown-up iterate.
subroutine test_coupled_singular_pivot_never_poisons
   integer :: id, is, inocnv

   call clear_system
   do is = 1, NS_GRID
      do id = 2, 9
         imatda(id, is) = 1.0
         if (id > 2) imatla(id, is) = 1.0
         if (id < 9) imatua(id, is) = 1.0
         if (is > 1) imat5l(id, is) = -1.0e-3
         if (is < NS_GRID) imat6u(id, is) = -1.0e-3
         imatra(id, is) = 1.0
         ac2(id, is, 2) = 0.25
         ac2old(id, is) = 0.25
      end do
   end do
   !  Force a zero pivot on bin (3, 3):
   imatda(3, 3) = 1.0 - 1.0e-15

   inocnv = 0
   call SWSIP(ac2, smat, ac2old, 1.0e-5, 20, 0, inocnv, window, 2, 1, 1, .false.)

   do is = 1, NS_GRID
      do id = 2, 9
         call require(ieee_is_finite(ac2(id, is, 2)), &
                      'non-finite value written to AC2 in coupled singular test')
         call require(abs(ac2(id, is, 2)) < 1.0e4, &
                      'blown-up value written to AC2 in coupled singular test')
      end do
   end do
end subroutine test_coupled_singular_pivot_never_poisons

subroutine require(cond, msg)
   logical, intent(in) :: cond
   character(len=*), intent(in) :: msg
   if (.not. cond) then
      print *, 'FAIL: ', msg
      stop 1
   end if
end subroutine require

end program test_swsip_safety
