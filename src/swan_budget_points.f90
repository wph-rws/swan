module swan_budget_points
!
!     Where the source-term budget is needed.
!
!     The budget (the dissipation, generation, redistribution and
!     transport terms of ADDDIS) is computed only for output: no source
!     term and no part of the iteration reads it back. When an output
!     request asks for such a quantity (LADDS), SWAN worked it out at every
!     visit of every grid point, while an output request at a set of
!     points reads it only at the corners of the meshes around those
!     points. Clearing the budget and summing it in ADDDIS took 6% of the
!     operational so-rp run, which asks DISS at 135 points only.
!
!     MARK_BUDGET_POINTS in swan_output_orchestration marks, before each
!     computation, the grid points that the output requests read, with a
!     margin of one mesh. BUDGET_AT then says at each point visit whether
!     the budget is to be computed there. Where an output request covers
!     the whole grid (a BLOCK on the computational grid), every point is
!     marked. In the cases that this module does not work out (an
!     unstructured grid, MPI, a repeating grid, test points, a point set it
!     does not know), BUDGET_EVERYWHERE stays true and the budget is
!     computed at every point, as before. Where it is computed, it is
!     computed in the same way, so the output is the same bit for bit.
!
   use swan_numerics, only: LADDS
   implicit none
   private

   public :: BUDGET_AT, budget_everywhere, budget_point

!     budget_everywhere : the budget is computed at every grid point
!     budget_point      : otherwise, whether it is computed at this point
   logical, save :: budget_everywhere = .true.
   logical, allocatable, save :: budget_point(:)

contains

!     Whether the budget is computed at grid point IGP in this visit.
logical function BUDGET_AT(IGP)
   integer, intent(in) :: IGP
   BUDGET_AT = LADDS
   if (.not. BUDGET_AT) return
   if (budget_everywhere) return
   BUDGET_AT = budget_point(IGP)
end function BUDGET_AT

end module swan_budget_points
