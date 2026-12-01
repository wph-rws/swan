module swan_transp_x
   implicit none(type, external)
   private
   public :: SwanTranspX
contains

subroutine SwanTranspX (amat, rhs, ac2, ac1, cax, cay, rdx, rdy, obredf, WINDOW, isslow, trac0, trac1, kcgrd, coslat, icmax, &
                        cgo, ecos, esin, use_rank1, no_obst)
   USE swan_service_interfaces, ONLY: STRACE

!   --|-----------------------------------------------------------|--
!     | Delft University of Technology                            |
!     | Faculty of Civil Engineering and Geosciences              |
!     | Environmental Fluid Mechanics Section                     |
!     | P.O. Box 5048, 2600 GA  Delft, The Netherlands            |
!     |                                                           |
!     | Programmer: Marcel Zijlema                                |
!   --|-----------------------------------------------------------|--
!
!
!     SWAN (Simulating WAves Nearshore); a third generation wave model
!     Copyright (C) 1993-2024  Delft University of Technology
!
!     This program is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     This program is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program. If not, see <http://www.gnu.org/licenses/>.
!
!
!   Authors
!
!   40.80: Marcel Zijlema
!
!   Updates
!
!   40.80, August 2007: New subroutine
!   40.85, August 2008: add xy-propagation for output purposes
!
!   Purpose
!
!   Computes transport in x-y space using the lowest order upwind scheme
!
!   Modules used

   use swan_diagnostics_level
   use swan_propagation, only: BUDGET_USE
   use swan_run_mode
   use swan_physics_selection
   use swan_numerics
   use swan_spectral_grid
   use swan_spherical_geometry
   use SwanGriddata
   use SwanCompdata

   implicit none(type, external)

   TYPE(spectral_window_t) :: WINDOW

!   Argument variables

   integer, intent(in)                         :: isslow ! minimum frequency that is propagated within a sweep
   integer, intent(in)                         :: icmax ! number of active stencil points
   integer, dimension(icmax), intent(in)       :: kcgrd ! grid addresses of the stencil points

   real, dimension(MDC,MSC,nverts), intent(in) :: ac1 ! action density at previous time level
   real, dimension(MDC,MSC,nverts), intent(in) :: ac2 ! action density at current time level
   real, dimension(MDC,MSC,5), intent(inout)   :: amat ! coefficient matrix of system of equations in (sigma,theta) space
                                                         ! 1: correspond to point (l  ,m  )
                                                         ! 2: correspond to point (l-1,m  )
                                                         ! 3: correspond to point (l+1,m  )
                                                         ! 4: correspond to point (l  ,m-1)
                                                         ! 5: correspond to point (l  ,m+1)
   real, dimension(MDC,MSC,ICMAX), intent(in)  :: cax ! wave transport velocity in x-direction
   real, dimension(MDC,MSC,ICMAX), intent(in)  :: cay ! wave transport velocity in y-direction
   real, dimension(icmax), intent(in)          :: coslat ! cosine of latitude at each stencil point
   real, dimension(MDC,MSC,2), intent(in)      :: obredf ! action reduction coefficient based on transmission
   real, dimension(2), intent(in)              :: rdx ! first component of contravariant base vector rdx(b) = a^(b)_1
   real, dimension(2), intent(in)              :: rdy ! second component of contravariant base vector rdy(b) = a^(b)_2
   real, dimension(MDC,MSC), intent(inout)     :: rhs ! right-hand side of system of equations in (sigma,theta) space
   real, dimension(MDC,MSC,MTRNP), intent(inout) :: trac0 ! explicit part of propagation in present vertex for output purposes
   real, dimension(MDC,MSC,MTRNP), intent(inout) :: trac1 ! implicit part of propagation in present vertex for output purposes
   real, dimension(MSC,ICMAX), intent(in), optional :: cgo ! group velocity for rank-1 zero-current path
   real, dimension(MDC), intent(in), optional       :: ecos ! cosine of spectral directions
   real, dimension(MDC), intent(in), optional       :: esin ! sine of spectral directions
   logical, intent(in), optional                    :: use_rank1 ! true when cax=cgo*ecos, cay=cgo*esin
   logical, intent(in), optional                    :: no_obst ! true when obredf is identically 1 on this cell

!   Local variables

   integer       :: id ! loop counter over direction bins
   integer       :: nseg, seg ! number of runs of direction bins of the sweep, and their counter
   integer       :: slo(2), shi(2) ! first and last bin of each run
   integer, save :: ient = 0 ! number of entries in this subroutine
   integer       :: is ! loop counter over frequency bins
   integer       :: iv1 ! first index in computational stencil
   integer       :: iv2 ! second index in computational stencil
   integer       :: iv3 ! third index in computational stencil
   integer       :: ndisp

   real          :: acold ! action density at previous time level
   real          :: asum ! contributions to the matrix
   real          :: cg1, cg2, cg3 ! group velocity at the three stencil vertices
   real          :: fac1 ! auxiliary factor
   real          :: fac2 ! another auxiliary factor
   real          :: rdt ! single-precision reciprocal time step
   real          :: rx1, rx2, rx12, ry1f, ry2f, ry12 ! precombined contravariant base vectors
   real          :: rsum ! contributions to the right-hand side

   logical       :: want_genr, want_reds, want_tran, want_rads
   logical       :: rank1_ok, obst_free, same_rng

!   Structure
!
!   Description of the pseudo code
!
!   Source text

   if (ltrace) call strace (ient,'SwanTranspX')

   want_tran = .false.
   if ( LADDS ) call BUDGET_USE(ndisp, want_genr, want_reds, want_tran, want_rads)

   iv1 = KCGRD(1)
   iv2 = KCGRD(2)
   iv3 = KCGRD(3)

   if ( KSPHER == 0 ) then

      fac1 = 1.
      fac2 = 1.

   else

      fac1 = COSLAT(2)/COSLAT(1)
      fac2 = COSLAT(3)/COSLAT(1)

   endif

   rx1  = rdx(1)
   rx2  = rdx(2)
   rx12 = rx1 + rx2
   ry12 = rdy(1) + rdy(2)
   ry1f = rdy(1) * fac1
   ry2f = rdy(2) * fac2
   rdt  = real(RDTIM)

   rank1_ok = .false.
   if ( present(use_rank1) ) rank1_ok = use_rank1 .and. present(cgo) .and. present(ecos) .and. present(esin)
   obst_free = .false.
   if ( present(no_obst) ) obst_free = no_obst

   same_rng = WINDOW%same_range .and. WINDOW%nseg > 0
   if ( same_rng ) then
      nseg = WINDOW%nseg
      slo  = WINDOW%seg_first
      shi  = WINDOW%seg_last
   endif

   ! Fast rank-1 path when ICUR == 0 and IDIFFR == 0: transport velocities
   ! factor as cax(id,is,ic) = cgo(is,ic)*ecos(id), cay = cgo*esin, so we
   ! read only the 1D ecos/esin vectors (keeping the exact multiplication
   ! order cg*ecos, cg*esin for bit-identical rounding) and bypass the 2D
   ! cax/cay scratch arrays completely.

   if ( rank1_ok .and. same_rng ) then

      if ( obst_free .and. .not.want_tran ) then

         if ( NSTATC == 0 ) then
            do is = isslow, WINDOW%ISSTOP
               cg1 = cgo(is,1)
               cg2 = cgo(is,2)
               cg3 = cgo(is,3)
               do seg = 1, nseg
                  !$omp simd
                  do id = slo(seg), shi(seg)
                     amat(id,is,1) = rx12*(cg1*ecos(id)) + ry12*(cg1*esin(id))
                     rhs (id,is  ) = (rx1*(cg2*ecos(id)) + ry1f*(cg2*esin(id)))*ac2(id,is,iv2) + &
                                     (rx2*(cg3*ecos(id)) + ry2f*(cg3*esin(id)))*ac2(id,is,iv3)
                  enddo
               enddo
            enddo
         elseif ( ITERMX == 1 ) then
            do is = isslow, WINDOW%ISSTOP
               cg1 = cgo(is,1)
               cg2 = cgo(is,2)
               cg3 = cgo(is,3)
               do seg = 1, nseg
                  !$omp simd
                  do id = slo(seg), shi(seg)
                     amat(id,is,1) = rx12*(cg1*ecos(id)) + ry12*(cg1*esin(id)) + rdt
                     rhs (id,is  ) = (rx1*(cg2*ecos(id)) + ry1f*(cg2*esin(id)))*ac2(id,is,iv2) + &
                                     (rx2*(cg3*ecos(id)) + ry2f*(cg3*esin(id)))*ac2(id,is,iv3) + &
                                     ac2(id,is,iv1) * rdt
                  enddo
               enddo
            enddo
         else
            do is = isslow, WINDOW%ISSTOP
               cg1 = cgo(is,1)
               cg2 = cgo(is,2)
               cg3 = cgo(is,3)
               do seg = 1, nseg
                  !$omp simd
                  do id = slo(seg), shi(seg)
                     amat(id,is,1) = rx12*(cg1*ecos(id)) + ry12*(cg1*esin(id)) + rdt
                     rhs (id,is  ) = (rx1*(cg2*ecos(id)) + ry1f*(cg2*esin(id)))*ac2(id,is,iv2) + &
                                     (rx2*(cg3*ecos(id)) + ry2f*(cg3*esin(id)))*ac2(id,is,iv3) + &
                                     ac1(id,is,iv1) * rdt
                  enddo
               enddo
            enddo
         endif

      else

         do is = isslow, WINDOW%ISSTOP
            cg1 = cgo(is,1)
            cg2 = cgo(is,2)
            cg3 = cgo(is,3)
            do seg = 1, nseg
               !$omp simd private(asum, rsum, acold)
               do id = slo(seg), shi(seg)
                  asum = rx12*(cg1*ecos(id)) + ry12*(cg1*esin(id))
                  if ( obst_free ) then
                     rsum = (rx1*(cg2*ecos(id)) + ry1f*(cg2*esin(id)))*ac2(id,is,iv2) + &
                            (rx2*(cg3*ecos(id)) + ry2f*(cg3*esin(id)))*ac2(id,is,iv3)
                  else
                     rsum = (rx1*(cg2*ecos(id)) + ry1f*(cg2*esin(id)))*obredf(id,is,1)*ac2(id,is,iv2) + &
                            (rx2*(cg3*ecos(id)) + ry2f*(cg3*esin(id)))*obredf(id,is,2)*ac2(id,is,iv3)
                  endif
                  if ( NSTATC == 1 ) then
                     if ( ITERMX == 1 ) then
                        acold = ac2(id,is,iv1)
                     else
                        acold = ac1(id,is,iv1)
                     endif
                     asum = asum + rdt
                     rsum = rsum + acold * rdt
                  endif
                  amat(id,is,1) = asum
                  rhs (id,is  ) = rsum
                  if ( want_tran ) then
                     trac0(id,is,1) = -rsum
                     trac1(id,is,1) =  asum
                  endif
               enddo
            enddo
         enddo

      endif

      return

   endif

   ! General path (currents, diffraction, or frequency-dependent sector bounds).

   do is = isslow, WINDOW%ISSTOP

      if ( .not.same_rng ) call direction_segments(WINDOW%IDCMIN(is), WINDOW%IDCMAX(is), nseg, slo, shi)

      do seg = 1, nseg
         !$omp simd private(asum, rsum, acold)
         do id = slo(seg), shi(seg)

            ! compute the contributions based on the lowest order upwind scheme

            asum = rx12*cax(id,is,1) + ry12*cay(id,is,1)

            if ( obst_free ) then
               rsum = (rx1*cax(id,is,2) + ry1f*cay(id,is,2))*ac2(id,is,iv2) + &
                      (rx2*cax(id,is,3) + ry2f*cay(id,is,3))*ac2(id,is,iv3)
            else
               rsum = (rx1*cax(id,is,2) + ry1f*cay(id,is,2))*obredf(id,is,1)*ac2(id,is,iv2) + &
                      (rx2*cax(id,is,3) + ry2f*cay(id,is,3))*obredf(id,is,2)*ac2(id,is,iv3)
            endif

            if ( NSTATC == 1 ) then

               if ( ITERMX == 1 ) then
                  acold = ac2(id,is,iv1)
               else
                  acold = ac1(id,is,iv1)
               endif

               asum = asum + RDTIM
               rsum = rsum + acold*RDTIM

            endif

            ! build the system; the caller does not clear these bins first,
            ! so they are set, not added to

            amat(id,is,1) = asum
            rhs (id,is  ) = rsum

            ! only ADDDIS reads the transport coefficients, and only for an
            ! output quantity that needs them (see BUDGET_USE)

            if ( want_tran ) then
               trac0(id,is,1) = -rsum
               trac1(id,is,1) =  asum
            endif

         enddo
      enddo

   enddo

end subroutine SwanTranspX

end module swan_transp_x
