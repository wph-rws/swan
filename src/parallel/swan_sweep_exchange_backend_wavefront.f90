module swan_sweep_exchange_backend
   use swan_build_config, only: timing_enabled
   use swan_computational_grid, only: MCGRD, MXC, MYC
   use M_PARALL, only: IBLKAD, PARLL, SWMPI_CHECK, SWREAL
   use swan_mpi_backend, only: mpi_backend_enabled, mpi_backend_irecv_real, &
      mpi_backend_isend_real, mpi_backend_receive_real_matrix, &
      mpi_backend_receive_real_vector, mpi_backend_send_real_matrix, &
      mpi_backend_send_real_vector, mpi_backend_wait_all
   use swan_parallel, only: SWEXCHG_WFR
   use swan_service_interfaces, only: STPNOW, SWTSTA, SWTSTO
   use swan_spectral_grid, only: MDC, MSC
   implicit none(type, external)
   private

   logical, parameter, public :: sweep_exchange_is_jacobi = .false.

   type, public :: sweep_layout_t
      integer :: outer_first = 0
      integer :: outer_last = -1
      integer :: outer_step = 1
      integer :: inner_first = 0
      integer :: inner_last = -1
      integer :: inner_step = 1
      integer :: node = 0
      integer :: start_boundary = 0
      integer :: end_boundary = 0
      logical :: transpose = .false.
   end type sweep_layout_t

   public :: complete_sweep, complete_sweep_iteration
   public :: configure_sweep_layout, configured_sweep_direction
   public :: exchange_swan_field, exchange_swan_fields, map_sweep_point
   public :: propagation_stencil_length
   public :: receive_sweep_row, send_sweep_row

contains

integer function configured_sweep_direction(sweep_index, block_color)
   integer, intent(in) :: sweep_index, block_color

   configured_sweep_direction = sweep_index + 1 + 0*block_color
end function configured_sweep_direction

integer function propagation_stencil_length(propagation_scheme)
   integer, intent(in) :: propagation_scheme

   select case (propagation_scheme)
   case (3)
      propagation_stencil_length = 3
   case (2)
      propagation_stencil_length = 2
   case default
      propagation_stencil_length = 1
   end select
end function propagation_stencil_length

subroutine configure_sweep_layout(layout, sweep_direction, ix_first, &
   ix_last, iy_first, iy_last, x_step, y_step, global_x, global_y, &
   parallel, node, process_count)
   type(sweep_layout_t), intent(out) :: layout
   integer, intent(in) :: sweep_direction
   integer, intent(in) :: ix_first, ix_last, iy_first, iy_last
   integer, intent(in) :: x_step, y_step, global_x, global_y
   logical, intent(in) :: parallel
   integer, intent(in) :: node, process_count

   integer :: row_first, row_last

   layout%transpose = global_x <= global_y .and. parallel
   if (.not.layout%transpose) then
      row_first = iy_first
      row_last = iy_last
      layout%outer_step = -y_step
      layout%inner_first = ix_first
      layout%inner_last = ix_last
      layout%inner_step = -x_step
      select case (sweep_direction)
      case (1)
         layout%start_boundary = row_last - 1
         layout%end_boundary = row_first - 1
         layout%node = node
         layout%outer_first = row_first
         layout%outer_last = row_last + process_count - 1
      case (2)
         layout%start_boundary = row_last - 1
         layout%end_boundary = row_first - 1
         layout%node = process_count + 1 - node
         layout%outer_first = row_first
         layout%outer_last = row_last + process_count - 1
      case (3)
         layout%start_boundary = row_first - 1
         layout%end_boundary = row_last - 1
         layout%node = process_count + 1 - node
         layout%outer_first = row_first + process_count - 1
         layout%outer_last = row_last
      case default
         layout%start_boundary = row_first - 1
         layout%end_boundary = row_last - 1
         layout%node = node
         layout%outer_first = row_first + process_count - 1
         layout%outer_last = row_last
      end select
   else
      row_first = ix_first
      row_last = ix_last
      layout%outer_step = -x_step
      layout%inner_first = iy_first
      layout%inner_last = iy_last
      layout%inner_step = -y_step
      select case (sweep_direction)
      case (1)
         layout%start_boundary = row_last - 1
         layout%end_boundary = row_first - 1
         layout%node = node
         layout%outer_first = row_first
         layout%outer_last = row_last + process_count - 1
      case (2)
         layout%start_boundary = row_first - 1
         layout%end_boundary = row_last - 1
         layout%node = node
         layout%outer_first = row_first + process_count - 1
         layout%outer_last = row_last
      case (3)
         layout%start_boundary = row_first - 1
         layout%end_boundary = row_last - 1
         layout%node = process_count + 1 - node
         layout%outer_first = row_first + process_count - 1
         layout%outer_last = row_last
      case default
         layout%start_boundary = row_last - 1
         layout%end_boundary = row_first - 1
         layout%node = process_count + 1 - node
         layout%outer_first = row_first
         layout%outer_last = row_last + process_count - 1
      end select
   end if
end subroutine configure_sweep_layout

subroutine map_sweep_point(layout, row_token, point_token, active, ix, iy)
   type(sweep_layout_t), intent(in) :: layout
   integer, intent(in) :: row_token, point_token
   logical, intent(out) :: active
   integer, intent(out) :: ix, iy

   integer :: row

   row = row_token - layout%node + 1
   active = layout%node >= row_token - layout%start_boundary .and. &
      layout%node <= row_token - layout%end_boundary
   if (layout%transpose) then
      ix = row
      iy = point_token
   else
      ix = point_token
      iy = row
   end if
end subroutine map_sweep_point

subroutine receive_sweep_row(layout, row_token, sweep_direction, stencil, &
   action_density, group_points, stop_requested)
   type(sweep_layout_t), intent(in) :: layout
   integer, intent(in) :: row_token, sweep_direction, stencil
   real, intent(inout) :: action_density(MDC,MSC,MCGRD)
   integer, intent(in) :: group_points(MXC,MYC)
   logical, intent(out) :: stop_requested

   integer, parameter :: ipr(2,4) = reshape((/2,4, 2,3, 1,3, 1,4/), (/2,4/))
   integer :: offset, row, ip, nact, ip_list(3), inb, ipnb, idom, tag, ierr, k
   real, allocatable :: buf(:)
   integer :: stride

   stop_requested = .false.
   if (.not.mpi_backend_enabled .or. .not.PARLL) return
   row = row_token - layout%node + 1
!  Each row has its own tag, so that the rows that several threads send at
!  the same time are not confused. MPI only guarantees tags up to 32767;
!  rows 32000 apart are never in flight together.
   tag = 100 + mod(row, 32000)
   stride = MDC * MSC
   do inb = 1, IBLKAD(1)
      ipnb = IBLKAD(3*inb)
      if (ipnb == ipr(1,sweep_direction) .or. ipnb == ipr(2,sweep_direction)) then
         nact = 0
         if (.not.layout%transpose) then
            do offset = stencil, 1, -1
               ip = group_points(layout%inner_first-offset*layout%inner_step, row)
               if (ip > 1) then
                  nact = nact + 1
                  ip_list(nact) = ip
               end if
            end do
         else
            do offset = stencil, 1, -1
               ip = group_points(row, layout%inner_first-offset*layout%inner_step)
               if (ip > 1) then
                  nact = nact + 1
                  ip_list(nact) = ip
               end if
            end do
         end if
         if (nact == 0) cycle
         if (timing_enabled) call SWTSTA(213)
         idom = IBLKAD(3*inb-1)
         if (nact == 1) then
            call mpi_backend_receive_real_matrix(action_density(:,:,ip_list(1)), &
               stride, SWREAL, idom-1, tag, ierr)
            call SWMPI_CHECK(ierr, 'MPI_RECV')
         else
            if (.not.allocated(buf)) allocate(buf(stride*nact))
            call mpi_backend_receive_real_vector(buf, stride*nact, SWREAL, &
               idom-1, tag, ierr)
            call SWMPI_CHECK(ierr, 'MPI_RECV')
            if (.not.STPNOW()) then
               do k = 1, nact
                  action_density(:,:,ip_list(k)) = &
                     reshape(buf((k-1)*stride+1:k*stride), (/MDC, MSC/))
               end do
            end if
         end if
         if (timing_enabled) call SWTSTO(213)
         if (STPNOW()) then
            stop_requested = .true.
            return
         end if
      end if
   end do
end subroutine receive_sweep_row

subroutine send_sweep_row(layout, row_token, sweep_direction, stencil, &
   action_density, group_points, stop_requested)
   type(sweep_layout_t), intent(in) :: layout
   integer, intent(in) :: row_token, sweep_direction, stencil
   real, intent(inout) :: action_density(MDC,MSC,MCGRD)
   integer, intent(in) :: group_points(MXC,MYC)
   logical, intent(out) :: stop_requested

   integer, parameter :: ips(2,4) = reshape((/1,3, 1,4, 2,4, 2,3/), (/2,4/))
   integer :: offset, row, ip, nact, ip_list(3), inb, ipnb, idom, tag, ierr, k
   real, allocatable :: buf(:)
   integer :: stride

   stop_requested = .false.
   if (.not.mpi_backend_enabled .or. .not.PARLL) return
   row = row_token - layout%node + 1
!  Same tag per row as in receive_sweep_row.
   tag = 100 + mod(row, 32000)
   stride = MDC * MSC
   do inb = 1, IBLKAD(1)
      ipnb = IBLKAD(3*inb)
      if (ipnb == ips(1,sweep_direction) .or. ipnb == ips(2,sweep_direction)) then
         nact = 0
         if (.not.layout%transpose) then
            do offset = stencil-1, 0, -1
               ip = group_points(layout%inner_last-offset*layout%inner_step, row)
               if (ip > 1) then
                  nact = nact + 1
                  ip_list(nact) = ip
               end if
            end do
         else
            do offset = stencil-1, 0, -1
               ip = group_points(row, layout%inner_last-offset*layout%inner_step)
               if (ip > 1) then
                  nact = nact + 1
                  ip_list(nact) = ip
               end if
            end do
         end if
         if (nact == 0) cycle
         if (timing_enabled) call SWTSTA(213)
         idom = IBLKAD(3*inb-1)
         if (nact == 1) then
            call mpi_backend_send_real_matrix(action_density(:,:,ip_list(1)), &
               stride, SWREAL, idom-1, tag, ierr)
            call SWMPI_CHECK(ierr, 'MPI_SEND')
         else
            if (.not.allocated(buf)) then
               allocate(buf(stride*nact))
               do k = 1, nact
                  buf((k-1)*stride+1:k*stride) = &
                     reshape(action_density(:,:,ip_list(k)), (/stride/))
               end do
            end if
            call mpi_backend_send_real_vector(buf, stride*nact, SWREAL, &
               idom-1, tag, ierr)
            call SWMPI_CHECK(ierr, 'MPI_SEND')
         end if
         if (timing_enabled) call SWTSTO(213)
         if (STPNOW()) then
            stop_requested = .true.
            return
         end if
      end if
   end do
end subroutine send_sweep_row

subroutine exchange_swan_field(field, group_points)
   real, intent(inout) :: field(*)
   integer, intent(in) :: group_points(*)

   call SWEXCHG_WFR(field, group_points)
end subroutine exchange_swan_field

!  Exchange all columns of a point-indexed field array (such as COMPDA) with
!  each neighbouring subdomain in a single non-blocking message per neighbour
!  instead of one blocking exchange per column.
subroutine exchange_swan_fields(fields, nfields, group_points)
   integer, intent(in) :: nfields
   real, intent(inout) :: fields(MCGRD, nfields)
   integer, intent(in) :: group_points(MXC*MYC)

   integer, parameter :: tag = 3
   integer :: neighbour, neighbours, domain, start, count, k, j, ierr
   integer, allocatable :: first(:), requests(:)
   real, allocatable :: incoming(:,:), outgoing(:,:)

   if (.not.mpi_backend_enabled .or. .not.PARLL) return
   neighbours = IBLKAD(1)
   allocate(first(neighbours+1), requests(2*neighbours))
   first(1) = 1
   do neighbour = 1, neighbours
      start = IBLKAD(3*neighbour+1)
      first(neighbour+1) = first(neighbour) + IBLKAD(start)
   end do
   allocate(incoming(nfields, first(neighbours+1)))
   allocate(outgoing(nfields, first(neighbours+1)))

   do neighbour = 1, neighbours
      domain = IBLKAD(3*neighbour-1)
      start = IBLKAD(3*neighbour+1)
      count = IBLKAD(start)
      call mpi_backend_irecv_real(incoming(1, first(neighbour)), &
         nfields*count, SWREAL, domain-1, tag, requests(neighbour), ierr)
      call SWMPI_CHECK(ierr, 'MPI_IRECV')
   end do
   do neighbour = 1, neighbours
      domain = IBLKAD(3*neighbour-1)
      start = IBLKAD(3*neighbour+1)
      count = IBLKAD(start)
      do j = 1, nfields
         do k = 1, count
            outgoing(j, first(neighbour)+k-1) = &
               fields(group_points(IBLKAD(start+k)), j)
         end do
      end do
      call mpi_backend_isend_real(outgoing(1, first(neighbour)), &
         nfields*count, SWREAL, domain-1, tag, &
         requests(neighbours+neighbour), ierr)
      call SWMPI_CHECK(ierr, 'MPI_ISEND')
   end do
   call mpi_backend_wait_all(2*neighbours, requests, ierr)
   call SWMPI_CHECK(ierr, 'MPI_WAITALL')

   do neighbour = 1, neighbours
      start = IBLKAD(3*neighbour+1)
      count = IBLKAD(start)
      do j = 1, nfields
         do k = 1, count
            fields(group_points(IBLKAD(start+count+k)), j) = &
               incoming(j, first(neighbour)+k-1)
         end do
      end do
   end do
end subroutine exchange_swan_fields

subroutine complete_sweep(sweep_index, action_density, group_points, &
   stop_requested)
   integer, intent(in) :: sweep_index
   real, intent(inout) :: action_density(MDC,MSC,MCGRD)
   integer, intent(in) :: group_points(MXC*MYC)
   logical, intent(out) :: stop_requested

   stop_requested = .false.
   if (sweep_index < 0) then
      stop_requested = size(action_density) == 0 .and. group_points(1) == 0
   end if
end subroutine complete_sweep

subroutine complete_sweep_iteration(action_density, group_points, &
   stop_requested)
   real, intent(inout) :: action_density(MDC,MSC,MCGRD)
   integer, intent(in) :: group_points(MXC*MYC)
   logical, intent(out) :: stop_requested

   stop_requested = .false.
   if (.not.mpi_backend_enabled) return
   if (timing_enabled) call SWTSTA(213)
   !  With one process there is no neighbour and nothing to exchange.
   if (PARLL) then
      call exchange_action_density(action_density, group_points)
   end if
   if (timing_enabled) call SWTSTO(213)
   stop_requested = STPNOW()
end subroutine complete_sweep_iteration

!  Exchange the action density on the edges of the subdomain with the
!  neighbouring subdomains: for every neighbour one message with all
!  spectral bins of the points it needs, and one back. SWEXCHG_WFR does
!  the same for one field at a time, which took MDC*MSC small messages per
!  neighbour; the values and the order in which they are stored are the
!  same. The receives are posted first and the sends do not block: two
!  neighbours send to each other at the same time, and a blocking send of a
!  message this large waits until the other side receives.
subroutine exchange_action_density(action_density, group_points)
   real, intent(inout) :: action_density(MDC,MSC,MCGRD)
   integer, intent(in) :: group_points(MXC*MYC)

   integer, parameter :: tag = 2
   integer :: neighbour, neighbours, domain, start, count, k, ierr
   integer, allocatable :: first(:), requests(:)
   real, allocatable :: incoming(:,:,:), outgoing(:,:,:)

   neighbours = IBLKAD(1)
   allocate(first(neighbours+1), requests(2*neighbours))
   first(1) = 1
   do neighbour = 1, neighbours
      start = IBLKAD(3*neighbour+1)
      first(neighbour+1) = first(neighbour) + IBLKAD(start)
   end do
   !  one element more than is used, so that the buffer of a neighbour
   !  without points still has an address
   allocate(incoming(MDC,MSC,first(neighbours+1)))
   allocate(outgoing(MDC,MSC,first(neighbours+1)))

   do neighbour = 1, neighbours
      domain = IBLKAD(3*neighbour-1)
      start = IBLKAD(3*neighbour+1)
      count = IBLKAD(start)
      call mpi_backend_irecv_real(incoming(1,1,first(neighbour)), &
         MDC*MSC*count, SWREAL, domain-1, tag, requests(neighbour), ierr)
      call SWMPI_CHECK(ierr, 'MPI_IRECV')
   end do
   do neighbour = 1, neighbours
      domain = IBLKAD(3*neighbour-1)
      start = IBLKAD(3*neighbour+1)
      count = IBLKAD(start)
      do k = 1, count
         outgoing(:,:,first(neighbour)+k-1) = &
            action_density(:,:,group_points(IBLKAD(start+k)))
      end do
      call mpi_backend_isend_real(outgoing(1,1,first(neighbour)), &
         MDC*MSC*count, SWREAL, domain-1, tag, &
         requests(neighbours+neighbour), ierr)
      call SWMPI_CHECK(ierr, 'MPI_ISEND')
   end do
   call mpi_backend_wait_all(2*neighbours, requests, ierr)
   call SWMPI_CHECK(ierr, 'MPI_WAITALL')

   do neighbour = 1, neighbours
      start = IBLKAD(3*neighbour+1)
      count = IBLKAD(start)
      do k = 1, count
         action_density(:,:,group_points(IBLKAD(start+count+k))) = &
            incoming(:,:,first(neighbour)+k-1)
      end do
   end do
end subroutine exchange_action_density

end module swan_sweep_exchange_backend
