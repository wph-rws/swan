module swan_front_scheduling_backend
   use swan_diagnostics_level, only: ITEST
   use swan_io_units, only: PRINTF
   use swan_service_interfaces, only: MSGERR
   use SwanGridobjects, only: CELLID, CELLV1, CELLV2, CELLV3, celltype, &
      gridobject, verttype
   implicit none(type, external)
   private

   logical, parameter, public :: fixed_front_scheduling_enabled = .false.
   logical, parameter, public :: dag_scheduling_enabled = .true.
   integer, allocatable, save, target, public :: flist(:,:)
   integer, allocatable, save, public :: fptr(:,:), nfront(:)
   integer, allocatable, save, public :: fronts(:), fronte(:)
   integer, pointer, public :: scheduled_vertices(:,:) => null()
   ! Per-sweep downwave dependency graph (CSR) derived from the same
   ! topological order and two-neighbour stencil dependencies (BF-15) as the
   ! wavefront levels above. Each edge m -> k means vertex k reads ac2 of
   ! neighbour m with pos(m) < pos(k) and must wait until m finishes.
   integer, allocatable, save, public :: dag_indeg(:,:)
   integer, allocatable, save, public :: dag_head(:,:)
   integer, allocatable, save, public :: dag_nbr(:,:)
   integer, save, public :: dag_max_outdeg = 0
   public :: build_front_schedule, clear_front_schedule
   public :: front_count, front_bounds

contains

subroutine build_front_schedule(vlist)
   integer, intent(in) :: vlist(:,:)
   integer, parameter :: nlpf = 1
   integer :: i, icell, ifront, istat, j, jc, k, l, lmax, m, maxfr, max_edges, epos
   integer :: nlevel, nverts, nsweep, swpdir
   integer :: v(3), vu(2)
   integer, allocatable :: fcount(:), fid(:,:), fill(:), level(:), pos(:)
   integer, allocatable :: outdeg(:), seen(:)
   type(celltype), pointer :: cell(:)
   type(verttype), pointer :: vert(:)

   nverts = size(vlist,1)
   nsweep = size(vlist,2)
   call clear_front_schedule()
   vert => gridobject%vert_grid
   cell => gridobject%cell_grid

   if (allocated(dag_indeg)) deallocate(dag_indeg)
   if (allocated(dag_head))  deallocate(dag_head)
   if (allocated(dag_nbr))   deallocate(dag_nbr)
   allocate(nfront(nsweep), pos(nverts), level(nverts), fid(nverts,nsweep))
   allocate(dag_indeg(nverts,nsweep), dag_head(nverts+1,nsweep), outdeg(nverts), seen(nverts))
   dag_indeg = 0
   dag_max_outdeg = 0
   max_edges = 0
   do swpdir = 1, nsweep
      pos = 0
      do j = 1, nverts
         k = vlist(j,swpdir)
         pos(k) = j
      end do

      level = 0
      outdeg = 0
      seen = 0
      do j = 1, nverts
         k = vlist(j,swpdir)
         lmax = 0
         do jc = 1, vert(k)%noc
            icell = vert(k)%cell(jc)%atti(CELLID)
            v(1) = cell(icell)%atti(CELLV1)
            v(2) = cell(icell)%atti(CELLV2)
            v(3) = cell(icell)%atti(CELLV3)
            vu = 0 ! k is in v by construction, so the search loop below
                    ! assigns both neighbours; the initialisation makes that
                    ! explicit for the compiler (no change in behaviour)
            do l = 1, 3
               if (v(l) == k) then
                  vu(1) = v(mod(l  ,3)+1)
                  vu(2) = v(mod(l+1,3)+1)
                  exit
               end if
            end do
            ! Both neighbours of the stencil count: the solver reads
            ! ac2 of vu(1) AND vu(2) (SwanTranspX) and writes ac2 of
            ! the vertex itself. Taking only vu(1) lets open-fan
            ! vertices (boundary/coast/obstacle) end up in the same
            ! front as a neighbour they read
            ! (BF-15).
            do i = 1, 2
               m = vu(i)
               if (pos(m) < pos(k)) then
                  lmax = max(lmax,level(m))
                  if (seen(m) /= k) then
                     seen(m) = k
                     dag_indeg(k,swpdir) = dag_indeg(k,swpdir) + 1
                     outdeg(m) = outdeg(m) + 1
                  end if
               end if
            end do
         end do
         level(k) = lmax + 1
      end do

      dag_head(1,swpdir) = 1
      do k = 1, nverts
         dag_head(k+1,swpdir) = dag_head(k,swpdir) + outdeg(k)
         if (outdeg(k) > dag_max_outdeg) dag_max_outdeg = outdeg(k)
      end do
      if (dag_head(nverts+1,swpdir) - 1 > max_edges) max_edges = dag_head(nverts+1,swpdir) - 1

      nlevel = maxval(level)
      nfront(swpdir) = ceiling(real(nlevel)/real(nlpf))
      if (ITEST >= 40) then
         if (nlpf == 1) then
            write(PRINTF,"(' sweepnr= ',i2,': number of graph levels = ',i8)") &
               swpdir, nlevel
         else
            write(PRINTF,"(' sweepnr= ',i2,': number of graph levels = ',i8, &
               & ' and number of fronts = ',i8)") swpdir, nlevel, nfront(swpdir)
         end if
      end if
      do j = 1, nverts
         fid(j,swpdir) = (level(j)-1)/nlpf + 1
      end do
   end do

   ! Populate the downwave CSR adjacency list dag_nbr(:, swpdir) using the
   ! exact same deduplicated edges m -> k (pos(m) < pos(k)).
   allocate(dag_nbr(max(1, max_edges), nsweep))
   allocate(fill(nverts))
   do swpdir = 1, nsweep
      pos = 0
      do j = 1, nverts
         pos(vlist(j,swpdir)) = j
      end do
      fill(1:nverts) = dag_head(1:nverts,swpdir)
      seen = 0
      do j = 1, nverts
         k = vlist(j,swpdir)
         do jc = 1, vert(k)%noc
            icell = vert(k)%cell(jc)%atti(CELLID)
            v(1) = cell(icell)%atti(CELLV1)
            v(2) = cell(icell)%atti(CELLV2)
            v(3) = cell(icell)%atti(CELLV3)
            vu = 0
            do l = 1, 3
               if (v(l) == k) then
                  vu(1) = v(mod(l  ,3)+1)
                  vu(2) = v(mod(l+1,3)+1)
                  exit
               end if
            end do
            do i = 1, 2
               m = vu(i)
               if (pos(m) < pos(k)) then
                  if (seen(m) /= k) then
                     seen(m) = k
                     epos = fill(m)
                     dag_nbr(epos,swpdir) = k
                     fill(m) = epos + 1
                  end if
               end if
            end do
         end do
      end do
   end do
   deallocate(fill, outdeg, seen)

   maxfr = maxval(nfront)
   allocate(fptr(maxfr+1,nsweep))
   do swpdir = 1, nsweep
      allocate(fcount(nfront(swpdir)))
      fcount = 0
      do j = 1, nverts
         ifront = fid(j,swpdir)
         fcount(ifront) = fcount(ifront) + 1
      end do
      fptr(1,swpdir) = 1
      do ifront = 1, nfront(swpdir)
         fptr(ifront+1,swpdir) = fptr(ifront,swpdir) + fcount(ifront)
      end do
      deallocate(fcount)
   end do

   istat = 0
   if (.not.allocated(flist)) allocate(flist(nverts,nsweep),stat=istat)
   if (istat /= 0) then
      call MSGERR(4,'Allocation problem in SwanVertlist: array flist ')
      return
   end if
   flist = 0
   scheduled_vertices => flist
   do swpdir = 1, nsweep
      allocate(fill(nfront(swpdir)))
      fill = fptr(1:nfront(swpdir),swpdir)
      do j = 1, nverts
         k = vlist(j,swpdir)
         ifront = fid(k,swpdir)
         l = fill(ifront)
         flist(l,swpdir) = k
         fill(ifront) = fill(ifront) + 1
      end do
      deallocate(fill)
   end do
   deallocate(fid,level,pos)
end subroutine build_front_schedule

integer function front_count(sweep_direction)
   integer, intent(in) :: sweep_direction

   front_count = nfront(sweep_direction)
end function front_count

subroutine front_bounds(front, sweep_direction, first_vertex, last_vertex)
   integer, intent(in) :: front, sweep_direction
   integer, intent(out) :: first_vertex, last_vertex

   first_vertex = fptr(front,sweep_direction)
   last_vertex = fptr(front+1,sweep_direction)-1
end subroutine front_bounds

subroutine clear_front_schedule()
   if (allocated(flist)) deallocate(flist)
   if (allocated(fptr)) deallocate(fptr)
   if (allocated(nfront)) deallocate(nfront)
   if (allocated(fronts)) deallocate(fronts)
   if (allocated(fronte)) deallocate(fronte)
   if (allocated(dag_indeg)) deallocate(dag_indeg)
   if (allocated(dag_head)) deallocate(dag_head)
   if (allocated(dag_nbr)) deallocate(dag_nbr)
   dag_max_outdeg = 0
   nullify(scheduled_vertices)
end subroutine clear_front_schedule
end module swan_front_scheduling_backend
