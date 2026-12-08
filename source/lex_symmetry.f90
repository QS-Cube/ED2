! Certified permutation-group transporters for a lexicographic basis.
!
! A query compares ascending occupied-site multisets from the LEFT.  This
! differs deliberately from ED2's original colex convention.  The input
! remains the existing ordered product of six finite generator powers.
! All setup is serial; successful setup leaves immutable query tables.
! Sparse Schreier probes accelerate lookup while full permutation equality
! remains the acceptance criterion; no lattice coordinates are consulted.
module lex_symmetry
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: lex_prepare, lex_reset, lex_canonical, lex_weight
  public :: lex_ready, lex_orbit_min, lex_group_order, lex_word_count
  public :: lex_table_bytes, lex_peak_table_bytes, lex_setup_seconds
  public :: lex_primary_orbit_size, lex_primary_stabilizer_size, lex_point_indices
  public :: lex_character_modulus

  logical, save :: lex_ready=.false.
  integer, allocatable, save :: lex_orbit_min(:)
  integer(int64), save :: lex_group_order=0_int64, lex_word_count=0_int64
  ! The module-lifetime counter can be observed by the process payload guard
  ! without making this standalone group implementation depend on input_param.
  integer(int64), target, save :: lex_table_bytes=0_int64
  integer(int64), save :: lex_peak_table_bytes=0_int64
  integer(int64), save :: lex_character_modulus=1_int64
  real(8), save :: lex_setup_seconds=0.0d0
  integer, save :: lex_primary_orbit_size=0, lex_primary_stabilizer_size=0, lex_point_indices=0

  type :: point_index
    integer :: anchor=0, orbit_size=0, h_size=0
    integer, allocatable :: position(:), points(:), trans(:,:), invtrans(:,:)
    integer, allocatable :: h(:,:), base(:), sigslot(:)
    integer(int64), allocatable :: tcharge(:), hcharge(:)
  end type point_index
  type(point_index), allocatable, save :: point(:)
  integer, allocatable, save :: orbit_index(:), input_g(:,:), symmetric_g(:,:), earliest(:)
  integer(int64), allocatable, save :: symmetric_charge(:)
  integer, save :: n_sites=0, periods_saved(6)=1, primary=0, n_symmetric=0
  integer, save :: limit_h=4096, limit_words=200000
  integer(int64), save :: limit_bytes=268435456_int64, live_bytes=0_int64
  integer(int64), save :: generator_charge(6)=0_int64, multiplicity=1_int64
contains

  subroutine lex_reset()
    if(allocated(point))deallocate(point)
    if(allocated(orbit_index))deallocate(orbit_index)
    if(allocated(lex_orbit_min))deallocate(lex_orbit_min)
    if(allocated(input_g))deallocate(input_g)
    if(allocated(symmetric_g))deallocate(symmetric_g)
    if(allocated(symmetric_charge))deallocate(symmetric_charge)
    if(allocated(earliest))deallocate(earliest)
    lex_ready=.false.
    lex_group_order=0_int64
    lex_word_count=0_int64
    lex_table_bytes=0_int64
    lex_peak_table_bytes=0_int64
    lex_character_modulus=1_int64
    lex_setup_seconds=0.0d0
    lex_primary_orbit_size=0
    lex_primary_stabilizer_size=0
    lex_point_indices=0
    n_sites=0
    primary=0
    n_symmetric=0
    live_bytes=0_int64
    generator_charge=0_int64
    periods_saved=1
    multiplicity=1_int64
  end subroutine lex_reset

  logical function reserve_bytes(amount,reason) result(ok)
    integer(int64), intent(in) :: amount
    character(len=*), intent(out) :: reason
    character(len=256) :: detail
    ok=.false.
    write(detail,'(a,i0,a,i0,a,i0)')'lex group table memory cap reached: live=', &
      live_bytes,' requested=',amount,' limit=',limit_bytes
    reason=detail
    if(amount<0_int64)return
    if(live_bytes>limit_bytes)return
    if(amount>limit_bytes-live_bytes)return
    live_bytes=live_bytes+amount
    lex_peak_table_bytes=max(lex_peak_table_bytes,live_bytes)
    ok=.true.
    reason=''
  end function reserve_bytes

  logical function consume_lower_bound(remaining,stride,count) result(ok)
    integer(int64), intent(inout) :: remaining
    integer(int64), intent(in) :: stride,count
    ok=.false.
    if(remaining<0_int64.or.stride<0_int64.or.count<0_int64)return
    if(stride/=0_int64)then
      if(count>remaining/stride)return
    end if
    remaining=remaining-stride*count
    ok=.true.
  end function consume_lower_bound

  pure integer(int64) function gcd64(a,b) result(c)
    integer(int64), intent(in) :: a,b
    integer(int64) :: x,y,z
    x=a; y=b
    do while(y/=0_int64)
      z=mod(x,y); x=y; y=z
    end do
    c=x
  end function gcd64

  pure integer function table_size(count) result(n)
    integer, intent(in) :: count
    n=1
    do while(n<2*count)
      n=2*n
    end do
  end function table_size

  pure integer function finish_hash_slot(hash,slots) result(s)
    integer(int64), intent(in) :: hash
    integer, intent(in) :: slots
    integer(int64) :: h
    ! Fold every byte into the low bits before applying a power-of-two mask.
    ! This avoids clustering when separating-site images share low bits.
    ! All operations are bitwise; signed integer overflow is not required.
    h=ieor(hash,ishft(hash,-32))
    h=ieor(h,ishft(h,-16))
    h=ieor(h,ishft(h,-8))
    s=int(iand(h,int(slots-1,int64)))+1
  end function finish_hash_slot

  pure integer function hash_slot(values,slots) result(s)
    integer, intent(in) :: values(:),slots
    integer(int64) :: h,j
    ! Bit operations do not rely on signed integer overflow.  Hash collisions
    ! are ALWAYS resolved by full permutation/signature equality below.
    h=137_int64
    do j=1_int64,size(values,kind=int64)
      h=ieor(ishftc(h,7),int(values(j),int64))
    end do
    s=finish_hash_slot(h,slots)
  end function hash_slot

  integer function find_permutation(permutation,maps,slots,slot) result(index)
    integer, intent(in) :: permutation(0:),maps(0:,:),slots(:)
    integer, intent(out) :: slot
    slot=hash_slot(permutation,size(slots))
    do
      index=slots(slot)
      if(index==0)return
      if(all(maps(:,index)==permutation))return
      slot=slot+1
      if(slot>size(slots))slot=1
    end do
  end function find_permutation

  subroutine grow_permutations(maps,charges,capacity,new_capacity,ok,reason)
    integer, allocatable, intent(inout) :: maps(:,:)
    integer(int64), allocatable, intent(inout) :: charges(:)
    integer, intent(inout) :: capacity
    integer, intent(in) :: new_capacity
    logical, intent(out) :: ok
    character(len=*), intent(out) :: reason
    integer, allocatable :: grown(:,:)
    integer(int64), allocatable :: cq(:)
    integer :: status
    integer(int64) :: stride
    ok=.false.
    stride=4_int64*(int(n_sites,int64)+1_int64)+8_int64
    if(.not.reserve_bytes(stride*int(new_capacity,int64),reason))return
    allocate(grown(0:n_sites,new_capacity),cq(new_capacity),stat=status)
    if(status/=0)then
      reason='lex permutation-table allocation failed'; return
    end if
    if(capacity>0)then
      grown(:,1:capacity)=maps
      cq(1:capacity)=charges
      live_bytes=live_bytes-stride*int(capacity,int64)
    end if
    call move_alloc(grown,maps)
    call move_alloc(cq,charges)
    capacity=new_capacity
    ok=.true.; reason=''
  end subroutine grow_permutations

  subroutine lex_prepare(nsites,gens,periods,momenta,caps,ok,reason, &
                         max_words,max_stabilizer,max_table_bytes)
    integer, intent(in) :: nsites,gens(0:nsites,6),periods(6),momenta(6),caps(nsites)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: reason
    integer, intent(in), optional :: max_words,max_stabilizer
    integer(int64), intent(in), optional :: max_table_bytes
    integer :: j,k,s,t,u,cursor,count,orbits,pmax,index,status,cycle_length,step
    integer, allocatable :: work(:),visited(:),queue(:),anchor(:),sizes(:),inv(:)
    integer(int64) :: q,charge,started,finished,clock_rate,work_bytes,remaining,point_metadata_bytes
    type(point_index) :: empty_index
    logical :: built
    call lex_reset()
    call system_clock(started,clock_rate)
    ok=.false.; reason=''
    limit_words=200000; limit_h=4096; limit_bytes=268435456_int64
    if(present(max_words))limit_words=max_words
    if(present(max_stabilizer))limit_h=max_stabilizer
    if(present(max_table_bytes))limit_bytes=max_table_bytes
    if(nsites<1.or.nsites==huge(nsites))then
      reason='lex group site count must be in [1, INT32_MAX-1]'; return
    end if
    ! Dictionary sizes use ordinary Fortran indices.  Their explicit bound
    ! also prevents an unreasonable requested size overflowing table_size.
    if(limit_words<1.or.limit_words==huge(limit_words).or. &
       limit_h<1.or.limit_h>1048576.or.limit_bytes<1_int64)then
      reason='invalid lex group resource limit'; return
    end if
    if(any(periods<1).or.any(caps<0))then
      reason='invalid lex period or local capacity'; return
    end if
    lex_word_count=1_int64; q=1_int64
    do j=1,6
      if(lex_word_count>int(limit_words,int64)/int(periods(j),int64))then
        reason='lex ordered word limit exceeded'; call failed_prepare(); return
      end if
      lex_word_count=lex_word_count*int(periods(j),int64)
      q=(q/gcd64(q,int(periods(j),int64)))*int(periods(j),int64)
    end do
    lex_character_modulus=q
    n_sites=nsites; periods_saved=periods
    work_bytes=4_int64*(6_int64*int(nsites,int64)+2_int64)
    if(.not.reserve_bytes(work_bytes,reason))then
      call failed_prepare(); return
    end if
    allocate(work(0:nsites),inv(0:nsites),visited(nsites),queue(nsites),anchor(nsites),sizes(nsites),stat=status)
    if(status/=0)then
      reason='lex input workspace allocation failed'; call failed_prepare(); return
    end if
    do j=1,6
      visited=0
      if(gens(0,j)/=0)then
        reason='lex generator must fix padding site zero'; call failed_prepare(); return
      end if
      do s=1,nsites
        t=gens(s,j)
        if(t<1.or.t>nsites)then
          reason='lex generator image outside site range'; call failed_prepare(); return
        end if
        if(visited(t)/=0)then
          reason='lex generator is not a permutation'; call failed_prepare(); return
        end if
        visited(t)=1
        if(caps(s)/=caps(t))then
          reason='lex generator changes local occupation capacities'; call failed_prepare(); return
        end if
      end do
      ! Cycle lengths test the supplied period without O(N*period) work.
      visited=0
      do s=1,nsites
        if(visited(s)/=0)cycle
        cycle_length=0; t=s
        do
          visited(t)=1; cycle_length=cycle_length+1; t=gens(t,j)
          if(t==s)exit
        end do
        if(mod(periods(j),cycle_length)/=0)then
          reason='lex supplied generator period does not close'; call failed_prepare(); return
        end if
      end do
      generator_charge(j)=int(modulo(momenta(j),periods(j)),int64)*(q/int(periods(j),int64))
    end do
    if(.not.reserve_bytes(4_int64*(20_int64*(int(nsites,int64)+1_int64))+96_int64,reason))then
      call failed_prepare(); return
    end if
    allocate(input_g(0:nsites,6),symmetric_g(0:nsites,12),symmetric_charge(12), &
             lex_orbit_min(0:nsites),orbit_index(0:nsites),stat=status)
    if(status/=0)then
      reason='lex generator/orbit table allocation failed'; call failed_prepare(); return
    end if
    input_g=gens
    n_symmetric=0
    do j=1,6
      do s=0,nsites
        inv(gens(s,j))=s
      end do
      do step=1,2
        if(step==1)then
          work=gens(:,j); charge=generator_charge(j)
        else
          work=inv; charge=modulo(-generator_charge(j),q)
        end if
        built=.true.
        do s=0,nsites
          if(work(s)/=s)then
            built=.false.; exit
          end if
        end do
        if(built)then
          if(charge/=0_int64)then
            reason='lex identity generator has a nontrivial character'; call failed_prepare(); return
          end if
          cycle
        end if
        index=0
        do k=1,n_symmetric
          if(all(symmetric_g(:,k)==work))then
            index=k; exit
          end if
        end do
        if(index>0)then
          if(symmetric_charge(index)/=charge)then
            reason='lex generator/inverse character conflict'; call failed_prepare(); return
          end if
        else
          n_symmetric=n_symmetric+1
          symmetric_g(:,n_symmetric)=work
          symmetric_charge(n_symmetric)=charge
        end if
      end do
    end do
    lex_orbit_min=0; orbit_index=0; orbits=0; pmax=0
    do s=1,nsites
      if(lex_orbit_min(s)/=0)cycle
      orbits=orbits+1
      anchor(orbits)=s
      queue(1)=s; count=1; cursor=1
      lex_orbit_min(s)=s; orbit_index(s)=orbits
      do while(cursor<=count)
        t=queue(cursor)
        do j=1,n_symmetric
          u=symmetric_g(t,j)
          if(lex_orbit_min(u)/=0)cycle
          count=count+1; queue(count)=u
          lex_orbit_min(u)=s; orbit_index(u)=orbits
        end do
        cursor=cursor+1
      end do
      sizes(orbits)=count
      if(count>pmax)then
        pmax=count; primary=orbits
      end if
    end do
    ! Every point orbit retains both full-site transporter tables.  Check
    ! their aggregate lower bound before building the first one, including
    ! disconnected actions; passing the largest orbit alone is insufficient.
    ! Divide before multiplying so even an INT64_MAX user cap cannot wrap.
    remaining=limit_bytes-live_bytes
    if(.not.consume_lower_bound(remaining,8_int64*(int(nsites,int64)+1_int64),int(nsites,int64)))then
      reason='lex all-orbit transversal memory cap reached'; call failed_prepare(); return
    end if
    if(.not.consume_lower_bound(remaining,4_int64*(int(nsites,int64)+1_int64),int(orbits,int64)))then
      reason='lex all-orbit position memory cap reached'; call failed_prepare(); return
    end if
    if(.not.consume_lower_bound(remaining,12_int64,int(nsites,int64)))then
      reason='lex all-orbit charge memory cap reached'; call failed_prepare(); return
    end if
    point_metadata_bytes=int(storage_size(empty_index,kind=int64)/8_int64,int64)*int(orbits,int64)
    if(point_metadata_bytes>remaining)then
      reason='lex point-index metadata memory cap reached'; call failed_prepare(); return
    end if
    if(.not.reserve_bytes(point_metadata_bytes,reason))then
      call failed_prepare(); return
    end if
    allocate(point(orbits),stat=status)
    if(status/=0)then
      reason='lex point-index metadata allocation failed'; call failed_prepare(); return
    end if
    ! The largest site orbit gives the smallest primary point stabilizer.
    call build_point_index(point(primary),anchor(primary),sizes(primary),built,reason)
    if(.not.built)then
      call failed_prepare(); return
    end if
    lex_group_order=int(point(primary)%orbit_size,int64)*int(point(primary)%h_size,int64)
    if(lex_group_order>lex_word_count)then
      reason='lex ordered words cannot cover their generated group'; call failed_prepare(); return
    end if
    call certify_words(built,reason)
    if(.not.built)then
      call failed_prepare(); return
    end if
    do j=1,orbits
      if(j==primary)cycle
      call build_point_index(point(j),anchor(j),sizes(j),built,reason)
      if(.not.built)then
        call failed_prepare(); return
      end if
      if(int(point(j)%orbit_size,int64)*int(point(j)%h_size,int64)/=lex_group_order)then
        reason='lex point indices disagree on the generated group order'; call failed_prepare(); return
      end if
    end do
    live_bytes=live_bytes-work_bytes
    deallocate(work,inv,visited,queue,anchor,sizes)
    lex_primary_orbit_size=point(primary)%orbit_size
    lex_primary_stabilizer_size=point(primary)%h_size
    lex_point_indices=orbits
    lex_table_bytes=live_bytes
    lex_ready=.true.; ok=.true.; reason=''
    call system_clock(finished)
    if(clock_rate>0_int64)lex_setup_seconds=dble(finished-started)/dble(clock_rate)
  contains
    subroutine failed_prepare()
      ! Preserve the explanation supplied by the failed stage.  Allocatable
      ! local workspaces are released automatically on return from prepare.
      call lex_reset()
    end subroutine failed_prepare
  end subroutine lex_prepare

  subroutine build_point_index(index,anchor,orbit_size,ok,reason)
    type(point_index), intent(inout) :: index
    integer, intent(in) :: anchor,orbit_size
    logical, intent(out) :: ok
    character(len=*), intent(out) :: reason
    integer :: status,cursor,j,s,t,z,row,slot,hit,sgcount,sgcap,hcount,hcap,newcap,hashsize
    integer :: probe_count,probe(8),signature(8),i
    integer, allocatable :: sg(:,:),hwork(:,:),slots_sg(:),slots_h(:),work(:)
    integer(int64), allocatable :: sq(:),hq(:)
    integer(int64) :: cq,persistent_bytes,temporary_bytes,stride
    logical :: grown
    ok=.false.; reason=''
    index%anchor=anchor; index%orbit_size=orbit_size
    stride=4_int64*(int(n_sites,int64)+1_int64)+8_int64
    ! Bound the quadratic transversal product before forming it.  This also
    ! handles deliberately oversized resource-limit tests without int64 wrap.
    persistent_bytes=4_int64*(int(n_sites,int64)+1_int64)+12_int64*int(orbit_size,int64)
    if(persistent_bytes>limit_bytes)then
      reason='lex transversal memory cap reached'; return
    end if
    if(int(orbit_size,int64)>(limit_bytes-persistent_bytes)/8_int64/(int(n_sites,int64)+1_int64))then
      reason='lex transversal memory cap reached'; return
    end if
    persistent_bytes=persistent_bytes+8_int64*(int(n_sites,int64)+1_int64)*int(orbit_size,int64)
    if(.not.reserve_bytes(persistent_bytes,reason))return
    allocate(index%position(0:n_sites),index%points(orbit_size), &
      index%trans(0:n_sites,orbit_size),index%invtrans(0:n_sites,orbit_size), &
      index%tcharge(orbit_size),stat=status)
    if(status/=0)then
      reason='lex transversal allocation failed'; return
    end if
    index%position=0
    index%position(anchor)=1; index%points(1)=anchor; index%tcharge(1)=0_int64
    do s=0,n_sites
      index%trans(s,1)=s
    end do
    row=1; cursor=1
    do while(cursor<=row)
      t=index%points(cursor)
      do j=1,n_symmetric
        z=symmetric_g(t,j)
        if(index%position(z)/=0)cycle
        row=row+1
        if(row>orbit_size)then
          reason='lex transversal exceeded its certified point orbit'; return
        end if
        index%position(z)=row; index%points(row)=z
        index%trans(:,row)=symmetric_g(index%trans(:,cursor),j)
        index%tcharge(row)=modulo(symmetric_charge(j)+index%tcharge(cursor),lex_character_modulus)
      end do
      cursor=cursor+1
    end do
    if(row/=orbit_size)then
      reason='lex transversal did not cover the point orbit'; return
    end if
    do row=1,orbit_size
      do s=0,n_sites
        index%invtrans(index%trans(s,row),row)=s
      end do
    end do
    hashsize=table_size(limit_h)
    temporary_bytes=8_int64*int(hashsize,int64)+4_int64*(int(n_sites,int64)+1_int64)
    if(.not.reserve_bytes(temporary_bytes,reason))return
    allocate(slots_sg(hashsize),slots_h(hashsize),work(0:n_sites),stat=status)
    if(status/=0)then
      reason='lex Schreier workspace allocation failed'; return
    end if
    slots_sg=0; slots_h=0; sgcount=0; sgcap=0; hcount=0; hcap=0
    ! Sparse probes only select hash buckets.  Matching probes never certify
    ! equal permutations: every candidate match is checked at ALL sites.
    ! This remains exact when all generators fix every selected probe.
    probe_count=min(8,n_sites)
    do i=1,probe_count
      probe(i)=1+int(int(i-1,int64)*int(n_sites-1,int64)/int(max(1,probe_count-1),int64))
    end do
    call grow_permutations(sg,sq,sgcap,min(8,limit_h),grown,reason)
    if(.not.grown)return
    do row=1,orbit_size
      t=index%points(row)
      do j=1,n_symmetric
        z=index%position(symmetric_g(t,j))
        cq=modulo(symmetric_charge(j)+index%tcharge(row)-index%tcharge(z),lex_character_modulus)
        do i=1,probe_count
          signature(i)=index%invtrans(symmetric_g(index%trans(probe(i),row),j),z)
        end do
        slot=hash_slot(signature(1:probe_count),hashsize)
        do
          hit=slots_sg(slot)
          if(hit==0)exit
          if(all(sg(probe(1:probe_count),hit)==signature(1:probe_count)))then
            ! Exact equality T_z^{-1} g T_row == S is equivalent to
            ! g T_row == T_z S.  Avoid a full temporary and full-map hash
            ! when this already stored Schreier generator is repeated.
            do s=1,n_sites
              if(symmetric_g(index%trans(s,row),j)/=index%trans(sg(s,hit),z))exit
            end do
            if(s>n_sites)exit
          end if
          slot=slot+1
          if(slot>hashsize)slot=1
        end do
        if(hit>0)then
          if(sq(hit)/=cq)then
            reason='lex Schreier-generator character conflict'; return
          end if
        else
          if(sgcount==limit_h)then
            reason='lex point stabilizer size cap reached'; return
          end if
          if(sgcount==sgcap)then
            newcap=min(limit_h,2*sgcap)
            call grow_permutations(sg,sq,sgcap,newcap,grown,reason)
            if(.not.grown)return
          end if
          sgcount=sgcount+1
          do s=0,n_sites
            sg(s,sgcount)=index%invtrans(symmetric_g(index%trans(s,row),j),z)
          end do
          sq(sgcount)=cq; slots_sg(slot)=sgcount
        end if
      end do
    end do
    call grow_permutations(hwork,hq,hcap,min(8,limit_h),grown,reason)
    if(.not.grown)return
    hcount=1
    do s=0,n_sites
      hwork(s,1)=s
    end do
    hq(1)=0_int64
    slot=hash_slot(hwork(:,1),hashsize); slots_h(slot)=1
    cursor=1
    do while(cursor<=hcount)
      do j=1,sgcount
        work=sg(hwork(:,cursor),j)
        cq=modulo(sq(j)+hq(cursor),lex_character_modulus)
        hit=find_permutation(work,hwork,slots_h,slot)
        if(hit>0)then
          if(hq(hit)/=cq)then
            reason='lex stabilizer-relation character conflict'; return
          end if
        else
          if(hcount==limit_h)then
            reason='lex point stabilizer size cap reached'; return
          end if
          if(hcount==hcap)then
            newcap=min(limit_h,2*hcap)
            call grow_permutations(hwork,hq,hcap,newcap,grown,reason)
            if(.not.grown)return
          end if
          hcount=hcount+1
          hwork(:,hcount)=work; hq(hcount)=cq; slots_h(slot)=hcount
        end if
      end do
      cursor=cursor+1
    end do
    index%h_size=hcount
    if(.not.reserve_bytes(stride*int(hcount,int64),reason))return
    allocate(index%h(0:n_sites,hcount),index%hcharge(hcount),stat=status)
    if(status/=0)then
      reason='lex point-stabilizer allocation failed'; return
    end if
    index%h=hwork(:,1:hcount); index%hcharge=hq(1:hcount)
    live_bytes=live_bytes-temporary_bytes-stride*int(sgcap+hcap,int64)
    deallocate(sg,sq,hwork,hq,slots_sg,slots_h,work)
    call prepare_signatures(index,ok,reason)
  end subroutine build_point_index

  subroutine prepare_signatures(index,ok,reason)
    type(point_index), intent(inout) :: index
    logical, intent(out) :: ok
    character(len=*), intent(out) :: reason
    integer, allocatable :: base(:),classes(:),refined(:),slots(:),keys_class(:),keys_image(:)
    integer :: nsig,old_count,new_count,h,s,key(2),slot,status,j,hs
    integer(int64) :: temporary_bytes
    ok=.false.; reason=''
    hs=table_size(index%h_size)
    temporary_bytes=4_int64*(int(n_sites,int64)+2_int64*int(index%h_size,int64)+3_int64*int(hs,int64))
    if(.not.reserve_bytes(temporary_bytes,reason))return
    allocate(base(n_sites),classes(index%h_size),refined(index%h_size), &
      slots(hs),keys_class(hs),keys_image(hs),stat=status)
    if(status/=0)then
      reason='lex signature workspace allocation failed'; return
    end if
    classes=1; old_count=1; nsig=0
    do s=1,n_sites
      if(old_count==index%h_size)exit
      slots=0; new_count=0
      do h=1,index%h_size
        key=[classes(h),index%h(s,h)]
        slot=hash_slot(key,hs)
        do while(slots(slot)/=0)
          if(keys_class(slot)==key(1).and.keys_image(slot)==key(2))exit
          slot=slot+1
          if(slot>hs)slot=1
        end do
        if(slots(slot)==0)then
          new_count=new_count+1
          slots(slot)=new_count; keys_class(slot)=key(1); keys_image(slot)=key(2)
        end if
        refined(h)=slots(slot)
      end do
      if(new_count>old_count)then
        nsig=nsig+1; base(nsig)=s
        classes=refined; old_count=new_count
      end if
    end do
    if(old_count/=index%h_size)then
      reason='lex point-stabilizer permutations are not separated'; return
    end if
    if(.not.reserve_bytes(4_int64*(int(nsig,int64)+int(hs,int64)),reason))return
    allocate(index%base(nsig),index%sigslot(hs),stat=status)
    if(status/=0)then
      reason='lex signature index allocation failed'; return
    end if
    index%base=base(1:nsig); index%sigslot=0
    do h=1,index%h_size
      slot=hash_slot(index%h(index%base,h),hs)
      do while(index%sigslot(slot)/=0)
        j=index%sigslot(slot)
        if(all(index%h(index%base,j)==index%h(index%base,h)))then
          reason='lex duplicate point-stabilizer signature'; return
        end if
        slot=slot+1
        if(slot>hs)slot=1
      end do
      index%sigslot(slot)=h
    end do
    live_bytes=live_bytes-temporary_bytes
    deallocate(base,classes,refined,slots,keys_class,keys_image)
    ok=.true.
  end subroutine prepare_signatures

  integer function identify(index,images,row) result(h)
    type(point_index), intent(in) :: index
    integer, intent(in) :: images(:)
    integer, intent(out) :: row
    integer :: signature(size(index%base)),slot
    row=index%position(images(1))
    h=0
    if(row<1)return
    signature=index%invtrans(images(2:),row)
    slot=hash_slot(signature,size(index%sigslot))
    do
      h=index%sigslot(slot)
      if(h==0)return
      if(all(index%h(index%base,h)==signature))return
      slot=slot+1
      if(slot>size(index%sigslot))slot=1
    end do
  end function identify

  integer function identify_transporter(index,source_row,source_h,row) result(h)
    integer, intent(in) :: index,source_row,source_h
    integer, intent(out) :: row
    integer :: s,t,j,slot
    integer(int64) :: hash
    logical :: equal
    ! The query transporter is H_source * inverse(T_source).  Evaluate it
    ! only on the primary separating base, without allocating a temporary
    ! signature vector in this frequently called lookup path.
    s=point(primary)%anchor
    t=point(index)%h(point(index)%invtrans(s,source_row),source_h)
    row=point(primary)%position(t)
    h=0
    if(row<1)return
    hash=137_int64
    do j=1,size(point(primary)%base)
      s=point(primary)%base(j)
      t=point(index)%h(point(index)%invtrans(s,source_row),source_h)
      t=point(primary)%invtrans(t,row)
      hash=ieor(ishftc(hash,7),int(t,int64))
    end do
    slot=finish_hash_slot(hash,size(point(primary)%sigslot))
    do
      h=point(primary)%sigslot(slot)
      if(h==0)return
      equal=.true.
      do j=1,size(point(primary)%base)
        s=point(primary)%base(j)
        t=point(index)%h(point(index)%invtrans(s,source_row),source_h)
        t=point(primary)%invtrans(t,row)
        if(t/=point(primary)%h(s,h))then
          equal=.false.; exit
        end if
      end do
      if(equal)return
      slot=slot+1
      if(slot>size(point(primary)%sigslot))slot=1
    end do
  end function identify_transporter

  subroutine certify_words(ok,reason)
    logical, intent(out) :: ok
    character(len=*), intent(out) :: reason
    integer, allocatable :: images(:),count(:)
    integer :: status,ordinal,extent
    integer(int64) :: tempbytes
    logical :: valid
    ok=.false.; reason=''
    extent=int(lex_group_order)
    tempbytes=4_int64*(1_int64+size(point(primary)%base,kind=int64)+int(extent,int64))
    if(.not.reserve_bytes(tempbytes+4_int64*int(extent,int64),reason))return
    allocate(images(1+size(point(primary)%base)),count(extent),earliest(extent),stat=status)
    if(status/=0)then
      reason='lex ordered-word certificate allocation failed'; return
    end if
    images(1)=point(primary)%anchor
    images(2:)=point(primary)%base
    count=0; earliest=-1; ordinal=0; valid=.true.
    call visit(6,0_int64)
    if(.not.valid)return
    if(any(count==0))then
      reason='lex ordered word set does not cover the generated group'; return
    end if
    if(any(count/=count(1)))then
      reason='lex ordered word multiplicity is not uniform'; return
    end if
    multiplicity=int(count(1),int64)
    live_bytes=live_bytes-tempbytes
    deallocate(images,count)
    ok=.true.
  contains
    recursive subroutine visit(level,charge)
      integer, intent(in) :: level
      integer(int64), intent(in) :: charge
      integer :: j,row,h,key
      integer(int64) :: expected,next_charge
      if(.not.valid)return
      if(level==0)then
        h=identify(point(primary),images,row)
        if(h==0)then
          valid=.false.; reason='lex word missing from certified Schreier decomposition'; return
        end if
        expected=modulo(point(primary)%tcharge(row)+point(primary)%hcharge(h),lex_character_modulus)
        if(charge/=expected)then
          valid=.false.; reason='lex original-word character mismatch'; return
        end if
        key=(row-1)*point(primary)%h_size+h
        if(earliest(key)<0)earliest(key)=ordinal
        count(key)=count(key)+1
        ordinal=ordinal+1
        return
      end if
      do j=1,periods_saved(level)
        images=input_g(images,level)
        next_charge=modulo(charge+int(j,int64)*generator_charge(level),lex_character_modulus)
        call visit(level-1,next_charge)
        if(.not.valid)return
      end do
    end subroutine visit
  end subroutine certify_words

  pure subroutine sort_sites(state)
    integer, intent(inout) :: state(:)
    integer :: j,k,value
    do j=2,size(state)
      value=state(j); k=j-1
      do while(k>=1)
        if(state(k)<=value)exit
        state(k+1)=state(k); k=k-1
      end do
      state(k+1)=value
    end do
  end subroutine sort_sites

  pure integer function compare_lex(a,b) result(cmp)
    integer, intent(in) :: a(:),b(:)
    integer :: j
    cmp=0
    do j=1,size(a)
      if(a(j)<b(j))then
        cmp=-1; return
      else if(a(j)>b(j))then
        cmp=1; return
      end if
    end do
  end function compare_lex

  subroutine lex_canonical(occupation,canonical,ell)
    integer, intent(in) :: occupation(:)
    integer, intent(out) :: canonical(:),ell(6)
    integer :: j,s,anchor,index,row,h,winner_row,winner_h,previous,k,ordinal,pr,ph
    integer :: transformed(size(occupation)),pre(size(occupation))
    logical :: improved
    if(.not.lex_ready)error stop 'lex_canonical called before successful lex_prepare'
    if(size(canonical)/=size(occupation))error stop 'lex_canonical output extent mismatch'
    canonical=occupation; ell=periods_saved
    ! The certificate proves that every supplied word is the identity with
    ! trivial character.  Every valid occupation is already canonical.
    if(lex_group_order==1_int64)return
    anchor=n_sites+1
    do j=1,size(occupation)
      if(occupation(j)>0)anchor=min(anchor,lex_orbit_min(occupation(j)))
    end do
    if(anchor==n_sites+1)return
    index=orbit_index(anchor); improved=.false.; previous=-1; winner_row=0; winner_h=0
    do j=1,size(occupation)
      s=occupation(j)
      if(s<=0)cycle
      if(s==previous)cycle
      previous=s
      if(lex_orbit_min(s)/=anchor)cycle
      row=point(index)%position(s)
      pre=point(index)%invtrans(occupation,row)
      do h=1,point(index)%h_size
        transformed=point(index)%h(pre,h)
        call sort_sites(transformed)
        if(compare_lex(transformed,canonical)<0)then
          canonical=transformed; winner_row=row; winner_h=h; improved=.true.
        end if
      end do
    end do
    ! Prefer the identity for an already canonical state.  Its transporter
    ! phase is then exactly the established ED2 identity convention.
    if(.not.improved)return
    ph=identify_transporter(index,winner_row,winner_h,pr)
    if(ph==0)error stop 'lex canonical transporter not in the certified group'
    ordinal=earliest((pr-1)*point(primary)%h_size+ph)
    if(ordinal<0)error stop 'lex canonical transporter has no original input word'
    do k=1,6
      ell(k)=mod(ordinal,periods_saved(k))+1
      ordinal=ordinal/periods_saved(k)
    end do
  end subroutine lex_canonical

  subroutine lex_weight(occupation,ro)
    integer, intent(in) :: occupation(:)
    real(8), intent(out) :: ro
    integer :: j,s,anchor,index,row,h,previous,cmp,first_positive
    integer :: transformed(size(occupation)),pre(size(occupation))
    integer(int64) :: stabilizers,charge
    if(.not.lex_ready)error stop 'lex_weight called before successful lex_prepare'
    if(lex_group_order==1_int64)then
      ro=dble(lex_word_count)*dble(lex_word_count)
      return
    end if
    ro=0.0d0; anchor=n_sites+1; first_positive=0
    do j=1,size(occupation)
      if(occupation(j)<=0)cycle
      if(first_positive==0)first_positive=occupation(j)
      anchor=min(anchor,lex_orbit_min(occupation(j)))
    end do
    if(first_positive==0)then
      if(all(generator_charge==0_int64))ro=dble(lex_word_count)*dble(lex_word_count)
      return
    end if
    ! Every lex minimum contains the smallest occupied point-orbit minimum.
    if(first_positive/=anchor)return
    index=orbit_index(anchor); previous=-1; stabilizers=0_int64
    do j=1,size(occupation)
      s=occupation(j)
      if(s<=0)cycle
      if(s==previous)cycle
      previous=s
      if(lex_orbit_min(s)/=anchor)cycle
      row=point(index)%position(s)
      pre=point(index)%invtrans(occupation,row)
      do h=1,point(index)%h_size
        transformed=point(index)%h(pre,h)
        call sort_sites(transformed)
        cmp=compare_lex(transformed,occupation)
        if(cmp<0)return
        if(cmp==0)then
          charge=modulo(point(index)%hcharge(h)-point(index)%tcharge(row),lex_character_modulus)
          if(charge/=0_int64)return
          stabilizers=stabilizers+1_int64
        end if
      end do
    end do
    if(stabilizers<1_int64)error stop 'lex stabilizer certificate lost the identity'
    ! d^2 |G| |G_state|, evaluated in real(8) to avoid product overflow.
    ro=dble(multiplicity)*dble(lex_word_count)*dble(stabilizers)
  end subroutine lex_weight
end module lex_symmetry
