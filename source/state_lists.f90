module state_lists
  use iso_fortran_env, only: int64, error_unit
  use ed2_kinds, only: index_int, checked_index, checked_offset_add, checked_offset_product, &
    require_memory_budget, require_allocation, memory_limit_bytes
  use lex_symmetry, only: lex_prepare, lex_reset, lex_ready, lex_orbit_min, lex_canonical, lex_weight, &
    lex_group_order, lex_word_count, lex_table_bytes, lex_peak_table_bytes, lex_setup_seconds
  implicit none
  integer(int64), allocatable :: cum_ltd_rep_combination(:,:)
  integer(int64), allocatable :: ltd_rep_combination(:,:)
  ! Built once before the OpenMP basis loop; read-only while it runs.
  ! A smaller inverse-generator image certifies a nonrepresentative state.
  logical, private, save :: basis_prefilter_enabled = .false.
  integer, private, save :: basis_inverse_count = 0
  integer, allocatable, private, save :: basis_inverse(:,:)
  private :: add_basis_inverse
  ! 0: v1 reference; 1: maximum screening; 2: screened + ordered;
  ! 3: screened + a bounded pool of additional generator powers.
  integer, private, save :: basis_kernel_mode = 0
  integer, private, save :: basis_inverse_periods(48) = 1
  private :: order_basis_images, extend_basis_images, image_is_smaller
  ! Consecutive-rank streaming: immutable tables during basis work sharing.
  integer, allocatable, private, save :: basis_stream_caps(:)
  integer, allocatable, private, save :: basis_next_site(:)
  integer, allocatable, private, save :: basis_lowest_occupation(:)
  type, private :: basis_chunk_store
    integer :: count = 0
    integer(int64), allocatable :: rank(:)
    real(8), allocatable :: weight(:)
  end type basis_chunk_store
  ! Prefix lower bounds for the ORIGINAL ordered six-generator word list.
  ! They require no group closure or uniqueness of the complete word list.
  private :: reference_checkstate_occupation_SQ, reference_representative_SQ
  integer, private, save :: symmetry_engine = 0
  logical, private, save :: symmetry_bound_active(5)=.false.
  integer, allocatable, private, save :: symmetry_lower(:,:)
  private :: prepare_symmetry_pruning, symmetry_bound_larger, symmetry_period_valid
  integer, private, save :: symmetry_prefix=0, symmetry_words=0, symmetry_chunks=0
  integer, private, save :: symmetry_bucket=1, symmetry_buckets=0
  integer, allocatable, private, save :: symmetry_maps(:,:), symmetry_word_ell(:,:)
  integer(int64), allocatable, private, save :: symmetry_masks(:,:,:)
  integer, private, save :: symmetry_outer(6)=1
  logical, private, save :: symmetry_index_enabled=.false.
  private :: prepare_symmetry_index, symmetry_mask_intersection
  private :: indexed_representative_SQ, indexed_checkstate_SQ
  ! Representative convention is selected once on the serial setup path.
  logical, private, save :: basis_lex_enabled = .false.
  private :: lex_environment_limit
  private :: allocate_lists_omp_SQ_lex, lex_candidate_tables, lex_candidate_unrank, lex_candidate_next
  private :: checked_basis_sum, counting_table_bytes, sort_basis_pairs, basis_two_pass_scan, basis_two_pass_tables
  private :: allocate_lists_two_pass, basis_build_two_pass, basis_storage_guard, basis_resident_payload_bytes
  private :: list_fly_32, list_fly_64, checkstate_SQ_32, checkstate_SQ_64
  private :: representative_SQ_32, representative_SQ_64
  interface list_fly
    module procedure list_fly_32,list_fly_64
  end interface
  interface checkstate_SQ
    module procedure checkstate_SQ_32,checkstate_SQ_64
  end interface
  interface representative_SQ
    module procedure representative_SQ_32,representative_SQ_64
  end interface
contains

  integer(int64) function raw_basis_dimension() result(dimension)
    use input_param, only: NOS,NODmax
    if(.not.allocated(cum_ltd_rep_combination)) &
      error stop 'Raw basis dimension requires initialized counting tables'
    if(NOS<0.or.NODmax<0)error stop 'Invalid raw basis dimension coordinates'
    if(NOS>ubound(cum_ltd_rep_combination,1).or.NODmax>ubound(cum_ltd_rep_combination,2)) &
      error stop 'Raw basis dimension lies outside the counting tables'
    dimension=cum_ltd_rep_combination(NOS,NODmax)
    if(dimension<0_int64)error stop 'Raw basis dimension must be nonnegative'
  end function raw_basis_dimension

  integer(int64) function checked_basis_sum(left,right) result(total)
    integer(int64), intent(in) :: left,right
    if(left<0_int64.or.right<0_int64)error stop 'Negative basis count in combinatorial recurrence'
    if(left>huge(left)-right)error stop 'Basis counting table exceeds the int64 range'
    total=left+right
  end function checked_basis_sum

  function counting_table_bytes(nsites,number) result(bytes)
    integer, intent(in) :: nsites,number
    integer(int64) :: bytes,entries
    ! The existing table loops use default INTEGER and their terminal
    ! increments must fit as well as the actual array bounds.
    if(nsites<0.or.nsites>huge(nsites)-2.or.number<0.or.number==huge(number)) &
      error stop 'Basis counting table extents exceed supported index range'
    entries=checked_offset_product(int(nsites,int64)+2_int64,int(number,int64)+1_int64, &
      'Basis counting table entries')
    bytes=checked_offset_product(entries,8_int64,'Basis counting table bytes')
  end function counting_table_bytes

  integer(int64) function lex_environment_limit(name,default_value,maximum) result(value)
    character(len=*), intent(in) :: name
    integer(int64), intent(in) :: default_value,maximum
    character(len=64) :: option
    integer :: status,ios,j
    value=default_value
    call get_environment_variable(name,option,status=status)
    if(status==1)return
    if(status/=0)then
      write(error_unit,'(a,a)')trim(name),': value is too long or unavailable'
      error stop 1
    end if
    option=adjustl(option)
    if(len_trim(option)==0)then
      write(error_unit,'(a,a)')trim(name),': expected a positive decimal integer'
      error stop 1
    end if
    do j=1,len_trim(option)
      if(option(j:j)<'0'.or.option(j:j)>'9')then
        write(error_unit,'(a,a)')trim(name),': expected a positive decimal integer'
        error stop 1
      end if
    end do
    read(option,*,iostat=ios)value
    if(ios/=0)then
      write(error_unit,'(a,a)')trim(name),': value exceeds the 64-bit integer range'
      error stop 1
    end if
    if(value<1_int64.or.value>maximum)then
      write(error_unit,'(a,a,i0,a)')trim(name),': value must be in [1, ',maximum,']'
      error stop 1
    end if
  end function lex_environment_limit

  subroutine prepare_representative_convention()
    use input_param, only: NOS,L1,L2,L3,L4,L5,L6,M1,M2,M3,M4,M5,M6, &
      shift_1,shift_2,shift_3,shift_4,shift_5,shift_6,local_NODmax,representative_convention, &
      register_symmetry_payload_counter
    character(len=32) :: option
    character(len=256) :: reason
    integer :: status,max_words,max_stabilizer
    integer(int64) :: max_table_bytes,effective_table_bytes,process_limit,setup_resident_bytes,generator_bytes
    integer, allocatable :: generators(:,:)
    logical :: ok
    ! lex_table_bytes has module lifetime and remains a valid target even
    ! after a failed preparation or an explicit reset to the colex route.
    call register_symmetry_payload_counter(lex_table_bytes)
    call lex_reset()
    basis_lex_enabled=.false.
    representative_convention='colex-v1'
    call get_environment_variable('ED2_REPRESENTATIVE',option,status=status)
    if(status==1)then
      option='colex'
    else if(status/=0)then
      error stop 'Cannot read ED2_REPRESENTATIVE; use colex or lex'
    end if
    select case(trim(adjustl(option)))
    case('colex')
      write(*,'(a)')'ED2_REPRESENTATIVE colex'
      write(*,'(a)')'ED2_BASIS_CONVENTION colex-v1'
    case('lex')
      max_words=int(lex_environment_limit('ED2_LEX_MAX_WORDS',200000_int64,int(huge(0)-1,int64)))
      max_stabilizer=int(lex_environment_limit('ED2_LEX_MAX_STABILIZER',4096_int64,1048576_int64))
      max_table_bytes=lex_environment_limit('ED2_LEX_MAX_TABLE_BYTES',268435456_int64,huge(0_int64))
      generator_bytes=checked_offset_product(24_int64,int(NOS,int64)+1_int64,'Lex generator copy')
      setup_resident_bytes=checked_offset_add(basis_resident_payload_bytes(.true.),generator_bytes, &
        'Lex setup resident inputs')
      call require_memory_budget(setup_resident_bytes,'Lex setup input and generator payload')
      process_limit=memory_limit_bytes()
      effective_table_bytes=max_table_bytes
      if(process_limit>0_int64)then
        if(process_limit<=setup_resident_bytes) &
          error stop 'ED2_MEMORY_LIMIT_BYTES leaves no room for lex group tables'
        effective_table_bytes=min(effective_table_bytes,process_limit-setup_resident_bytes)
      end if
      write(*,'(a,i0)')'ED2_LEX_MAX_WORDS ',max_words
      write(*,'(a,i0)')'ED2_LEX_MAX_STABILIZER ',max_stabilizer
      write(*,'(a,i0)')'ED2_LEX_MAX_TABLE_BYTES ',max_table_bytes
      write(*,'(a,i0)')'ED2_LEX_EFFECTIVE_TABLE_BYTES ',effective_table_bytes
      write(*,'(a,i0)')'ED2_LEX_SETUP_RESIDENT_BYTES ',setup_resident_bytes
      allocate(generators(0:NOS,6),stat=status)
      call require_allocation(status,'Lex generator copy')
      generators(:,1)=shift_1; generators(:,2)=shift_2; generators(:,3)=shift_3
      generators(:,4)=shift_4; generators(:,5)=shift_5; generators(:,6)=shift_6
      call lex_prepare(NOS,generators,[L1,L2,L3,L4,L5,L6],[M1,M2,M3,M4,M5,M6],local_NODmax,ok,reason, &
        max_words=max_words,max_stabilizer=max_stabilizer,max_table_bytes=effective_table_bytes)
      deallocate(generators)
      if(.not.ok)then
        write(*,'(a)')'ED2_LEX_CERTIFICATE failed: '//trim(reason)
        error stop 'Requested lex representative convention could not be certified'
      end if
      basis_lex_enabled=.true.
      representative_convention='lex-v1'
      write(*,'(a)')'ED2_REPRESENTATIVE lex'
      write(*,'(a)')'ED2_BASIS_CONVENTION lex-v1'
      write(*,'(a,i0,a,i0,a,i0)')'ED2_LEX_CERTIFICATE group=',lex_group_order, &
        ' words=',lex_word_count,' table_bytes=',lex_table_bytes
      write(*,'(a,i0)')'ED2_LEX_GROUP_ORDER ',lex_group_order
      write(*,'(a,i0)')'ED2_LEX_TABLE_BYTES ',lex_table_bytes
      write(*,'(a,i0)')'ED2_LEX_PEAK_TABLE_BYTES ',lex_peak_table_bytes
      write(*,'(a,i0)')'ED2_LEX_SETUP_MAJOR_PAYLOAD_BYTES ', &
        checked_offset_add(setup_resident_bytes,lex_peak_table_bytes,'Lex setup peak payload')
      write(*,'(a,es24.15)')'ED2_LEX_SETUP_SECONDS ',lex_setup_seconds
    case default
      error stop 'ED2_REPRESENTATIVE must be colex or lex'
    end select
  end subroutine prepare_representative_convention

  subroutine prepare_basis_prefilter()
    use input_param, only: NOS,L1,L2,L3,L4,L5,L6,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    character(len=32) :: option
    integer :: option_length, option_status, j, capacity
    ! This routine is called on the serial setup path, before any worker
    ! reads basis_inverse. Repeated basis setups rebuild the permutations.
    basis_prefilter_enabled = .true.
    basis_inverse_count = 0
    if(allocated(basis_inverse))deallocate(basis_inverse)
    call get_environment_variable('ED2_BASIS_PREFILTER', option, &
      length=option_length,status=option_status)
    if(option_status==0)then
      select case(trim(adjustl(option)))
      case('0')
        basis_prefilter_enabled = .false.
      case('1')
        basis_prefilter_enabled = .true.
      case default
        error stop 'ED2_BASIS_PREFILTER must be 0 or 1'
      end select
    else if(option_status/=1)then
      error stop 'Cannot read ED2_BASIS_PREFILTER; use 0 or 1'
    end if
    basis_kernel_mode = 1
    call get_environment_variable('ED2_BASIS_KERNEL',option,length=option_length,status=option_status)
    if(option_status==0)then
      select case(trim(adjustl(option)))
      case('reference'); basis_kernel_mode=0
      case('screened'); basis_kernel_mode=1
      case('ordered'); basis_kernel_mode=2
      case('powers'); basis_kernel_mode=3
      case default; error stop 'ED2_BASIS_KERNEL must be reference, screened, ordered, or powers'
      end select
    else if(option_status/=1)then
      error stop 'Cannot read ED2_BASIS_KERNEL'
    end if
    write(*,'(a,i0)') 'ED2_BASIS_KERNEL mode=',basis_kernel_mode
    if(basis_prefilter_enabled)then
      if(NOS<1)error stop 'Basis prefilter requires NOS > 0'
      capacity=6
      if(basis_kernel_mode==3)capacity=48
      allocate(basis_inverse(0:NOS,capacity))
      basis_inverse = 0
      ! Reverse slot order is independent of lattice geometry. Every tested
      ! inverse is a member of the input symmetry group. Identity maps are
      ! omitted because they can never certify a smaller image.
      do j = 6, 1, -1
        select case(j)
        case(6); call add_basis_inverse(shift_6,L6,NOS)
        case(5); call add_basis_inverse(shift_5,L5,NOS)
        case(4); call add_basis_inverse(shift_4,L4,NOS)
        case(3); call add_basis_inverse(shift_3,L3,NOS)
        case(2); call add_basis_inverse(shift_2,L2,NOS)
        case(1); call add_basis_inverse(shift_1,L1,NOS)
        end select
      end do
      if(basis_kernel_mode==3)call extend_basis_images(NOS)
      if(basis_kernel_mode>=2)call order_basis_images()
    end if
    write(*,'(a,i0,a,i0)') 'ED2_BASIS_PREFILTER enabled=', &
      merge(1,0,basis_prefilter_enabled), ' generators=',basis_inverse_count
    call prepare_symmetry_pruning()
    if(symmetry_index_enabled)then
      write(*,'(a)')'ED2_SYMMETRY_STRATEGY indexed'
    else if(any(symmetry_bound_active))then
      write(*,'(a)')'ED2_SYMMETRY_STRATEGY pruned'
    else
      write(*,'(a)')'ED2_SYMMETRY_STRATEGY reference'
    end if
  end subroutine prepare_basis_prefilter


  logical function symmetry_period_valid(shift,period,nsites) result(valid)
    integer,intent(in)::nsites,period,shift(0:nsites)
    integer::i,j,k
    logical::seen(0:nsites),visited(nsites)
    valid=.false.
    if(period<1.or.shift(0)/=0)return
    seen=.false.
    do i=0,nsites
      j=shift(i)
      if(j<0.or.j>nsites)return
      if(seen(j))return
      seen(j)=.true.
    end do
    visited=.false.
    do i=1,nsites
      if(visited(i))cycle
      j=i;k=0
      do
        visited(j)=.true.;k=k+1;j=shift(j)
        if(j==i)exit
      end do
      if(mod(period,k)/=0)return
    end do
    valid=.true.
  end function symmetry_period_valid


  subroutine prepare_symmetry_index(force_index)
    use input_param, only: NOS,NODmax,L1,L2,L3,L4,L5,L6,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    logical,intent(in)::force_index
    logical::strong_bound
    integer::periods(6),limits(6),k,p,i,s,b,w,bit,istat,current(0:NOS),q(6)
    integer::i1,i2,i3,i4,i5,i6
    integer(int64)::words,total,bytes,trial
    if(allocated(symmetry_maps))deallocate(symmetry_maps)
    if(allocated(symmetry_masks))deallocate(symmetry_masks)
    if(allocated(symmetry_word_ell))deallocate(symmetry_word_ell)
    symmetry_index_enabled=.false.;symmetry_prefix=0;symmetry_words=0
    periods=[L1,L2,L3,L4,L5,L6]
    if(symmetry_engine==0)return
    ! The explicit index mode is also useful for tiny independent-oracle tests.
    total=1_int64
    do k=1,6
      if(total>huge(total)/int(periods(k),int64))then
        if(force_index)error stop 'Symmetry word count exceeds int64'
        return
      end if
      total=total*int(periods(k),int64)
    end do
    if(.not.force_index)then
      if(NOS<32.or.total<128.or.NODmax>16)return
      ! Large average site lower bounds make the tiny prefix-bound tables
      ! effective. Preserve that low-memory route when such a level exists.
      strong_bound=.false.
      do k=1,5
        if(.not.symmetry_bound_active(k))cycle
        if(sum(int(symmetry_lower(1:NOS,k),int64))>= &
          int(NOS,int64)*int(NOS,int64)/4_int64)strong_bound=.true.
      end do
      if(strong_bound)return
    end if
    symmetry_bucket=max(1,(NOS+31)/32)
    symmetry_buckets=(NOS+symmetry_bucket-1)/symmetry_bucket
    words=1_int64
    do k=1,6
      if(words>4096_int64/int(periods(k),int64))exit
      trial=words*int(periods(k),int64)
      ! Prefix maps, cumulative masks, and original-word exponent labels.
      bytes=4_int64*trial*int(NOS+1,int64)+24_int64*trial+ &
        8_int64*((trial+63)/64)*int(NOS+1,int64)*int(symmetry_buckets+1,int64)
      if(bytes>67108864_int64)exit
      words=trial;symmetry_prefix=k
    end do
    if(symmetry_prefix==0)then
      if(force_index)error stop 'First generator exceeds exact index memory/word budget'
      return
    end if
    symmetry_words=int(words);symmetry_chunks=(symmetry_words+63)/64
    allocate(symmetry_maps(symmetry_words,0:NOS),symmetry_word_ell(6,symmetry_words), &
      symmetry_masks(symmetry_chunks,0:NOS,0:symmetry_buckets),stat=istat)
    if(istat/=0)then
      if(allocated(symmetry_maps))deallocate(symmetry_maps)
      if(allocated(symmetry_word_ell))deallocate(symmetry_word_ell)
      if(allocated(symmetry_masks))deallocate(symmetry_masks)
      if(force_index)error stop 'Cannot allocate exact prefix index'
      return
    end if
    limits=1;limits(1:symmetry_prefix)=periods(1:symmetry_prefix)
    symmetry_outer=periods;symmetry_outer(1:symmetry_prefix)=1
    current=[(i,i=0,NOS)];p=0
    do i6=1,limits(6)
      if(symmetry_prefix>=6)current=shift_6(current)
      do i5=1,limits(5)
        if(symmetry_prefix>=5)current=shift_5(current)
        do i4=1,limits(4)
          if(symmetry_prefix>=4)current=shift_4(current)
          do i3=1,limits(3)
            if(symmetry_prefix>=3)current=shift_3(current)
            do i2=1,limits(2)
              if(symmetry_prefix>=2)current=shift_2(current)
              do i1=1,limits(1)
                current=shift_1(current)
                p=p+1
                symmetry_maps(p,:)=current
                symmetry_word_ell(:,p)=[i1,i2,i3,i4,i5,i6]
              end do
            end do
          end do
        end do
      end do
    end do
    if(p/=symmetry_words)error stop 'Exact prefix word enumeration mismatch'
    symmetry_masks=0_int64
    do s=0,NOS
      do p=1,symmetry_words
        b=(symmetry_maps(p,s)+symmetry_bucket-1)/symmetry_bucket
        w=(p-1)/64+1;bit=mod(p-1,64)
        symmetry_masks(w,s,b)=ibset(symmetry_masks(w,s,b),bit)
      end do
      do b=1,symmetry_buckets
        symmetry_masks(:,s,b)=ior(symmetry_masks(:,s,b),symmetry_masks(:,s,b-1))
      end do
    end do
    symmetry_index_enabled=.true.
    bytes=4_int64*words*int(NOS+1,int64)+24_int64*words+ &
      8_int64*int(symmetry_chunks,int64)*int(NOS+1,int64)*int(symmetry_buckets+1,int64)
    write(*,'(a,i0,a,i0,a,i0,a,i0)')'ED2_SYMMETRY_INDEX prefix=',symmetry_prefix, &
      ' words=',symmetry_words,' buckets=',symmetry_buckets,' bytes=',bytes
  end subroutine prepare_symmetry_index

  logical function symmetry_mask_intersection(state,dim,bucket,mask) result(nonempty)
    integer,intent(in)::dim,state(dim),bucket
    integer(int64),intent(out)::mask(symmetry_chunks)
    integer::j,k,site,last
    mask=symmetry_masks(:,0,bucket)
    last=-1
    do j=1,dim
      site=state(j)
      if(site==0.or.site==last)cycle
      do k=1,symmetry_chunks
        mask(k)=iand(mask(k),symmetry_masks(k,site,bucket))
      end do
      last=site
    end do
    nonempty=any(mask/=0_int64)
  end function symmetry_mask_intersection

  subroutine indexed_representative_SQ(NODmax,t,ell,n)
    use input_param, only: L1,L2,L3,L4,L5,L6,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    integer,intent(in)::NODmax
    integer,intent(inout)::n(NODmax)
    integer(int64),intent(out)::t
    integer,intent(out)::ell(6)
    integer::nd(NODmax),image(NODmax),i1,i2,i3,i4,i5,i6,low,high,mid,p,w,bit,j,l,largest,q(6)
    integer(int64)::mask(symmetry_chunks),remaining
    logical::exists
    ell=[L1,L2,L3,L4,L5,L6];nd=n
    do i6=1,symmetry_outer(6)
      if(symmetry_prefix<6)nd=shift_6(nd)
      do i5=1,symmetry_outer(5)
        if(symmetry_prefix<5)nd=shift_5(nd)
        do i4=1,symmetry_outer(4)
          if(symmetry_prefix<4)nd=shift_4(nd)
          do i3=1,symmetry_outer(3)
            if(symmetry_prefix<3)nd=shift_3(nd)
            do i2=1,symmetry_outer(2)
              if(symmetry_prefix<2)nd=shift_2(nd)
              do i1=1,symmetry_outer(1)
                high=(n(NODmax)+symmetry_bucket-1)/symmetry_bucket
                exists=symmetry_mask_intersection(nd,NODmax,high,mask)
                if(.not.exists)cycle
                ! Locate the first nonempty maximum bucket. Every omitted
                ! prefix word has a maximum above a certified candidate.
                low=0
                do while(low<high)
                  mid=(low+high)/2
                  exists=symmetry_mask_intersection(nd,NODmax,mid,mask)
                  if(exists)then
                    high=mid
                  else
                    low=mid+1
                  end if
                end do
                exists=symmetry_mask_intersection(nd,NODmax,high,mask)
                do w=1,symmetry_chunks
                  remaining=mask(w)
                  do while(remaining/=0_int64)
                    bit=trailz(remaining);remaining=ibclr(remaining,bit)
                    p=(w-1)*64+bit+1
                    largest=0
                    do j=1,NODmax
                      image(j)=symmetry_maps(p,nd(j));largest=max(largest,image(j))
                    end do
                    if(largest>n(NODmax))cycle
                    call insertion_sort(image,NODmax)
                    do l=NODmax,1,-1
                      if(image(l)>n(l))then
                        exit
                      else if(image(l)<n(l))then
                        q=[i1,i2,i3,i4,i5,i6]
                        q(1:symmetry_prefix)=symmetry_word_ell(1:symmetry_prefix,p)
                        ell=q;n(1:l)=image(1:l)
                        exit
                      end if
                    end do
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    t=inv_list(n,NODmax)
  end subroutine indexed_representative_SQ

  subroutine indexed_checkstate_SQ(n,ro,NODmax,pk1,pk2,pk3,pk4,pk5,pk6)
    use input_param, only: L1,L2,L3,L4,L5,L6,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    integer,intent(in)::NODmax,n(NODmax)
    real(8),intent(in)::pk1,pk2,pk3,pk4,pk5,pk6
    real(8),intent(out)::ro
    integer::nd(NODmax),image(NODmax),i1,i2,i3,i4,i5,i6,b,p,w,bit,j,l,largest,q(6),count
    integer(int64)::mask(symmetry_chunks),remaining
    logical::exists
    complex(8)::coef
    real(8)::p1,p2,p3,p4,p5
    ro=0.0d0;coef=(0.0d0,0.0d0);count=0;nd=n
    b=(n(NODmax)+symmetry_bucket-1)/symmetry_bucket
    do i6=1,symmetry_outer(6)
      if(symmetry_prefix<6)nd=shift_6(nd)
      do i5=1,symmetry_outer(5)
        if(symmetry_prefix<5)nd=shift_5(nd)
        do i4=1,symmetry_outer(4)
          if(symmetry_prefix<4)nd=shift_4(nd)
          do i3=1,symmetry_outer(3)
            if(symmetry_prefix<3)nd=shift_3(nd)
            do i2=1,symmetry_outer(2)
              if(symmetry_prefix<2)nd=shift_2(nd)
              do i1=1,symmetry_outer(1)
                exists=symmetry_mask_intersection(nd,NODmax,b,mask)
                if(.not.exists)cycle
                do w=1,symmetry_chunks
                  remaining=mask(w)
                  do while(remaining/=0_int64)
                    bit=trailz(remaining);remaining=ibclr(remaining,bit)
                    p=(w-1)*64+bit+1
                    largest=0
                    do j=1,NODmax
                      image(j)=symmetry_maps(p,nd(j));largest=max(largest,image(j))
                    end do
                    if(largest>n(NODmax))cycle
                    if(largest<n(NODmax))return
                    call insertion_sort(image,NODmax)
                    do l=NODmax,1,-1
                      if(image(l)<n(l))then
                        return
                      else if(image(l)>n(l))then
                        exit
                      end if
                    end do
                    if(l==0)then
                      q=[i1,i2,i3,i4,i5,i6]
                      q(1:symmetry_prefix)=symmetry_word_ell(1:symmetry_prefix,p)
                      ! Original parenthesization and original six-loop word
                      ! order, including duplicated words, are retained.
                      p5=pk6*dble(q(6));p4=pk5*dble(q(5))+p5
                      p3=pk4*dble(q(4))+p4;p2=pk3*dble(q(3))+p3;p1=pk2*dble(q(2))+p2
                      coef=coef+exp((0.0d0,-1.0d0)*(pk1*dble(q(1))+p1))
                      count=count+1
                    end if
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    ro=(abs(coef)**2)*dble(L1*L2*L3*L4*L5*L6)/dble(count)
  end subroutine indexed_checkstate_SQ

  subroutine prepare_symmetry_pruning()
    use input_param, only: NOS,L1,L2,L3,L4,L5,L6,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    integer::periods(6),k,i,p,length,status,istat
    integer(int64)::prefix_count
    integer,allocatable::map(:),current(:)
    character(len=32)::option
    logical::forced,valid,force_index,allow_index
    if(allocated(symmetry_lower))deallocate(symmetry_lower)
    symmetry_bound_active=.false.
    symmetry_engine=1;forced=.false.;force_index=.false.;allow_index=.true.
    symmetry_index_enabled=.false.
    if(allocated(symmetry_maps))deallocate(symmetry_maps)
    if(allocated(symmetry_masks))deallocate(symmetry_masks)
    if(allocated(symmetry_word_ell))deallocate(symmetry_word_ell)
    call get_environment_variable('ED2_SYMMETRY_ENGINE',option,length=length,status=status)
    if(status==0)then
      select case(trim(adjustl(option)))
      case('auto');symmetry_engine=1
      case('reference');symmetry_engine=0
      case('pruned');symmetry_engine=1;forced=.true.;allow_index=.false.
      case('indexed');symmetry_engine=1;forced=.true.;force_index=.true.
      case default;error stop 'ED2_SYMMETRY_ENGINE must be auto, reference, pruned, or indexed'
      end select
    else if(status/=1)then
      error stop 'Cannot read ED2_SYMMETRY_ENGINE'
    end if
    if(symmetry_engine==0)then
      write(*,'(a)')'ED2_SYMMETRY_ENGINE reference'
      return
    end if
    periods=[L1,L2,L3,L4,L5,L6]
    if(NOS<1.or.minval(periods)<1)then
      if(forced)error stop 'Invalid sites or periods for exact word pruning'
      symmetry_engine=0;return
    end if
    ! Bound preprocessing work independently of the size of the word product.
    if(sum(int(periods(1:5),int64))>100000000_int64/int(NOS,int64))then
      if(forced)error stop 'Exact word pruning setup budget exceeded'
      symmetry_engine=0;return
    end if
    valid=symmetry_period_valid(shift_1,L1,NOS).and.symmetry_period_valid(shift_2,L2,NOS) &
      .and.symmetry_period_valid(shift_3,L3,NOS).and.symmetry_period_valid(shift_4,L4,NOS) &
      .and.symmetry_period_valid(shift_5,L5,NOS).and.symmetry_period_valid(shift_6,L6,NOS)
    if(.not.valid)then
      if(forced)error stop 'Exact word pruning requires closing permutations fixing padding 0'
      symmetry_engine=0;return
    end if
    allocate(symmetry_lower(0:NOS,0:5),map(0:NOS),current(0:NOS),stat=istat)
    if(istat/=0)then
      if(allocated(symmetry_lower))deallocate(symmetry_lower)
      if(forced)error stop 'Cannot allocate exact word pruning tables'
      symmetry_engine=0;return
    end if
    symmetry_lower(:,0)=[(i,i=0,NOS)]
    do k=1,5
      select case(k)
      case(1);map=shift_1
      case(2);map=shift_2
      case(3);map=shift_3
      case(4);map=shift_4
      case(5);map=shift_5
      end select
      current=[(i,i=0,NOS)]
      symmetry_lower(:,k)=NOS+1
      do p=1,periods(k)
        current=map(current)
        symmetry_lower(:,k)=min(symmetry_lower(:,k),symmetry_lower(current,k-1))
      end do
    end do
    prefix_count=1_int64
    do k=1,5
      if(prefix_count<8_int64)prefix_count=min(8_int64,prefix_count*int(periods(k),int64))
      symmetry_bound_active(k)=periods(k+1)>1.and.prefix_count>=8_int64.and. &
        maxval(symmetry_lower(1:NOS,k))>1
    end do
    write(*,'(a,i0)')'ED2_SYMMETRY_ENGINE pruned table_bytes=',24*(NOS+1)
    if(allow_index)call prepare_symmetry_index(force_index)
  end subroutine prepare_symmetry_pruning

  logical function symmetry_bound_larger(state,target,dim,level) result(larger)
    integer,intent(in)::dim,level,state(dim),target(dim)
    integer::i,v,largest,bound(dim)
    larger=.false.
    if(dim==0)return
    largest=0
    do i=1,dim
      v=symmetry_lower(state(i),level)
      ! A single component above the target maximum certifies the whole subtree.
      if(v>target(dim))then
        larger=.true.;return
      end if
      bound(i)=v;largest=max(largest,v)
    end do
    if(largest<target(dim))return
    call insertion_sort(bound,dim)
    do i=dim,1,-1
      if(bound(i)>target(i))then
        larger=.true.;return
      else if(bound(i)<target(i))then
        return
      end if
    end do
  end function symmetry_bound_larger

  subroutine add_basis_inverse(shift,period,nsites)
    integer, intent(in) :: nsites, period, shift(0:nsites)
    integer :: site, image, column, cycle_site, cycle_length
    logical :: nonidentity, visited(nsites)
    if(period<1)error stop 'Basis prefilter requires positive symmetry periods'
    if(shift(0)/=0)error stop 'Basis symmetry must preserve padding site 0'
    column = basis_inverse_count + 1
    basis_inverse(:,column) = -1
    basis_inverse(0,column) = 0
    nonidentity = .false.
    do site = 1, nsites
      image = shift(site)
      if(image<1.or.image>nsites)error stop 'Basis symmetry image outside 1..NOS'
      if(basis_inverse(image,column)/=-1)error stop 'Basis symmetry must be a permutation'
      basis_inverse(image,column) = site
      if(image/=site)nonidentity = .true.
    end do
    if(period==1.and.nonidentity)error stop 'A symmetry with period 1 must be identity'
    ! The inverse belongs to the enumerated powers when g**period is the
    ! identity. Check closure in O(NOS) using the permutation's disjoint cycles.
    visited = .false.
    do site = 1, nsites
      if(visited(site))cycle
      cycle_site = site
      cycle_length = 0
      do
        visited(cycle_site) = .true.
        cycle_length = cycle_length + 1
        cycle_site = shift(cycle_site)
        if(cycle_site==site)exit
      end do
      if(mod(period,cycle_length)/=0)error stop 'Basis symmetry period does not close its permutation'
    end do
    if(nonidentity)then
      basis_inverse_count = column
      basis_inverse_periods(column) = period
    end if
  end subroutine add_basis_inverse

  logical function image_is_smaller(n,work,dim,image) result(smaller)
    integer, intent(in) :: dim, n(dim), image(0:)
    integer, intent(inout) :: work(dim)
    integer :: k, largest, limit
    smaller = .false.
    if(dim==0)return
    limit = n(dim)
    largest = 0
    do k = dim, 1, -1
      work(k) = image(n(k))
      ! One entry already larger than the candidate maximum is sufficient
      ! to discard this test image, without gathering or sorting the rest.
      if(work(k)>limit)return
      largest = max(largest,work(k))
    end do
    if(largest<limit)then
      smaller = .true.
      return
    end if
    call insertion_sort(work,dim)
    do k = dim, 1, -1
      if(work(k)<n(k))then
        smaller = .true.
        return
      else if(work(k)>n(k))then
        return
      end if
    end do
  end function image_is_smaller

  subroutine extend_basis_images(nsites)
    integer, intent(in) :: nsites
    integer :: nbase, j, power, k
    integer :: current(0:nsites)
    logical :: duplicate
    nbase = basis_inverse_count
    do j = 1, nbase
      current = basis_inverse(:,j)
      do power = 2, min(8,basis_inverse_periods(j)-1)
        current = basis_inverse(current,j)
        if(all(current==[(k,k=0,nsites)]))cycle
        duplicate = .false.
        do k = 1, basis_inverse_count
          if(all(current==basis_inverse(:,k)))then
            duplicate = .true.
            exit
          end if
        end do
        if(duplicate)cycle
        if(basis_inverse_count==size(basis_inverse,2))return
        basis_inverse_count = basis_inverse_count + 1
        basis_inverse(:,basis_inverse_count) = current
      end do
    end do
  end subroutine extend_basis_images

  subroutine order_basis_images()
    use input_param, only: NOS,NODmax,NODmin
    integer, parameter :: sample_limit=256
    integer :: samples, sample, column, pick, best, score, best_score, keep
    integer(int64) :: rank,raw_dimension,span,denominator,position
    integer :: order(48)
    integer :: n(NODmax), work(NODmax)
    logical :: rejected(sample_limit,48), uncovered(sample_limit), used(48)
    integer, allocatable :: reordered(:,:)
    raw_dimension=raw_basis_dimension()
    if(basis_inverse_count<2.or.raw_dimension<4096_int64)return
    samples=int(min(int(sample_limit,int64),raw_dimension))
    span=raw_dimension-1_int64
    denominator=int(samples-1,int64)
    rejected = .false.
    do sample = 1, samples
      position=int(sample-1,int64)
      ! Split the product so a valid int64 rank cannot overflow while sampling.
      rank=1_int64+(span/denominator)*position+(mod(span,denominator)*position)/denominator
      n = list_fly(rank,NODmax,NODmin,NOS)
      do column = 1, basis_inverse_count
        rejected(sample,column) = image_is_smaller(n,work,NODmax,basis_inverse(:,column))
      end do
    end do
    keep = basis_inverse_count
    if(basis_kernel_mode==3)keep=min(12,keep)
    uncovered = .true.
    used = .false.
    do pick = 1, keep
      best = 0
      best_score = -1
      do column = 1, basis_inverse_count
        if(used(column))cycle
        score = count(rejected(1:samples,column).and.uncovered(1:samples))
        if(score>best_score)then
          best = column
          best_score = score
        end if
      end do
      order(pick) = best
      used(best) = .true.
      uncovered(1:samples) = uncovered(1:samples).and.(.not.rejected(1:samples,best))
    end do
    allocate(reordered(0:NOS,keep))
    do pick = 1, keep
      reordered(:,pick) = basis_inverse(:,order(pick))
    end do
    call move_alloc(reordered,basis_inverse)
    basis_inverse_count = keep
    write(*,'(a,i0,a,i0,a,*(i0,1x))') 'ED2_BASIS_ORDER samples=',samples, &
      ' sample_survivors=',count(uncovered(1:samples)), ' columns=',order(1:keep)
  end subroutine order_basis_images

  subroutine get_cum_ltd_rep_combination(NOS,NODmax,NODmin,m) 
    integer, intent(in) :: NOS, NODmax, NODmin, m(NOS)
    integer :: i, j, dN, istat
    integer(int64) :: table_bytes
    dN = NODmax-NODmin
    table_bytes=counting_table_bytes(NOS,NODmax)
    call get_ltd_rep_combination(NOS,NODmax,m)
    ! The exact table remains live after the temporary DP table is freed.
    call require_memory_budget(checked_offset_add(basis_resident_payload_bytes(),table_bytes, &
      'Basis cumulative counting payload'),'Basis cumulative counting table allocation')
    allocate(cum_ltd_rep_combination(0:NOS+1,0:NODmax),stat=istat)
    call require_allocation(istat,'Basis cumulative counting table')
    cum_ltd_rep_combination(:,:) = 0
    if(NODmin == 0)then
      j = 0
      cum_ltd_rep_combination(:,j) = 1
      do j = 1, NODmax
        do i = 0, NOS+1
          cum_ltd_rep_combination(i,j) = checked_basis_sum(cum_ltd_rep_combination(i,j-1),ltd_rep_combination(i,j))
        end do
      end do
    else
      j = 0
      cum_ltd_rep_combination(:,j) = 1
      do j = 1, NODmax
        if(j <= dN)then
          do i = 0, NOS+1
            cum_ltd_rep_combination(i,j) = checked_basis_sum(cum_ltd_rep_combination(i,j-1),ltd_rep_combination(i,j))
          end do
        else
          do i = 0, NOS+1
            cum_ltd_rep_combination(i,j) = checked_basis_sum( &
              cum_ltd_rep_combination(i,j-1)-ltd_rep_combination(i,j-dN-1),ltd_rep_combination(i,j))
          end do
        end if
      end do      
    end if
    !
  end subroutine get_cum_ltd_rep_combination

  subroutine get_ltd_rep_combination(NOS,NODmax,m) 
    integer, intent(in) :: NOS, NODmax, m(NOS)
    integer :: i, j, istat
    integer(int64) :: table_bytes,planned_bytes
    integer(int64), allocatable :: dp(:,:)
    table_bytes=counting_table_bytes(NOS,NODmax)
    planned_bytes=checked_offset_product(2_int64,table_bytes,'Basis exact and temporary counting tables')
    planned_bytes=checked_offset_add(basis_resident_payload_bytes(),planned_bytes,'Basis initial counting payload')
    call require_memory_budget(planned_bytes,'Basis initial counting table allocation')
    allocate(ltd_rep_combination(0:NOS+1,0:NODmax),stat=istat)
    call require_allocation(istat,'Basis exact counting table')
    allocate(dp(0:NODmax,0:NOS+1),stat=istat)
    call require_allocation(istat,'Basis temporary counting table')
    dp(:,:) = 0
    dp(0,:) = 1
    do i = 1, NOS
      do j = 1, NODmax
        if(j-1-m(i) >= 0)then
          dp(j,i) = checked_basis_sum(dp(j-1,i)-dp(j-1-m(i),i-1),dp(j,i-1))
        else
          dp(j,i) = checked_basis_sum(dp(j-1,i),dp(j,i-1))
        end if
      end do
    end do
    ltd_rep_combination = transpose(dp)
  end subroutine get_ltd_rep_combination

  subroutine checkstate_SQ_32(s,ro,NODmax,NODmin,pk1,pk2,pk3,pk4,pk5,pk6)
    integer(index_int), intent(in) :: s
    integer, intent(in) :: NODmax,NODmin
    real(8), intent(out) :: ro
    real(8), intent(in) :: pk1,pk2,pk3,pk4,pk5,pk6
    call checkstate_SQ_64(int(s,int64),ro,NODmax,NODmin,pk1,pk2,pk3,pk4,pk5,pk6)
  end subroutine checkstate_SQ_32

  subroutine checkstate_SQ_64(s,ro,NODmax,NODmin,pk1,pk2,pk3,pk4,pk5,pk6)
    use input_param, only: NOS
    integer(int64), intent(in) :: s
    integer, intent(in) :: NODmax,NODmin
    real(8), intent(in) :: pk1,pk2,pk3,pk4,pk5,pk6
    real(8), intent(out) :: ro
    integer :: n(NODmax), np(NODmax)
    n = list_fly(s,NODmax,NODmin,NOS)
    call checkstate_occupation_SQ(n,np,ro,NODmax,pk1,pk2,pk3,pk4,pk5,pk6)
  end subroutine checkstate_SQ_64

  subroutine checkstate_occupation_SQ(n,np,ro,NODmax,pk1,pk2,pk3,pk4,pk5,pk6) 
    use input_param, only: L1,L2,L3,L4,L5,L6,NOS,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    integer, intent(in) :: NODmax, n(NODmax)
    integer, intent(inout) :: np(NODmax)
    real(8), intent(in) :: pk1,pk2,pk3,pk4,pk5,pk6
    real(8), intent(out) :: ro
    complex(8) :: coef
    integer :: i1,i2,i3,i4,i5,i6,l,count,inverse_index,largest
    real(8) :: p1, p2, p3, p4, p5
    if(basis_lex_enabled)then
      np=n
      call lex_weight(n,ro)
      return
    end if
    if(.not.symmetry_index_enabled.and..not.any(symmetry_bound_active))then
      call reference_checkstate_occupation_SQ(n,np,ro,NODmax,pk1,pk2,pk3,pk4,pk5,pk6)
      return
    end if
    np = n
    !
    ro = 0.0d0
    count = 0
    coef = (0.0d0,0.0d0)
    !
    ! The original colex-minimum representative cannot have a smaller
    ! image under any group member. Reject on that exact witness alone;
    ! survivors use the original six-loop phase and stabilizer sums.
    if(basis_prefilter_enabled)then
      if(basis_kernel_mode>0)then
        do inverse_index = 1, basis_inverse_count
          if(image_is_smaller(n,np,NODmax,basis_inverse(:,inverse_index)))return
        end do
      else
      do inverse_index = 1, basis_inverse_count
        np = basis_inverse(n,inverse_index)
        call insertion_sort(np,NODmax)
        do l = NODmax, 1, -1
          if(np(l)<n(l))then
            return
          else if(np(l)>n(l))then
            exit
          end if
        end do
      end do
      end if
      np = n
    end if
    if(symmetry_index_enabled.and.NODmax>0)then
      call indexed_checkstate_SQ(n,ro,NODmax,pk1,pk2,pk3,pk4,pk5,pk6)
      return
    end if
    do i6 = 1, L6
      np(:) = shift_6(np(:))
    if(symmetry_engine>0.and.symmetry_bound_active(5))then
      if(symmetry_bound_larger(np,n,NODmax,5))cycle
    end if
      p5 = pk6 * dble(i6)
      do i5 = 1, L5
        np(:) = shift_5(np(:))
      if(symmetry_engine>0.and.symmetry_bound_active(4))then
        if(symmetry_bound_larger(np,n,NODmax,4))cycle
      end if
        p4 = pk5 * dble(i5) + p5
        do i4 = 1, L4
          np(:) = shift_4(np(:))
        if(symmetry_engine>0.and.symmetry_bound_active(3))then
          if(symmetry_bound_larger(np,n,NODmax,3))cycle
        end if
          p3 = pk4 * dble(i4) + p4
          do i3 = 1, L3
            np(:) = shift_3(np(:))
          if(symmetry_engine>0.and.symmetry_bound_active(2))then
            if(symmetry_bound_larger(np,n,NODmax,2))cycle
          end if
            p2 = pk3 * dble(i3) + p3
            do i2 = 1, L2
              np(:) = shift_2(np(:))
            if(symmetry_engine>0.and.symmetry_bound_active(1))then
              if(symmetry_bound_larger(np,n,NODmax,1))cycle
            end if
              p1 = pk2 * dble(i2) + p2
              do i1 = 1, L1
                if(basis_kernel_mode>0.and.NODmax>0)then
                  largest=0
                  do l=1,NODmax
                    np(l)=shift_1(np(l))
                    largest=max(largest,np(l))
                  end do
                  ! Only the multiset matters. Sorting is postponed while
                  ! the maximum proves this image is larger than n.
                  if(largest>n(NODmax))cycle
                  if(largest<n(NODmax))return
                else
                  np(:) = shift_1(np(:))
                end if
                call insertion_sort(np,NODmax)
                !
                do l = NODmax, 1, -1
                  if(np(l) < n(l))then
                    return
                  else if(np(l) > n(l))then
                    exit
                  end if
                end do
                if(l==0)then
                  coef = coef + exp( (0.0d0,-1.0d0) * ( pk1 * dble(i1) + p1) )
                  count = count + 1
                end if
                !
              end do
            end do
          end do
        end do
      end do
    end do
    !
    ro = (abs(coef)**2) *dble(L1*L2*L3*L4*L5*L6)/dble(count)
    !NOS/count='Ra', where, T^{Ra}|s>=|s>, and  ro='Na', see the eq. (118) in the Sandvik ref.
  end subroutine checkstate_occupation_SQ


  pure subroutine insertion_sort(a,NODmax)  
    integer, intent(in) :: NODmax
    integer, intent(inout) :: a(NODmax)
    integer :: temp, i, j
    do i = 2, NODmax
      j = i - 1
      temp = a(i)
      do while (a(j)>temp) 
        a(j+1) = a(j)
        j = j - 1
        if(j==0) exit
      end do
      a(j+1) = temp
    end do
  end subroutine insertion_sort

  integer(int64) function inv_list(ni,NODmax)
    integer, intent(in) :: NODmax
    integer, intent(in) :: ni(NODmax)     
    integer :: i, j
    do i = 1, NODmax
      if(ni(i)>0) exit
    end do
    inv_list = 1_int64
    if(i < NODmax+1) then
      do j = i, NODmax
        inv_list = checked_basis_sum(inv_list,cum_ltd_rep_combination(ni(j)-1,j))
      end do
    end if
  end function inv_list

  recursive subroutine qsort_w_order(a, o, first, last) 
    integer(int64) :: a(*),x,t8
    integer :: o(*),first,last,i,j
    integer :: t
    if(first>=last)return
    x = a( first + (last-first) / 2 )
    i = first
    j = last
    do
      do while (a(i) < x)
        i=i+1
      end do
      do while (x < a(j))
        j=j-1
      end do
      if (i >= j) exit
      t8 = a(i);  a(i) = a(j);  a(j) = t8
      t  = o(i);  o(i) = o(j);  o(j) = t
      i=i+1
      j=j-1
    end do
    if (first < i - 1) call qsort_w_order(a, o, first, i - 1)
    if (j + 1 < last)  call qsort_w_order(a, o, j + 1, last)
  end subroutine qsort_w_order

  logical function basis_build_two_pass() result(enabled)
    character(len=32) :: option
    integer :: status
    call get_environment_variable('ED2_BASIS_BUILD',option,status=status)
    if(status==1)then
      option='retained'
    else if(status/=0)then
      error stop 'Cannot read ED2_BASIS_BUILD; use retained or two_pass'
    end if
    select case(trim(adjustl(option)))
    case('retained'); enabled=.false.
    case('two_pass'); enabled=.true.
    case default; error stop 'ED2_BASIS_BUILD must be retained or two_pass'
    end select
    write(*,'(a,a)')'ED2_BASIS_BUILD ',trim(adjustl(option))
  end function basis_build_two_pass

  ! This partition arithmetic also works when total is INT64_MAX.  In
  ! particular, neither total+nparts-1 nor total*part is evaluated.
  subroutine basis_partition_bounds(total,nparts,part,first,last)
    integer(int64), intent(in) :: total
    integer, intent(in) :: nparts,part
    integer(int64), intent(out) :: first,last
    integer(int64) :: width,extra,p
    if(total<1_int64.or.nparts<1)error stop 'Invalid basis partition dimensions'
    if(int(nparts,int64)>total.or.part<1.or.part>nparts)error stop 'Invalid basis partition index'
    width=total/int(nparts,int64)
    extra=mod(total,int(nparts,int64))
    p=int(part-1,int64)
    first=p*width+min(p,extra)+1_int64
    last=(first-1_int64)+width
    if(int(part,int64)<=extra)last=last+1_int64
  end subroutine basis_partition_bounds

  function basis_resident_payload_bytes(include_vectors) result(bytes)
    use input_param, only: resident_input_payload_bytes
    logical, optional, intent(in) :: include_vectors
    integer(int64) :: bytes
    logical :: with_vectors
    with_vectors=.false.
    if(present(include_vectors))with_vectors=include_vectors
    bytes=resident_input_payload_bytes(with_vectors)
    if(allocated(cum_ltd_rep_combination))bytes=checked_offset_add(bytes, &
      checked_offset_product(8_int64,size(cum_ltd_rep_combination,kind=int64),'Basis counting table'), &
      'Resident basis table payload')
    if(allocated(ltd_rep_combination))bytes=checked_offset_add(bytes, &
      checked_offset_product(8_int64,size(ltd_rep_combination,kind=int64),'Basis exact counting table'), &
      'Resident basis table payload')
    if(allocated(basis_inverse))bytes=checked_offset_add(bytes, &
      checked_offset_product(4_int64,size(basis_inverse,kind=int64),'Basis inverse maps'),'Resident basis table payload')
    if(allocated(basis_stream_caps))bytes=checked_offset_add(bytes, &
      checked_offset_product(4_int64,size(basis_stream_caps,kind=int64),'Basis capacities'),'Resident basis table payload')
    if(allocated(basis_next_site))bytes=checked_offset_add(bytes, &
      checked_offset_product(4_int64,size(basis_next_site,kind=int64),'Basis successor table'),'Resident basis table payload')
    if(allocated(basis_lowest_occupation))bytes=checked_offset_add(bytes, &
      checked_offset_product(4_int64,size(basis_lowest_occupation,kind=int64),'Basis initial state'),'Resident basis table payload')
    if(allocated(symmetry_lower))bytes=checked_offset_add(bytes, &
      checked_offset_product(4_int64,size(symmetry_lower,kind=int64),'Symmetry lower bounds'),'Resident basis table payload')
    if(allocated(symmetry_maps))bytes=checked_offset_add(bytes, &
      checked_offset_product(4_int64,size(symmetry_maps,kind=int64),'Symmetry maps'),'Resident basis table payload')
    if(allocated(symmetry_word_ell))bytes=checked_offset_add(bytes, &
      checked_offset_product(4_int64,size(symmetry_word_ell,kind=int64),'Symmetry words'),'Resident basis table payload')
    if(allocated(symmetry_masks))bytes=checked_offset_add(bytes, &
      checked_offset_product(8_int64,size(symmetry_masks,kind=int64),'Symmetry masks'),'Resident basis table payload')
  end function basis_resident_payload_bytes

  subroutine basis_storage_guard(dimension,metadata_bytes)
    use input_param, only: NODmax
    use omp_lib, only: omp_get_max_threads
    integer(int64), intent(in) :: dimension,metadata_bytes
    integer(int64) :: bytes,worker_bytes
    bytes=checked_offset_product(16_int64,dimension,'Basis final payload')
    bytes=checked_offset_add(bytes,metadata_bytes,'Basis metadata payload')
    bytes=checked_offset_add(bytes,basis_resident_payload_bytes(),'Basis resident input and table payload')
    worker_bytes=checked_offset_product(8_int64,int(NODmax,int64),'Basis worker occupations')
    worker_bytes=checked_offset_product(worker_bytes,int(omp_get_max_threads(),int64),'Basis worker payload')
    bytes=checked_offset_add(bytes,worker_bytes,'Basis construction payload')
    ! This is a major-array payload check, not an RSS prediction.  The user's
    ! reserve must cover compiler temporaries, runtime stacks, caller-owned
    ! solver vectors and allocator overhead outside this accounted payload.
    call require_memory_budget(bytes,'Basis construction major-array payload')
    write(*,'(a,i0)')'ED2_BASIS_MAJOR_PAYLOAD_BYTES ',bytes
  end subroutine basis_storage_guard

  ! Generate the same candidate classes as the retained builder.  The colex
  ! route visits every raw rank.  The lex route preserves the certified
  ! point-orbit anchor classes, including the separate vacuum class.
  subroutine basis_two_pass_tables(anchor,raw_dimension,caps,dp,next_site,lowest,count,workspace_bytes)
    use input_param, only: NOS,NODmin,NODmax,local_NODmax
    integer, intent(in) :: anchor
    integer(int64), intent(in) :: raw_dimension,workspace_bytes
    integer, allocatable, intent(out) :: caps(:),next_site(:),lowest(:)
    integer(int64), allocatable, intent(out) :: dp(:,:)
    integer(int64), intent(out) :: count
    integer :: site,status
    integer(int64) :: limit
    count=0_int64
    if(.not.basis_lex_enabled.or.anchor==0)then
      allocate(caps(0:0),dp(-1:0,0:0),next_site(0:0),lowest(0),stat=status)
      if(status/=0)error stop 'Basis two-pass placeholder allocation failed'
      caps=0; dp=0_int64; next_site=0
      if(.not.basis_lex_enabled)then
        count=raw_dimension
      else if(NODmin==0)then
        count=1_int64
      end if
      return
    end if
    allocate(caps(0:NOS),stat=status)
    if(status/=0)error stop 'Basis two-pass local-capacity allocation failed'
    if(NODmax==0.or.lex_orbit_min(anchor)/=anchor.or.local_NODmax(anchor)==0)return
    caps(0)=NODmax-NODmin
    do site=1,NOS
      caps(site)=0
      if(lex_orbit_min(site)>=anchor)caps(site)=local_NODmax(site)
    end do
    caps(anchor)=caps(anchor)-1
    limit=raw_dimension
    if(limit<huge(limit))limit=limit+1_int64
    call lex_candidate_tables(caps,NODmax-1,limit,dp,next_site,lowest,workspace_bytes)
    count=dp(NOS,NODmax-1)
    if(count>raw_dimension)error stop 'Lex anchor class exceeds the raw dimension'
  end subroutine basis_two_pass_tables

  subroutine basis_two_pass_scan(anchor,first,last,caps,dp,next_site,lowest,fill,base,expected,accepted)
    use input_param, only: NOS,NODmin,NODmax,rk1,rk2,rk3,rk4,rk5,rk6,list_s,list_r
    integer, intent(in) :: anchor,caps(0:),next_site(0:),lowest(:)
    integer(int64), intent(in) :: first,last,dp(-1:,0:),base,expected
    logical, intent(in) :: fill
    integer(int64), intent(out) :: accepted
    integer, allocatable :: n(:),work(:)
    integer :: k,insert_position,status,number
    integer(int64) :: ordinal,rank
    real(8) :: weight
    logical :: advanced
    number=NODmax
    if(basis_lex_enabled.and.anchor>0)number=NODmax-1
    allocate(n(NODmax),work(number),stat=status)
    if(status/=0)error stop 'Basis two-pass worker allocation failed'
    if(.not.basis_lex_enabled)then
      n=list_fly(first,NODmax,NODmin,NOS)
    else if(anchor==0)then
      n=0
    else
      call lex_candidate_unrank(first,caps,number,dp,work)
    end if
    accepted=0_int64
    ordinal=first
    do
      if(.not.basis_lex_enabled)then
        call checkstate_occupation_SQ(n,work,weight,NODmax,rk1,rk2,rk3,rk4,rk5,rk6)
      else
        if(anchor>0)then
          insert_position=1
          do k=1,number
            if(work(k)>anchor)exit
            insert_position=insert_position+1
          end do
          if(insert_position>1)n(1:insert_position-1)=work(1:insert_position-1)
          n(insert_position)=anchor
          if(insert_position<=number)n(insert_position+1:NODmax)=work(insert_position:number)
        end if
        call lex_weight(n,weight)
      end if
      if(weight>1.0d-15)then
        if(accepted==int(huge(0_index_int),int64)) &
          error stop 'Reduced basis exceeds the supported LP64 index range during count pass'
        accepted=accepted+1_int64
        if(fill)then
          if(accepted>expected)error stop 'Basis count/fill representative count mismatch'
          rank=ordinal
          if(basis_lex_enabled)rank=inv_list(n,NODmax)
          list_s(base+accepted)=rank
          list_r(base+accepted)=sqrt(weight)
        end if
      end if
      if(ordinal==last)exit
      if(.not.basis_lex_enabled)then
        call advance_basis_occupation(n,NODmax,advanced)
      else
        call lex_candidate_next(work,number,caps,next_site,lowest,advanced)
      end if
      if(.not.advanced)error stop 'Basis two-pass successor ended before the partition boundary'
      ordinal=ordinal+1_int64
    end do
  end subroutine basis_two_pass_scan

  subroutine allocate_lists_two_pass()
    use input_param, only: NOS,NODmax,THS,list_s,list_r
    use omp_lib
    integer, parameter :: maximum_count_slots=1048576
    integer :: anchor,last_anchor,max_parts,nparts,part,status,dimension32
    integer(int64) :: raw_dimension,total,candidates,count,first,last,accepted,base,metadata_bytes,i
    integer(int64) :: candidate_bytes,max_candidate_bytes
    integer(int64), allocatable :: counts(:,:),class_dimensions(:),starts(:),dp(:,:)
    integer, allocatable :: caps(:),next_site(:),lowest(:)
    real(8) :: started
    started=omp_get_wtime()
    raw_dimension=raw_basis_dimension()
    if(raw_dimension<1_int64)error stop 'Representative construction requires a nonempty space'
    ! The certified identity route already writes exact final arrays directly.
    if(basis_lex_enabled.and.lex_group_order==1_int64)then
      dimension32=checked_index(raw_dimension,'Reduced identity basis dimension')
      call basis_storage_guard(raw_dimension,0_int64)
      call allocate_lists_omp_SQ_lex()
      return
    end if
    last_anchor=0
    if(basis_lex_enabled)then
      last_anchor=NOS
      if(int(NOS,int64)+1_int64>int(maximum_count_slots,int64)) &
        error stop 'Too many lex anchor classes for the bounded two-pass metadata'
    else
      call prepare_basis_prefilter()
      call prepare_basis_streaming()
    end if
    max_parts=int(min(4096_int64,max(1_int64,8_int64*int(omp_get_max_threads(),int64))))
    max_parts=min(max_parts,(maximum_count_slots-(last_anchor+1))/(last_anchor+2))
    if(max_parts<1)error stop 'Too many basis classes for the 8 MiB two-pass metadata bound'
    metadata_bytes=8_int64*(int(max_parts,int64)*int(last_anchor+1,int64)+ &
      int(last_anchor+1,int64)+int(max_parts,int64))
    call require_memory_budget(metadata_bytes,'Basis two-pass metadata payload')
    allocate(counts(max_parts,0:last_anchor),class_dimensions(0:last_anchor),starts(max_parts),stat=status)
    if(status/=0)error stop 'Basis two-pass count metadata allocation failed'
    counts=0_int64; class_dimensions=0_int64
    total=0_int64; candidates=0_int64; max_candidate_bytes=0_int64
    do anchor=0,last_anchor
      call basis_two_pass_tables(anchor,raw_dimension,caps,dp,next_site,lowest,count,metadata_bytes)
      candidate_bytes=0_int64
      if(allocated(caps))candidate_bytes=checked_offset_add(candidate_bytes, &
        checked_offset_product(4_int64,size(caps,kind=int64),'Basis candidate capacities'),'Basis candidate tables')
      if(allocated(dp))candidate_bytes=checked_offset_add(candidate_bytes, &
        checked_offset_product(8_int64,size(dp,kind=int64),'Basis candidate counts'),'Basis candidate tables')
      if(allocated(next_site))candidate_bytes=checked_offset_add(candidate_bytes, &
        checked_offset_product(4_int64,size(next_site,kind=int64),'Basis candidate successors'),'Basis candidate tables')
      if(allocated(lowest))candidate_bytes=checked_offset_add(candidate_bytes, &
        checked_offset_product(4_int64,size(lowest,kind=int64),'Basis candidate minimum'),'Basis candidate tables')
      max_candidate_bytes=max(max_candidate_bytes,candidate_bytes)
      class_dimensions(anchor)=count
      if(count>raw_dimension-candidates)error stop 'Basis two-pass candidate classes overlap'
      candidates=candidates+count
      if(count>0_int64)then
        nparts=int(min(int(max_parts,int64),count))
        !$omp parallel do schedule(dynamic,1) private(part,first,last,accepted,dimension32)
        do part=1,nparts
          call basis_partition_bounds(count,nparts,part,first,last)
          call basis_two_pass_scan(anchor,first,last,caps,dp,next_site,lowest,.false.,0_int64,0_int64,accepted)
          counts(part,anchor)=accepted
          !$omp critical(ed2_basis_count)
          total=checked_basis_sum(total,accepted)
          dimension32=checked_index(total,'Reduced basis dimension during count pass')
          !$omp end critical(ed2_basis_count)
        end do
        !$omp end parallel do
      end if
      if(allocated(caps))deallocate(caps)
      if(allocated(dp))deallocate(dp)
      if(allocated(next_site))deallocate(next_site)
      if(allocated(lowest))deallocate(lowest)
    end do
    if(total==0_int64)error stop 'THS = 0: the requested symmetry sector is empty'
    THS=checked_index(total,'Reduced basis dimension')
    call basis_storage_guard(total,checked_offset_add(metadata_bytes,max_candidate_bytes,'Basis workspace payload'))
    allocate(list_s(THS),list_r(THS),stat=status)
    if(status/=0)error stop 'Basis two-pass final allocation failed'
    base=0_int64
    do anchor=0,last_anchor
      count=class_dimensions(anchor)
      if(count==0_int64)cycle
      call basis_two_pass_tables(anchor,raw_dimension,caps,dp,next_site,lowest,accepted,metadata_bytes)
      if(accepted/=count)error stop 'Basis two-pass candidate count changed between passes'
      nparts=int(min(int(max_parts,int64),count))
      do part=1,nparts
        starts(part)=base
        base=checked_basis_sum(base,counts(part,anchor))
      end do
      if(base>total)error stop 'Basis two-pass fill offsets exceed the counted dimension'
      !$omp parallel do schedule(dynamic,1) private(part,first,last,accepted)
      do part=1,nparts
        call basis_partition_bounds(count,nparts,part,first,last)
        call basis_two_pass_scan(anchor,first,last,caps,dp,next_site,lowest,.true., &
          starts(part),counts(part,anchor),accepted)
        if(accepted/=counts(part,anchor))error stop 'Basis count/fill representative count mismatch'
      end do
      !$omp end parallel do
      deallocate(caps,dp,next_site,lowest)
    end do
    if(base/=total)error stop 'Basis two-pass fill did not cover the counted dimension'
    if(basis_lex_enabled.and.total>1_int64)call sort_basis_pairs(list_s,list_r,1_int64,total)
    do i=2_int64,total
      if(list_s(i)<=list_s(i-1_int64))error stop 'Basis two-pass ranks must be distinct and increasing'
    end do
    write(*,'(a)')'ED2_BASIS_ENGINE mode=two_pass'
    write(*,'(a,i0)')'ED2_BASIS_COUNT_METADATA_BYTES ',metadata_bytes
    write(*,'(a,i0)')'ED2_BASIS_CANDIDATE_TABLE_BYTES ',max_candidate_bytes
    write(*,'(a,i0)')'ED2_BASIS_CANDIDATES_PER_PASS ',candidates
    if(basis_lex_enabled)then
      write(*,'(a,i0)')'ED2_LEX_CANDIDATES ',candidates
      write(*,'(a,i0,a,i0,a,i0)')'ED2_LEX_CANDIDATE_COUNTS raw=',raw_dimension, &
        ' anchored=',candidates,' representatives=',total
      write(*,'(a,es24.15)')'ED2_LEX_ENUM_SECONDS ',omp_get_wtime()-started
    end if
  end subroutine allocate_lists_two_pass

  recursive subroutine sort_basis_pairs(ranks,weights,first,last)
    integer(int64), intent(inout) :: ranks(:)
    real(8), intent(inout) :: weights(:)
    integer(int64), intent(in) :: first,last
    integer(int64) :: left,right,pivot,rank
    real(8) :: weight
    if(first>=last)return
    pivot=ranks(first+(last-first)/2_int64)
    left=first; right=last
    do
      do while(ranks(left)<pivot)
        left=left+1_int64
      end do
      do while(pivot<ranks(right))
        right=right-1_int64
      end do
      if(left>=right)exit
      rank=ranks(left); ranks(left)=ranks(right); ranks(right)=rank
      weight=weights(left); weights(left)=weights(right); weights(right)=weight
      left=left+1_int64; right=right-1_int64
    end do
    if(first<left-1_int64)call sort_basis_pairs(ranks,weights,first,left-1_int64)
    if(right+1_int64<last)call sort_basis_pairs(ranks,weights,right+1_int64,last)
  end subroutine sort_basis_pairs

  subroutine allocate_lists_omp_SQ
    use input_param, only: list_s,list_r
    character(len=32) :: engine
    integer :: option_status
    logical :: two_pass
    if(allocated(list_s).or.allocated(list_r)) &
      error stop 'Deallocate the existing basis before constructing another basis'
    two_pass=basis_build_two_pass()
    call prepare_representative_convention()
    if(two_pass)then
      call allocate_lists_two_pass()
      return
    end if
    if(basis_lex_enabled)then
      call allocate_lists_omp_SQ_lex()
      return
    end if
    engine = 'stream'
    call get_environment_variable('ED2_BASIS_ENGINE',engine,status=option_status)
    if(option_status==1)then
      engine = 'stream'
    else if(option_status/=0)then
      error stop 'Cannot read ED2_BASIS_ENGINE; use legacy or stream'
    end if
    select case(trim(adjustl(engine)))
    case('legacy')
      write(*,'(a)') 'ED2_BASIS_ENGINE mode=legacy'
      call allocate_lists_omp_SQ_legacy
    case('stream')
      call allocate_lists_omp_SQ_stream
    case default
      error stop 'ED2_BASIS_ENGINE must be legacy or stream'
    end select
  end subroutine allocate_lists_omp_SQ

  subroutine allocate_lists_omp_SQ_legacy 
    use input_param, only: NODmax,NODmin,rk1,rk2,rk3,rk4,rk5,rk6,THS,NOS,list_s,list_r,&
      L1,L2,L3,L4,L5,L6
    use omp_lib
    use iso_fortran_env, only: int64
    integer :: dim,a,j,period,new_capacity,alloc_status
    integer(int64) :: estimated_capacity,raw_dimension,max_representatives,i
    real(8) :: r
    integer :: num = 1
    real(8), allocatable :: tmp_list_r(:)
    integer, allocatable :: order(:)
    real(8), allocatable :: tmp_list_r_pre(:)
    integer(int64), allocatable :: list_s_pre(:),grown_s(:)
    real(8), allocatable :: grown_r(:)
    raw_dimension=raw_basis_dimension()
    max_representatives=int(huge(0_index_int),int64)
    call prepare_basis_prefilter()
    num = omp_get_max_threads()
    write(*,*) "********************"
    write(*,*) "max_threads", num
    write(*,*) "********************"
    !
    if(raw_dimension<1_int64)error stop 'Representative construction requires a nonempty space'
    ! The group-size estimate is only an initial capacity: stabilizers and
    ! dependent generators can leave many more representatives than it predicts.
    ! Divide sequentially in int64 to avoid overflowing an intermediate product.
    if(raw_dimension>huge(raw_dimension)/2_int64)then
      estimated_capacity=huge(raw_dimension)
    else
      estimated_capacity=2_int64*raw_dimension
    end if
    do j=1,6
      select case(j)
      case(1); period=L1
      case(2); period=L2
      case(3); period=L3
      case(4); period=L4
      case(5); period=L5
      case(6); period=L6
      end select
      if(period<1)error stop 'Symmetry periods must be positive'
      estimated_capacity=estimated_capacity/int(period,int64)
    end do
    dim=checked_index(min(raw_dimension,max_representatives,max(estimated_capacity,10000_int64)), &
      'Initial representative capacity')
    allocate(list_s_pre(dim),tmp_list_r_pre(dim),stat=alloc_status)
    if(alloc_status/=0)error stop 'Representative workspace allocation failed'
    write(*,'(" ### Count # of representative states. ")')
    a = 0
    !$omp parallel
    !$omp do private(j,i,r)
    do j = 1, num
      i=int(j,int64)
      do while(i<=raw_dimension)
        call checkstate_SQ(i,r,NODmax,NODmin,rk1,rk2,rk3,rk4,rk5,rk6)
        if(r>1.0d-15) then
          !$omp critical
          ! All accesses to these temporary arrays occur under this lock;
          ! readers below run only after the parallel-region barrier.
          if(a==dim)then
            new_capacity=checked_index(min(raw_dimension,max_representatives,2_int64*int(dim,int64)), &
              'Representative capacity')
            if(new_capacity<=dim)error stop 'Reduced basis exceeds the supported LP64 index range'
            allocate(grown_s(new_capacity),grown_r(new_capacity),stat=alloc_status)
            if(alloc_status/=0)error stop 'Representative workspace growth failed'
            grown_s(1:a)=list_s_pre(1:a)
            grown_r(1:a)=tmp_list_r_pre(1:a)
            call move_alloc(grown_s,list_s_pre)
            call move_alloc(grown_r,tmp_list_r_pre)
            dim=new_capacity
          end if
          a = a + 1
          list_s_pre(a) = i
          tmp_list_r_pre(a) = r
          !$omp end critical
        end if
        ! Do not increment an int64 ordinal beyond its representable range.
        if(raw_dimension-i<int(num,int64))exit
        i=i+int(num,int64)
      end do
    end do
    !$omp end do
    !$omp end parallel

    ! !$omp parallel
    ! !$omp do private(j,i,r)
    ! do j = 1, num
    !   do i = j, THS, num
    !     call checkstate_SQ(i,r,NODmax,NODmin,rk1,rk2,rk3,rk4,rk5,rk6)
    !     if(r>1.0d-15) then
    !       !$omp atomic
    !       a = a + 1
    !     end if
    !   end do
    ! end do
    ! !$omp end do
    ! !$omp end parallel

    if(a==0)error stop 'THS = 0: the requested symmetry sector is empty'

    !
    write(*,'(" ### Allocate work arrays for lists. ")')
    allocate(list_s(a),tmp_list_r(a))
    !
    write(*,'(" ### Store representative states. ")')
    ! a = 0
    ! !$omp parallel
    ! !$omp do private(j,i,r)
    ! do j = 1, num
    !   do i = j, THS, num
    !     call checkstate_SQ(i,r,NODmax,NODmin,rk1,rk2,rk3,rk4,rk5,rk6) 
    !     if(r>1.0d-15) then
    !       !$omp critical
    !       a = a + 1
    !       list_s(a) = i
    !       tmp_list_r(a) = r
    !       !$omp end critical
    !     end if
    !   end do
    ! end do
    ! !$omp end do
    ! !$omp end parallel

    !$omp parallel do
    do i = 1, a
       list_s(i) = list_s_pre(i)
       tmp_list_r(i) = tmp_list_r_pre(i)
    end do
    !
    deallocate(list_s_pre,tmp_list_r_pre)    
    !
    write(*,'(" ### Allocate arrays for lists. ")')
    THS = a
    allocate(order(THS),list_r(THS))
    !
    write(*,'(" ### Store reordered lists. ")')
    !$omp parallel do
    do i = 1, THS
      order(i) = int(i,index_int)
    end do
    call qsort_w_order(list_s, order, 1, THS)
    !$omp parallel do
    do i = 1, THS
      list_r(i) = sqrt( tmp_list_r(order(i)) )
    end do
    !
    return
  end subroutine allocate_lists_omp_SQ_legacy

  subroutine prepare_basis_streaming()
    use input_param, only: NOS,NODmax,NODmin,local_NODmax
    integer :: site, next_active, used, take
    if(NOS<1.or.NODmin<0.or.NODmax<NODmin)error stop 'Invalid basis occupation bounds'
    if(.not.allocated(local_NODmax))error stop 'Local spin capacities are absent'
    if(size(local_NODmax)/=NOS)error stop 'Local spin capacity extent differs from NOS'
    if(any(local_NODmax<0))error stop 'Local spin capacities must be nonnegative'
    if(allocated(basis_stream_caps))deallocate(basis_stream_caps)
    if(allocated(basis_next_site))deallocate(basis_next_site)
    if(allocated(basis_lowest_occupation))deallocate(basis_lowest_occupation)
    allocate(basis_stream_caps(0:NOS),basis_next_site(0:NOS),basis_lowest_occupation(NODmax))
    ! A zero token is the existing padding representation. Its capacity enforces
    ! the lower number cutoff; positive-site caps enforce arbitrary local spin.
    basis_stream_caps(0) = NODmax-NODmin
    basis_stream_caps(1:NOS) = local_NODmax
    next_active = 0
    do site=NOS,0,-1
      basis_next_site(site)=next_active
      if(basis_stream_caps(site)>0)next_active=site
    end do
    used=0
    do site=0,NOS
      take=min(basis_stream_caps(site),NODmax-used)
      if(take>0)basis_lowest_occupation(used+1:used+take)=site
      used=used+take
      if(used==NODmax)exit
    end do
    if(used/=NODmax)error stop 'Occupation bounds define an empty raw space'
  end subroutine prepare_basis_streaming

  subroutine advance_basis_occupation(n,number,advanced)
    integer, intent(in) :: number
    integer, intent(inout) :: n(number)
    logical, intent(out) :: advanced
    integer :: position, candidate, suffix_count, k
    ! Colexicographic successor of a bounded multiset. The right suffix is
    ! held fixed; the first incrementable left position advances, and all
    ! earlier positions reset to the globally smallest feasible prefix.
    advanced=.false.
    do position=1,number
      candidate=basis_next_site(n(position))
      if(candidate==0)cycle
      if(position<number)then
        if(candidate>n(position+1))cycle
      end if
      suffix_count=0
      do k=position+1,number
        if(n(k)/=candidate)exit
        suffix_count=suffix_count+1
      end do
      if(suffix_count>=basis_stream_caps(candidate))cycle
      n(position)=candidate
      if(position>1)n(1:position-1)=basis_lowest_occupation(1:position-1)
      advanced=.true.
      return
    end do
  end subroutine advance_basis_occupation

  subroutine allocate_lists_omp_SQ_stream
    use input_param, only: NODmax,NODmin,rk1,rk2,rk3,rk4,rk5,rk6,THS,NOS,list_s,list_r
    use omp_lib
    integer :: chunk_size,nchunks,c,k,used,capacity,new_capacity
    integer :: option_status,read_status,allocation_status,a
    integer(int64) :: total,raw_dimension,first,last,i,requested_chunks
    integer, allocatable :: n(:),np(:),offset(:)
    integer(int64), allocatable :: buffer_rank(:),grown_rank(:)
    real(8), allocatable :: buffer_weight(:),grown_weight(:)
    real(8) :: weight
    logical :: advanced
    character(len=32) :: option
    type(basis_chunk_store), allocatable :: chunks(:)
    raw_dimension=raw_basis_dimension()
    if(raw_dimension<1_int64)error stop 'Representative construction requires a nonempty space'
    ! At most 16384 candidates per chunk, with several chunks per requested
    ! worker for smaller spaces. The worksharing loop remains correct when
    ! the actual OpenMP team is smaller than omp_get_max_threads().
    total=max(1_int64,8_int64*int(omp_get_max_threads(),int64))
    chunk_size=int(min(16384_int64,1_int64+(raw_dimension-1_int64)/total))
    call get_environment_variable('ED2_BASIS_CHUNK',option,status=option_status)
    if(option_status==0)then
      read(option,*,iostat=read_status)chunk_size
      if(read_status/=0)error stop 'ED2_BASIS_CHUNK must be a positive integer'
    else if(option_status/=1)then
      error stop 'Cannot read ED2_BASIS_CHUNK'
    end if
    if(chunk_size<1)error stop 'ED2_BASIS_CHUNK must be a positive integer'
    chunk_size=int(min(int(chunk_size,int64),raw_dimension))
    requested_chunks=1_int64+(raw_dimension-1_int64)/int(chunk_size,int64)
    ! A tiny explicit chunk in a huge raw space would otherwise allocate an
    ! excessive number of allocatable-array descriptors before any work starts.
    if(requested_chunks>1048576_int64)error stop 'Too many basis chunks: increase ED2_BASIS_CHUNK'
    nchunks=int(requested_chunks)
    call prepare_basis_prefilter()
    call prepare_basis_streaming()
    write(*,'(a,i0,a,i0)') 'ED2_BASIS_ENGINE mode=stream chunk=',chunk_size,' chunks=',nchunks
    write(*,*) 'max_threads',omp_get_max_threads()
    allocate(chunks(nchunks),offset(0:nchunks),stat=allocation_status)
    if(allocation_status/=0)error stop 'Basis chunk metadata allocation failed'
    !$omp parallel private(n,np,buffer_rank,buffer_weight,grown_rank,grown_weight, &
    !$omp c,first,last,i,k,used,capacity,new_capacity,weight,advanced,allocation_status)
    capacity=min(256,chunk_size)
    allocate(n(NODmax),np(NODmax),buffer_rank(capacity),buffer_weight(capacity),stat=allocation_status)
    if(allocation_status/=0)error stop 'Basis thread workspace allocation failed'
    !$omp do schedule(dynamic,1)
    do c=1,nchunks
      first=int(c-1,int64)*int(chunk_size,int64)+1_int64
      last=first+min(int(chunk_size-1,int64),raw_dimension-first)
      n=list_fly(first,NODmax,NODmin,NOS)
      used=0
      i=first
      do
        call checkstate_occupation_SQ(n,np,weight,NODmax,rk1,rk2,rk3,rk4,rk5,rk6)
        if(weight>1.0d-15)then
          if(used==capacity)then
            new_capacity=int(min(int(chunk_size,int64),2_int64*int(capacity,int64)))
            if(new_capacity<=capacity)error stop 'Basis thread buffer exceeds chunk capacity'
            allocate(grown_rank(new_capacity),grown_weight(new_capacity),stat=allocation_status)
            if(allocation_status/=0)error stop 'Basis thread buffer growth failed'
            grown_rank(1:used)=buffer_rank(1:used)
            grown_weight(1:used)=buffer_weight(1:used)
            call move_alloc(grown_rank,buffer_rank)
            call move_alloc(grown_weight,buffer_weight)
            capacity=new_capacity
          end if
          used=used+1
          buffer_rank(used)=i
          buffer_weight(used)=weight
        end if
        if(i==last)exit
        call advance_basis_occupation(n,NODmax,advanced)
        if(.not.advanced)error stop 'Occupation successor ended before the declared raw dimension'
        i=i+1_int64
      end do
      chunks(c)%count=used
      if(used>0)then
        allocate(chunks(c)%rank(used),chunks(c)%weight(used),stat=allocation_status)
        if(allocation_status/=0)error stop 'Basis retained chunk allocation failed'
        chunks(c)%rank=buffer_rank(1:used)
        chunks(c)%weight=buffer_weight(1:used)
      end if
    end do
    !$omp end do
    deallocate(n,np,buffer_rank,buffer_weight)
    !$omp end parallel
    total=0_int64
    offset(0)=0
    do c=1,nchunks
      total=checked_basis_sum(total,int(chunks(c)%count,int64))
      if(total>raw_dimension)error stop 'Representative count exceeds the raw basis'
      offset(c)=checked_index(total,'Reduced basis offset')
    end do
    if(total==0_int64)error stop 'THS = 0: the requested symmetry sector is empty'
    a=checked_index(total,'Reduced basis dimension')
    allocate(list_s(a),list_r(a),stat=allocation_status)
    if(allocation_status/=0)error stop 'Representative basis allocation failed'
    ! Chunks are disjoint increasing rank intervals. Within each chunk the
    ! retained ranks increase, so their ordered concatenation is already sorted.
    !$omp parallel do private(c,i)
    do c=1,nchunks
      if(chunks(c)%count>0)then
        list_s(offset(c-1)+1:offset(c))=chunks(c)%rank
        do i=1_int64,int(chunks(c)%count,int64)
          list_r(int(offset(c-1),int64)+i)=sqrt(chunks(c)%weight(i))
        end do
      end if
    end do
    !$omp end parallel do
    deallocate(chunks,offset)
    THS=a
  end subroutine allocate_lists_omp_SQ_stream

  subroutine lex_candidate_tables(caps,number,limit,dp,next_site,lowest,workspace_bytes)
    use input_param, only: NODmax
    use omp_lib, only: omp_get_max_threads
    integer(int64), optional, intent(in) :: workspace_bytes
    integer, intent(in) :: caps(0:),number
    integer(int64), intent(in) :: limit
    integer(int64), allocatable, intent(out) :: dp(:,:)
    integer, allocatable, intent(out) :: next_site(:),lowest(:)
    integer :: nsites,s,k,q,used,take,next_active,allocation_status
    integer(int64) :: count,bytes,required,worker_bytes
    nsites=ubound(caps,1)
    ! Saturation is sufficient for unranking: every requested ordinal is at
    ! most the raw dimension. It also avoids overflow in unused middle rows.
    if(int(nsites,int64)+2_int64> &
      (256_int64*1024_int64*1024_int64)/(8_int64*(int(number,int64)+1_int64))) &
      error stop 'Lex candidate counting table exceeds 256 MiB'
    bytes=8_int64*(int(nsites,int64)+2_int64)*(int(number,int64)+1_int64)
    required=checked_offset_add(bytes,basis_resident_payload_bytes(),'Lex candidate allocation payload')
    ! caps already belongs to the caller. The successor and lowest-state
    ! arrays are allocated here alongside dp. Count all three exactly once.
    required=checked_offset_add(required,checked_offset_product(4_int64, &
      size(caps,kind=int64)+int(nsites,int64)+1_int64+int(number,int64),'Lex candidate index arrays'), &
      'Lex candidate allocation payload')
    if(present(workspace_bytes))required=checked_offset_add(required,workspace_bytes,'Lex candidate live workspace')
    worker_bytes=checked_offset_product(8_int64,int(NODmax,int64),'Lex basis worker occupations')
    worker_bytes=checked_offset_product(worker_bytes,int(omp_get_max_threads(),int64),'Lex basis worker payload')
    required=checked_offset_add(required,worker_bytes,'Lex candidate construction payload')
    call require_memory_budget(required,'Lex candidate table allocation')
    allocate(dp(-1:nsites,0:number),next_site(0:nsites),lowest(number),stat=allocation_status)
    if(allocation_status/=0)error stop 'Lex candidate table allocation failed'
    dp=0_int64
    dp(-1,0)=1_int64
    do s=0,nsites
      do k=0,number
        count=0_int64
        do q=0,min(caps(s),k)
          if(dp(s-1,k-q)>=limit-count)then
            count=limit
            exit
          end if
          count=count+dp(s-1,k-q)
        end do
        dp(s,k)=count
      end do
    end do
    next_active=0
    do s=nsites,0,-1
      next_site(s)=next_active
      if(caps(s)>0)next_active=s
    end do
    used=0
    lowest=0
    do s=0,nsites
      take=min(caps(s),number-used)
      if(take>0)lowest(used+1:used+take)=s
      used=used+take
      if(used==number)exit
    end do
  end subroutine lex_candidate_tables

  subroutine lex_candidate_unrank(ordinal,caps,number,dp,n)
    integer, intent(in) :: caps(0:),number
    integer(int64), intent(in) :: ordinal,dp(-1:,0:)
    integer, intent(out) :: n(number)
    integer :: s,k,q,last
    integer(int64) :: rest,block
    rest=ordinal
    k=number
    do s=ubound(caps,1),0,-1
      do q=0,min(caps(s),k)
        block=dp(s-1,k-q)
        if(rest<=block)exit
        rest=rest-block
      end do
      if(q>min(caps(s),k))error stop 'Lex candidate unranking exceeded the class dimension'
      last=k
      k=k-q
      if(q>0)n(k+1:last)=s
    end do
    if(k/=0.or.rest/=1_int64)error stop 'Lex candidate unranking ended outside the class'
  end subroutine lex_candidate_unrank

  subroutine lex_candidate_next(n,number,caps,next_site,lowest,advanced)
    integer, intent(in) :: number,caps(0:),next_site(0:),lowest(number)
    integer, intent(inout) :: n(number)
    logical, intent(out) :: advanced
    integer :: position,candidate,suffix_count,k
    advanced=.false.
    do position=1,number
      candidate=next_site(n(position))
      if(candidate==0)cycle
      if(position<number)then
        if(candidate>n(position+1))cycle
      end if
      suffix_count=0
      do k=position+1,number
        if(n(k)/=candidate)exit
        suffix_count=suffix_count+1
      end do
      if(suffix_count>=caps(candidate))cycle
      n(position)=candidate
      if(position>1)n(1:position-1)=lowest(1:position-1)
      advanced=.true.
      return
    end do
  end subroutine lex_candidate_next

  subroutine allocate_lists_omp_SQ_lex()
    use input_param, only: NOS,NODmin,NODmax,local_NODmax,THS,list_s,list_r
    use omp_lib
    integer :: anchor,site,number,chunk_size,nchunks
    integer :: c,k,used,capacity,new_capacity,allocation_status,option_status,read_status
    integer :: total_used,total_capacity,new_total_capacity,new_total_used,added,insert_position
    integer(int64) :: count,candidate_count,requested_chunks,limit
    integer(int64) :: raw_dimension,candidate_dimension,first,last,i,total_count
    integer(int64), allocatable :: dp(:,:)
    integer, allocatable :: caps(:),next_site(:),lowest(:),offset(:)
    integer, allocatable :: n(:),remaining(:)
    integer(int64), allocatable :: buffer_rank(:),grown_rank(:),all_rank(:)
    real(8), allocatable :: buffer_weight(:),grown_weight(:),all_weight(:)
    real(8) :: weight,start_seconds
    logical :: advanced,explicit_chunk
    character(len=32) :: option
    type(basis_chunk_store), allocatable :: chunks(:)
    if(.not.lex_ready)error stop 'Lex representative engine has not been prepared'
    raw_dimension=raw_basis_dimension()
    if(raw_dimension<1_int64)error stop 'Representative construction requires a nonempty space'
    limit=raw_dimension
    if(limit<huge(limit))limit=limit+1_int64
    number=max(0,NODmax-1)
    start_seconds=omp_get_wtime()
    total_used=0
    total_capacity=0
    candidate_count=0_int64
    explicit_chunk=.false.
    call get_environment_variable('ED2_BASIS_CHUNK',option,status=option_status)
    if(option_status==0)then
      read(option,*,iostat=read_status)chunk_size
      if(read_status/=0)error stop 'ED2_BASIS_CHUNK must be a positive integer'
      if(chunk_size<1)error stop 'ED2_BASIS_CHUNK must be a positive integer'
      explicit_chunk=.true.
    else if(option_status/=1)then
      error stop 'Cannot read ED2_BASIS_CHUNK'
    end if
    if(lex_group_order==1_int64)then
      ! The certificate proves every supplied word acts as identity with
      ! trivial character. Every raw state is its own lex representative,
      ! and sqrt(d^2 |G| |G_state|) is exactly the input word count.
      THS=checked_index(raw_dimension,'Reduced identity basis dimension')
      allocate(list_s(THS),list_r(THS),stat=allocation_status)
      if(allocation_status/=0)error stop 'Lex identity basis allocation failed'
      !$omp parallel do if(raw_dimension>4096) private(i)
      do i=1,raw_dimension
        list_s(i)=i
        list_r(i)=dble(lex_word_count)
      end do
      !$omp end parallel do
      write(*,'(a)')'ED2_LEX_BASIS_STRATEGY identity'
      write(*,'(a,i0)')'ED2_LEX_CANDIDATES ',raw_dimension
      write(*,'(a,i0,a,i0,a,i0)')'ED2_LEX_CANDIDATE_COUNTS raw=',raw_dimension, &
        ' anchored=',raw_dimension,' representatives=',raw_dimension
      write(*,'(a,es24.15)')'ED2_LEX_ENUM_SECONDS ',omp_get_wtime()-start_seconds
      return
    end if
    allocate(all_rank(0),all_weight(0),caps(0:NOS))
    ! Vacuum is not assigned to any positive anchor class.
    if(NODmin==0)then
      allocate(n(NODmax))
      n=0
      call lex_weight(n,weight)
      candidate_count=1_int64
      if(weight>1.0d-15)then
        deallocate(all_rank,all_weight)
        allocate(all_rank(1),all_weight(1))
        all_rank(1)=inv_list(n,NODmax)
        all_weight(1)=weight
        total_capacity=1
        total_used=1
      end if
      deallocate(n)
    end if
    if(NODmax>0)then
    do anchor=1,NOS
      if(lex_orbit_min(anchor)/=anchor.or.local_NODmax(anchor)==0)cycle
      ! The lex minimum contains its least occupied site-orbit minimum.
      ! Remove one compulsory anchor token and enumerate the remaining
      ! bounded multiset. All lower point orbits are absent from this class.
      caps(0)=NODmax-NODmin
      do site=1,NOS
        caps(site)=0
        if(lex_orbit_min(site)>=anchor)caps(site)=local_NODmax(site)
      end do
      caps(anchor)=caps(anchor)-1
      call lex_candidate_tables(caps,number,limit,dp,next_site,lowest, &
        checked_offset_product(16_int64,int(total_capacity,int64),'Retained lex basis payload'))
      count=dp(NOS,number)
      if(count>raw_dimension)error stop 'Lex anchor class exceeds the raw dimension'
      if(count==0_int64)then
        deallocate(dp,next_site,lowest)
        cycle
      end if
      candidate_dimension=count
      if(count>raw_dimension-candidate_count)error stop 'Lex anchor classes overlap or exceed the raw dimension'
      candidate_count=candidate_count+count
      if(.not.explicit_chunk)then
        requested_chunks=max(1_int64,8_int64*int(omp_get_max_threads(),int64))
        chunk_size=int(min(16384_int64,1_int64+(count-1_int64)/requested_chunks))
      else
        read(option,*,iostat=read_status)chunk_size
      end if
      chunk_size=int(min(int(chunk_size,int64),candidate_dimension))
      requested_chunks=1_int64+(candidate_dimension-1_int64)/int(chunk_size,int64)
      if(requested_chunks>1048576_int64)error stop 'Too many lex chunks: increase ED2_BASIS_CHUNK'
      nchunks=int(requested_chunks)
      allocate(chunks(nchunks),offset(0:nchunks),stat=allocation_status)
      if(allocation_status/=0)error stop 'Lex candidate chunk allocation failed'
      !$omp parallel if(candidate_dimension>512) private(n,remaining,buffer_rank,buffer_weight,grown_rank,grown_weight, &
      !$omp c,first,last,i,k,used,capacity,new_capacity,weight,advanced,allocation_status,insert_position)
      capacity=min(256,chunk_size)
      allocate(n(NODmax),remaining(number),buffer_rank(capacity),buffer_weight(capacity),stat=allocation_status)
      if(allocation_status/=0)error stop 'Lex candidate thread workspace allocation failed'
      !$omp do schedule(dynamic,1)
      do c=1,nchunks
        first=int(c-1,int64)*int(chunk_size,int64)+1_int64
        last=first+min(int(chunk_size-1,int64),candidate_dimension-first)
        call lex_candidate_unrank(first,caps,number,dp,remaining)
        used=0
        i=first
      do
          insert_position=1
          do k=1,number
            if(remaining(k)>anchor)exit
            insert_position=insert_position+1
          end do
          if(insert_position>1)n(1:insert_position-1)=remaining(1:insert_position-1)
          n(insert_position)=anchor
          if(insert_position<=number)n(insert_position+1:NODmax)=remaining(insert_position:number)
          call lex_weight(n,weight)
          if(weight>1.0d-15)then
            if(used==capacity)then
              new_capacity=int(min(int(chunk_size,int64),2_int64*int(capacity,int64)))
              if(new_capacity<=capacity)error stop 'Lex retained buffer exceeds the chunk dimension'
              allocate(grown_rank(new_capacity),grown_weight(new_capacity),stat=allocation_status)
              if(allocation_status/=0)error stop 'Lex candidate buffer growth failed'
              grown_rank(1:used)=buffer_rank(1:used)
              grown_weight(1:used)=buffer_weight(1:used)
              call move_alloc(grown_rank,buffer_rank)
              call move_alloc(grown_weight,buffer_weight)
              capacity=new_capacity
            end if
            used=used+1
            buffer_rank(used)=inv_list(n,NODmax)
            buffer_weight(used)=weight
          end if
          if(i==last)exit
          call lex_candidate_next(remaining,number,caps,next_site,lowest,advanced)
          if(.not.advanced)error stop 'Lex candidate successor ended before the declared class dimension'
          i=i+1_int64
        end do
        chunks(c)%count=used
        if(used>0)then
          allocate(chunks(c)%rank(used),chunks(c)%weight(used),stat=allocation_status)
          if(allocation_status/=0)error stop 'Lex retained chunk allocation failed'
          chunks(c)%rank=buffer_rank(1:used)
          chunks(c)%weight=buffer_weight(1:used)
        end if
      end do
      !$omp end do
      deallocate(n,remaining,buffer_rank,buffer_weight)
      !$omp end parallel
      offset(0)=0
      count=0_int64
      do c=1,nchunks
        count=checked_basis_sum(count,int(chunks(c)%count,int64))
        if(count>candidate_dimension)error stop 'Lex retained class exceeds candidate count'
        offset(c)=checked_index(count,'Reduced lex basis offset')
      end do
      total_count=checked_basis_sum(count,int(total_used,int64))
      if(total_count>raw_dimension)error stop 'Lex representative basis exceeds the raw dimension'
      added=checked_index(count,'Retained lex class dimension')
      new_total_used=checked_index(total_count,'Reduced lex basis dimension')
      if(new_total_used>total_capacity)then
        new_total_capacity=checked_index(min(raw_dimension,int(huge(0_index_int),int64), &
          max(total_count,max(16_int64,2_int64*int(total_capacity,int64)))), 'Reduced lex basis capacity')
        allocate(grown_rank(new_total_capacity),grown_weight(new_total_capacity),stat=allocation_status)
        if(allocation_status/=0)error stop 'Lex representative storage growth failed'
        grown_rank(1:total_used)=all_rank(1:total_used)
        grown_weight(1:total_used)=all_weight(1:total_used)
        call move_alloc(grown_rank,all_rank)
        call move_alloc(grown_weight,all_weight)
        total_capacity=new_total_capacity
      end if
      !$omp parallel do if(added>4096) private(c)
      do c=1,nchunks
        if(chunks(c)%count==0)cycle
        all_rank(total_used+offset(c-1)+1:total_used+offset(c))=chunks(c)%rank
        all_weight(total_used+offset(c-1)+1:total_used+offset(c))=chunks(c)%weight
      end do
      !$omp end parallel do
      total_used=new_total_used
      deallocate(chunks,offset,dp,next_site,lowest)
    end do
    end if
    if(total_used==0)error stop 'THS = 0: the requested symmetry sector is empty'
    ! Keep each weight with its raw rank.  No dimension-sized permutation or
    ! second rank/weight pair is needed.  Trim oversized retained capacities
    ! one array at a time, so the rank copy is released before weight copying.
    if(total_used>1)call sort_basis_pairs(all_rank,all_weight,1_int64,int(total_used,int64))
    if(total_capacity==total_used)then
      call move_alloc(all_rank,list_s)
      call move_alloc(all_weight,list_r)
    else
      allocate(list_s(total_used),stat=allocation_status)
      if(allocation_status/=0)error stop 'Lex final rank allocation failed'
      list_s=all_rank(1:total_used)
      deallocate(all_rank)
      allocate(list_r(total_used),stat=allocation_status)
      if(allocation_status/=0)error stop 'Lex final weight allocation failed'
      list_r=all_weight(1:total_used)
      deallocate(all_weight)
    end if
    do i=1_int64,int(total_used,int64)
      list_r(i)=sqrt(list_r(i))
    end do
    do i=2_int64,int(total_used,int64)
      if(list_s(i)<=list_s(i-1_int64))error stop 'Lex representative ranks must be distinct and increasing'
    end do
    THS=total_used
    write(*,'(a,i0)')'ED2_LEX_CANDIDATES ',candidate_count
    write(*,'(a,i0,a,i0,a,i0)')'ED2_LEX_CANDIDATE_COUNTS raw=',raw_dimension, &
      ' anchored=',candidate_count,' representatives=',total_used
    write(*,'(a,es24.15)')'ED2_LEX_ENUM_SECONDS ',omp_get_wtime()-start_seconds
    deallocate(caps)
  end subroutine allocate_lists_omp_SQ_lex

  function list_fly_32(t,NODmax,NODmin,NOS) result(ni)
    integer(index_int), intent(in) :: t
    integer, intent(in) :: NODmax,NODmin,NOS
    integer :: ni(NODmax)
    ni=list_fly_64(int(t,int64),NODmax,NODmin,NOS)
  end function list_fly_32

  function list_fly_64(t,NODmax,NODmin,NOS) result(ni)
    integer(int64), intent(in) :: t
    integer, intent(in) :: NODmax,NODmin,NOS
    integer(int64) :: s
    integer :: i, j, b, j0
    integer :: ni(NODmax) 
    s = t
    j = NOS
    do i = NODmax, 1, -1
      call binary_search_count64(s,cum_ltd_rep_combination(0,i), 0, j, b, j0)
      !write(*,*) "s, i, j, b, j0", s, i, j, b, j0
       j = j0
       if(j0 == 0)then
         ni(1:i) = 0
         return
       end if
       ni(i) = j0
       s = s - cum_ltd_rep_combination(j-1,i)
    end do
  end function list_fly_64
  !
  subroutine binary_search(s,list_s,ls,le,b,bmin)
    integer, intent(out) :: b, bmin
    integer, intent(in) :: ls,le
    integer(int64), intent(in) :: s,list_s(ls:le)
    integer(int64) :: lower,upper,middle
    lower=int(ls,int64); upper=int(le,int64)
    b=-1
    do while(lower<=upper)
      middle=lower+(upper-lower)/2_int64
      if(s<list_s(middle))then
        upper=middle-1_int64
      else if(list_s(middle)<s)then
        lower=middle+1_int64
      else
        b=int(middle,index_int); bmin=b
        return
      end if
    end do
    ! A lower-bound result outside the public compact index type is rejected
    ! explicitly, rather than wrapping INT32_MAX+1 into a negative position.
    bmin=checked_index(lower,'Binary-search insertion position')
  end subroutine binary_search

  ! Rank/count keys are int64; the returned site positions are compact indices.
  subroutine binary_search_count64(s,list_s,ls,le,b,bmin)
    integer, intent(out) :: b, bmin
    integer, intent(in) :: ls,le
    integer(int64), intent(in) :: s,list_s(ls:le)
    integer(int64) :: lower,upper,middle
    ! Cumulative counts can have plateaus, e.g. at zero-capacity sites.
    ! Unranking requires the FIRST index with count >= s.
    lower=int(ls,int64); upper=int(le,int64)
    do while(lower<=upper)
      middle=lower+(upper-lower)/2_int64
      if(list_s(middle)<s)then
        lower=middle+1_int64
      else
        upper=middle-1_int64
      end if
    end do
    bmin=checked_index(lower,'Count-search insertion position')
    b=-1
    if(lower<=int(le,int64))then
      if(list_s(lower)==s)b=bmin
    end if
  end subroutine binary_search_count64

  function a_down_spin(i,n,NODmax) result(nd) 
    integer, intent(in) :: NODmax, i, n(NODmax)
    integer :: kr
    integer :: nd(NODmax)
    !
    do kr = NODmax, 1, -1
      if(i == n(kr)) exit
    end do
    nd = (/ 0, n(1:kr-1), n(kr+1:) /)
  end function a_down_spin

  function a2_down_spin(i,j,n,NODmax) result(nd) 
    integer, intent(in) :: NODmax, i, j, n(NODmax)
    integer :: kl,kr
    integer :: nd(NODmax)
    ! we assume i < j
    !
    do kr = NODmax, 1, -1
      if(j == n(kr)) exit
    end do
    do kl = kr-1, 1, -1
      if(i == n(kl)) exit
    end do
    nd = (/ 0, 0, n(1:kl-1), n(kl+1:kr-1), n(kr+1:) /)
  end function a2_down_spin

  function c_down_spin(i,n,NODmax) result(nd) 
    integer, intent(in) :: NODmax, i, n(NODmax)
    integer :: kr
    integer :: nd(NODmax)
    !    
    do kr = NODmax, 1, -1
      if(n(kr) <= i) exit
    end do
    nd = (/ n(2:kr), i, n(kr+1:) /)
  end function c_down_spin

  function c2_down_spin(i,j,n,NODmax) result(nd) 
    integer, intent(in) :: NODmax, i, j, n(NODmax)
    integer :: kl, kr
    integer :: nd(NODmax)
    ! we assume i < j
    !
    do kr = NODmax, 1, -1
      if(n(kr) <= j) exit
    end do
    do kl = kr, 1, -1
      if(n(kl) <= i) exit
    end do
    nd = (/ n(3:kl), i, n(kl+1:kr), j, n(kr+1:) /)
  end function c2_down_spin

  function j_flip_ni(i,j,n,NODmax) result(nd) 
    integer, intent(in) :: NODmax, i, j, n(NODmax)
    integer :: kr, kl
    integer :: nd(NODmax)
    nd = 1
    !
    ! i < j
    ! (....n_kl-1,n_kl,n_kl+1......n_kr-1,n_kr,n_kr+1,....)
    ! (....n_kl-1,n_kl+1......n_kr-1,n_kr,n_kl,n_kr+1,....)
    ! j < i
    ! (....n_kl-1,n_kl,n_kl+1......n_kr-1,n_kr,n_kr+1,....)
    ! (....n_kl-1,n_kr,n_kl,n_kl+1......n_kr-1,n_kr+1,....)
    !
    if(i < j)then
      do kl = 1, NODmax
        if(i == n(kl)) exit
      end do
      do kr = NODmax, 1, -1
        if(j >= n(kr)) exit
      end do
      !write(*,*) "kl,kr", kl, kr
      nd(kl:kr-1) = n(kl+1:kr)
      nd(kr) = j
    else if(j < i)then
      do kr = NODmax, 1, -1
        if(i == n(kr)) exit
      end do
      do kl = 1, NODmax
        if(j <= n(kl)) exit
      end do
      nd(kl) = j
      nd(kl+1:kr) = n(kl:kr-1)
    end if
    nd(:kl-1) = n(:kl-1)
    nd(kr+1:) = n(kr+1:)
  end function j_flip_ni

  subroutine findstate(s,list_s,b,m)
    integer, intent(out) :: b
    integer, intent(in) :: m
    integer(int64), intent(in) :: s,list_s(m)
    call findstate_range(s,list_s,1,m,b)
  end subroutine findstate

  ! The bounded form permits an exact upper-endpoint test on a tiny array
  ! whose logical bounds are INT32_MAX-2:INT32_MAX.  Production lookup uses
  ! this same implementation; only its public compact result is narrowed.
  subroutine findstate_range(s,list_s,first,last,b)
    integer, intent(out) :: b
    integer, intent(in) :: first,last
    integer(int64), intent(in) :: s,list_s(first:last)
    integer(int64) :: lower,upper,middle
    lower=int(first,int64); upper=int(last,int64)
    b=-1
    do while(lower<=upper)
      middle=lower+(upper-lower)/2_int64
      if(s<list_s(middle))then
        upper=middle-1_int64
      else if(s>list_s(middle))then
        lower=middle+1_int64
      else
        b=int(middle,index_int)
        return
      end if
    end do
  end subroutine findstate_range

  subroutine representative_SQ_32(NODmax,t,ell,n)
    integer, intent(in) :: NODmax
    integer(index_int), intent(out) :: t
    integer, intent(out) :: ell(6)
    integer, intent(inout) :: n(NODmax)
    integer(int64) :: rank
    call representative_SQ_64(NODmax,rank,ell,n)
    t=checked_index(rank,'representative_SQ: use an int64 rank output')
  end subroutine representative_SQ_32

  subroutine representative_SQ_64(NODmax,t,ell,n)
    use input_param, only: L1,L2,L3,L4,L5,L6,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    integer,intent(in)::NODmax 
    integer,intent(inout)::n(NODmax) 
    integer(int64),intent(out) :: t
    integer,intent(out) :: ell(6)
    integer :: i1,i2,i3,i4,i5,i6,l,largest
    integer :: lex_image(NODmax)
    integer, allocatable :: nd(:)
    if(basis_lex_enabled)then
      call lex_canonical(n,lex_image,ell)
      n=lex_image
      t=inv_list(n,NODmax)
      return
    end if
    if(.not.symmetry_index_enabled.and..not.any(symmetry_bound_active))then
      call reference_representative_SQ(NODmax,t,ell,n)
      return
    end if
    if(symmetry_index_enabled.and.NODmax>0)then
      call indexed_representative_SQ(NODmax,t,ell,n)
      return
    end if
    allocate(nd(NODmax))
    ell = (/L1,L2,L3,L4,L5,L6/)
    nd = n
    do i6 = 1, L6
      nd(:) = shift_6(nd(:))
    if(symmetry_engine>0.and.symmetry_bound_active(5))then
      if(symmetry_bound_larger(nd,n,NODmax,5))cycle
    end if
      do i5 = 1, L5
        nd(:) = shift_5(nd(:))
      if(symmetry_engine>0.and.symmetry_bound_active(4))then
        if(symmetry_bound_larger(nd,n,NODmax,4))cycle
      end if
        do i4 = 1, L4
          nd(:) = shift_4(nd(:))
        if(symmetry_engine>0.and.symmetry_bound_active(3))then
          if(symmetry_bound_larger(nd,n,NODmax,3))cycle
        end if
          do i3 = 1, L3
            nd(:) = shift_3(nd(:))
          if(symmetry_engine>0.and.symmetry_bound_active(2))then
            if(symmetry_bound_larger(nd,n,NODmax,2))cycle
          end if
            do i2 = 1, L2
              nd(:) = shift_2(nd(:))
            if(symmetry_engine>0.and.symmetry_bound_active(1))then
              if(symmetry_bound_larger(nd,n,NODmax,1))cycle
            end if
              do i1 = 1, L1
                if(basis_kernel_mode>0.and.NODmax>0)then
                  largest=0
                  do l=1,NODmax
                    nd(l)=shift_1(nd(l))
                    largest=max(largest,nd(l))
                  end do
                  if(largest>n(NODmax))cycle
                else
                  nd(:)=shift_1(nd(:))
                end if
                call insertion_sort(nd,NODmax)
                !
                do l = NODmax, 1, -1
                  if(nd(l)>n(l))then
                    exit
                  else if(nd(l)<n(l))then
                    ell(1)=i1
                    ell(2)=i2
                    ell(3)=i3
                    ell(4)=i4
                    ell(5)=i5
                    ell(6)=i6
                    n(1:l) = nd(1:l)
                    exit
                  end if
                end do
                !
              end do
            end do
          end do
        end do
      end do
    end do
    t = inv_list(n,NODmax)
  end subroutine representative_SQ_64
  !
  subroutine reference_checkstate_occupation_SQ(n,np,ro,NODmax,pk1,pk2,pk3,pk4,pk5,pk6) 
    use input_param, only: L1,L2,L3,L4,L5,L6,NOS,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    integer, intent(in) :: NODmax, n(NODmax)
    integer, intent(inout) :: np(NODmax)
    real(8), intent(in) :: pk1,pk2,pk3,pk4,pk5,pk6
    real(8), intent(out) :: ro
    complex(8) :: coef
    integer :: i1,i2,i3,i4,i5,i6,l,count,inverse_index,largest
    real(8) :: p1, p2, p3, p4, p5
    np = n
    !
    ro = 0.0d0
    count = 0
    coef = (0.0d0,0.0d0)
    !
    ! The original colex-minimum representative cannot have a smaller
    ! image under any group member. Reject on that exact witness alone;
    ! survivors use the original six-loop phase and stabilizer sums.
    if(basis_prefilter_enabled)then
      if(basis_kernel_mode>0)then
        do inverse_index = 1, basis_inverse_count
          if(image_is_smaller(n,np,NODmax,basis_inverse(:,inverse_index)))return
        end do
      else
      do inverse_index = 1, basis_inverse_count
        np = basis_inverse(n,inverse_index)
        call insertion_sort(np,NODmax)
        do l = NODmax, 1, -1
          if(np(l)<n(l))then
            return
          else if(np(l)>n(l))then
            exit
          end if
        end do
      end do
      end if
      np = n
    end if
    do i6 = 1, L6
      np(:) = shift_6(np(:))
      p5 = pk6 * dble(i6)
      do i5 = 1, L5
        np(:) = shift_5(np(:))
        p4 = pk5 * dble(i5) + p5
        do i4 = 1, L4
          np(:) = shift_4(np(:))
          p3 = pk4 * dble(i4) + p4
          do i3 = 1, L3
            np(:) = shift_3(np(:))
            p2 = pk3 * dble(i3) + p3
            do i2 = 1, L2
              np(:) = shift_2(np(:))
              p1 = pk2 * dble(i2) + p2
              do i1 = 1, L1
                if(basis_kernel_mode>0.and.NODmax>0)then
                  largest=0
                  do l=1,NODmax
                    np(l)=shift_1(np(l))
                    largest=max(largest,np(l))
                  end do
                  ! Only the multiset matters. Sorting is postponed while
                  ! the maximum proves this image is larger than n.
                  if(largest>n(NODmax))cycle
                  if(largest<n(NODmax))return
                else
                  np(:) = shift_1(np(:))
                end if
                call insertion_sort(np,NODmax)
                !
                do l = NODmax, 1, -1
                  if(np(l) < n(l))then
                    return
                  else if(np(l) > n(l))then
                    exit
                  end if
                end do
                if(l==0)then
                  coef = coef + exp( (0.0d0,-1.0d0) * ( pk1 * dble(i1) + p1) )
                  count = count + 1
                end if
                !
              end do
            end do
          end do
        end do
      end do
    end do
    !
    ro = (abs(coef)**2) *dble(L1*L2*L3*L4*L5*L6)/dble(count)
    !NOS/count='Ra', where, T^{Ra}|s>=|s>, and  ro='Na', see the eq. (118) in the Sandvik ref.
  end subroutine reference_checkstate_occupation_SQ

  subroutine reference_representative_SQ(NODmax,t,ell,n) 
    use input_param, only: L1,L2,L3,L4,L5,L6,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    integer,intent(in)::NODmax 
    integer,intent(inout)::n(NODmax) 
    integer(int64),intent(out) :: t
    integer,intent(out) :: ell(6)
    integer :: i1,i2,i3,i4,i5,i6,l,largest
    integer, allocatable :: nd(:)
    allocate(nd(NODmax))
    ell = (/L1,L2,L3,L4,L5,L6/)
    nd = n
    do i6 = 1, L6
      nd(:) = shift_6(nd(:))
      do i5 = 1, L5
        nd(:) = shift_5(nd(:))
        do i4 = 1, L4
          nd(:) = shift_4(nd(:))
          do i3 = 1, L3
            nd(:) = shift_3(nd(:))
            do i2 = 1, L2
              nd(:) = shift_2(nd(:))
              do i1 = 1, L1
                if(basis_kernel_mode>0.and.NODmax>0)then
                  largest=0
                  do l=1,NODmax
                    nd(l)=shift_1(nd(l))
                    largest=max(largest,nd(l))
                  end do
                  if(largest>n(NODmax))cycle
                else
                  nd(:)=shift_1(nd(:))
                end if
                call insertion_sort(nd,NODmax)
                !
                do l = NODmax, 1, -1
                  if(nd(l)>n(l))then
                    exit
                  else if(nd(l)<n(l))then
                    ell(1)=i1
                    ell(2)=i2
                    ell(3)=i3
                    ell(4)=i4
                    ell(5)=i5
                    ell(6)=i6
                    n(1:l) = nd(1:l)
                    exit
                  end if
                end do
                !
              end do
            end do
          end do
        end do
      end do
    end do
    t = inv_list(n,NODmax)
  end subroutine reference_representative_SQ

end module state_lists

