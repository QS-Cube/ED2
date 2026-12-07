! Overflow rejection must occur before allocating a large cache or reading
! interaction arrays. Shifted CSR arrays use only six records while exercising
! the actual H*x kernel at offsets above int32 and near the int64 endpoint.
program cache_capacity_driver
  use ed2_kinds, only: basis_int, index_int, offset_int, checked_offset_add, checked_offset_product
  use input_param
  use state_lists, only: get_cum_ltd_rep_combination
  use ham2vec, only: make_wk_loc_and_ele, configure_csr_complex_cache, ham_to_vec_wave_vector, &
    csr_rowptr, csr_target, csr_coeff, csr_complex_cache, csr_rowptr_extent
  implicit none
  character(len=32) :: command
  complex(8) :: vector(1), product(1)
  integer(offset_int) :: left, right, value

  call get_command_argument(1,command)
  THS=1
  NOS=1
  NODmin=0
  NODmax=0
  NO_one=0
  NO_two=0
  MNTE=0
  wk_dim=-1
  select case(trim(command))
  case('offset-add')
    call read_operand(2,left)
    call read_operand(3,right)
    value=checked_offset_add(left,right,'CSR offset addition test')
    write(*,'(a,i0)')'ED2_OFFSET_RESULT=',value
    stop
  case('offset-product')
    call read_operand(2,left)
    call read_operand(3,right)
    value=checked_offset_product(left,right,'CSR byte multiplication test')
    write(*,'(a,i0)')'ED2_OFFSET_RESULT=',value
    stop
  case('shifted-matvec')
    call read_operand(2,left)
    call shifted_matvec(left)
    stop
  case('mnte-overflow')
    MNTE=huge(MNTE)
    call make_wk_loc_and_ele(THS)
  case('one-body-width-overflow')
    MNTE=-1
    NO_one=huge(NO_one)/2+1
    call make_wk_loc_and_ele(THS)
  case('two-body-width-overflow')
    MNTE=-1
    NO_two=huge(NO_two)/8+1
    call make_wk_loc_and_ele(THS)
  case('maximum-width-budget')
    MNTE=huge(MNTE)-1
    call make_wk_loc_and_ele(THS)
  case('padded-bytes-overflow')
    THS=huge(THS)-1
    MNTE=huge(MNTE)-2
    call make_wk_loc_and_ele(THS)
  case('rowptr-extent')
    call read_operand(2,left)
    if(left<1_offset_int.or.left>int(huge(THS),offset_int)) &
      error stop 'Test dimension outside reduced index range'
    value=csr_rowptr_extent(int(left,index_int))
    write(*,'(a,i0)')'ED2_ROWPTR_EXTENT=',value
    stop
  case('packed-rowptr-budget')
    wk_dim=huge(THS)
    call configure_csr_complex_cache(huge(THS))
  case('direct-rowptr-budget')
    call make_wk_loc_and_ele(huge(THS))
  case('invalid-dimension')
    call make_wk_loc_and_ele(0)
  case('valid')
    NO_one=1
    MNTE=-1
    allocate(local_NODmax(NOS),local_spin(NOS),p_one(NO_one),hvec(3,NO_one))
    allocate(list_s(THS),list_r(THS),explist(1,1,1,1,1,1))
    local_NODmax=1
    local_spin=0.5d0
    p_one=1
    hvec(:,1)=[0.0d0,0.0d0,2.0d0]
    list_s=1_basis_int
    list_r=1.0d0
    explist=(1.0d0,0.0d0)
    call get_cum_ltd_rep_combination(NOS,NODmax,NODmin,local_NODmax)
    call make_wk_loc_and_ele(THS)
    if(csr_complex_cache)then
      if(kind(csr_rowptr)/=offset_int.or.kind(csr_target)/=index_int) &
        error stop 'CSR offset/target kind mismatch'
      if(storage_size(csr_rowptr)/=64.or.storage_size(csr_target)/=32) &
        error stop 'CSR offset/target storage width mismatch'
      if(any(csr_rowptr/=[1_offset_int,2_offset_int])) &
        error stop 'One-state CSR pointers changed'
    end if
    vector=(0.25d0,-0.5d0)
    call ham_to_vec_wave_vector(product,vector,THS,NODmax,NODmin,list_s,list_r,explist)
    ! H = 2 S_z = 1 in the zero-deviation sector, independently of caching.
    if(any(product/=vector))error stop 'One-state Hamiltonian action changed'
    write(*,'(a)')'ED2_CACHE_CAPACITY_PASS'
    stop
  case default
    error stop 'Unknown cache capacity test'
  end select
  error stop 'Invalid cache capacity was accepted'
contains
  subroutine read_operand(position,operand)
    integer, intent(in) :: position
    integer(offset_int), intent(out) :: operand
    character(len=32) :: text
    integer :: status
    call get_command_argument(position,text,status=status)
    if(status/=0.or.len_trim(text)==0)error stop 'Missing offset test operand'
    read(text,*,iostat=status)operand
    if(status/=0)error stop 'Invalid offset test operand'
  end subroutine read_operand

  subroutine shifted_matvec(first)
    integer(offset_int), intent(in) :: first
    complex(8) :: v(4), hv(4), expected(4)
    integer(basis_int) :: ranks(4)
    real(8) :: norms(4)
    complex(8) :: phase(1,1,1,1,1,1)
    if(first<1_offset_int.or.first>huge(first)-6_offset_int) &
      error stop 'Shifted CSR fixture needs six safe offsets'
    THS=4
    wk_dim=THS
    csr_complex_cache=.true.
    allocate(csr_rowptr(THS+1),csr_target(first:first+5_offset_int), &
      csr_coeff(first:first+5_offset_int))
    if(kind(csr_rowptr)/=offset_int.or.kind(csr_target)/=index_int) &
      error stop 'Shifted CSR offset/target kind mismatch'
    if(storage_size(csr_rowptr)/=64.or.storage_size(csr_target)/=32) &
      error stop 'Shifted CSR offset/target storage width mismatch'
    if(lbound(csr_target,1,kind=offset_int)/=first.or.size(csr_target,kind=offset_int)/=6_offset_int) &
      error stop 'Shifted CSR bounds were narrowed'
    csr_rowptr=first+[0_offset_int,3_offset_int,3_offset_int,5_offset_int,6_offset_int]
    csr_target=[1_index_int,2_index_int,1_index_int,3_index_int,4_index_int,4_index_int]
    csr_coeff=[(1.0d0,0.0d0),(0.0d0,2.0d0),(-0.25d0,0.0d0), &
      (0.0d0,0.0d0),(-2.0d0,1.0d0),(1.0d0,0.0d0)]
    v=[(1.0d0,-2.0d0),(-0.5d0,0.25d0),(2.0d0,1.0d0),(0.5d0,-1.0d0)]
    ! Exact dyadic arithmetic: first row has a repeated target, second is empty,
    ! third retains an explicit zero. These values do not depend on CSR offsets.
    expected=[(0.25d0,-2.5d0),(0.0d0,0.0d0),(0.0d0,2.5d0),(0.5d0,-1.0d0)]
    ranks=1_basis_int
    norms=1.0d0
    phase=(1.0d0,0.0d0)
    call ham_to_vec_wave_vector(hv,v,THS,NODmax,NODmin,ranks,norms,phase)
    if(any(hv/=expected))error stop 'Shifted CSR Hamiltonian action changed'
    write(*,'(a,i0,a,i0)')'ED2_SHIFTED_CSR_PASS first=',first,', terminal=',csr_rowptr(THS+1)
    deallocate(csr_rowptr,csr_target,csr_coeff)
  end subroutine shifted_matvec
end program cache_capacity_driver
