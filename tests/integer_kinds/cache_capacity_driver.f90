! Overflow rejection must occur before allocating a large cache or reading
! interaction arrays. The positive fixture is one spin in a longitudinal field.
program cache_capacity_driver
  use ed2_kinds, only: basis_int, index_int
  use input_param
  use state_lists, only: get_cum_ltd_rep_combination
  use ham2vec, only: make_wk_loc_and_ele, configure_csr_complex_cache, ham_to_vec_wave_vector
  implicit none
  character(len=32) :: command
  complex(8) :: vector(1), product(1)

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
  case('packed-rowptr-overflow')
    wk_dim=huge(THS)
    call configure_csr_complex_cache(huge(THS))
  case('direct-rowptr-overflow')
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
end program cache_capacity_driver
