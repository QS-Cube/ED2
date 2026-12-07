program capacity_basis_boundary_driver
  use iso_fortran_env, only: int64
  use state_lists, only: basis_partition_bounds,findstate,findstate_range,binary_search,binary_search_count64, &
    get_cum_ltd_rep_combination,allocate_lists_omp_SQ
  use input_param, only: NOS,NODmin,NODmax,local_NODmax,shift_1,shift_2,shift_3,shift_4,shift_5,shift_6, &
    L1,L2,L3,L4,L5,L6,M1,M2,M3,M4,M5,M6,rk1,rk2,rk3,rk4,rk5,rk6
  implicit none
  integer, parameter :: top=huge(0)
  integer(int64) :: tail(top-2:top),empty(0),first,last,previous,total
  integer :: p,n,b,lower,k
  integer(int64), parameter :: dimensions(8)=[1_int64,2_int64,17_int64, &
    int(top,int64)-1_int64,int(top,int64),int(top,int64)+1_int64,huge(0_int64)-1_int64,huge(0_int64)]
  character(32) :: mode
  call get_command_argument(1,mode)
  if(trim(mode)=='identity_above_int32')then
    ! 31 unconstrained spin-half sites have exactly 2^31 raw/reduced states.
    ! Identity certification rejects the dimension before allocating lists.
    NOS=31; NODmin=0; NODmax=31
    allocate(local_NODmax(NOS))
    local_NODmax=1
    allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS), &
      shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
    do k=0,NOS
      shift_1(k)=k
    end do
    shift_2=shift_1; shift_3=shift_1; shift_4=shift_1; shift_5=shift_1; shift_6=shift_1
    L1=1; L2=1; L3=1; L4=1; L5=1; L6=1
    M1=0; M2=0; M3=0; M4=0; M5=0; M6=0
    rk1=0.0d0; rk2=0.0d0; rk3=0.0d0; rk4=0.0d0; rk5=0.0d0; rk6=0.0d0
    call get_cum_ltd_rep_combination(NOS,NODmax,NODmin,local_NODmax)
    call allocate_lists_omp_SQ()
    error stop 'Expected 2^31 reduced-dimension rejection'
  end if
  tail=[10_int64,20_int64,30_int64]
  if(trim(mode)=='insertion_overflow')then
    call binary_search(40_int64,tail,top-2,top,b,lower)
    error stop 'Expected explicit insertion-index rejection'
  end if
  if(trim(mode)=='count_insertion_overflow')then
    call binary_search_count64(40_int64,tail,top-2,top,b,lower)
    error stop 'Expected explicit count-index rejection'
  end if
  do k=1,3
    call findstate_range(int(10*k,int64),tail,top-2,top,b)
    if(b/=top-3+k)error stop 'Shifted upper-endpoint lookup failed'
  end do
  call findstate_range(0_int64,tail,top-2,top,b)
  if(b/=-1)error stop 'Below-first shifted lookup failed'
  call findstate_range(40_int64,tail,top-2,top,b)
  if(b/=-1)error stop 'Above-INT32_MAX shifted lookup failed'
  call findstate(1_int64,empty,b,0)
  if(b/=-1)error stop 'Empty lookup failed'
  tail=[10_int64,20_int64,20_int64]
  call binary_search_count64(20_int64,tail,top-2,top,b,lower)
  if(b/=top-1.or.lower/=top-1)error stop 'Shifted plateau search failed'
  do k=1,size(dimensions)
    total=dimensions(k)
    n=int(min(97_int64,total))
    previous=0_int64
    do p=1,n
      call basis_partition_bounds(total,n,p,first,last)
      if(first-1_int64/=previous.or.last<first.or.last>total)error stop 'Unsafe partition boundary'
      if(last-first>total/int(n,int64))error stop 'Unbalanced partition'
      previous=last
      write(*,'(a,5(1x,i0))')'PARTITION',total,n,p,first,last
    end do
    if(previous/=total)error stop 'Partition does not cover final ordinal'
  end do
  write(*,'(a)')'CAPACITY_BASIS_BOUNDARY_PASS'
end program capacity_basis_boundary_driver
