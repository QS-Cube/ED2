! Small-memory probes for raw labels wider than a reduced LP64 matrix index.
program rank_driver
  use iso_fortran_env, only: int64
  use ed2_kinds, only: basis_int, index_int, checked_index
  use input_param
  use state_lists, only: get_cum_ltd_rep_combination, raw_basis_dimension, list_fly, inv_list, &
    representative_SQ, checkstate_SQ, qsort_w_order, findstate, allocate_lists_omp_SQ
  use omp_lib, only: omp_get_num_threads
  implicit none
  character(32) :: mode
  integer :: i, j, query_count, missing_count, position, unit, actual_team
  integer :: ell(6), periods(6), momenta(6)
  integer(index_int) :: narrow, representative32
  integer(basis_int) :: rank, back, representative64, raw_count
  integer(int64) :: bits
  integer, allocatable :: occupation(:), saved(:), order(:)
  integer(basis_int), allocatable :: queries(:), sorted(:), missing(:)
  real(8) :: weight

  call get_command_argument(1,mode)
  select case(trim(mode))
  case('ranks')
    read(*,*) NOS,NODmax,query_count,missing_count
    call initialize_spin_half()
    allocate(queries(query_count),sorted(query_count),order(query_count),missing(missing_count))
    read(*,*) queries
    if(missing_count>0)read(*,*) missing
    allocate(occupation(NODmax),saved(NODmax))
    raw_count=raw_basis_dimension()
    write(*,'(a,1x,i0)')'RAW_COUNT',raw_count
    write(*,'(a,3(1x,i0))')'KIND_BITS',storage_size(rank),storage_size(narrow),storage_size(0)
    do i=1,query_count
      rank=queries(i)
      occupation=list_fly(rank,NODmax,NODmin,NOS)
      saved=occupation
      back=inv_list(occupation,NODmax)
      call representative_SQ(NODmax,representative64,ell,occupation)
      if(any(occupation/=saved))error stop 'Identity changed an occupation'
      if(any(ell/=1))error stop 'Identity returned a nonidentity word'
      call checkstate_SQ(rank,weight,NODmax,NODmin,0.0d0,0.0d0,0.0d0,0.0d0,0.0d0,0.0d0)
      if(weight/=1.0d0)error stop 'Identity checkstate normalization is not one'
      if(rank<=int(huge(narrow),basis_int))then
        narrow=checked_index(rank,'Small-rank wrapper test')
        occupation=list_fly(narrow,NODmax,NODmin,NOS)
        if(any(occupation/=saved))error stop 'int32 list_fly wrapper changed an occupation'
        call representative_SQ(NODmax,representative32,ell,occupation)
        if(int(representative32,basis_int)/=rank)error stop 'int32 representative wrapper changed a rank'
        call checkstate_SQ(narrow,weight,NODmax,NODmin,0.0d0,0.0d0,0.0d0,0.0d0,0.0d0,0.0d0)
        if(weight/=1.0d0)error stop 'int32 checkstate wrapper changed normalization'
      end if
      write(*,'(a,3(1x,i0),*(1x,i0))')'STATE',rank,back,representative64,saved
    end do
    sorted=queries
    do i=1,query_count
      order(i)=i
    end do
    if(query_count>1)call qsort_w_order(sorted,order,1,query_count)
    do i=1,query_count
      write(*,'(a,3(1x,i0))')'SORT',i,sorted(i),order(i)
      call findstate(queries(i),sorted,position,query_count)
      write(*,'(a,2(1x,i0))')'FIND',queries(i),position
    end do
    do i=1,missing_count
      call findstate(missing(i),sorted,position,query_count)
      write(*,'(a,2(1x,i0))')'MISS',missing(i),position
    end do
  case('count')
    read(*,*) NOS,NODmax
    call initialize_spin_half()
    write(*,'(a,1x,i0)')'RAW_COUNT',raw_basis_dimension()
  case('narrow')
    read(*,*) rank
    narrow=checked_index(rank,'Integer regression narrowing')
    write(*,'(a,1x,i0)')'NARROW',narrow
  case('legacy-representative')
    read(*,*) NOS,NODmax,rank
    call initialize_spin_half()
    allocate(occupation(NODmax))
    occupation=list_fly(rank,NODmax,NODmin,NOS)
    call representative_SQ(NODmax,representative32,ell,occupation)
    write(*,'(a,1x,i0)')'LEGACY_REPRESENTATIVE',representative32
  case('identity-basis')
    read(*,*) NOS,NODmax
    call initialize_spin_half()
    call allocate_lists_omp_SQ()
    write(*,'(a,1x,i0)')'BASIS_COUNT',THS
  case('basis')
    ! Same bounded-occupation fixture input as tests/lex_basis, but only
    ! retained representatives are written. Never enumerate/dump raw states.
    read(*,*) NOS,NODmin,NODmax
    read(*,*) periods
    read(*,*) momenta
    allocate(local_NODmax(NOS),local_spin(NOS))
    read(*,*) local_NODmax
    local_spin=0.5d0*dble(local_NODmax)
    call allocate_shifts()
    read(*,*) shift_1
    read(*,*) shift_2
    read(*,*) shift_3
    read(*,*) shift_4
    read(*,*) shift_5
    read(*,*) shift_6
    L1=periods(1);L2=periods(2);L3=periods(3)
    L4=periods(4);L5=periods(5);L6=periods(6)
    M1=momenta(1);M2=momenta(2);M3=momenta(3)
    M4=momenta(4);M5=momenta(5);M6=momenta(6)
    PI=acos(-1.0d0)
    rk1=2*PI*M1/L1;rk2=2*PI*M2/L2;rk3=2*PI*M3/L3
    rk4=2*PI*M4/L4;rk5=2*PI*M5/L5;rk6=2*PI*M6/L6
    call get_cum_ltd_rep_combination(NOS,NODmax,NODmin,local_NODmax)
    raw_count=raw_basis_dimension()
    ! THS is exclusively a reduced dimension. Starting it at zero catches
    ! accidental reliance on a default-INTEGER copy of the raw dimension.
    THS=0
    actual_team=0
    !$omp parallel
    !$omp single
    actual_team=omp_get_num_threads()
    !$omp end single
    !$omp end parallel
    call allocate_lists_omp_SQ()
    open(newunit=unit,file='basis.dat',status='replace')
    do i=1,THS
      bits=transfer(list_r(i),bits)
      write(unit,'(i0,1x,z16.16)')list_s(i),bits
    end do
    close(unit)
    write(*,'(a,1x,i0)')'RAW_COUNT',raw_count
    write(*,'(a,1x,i0)')'BASIS_COUNT',THS
    write(*,'(a,1x,i0)')'MAX_RANK',maxval(list_s)
    write(*,'(a,1x,i0)')'ACTUAL_TEAM',actual_team
  case default
    error stop 'Use ranks, count, narrow, legacy-representative, identity-basis, or basis'
  end select

contains

  subroutine allocate_shifts()
    allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS), &
      shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
  end subroutine allocate_shifts

  subroutine initialize_spin_half()
    NODmin=NODmax
    THS=0
    allocate(local_NODmax(NOS),local_spin(NOS))
    local_NODmax=1
    local_spin=0.5d0
    call allocate_shifts()
    do j=0,NOS
      shift_1(j)=j;shift_2(j)=j;shift_3(j)=j
      shift_4(j)=j;shift_5(j)=j;shift_6(j)=j
    end do
    L1=1;L2=1;L3=1;L4=1;L5=1;L6=1
    M1=0;M2=0;M3=0;M4=0;M5=0;M6=0
    rk1=0;rk2=0;rk3=0;rk4=0;rk5=0;rk6=0
    call get_cum_ltd_rep_combination(NOS,NODmax,NODmin,local_NODmax)
  end subroutine initialize_spin_half
end program rank_driver
