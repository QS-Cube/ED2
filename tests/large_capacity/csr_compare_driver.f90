! Benchmark-only cubic J=1, spin-1/2, fixed-population Gamma/full-Oh driver.
! No raw-space vectors, dense Hamiltonian, or solver timing are allocated.
program csr_compare_driver
  use iso_fortran_env, only: int64, real64, output_unit
  use omp_lib, only: omp_get_wtime, omp_get_num_threads, omp_get_thread_num, &
    omp_get_place_num, omp_get_num_places
  use ed2_kinds, only: basis_int, offset_int
  use input_param
  use state_lists, only: get_cum_ltd_rep_combination, raw_basis_dimension, allocate_lists_omp_SQ
  use ham2vec, only: make_wk_loc_and_ele, ham_to_vec_wave_vector, &
    csr_rowptr, csr_target, csr_coeff, wk_loc, wk_ele
  implicit none
  integer :: length, flips, blocks, reps, x, y, z, a, b, edge, i, k, q, unit, ios, team
  integer(offset_int) :: entries
  integer(basis_int) :: raw
  integer, allocatable :: thread_places(:)
  real(real64) :: started, basis_seconds, cache_seconds, elapsed, analytic_error, energy, norm
  complex(real64), allocatable :: vector(:), result(:)

  read(*,*) length, flips, blocks, reps
  if(length<3.or.length>16.or.flips<0.or.flips>6.or.blocks<1.or.reps<1) &
    error stop 'Unsupported benchmark case'
  NOS=length**3
  NODmin=flips; NODmax=flips
  allocate(local_NODmax(NOS),local_spin(NOS))
  local_NODmax=1; local_spin=0.5_real64
  allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS), &
    shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
  read(*,*) shift_1
  read(*,*) shift_2
  read(*,*) shift_3
  read(*,*) shift_4
  read(*,*) shift_5
  read(*,*) shift_6
  L1=length; L2=length; L3=length; L4=4; L5=2; L6=6
  M1=0; M2=0; M3=0; M4=0; M5=0; M6=0
  PI=acos(-1.0_real64)
  rk1=0; rk2=0; rk3=0; rk4=0; rk5=0; rk6=0
  allocate(explist(L1,L2,L3,L4,L5,L6))
  explist=(1.0_real64,0.0_real64)
  NO_one=0; NO_two=3*NOS
  allocate(p_one(0),hvec(3,0),p_two(2,NO_two),Jint(9,NO_two))
  Jint=0.0_real64; Jint(1:3,:)=1.0_real64
  edge=0
  do z=0,length-1
    do y=0,length-1
      do x=0,length-1
        a=site(x,y,z)
        do k=1,3
          select case(k)
          case(1); b=site(x+1,y,z)
          case(2); b=site(x,y+1,z)
          case(3); b=site(x,y,z+1)
          end select
          edge=edge+1
          p_two(:,edge)=[min(a,b),max(a,b)]
        end do
      end do
    end do
  end do
  if(edge/=NO_two)error stop 'Benchmark bond count differs'
  wk_dim=-1
  ! At most six hops per flipped spin, plus one diagonal record. This
  ! bound is specific to this fixed-population nearest-neighbour model.
  MNTE=6*flips
  ALG=1
  team=0
  !$omp parallel
  !$omp single
  team=omp_get_num_threads()
  allocate(thread_places(team))
  !$omp end single
  thread_places(omp_get_thread_num()+1)=omp_get_place_num()
  !$omp end parallel
  write(*,'(a,i0)')'BENCH_ACTUAL_THREADS ',team
  write(*,'(a,i0)')'BENCH_NUM_PLACES ',omp_get_num_places()
  write(*,'(a,*(i0,1x))')'BENCH_THREAD_PLACES ',thread_places
  write(*,'(a)')'BENCH_PHASE basis'
  flush(output_unit)
  started=omp_get_wtime()
  call get_cum_ltd_rep_combination(NOS,NODmax,NODmin,local_NODmax)
  raw=raw_basis_dimension()
  THS=0
  call allocate_lists_omp_SQ()
  basis_seconds=omp_get_wtime()-started
  if(THS<1)error stop 'Benchmark empty reduced basis'
  write(*,'(a)')'BENCH_PHASE cache'
  flush(output_unit)
  started=omp_get_wtime()
  call make_wk_loc_and_ele(THS)
  cache_seconds=omp_get_wtime()-started
  if(allocated(wk_loc).or.allocated(wk_ele))error stop 'Benchmark requires CSR-only storage'
  if(.not.allocated(csr_rowptr).or..not.allocated(csr_target).or..not.allocated(csr_coeff)) &
    error stop 'Benchmark missing CSR'
  entries=size(csr_coeff,kind=offset_int)
  if(csr_rowptr(1)/=1_offset_int.or.csr_rowptr(THS+1)/=entries+1_offset_int) &
    error stop 'Benchmark CSR endpoints differ'
  if(size(csr_target,kind=offset_int)/=entries)error stop 'Benchmark CSR arrays differ'
  if(any(csr_target<1).or.any(csr_target>THS))error stop 'Benchmark CSR target out of range'
  if(any(csr_rowptr(2:)-csr_rowptr(:THS)<1))error stop 'Benchmark missing diagonal record'
  allocate(vector(THS),result(THS))

  ! Projection of the uniform fixed-population state has coefficients
  ! proportional to 1/list_r. Its exact Heisenberg eigenvalue is 3*N/4.
  vector=cmplx(1.0_real64/list_r,0.0_real64,real64)
  norm=sqrt(sum(abs(vector)**2))
  vector=vector/norm
  call ham_to_vec_wave_vector(result,vector,THS,NODmax,NODmin,list_s,list_r,explist)
  energy=0.75_real64*NOS
  analytic_error=maxval(abs(result-energy*vector))
  if(.not.(analytic_error<=1.0e-10_real64*max(1.0_real64,energy))) &
    error stop 'Benchmark analytic-state eigenvalue mismatch'

  call set_vector(1)
  call ham_to_vec_wave_vector(result,vector,THS,NODmax,NODmin,list_s,list_r,explist)
  write(*,'(a)')'BENCH_PHASE hx'
  flush(output_unit)
  do q=1,blocks
    started=omp_get_wtime()
    do k=1,reps
      call ham_to_vec_wave_vector(result,vector,THS,NODmax,NODmin,list_s,list_r,explist)
    end do
    elapsed=omp_get_wtime()-started
    write(*,'(a,i0,1x,es25.16)')'BENCH_HX_BLOCK ',q,elapsed
  end do
  ! Native full-array proofs are outside all measured intervals.
  open(newunit=unit,file='basis.bin',access='stream',form='unformatted',status='new',iostat=ios)
  call check_io('open basis')
  write(unit,iostat=ios)list_s,list_r
  call check_io('write basis')
  close(unit,iostat=ios)
  call check_io('close basis')
  open(newunit=unit,file='csr.bin',access='stream',form='unformatted',status='new',iostat=ios)
  call check_io('open CSR')
  write(unit,iostat=ios)csr_rowptr,csr_target,csr_coeff
  call check_io('write CSR')
  close(unit,iostat=ios)
  call check_io('close CSR')
  open(newunit=unit,file='hx.bin',access='stream',form='unformatted',status='new',iostat=ios)
  call check_io('open Hx')
  do q=1,2
    call set_vector(q)
    call ham_to_vec_wave_vector(result,vector,THS,NODmax,NODmin,list_s,list_r,explist)
    write(unit,iostat=ios)result
    call check_io('write Hx')
  end do
  close(unit,iostat=ios)
  call check_io('close Hx')
  write(*,'(a,i0)')'BENCH_RAW_DIMENSION ',raw
  write(*,'(a,i0)')'BENCH_DIMENSION ',THS
  write(*,'(a,i0)')'BENCH_MAX_RAW_RANK ',maxval(list_s)
  write(*,'(a,i0)')'BENCH_RECORDS ',entries
  write(*,'(a,i0)')'BENCH_ROW_MIN ',minval(csr_rowptr(2:)-csr_rowptr(:THS))
  write(*,'(a,i0)')'BENCH_ROW_MAX ',maxval(csr_rowptr(2:)-csr_rowptr(:THS))
  write(*,'(a,es25.16)')'BENCH_BASIS_SECONDS ',basis_seconds
  write(*,'(a,es25.16)')'BENCH_CACHE_SECONDS ',cache_seconds
  write(*,'(a,es25.16)')'BENCH_ANALYTIC_ERROR ',analytic_error
  write(*,'(a,es25.16)')'BENCH_HX_CHECKSUM ',sum(abs(result))
  write(*,'(a)')'ED2_CSR_COMPARE_NATIVE_PASS'
contains
  integer function site(x,y,z)
    integer,intent(in)::x,y,z
    site=1+modulo(x,length)+length*(modulo(y,length)+length*modulo(z,length))
  end function site
  subroutine check_io(context)
    character(*),intent(in)::context
    if(ios/=0)then
      write(*,'(a,a,i0)')'Benchmark I/O failed: ',context,ios
      error stop 'Benchmark proof I/O failed'
    end if
  end subroutine check_io
  subroutine set_vector(number)
    integer,intent(in)::number
    integer(int64)::ordinal
    do i=1,THS
      ordinal=int(i,int64)
      if(number==1)then
        vector(i)=cmplx(real(modulo(ordinal*31_int64,103_int64)-51_int64,real64)/103.0_real64, &
          real(modulo(ordinal*43_int64,97_int64)-48_int64,real64)/97.0_real64,real64)
      else
        vector(i)=cmplx(real(modulo(ordinal*37_int64,113_int64)-56_int64,real64)/113.0_real64, &
          real(modulo(ordinal*23_int64,89_int64)-44_int64,real64)/89.0_real64,real64)
      end if
    end do
  end subroutine set_vector
end program csr_compare_driver
