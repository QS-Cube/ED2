program basis_driver
  use iso_fortran_env, only: int64
  use omp_lib
  use input_param
  use state_lists
  implicit none
  integer :: i, j, u, raw_count, actual_team, samples, rank, t, ell(6)
  integer :: periods(6), momenta(6)
  character(len=32) :: command
  integer, allocatable :: n(:)
  real(8) :: r
  integer(int64) :: bits
  read(*,*) NOS,NODmin,NODmax
  read(*,*) periods
  read(*,*) momenta
  allocate(local_NODmax(NOS),local_spin(NOS))
  read(*,*) local_NODmax
  local_spin=0.5d0*dble(local_NODmax)
  allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS),&
    shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
  read(*,*) shift_1
  read(*,*) shift_2
  read(*,*) shift_3
  read(*,*) shift_4
  read(*,*) shift_5
  read(*,*) shift_6
  L1=periods(1); L2=periods(2); L3=periods(3)
  L4=periods(4); L5=periods(5); L6=periods(6)
  M1=momenta(1); M2=momenta(2); M3=momenta(3)
  M4=momenta(4); M5=momenta(5); M6=momenta(6)
  PI=acos(-1.0d0)
  rk1=2*PI*M1/L1; rk2=2*PI*M2/L2; rk3=2*PI*M3/L3
  rk4=2*PI*M4/L4; rk5=2*PI*M5/L5; rk6=2*PI*M6/L6
  call get_cum_ltd_rep_combination(NOS,NODmax,NODmin,local_NODmax)
  if(NODmax==0)then
    THS=1
  else
    THS=int(cum_ltd_rep_combination(NOS,NODmax))
  end if
  raw_count=THS
  actual_team=0
  !$omp parallel
  !$omp single
  actual_team=omp_get_num_threads()
  !$omp end single
  !$omp end parallel
  write(*,'(a,i0)')'TEST_ACTUAL_TEAM=',actual_team
  call allocate_lists_omp_SQ
  call get_command_argument(1,command)
  if(trim(command)=='--repeat-setup')then
    deallocate(list_s,list_r)
    THS=raw_count
    call allocate_lists_omp_SQ
  end if
  open(newunit=u,file='basis.dat',status='replace')
  do i=1,THS
    bits=transfer(list_r(i),bits)
    write(u,'(i0,1x,z16.16)')list_s(i),bits
  end do
  close(u)
  allocate(n(NODmax))
  open(newunit=u,file='raw.dat',status='replace')
  do i=1,raw_count
    call checkstate_SQ(i,r,NODmax,NODmin,rk1,rk2,rk3,rk4,rk5,rk6)
    bits=transfer(r,bits)
    n=list_fly(i,NODmax,NODmin,NOS)
    write(u,'(i0,1x,z16.16,*(1x,i0))')i,bits,n
  end do
  close(u)
  samples=min(raw_count,1025)
  open(newunit=u,file='representative.dat',status='replace')
  do i=0,samples-1
    rank=1
    if(samples>1)rank=1+int(int(raw_count-1,int64)*int(i,int64)/int(samples-1,int64))
    n=list_fly(rank,NODmax,NODmin,NOS)
    call representative_SQ(NODmax,t,ell,n)
    write(u,'(2(i0,1x),6(i0,1x),*(i0,1x))')rank,t,ell,n
  end do
  close(u)
  open(newunit=u,file='summary.txt',status='replace')
  write(u,'(a,i0)')'raw_count=',raw_count
  write(u,'(a,i0)')'basis_count=',THS
  write(u,'(a,i0)')'actual_team=',actual_team
  close(u)
end program basis_driver
