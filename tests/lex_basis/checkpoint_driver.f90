program checkpoint_driver
  use iso_fortran_env, only: int64
  use omp_lib
  use input_param
  use state_lists
  use ham2vec, only: make_full_hamiltonian,make_wk_loc_and_ele,ham_to_vec_wave_vector
  implicit none
  integer :: i,j,k,l,m,q,u,raw_count,actual_team,t,ell(6),matrix_flag
  integer :: periods(6),momenta(6)
  character(32) :: command,index_text
  character(500) :: checkpoint_name
  integer :: requested,write_first,write_last
  integer,allocatable :: n(:)
  real(8) :: r
  integer(int64) :: bits
  complex(8),allocatable :: ham(:,:),cached(:,:),vin(:),vout(:)
  read(*,*) NOS,NODmin,NODmax
  read(*,*) periods
  read(*,*) momenta
  allocate(local_NODmax(NOS),local_spin(NOS))
  read(*,*)local_NODmax
  local_spin=0.5d0*dble(local_NODmax)
  allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS), &
    shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
  read(*,*)shift_1
  read(*,*)shift_2
  read(*,*)shift_3
  read(*,*)shift_4
  read(*,*)shift_5
  read(*,*)shift_6
  L1=periods(1);L2=periods(2);L3=periods(3)
  L4=periods(4);L5=periods(5);L6=periods(6)
  M1=momenta(1);M2=momenta(2);M3=momenta(3)
  M4=momenta(4);M5=momenta(5);M6=momenta(6)
  PI=acos(-1.0d0)
  rk1=2*PI*M1/L1;rk2=2*PI*M2/L2;rk3=2*PI*M3/L3
  rk4=2*PI*M4/L4;rk5=2*PI*M5/L5;rk6=2*PI*M6/L6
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
  FILE_wf='./'
  call get_command_argument(1,command)
  call get_command_argument(2,index_text)
  requested=1
  if(len_trim(index_text)>0)read(index_text,*)requested
  if(trim(command)=='read')then
    re_wf=1
    call read_wf(THS,requested,requested,2)
    if(.not.all(real8_is_finite(real(psi(:,requested),8))))error stop 'Bad readback'
  else
    allocate(psi(THS,2),ene(2))
    do j=1,2
      do i=1,THS
        psi(i,j)=cmplx(real(i+10*j,8),real(j-i,8),kind=8)
      end do
    end do
    ene=[-1.0d0,-0.5d0]
    if(trim(command)=='legacy')then
      do j=1,2
        write(checkpoint_name,'(a,i0,a)')'./wf',j,'.bin'
        open(newunit=u,file=trim(checkpoint_name),status='replace',form='unformatted')
        write(u)psi(:,j)
        close(u)
      end do
      ! Reproduce the legacy energy-file naming used by read_wf.
      write(checkpoint_name,'(A300,A10)')trim(adjustl(FILE_wf)),'energy.dat'
      open(newunit=u,file=trim(adjustl(checkpoint_name)),status='replace',form='formatted')
      do j=1,2
        write(u,'(2es24.15)')real(j,8),ene(j)
      end do
      close(u)
    else
      wr_wf=1
      write_first=1;write_last=2
      if(trim(command)=='write_one')then
        write_first=requested;write_last=requested
      end if
      call write_wf(THS,write_first,write_last,2,ene)
    end if
  end if
  write(*,'(a)')'CHECKPOINT_TEST_PASS'
end program checkpoint_driver
