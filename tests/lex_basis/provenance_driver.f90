program provenance_driver
  use iso_fortran_env, only: int64
  use omp_lib
  use input_param
  use state_lists
  use ham2vec, only: make_full_hamiltonian,make_wk_loc_and_ele,ham_to_vec_wave_vector
  implicit none
  integer :: i,j,k,l,m,q,u,raw_count,actual_team,t,ell(6),matrix_flag
  integer :: periods(6),momenta(6)
  character(32) :: command,mutation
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
  call get_command_argument(2,mutation)
  if(trim(command)=='write')then
    call write_basis_provenance(THS)
  else
    select case(trim(mutation))
    case('rank');list_s(1)=list_s(1)+1
    case('norm');list_r(1)=list_r(1)*1.01d0
    case('spin');local_spin(1)=local_spin(1)+0.5d0
    case('caps');local_NODmax(1)=local_NODmax(1)+1
    case('generator');shift_1(1)=mod(shift_1(1),NOS)+1
    case('sector');M1=M1+1
    end select
    call verify_basis_provenance(THS)
  end if
  write(*,'(a)')'PROVENANCE_TEST_PASS'
end program provenance_driver
