! Small I/O fixture: two retained coordinates in a large raw spin-half space.
! No raw-space vector or matrix is allocated.
program checkpoint_integer_driver
  use ed2_kinds, only: basis_int
  use input_param
  implicit none
  integer :: i
  character(len=32) :: command, convention, coordinates
  complex(8), parameter :: expected(2)=[(0.25d0,-0.5d0),(0.75d0,0.125d0)]

  call get_command_argument(1,command)
  call get_command_argument(2,convention)
  call get_command_argument(3,coordinates)
  if(trim(convention)/='colex-v1'.and.trim(convention)/='lex-v1')error stop 'Bad test convention'
  representative_convention=convention
  NOS=67
  NODmin=29
  NODmax=29
  THS=2
  FILE_wf='./'
  allocate(local_NODmax(NOS),local_spin(NOS),list_s(THS),list_r(THS))
  allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS), &
    shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
  local_NODmax=1
  local_spin=0.5d0
  shift_1=[(i,i=0,NOS)]
  shift_2=shift_1;shift_3=shift_1;shift_4=shift_1;shift_5=shift_1;shift_6=shift_1
  list_s=[1_basis_int,2_basis_int]
  select case(trim(coordinates))
  case('low')
  case('high')
    ! Low 32 bits equal 2, so narrowing the current rank would incorrectly
    ! accept a V1 checkpoint containing coordinate 2.
    list_s(2)=4294967298_basis_int
  case('wide')
    list_s(2)=7886597962249166160_basis_int ! C(67,29), still representable in int64
  case default
    error stop 'Bad test coordinates'
  end select
  list_r=[1.0d0,sqrt(2.0d0)]
  if(trim(command)=='write')then
    allocate(psi(THS,1),ene(1))
    psi(:,1)=expected
    ene=-1.25d0
    wr_wf=1
    call write_wf(THS,1,1,1,ene)
  else if(trim(command)=='read')then
    re_wf=1
    call read_wf(THS,1,1,1)
    if(any(psi(:,1)/=expected))error stop 'Coefficient roundtrip mismatch'
    if(ene(1)/=-1.25d0)error stop 'Energy roundtrip mismatch'
  else
    error stop 'Bad test command'
  end if
  write(*,'(a)')'CHECKPOINT_INTEGER_PASS'
end program checkpoint_integer_driver
