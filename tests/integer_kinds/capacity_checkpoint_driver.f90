! Exercise production bounded checkpoint I/O with arbitrary int64 coordinates.
! This fixture is not a physical large Hilbert-space construction.
program capacity_checkpoint_driver
  use input_param
  implicit none
  character(len=32) :: action,argument
  integer(index_int) :: d
  integer(offset_int) :: row
  integer :: j,ios
  complex(8) :: expected
  call get_command_argument(1,action)
  call get_command_argument(2,argument)
  read(argument,*,iostat=ios)d
  if(ios/=0.or.d<1.or.d>200000)error stop 'Fixture dimension outside safe range'
  call get_command_argument(3,representative_convention)
  if(trim(representative_convention)/='lex-v1'.and.trim(representative_convention)/='colex-v1') &
    error stop 'Fixture convention invalid'
  NOS=5;NODmin=1;NODmax=3;THS=d;FILE_wf='./'
  allocate(local_NODmax(NOS),local_spin(NOS),list_s(d),list_r(d))
  allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS), &
    shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
  local_NODmax=2;local_spin=1.0d0
  shift_1=[(j,j=0,NOS)]
  shift_2=shift_1;shift_3=shift_1;shift_4=shift_1;shift_5=shift_1;shift_6=shift_1
  do row=1_offset_int,int(d,offset_int)
    list_s(row)=2147483647_basis_int+row
    list_r(row)=1.0d0+real(mod(row,17_offset_int),8)/128.0d0
  end do
  if(trim(action)=='write')then
    allocate(psi(d,1),ene(1))
    do row=1_offset_int,int(d,offset_int)
      psi(row,1)=coefficient(row)
    end do
    ene=-1.25d0;wr_wf=1
    call write_wf(d,1,1,1,ene)
  else if(trim(action)=='read-basis')then
    call verify_basis_provenance(d)
  else if(trim(action)=='read')then
    re_wf=1
    call read_wf(d,1,1,1)
    do row=1_offset_int,int(d,offset_int)
      expected=coefficient(row)
      if(psi(row,1)/=expected)error stop 'V3 coefficient roundtrip mismatch'
    end do
    if(ene(1)/=-1.25d0)error stop 'V3 energy mismatch'
  else
    error stop 'Unknown fixture action'
  end if
  print '(a)', 'ED2_CAPACITY_CHECKPOINT_PASS'
contains
  pure complex(8) function coefficient(i) result(z)
    integer(offset_int),intent(in)::i
    z=cmplx(real(mod(i,257_offset_int),8)/256.0d0, &
      -real(mod(i,131_offset_int),8)/128.0d0,8)
  end function coefficient
end program capacity_checkpoint_driver
