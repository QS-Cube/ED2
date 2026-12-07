! Independent two-vector observable regression:
! Column 1 is fully polarized, while column 2 has the first site down.
! Reusing the first state's visited-site bitmap would leave column 2 blank. A visited-orbit bitmap shared between
! eigenvectors incorrectly leaves the second set uncomputed.
program audit_multivector_local_mag
  use input_param, only: NOS,NODmax,NODmin,L1,L2,L3,L4,L5,L6, &
    local_spin,local_NODmax,list_s,list_r,explist,OUTDIR, &
    shift_1,shift_2,shift_3,shift_4,shift_5,shift_6,NO_two_cf,p_two_cf,swap_list
  use state_lists, only: get_cum_ltd_rep_combination
  use get_expectation_values, only: get_lm,get_cf
  implicit none
  complex(8) :: vectors(3,3)
  real(8) :: observed(3,3)
  integer :: i, site, unit, io_status

  NOS=2
  NODmin=0
  NODmax=1
  L1=1; L2=1; L3=1; L4=1; L5=1; L6=1
  allocate(local_spin(2),local_NODmax(2),list_s(3),list_r(3), &
    explist(1,1,1,1,1,1),shift_1(0:2),shift_2(0:2), &
    shift_3(0:2),shift_4(0:2),shift_5(0:2),shift_6(0:2))
  local_spin=0.5d0
  local_NODmax=1
  list_s=[1,2,3]
  list_r=1.0d0
  explist=(1.0d0,0.0d0)
  shift_1=[0,1,2]
  shift_2=shift_1; shift_3=shift_1
  shift_4=shift_1; shift_5=shift_1; shift_6=shift_1
  call get_cum_ltd_rep_combination(NOS,NODmax,NODmin,local_NODmax)

  vectors=(0.0d0,0.0d0)
  vectors(1,1)=(1.0d0,0.0d0)
  vectors(2,2)=(1.0d0,0.0d0)
  ! A normalized (to machine precision) vector with tiny, normal
  ! real amplitudes of opposite sign. Its nonzero transverse moments
  ! and mixed Cartesian/ladder correlations exercise three-digit exponents.
  vectors(1,3)=(1.0d0,0.0d0)
  vectors(2,3)=(-1.0d-200,0.0d0)
  vectors(3,3)=(1.0d-200,0.0d0)
  OUTDIR='./'
  call get_lm(vectors,NODmax,NODmin,3,3,NOS)

  open(newunit=unit,file='local_mag.dat',status='old',action='read',iostat=io_status)
  if(io_status/=0)error stop 'Missing two-vector local_mag.dat'
  do i=1,NOS
    read(unit,*,iostat=io_status) site,observed(:,1),observed(:,2),observed(:,3)
    if(io_status/=0)error stop 'Malformed two-vector magnetization row'
    if(site/=i)error stop 'Wrong site ordering in two-vector magnetization'
    if(any(abs(observed(1:2,1:2))>1.0d-12)) &
      error stop 'Unexpected transverse local magnetization'
    if(abs(observed(3,1)-0.5d0)>1.0d-12) &
      error stop 'Incorrect magnetization for the polarized state'
    if(i==1)then
      if(abs(observed(3,2)+0.5d0)>1.0d-12) &
        error stop 'Incorrect second-state magnetization at the down-spin site'
    else
      if(abs(observed(3,2)-0.5d0)>1.0d-12) &
        error stop 'Incorrect second-state magnetization at the up-spin site'
    end if
  end do
  read(unit,*,iostat=io_status) site
  if(io_status>=0)error stop 'Unexpected extra magnetization row'
  close(unit)
  ! Test both the ordinary and swapped pair-output branches. The second
  ! requested pair is stored in sorted order with the swap flag set.
  NO_two_cf=2
  allocate(p_two_cf(2,2),swap_list(2))
  p_two_cf(:,1)=[1,2]; p_two_cf(:,2)=[1,2]
  swap_list=[.false.,.true.]
  call get_cf(vectors(:,3:3),NODmax,NODmin,3,1)
  print *, 'AUDIT_MULTIVECTOR_LOCAL_MAG_PASS'
end program audit_multivector_local_mag
