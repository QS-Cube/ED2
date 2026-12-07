! Round-trip every coefficient of 3 or 12 four-component wavefunctions.
! Compile with -fcheck=all to also exercise reading spaces smaller than 10.
program audit_wavefunction_io
  use input_param, only: psi,ene,FILE_wf,OUTDIR,wr_wf,re_wf,write_wf,read_wf,write_index_ene
  use input_param, only: NOS,NODmin,NODmax,local_NODmax,local_spin,list_s,list_r, &
    shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
  implicit none
  integer, parameter :: dim=4
  integer :: nvec,i,j
  character(16) :: arg
  character(64) :: name
  complex(8), allocatable :: expected(:,:)
  real(8), allocatable :: energies(:)
  logical :: exists
  call get_command_argument(1,arg)
  read(arg,*)nvec
  ! Identity symmetry on two spin-1/2 sites spans four raw coordinates.
  NOS=2
  NODmin=0
  NODmax=2
  allocate(local_NODmax(NOS),local_spin(NOS),list_s(dim),list_r(dim))
  allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS),shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
  local_NODmax=1
  local_spin=0.5d0
  list_s=[1,2,3,4]
  list_r=1.0d0
  shift_1=[0,1,2]; shift_2=shift_1; shift_3=shift_1
  shift_4=shift_1; shift_5=shift_1; shift_6=shift_1
  allocate(psi(dim,nvec),ene(nvec),expected(dim,nvec),energies(nvec))
  do j=1,nvec
    do i=1,dim
      expected(i,j)=cmplx(dble(10*j+i),dble(j-i),8)/32.0d0
    end do
    energies(j)=dble(j)/16.0d0
  end do
  ! Normal binary64 values with three-digit exponents, both signs and zero.
  energies(1)=1.0d-200
  energies(2)=-1.0d200
  energies(3)=0.0d0
  psi=expected
  ene=energies
  FILE_wf='./'
  OUTDIR='./'
  call write_index_ene(ene,nvec)
  wr_wf=1
  re_wf=1
  call write_wf(dim,1,nvec,nvec,ene)
  do j=1,nvec
    write(name,'(A,I0,A)')'wf',j,'.bin'
    inquire(file=trim(name),exist=exists)
    if(.not.exists)error stop 'A distinct wavefunction filename is missing'
  end do
  deallocate(psi,ene)
  call read_wf(dim,1,nvec,nvec)
  if(any(psi/=expected))error stop 'Wavefunction round-trip changed coefficients'
  if(any(ene/=energies))error stop 'Wavefunction round-trip changed energies'
  print *, 'AUDIT_WAVEFUNCTION_IO_PASS'
end program audit_wavefunction_io
