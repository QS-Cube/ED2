! Synthetic capacity fixture; no lattice, particle count, or spin-basis
! enumeration. The real production cached H*x consumes a complex Hermitian
! circulant stencil. Two Fourier eigenvectors provide independent oracles.
! This exercises allocated storage, not a full physical ED2 eigensolve.
program capacity_csr_driver
  use iso_fortran_env, only: real64, output_unit
  use omp_lib, only: omp_get_wtime, omp_get_num_threads
  use ed2_kinds, only: index_int, basis_int, offset_int, checked_index, &
    checked_offset_add, checked_offset_product
  use input_param, only: wk_dim,L1,L2,L3,L4,L5,L6,real8_is_finite
  use ham2vec, only: csr_complex_cache,csr_rowptr,csr_target,csr_coeff,ham_to_vec_wave_vector
  implicit none
  integer(offset_int) :: dimension,entries,limit,payload,row,p,delta,target
  integer(index_int) :: dim
  integer :: width,k,mode,istat,team,ios,nonfinite
  character(len=80) :: arg
  integer(basis_int),allocatable :: ranks(:)
  real(real64),allocatable :: norms(:)
  complex(real64),allocatable :: vector(:),result(:)
  complex(real64) :: phases(1,1,1,1,1,1),wave(0:63),coefficient,rotation
  real(real64) :: theta,eigenvalue,maximum_error,started,build_s,hx_s,pi

  call get_command_argument(1,arg,status=ios)
  if(ios/=0.or.len_trim(arg)==0)error stop 'Missing dimension'
  read(arg,*,iostat=ios)dimension
  if(ios/=0)error stop 'Invalid dimension'
  call get_command_argument(2,arg,status=ios)
  if(ios/=0.or.len_trim(arg)==0)error stop 'Missing width'
  read(arg,*,iostat=ios)width
  if(ios/=0)error stop 'Invalid width'
  call get_command_argument(3,arg,status=ios)
  if(ios/=0.or.len_trim(arg)==0)error stop 'Missing payload limit'
  read(arg,*,iostat=ios)limit
  if(ios/=0.or.limit<1_offset_int)error stop 'Invalid payload limit'
  if(dimension<64_offset_int.or.modulo(dimension,64_offset_int)/=0) &
    error stop 'Dimension must be a positive multiple of 64'
  dim=checked_index(dimension,'Synthetic physical dimension')
  if(width<1.or.width>127.or.modulo(width,2)/=1)error stop 'Width must be odd and <=127'
  if(int(width,offset_int)>dimension)error stop 'Width exceeds dimension'
  entries=checked_offset_product(dimension,int(width,offset_int),'Synthetic CSR records')
  payload=checked_offset_add(checked_offset_product(dimension,48_offset_int,'Synthetic basis/vector bytes'), &
    checked_offset_product(checked_offset_add(dimension,1_offset_int,'Synthetic rowptr extent'), &
      8_offset_int,'Synthetic rowptr bytes'),'Synthetic base bytes')
  payload=checked_offset_add(payload,checked_offset_product(entries,20_offset_int,'Synthetic CSR bytes'), &
    'Synthetic total bytes')
  if(payload>limit)error stop 'Synthetic array payload exceeds declared cap before allocation'
  write(*,'(a,i0)')'CAPACITY_DIMENSION ',dimension
  write(*,'(a,i0)')'CAPACITY_RECORDS ',entries
  write(*,'(a,i0)')'CAPACITY_PAYLOAD_BYTES ',payload
  write(*,'(a)')'CAPACITY_PHASE allocate'
  flush(output_unit)
  allocate(csr_rowptr(dimension+1_offset_int),csr_target(entries),csr_coeff(entries), &
    ranks(dimension),norms(dimension),vector(dimension),result(dimension),stat=istat)
  if(istat/=0)error stop 'Synthetic physical allocation failed'
  team=0
  !$omp parallel
  !$omp single
  team=omp_get_num_threads()
  !$omp end single
  !$omp end parallel
  write(*,'(a,i0)')'CAPACITY_ACTUAL_THREADS ',team
  write(*,'(a)')'CAPACITY_PHASE initialize'
  flush(output_unit)
  started=omp_get_wtime()
  !$omp parallel do schedule(static) private(row,p,k,delta,target,coefficient)
  do row=1_offset_int,dimension
    ranks(row)=row
    norms(row)=1.0_real64
    p=(row-1_offset_int)*int(width,offset_int)+1_offset_int
    csr_rowptr(row)=p
    csr_target(p)=int(row,index_int)
    csr_coeff(p)=(3.0_real64,0.0_real64)
    do k=1,(width-1)/2
      delta=int(k,offset_int)
      coefficient=cmplx(scale(1.0_real64,-(1+modulo(k,4))), &
        scale(1.0_real64,-(2+modulo(k,3))),real64)
      target=1_offset_int+modulo(row-1_offset_int+delta,dimension)
      csr_target(p+2_offset_int*delta-1_offset_int)=int(target,index_int)
      csr_coeff(p+2_offset_int*delta-1_offset_int)=coefficient
      target=1_offset_int+modulo(row-1_offset_int-delta,dimension)
      csr_target(p+2_offset_int*delta)=int(target,index_int)
      csr_coeff(p+2_offset_int*delta)=conjg(coefficient)
    end do
    vector(row)=(0.0_real64,0.0_real64)
    result(row)=(0.0_real64,0.0_real64)
  end do
  !$omp end parallel do
  csr_rowptr(dimension+1_offset_int)=entries+1_offset_int
  build_s=omp_get_wtime()-started
  if(size(csr_target,kind=offset_int)/=entries.or.size(csr_coeff,kind=offset_int)/=entries) &
    error stop 'Physical CSR extent mismatch'
  if(csr_rowptr(dimension+1_offset_int)/=entries+1_offset_int)error stop 'Physical terminal offset mismatch'
  csr_complex_cache=.true.
  wk_dim=dim
  L1=1; L2=1; L3=1; L4=1; L5=1; L6=1
  phases=(1.0_real64,0.0_real64)
  pi=acos(-1.0_real64)
  do mode=1,7,6
    theta=2.0_real64*pi*real(mode,real64)/64.0_real64
    do k=0,63
      wave(k)=cmplx(cos(theta*real(k,real64)),sin(theta*real(k,real64)),real64)
    end do
    eigenvalue=3.0_real64
    do k=1,(width-1)/2
      coefficient=cmplx(scale(1.0_real64,-(1+modulo(k,4))), &
        scale(1.0_real64,-(2+modulo(k,3))),real64)
      rotation=cmplx(cos(theta*real(k,real64)),sin(theta*real(k,real64)),real64)
      eigenvalue=eigenvalue+2.0_real64*real(coefficient*rotation,real64)
    end do
    !$omp parallel do schedule(static) private(row)
    do row=1_offset_int,dimension
      vector(row)=wave(int(modulo(row-1_offset_int,64_offset_int)))
    end do
    !$omp end parallel do
    write(*,'(a,i0)')'CAPACITY_PHASE hx_mode_',mode
    flush(output_unit)
    started=omp_get_wtime()
    call ham_to_vec_wave_vector(result,vector,dim,0,0,ranks,norms,phases)
    hx_s=omp_get_wtime()-started
    maximum_error=0.0_real64
    nonfinite=0
    !$omp parallel do schedule(static) private(row) reduction(max:maximum_error,nonfinite)
    do row=1_offset_int,dimension
      if(.not.real8_is_finite(real(result(row),real64)).or..not.real8_is_finite(aimag(result(row))))then
        nonfinite=1
      else
        maximum_error=max(maximum_error,abs(result(row)-eigenvalue*vector(row)))
      end if
    end do
    !$omp end parallel do
    ! No tolerance depends on D or the available RAM; each row has <=127 terms.
    if(nonfinite/=0.or..not.(maximum_error<=2.0e-12_real64))error stop 'Synthetic Fourier Hx oracle mismatch'
    write(*,'(a,i0,1x,es24.15,1x,es24.15)')'CAPACITY_MODE_PASS ',mode,hx_s,maximum_error
    flush(output_unit)
  end do
  write(*,'(a,es24.15)')'CAPACITY_BUILD_SECONDS ',build_s
  write(*,'(a)')'ED2_SYNTHETIC_CAPACITY_PASS'
end program capacity_csr_driver
