module input_param
  use iso_fortran_env, only: int64, file_storage_size
  use ed2_kinds, only: basis_int, offset_int, index_int, checked_offset_add, checked_offset_product, &
    require_memory_budget, require_allocation
  implicit none
  integer(index_int) :: NOS       ! number of sites
  integer(index_int) :: NODmax    ! Upper limit value for number of down spins
  integer(index_int) :: NODmin    ! Lower limit value for number of down spins
  integer :: NOV       ! Number of lowest eigenvectors used for computing static physical quantities.
  integer(index_int) :: THS       ! Reduced Hilbert-space dimension (LP64 matrix index)
  integer :: NO_one    ! number of one-body interactions
  integer :: NO_two    ! number of two-body interactions
  integer :: wk_dim    ! dimensions of the work array
  integer :: MNTE      ! Maximum number of transitional elements for a representative state
  integer :: ALG       ! 1:Conventional Lanczos,  2:Thick-Restarted Lanczos, 3:Full diagonalization
  integer, allocatable :: p_one(:)    ! locations of one-body interactions: p_one(1:NO_one)
  integer, allocatable :: p_two(:,:)  ! locations of two-body interactions: p_two(2,1:NO_two)
  real(8), allocatable :: Jint(:,:)   ! Jint(1:9 [Jx,Jy,Jz,Dx,Dy,Dz],1:NO_two)
  real(8), allocatable :: hvec(:,:)   ! magnetic_field(1:3[hx,hy,hz],1:NO_one)
  integer(index_int), allocatable :: local_NODmax(:)  ! local_NODmax(i) : NODmax for ith site
  real(8), allocatable :: local_spin(:)    ! local_spin(i)   : spin for ith site 
  !
  integer :: cal_lm ! flag for expectation values of local magnetizations
  !
  integer :: re_wf, wr_wf
  ! Written with checkpoints after the basis builder selects its convention.
  character(len=16) :: representative_convention='colex-v1'
  !
  character(100) :: FILE_xyz_dm_gamma, FILE_hvec, FILE_p1, FILE_p12, FILE_NODmax, FILE_spin, FILE_wf
  character(100) :: FILE_S1="", FILE_S2="", FILE_S3="", FILE_S4="", FILE_S5="", FILE_S6=""
  character(100) :: OUTDIR
  !
  integer(index_int) :: L1=1, L2=1, L3=1, L4=1, L5=1, L6=1
  integer(index_int) :: M1=0, M2=0, M3=0, M4=0, M5=0, M6=0
  real(8) :: PI, rk1, rk2, rk3, rk4, rk5, rk6
  integer(basis_int), allocatable :: list_s(:)  ! Raw representative ranks, independent of THS
  real(8), allocatable :: list_r(:)
  integer(index_int), allocatable :: shift_1(:), shift_2(:), shift_3(:), shift_4(:), shift_5(:), shift_6(:)
  complex(8), allocatable :: explist(:,:,:,:,:,:)
  !
  integer :: cal_cf     ! flag for expectation values of two-body correlation functions
  integer :: NO_two_cf  ! number of two-body correlation functions we want to calculate
  integer, allocatable :: p_two_cf(:,:)  
                        ! (i,j) pairs of two-body correlation functions: p_two_cf(2,1:NO_two_cf)
  logical, allocatable :: swap_list(:)
  character(100) :: FILE_two_cf
  !
  namelist /input_parameters/ NOS,NODmax,NODmin,L1,L2,L3,L4,L5,L6,M1,M2,M3,M4,M5,M6,&
    NO_one,NO_two,wk_dim,MNTE,ALG, FILE_xyz_dm_gamma, FILE_hvec, &
    OUTDIR, FILE_S1, FILE_S2, FILE_S3, FILE_S4, FILE_S5, FILE_S6, FILE_NODmax, &
    FILE_spin, FILE_wf, re_wf, wr_wf, cal_lm, cal_cf, NO_two_cf, FILE_two_cf
  !
  real(8), allocatable :: ene(:)
  complex(8),allocatable :: psi(:,:) 
  character(len=32), parameter, private :: basis_tag_v1='ED2_WAVEFUNCTION_BASIS_V1'
  character(len=32), parameter, private :: basis_tag_v2='ED2_WAVEFUNCTION_BASIS_V2'
  character(len=32), parameter, private :: basis_tag_v3='ED2_WAVEFUNCTION_BASIS_V3'
  character(len=32), parameter, private :: wavefunction_end_v3='ED2_WAVEFUNCTION_END_V3'
  integer(index_int), parameter :: checkpoint_chunk_entries=65536_index_int
  private :: validate_v3_record_framing
  ! The owner is lex_symmetry's saved module variable.  Referencing its live
  ! counter keeps resets and failed/repeated setup visible without making
  ! this input module depend on a particular symmetry implementation.
  integer(offset_int), pointer, private, save :: symmetry_payload_counter=>null()
  !
contains
  subroutine register_symmetry_payload_counter(counter)
    ! Only a saved/module-lifetime TARGET may be registered.  Setup is serial;
    ! all subsequent OpenMP consumers only read the completed table payload.
    integer(offset_int), target, intent(in) :: counter
    if(counter<0_offset_int)error stop 'Negative resident symmetry payload'
    symmetry_payload_counter=>counter
  end subroutine register_symmetry_payload_counter

  function resident_input_payload_bytes(include_vectors) result(bytes)
    logical, optional, intent(in) :: include_vectors
    integer(offset_int) :: bytes
    logical :: with_vectors
    with_vectors=.true.
    if(present(include_vectors))with_vectors=include_vectors
    bytes=0_offset_int
    if(associated(symmetry_payload_counter))then
      bytes=checked_offset_add(bytes,symmetry_payload_counter,'Resident symmetry table payload')
    end if
    if(allocated(p_one))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(p_one,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(p_two))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(p_two,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(local_NODmax))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(local_NODmax,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(shift_1))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(shift_1,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(shift_2))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(shift_2,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(shift_3))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(shift_3,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(shift_4))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(shift_4,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(shift_5))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(shift_5,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(shift_6))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(shift_6,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(p_two_cf))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(p_two_cf,kind=offset_int),4_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(Jint))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(Jint,kind=offset_int),8_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(hvec))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(hvec,kind=offset_int),8_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(local_spin))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(local_spin,kind=offset_int),8_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(list_s))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(list_s,kind=offset_int),8_offset_int, &
      'Input array payload'),'Resident input payload')
    if(allocated(list_r))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(list_r,kind=offset_int),8_offset_int, &
      'Input array payload'),'Resident input payload')
    if(with_vectors)then
      if(allocated(ene))bytes=checked_offset_add(bytes, &
        checked_offset_product(size(ene,kind=offset_int),8_offset_int, &
        'Input array payload'),'Resident input payload')
    end if
    if(allocated(explist))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(explist,kind=offset_int),16_offset_int, &
      'Input array payload'),'Resident input payload')
    if(with_vectors)then
      if(allocated(psi))bytes=checked_offset_add(bytes, &
        checked_offset_product(size(psi,kind=offset_int),16_offset_int, &
        'Input array payload'),'Resident input payload')
    end if
    if(allocated(swap_list))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(swap_list,kind=offset_int), &
      int(storage_size(.false.)/8,offset_int),'Input logical array payload'),'Resident input payload')
  end function resident_input_payload_bytes

  !
  elemental logical function real8_is_finite(value)
    real(8), intent(in) :: value
    ! Supported ED2 platforms use IEEE binary64 for real(8). Check its
    ! exponent bits because -Ofast may assume floating-point inputs finite
    ! and optimize away an IEEE_IS_FINITE test.
    real8_is_finite = iand(transfer(value,0_int64),int(z'7ff0000000000000',int64)) /= &
      int(z'7ff0000000000000',int64)
  end function real8_is_finite
  !
  subroutine read_ip 
    integer :: i,j,k,l,m,n
    integer :: tmp,allocation_status
    integer(offset_int) :: input_bytes,phase_entries,correlation_bytes
    !
    write(*,'(" ### Read input_parameters. ")')
    read(*,input_parameters)
    write(*,input_parameters)
    if(NOS<1)error stop 'NOS must be positive'
    if(ALG<1.or.ALG>3)error stop 'ALG must be 1, 2, or 3'
    if(NO_one<0.or.NO_two<0)error stop 'Interaction counts must be nonnegative'
    if(NODmin<0.or.NODmax<NODmin)error stop 'Require 0 <= NODmin <= NODmax'
    if(any([L1,L2,L3,L4,L5,L6]<1))error stop 'Symmetry periods must be positive'
    if(cal_cf==1)then
      if(NO_two_cf<0)error stop 'NO_two_cf must be nonnegative'
    end if
    ! Raising a lex setup cap also increases the ordinary input phase table.
    ! Budget these arrays before allocation, using 64-bit checked products
    ! rather than first multiplying the six default-INTEGER extents.
    phase_entries=1_offset_int
    do i=1,6
      select case(i)
      case(1); tmp=L1
      case(2); tmp=L2
      case(3); tmp=L3
      case(4); tmp=L4
      case(5); tmp=L5
      case(6); tmp=L6
      end select
      phase_entries=checked_offset_product(phase_entries,int(tmp,offset_int),'Input phase table entries')
    end do
    input_bytes=checked_offset_product(phase_entries,16_offset_int,'Input phase table payload')
    input_bytes=checked_offset_add(input_bytes, &
      checked_offset_product(int(NO_one,offset_int),28_offset_int,'Input one-body payload'), &
      'Input allocation payload')
    input_bytes=checked_offset_add(input_bytes, &
      checked_offset_product(int(NO_two,offset_int),80_offset_int,'Input two-body payload'), &
      'Input allocation payload')
    input_bytes=checked_offset_add(input_bytes, &
      checked_offset_product(int(NOS,offset_int),12_offset_int,'Input spin and capacity payload'), &
      'Input allocation payload')
    input_bytes=checked_offset_add(input_bytes, &
      checked_offset_product(int(NOS,offset_int)+1_offset_int,24_offset_int,'Input generator payload'), &
      'Input allocation payload')
    correlation_bytes=0_offset_int
    if(cal_cf==1)correlation_bytes=checked_offset_product(int(NO_two_cf,offset_int), &
      8_offset_int+int(storage_size(.false.)/8,offset_int),'Input correlation payload')
    input_bytes=checked_offset_add(input_bytes,correlation_bytes,'Input allocation payload')
    call require_memory_budget(checked_offset_add(resident_input_payload_bytes(),input_bytes, &
      'Input allocation and resident payload'),'Input arrays including symmetry phases')
    !
    write(*,'(" ### Set wavevectors. ")')
    PI = acos(-1.0d0)
    rk1 = 2.0d0 * PI * dble(M1)/dble(L1) 
    rk2 = 2.0d0 * PI * dble(M2)/dble(L2) 
    rk3 = 2.0d0 * PI * dble(M3)/dble(L3)
    rk4 = 2.0d0 * PI * dble(M4)/dble(L4) 
    rk5 = 2.0d0 * PI * dble(M5)/dble(L5) 
    rk6 = 2.0d0 * PI * dble(M6)/dble(L6) 
    !
    write(*,'(" ### Set random_seed. ")')
    call random_seed
    !
    write(*,'(" ### Allocation arrays. ")')
    allocate(p_one(NO_one),p_two(2,NO_two),Jint(9,NO_two),hvec(3,NO_one),shift_1(0:NOS),&
      shift_2(0:NOS),shift_3(0:NOS),shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS),&
      explist(L1,L2,L3,L4,L5,L6),local_NODmax(NOS),local_spin(NOS),stat=allocation_status)
    call require_allocation(allocation_status,'Input arrays including symmetry phases')
    !
    write(*,'(" ### Set phase factors. ")')
    forall(i=1:L1,j=1:L2,k=1:L3,l=1:L4,m=1:L5,n=1:L6) explist(i,j,k,l,m,n) = &
      exp((0.0d0,1.0d0)*(rk1*dble(i)+rk2*dble(j)+rk3*dble(k)+rk4*dble(l)+rk5*dble(m)+rk6*dble(n)))
    !
    write(*,'(" ### Read FILE_xyz_dm_gamma. ")')
    open(10, file=trim(adjustl(FILE_xyz_dm_gamma)),status='old')
    do i = 1, NO_two
      read(10,*) p_two(1,i), p_two(2,i), Jint(1:9,i)
      if(.not.all(real8_is_finite(Jint(:,i)))) &
        error stop 'FILE_xyz_dm_gamma contains a nonfinite coupling'
      if(any(p_two(:,i)<1).or.any(p_two(:,i)>NOS).or.p_two(1,i)==p_two(2,i)) &
        error stop 'Bond indices must be distinct sites in 1..NOS'
      if( p_two(1,i) > p_two(2,i) )then
        Jint(4:6,i) = -1.0d0 * Jint(4:6,i)
        tmp = p_two(1,i)
        p_two(1,i) = p_two(2,i)
        p_two(2,i) = tmp
      end if
    end do
    close(10)
    !
    write(*,'(" ### Read FILE_hvec. ")')
    open(10, file=trim(adjustl(FILE_hvec)),status='old')
    do i = 1, NO_one
      read(10,*) p_one(i), hvec(1:3,i)
      if(.not.all(real8_is_finite(hvec(:,i)))) &
        error stop 'FILE_hvec contains a nonfinite field'
      if(p_one(i)<1.or.p_one(i)>NOS)error stop 'Field index must be a site in 1..NOS'
    end do
    close(10)
    !
    write(*,'(" ### Set translational operations. ")')
    if(L1==1)then
      call set_identity_ope(shift_1,NOS)
    else
      open(10, file=trim(adjustl(FILE_S1)),status='old')
      shift_1(0) = 0
      do i = 1, NOS
        read(10,*) shift_1(i)
      end do
      close(10)
    end if
    !
    if(L2==1)then
      call set_identity_ope(shift_2,NOS)
    else
      open(10, file=trim(adjustl(FILE_S2)),status='old')
      shift_2(0) = 0
      do i = 1, NOS
        read(10,*) shift_2(i)
      end do
      close(10)
    end if
    !
    if(L3==1)then
      call set_identity_ope(shift_3,NOS)
    else
      open(10, file=trim(adjustl(FILE_S3)),status='old')
      shift_3(0) = 0
      do i = 1, NOS
        read(10,*) shift_3(i)
      end do
      close(10)
    end if
    !
    if(L4==1)then
      call set_identity_ope(shift_4,NOS)
    else
      open(10, file=trim(adjustl(FILE_S4)),status='old')
      shift_4(0) = 0
      do i = 1, NOS
        read(10,*) shift_4(i)
      end do
      close(10)
    end if
    !
    if(L5==1)then
      call set_identity_ope(shift_5,NOS)
    else
      open(10, file=trim(adjustl(FILE_S5)),status='old')
      shift_5(0) = 0
      do i = 1, NOS
        read(10,*) shift_5(i)
      end do
      close(10)
    end if
    !
    if(L6==1)then
      call set_identity_ope(shift_6,NOS)
    else
      open(10, file=trim(adjustl(FILE_S6)),status='old')
      shift_6(0) = 0
      do i = 1, NOS
        read(10,*) shift_6(i)
      end do
      close(10)
    end if
    !
    write(*,'(" ### Read FILE_NODmax. ")')
    open(10, file=trim(adjustl(FILE_NODmax)),status='old')
    do i = 1, NOS
      read(10,*) local_NODmax(i)
    end do
    close(10)
    !
    write(*,'(" ### Read FILE_spin. ")')
    open(10, file=trim(adjustl(FILE_spin)),status='old')
    do i = 1, NOS
      read(10,*) local_spin(i)
      if(.not.real8_is_finite(local_spin(i))) &
        error stop 'FILE_spin contains a nonfinite spin'
      ! Bound the value before doubling or converting it to default INTEGER.
      if(local_spin(i)<0.0d0.or.local_spin(i)>dble(huge(0))/2.0d0) &
        error stop 'Spin must be nonnegative with 2*S within the default INTEGER range'
      tmp = int(2.0d0*local_spin(i))
      if(dble(tmp)/=2.0d0*local_spin(i)) &
        error stop 'Spin must be an integer or half-integer'
      if(local_NODmax(i)<0.or.local_NODmax(i)>tmp) &
        error stop 'Local occupation cap must satisfy 0 <= cap <= 2*S'
    end do
    close(10)
    !
    if(cal_cf==1)then
      write(*,'(" ### Read FILE_two_cf. ")')
      allocate(p_two_cf(2,NO_two_cf), swap_list(NO_two_cf),stat=allocation_status)
      call require_allocation(allocation_status,'Input correlation arrays')
      open(10, file=trim(adjustl(FILE_two_cf)),status='old')
      do i = 1, NO_two_cf
        read(10,*) p_two_cf(1,i), p_two_cf(2,i)
        if(any(p_two_cf(:,i)<1).or.any(p_two_cf(:,i)>NOS).or.p_two_cf(1,i)==p_two_cf(2,i)) &
          error stop 'Correlation indices must be distinct sites in 1..NOS'
        if( p_two_cf(1,i) > p_two_cf(2,i) )then
          tmp = p_two_cf(1,i)
          p_two_cf(1,i) = p_two_cf(2,i)
          p_two_cf(2,i) = tmp
          swap_list(i) = .true.
        else
          swap_list(i) = .false.
        end if
      end do
      close(10)
    end if
    !
    return
  end subroutine read_ip

  subroutine set_identity_ope(shift_n,NOS)
    implicit none 
    integer :: NOS
    integer :: shift_n(0:NOS)
    integer :: i
    do i = 0, NOS
      shift_n(i) = i
    end do
    return
  end subroutine set_identity_ope

  subroutine write_basis_provenance(dim)
    integer, intent(in) :: dim
    character(len=256) :: filename
    integer :: unit_number,ios
    filename=trim(adjustl(FILE_wf))//'basis.bin'
    open(newunit=unit_number,file=trim(filename),status='replace',form='unformatted',action='write',iostat=ios)
    if(ios/=0)error stop 'Cannot create wavefunction basis metadata'
    call write_basis_records(unit_number,dim)
    close(unit_number,iostat=ios)
    if(ios/=0)error stop 'Cannot close wavefunction basis metadata'
  end subroutine write_basis_provenance

  integer(index_int) function checkpoint_format(dim) result(version)
    integer(index_int), intent(in) :: dim
    character(len=16) :: value
    integer :: status
    if(dim<1)error stop 'Checkpoint requires a positive reduced dimension'
    call get_environment_variable('ED2_CHECKPOINT_FORMAT',value,status=status)
    if(status==1)value='auto'
    if(status/=0.and.status/=1)error stop 'ED2_CHECKPOINT_FORMAT is too long or unavailable'
    select case(trim(adjustl(value)))
    case('auto')
      version=2_index_int
      if(dim>checkpoint_chunk_entries)version=3_index_int
    case('v2')
      version=2_index_int
    case('v3')
      version=3_index_int
    case default
      error stop 'ED2_CHECKPOINT_FORMAT must be auto, v2, or v3'
    end select
  end function checkpoint_format

  subroutine write_basis_records(unit_number,dim,written_version)
    integer, intent(in) :: unit_number,dim
    integer(index_int), optional, intent(out) :: written_version
    integer :: ios
    integer(index_int) :: version
    integer(offset_int) :: first,last
    ! V2 changes only the representative ranks from int32 to int64. Site
    ! indices, reduced dimensions and the record version remain explicitly
    ! int32; compiler default-integer options cannot define the disk layout.
    ! This 52-byte record differs in size from every legacy complex(8)
    ! vector record (a multiple of 16 bytes), including dimensions one to three.
    version=checkpoint_format(dim)
    if(present(written_version))written_version=version
    if(version==3_index_int)then
      write(unit_number,iostat=ios)basis_tag_v3,representative_convention,version
    else
      write(unit_number,iostat=ios)basis_tag_v2,representative_convention,version
    end if
    if(ios/=0)error stop 'Cannot write wavefunction basis metadata header'
    write(unit_number,iostat=ios)NOS,NODmin,NODmax,int(dim,index_int)
    if(ios/=0)error stop 'Cannot write wavefunction basis metadata dimensions'
    write(unit_number,iostat=ios)L1,L2,L3,L4,L5,L6,M1,M2,M3,M4,M5,M6
    if(ios/=0)error stop 'Cannot write wavefunction basis metadata sector'
    write(unit_number,iostat=ios)local_NODmax,local_spin
    if(ios/=0)error stop 'Cannot write wavefunction basis metadata spins'
    write(unit_number,iostat=ios)shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
    if(ios/=0)error stop 'Cannot write wavefunction basis metadata generators'
    if(version==3_index_int)then
      write(unit_number,iostat=ios)checkpoint_chunk_entries
      if(ios/=0)error stop 'Cannot write wavefunction chunk descriptor'
      do first=1_offset_int,int(dim,offset_int),int(checkpoint_chunk_entries,offset_int)
        last=min(int(dim,offset_int),first+int(checkpoint_chunk_entries,offset_int)-1_offset_int)
        write(unit_number,iostat=ios)first,last,list_s(first:last),list_r(first:last)
        if(ios/=0)error stop 'Cannot write wavefunction basis representative chunk'
      end do
    else
      write(unit_number,iostat=ios)list_s,list_r
      if(ios/=0)error stop 'Cannot write wavefunction basis metadata representatives'
    end if
  end subroutine write_basis_records

  subroutine verify_basis_provenance(dim)
    integer, intent(in) :: dim
    character(len=256) :: filename
    integer :: unit_number,ios
    logical :: exists
    filename=trim(adjustl(FILE_wf))//'basis.bin'
    inquire(file=trim(filename),exist=exists)
    if(.not.exists)then
      if(trim(representative_convention)=='colex-v1')then
        write(*,'(a)')'ED2_WAVEFUNCTION_BASIS legacy colex-v1 checkpoint'
        return
      end if
      error stop 'A lex wavefunction restart requires matching basis.bin metadata'
    end if
    open(newunit=unit_number,file=trim(filename),status='old',form='unformatted',action='read',iostat=ios)
    if(ios/=0)error stop 'Cannot read wavefunction basis metadata'
    call verify_basis_records(unit_number,dim)
    close(unit_number)
  end subroutine verify_basis_provenance

  subroutine validate_v3_record_framing(unit_number,dim,chunk,with_coefficients)
    integer, intent(inout) :: unit_number
    integer, intent(in) :: dim
    integer(index_int), intent(in) :: chunk
    logical, intent(in) :: with_coefficients
    character(len=4096) :: filename
    character(len=32) :: header_tag
    integer :: stream_unit,ios,marker_bytes,record_number,frame_status
    integer(offset_int) :: file_bytes,position,following,payload_bytes,first,last,ncopy,expected
    ! A sequential unformatted overread makes both the file position and the
    ! input list undefined. Validate native framing separately, without any
    ! deliberate I/O error, then use ordinary successful sequential reads.
    ! The GNU/Intel native format uses signed 4- or 8-byte record markers;
    ! negative leading/trailing markers encode following/preceding subrecords.
    ! Only marker bytes and the 32-byte tag are read here, even for large files.
    if(file_storage_size/=8)error stop 'V3 native framing requires eight-bit file storage units'
    inquire(unit=unit_number,name=filename,iostat=ios)
    if(ios/=0)error stop 'Cannot identify V3 checkpoint file'
    close(unit_number,iostat=ios)
    if(ios/=0)error stop 'Cannot close V3 checkpoint before framing validation'
    open(newunit=stream_unit,file=trim(filename),status='old',action='read', &
      access='stream',form='unformatted',iostat=ios)
    if(ios/=0)error stop 'Cannot open V3 checkpoint for framing validation'
    inquire(unit=stream_unit,size=file_bytes,iostat=ios)
    if(ios/=0)error stop 'Cannot determine V3 checkpoint size'
    if(file_bytes<1_offset_int)error stop 'Cannot determine V3 checkpoint size'

    marker_bytes=4
    call scan_record(1_offset_int,following,payload_bytes,frame_status,header_tag)
    if(frame_status/=0.or.header_tag/=basis_tag_v3)then
      marker_bytes=8
      call scan_record(1_offset_int,following,payload_bytes,frame_status,header_tag)
      if(frame_status/=0.or.header_tag/=basis_tag_v3)error stop 'Invalid V3 checkpoint record framing'
    end if
    position=1_offset_int
    call require_record(52_offset_int,'V3 header','Invalid wavefunction basis metadata header')
    call require_record(16_offset_int,'V3 dimensions','Invalid wavefunction basis metadata dimensions')
    call require_record(48_offset_int,'V3 sector','Invalid wavefunction basis metadata sector')
    expected=checked_offset_product(int(NOS,offset_int),12_offset_int,'V3 spin record bytes')
    call require_record(expected,'V3 spins','Invalid wavefunction basis metadata spins')
    expected=checked_offset_product( &
      checked_offset_add(int(NOS,offset_int),1_offset_int,'V3 generator zero index'), &
      24_offset_int,'V3 generator record bytes')
    call require_record(expected,'V3 generators','Invalid wavefunction basis metadata generators')
    call require_record(4_offset_int,'V3 chunk descriptor','Invalid wavefunction chunk descriptor')
    do first=1_offset_int,int(dim,offset_int),int(chunk,offset_int)
      last=min(int(dim,offset_int),first+int(chunk,offset_int)-1_offset_int)
      ncopy=last-first+1_offset_int
      expected=checked_offset_add(16_offset_int, &
        checked_offset_product(ncopy,16_offset_int,'V3 representative payload'),'V3 representative record')
      call require_record(expected,'V3 representative chunk','Invalid wavefunction representative chunk')
    end do
    if(with_coefficients)then
      do first=1_offset_int,int(dim,offset_int),int(chunk,offset_int)
        last=min(int(dim,offset_int),first+int(chunk,offset_int)-1_offset_int)
        ncopy=last-first+1_offset_int
        expected=checked_offset_add(16_offset_int, &
          checked_offset_product(ncopy,16_offset_int,'V3 coefficient payload'),'V3 coefficient record')
        call require_record(expected,'V3 coefficient chunk','Cannot read a complete wavefunction coefficient chunk')
      end do
      call require_record(32_offset_int,'V3 completion marker','Missing wavefunction completion marker')
    end if
    if(position/=checked_offset_add(file_bytes,1_offset_int,'V3 checkpoint terminal position')) &
      error stop 'Wavefunction V3 has unexpected trailing records'
    close(stream_unit,iostat=ios)
    if(ios/=0)error stop 'Cannot close V3 checkpoint framing stream'
    ! NEWUNIT handles may be negative and cannot be reopened with UNIT= after
    ! CLOSE. Return a fresh handle, then skip the six already verified records.
    open(newunit=unit_number,file=trim(filename),status='old',action='read',form='unformatted',iostat=ios)
    if(ios/=0)error stop 'Cannot reopen V3 checkpoint for sequential input'
    do record_number=1,6
      read(unit_number,iostat=ios)
      if(ios/=0)error stop 'Cannot restore V3 checkpoint metadata position'
    end do
  contains
    subroutine read_marker(at,marker,status)
      integer(offset_int), intent(in) :: at
      integer(offset_int), intent(out) :: marker
      integer, intent(out) :: status
      integer(index_int) :: marker4
      integer(offset_int) :: marker8
      integer :: read_status
      status=1
      marker=0_offset_int
      if(at<1_offset_int.or.file_bytes<int(marker_bytes,offset_int))return
      if(at>file_bytes-int(marker_bytes,offset_int)+1_offset_int)return
      if(marker_bytes==4)then
        read(stream_unit,pos=at,iostat=read_status)marker4
        if(read_status/=0)return
        if(marker4 < -huge(marker4))then
          status=2
          return
        end if
        marker=int(marker4,offset_int)
      else
        read(stream_unit,pos=at,iostat=read_status)marker8
        if(read_status/=0)return
        if(marker8 < -huge(marker8))then
          status=2
          return
        end if
        marker=marker8
      end if
      status=0
    end subroutine read_marker

    subroutine scan_record(start,next,bytes,status,tag)
      integer(offset_int), intent(in) :: start
      integer(offset_int), intent(out) :: next,bytes
      integer, intent(out) :: status
      character(len=32), optional, intent(out) :: tag
      integer(offset_int) :: cursor,leading,trailing,count,payload_start,trailer_start
      integer :: copied,take,read_status
      logical :: previous
      bytes=0_offset_int
      next=start
      status=1
      if(present(tag))tag=''
      copied=0
      previous=.false.
      cursor=start
      do
        call read_marker(cursor,leading,status)
        if(status/=0)return
        count=abs(leading)
        payload_start=checked_offset_add(cursor,int(marker_bytes,offset_int),'V3 payload position')
        ! Check against the actual file before adding an untrusted marker.
        if(payload_start>file_bytes)then
          status=1
          return
        end if
        if(file_bytes-payload_start+1_offset_int<int(marker_bytes,offset_int))then
          status=1
          return
        end if
        if(count>file_bytes-payload_start+1_offset_int-int(marker_bytes,offset_int))then
          status=1
          return
        end if
        trailer_start=checked_offset_add(payload_start,count,'V3 trailer position')
        call read_marker(trailer_start,trailing,status)
        if(status/=0)return
        if(abs(trailing)/=count.or.((trailing<0_offset_int).neqv.previous))then
          status=2
          return
        end if
        if(present(tag))then
          take=int(min(count,int(len(tag)-copied,offset_int)))
          if(take>0)then
            read(stream_unit,pos=payload_start,iostat=read_status)tag(copied+1:copied+take)
            if(read_status/=0)then
              status=1
              return
            end if
            copied=copied+take
          end if
        end if
        bytes=checked_offset_add(bytes,count,'V3 logical record bytes')
        cursor=checked_offset_add(trailer_start,int(marker_bytes,offset_int),'V3 next record position')
        if(leading>=0_offset_int)exit
        previous=.true.
      end do
      next=cursor
      status=0
    end subroutine scan_record

    subroutine require_record(expected_bytes,context,short_record)
      integer(offset_int), intent(in) :: expected_bytes
      character(*), intent(in) :: context,short_record
      integer(offset_int) :: next,actual_bytes
      integer :: status
      call scan_record(position,next,actual_bytes,status)
      if(status==2)then
        write(*,'(2a)')trim(context),': invalid checkpoint record framing'
        error stop 1
      end if
      if(status/=0.or.actual_bytes<expected_bytes)then
        write(*,'(a)')trim(short_record)
        error stop 1
      end if
      if(actual_bytes>expected_bytes)then
        write(*,'(2a)')trim(context),': unexpected trailing bytes in checkpoint record'
        error stop 1
      end if
      position=next
    end subroutine require_record
  end subroutine validate_v3_record_framing

  subroutine verify_basis_records(unit_number,dim,read_version,read_chunk,other_payload_bytes,with_coefficients)
    integer, intent(inout) :: unit_number
    integer, intent(in) :: dim
    integer(index_int), optional, intent(out) :: read_version,read_chunk
    integer(offset_int), optional, intent(in) :: other_payload_bytes
    logical, optional, intent(in) :: with_coefficients
    character(len=32) :: tag
    character(len=16) :: convention
    integer :: ios,istat
    integer(index_int) :: dims(4),sector(12),format_version,chunk
    integer(offset_int) :: first,last,saved_first,saved_last,ncopy,verify_bytes,extra_bytes
    logical :: include_coefficients
    integer(index_int), allocatable :: saved_caps(:),saved_maps(:,:),saved_ranks_v1(:)
    integer(basis_int), allocatable :: saved_ranks(:)
    real(8), allocatable :: saved_spin(:),saved_norms(:)
    extra_bytes=0_offset_int
    if(present(other_payload_bytes))extra_bytes=other_payload_bytes
    include_coefficients=.false.
    if(present(with_coefficients))include_coefficients=with_coefficients
    read(unit_number,iostat=ios)tag,convention,format_version
    if(ios/=0)error stop 'Invalid wavefunction basis metadata header'
    select case(tag)
    case(basis_tag_v1)
      if(format_version/=1_index_int)error stop 'Wavefunction basis tag and record version disagree'
    case(basis_tag_v2)
      if(format_version/=2_index_int)error stop 'Wavefunction basis tag and record version disagree'
    case(basis_tag_v3)
      if(format_version/=3_index_int)error stop 'Wavefunction basis tag and record version disagree'
    case default
      error stop 'Unknown wavefunction basis metadata version'
    end select
    if(convention/=representative_convention)error stop 'Wavefunction representative convention does not match'
    read(unit_number,iostat=ios)dims
    if(ios/=0)error stop 'Invalid wavefunction basis metadata dimensions'
    if(any(dims/=[NOS,NODmin,NODmax,dim]))error stop 'Wavefunction basis dimensions do not match'
    read(unit_number,iostat=ios)sector
    if(ios/=0)error stop 'Invalid wavefunction basis metadata sector'
    if(any(sector/=[L1,L2,L3,L4,L5,L6,M1,M2,M3,M4,M5,M6])) &
      error stop 'Wavefunction symmetry sector does not match'
    verify_bytes=checked_offset_add(checked_offset_product(int(NOS,offset_int),36_offset_int, &
      'Checkpoint spin and symmetry metadata'),24_offset_int,'Checkpoint symmetry zero indices')
    call require_memory_budget(checked_offset_add( &
      checked_offset_add(resident_input_payload_bytes(),extra_bytes,'Checkpoint resident arrays'), &
      verify_bytes,'Checkpoint metadata verification'),'Checkpoint metadata')
    allocate(saved_caps(NOS),saved_spin(NOS),saved_maps(0:NOS,6),stat=istat)
    call require_allocation(istat,'Checkpoint spin and symmetry verification')
    read(unit_number,iostat=ios)saved_caps,saved_spin
    if(ios/=0)error stop 'Invalid wavefunction basis metadata spins'
    if(any(saved_caps/=local_NODmax).or.any(saved_spin/=local_spin)) &
      error stop 'Wavefunction local spin basis does not match'
    read(unit_number,iostat=ios)saved_maps
    if(ios/=0)error stop 'Invalid wavefunction basis metadata generators'
    if(any(saved_maps(:,1)/=shift_1).or.any(saved_maps(:,2)/=shift_2).or. &
      any(saved_maps(:,3)/=shift_3).or.any(saved_maps(:,4)/=shift_4).or. &
      any(saved_maps(:,5)/=shift_5).or.any(saved_maps(:,6)/=shift_6)) &
      error stop 'Wavefunction symmetry generators do not match'
    deallocate(saved_caps,saved_spin,saved_maps)
    chunk=dim
    if(format_version==3_index_int)then
      read(unit_number,iostat=ios)chunk
      if(ios/=0)error stop 'Invalid wavefunction chunk descriptor'
      if(chunk<1.or.chunk>checkpoint_chunk_entries)error stop 'Invalid wavefunction chunk size'
      call validate_v3_record_framing(unit_number,dim,chunk,include_coefficients)
    end if
    ncopy=min(int(chunk,offset_int),int(dim,offset_int))
    verify_bytes=checked_offset_product(ncopy,16_offset_int,'Checkpoint verification buffer')
    call require_memory_budget(checked_offset_add( &
      checked_offset_add(resident_input_payload_bytes(),extra_bytes,'Checkpoint resident arrays'),verify_bytes, &
      'Checkpoint resident payload'),'Checkpoint verification')
    allocate(saved_norms(ncopy),stat=istat)
    call require_allocation(istat,'Checkpoint normalization verification')
    if(format_version==1_index_int)then
      allocate(saved_ranks_v1(ncopy),stat=istat)
      call require_allocation(istat,'V1 checkpoint representative verification')
      read(unit_number,iostat=ios)saved_ranks_v1,saved_norms
      if(ios/=0)error stop 'Invalid wavefunction basis metadata representatives'
      ! Widen the saved coordinates, never narrow the current int64 basis.
      do first=1_offset_int,int(dim,offset_int)
        if(int(saved_ranks_v1(first),basis_int)/=list_s(first)) &
          error stop 'Wavefunction representative coordinates do not match'
      end do
      call check_norm_chunk(1_offset_int,int(dim,offset_int))
    else
      allocate(saved_ranks(ncopy),stat=istat)
      call require_allocation(istat,'Checkpoint representative verification')
      do first=1_offset_int,int(dim,offset_int),int(chunk,offset_int)
        last=min(int(dim,offset_int),first+int(chunk,offset_int)-1_offset_int)
        ncopy=last-first+1_offset_int
        if(format_version==3_index_int)then
          read(unit_number,iostat=ios)saved_first,saved_last,saved_ranks(1:ncopy),saved_norms(1:ncopy)
          if(ios/=0)error stop 'Invalid wavefunction representative chunk'
          if(saved_first/=first.or.saved_last/=last)error stop 'Wavefunction representative chunk order does not match'
        else
          read(unit_number,iostat=ios)saved_ranks,saved_norms
          if(ios/=0)error stop 'Invalid wavefunction basis metadata representatives'
        end if
        if(any(saved_ranks(1:ncopy)/=list_s(first:last))) &
          error stop 'Wavefunction representative coordinates do not match'
        call check_norm_chunk(first,last)
      end do
    end if
    if(present(read_version))read_version=format_version
    if(present(read_chunk))read_chunk=chunk
    write(*,'(a,a)')'ED2_WAVEFUNCTION_BASIS verified ',trim(representative_convention)
  contains
    subroutine check_norm_chunk(lo,hi)
      integer(offset_int), intent(in) :: lo,hi
      integer(offset_int) :: k,pos
      ! Scalar checks avoid a compiler-sized logical or real temporary.
      do k=lo,hi
        pos=k-lo+1_offset_int
        if(.not.real8_is_finite(saved_norms(pos)))error stop 'Wavefunction basis normalization is nonfinite'
        if(abs(saved_norms(pos)-list_r(k))>32.0d0*epsilon(1.0d0)*max(1.0d0,abs(list_r(k)))) &
          error stop 'Wavefunction basis normalization does not match'
      end do
    end subroutine check_norm_chunk
  end subroutine verify_basis_records

  subroutine verify_wavefunction_provenance(unit_number,dim,legacy,version,chunk,other_payload_bytes)
    integer, intent(inout) :: unit_number
    integer, intent(in) :: dim
    logical, intent(out) :: legacy
    integer(index_int), optional, intent(out) :: version,chunk
    integer(offset_int), optional, intent(in) :: other_payload_bytes
    character(len=32) :: tag
    integer :: ios
    integer(index_int) :: actual_version,actual_chunk
    actual_version=0_index_int
    actual_chunk=dim
    tag=''
    read(unit_number,iostat=ios)tag
    if(ios/=0)tag=''
    rewind(unit_number)
    if(ios==0.and.(tag==basis_tag_v1.or.tag==basis_tag_v2.or.tag==basis_tag_v3))then
      call verify_basis_records(unit_number,dim,actual_version,actual_chunk,other_payload_bytes,with_coefficients=.true.)
      legacy=.false.
    else
      if(ios==0.and.index(tag,'ED2_WAVEFUNCTION_BASIS_')==1) &
        error stop 'Unknown wavefunction basis metadata version'
      if(trim(representative_convention)/='colex-v1') &
        error stop 'A lex wavefunction requires basis metadata embedded in its own vector file'
      legacy=.true.
      write(*,'(a)')'ED2_WAVEFUNCTION_BASIS reading an untagged colex-v1 vector'
    end if
    if(present(version))version=actual_version
    if(present(chunk))chunk=actual_chunk
  end subroutine verify_wavefunction_provenance

  subroutine write_wf(dim,i_vec_min,i_vec_max, NOE, ene) 
    integer,intent(in)::dim
    integer,intent(in)::i_vec_min,i_vec_max
    integer,intent(in)::NOE
    real(8),intent(in)::ene(1:NOE)
    character(200)::file_name
    character(500)::file_name1
    integer(offset_int)::i_vec,i,first,last
    integer(index_int)::version
    integer::ios
    if(wr_wf /= 1) return

    do i_vec=i_vec_min, i_vec_max
      write(file_name,'(A,A,I0,A)')trim(adjustl(FILE_wf)),'wf',i_vec,'.bin'
      write(*,*) " Write wave functions (",i_vec,"-th state) "
      print *, file_name
      open(10, file=trim(adjustl(file_name)), status='replace', action='write', form='unformatted',iostat=ios)
      if(ios/=0)error stop 'Cannot create wavefunction file'
      call write_basis_records(10,dim,version)
      if(version==3_index_int)then
        do first=1_offset_int,int(dim,offset_int),int(checkpoint_chunk_entries,offset_int)
          last=min(int(dim,offset_int),first+int(checkpoint_chunk_entries,offset_int)-1_offset_int)
          write(10,iostat=ios)first,last,psi(first:last,i_vec)
          if(ios/=0)error stop 'Cannot write wavefunction coefficient chunk'
        end do
        write(10,iostat=ios)wavefunction_end_v3
      else
        write(10,iostat=ios)psi(1:dim,i_vec)
      end if
      if(ios/=0)error stop 'Cannot finish wavefunction coefficient record'
      close(10,iostat=ios)
      if(ios/=0)error stop 'Cannot close wavefunction file'
    end do

    call write_basis_provenance(dim)
    write(file_name1,'(A300,A10)')trim(adjustl(FILE_wf)),'energy.dat'
    open(10, file=trim(adjustl(file_name1)), form='formatted')
    do i=1, NOE
      write(10,'(2ES24.15E3)') dble(i), ene(i) 
    end do
    close(10)

    write(*,'("************************************************************************************")')
    return
  end subroutine write_wf

  subroutine read_wf(dim,i_vec_min, i_vec_max,NOE,other_payload_bytes)
    integer,intent(in)::dim
    integer,intent(in)::i_vec_min, i_vec_max
    integer,intent(in)::NOE
    integer(offset_int), optional, intent(in) :: other_payload_bytes
    character(200)::file_name
    character(500)::file_name1
    integer(offset_int)::i_vec,i,first,last,saved_first,saved_last,vector_bytes,extra_bytes
    integer::ios,istat,unit_number
    integer(index_int)::version,chunk
    character(len=32)::end_tag
    real(8)::dummy
    logical :: legacy
    character(len=1) :: extra_byte
    if(re_wf /= 1) return
    extra_bytes=0_offset_int
    if(present(other_payload_bytes))extra_bytes=other_payload_bytes

    if(dim<1.or.i_vec_min<1.or.i_vec_max<i_vec_min.or.NOE<i_vec_max) &
      error stop 'Invalid wavefunction dimensions or vector range'
    vector_bytes=checked_offset_product(int(dim,offset_int), &
      int(i_vec_max,offset_int)-int(i_vec_min,offset_int)+1_offset_int,'Restart vector count')
    vector_bytes=checked_offset_product(vector_bytes,16_offset_int,'Restart vector bytes')
    call require_memory_budget(checked_offset_add( &
      checked_offset_add(resident_input_payload_bytes(),extra_bytes,'Restart resident arrays'),vector_bytes, &
      'Restart resident payload'),'Wavefunction restart')
    allocate(psi(1:dim,i_vec_min:i_vec_max),stat=istat)
    call require_allocation(istat,'Wavefunction restart vectors')
    do i_vec=i_vec_min, i_vec_max
      write(file_name,'(A,A,I0,A)')trim(adjustl(FILE_wf)),'wf',i_vec,'.bin'
      write(*,*) " read wave functions (",i_vec,"-th state) "
      open(newunit=unit_number, file=trim(adjustl(file_name)), status='old', action='read', form='unformatted')
      call verify_wavefunction_provenance(unit_number,dim,legacy,version,chunk,extra_bytes)
      if(version==3_index_int)then
        do first=1_offset_int,int(dim,offset_int),int(chunk,offset_int)
          last=min(int(dim,offset_int),first+int(chunk,offset_int)-1_offset_int)
          read(unit_number,iostat=ios)saved_first,saved_last,psi(first:last,i_vec)
          if(ios/=0)error stop 'Cannot read a complete wavefunction coefficient chunk'
          if(saved_first/=first.or.saved_last/=last)error stop 'Wavefunction coefficient chunk order does not match'
        end do
        read(unit_number,iostat=ios)end_tag
        if(ios/=0)error stop 'Missing wavefunction completion marker'
        if(end_tag/=wavefunction_end_v3)error stop 'Invalid wavefunction completion marker'
      else
        read(unit_number,iostat=ios)psi(1:dim,i_vec)
        if(ios/=0)error stop 'Cannot read a complete wavefunction coefficient record'
      end if
      if(legacy)then
        ! A damaged new header must not be mistaken for a short legacy vector.
        ! Require the first legacy record to have exactly dim complex values.
        backspace(unit_number)
        read(unit_number,iostat=ios)psi(1:dim,i_vec),extra_byte
        if(ios==0)error stop 'Untagged wavefunction record contains unexpected trailing bytes'
        ! The failed probe leaves its input list undefined. REWIND does not
        ! depend on the resulting file position; a successful read restores psi.
        rewind(unit_number,iostat=ios)
        if(ios/=0)error stop 'Cannot rewind legacy wavefunction after length check'
        read(unit_number,iostat=ios)psi(1:dim,i_vec)
        if(ios/=0)error stop 'Cannot reread a complete legacy wavefunction coefficient record'
      end if
      close(unit_number)
      do i=1_offset_int,int(dim,offset_int)
        if(.not.real8_is_finite(real(psi(i,i_vec),8)).or. &
          .not.real8_is_finite(aimag(psi(i,i_vec)))) &
          error stop 'Saved wavefunction contains a nonfinite coefficient'
      end do
      write(*,*) "first wavefunction coefficients"
      write(*,*) psi(1:min(10,dim),i_vec)
      write(*,*) " finish reading wave function!"
    end do

    write(file_name1,'(A300,A10)')trim(adjustl(FILE_wf)),'energy.dat'
    call require_memory_budget(checked_offset_add( &
      checked_offset_add(resident_input_payload_bytes(),extra_bytes,'Restart resident arrays'), &
      checked_offset_product(int(NOE,offset_int),8_offset_int,'Restart eigenvalues'), &
      'Restart eigenvalue allocation peak'),'Restart eigenvalues')
    allocate(ene(1:NOE),stat=istat)
    call require_allocation(istat,'Restart eigenvalues')
    ene(1:NOE)=0.0d0
    open(10, file=trim(adjustl(file_name1)),status='old')
    do i=1, NOE
      read(10,*) dummy, ene(i) 
      if(.not.real8_is_finite(ene(i))) &
        error stop 'Saved energy.dat contains a nonfinite energy'
      write(*,*) dummy, ene(i), "reading!"
    end do
    close(10)
    write(*,*) "finish reading energy!"

    write(*,'("************************************************************************************")')
    return
  end subroutine read_wf

  subroutine write_index_ene(ene,NOE) 
    integer, intent(in) :: NOE
    real(8), intent(in) :: ene(NOE)
    integer :: i
    open(111,file=trim(adjustl(OUTDIR))//'eigenvalues.dat',position='append')
    do i=1, NOE
      write(111,'(i10, es24.15e3)') i, ene(i)
    end do
    close(111)
  end subroutine write_index_ene

end module input_param
