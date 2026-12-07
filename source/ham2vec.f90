module ham2vec
  use ed2_kinds, only: basis_int, offset_int, index_int, checked_index, &
    checked_offset_add, checked_offset_product, require_memory_budget, memory_limit_bytes
  implicit none
  complex(8), parameter :: zu = (1.0d0,0.0d0), zi = (0.0d0,1.0d0), zz = (0.0d0,0.0d0)
  real(8), parameter :: eps = 1.0d-15
  integer(index_int), allocatable :: wk_loc(:,:)
  complex(8), allocatable :: wk_ele(:,:)
  ! Optional compressed row-wise copy of fully cached COMPLEX Hamiltonian.
  ! Default is historical padded storage; no effect unless enabled.
  logical, save :: csr_complex_cache=.false.
  ! Separate optional release of historical padded cache after CSR packing.
  ! Keeping the arrays available is the default public module behavior.
  logical, save :: csr_release_padded=.false.
  ! Optional coefficient-certified upper bound on padded cache row width.
  logical, save :: cache_coeff_bound=.false.
  logical, save :: csr_direct_build=.false.
  ! Positions in the retained-record stream may exceed the reduced dimension.
  ! Only these offsets are widened; targets remain LP64 vector indices.
  integer(offset_int), allocatable, save :: csr_rowptr(:)
  integer(index_int), allocatable, save :: csr_target(:)
  complex(8), allocatable, save :: csr_coeff(:)
  integer(offset_int), parameter, private :: cache_record_bytes = &
    int(storage_size(0_index_int)/8,offset_int) + int(storage_size(zz)/8,offset_int)
  integer(offset_int), parameter, private :: csr_offset_bytes = &
    int(storage_size(0_offset_int)/8,offset_int)
  private :: csr_payload_bytes, padded_payload_bytes
  ! Generic optional construction accelerators. Top-level cache selection is
  ! unchanged; each optimization can independently be disabled for comparison.
  logical, save, private :: cache_occupations=.false.
  integer(offset_int), save, private :: occupation_rows_total=0_offset_int
  integer(offset_int), save, private :: occupation_peak_bytes=0_offset_int
  private :: cache_flag, first_touch_spool_csr, guard_cache_allocation, cache_generation_scratch_bytes
  !
contains

  logical function cache_flag(name,default_value) result(enabled)
    character(*), intent(in) :: name
    logical, intent(in) :: default_value
    character(len=16) :: value
    integer :: status
    call get_environment_variable(name,value,status=status)
    if(status==1)then
      enabled=default_value
      return
    end if
    if(status/=0)then
      write(*,'(2a)')trim(name),': flag too long or invalid'
      error stop 1
    end if
    value=adjustl(value)
    if(trim(value)/='0'.and.trim(value)/='1')then
      write(*,'(2a)')trim(name),': must be 0 or 1'
      error stop 1
    end if
    enabled=trim(value)=='1'
  end function cache_flag

  function current_cache_payload_bytes() result(bytes)
    integer(offset_int) :: bytes
    bytes=0_offset_int
    if(allocated(wk_loc))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(wk_loc,kind=offset_int), &
        int(storage_size(0_index_int)/8,offset_int),'Padded target bytes'),'Cache payload bytes')
    if(allocated(wk_ele))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(wk_ele,kind=offset_int), &
        int(storage_size(zz)/8,offset_int),'Padded coefficient bytes'),'Cache payload bytes')
    if(allocated(csr_rowptr))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(csr_rowptr,kind=offset_int),csr_offset_bytes,'CSR row-pointer bytes'), &
      'Cache payload bytes')
    if(allocated(csr_target))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(csr_target,kind=offset_int), &
        int(storage_size(0_index_int)/8,offset_int),'CSR target bytes'),'Cache payload bytes')
    if(allocated(csr_coeff))bytes=checked_offset_add(bytes, &
      checked_offset_product(size(csr_coeff,kind=offset_int), &
        int(storage_size(zz)/8,offset_int),'CSR coefficient bytes'),'Cache payload bytes')
  end function current_cache_payload_bytes

  subroutine guard_cache_allocation(additional_bytes,context,scratch_unit)
    use input_param, only: resident_input_payload_bytes
    use iso_fortran_env, only: error_unit
    integer(offset_int), intent(in) :: additional_bytes
    character(*), intent(in) :: context
    integer, optional, intent(in) :: scratch_unit
    integer(offset_int) :: required,limit
    integer :: close_status
    required=checked_offset_add(resident_input_payload_bytes(),current_cache_payload_bytes(),context)
    required=checked_offset_add(required,additional_bytes,context)
    if(present(scratch_unit))then
      limit=memory_limit_bytes()
      if(limit>0_offset_int.and.required>limit)then
        ! A capacity rejection is also a spool failure: release its private
        ! scratch file before the common budget diagnostic terminates.
        close(scratch_unit,status='delete',iostat=close_status)
        if(close_status/=0)write(error_unit,'(a,i0)')'CSR scratch cleanup failed: ',close_status
      end if
    end if
    call require_memory_budget(required,context)
  end subroutine guard_cache_allocation

  function cache_generation_scratch_bytes() result(bytes)
    !$ use omp_lib, only: omp_get_max_threads
    use input_param, only: NODmax,NOS
    integer(offset_int) :: bytes,workers,occupation_elements
    workers=1_offset_int
    !$ workers=int(omp_get_max_threads(),offset_int)
    ! The two outer transition arrays and their OpenMP private copies.
    ! This models owned arrays, not compiler/runtime workspace or RSS.
    bytes=checked_offset_product(int(NODmax,offset_int),8_offset_int,'Cache transition scratch bytes')
    bytes=checked_offset_product(bytes,workers+1_offset_int,'Cache team transition scratch bytes')
    if(cache_occupations.and.NODmax>=2.and.NOS>=0.and.NOS<16384)then
      occupation_elements=int(NOS,offset_int)+1_offset_int
      ! Dynamic teams/thread limits may produce fewer workers than the
      ! maximum. Bound the largest eligible team, even when the maximum
      ! team itself would disable this optimization by exceeding its cap.
      occupation_elements=checked_offset_product(occupation_elements, &
        min(workers,2097152_offset_int/occupation_elements),'Cache occupation elements')
      bytes=checked_offset_add(bytes,checked_offset_product(occupation_elements,4_offset_int, &
        'Cache occupation scratch bytes'),'Cache construction scratch bytes')
    end if
  end function cache_generation_scratch_bytes

  function csr_rowptr_extent(lv) result(extent)
    integer(index_int), intent(in) :: lv
    integer(offset_int) :: extent
    if(lv<1)error stop 'CSR row pointers require a positive reduced dimension'
    ! The terminal pointer is an array extent, not a reduced/BLAS index.
    ! In particular D=INT32_MAX needs D+1=2147483648 pointer elements.
    extent=checked_offset_add(int(lv,offset_int),1_offset_int,'CSR row-pointer extent')
  end function csr_rowptr_extent

  subroutine first_touch_spool_csr(lv)
    integer(index_int), intent(in) :: lv
    integer(offset_int) :: row,position
    ! Use the global static row distribution also requested by cached H*x.
    ! Actual page placement remains a runtime/OS property, especially when
    ! pages are recycled or teams differ across parallel regions.
    !$omp parallel do schedule(static) private(position)
    do row=1_offset_int,int(lv,offset_int)
      do position=csr_rowptr(row),csr_rowptr(row+1_offset_int)-1_offset_int
        csr_target(position)=0_index_int
        csr_coeff(position)=zz
      end do
    end do
    !$omp end parallel do
  end subroutine first_touch_spool_csr

  subroutine configure_csr_complex_cache(lv)
    use input_param, only: wk_dim
    integer, intent(in) :: lv
    integer :: status,release_status,istat
    integer(offset_int) :: i,j,nnz,rowptr_length
    logical :: parallel_pack
    integer(offset_int) :: entries,p,extra_bytes,old_bytes
    character(len=16) :: setting,release_setting
    setting=''
    call get_environment_variable('ED2_CSR_COMPLEX_CACHE',setting,status=status)
    if(status==0)then
      if(trim(adjustl(setting))/='0'.and.trim(adjustl(setting))/='1') &
        error stop 'ED2_CSR_COMPLEX_CACHE must be 0 or 1'
    else if(status/=1)then
      error stop 'ED2_CSR_COMPLEX_CACHE flag too long or invalid'
    end if
    csr_complex_cache=status==0.and.trim(adjustl(setting))=='1'
    release_setting=''
    call get_environment_variable('ED2_CSR_RELEASE_PADDED_CACHE', &
      release_setting,status=release_status)
    if(release_status==0)then
      if(trim(adjustl(release_setting))/='0'.and. &
         trim(adjustl(release_setting))/='1') &
        error stop 'ED2_CSR_RELEASE_PADDED_CACHE must be 0 or 1'
    else if(release_status/=1)then
      error stop 'ED2_CSR_RELEASE_PADDED_CACHE flag too long or invalid'
    end if
    csr_release_padded=release_status==0.and.trim(adjustl(release_setting))=='1'
    if(csr_release_padded.and..not.csr_complex_cache) &
      error stop 'ED2_CSR_RELEASE_PADDED_CACHE requires ED2_CSR_COMPLEX_CACHE=1'
    if(allocated(csr_rowptr))deallocate(csr_rowptr)
    if(allocated(csr_target))deallocate(csr_target)
    if(allocated(csr_coeff))deallocate(csr_coeff)
    if(.not.csr_complex_cache)return
    if(wk_dim/=lv)error stop 'ED2_CSR_COMPLEX_CACHE requires fully cached matrix'
    if(lv<1)error stop 'ED2_CSR_COMPLEX_CACHE requires a positive reduced dimension'
    ! The terminal row pointer is indexed at lv+1, independently of the
    ! number of retained entries. Keep that extent and loop endpoints in int64.
    rowptr_length=csr_rowptr_extent(lv)

    parallel_pack=cache_flag('ED2_CSR_PARALLEL_PACK',.true.)

    ! Preserve all original non-sentinel terms, including explicit zeros.
    ! No sorting or floating-point reassociation is allowed.
    call guard_cache_allocation(csr_payload_bytes(rowptr_length,0_offset_int), &
      'CSR row-pointer allocation')
    allocate(csr_rowptr(rowptr_length),stat=istat)
    if(istat/=0)error stop 'ED2_CSR_COMPLEX_CACHE row allocation failed'
    csr_rowptr(1)=1_offset_int
    do i=1_offset_int,int(lv,offset_int)
      nnz=0
      do j=1_offset_int,size(wk_loc,1,kind=offset_int)
        if(wk_loc(j,i)==0)exit
        if(wk_loc(j,i)<1.or.wk_loc(j,i)>lv) &
          error stop 'ED2_CSR_COMPLEX_CACHE invalid target'
        nnz=nnz+1
      end do
      csr_rowptr(i+1_offset_int)=checked_offset_add(csr_rowptr(i),int(nnz,offset_int), &
        'ED2_CSR_COMPLEX_CACHE terminal row offset')
    end do

    entries=csr_rowptr(rowptr_length)-1_offset_int
    extra_bytes=csr_payload_bytes(int(rowptr_length,offset_int),entries)
    old_bytes=padded_payload_bytes(size(wk_loc,1,kind=offset_int),size(wk_loc,2,kind=offset_int))
    call guard_cache_allocation(checked_offset_product(entries,cache_record_bytes,'CSR record bytes'), &
      'Padded-to-CSR construction peak')
    allocate(csr_target(entries),csr_coeff(entries),stat=istat)
    if(istat/=0)error stop 'ED2_CSR_COMPLEX_CACHE values allocation failed'
    !$omp parallel do if(parallel_pack) schedule(static) private(j,p)
    do i=1_offset_int,int(lv,offset_int)
      p=csr_rowptr(i)
      do j=1_offset_int,size(wk_loc,1,kind=offset_int)
        if(wk_loc(j,i)==0)exit
        csr_target(p)=wk_loc(j,i)
        csr_coeff(p)=wk_ele(j,i)
        p=p+1_offset_int
      end do
      if(p/=csr_rowptr(i+1_offset_int))error stop 'ED2_CSR_COMPLEX_CACHE row count mismatch'
    end do
    !$omp end parallel do
    write(*,'(a,i0)')'ED2_CSR_PARALLEL_PACK ',merge(1,0,parallel_pack)
    write(*,'(a,i0,a,i0)') &
      'Hamiltonian action: csr-complex cache entries=',size(csr_coeff,kind=offset_int), &
      ', extra_bytes=',extra_bytes
    if(csr_release_padded)then
      ! Peak construction memory still includes both representations.
      ! Deallocation reduces long-lived cached storage, not peak RSS.
      deallocate(wk_loc,wk_ele,stat=istat)
      if(istat/=0)error stop 'ED2_CSR_RELEASE_PADDED_CACHE deallocation failed'
      write(*,'(a,i0,a,i0)') &
        'Hamiltonian action: csr-padded-cache released_bytes=',old_bytes, &
        ', net_saved_bytes=',old_bytes-extra_bytes
    end if
  end subroutine configure_csr_complex_cache

  function csr_payload_bytes(rowptr_count,entries) result(bytes)
    integer(offset_int), intent(in) :: rowptr_count,entries
    integer(offset_int) :: bytes,row_bytes,record_bytes
    row_bytes=checked_offset_product(rowptr_count,csr_offset_bytes,'CSR row-pointer bytes')
    record_bytes=checked_offset_product(entries,cache_record_bytes,'CSR record bytes')
    bytes=checked_offset_add(row_bytes,record_bytes,'CSR payload bytes')
  end function csr_payload_bytes

  function padded_payload_bytes(width,rows) result(bytes)
    integer(offset_int), intent(in) :: width,rows
    integer(offset_int) :: bytes,records
    records=checked_offset_product(width,rows,'Hamiltonian cache record count')
    bytes=checked_offset_product(records,cache_record_bytes,'Hamiltonian cache payload bytes')
  end function padded_payload_bytes


  subroutine coefficient_certified_cache_width(width)
    use iso_fortran_env, only: int64
    use input_param, only: NO_one,NO_two,hvec,Jint
    integer, intent(out) :: width
    integer(int64) :: upper,j
    complex(8) :: c
    ! Each physical one-site and two-site operator can contribute at most
    ! ONE row term per applicable transition, irrespective of basis size.
    ! Exactly repeat the coefficient tests in make_wk_loc_and_ele.
    upper=1_int64 ! required diagonal record
    do j=1,NO_one
      c=0.5d0*(hvec(1,j)+zi*hvec(2,j))
      if(abs(c)>eps) upper=upper+1_int64
      c=0.5d0*(hvec(1,j)-zi*hvec(2,j))
      if(abs(c)>eps) upper=upper+1_int64
    end do
    do j=1,NO_two
      c=0.5d0*(zi*(Jint(4,j)+Jint(7,j))-Jint(5,j)+Jint(8,j))
      if(abs(c)>eps) upper=upper+1_int64
      c=0.25d0*(Jint(1,j)-Jint(2,j))+zi*0.5d0*Jint(9,j)
      if(abs(c)>eps) upper=upper+1_int64
      c=0.25d0*(Jint(1,j)+Jint(2,j))-zi*0.5d0*Jint(6,j)
      if(abs(c)>eps) upper=upper+1_int64
      c=0.5d0*(-zi*(Jint(4,j)-Jint(7,j))+Jint(5,j)+Jint(8,j))
      if(abs(c)>eps) upper=upper+1_int64
      c=0.25d0*(Jint(1,j)+Jint(2,j))+zi*0.5d0*Jint(6,j)
      if(abs(c)>eps) upper=upper+1_int64
      c=0.5d0*(-zi*(Jint(4,j)+Jint(7,j))-Jint(5,j)+Jint(8,j))
      if(abs(c)>eps) upper=upper+1_int64
      c=0.5d0*(zi*(Jint(4,j)-Jint(7,j))+Jint(5,j)+Jint(8,j))
      if(abs(c)>eps) upper=upper+1_int64
      c=0.25d0*(Jint(1,j)-Jint(2,j))-zi*0.5d0*Jint(9,j)
      if(abs(c)>eps) upper=upper+1_int64
    end do
    if(upper>int(huge(width),int64)) &
      error stop 'ED2_CACHE_COEFF_BOUND upper bound exceeds index range'
    width=int(upper)
  end subroutine coefficient_certified_cache_width

  subroutine make_wk_loc_and_ele(lv)
    use iso_fortran_env, only: file_storage_size,error_unit
    use state_lists, only: j_flip_ni, representative_SQ, findstate, list_fly, a_down_spin, &
      c_down_spin, a2_down_spin, c2_down_spin
    use input_param, only: NODmax,NODmin,NO_one,NO_two,p_one,p_two,list_s,list_r,explist, &
      Jint,hvec,NOS,local_NODmax,local_spin,wk_dim,MNTE
    implicit none
    integer, intent(in)::lv
    integer(basis_int) :: s
    integer(index_int) :: id, wk_dim1
    integer :: n0, n1, n2, i1, i2, dN
    integer :: ell(6),nominal_width,width_status
    integer(offset_int) :: i,j,jd,max_jd,batch_max,rowptr_length
    integer :: direct_status,prereq_status,alloc_status
    integer :: pass,first,last
    integer :: direct_batch_rows, batch_status, batch_ios, stage_rows
    integer :: method_status,physical_passes,spool_unit,io_status
    integer, parameter :: default_direct_batch_rows=64
    integer(offset_int) :: nominal_records,nominal_bytes,bounded_bytes
    integer(offset_int) :: entries,pos,extra_bytes,max_stage_bytes,batch_first,peak_bytes
    integer(offset_int) :: rows_generated,spool_bytes,spool_capacity,spool_size,spool_position
    integer(offset_int) :: spool_end_position,rowptr_bytes,staging_peak,first_entry,last_entry,generation_scratch
    character(len=16) :: width_setting,direct_setting,prereq_setting
    character(len=32) :: batch_setting
    character(len=16) :: method_setting
    character(len=256) :: io_message
    logical :: spool_build,spool_open,spool_first_touch
    integer, allocatable :: ni(:), st_list(:)
    integer(index_int), allocatable :: spool_target(:)
    complex(8), allocatable :: spool_coeff(:)
    complex(8) :: c
    !
    if(lv<1)error stop 'Hamiltonian cache requires a positive reduced dimension'
    if(wk_dim < 0)then
      wk_dim = lv
    else
      wk_dim = min(wk_dim,lv)
    end if
    cache_occupations=.false.
    if(wk_dim>0)cache_occupations=cache_flag('ED2_CACHE_OCCUPATIONS',.true.)
    occupation_rows_total=0_offset_int
    occupation_peak_bytes=0_offset_int
    !
    width_setting=''
    call get_environment_variable('ED2_CACHE_COEFF_BOUND',width_setting,status=width_status)
    if(width_status==0)then
      if(trim(adjustl(width_setting))/='0'.and.trim(adjustl(width_setting))/='1') &
        error stop 'ED2_CACHE_COEFF_BOUND must be 0 or 1'
    else if(width_status/=1)then
      error stop 'ED2_CACHE_COEFF_BOUND flag too long or invalid'
    end if
    cache_coeff_bound=width_status==0.and.trim(adjustl(width_setting))=='1'
    if(MNTE < 0)then
      wk_dim1=checked_index(2_basis_int*int(NO_one,basis_int)+8_basis_int*int(NO_two,basis_int)+ &
        1_basis_int,'Hamiltonian cache row width')
      if(cache_coeff_bound)then
        nominal_width=wk_dim1
        call coefficient_certified_cache_width(wk_dim1)
        if(wk_dim1<1.or.wk_dim1>nominal_width) &
          error stop 'ED2_CACHE_COEFF_BOUND invalid row width'
        nominal_records=checked_offset_product(int(nominal_width,offset_int),int(wk_dim,offset_int), &
          'Hamiltonian cache nominal record count')
        if(nominal_records<=huge(nominal_bytes)/cache_record_bytes)then
          nominal_bytes=nominal_records*cache_record_bytes
          bounded_bytes=padded_payload_bytes(int(wk_dim1,offset_int),int(wk_dim,offset_int))
          write(*,'(a,i0,a,i0,a,i0)') &
            'Hamiltonian cache: coefficient-bound width=',wk_dim1, &
            ', nominal_width=',nominal_width, &
            ', initial_bytes_saved=',nominal_bytes-bounded_bytes
        else
          ! Direct CSR does not allocate the hypothetical full padded cache.
          ! An unrepresentable diagnostic must not reject that valid path.
          write(*,'(a,i0,a,i0,a)') &
            'Hamiltonian cache: coefficient-bound width=',wk_dim1, &
            ', nominal_width=',nominal_width, &
            ', initial_bytes_saved=unrepresentable (nominal payload exceeds int64)'
        end if
      end if
    else
      wk_dim1=checked_index(int(MNTE,basis_int)+1_basis_int,'Hamiltonian cache row width')
      if(cache_coeff_bound) &
        write(*,'(a)') 'Hamiltonian cache: explicit MNTE override preserved'
    end if
    !
    ! Explicit opt-in direct CSR build: keep only one small staging batch.
    ! The same row-generating Fortran code is called by both paths.
    direct_setting=''
    call get_environment_variable('ED2_CSR_DIRECT_BUILD',direct_setting,status=direct_status)
    if(direct_status==0)then
      if(trim(adjustl(direct_setting))/='0'.and.trim(adjustl(direct_setting))/='1') &
        error stop 'ED2_CSR_DIRECT_BUILD must be 0 or 1'
    else if(direct_status/=1)then
      error stop 'ED2_CSR_DIRECT_BUILD flag too long or invalid'
    end if
    csr_direct_build=direct_status==0.and.trim(adjustl(direct_setting))=='1'
    spool_build=.false.
    spool_open=.false.
    spool_first_touch=.false.
    io_message=''
    if(csr_direct_build)then
      prereq_setting=''
      call get_environment_variable('ED2_CSR_COMPLEX_CACHE',prereq_setting,status=prereq_status)
      if(prereq_status/=0.or.trim(adjustl(prereq_setting))/='1') &
        error stop 'ED2_CSR_DIRECT_BUILD requires ED2_CSR_COMPLEX_CACHE=1'
      prereq_setting=''
      call get_environment_variable('ED2_CSR_RELEASE_PADDED_CACHE',prereq_setting,status=prereq_status)
      if(prereq_status/=0.or.trim(adjustl(prereq_setting))/='1') &
        error stop 'ED2_CSR_DIRECT_BUILD requires ED2_CSR_RELEASE_PADDED_CACHE=1'
      if(wk_dim/=lv)error stop 'ED2_CSR_DIRECT_BUILD requires fully cached matrix'
      call get_environment_variable('ED2_CSR_DIRECT_METHOD',method_setting,status=method_status)
      if(method_status==1)then
        method_setting='two_pass'
      else if(method_status/=0)then
        error stop 'ED2_CSR_DIRECT_METHOD invalid or too long'
      end if
      method_setting=adjustl(method_setting)
      if(trim(method_setting)/='two_pass'.and.trim(method_setting)/='spool') &
        error stop 'ED2_CSR_DIRECT_METHOD must be two_pass or spool'
      spool_build=trim(method_setting)=='spool'
      if(spool_build)spool_first_touch=cache_flag('ED2_CSR_SPOOL_FIRST_TOUCH',.true.)
      rowptr_length=csr_rowptr_extent(lv)
      csr_complex_cache=.true.
      csr_release_padded=.true.
      if(allocated(csr_rowptr))deallocate(csr_rowptr)
      if(allocated(csr_target))deallocate(csr_target)
      if(allocated(csr_coeff))deallocate(csr_coeff)
    end if

    dN = NODmax-NODmin
    max_jd=1
    if(csr_direct_build)then
      direct_batch_rows=default_direct_batch_rows
      call get_environment_variable('ED2_CSR_DIRECT_BATCH_ROWS',batch_setting,status=batch_status)
      if(batch_status==0)then
        batch_setting=adjustl(batch_setting)
        if(len_trim(batch_setting)==0.or.verify(trim(batch_setting),'0123456789')/=0) &
          error stop 'ED2_CSR_DIRECT_BATCH_ROWS must be an integer in 1..65536'
        read(batch_setting,*,iostat=batch_ios)direct_batch_rows
        if(batch_ios/=0)error stop 'ED2_CSR_DIRECT_BATCH_ROWS invalid integer'
        if(direct_batch_rows<1.or.direct_batch_rows>65536) &
          error stop 'ED2_CSR_DIRECT_BATCH_ROWS must be in 1..65536'
      else if(batch_status/=1)then
        error stop 'ED2_CSR_DIRECT_BATCH_ROWS invalid or too long'
      end if
      stage_rows=min(lv,direct_batch_rows)
      max_stage_bytes=padded_payload_bytes(int(wk_dim1,offset_int),int(stage_rows,offset_int))
      rows_generated=0_offset_int
      spool_bytes=0_offset_int
      spool_end_position=1_offset_int
      rowptr_bytes=csr_payload_bytes(rowptr_length,0_offset_int)
      staging_peak=checked_offset_add(rowptr_bytes,max_stage_bytes,'CSR staging peak bytes')
      if(spool_build)staging_peak=checked_offset_add(staging_peak,max_stage_bytes,'CSR spool staging peak bytes')
      generation_scratch=cache_generation_scratch_bytes()
      call guard_cache_allocation(checked_offset_add(staging_peak,generation_scratch, &
        'CSR construction scratch peak'),'CSR initial construction peak')
      allocate(ni(NODmax),st_list(NODmax),stat=alloc_status)
      if(alloc_status/=0)call fail_spool('transition scratch allocation failed','')
      allocate(csr_rowptr(rowptr_length),stat=alloc_status)
      if(alloc_status/=0)error stop 'ED2_CSR_DIRECT_BUILD rowptr allocation failed'
      csr_rowptr(1)=1_offset_int
      physical_passes=2
      if(spool_build)then
        physical_passes=1
        ! Native stream I/O has no record markers. Check file storage units,
        ! then verify the actual stream size after writing. IOLENGTH is not
        ! used: Intel's default direct-access RECL units can be four bytes
        ! even though stream positions and file storage units are bytes.
        if(file_storage_size/=8)error stop 'ED2_CSR_DIRECT_METHOD spool requires 8-bit file storage units'
        spool_capacity=checked_offset_product(int(wk_dim1,offset_int),int(stage_rows,offset_int), &
          'CSR spool batch capacity')
        rowptr_bytes=csr_payload_bytes(int(rowptr_length,offset_int),0_offset_int)
        staging_peak=checked_offset_add(rowptr_bytes, &
          checked_offset_product(2_offset_int,max_stage_bytes,'CSR spool staging bytes'), &
          'CSR spool staging peak bytes')
        allocate(spool_target(spool_capacity),spool_coeff(spool_capacity),stat=alloc_status)
        if(alloc_status/=0)error stop 'ED2_CSR_DIRECT_METHOD spool buffer allocation failed'
        ! The runtime chooses a unique scratch file; no user file is named
        ! or replaced. Scratch placement follows the compiler's runtime policy.
        open(newunit=spool_unit,status='scratch',access='stream',form='unformatted', &
          action='readwrite',iostat=io_status,iomsg=io_message)
        call check_spool_io(io_status,'open scratch stream',io_message)
        spool_open=.true.
      end if
      allocate(wk_loc(wk_dim1,stage_rows),wk_ele(wk_dim1,stage_rows),stat=alloc_status)
      if(alloc_status/=0)call fail_spool('batch allocation failed','')
      write(*,'(a,i0)')'ED2_CSR_DIRECT_BATCH_ROWS ',stage_rows
      write(*,'(a,a)')'ED2_CSR_DIRECT_METHOD ',trim(method_setting)
      ! Pass 1 counts occupied records with no global padded matrix.
      ! The default generates the rows again in pass 2. Spool mode instead
      ! retains each generated batch on disk and never regenerates a row.
      do pass=1,physical_passes
        ! The final loop increment and the provisional last row may lie
        ! beyond int32 even though every actual row index fits. Keep the
        ! batch ordinal in int64 and narrow only endpoints bounded by lv.
        do batch_first=1_offset_int,int(lv,offset_int),int(direct_batch_rows,offset_int)
          first=int(batch_first,index_int)
          last=int(min(int(lv,offset_int),batch_first+int(direct_batch_rows-1,offset_int)),index_int)
          call fill_cache_batch(first,last,batch_max,pass)
          rows_generated=checked_offset_add(rows_generated,int(last-first+1,offset_int), &
            'CSR direct generated row count')
          max_jd=max(max_jd,batch_max)
          ! The worker stores row counts in pass 1. Convert them to the
          ! ordered, checked prefix sum only after the parallel region.
          if(pass==1)then
            do i=int(first,offset_int),int(last,offset_int)
              csr_rowptr(i+1_offset_int)=checked_offset_add(csr_rowptr(i),csr_rowptr(i+1_offset_int), &
                'ED2_CSR_DIRECT_BUILD terminal row offset')
            end do
            if(spool_build)call write_spool_batch(first,last)
          end if
        end do
        if(pass==1)then
          entries=csr_rowptr(rowptr_length)-1_offset_int
          extra_bytes=csr_payload_bytes(int(rowptr_length,offset_int),entries)
          if(spool_build)then
            ! Flush catches deferred write errors before final CSR allocation.
            flush(spool_unit,iostat=io_status,iomsg=io_message)
            call check_spool_io(io_status,'flush failed',io_message)
            inquire(unit=spool_unit,size=spool_size,pos=spool_position,iostat=io_status,iomsg=io_message)
            call check_spool_io(io_status,'inspect scratch stream',io_message)
            if(spool_size/=spool_bytes.or.spool_position/=spool_end_position) &
              call fail_spool('scratch stream size mismatch','')
            rewind(spool_unit,iostat=io_status,iomsg=io_message)
            call check_spool_io(io_status,'rewind scratch stream',io_message)
            ! Neither staging representation overlaps the exact final arrays.
            deallocate(wk_loc,wk_ele,spool_target,spool_coeff,stat=alloc_status)
            if(alloc_status/=0)call fail_spool('staging deallocation failed','')
            peak_bytes=max(staging_peak,extra_bytes)
          else
            peak_bytes=checked_offset_add(extra_bytes,max_stage_bytes,'CSR direct construction peak bytes')
          end if
          ! Current payload includes row pointers and any retained staging.
          ! Only two-pass construction needs another generation workspace.
          bounded_bytes=checked_offset_product(entries,cache_record_bytes,'CSR final record bytes')
          if(spool_build)then
            bounded_bytes=checked_offset_add(bounded_bytes, &
              checked_offset_product(8_offset_int,int(NODmax,offset_int),'CSR outer transition scratch'), &
              'CSR final construction scratch')
          else
            bounded_bytes=checked_offset_add(bounded_bytes,generation_scratch,'CSR final construction scratch')
          end if
          if(spool_open)then
            call guard_cache_allocation(bounded_bytes,'CSR final construction peak',spool_unit)
          else
            call guard_cache_allocation(bounded_bytes,'CSR final construction peak')
          end if
          allocate(csr_target(entries),csr_coeff(entries),stat=alloc_status)
          if(alloc_status/=0)call fail_spool('CSR allocation failed','')
          if(spool_build)then
            if(spool_first_touch)call first_touch_spool_csr(lv)
            write(*,'(a,i0)')'ED2_CSR_SPOOL_FIRST_TOUCH ',merge(1,0,spool_first_touch)
            do batch_first=1_offset_int,int(lv,offset_int),int(direct_batch_rows,offset_int)
              first=int(batch_first,index_int)
              last=int(min(int(lv,offset_int),batch_first+int(direct_batch_rows-1,offset_int)),index_int)
              first_entry=csr_rowptr(first)
              last_entry=csr_rowptr(int(last,offset_int)+1_offset_int)-1_offset_int
              read(spool_unit,iostat=io_status,iomsg=io_message) &
                csr_target(first_entry:last_entry),csr_coeff(first_entry:last_entry)
              call check_spool_io(io_status,'read scratch batch',io_message)
            end do
            inquire(unit=spool_unit,pos=spool_position,iostat=io_status,iomsg=io_message)
            call check_spool_io(io_status,'inspect restored stream position',io_message)
            if(spool_position/=spool_end_position)call fail_spool('restored stream position mismatch','')
            close(spool_unit,status='delete',iostat=io_status,iomsg=io_message)
            call check_spool_io(io_status,'close scratch stream',io_message)
            spool_open=.false.
          end if
        end if
      end do
      if(.not.spool_build)deallocate(wk_loc,wk_ele)
      write(*,'(a,i0)')'ED2_CSR_DIRECT_ROWS_GENERATED ',rows_generated
      write(*,'(a,i0)')'ED2_CSR_DIRECT_SPOOL_BYTES ',spool_bytes
      write(*,'(a,i0,a,i0)') &
        'Hamiltonian action: csr-complex cache entries=',size(csr_coeff,kind=offset_int), &
        ', extra_bytes=',extra_bytes
      write(*,'(a,i0,a,i0,a,i0)') &
        'Hamiltonian action: csr-direct-build passes=',physical_passes, &
        ', max_staging_bytes=',max_stage_bytes, &
        ', peak_cache_payload_upper_bytes=',peak_bytes
    else
      bounded_bytes=padded_payload_bytes(int(wk_dim1,offset_int),int(wk_dim,offset_int))
      call guard_cache_allocation(checked_offset_add(bounded_bytes,cache_generation_scratch_bytes(), &
        'Padded construction scratch peak'),'Padded cache construction peak')
      allocate(ni(NODmax),st_list(NODmax),wk_loc(wk_dim1,wk_dim),wk_ele(wk_dim1,wk_dim),stat=alloc_status)
      if(alloc_status/=0)error stop 'Padded Hamiltonian cache allocation failed'
      call fill_cache_batch(1,wk_dim,max_jd,0)
    end if

    write(*,*) "Current MNTE = ", wk_dim1 - 1
    deallocate(ni,st_list)
    write(*,*) "Optimal MNTE = ", max_jd - 1

    if(.not.csr_direct_build)call configure_csr_complex_cache(lv)
    write(*,'(a,i0)')'ED2_CACHE_OCCUPATION_ROWS ',occupation_rows_total
    write(*,'(a,i0)')'ED2_CACHE_OCCUPATION_PEAK_BYTES ',occupation_peak_bytes
    return
  contains
    subroutine check_spool_io(status,context,message)
      integer, intent(in) :: status
      character(*), intent(in) :: context,message
      if(status/=0)call fail_spool(context,message)
    end subroutine check_spool_io

    subroutine fail_spool(context,message)
      character(*), intent(in) :: context,message
      integer :: close_status
      character(len=256) :: close_message
      if(spool_build)then
        write(error_unit,'(4a)')'ED2_CSR_DIRECT_METHOD spool ',trim(context),': ',trim(message)
      else
        write(error_unit,'(4a)')'ED2_CSR_DIRECT_BUILD ',trim(context),': ',trim(message)
      end if
      if(spool_open)then
        close(spool_unit,status='delete',iostat=close_status,iomsg=close_message)
        spool_open=.false.
        if(close_status/=0)write(error_unit,'(2a)')'CSR scratch cleanup failed: ',trim(close_message)
      end if
      error stop 1
    end subroutine fail_spool

    subroutine write_spool_batch(first,last)
      integer, intent(in) :: first,last
      integer :: ib
      integer(offset_int) :: row,j,occupied
      integer(offset_int) :: batch_entries,base,position
      base=csr_rowptr(first)
      batch_entries=csr_rowptr(int(last,offset_int)+1_offset_int)-base
      if(batch_entries<1_offset_int.or.batch_entries>spool_capacity) &
        call fail_spool('invalid scratch batch extent','')
      spool_bytes=checked_offset_product(csr_rowptr(int(last,offset_int)+1_offset_int)-1_offset_int,cache_record_bytes, &
        'CSR spool disk bytes')
      spool_end_position=checked_offset_add(spool_bytes,1_offset_int,'CSR spool terminal file position')
      ! Prefix sums already fix disjoint destinations. Packing preserves each
      ! generated row's full ordered records, including duplicate/zero terms.
      !$omp parallel do private(ib,j,occupied,position)
      do row=int(first,offset_int),int(last,offset_int)
        ib=int(row-int(first,offset_int)+1_offset_int,index_int)
        occupied=csr_rowptr(row+1_offset_int)-csr_rowptr(row)
        position=csr_rowptr(row)-base+1_offset_int
        do j=1,occupied
          spool_target(position)=wk_loc(j,ib)
          spool_coeff(position)=wk_ele(j,ib)
          position=position+1_offset_int
        end do
      end do
      !$omp end parallel do
      ! One bulk operation per batch, with no row-wise files or I/O in workers.
      write(spool_unit,iostat=io_status,iomsg=io_message) &
        spool_target(1:batch_entries),spool_coeff(1:batch_entries)
      call check_spool_io(io_status,'write failed',io_message)
    end subroutine write_spool_batch

    subroutine fill_cache_batch(first,last,batch_max,direct_pass)
      !$ use omp_lib, only: omp_get_num_threads
      integer, intent(in) :: first,last,direct_pass
      integer(offset_int), intent(out) :: batch_max
      integer :: ib,k,occupation_threads,occupation_status
      integer, parameter :: occupation_site_limit=16384
      integer(basis_int), parameter :: occupation_total_limit=2097152_basis_int
      integer(basis_int) :: occupation_queries,occupation_rows,occupation_setup
      integer, allocatable :: occupations(:)
      logical :: use_occupations
      integer(offset_int) :: occupation_used_rows,occupation_allocated_bytes
      batch_max=1
      occupation_used_rows=0_offset_int
      occupation_allocated_bytes=0_offset_int
    !$omp parallel private(n0,n1,n2,i1,i2,s,ni,id,ell,i,j,ib,st_list,c,jd,pos,k, &
    !$omp& occupation_threads,occupation_status,occupation_queries,occupation_rows,occupation_setup, &
    !$omp& occupations,use_occupations) reduction(max:batch_max) &
    !$omp& reduction(+:occupation_used_rows,occupation_allocated_bytes)
      ! Occupation counts are integers, so reusing them changes neither the
      ! Hamiltonian expressions nor their accumulation or record order.
      ! Allocate outside the row loop, then touch only occupied sites when
      ! filling and clearing a row. Bound this extra scratch to 64 KiB per
      ! worker and 8 MiB per team with the supported 32-bit site indices.
      occupation_threads=1
      !$ occupation_threads=omp_get_num_threads()
      use_occupations=.false.
      if(cache_occupations.and.NODmax>=2.and.NOS>=0.and.NOS<occupation_site_limit)then
        if(int(NOS,basis_int)+1_basis_int<= &
            occupation_total_limit/int(occupation_threads,basis_int))then
          occupation_queries=int(NO_one,basis_int)+2_basis_int*int(NO_two,basis_int)
          occupation_rows=max(1_basis_int, &
            (int(last,basis_int)-int(first,basis_int)+1_basis_int)/int(occupation_threads,basis_int))
          occupation_setup=2_basis_int*int(NODmax,basis_int)+ &
            (int(NOS,basis_int)+occupation_rows)/occupation_rows
          ! Sparse operators and tiny populations can cost less with COUNT.
          ! Estimate the saved scans against histogram setup and row clearing.
          if(occupation_queries>4_basis_int+occupation_setup/(int(NODmax,basis_int)-1_basis_int))then
            allocate(occupations(0:NOS),stat=occupation_status)
            if(occupation_status==0)then
              occupations=0
              use_occupations=.true.
              occupation_allocated_bytes=int(NOS+1,offset_int)*int(storage_size(0)/8,offset_int)
            end if
          end if
        end if
      end if
    !$omp do
    do i = int(first,offset_int), int(last,offset_int)
      ib = int(i-int(first,offset_int)+1_offset_int,index_int)
      wk_loc(1,ib)  = int(i,index_int)
      wk_loc(2:,ib) = 0
      wk_ele(:,ib) = zz
      jd = 2
      st_list = list_fly(list_s(i),NODmax,NODmin,NOS)
      if(use_occupations)then
        occupation_used_rows=occupation_used_rows+1_offset_int
        do k=1,NODmax
          occupations(st_list(k))=occupations(st_list(k))+1
        end do
        n0=occupations(0)
      else
        n0=count(st_list==0)
      end if
      !
      do j = 1, NO_one
        i1 = p_one(j)
        if(use_occupations)then
          n1=occupations(i1)
        else
          n1=count(st_list==i1)
        end if
        wk_ele(1,ib) = wk_ele(1,ib) + hvec(3,j) * (local_spin(i1)-n1)
        ! - term
        c = 0.5d0 * ( hvec(1,j) + zi * hvec(2,j) )
        if(n0 < dN .and. n1>0 .and. abs(c) > eps)then
          ni = a_down_spin(i1,st_list,NODmax)
          call representative_SQ(NODmax,s,ell,ni)
          call findstate(s,list_s,id,lv)
          if(id > 0)then
            if(jd > wk_dim1) error stop "MNTE is too small!!"
            wk_loc(jd,ib) = id
            wk_ele(jd,ib) = c &
              * sqrt((2.0d0*local_spin(i1)-n1+1)*n1) * list_r(id) / list_r(i) &
              * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
            jd = jd + 1
          end if
        end if
        ! + term
        c = 0.5d0 * ( hvec(1,j) - zi * hvec(2,j) )
        if( n0>0 .and. n1<local_NODmax(i1) .and. abs(c) > eps )then
          ni = c_down_spin(i1,st_list,NODmax)
          call representative_SQ(NODmax,s,ell,ni)
          call findstate(s,list_s,id,lv)
          if(id > 0)then
            if(jd > wk_dim1) error stop "MNTE is too small!!"
            wk_loc(jd,ib) = id
            wk_ele(jd,ib) = c &
              * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1)) &
              * list_r(id) / list_r(i) &
              * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
            jd = jd + 1
          end if
        end if
      end do
      !
      do j = 1, NO_two
        i1 = p_two(1,j)
        i2 = p_two(2,j)
        if(use_occupations)then
          n1=occupations(i1)
          n2=occupations(i2)
        else
          n1=count(st_list==i1)
          n2=count(st_list==i2)
        end if
        ! zz term
        wk_ele(1,ib) = wk_ele(1,ib) + Jint(3,j) * &
          (local_spin(i1)-n1)*(local_spin(i2)-n2)
        if(n1>0)then
          ! -z term
          c = 0.5d0 * ( zi * (Jint(4,j)+Jint(7,j)) - Jint(5,j) + Jint(8,j) )
          if(n0 < dN .and. abs(c) > eps)then
            ni = a_down_spin(i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              if(jd > wk_dim1) error stop "MNTE is too small!!"
              wk_loc(jd,ib) = id
              wk_ele(jd,ib) = c &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1)*(local_spin(i2)-n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
              jd = jd + 1
            end if
          end if
          ! -- term
          c = 0.25d0*(Jint(1,j) - Jint(2,j)) + zi * 0.5d0 * Jint(9,j)
          if(n0+1<dN .and. n2>0 .and. abs(c) > eps)then
            ni = a2_down_spin(i1,i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              if(jd > wk_dim1) error stop "MNTE is too small!!"
              wk_loc(jd,ib) = id
              wk_ele(jd,ib) = c &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1*(2.0d0*local_spin(i2)-n2+1)*n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
              jd = jd + 1
            end if
          end if
          ! -+ term
          c = 0.25d0*(Jint(1,j)+Jint(2,j)) - zi*0.5d0*Jint(6,j)
          if(n2<local_NODmax(i2) .and. abs(c) > eps)then
            ni = j_flip_ni(i1,i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              if(jd > wk_dim1) error stop "MNTE is too small!!"
              wk_loc(jd,ib) = id
              wk_ele(jd,ib) = c &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1*(n2+1)*(2.0d0*local_spin(i2)-n2) ) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
              jd = jd + 1
            end if
          end if
        end if
        if(n2>0)then
          ! z- term
          c = 0.5d0 * ( -zi * (Jint(4,j) - Jint(7,j)) + Jint(5,j) + Jint(8,j) )
          if(n0<dN .and. abs(c) > eps)then
            ni = a_down_spin(i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              if(jd > wk_dim1) error stop "MNTE is too small!!"
              wk_loc(jd,ib) = id
              wk_ele(jd,ib) = c &
                * sqrt((2.0d0*local_spin(i2)-n2+1)*n2)*(local_spin(i1)-n1) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
              jd = jd + 1
            end if
          end if
          ! +- term
          c = 0.25d0*(Jint(1,j)+Jint(2,j)) + zi*0.5d0*Jint(6,j)
          if(n1<local_NODmax(i1) .and. abs(c) > eps)then
            ni = j_flip_ni(i2,i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              if(jd > wk_dim1) error stop "MNTE is too small!!"
              wk_loc(jd,ib) = id
              wk_ele(jd,ib) = c &
                * sqrt((2.0d0*local_spin(i2)-n2+1)*n2*(n1+1)*(2.0d0*local_spin(i1)-n1) ) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
              jd = jd + 1
            end if
          end if
        end if
        if( n0>0 )then
          ! +z term
          c = 0.5d0 * ( -zi * ( Jint(4,j) + Jint(7,j) ) - Jint(5,j) + Jint(8,j) )
          if( n1<local_NODmax(i1) .and. abs(c) > eps )then
            ni = c_down_spin(i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              if(jd > wk_dim1) error stop "MNTE is too small!!"
              wk_loc(jd,ib) = id
              wk_ele(jd,ib) = c &
                * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1))*(local_spin(i2)-n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
              jd = jd + 1
            end if
          end if
          if( n2<local_NODmax(i2) )then
            ! z+ term
            c = 0.5d0 * ( zi * ( Jint(4,j) - Jint(7,j) ) + Jint(5,j) + Jint(8,j) )
            if( abs(c) > eps )then
              ni = c_down_spin(i2,st_list,NODmax)
              call representative_SQ(NODmax,s,ell,ni)
              call findstate(s,list_s,id,lv)
              if(id > 0)then
                if(jd > wk_dim1) error stop "MNTE is too small!!"
                wk_loc(jd,ib) = id
                wk_ele(jd,ib) = c &
                  * sqrt((n2+1)*(2.0d0*local_spin(i2)-n2))*(local_spin(i1)-n1) &
                  * list_r(id) / list_r(i) &
                  * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
                jd = jd + 1
              end if
            end if
            ! ++ term
            c = 0.25d0 * ( Jint(1,j) - Jint(2,j) ) - zi * 0.5d0 * Jint(9,j)
            if( n1<local_NODmax(i1) .and. n0>1 .and. abs(c) > eps )then
              ni = c2_down_spin(i1,i2,st_list,NODmax)
              call representative_SQ(NODmax,s,ell,ni)
              call findstate(s,list_s,id,lv)
              if(id > 0)then
                if(jd > wk_dim1) error stop "MNTE is too small!!"
                wk_loc(jd,ib) = id
                wk_ele(jd,ib) = c &
                  * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1)*(n2+1)*(2.0d0*local_spin(i2)-n2)) &
                  * list_r(id) / list_r(i) &
                  * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
                jd = jd + 1
              end if
            end if
          end if
        end if
        !
      end do
      !
      if(jd > batch_max) batch_max = jd
      ! The row generator appends records consecutively, including the
      ! diagonal. Validate and pack in the SAME parallel region, not a
      ! serial scan or another fork/join. Row order and accumulation order
      ! within each row are unchanged. Pass 2 writes disjoint CSR ranges.
      if(direct_pass/=0)then
        do j=1,jd-1
          if(wk_loc(j,ib)<1.or.wk_loc(j,ib)>lv) &
            error stop 'ED2_CSR_DIRECT_BUILD invalid target index'
        end do
        if(direct_pass==1)then
          csr_rowptr(i+1_offset_int)=int(jd-1,offset_int)
        else
          if(int(jd-1,offset_int)/=csr_rowptr(i+1_offset_int)-csr_rowptr(i)) &
            error stop 'ED2_CSR_DIRECT_BUILD two-pass row count mismatch'
          pos=csr_rowptr(i)
          do j=1,jd-1
            csr_target(pos)=wk_loc(j,ib)
            csr_coeff(pos)=wk_ele(j,ib)
            pos=pos+1_offset_int
          end do
          if(pos/=csr_rowptr(i+1_offset_int))error stop 'ED2_CSR_DIRECT_BUILD row copy mismatch'
        end if
      end if
      if(use_occupations)then
        do k=1,NODmax
          occupations(st_list(k))=0
        end do
      end if
    end do
    !$omp end do nowait
      if(allocated(occupations))deallocate(occupations)
    !$omp end parallel
      occupation_rows_total=checked_offset_add(occupation_rows_total,occupation_used_rows, &
        'Cache occupation row count')
      occupation_peak_bytes=max(occupation_peak_bytes,occupation_allocated_bytes)

    end subroutine fill_cache_batch
  end subroutine make_wk_loc_and_ele

  subroutine make_full_hamiltonian(lv,Ham) 
    use state_lists, only: j_flip_ni, representative_SQ, findstate, list_fly, a_down_spin, &
      c_down_spin, a2_down_spin, c2_down_spin
    use input_param, only: NODmax,NODmin,NO_one,NO_two,p_one,p_two,list_s,list_r,explist, &
      Jint,hvec,NOS,local_NODmax,local_spin
    implicit none
    integer, intent(in)::lv
    complex(8),intent(inout)::Ham(lv,lv)
    integer(basis_int) :: s
    integer(index_int) :: id
    integer :: n0, n1, n2, i1, i2, dN
    integer :: ell(6)
    integer(offset_int) :: i,j
    integer, allocatable :: ni(:), st_list(:)
    complex(8) :: c
    allocate(ni(NODmax),st_list(NODmax))
    dN = NODmax-NODmin
    !$omp parallel do private(n0,n1,n2,i1,i2,s,ni,id,ell,i,j,st_list,c)
    do i = 1_offset_int, int(lv,offset_int)
      st_list = list_fly(list_s(i),NODmax,NODmin,NOS)
      n0 = count(st_list == 0 )
      !
      do j = 1, NO_one
        i1 = p_one(j)
        n1 = count(st_list == i1)
        Ham(i,i) = Ham(i,i) + hvec(3,j) * (local_spin(i1)-n1)
        ! - term
        c = 0.5d0 * ( hvec(1,j) + zi * hvec(2,j) )
        if(n1>0 .and. n0 < dN .and. abs(c) > eps)then
          ni = a_down_spin(i1,st_list,NODmax)
          call representative_SQ(NODmax,s,ell,ni)
          call findstate(s,list_s,id,lv)
          if(id > 0)then
            Ham(i,id) = Ham(i,id) + c &
              * sqrt((2.0d0*local_spin(i1)-n1+1)*n1) &
              * list_r(id) / list_r(i) &
              * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
          end if
        end if
        ! + term
        c = 0.5d0 * ( hvec(1,j) - zi * hvec(2,j) )
        if( n0 > 0 .and. n1<local_NODmax(i1) .and. abs(c) > eps )then
          ni = c_down_spin(i1,st_list,NODmax)
          call representative_SQ(NODmax,s,ell,ni)
          call findstate(s,list_s,id,lv)
          if(id > 0)then
            Ham(i,id) = Ham(i,id) + c &
              * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1)) &
              * list_r(id) / list_r(i) &
              * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
          end if
        end if
      end do
      !
      do j = 1, NO_two
        i1 = p_two(1,j)
        i2 = p_two(2,j)
        n1 = count(st_list == i1)
        n2 = count(st_list == i2)
        ! zz term
        Ham(i,i) = Ham(i,i) + Jint(3,j) * &
          (local_spin(i1)-n1)*(local_spin(i2)-n2)
        if(n1>0)then
          ! -z term
          c = 0.5d0 * ( zi * (Jint(4,j)+Jint(7,j)) - Jint(5,j) + Jint(8,j) )
          if(n0 < dN .and. abs(c) > eps)then
            ni = a_down_spin(i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              Ham(i,id) = Ham(i,id) + c &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1)*(local_spin(i2)-n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
            end if
          end if
          ! -- term
          c = 0.25d0*(Jint(1,j) - Jint(2,j)) + zi * 0.5d0 * Jint(9,j)
          if(n0+1 < dN .and. n2>0 .and. abs(c) > eps)then
            ni = a2_down_spin(i1,i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              Ham(i,id) = Ham(i,id) + c &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1*(2.0d0*local_spin(i2)-n2+1)*n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
            end if
          end if
          ! -+ term
          c = 0.25d0*(Jint(1,j)+Jint(2,j)) - zi*0.5d0*Jint(6,j)
          if(n2<local_NODmax(i2) .and. abs(c) > eps)then
            ni = j_flip_ni(i1,i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              Ham(i,id) = Ham(i,id) + c &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1*(n2+1)*(2.0d0*local_spin(i2)-n2) ) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
            end if
          end if
        end if
        if(n2>0)then
          ! z- term
          c = 0.5d0 * ( -zi * (Jint(4,j) - Jint(7,j)) + Jint(5,j) + Jint(8,j) )
          if(n0 < dN .and. abs(c) > eps)then
            ni = a_down_spin(i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              Ham(i,id) = Ham(i,id) + c &
                * sqrt((2.0d0*local_spin(i2)-n2+1)*n2)*(local_spin(i1)-n1) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
            end if
          end if
          ! +- term
          c = 0.25d0*(Jint(1,j)+Jint(2,j)) + zi*0.5d0*Jint(6,j)
          if(n1<local_NODmax(i1) .and. abs(c) > eps)then
            ni = j_flip_ni(i2,i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              Ham(i,id) = Ham(i,id) + c &
                * sqrt((2.0d0*local_spin(i2)-n2+1)*n2*(n1+1)*(2.0d0*local_spin(i1)-n1) ) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
            end if
          end if
          !
        end if
        if( n0>0 )then
          ! +z term
          c = 0.5d0 * ( -zi * ( Jint(4,j) + Jint(7,j) ) - Jint(5,j) + Jint(8,j) )
          if( n1<local_NODmax(i1) .and. abs(c) > eps )then
            ni = c_down_spin(i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              Ham(i,id) = Ham(i,id) + c &
                * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1))*(local_spin(i2)-n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
            end if
          end if
          if( n2<local_NODmax(i2) )then
            ! z+ term
            c = 0.5d0 * ( zi * ( Jint(4,j) - Jint(7,j) ) + Jint(5,j) + Jint(8,j) )
            if( abs(c) > eps )then
              ni = c_down_spin(i2,st_list,NODmax)
              call representative_SQ(NODmax,s,ell,ni)
              call findstate(s,list_s,id,lv)
              if(id > 0)then
                Ham(i,id) = Ham(i,id) + c &
                  * sqrt((n2+1)*(2.0d0*local_spin(i2)-n2))*(local_spin(i1)-n1) &
                  * list_r(id) / list_r(i) &
                  * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
              end if
            end if
            ! ++ term
            c = 0.25d0 * ( Jint(1,j) - Jint(2,j) ) - zi * 0.5d0 * Jint(9,j)
            if( n1<local_NODmax(i1) .and. n0>1 .and. abs(c) > eps )then
              ni = c2_down_spin(i1,i2,st_list,NODmax)
              call representative_SQ(NODmax,s,ell,ni)
              call findstate(s,list_s,id,lv)
              if(id > 0)then
                Ham(i,id) = Ham(i,id) + c &
                  * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1)*(n2+1)*(2.0d0*local_spin(i2)-n2)) &
                  * list_r(id) / list_r(i) &
                  * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6))
              end if
            end if
          end if
        end if
        !
      end do
    end do

    return
  end subroutine make_full_hamiltonian
  !
  subroutine ham_to_vec_wave_vector(v0,v1,lv,NODmax,NODmin,list_s,list_r,explist) 
    use state_lists, only: j_flip_ni, representative_SQ, findstate, list_fly,a_down_spin,c_down_spin,&
      a2_down_spin, c2_down_spin
    use input_param, only: NO_one,NO_two,p_one,p_two,Jint,hvec,NOS,local_NODmax,local_spin,&
      L1,L2,L3,L4,L5,L6,wk_dim
    integer, intent(in) :: lv
    complex(8), intent(in) :: v1(lv)
    complex(8), intent(out) :: v0(lv)
    integer, intent(in) :: NODmax,NODmin
    real(8), intent(in) :: list_r(1:lv)           
    integer(basis_int), intent(in)::list_s(1:lv)
    complex(8),intent(in)::explist(L1,L2,L3,L4,L5,L6)
    integer :: ell(6)
    integer(offset_int) :: i,j
    integer, allocatable ::ni(:), st_list(:)
    integer(basis_int) :: s
    integer(offset_int) :: pos
    integer(index_int) :: id,wk_dim1
    integer :: n0, n1, n2, i1, i2, dN
    complex(8) :: c

    ! Scratch state transitions are needed only for uncached rows.
    ! Fully cached H*x must not allocate these arrays per application.
    if(wk_dim<lv)allocate(ni(NODmax),st_list(NODmax))
    dN = NODmax - NODmin

    if(csr_complex_cache)then
      ! The padded array is intentionally absent in CSR release mode.
      wk_dim1=0
    else
      if(.not.allocated(wk_ele))error stop 'ED2 cached matrix unavailable'
      wk_dim1=size(wk_ele,1)
    end if

    if(csr_complex_cache)then
      !$omp parallel do schedule(static) private(i,pos)
      do i = 1_offset_int, int(wk_dim,offset_int)
        v0(i) = 0.0d0
        do pos = csr_rowptr(i),csr_rowptr(i+1_offset_int)-1_offset_int
          v0(i) = v0(i) + csr_coeff(pos) * v1(csr_target(pos))
        end do
      end do
    else
      !$omp parallel do schedule(static) private(i,j)
      do i = 1_offset_int, int(wk_dim,offset_int)
        v0(i) = 0.0d0
        do j = 1, wk_dim1
          if(wk_loc(j,i) == 0) exit
          v0(i) = v0(i) + wk_ele(j,i) * v1(wk_loc(j,i))
        end do
      end do
    end if
    ! Fully cached actions have no on-the-fly work. Avoid waking another
    ! OpenMP team for an empty loop on every H*x application.
    if(wk_dim==lv)return

    !$omp parallel do private(n0,n1,n2,i1,i2,s,ni,id,ell,i,j,st_list,c)
    do i = int(wk_dim,offset_int)+1_offset_int, int(lv,offset_int)
      v0(i) = (0.0d0, 0.0d0)
      st_list = list_fly(list_s(i),NODmax,NODmin,NOS)
      n0 = count(st_list == 0 )
      !
      do j = 1, NO_one
        i1 = p_one(j)
        n1 = count(st_list == i1)
        v0(i) = v0(i) + hvec(3,j) * (local_spin(i1)-n1) * v1(i)
        ! - term
        c = 0.5d0 * ( hvec(1,j) + zi * hvec(2,j) )
        if(n0 < dN .and. n1>0 .and. abs(c) > eps)then
          ni = a_down_spin(i1,st_list,NODmax)
          call representative_SQ(NODmax,s,ell,ni)
          call findstate(s,list_s,id,lv)
          if(id > 0)then
            v0(i) = v0(i) + c &
              * sqrt((2.0d0*local_spin(i1)-n1+1)*n1) * list_r(id) / list_r(i) &
              * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
          end if
        end if
        ! + term
        c = 0.5d0 * ( hvec(1,j) - zi * hvec(2,j) )
        if( n0>0 .and. n1<local_NODmax(i1) .and. abs(c) > eps )then
          ni = c_down_spin(i1,st_list,NODmax)
          call representative_SQ(NODmax,s,ell,ni)
          call findstate(s,list_s,id,lv)
          if(id > 0)then
            v0(i) = v0(i) + c &
              * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1)) &
              * list_r(id) / list_r(i) &
              * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
          end if
        end if
      end do
      !
      do j = 1, NO_two
        i1 = p_two(1,j)
        i2 = p_two(2,j)
        n1 = count(st_list == i1)
        n2 = count(st_list == i2)
        ! zz term
        v0(i) = v0(i) + Jint(3,j) * &
          (local_spin(i1)-n1)*(local_spin(i2)-n2) * v1(i)
        if(n1>0)then
          ! -z term
          c = 0.5d0 * ( zi * (Jint(4,j)+Jint(7,j)) - Jint(5,j) + Jint(8,j) )
          if(n0 < dN .and. abs(c) > eps)then
            ni = a_down_spin(i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              v0(i) = v0(i) + c &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1)*(local_spin(i2)-n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          ! -- term
          c = 0.25d0*(Jint(1,j) - Jint(2,j)) + zi * 0.5d0 * Jint(9,j)
          if(n0+1<dN .and. n2>0 .and. abs(c) > eps)then
            ni = a2_down_spin(i1,i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              v0(i) = v0(i) + c &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1*(2.0d0*local_spin(i2)-n2+1)*n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          ! -+ term
          c = 0.25d0*(Jint(1,j)+Jint(2,j)) - zi*0.5d0*Jint(6,j)
          if(n2<local_NODmax(i2) .and. abs(c) > eps)then
            ni = j_flip_ni(i1,i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              v0(i) = v0(i) + c &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1*(n2+1)*(2.0d0*local_spin(i2)-n2) ) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
        end if
        if(n2>0)then
          ! z- term
          c = 0.5d0 * ( -zi * (Jint(4,j) - Jint(7,j)) + Jint(5,j) + Jint(8,j) )
          if(n0<dN .and. abs(c) > eps)then
            ni = a_down_spin(i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              v0(i) = v0(i) + c &
                * sqrt((2.0d0*local_spin(i2)-n2+1)*n2)*(local_spin(i1)-n1) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          ! +- term
          c = 0.25d0*(Jint(1,j)+Jint(2,j)) + zi*0.5d0*Jint(6,j)
          if(n1<local_NODmax(i1) .and. abs(c) > eps)then
            ni = j_flip_ni(i2,i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              v0(i) = v0(i) + c &
                * sqrt((2.0d0*local_spin(i2)-n2+1)*n2*(n1+1)*(2.0d0*local_spin(i1)-n1) ) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          !
        end if
        if( n0>0 )then
          ! +z term
          c = 0.5d0 * ( -zi * ( Jint(4,j) + Jint(7,j) ) - Jint(5,j) + Jint(8,j) )
          if( n1<local_NODmax(i1) .and. abs(c) > eps )then
            ni = c_down_spin(i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              v0(i) = v0(i) + c &
                * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1))*(local_spin(i2)-n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          if( n2<local_NODmax(i2) )then
            ! z+ term
            c = 0.5d0 * ( zi * ( Jint(4,j) - Jint(7,j) ) + Jint(5,j) + Jint(8,j) )
            if( abs(c) > eps )then
              ni = c_down_spin(i2,st_list,NODmax)
              call representative_SQ(NODmax,s,ell,ni)
              call findstate(s,list_s,id,lv)
              if(id > 0)then
                v0(i) = v0(i) + c &
                  * sqrt((n2+1)*(2.0d0*local_spin(i2)-n2))*(local_spin(i1)-n1) &
                  * list_r(id) / list_r(i) &
                  * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
              end if
            end if
            ! ++ term
            c = 0.25d0 * ( Jint(1,j) - Jint(2,j) ) - zi * 0.5d0 * Jint(9,j)
            if( n1<local_NODmax(i1) .and. n0>1 .and. abs(c) > eps )then
              ni = c2_down_spin(i1,i2,st_list,NODmax)
              call representative_SQ(NODmax,s,ell,ni)
              call findstate(s,list_s,id,lv)
              if(id > 0)then
                v0(i) = v0(i) + c &
                  * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1)*(n2+1)*(2.0d0*local_spin(i2)-n2)) &
                  * list_r(id) / list_r(i) &
                  * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
              end if
            end if
          end if
        end if
        !
      end do
    end do

    return
  end subroutine ham_to_vec_wave_vector
  !
  subroutine calcu_lm(v1,lv,NODmax,NODmin,expe_lm,NOS,list_n,non)
    use state_lists, only: list_fly, a_down_spin, c_down_spin, representative_SQ, findstate
    use input_param, only: list_s, local_spin, explist, list_r, local_NODmax
    implicit none
    integer, intent(in) :: lv, NODmax, NODmin, NOS, non
    complex(8), intent(in) :: v1(lv)
    integer, intent(in) :: list_n(non)
    real(8), intent(inout) :: expe_lm(3,NOS)
    integer(basis_int) :: s
    integer(index_int) :: j,i1,id,ell(6)
    integer(offset_int) :: i
    integer :: n0, n1, dN
    real(8) :: expval(3)
    integer, allocatable :: ni(:), st_list(:)
    complex(8) :: c
    allocate(ni(NODmax), st_list(NODmax))
    !
    expval = 0.0d0
    dN = NODmax-NODmin
    !
    !$omp parallel do private(n0,n1,i1,i,j,st_list,s,ni,id,ell,c) reduction(+:expval)
    do i = 1_offset_int, int(lv,offset_int)
      st_list = list_fly(list_s(i),NODmax,NODmin,NOS)
      n0 = count(st_list == 0 )
      !
      do j = 1, non
        ! diagonal term
        i1 = list_n(j)
        n1 = count(st_list == i1)
        expval(3) = expval(3) + (local_spin(i1)-n1) * dble( conjg(v1(i))*v1(i) )
        ! - term
        if(n0<dN .and. n1>0)then
          ni = a_down_spin(i1,st_list,NODmax)
          call representative_SQ(NODmax,s,ell,ni)
          call findstate(s,list_s,id,lv)
          if(id > 0)then
            c = conjg(v1(i)) * 0.5d0 &
              * sqrt((2.0d0*local_spin(i1)-n1+1)*n1) * list_r(id) / list_r(i) &
              * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            expval(1) = expval(1) + dble(c)
            expval(2) = expval(2) - aimag(c)
          end if
        end if
        ! + term
        if( n0>0 .and. n1<local_NODmax(i1) )then
          ni = c_down_spin(i1,st_list,NODmax)
          call representative_SQ(NODmax,s,ell,ni)
          call findstate(s,list_s,id,lv)
          if(id > 0)then
            c = conjg(v1(i)) * 0.5d0 &
              * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1)) &
              * list_r(id) / list_r(i) &
              * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            expval(1) = expval(1) + dble(c)
            expval(2) = expval(2) + aimag(c)
          end if
        end if
        !
      end do
    end do
    !
    expval = expval / non
    !
    !$omp parallel do
    do i = 1, non
      expe_lm(1:3,list_n(i)) = expval(1:3)
    end do
    !
    return
  end subroutine calcu_lm
  !
  subroutine calcu_cf(v1,lv,NODmax,NODmin,expe_cf,p_two_cf)
    use state_lists, only: list_fly,a_down_spin,representative_SQ,findstate,a2_down_spin,&
      j_flip_ni,c_down_spin,c2_down_spin
    use input_param, only: local_spin,NOS,list_s,L1,L2,L3,L4,L5,L6,explist,list_r,local_NODmax
    implicit none
    integer, intent(in) :: lv, NODmax, NODmin
    complex(8), intent(in) :: v1(lv)
    complex(8), intent(inout) :: expe_cf(3,3)
    integer, intent(in) :: p_two_cf(2)
    integer(basis_int) :: s
    integer(index_int) :: i1,i2,n0,n1,n2,id,ell(6),j,V,a,b,dN
    integer(offset_int) :: i,volume64
    complex(8) :: expval(3,3)
    integer, allocatable :: ni(:), st_list(:), p_two(:,:)
    logical, allocatable :: fswap(:)
    volume64=checked_offset_product(int(L1,offset_int),int(L2,offset_int),'Correlation symmetry volume')
    volume64=checked_offset_product(volume64,int(L3,offset_int),'Correlation symmetry volume')
    volume64=checked_offset_product(volume64,int(L4,offset_int),'Correlation symmetry volume')
    volume64=checked_offset_product(volume64,int(L5,offset_int),'Correlation symmetry volume')
    volume64=checked_offset_product(volume64,int(L6,offset_int),'Correlation symmetry volume')
    V=checked_index(volume64,'Correlation symmetry volume')
    allocate(ni(NODmax), st_list(NODmax),p_two(2,V),fswap(V))
    !
    expval = 0.0d0
    dN = NODmax-NODmin
    !
    call mk_p_two_and_fswap
    !
    !$omp parallel do private(n0,n1,n2,i1,i2,s,ni,id,ell,i,j,st_list,a,b) reduction(+:expval)
    do i = 1_offset_int, int(lv,offset_int)
      st_list = list_fly(list_s(i),NODmax,NODmin,NOS)
      n0 = count(st_list == 0)
      !
      do j = 1, V
        i1 = p_two(1,j)
        i2 = p_two(2,j)
        n1 = count(st_list == i1)
        n2 = count(st_list == i2)
        ! zz term
        expval(1,1) = expval(1,1) + conjg(v1(i)) * &
          (local_spin(i1)-n1)*(local_spin(i2)-n2) * v1(i)
        if(n1>0)then
          ! -z term
          if(n0<dN)then
            ni = a_down_spin(i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              call get_a_b(a,b,2,1,fswap(j))
              expval(a,b) = expval(a,b) + conjg(v1(i)) &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1)*(local_spin(i2)-n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          ! -- term
          if(n0+1<dN .and. n2>0)then
            ni = a2_down_spin(i1,i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              expval(2,2) = expval(2,2) + conjg(v1(i)) &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1*(2.0d0*local_spin(i2)-n2+1)*n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          ! -+ term
          if(n2<local_NODmax(i2))then
            ni = j_flip_ni(i1,i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              call get_a_b(a,b,2,3,fswap(j))
              expval(a,b) = expval(a,b) + conjg(v1(i)) &
                * sqrt((2.0d0*local_spin(i1)-n1+1)*n1*(n2+1)*(2.0d0*local_spin(i2)-n2) ) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
        end if
        if(n2>0)then
          ! z- term
          if(n0<dN)then
            ni = a_down_spin(i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              call get_a_b(a,b,1,2,fswap(j))
              expval(a,b) = expval(a,b) + conjg(v1(i)) &
                * sqrt((2.0d0*local_spin(i2)-n2+1)*n2)*(local_spin(i1)-n1) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          ! +- term
          if(n1<local_NODmax(i1))then
            ni = j_flip_ni(i2,i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              call get_a_b(a,b,3,2,fswap(j))
              expval(a,b) = expval(a,b) + conjg(v1(i)) &
                * sqrt((2.0d0*local_spin(i2)-n2+1)*n2*(n1+1)*(2.0d0*local_spin(i1)-n1) ) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          !
        end if
        if( n0>0 )then
          ! +z term
          if( n1<local_NODmax(i1) )then
            ni = c_down_spin(i1,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              call get_a_b(a,b,3,1,fswap(j))
              expval(a,b) = expval(a,b) + conjg(v1(i)) &
                * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1))*(local_spin(i2)-n2) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
          end if
          if( n2<local_NODmax(i2) )then
            ! z+ term
            ni = c_down_spin(i2,st_list,NODmax)
            call representative_SQ(NODmax,s,ell,ni)
            call findstate(s,list_s,id,lv)
            if(id > 0)then
              call get_a_b(a,b,1,3,fswap(j))
              expval(a,b) = expval(a,b) + conjg(v1(i)) &
                * sqrt((n2+1)*(2.0d0*local_spin(i2)-n2))*(local_spin(i1)-n1) &
                * list_r(id) / list_r(i) &
                * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
            end if
            ! ++ term
            if( n1<local_NODmax(i1) .and. n0>1 )then
              ni = c2_down_spin(i1,i2,st_list,NODmax)
              call representative_SQ(NODmax,s,ell,ni)
              call findstate(s,list_s,id,lv)
              if(id > 0)then
                expval(3,3) = expval(3,3) + conjg(v1(i)) &
                  * sqrt((n1+1)*(2.0d0*local_spin(i1)-n1)*(n2+1)*(2.0d0*local_spin(i2)-n2)) &
                  * list_r(id) / list_r(i) &
                  * explist(ell(1),ell(2),ell(3),ell(4),ell(5),ell(6)) * v1(id)
              end if
            end if
          end if
        end if
        !
       end do
    end do
    !
    expe_cf = expval / V
    !
    return
    !
  contains
    !
    subroutine get_a_b(a,b,c,d,f)
      integer :: a, b, c, d
      logical :: f
      if(f)then
        a = d; b = c
      else
        a = c; b = d
      end if
    end subroutine get_a_b
    !
    subroutine mk_p_two_and_fswap
      use input_param, only: L1,L2,L3,L4,L5,L6, &
        shift_1,shift_2,shift_3,shift_4,shift_5,shift_6
      implicit none
      integer :: i1,i2,i3,i4,i5,i6,t
      integer :: pp_two(2)
      t = 0
      pp_two(1:2) = p_two_cf(1:2)
      do i6 = 1, L6
        pp_two(:) = shift_6(pp_two(:))
        do i5 = 1, L5
          pp_two(:) = shift_5(pp_two(:))
          do i4 = 1, L4
            pp_two(:) = shift_4(pp_two(:))
            do i3 = 1, L3
              pp_two(:) = shift_3(pp_two(:))
              do i2 = 1, L2
                pp_two(:) = shift_2(pp_two(:))
                do i1 = 1, L1
                  pp_two(:) = shift_1(pp_two(:))
                  t = t + 1
                  if(pp_two(1) < pp_two(2))then
                    p_two(1:2,t) = pp_two(1:2)
                    fswap(t) = .false.
                  else
                    p_two(1:2,t) = pp_two(2:1:-1)
                    fswap(t) = .true.
                  end if
                end do
              end do
            end do
          end do
        end do
      end do
      return
    end subroutine mk_p_two_and_fswap
    !
  end subroutine calcu_cf
  !
end module ham2vec
