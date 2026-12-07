! Small real symmetry tables exercise every later resource guard.  No large
! synthetic arrays or geometry/particle-specific production code is used.
program lex_resource_memory_driver
  use iso_c_binding, only: c_int,c_char,c_null_char
  use ed2_kinds, only: offset_int
  use input_param
  use lex_symmetry, only: lex_table_bytes,lex_ready,lex_reset,lex_prepare
  use state_lists, only: get_cum_ltd_rep_combination,allocate_lists_omp_SQ,prepare_representative_convention
  use ham2vec, only: make_wk_loc_and_ele,current_cache_payload_bytes
  use lanczos, only: lanczos_routines
  implicit none
  interface
    integer(c_int) function c_setenv(name,value,overwrite) bind(C,name='setenv')
      import c_int,c_char
      character(kind=c_char), intent(in) :: name(*),value(*)
      integer(c_int), value :: overwrite
    end function c_setenv
  end interface
  character(len=32) :: mode,boundary
  character(len=256) :: reason
  integer(offset_int) :: base,table,required,limit
  integer,allocatable :: generators(:,:)
  integer :: j
  logical :: ok
  call get_command_argument(1,mode)
  call get_command_argument(2,boundary)
  if(trim(mode)=='input')then
    call read_ip()
    write(*,'(a)')'LEX_RESOURCE_INPUT_PASS'
    stop
  end if
  call setup_model()
  table=lex_table_bytes
  base=resident_input_payload_bytes()
  if(table<=0_offset_int.or.base<=table)error stop 'Missing actual symmetry payload'
  write(*,'(a,i0)')'LEX_RESOURCE_TABLE_BYTES ',table
  write(*,'(a,i0)')'LEX_RESOURCE_BASE_BYTES ',base
  select case(trim(mode))
  case('reset')
    allocate(psi(THS,1),ene(1))
    if(resident_input_payload_bytes()-resident_input_payload_bytes(.false.)/=24_offset_int) &
      error stop 'Vector payload selection changed'
    base=resident_input_payload_bytes()
    call lex_reset()
    if(lex_ready.or.lex_table_bytes/=0_offset_int)error stop 'Lex reset did not clear its counter'
    if(resident_input_payload_bytes()/=base-table)error stop 'Reset left stale registered bytes'
    call prepare_representative_convention()
    if(lex_table_bytes/=table.or.resident_input_payload_bytes()/=base) &
      error stop 'Repeated lex preparation changed resident accounting'
    allocate(generators(0:NOS,6))
    generators(:,1)=shift_1; generators(:,2)=shift_2; generators(:,3)=shift_3
    generators(:,4)=shift_4; generators(:,5)=shift_5; generators(:,6)=shift_6
    call lex_prepare(NOS,generators,[L1,L2,L3,L4,L5,L6],[M1,M2,M3,M4,M5,M6], &
      local_NODmax,ok,reason,max_words=0)
    if(ok.or.lex_ready.or.lex_table_bytes/=0_offset_int)error stop 'Failed setup retained a counter'
    if(resident_input_payload_bytes()/=base-table)error stop 'Failed setup left stale registered bytes'
    call set_environment('ED2_REPRESENTATIVE','colex')
    call prepare_representative_convention()
    if(resident_input_payload_bytes()/=base-table)error stop 'Colex counted released lex tables'
    call set_environment('ED2_REPRESENTATIVE','lex')
    call prepare_representative_convention()
    if(resident_input_payload_bytes()/=base)error stop 'Lex reuse lost resident accounting'
    write(*,'(a)')'LEX_RESOURCE_RESET_PASS'
  case('cache')
    ! One diagonal record, one OpenMP worker, and two transition buffers.
    required=base+20_offset_int*int(THS,offset_int)+16_offset_int
    call apply_boundary()
    call make_wk_loc_and_ele(THS)
    if(current_cache_payload_bytes()/=20_offset_int)error stop 'Unexpected fixture cache payload'
    write(*,'(a)')'LEX_RESOURCE_CACHE_PASS'
  case('solver')
    call make_wk_loc_and_ele(THS)
    ! The one-dimensional fixture needs one projected Lanczos coordinate.
    required=base+current_cache_payload_bytes()+64_offset_int+112_offset_int+24_offset_int
    call apply_boundary()
    call lanczos_routines(ene,THS,psi)
    if(abs(ene(1)-1.0d0)>1.0d-10)error stop 'Fixture energy mismatch'
    write(*,'(a)')'LEX_RESOURCE_SOLVER_PASS'
  case('checkpoint')
    call write_basis_provenance(THS)
    required=base+36_offset_int*int(NOS,offset_int)+24_offset_int
    call apply_boundary()
    call verify_basis_provenance(THS)
    write(*,'(a)')'LEX_RESOURCE_CHECKPOINT_PASS'
  case('restart')
    allocate(psi(THS,1),ene(1))
    psi=(1.0d0,0.0d0); ene=1.0d0; wr_wf=1
    call write_wf(THS,1,1,1,ene)
    deallocate(psi,ene)
    required=base+16_offset_int*int(THS,offset_int)+36_offset_int*int(NOS,offset_int)+24_offset_int
    call apply_boundary()
    re_wf=1
    call read_wf(THS,1,1,1)
    if(psi(1,1)/=(1.0d0,0.0d0).or.ene(1)/=1.0d0)error stop 'Restart values changed'
    write(*,'(a)')'LEX_RESOURCE_RESTART_PASS'
  case default
    error stop 'Unknown resource-memory fixture mode'
  end select
contains
  subroutine set_environment(name,value)
    character(*),intent(in)::name,value
    integer(c_int)::status
    status=c_setenv(trim(name)//c_null_char,trim(value)//c_null_char,1_c_int)
    if(status/=0_c_int)error stop 'Unable to set the fixture resource limit'
  end subroutine set_environment

  subroutine apply_boundary()
    character(len=32)::value
    select case(trim(boundary))
    case('exact'); limit=required
    case('below'); limit=required-1_offset_int
    case('omit-lex'); limit=required-table
    case default; error stop 'Unknown resource-memory boundary'
    end select
    write(value,'(i0)')limit
    write(*,'(a,i0)')'LEX_RESOURCE_REQUIRED_BYTES ',required
    write(*,'(a,i0)')'LEX_RESOURCE_LIMIT_BYTES ',limit
    call set_environment('ED2_MEMORY_LIMIT_BYTES',trim(value))
  end subroutine apply_boundary

  subroutine setup_model()
    ! Translation-invariant four-site spin-1/2 Zeeman model, m=1, k=0.
    ! ED2 uses +h*S_z here; its one-dimensional reduced Hamiltonian is [+1].
    NOS=4; NODmax=1; NODmin=1; NO_one=4; NO_two=0; ALG=1
    L1=4; L2=1; L3=1; L4=1; L5=1; L6=1
    M1=0; M2=0; M3=0; M4=0; M5=0; M6=0
    MNTE=0; wk_dim=-1; cal_cf=0; cal_lm=0; wr_wf=0; re_wf=0; FILE_wf='./'
    allocate(p_one(NOS),p_two(2,0),Jint(9,0),hvec(3,NOS),local_NODmax(NOS),local_spin(NOS))
    allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS),shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
    allocate(explist(L1,L2,L3,L4,L5,L6))
    p_one=[(j,j=1,NOS)]; local_NODmax=1; local_spin=0.5d0
    hvec=0.0d0; hvec(3,:)=1.0d0; explist=(1.0d0,0.0d0)
    shift_1=[0,2,3,4,1]
    shift_2=[(j,j=0,NOS)]; shift_3=shift_2; shift_4=shift_2; shift_5=shift_2; shift_6=shift_2
    call get_cum_ltd_rep_combination(NOS,NODmax,NODmin,local_NODmax)
    call allocate_lists_omp_SQ()
    if(THS/=1)error stop 'Unexpected fixture basis dimension'
  end subroutine setup_model
end program lex_resource_memory_driver
