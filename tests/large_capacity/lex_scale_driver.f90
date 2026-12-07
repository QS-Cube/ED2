! Test fixture only: periodic cubic spin-1/2, fixed population, Gamma/full Oh.
! Production symmetry/basis/cache routines are used without geometric shortcuts.
program lex_capacity_driver
  use iso_fortran_env, only: int64, real64, output_unit
  use omp_lib, only: omp_get_wtime, omp_get_num_threads
  use ed2_kinds, only: offset_int, checked_offset_add, checked_offset_product, &
    require_memory_budget, require_allocation
  use input_param
  use state_lists, only: get_cum_ltd_rep_combination, raw_basis_dimension, allocate_lists_omp_SQ
  use lex_symmetry, only: lex_table_bytes, lex_peak_table_bytes, lex_setup_seconds
  use ham2vec, only: make_wk_loc_and_ele, ham_to_vec_wave_vector, &
    csr_rowptr, csr_target, csr_coeff, wk_loc, wk_ele, current_cache_payload_bytes
  use lanczos, only: lanczos_routines, lanczos_steps=>ite_lancz
  use blas_lapack_interfaces, only: dznrm2, zdotc
  implicit none
  integer :: length, flips, x, y, z, a, b, edge, i, k, q, unit, ios, team, reps, blocks
  integer(int64) :: raw, row, sample_row, entries, required, pos
  integer :: seed_size
  integer, allocatable :: seed(:)
  real(real64) :: shift_energy, shifted_diag, residual, rayleigh, psi_norm
  real(real64), allocatable :: energies(:)
  complex(real64), allocatable :: eigenvectors(:,:)
  real(real64) :: started, total_started, basis_seconds, cache_seconds, elapsed, error_norm, energy, norm
  complex(real64), allocatable :: vector(:), result(:)
  character(16) :: stage
  call get_command_argument(1,stage)
  if(trim(stage)/='basis'.and.trim(stage)/='hx'.and.trim(stage)/='solve')error stop 'Invalid stage'
  read(*,*)length,flips
  if(length<3.or.length>64.or.flips<1.or.flips>6)error stop 'Unsupported test fixture'
  total_started=omp_get_wtime()
  NOS=length**3
  NODmin=flips; NODmax=flips
  NO_one=0; NO_two=0; wk_dim=0; MNTE=-1; ALG=1; THS=0
  allocate(local_NODmax(NOS),local_spin(NOS))
  local_NODmax=1; local_spin=0.5_real64
  allocate(shift_1(0:NOS),shift_2(0:NOS),shift_3(0:NOS), &
    shift_4(0:NOS),shift_5(0:NOS),shift_6(0:NOS))
  read(*,*)shift_1
  read(*,*)shift_2
  read(*,*)shift_3
  read(*,*)shift_4
  read(*,*)shift_5
  read(*,*)shift_6
  L1=length; L2=length; L3=length; L4=4; L5=2; L6=6
  M1=0; M2=0; M3=0; M4=0; M5=0; M6=0
  PI=acos(-1.0_real64)
  rk1=0; rk2=0; rk3=0; rk4=0; rk5=0; rk6=0
  team=0
  !$omp parallel
  !$omp single
  team=omp_get_num_threads()
  !$omp end single
  !$omp end parallel
  write(*,'(a,i0)')'LEX_CAPACITY_ACTUAL_THREADS ',team
  write(*,'(a)')'LEX_CAPACITY_PHASE basis'
  flush(output_unit)
  started=omp_get_wtime()
  call get_cum_ltd_rep_combination(NOS,NODmax,NODmin,local_NODmax)
  raw=raw_basis_dimension()
  call allocate_lists_omp_SQ()
  basis_seconds=omp_get_wtime()-started
  if(THS<1)error stop 'Empty fixture basis'
  if(any(list_s<1_int64).or.any(list_s>raw))error stop 'Rank outside raw space'
  if(any(list_s(2:)<=list_s(:THS-1)))error stop 'Basis ranks not strictly increasing'
  if(any(.not.real8_is_finite(list_r)).or.any(list_r<=0.0_real64))error stop 'Invalid basis weight'
  open(newunit=unit,file='basis.bin',access='stream',form='unformatted',status='new',iostat=ios)
  call check_io('open basis')
  write(unit,iostat=ios)list_s,list_r
  call check_io('write basis')
  close(unit,iostat=ios)
  call check_io('close basis')
  open(newunit=unit,file='samples.txt',status='new',iostat=ios)
  call check_io('open samples')
  do i=0,32
    sample_row=1_int64+(int(THS,int64)-1_int64)*int(i,int64)/32_int64
    write(unit,'(2(i0,1x),es25.16)',iostat=ios)sample_row,list_s(sample_row),list_r(sample_row)
    call check_io('write samples')
  end do
  close(unit,iostat=ios)
  call check_io('close samples')
  write(*,'(a,i0)')'LEX_CAPACITY_RAW_DIMENSION ',raw
  write(*,'(a,i0)')'LEX_CAPACITY_DIMENSION ',THS
  write(*,'(a,i0)')'LEX_CAPACITY_TABLE_BYTES ',lex_table_bytes
  write(*,'(a,i0)')'LEX_CAPACITY_PEAK_TABLE_BYTES ',lex_peak_table_bytes
  write(*,'(a,es25.16)')'LEX_CAPACITY_SETUP_SECONDS ',lex_setup_seconds
  write(*,'(a,es25.16)')'LEX_CAPACITY_BASIS_SECONDS ',basis_seconds
  write(*,'(a)')'LEX_CAPACITY_BASIS_PASS'
  flush(output_unit)
  if(trim(stage)/='basis')then
    ! All model-specific bounds belong to this fixture: at most 6*flips
    ! off-diagonal hops and one diagonal record for this J=1 model.
    required=checked_offset_product(16_int64,48_int64*int(NOS,int64),'Fixture phases')
    required=checked_offset_add(required,240_int64*int(NOS,int64),'Fixture bond input')
    required=checked_offset_add(required,resident_input_payload_bytes(),'Fixture model allocation')
    call require_memory_budget(required,'Lex capacity fixture model allocation')
    allocate(explist(L1,L2,L3,L4,L5,L6))
    explist=(1.0_real64,0.0_real64)
    NO_one=0; NO_two=3*NOS
    allocate(p_one(0),hvec(3,0),p_two(2,NO_two),Jint(9,NO_two))
    Jint=0.0_real64; Jint(1:3,:)=1.0_real64
    edge=0
    do z=0,length-1
      do y=0,length-1
        do x=0,length-1
          a=site(x,y,z)
          do k=1,3
            select case(k)
            case(1); b=site(x+1,y,z)
            case(2); b=site(x,y+1,z)
            case(3); b=site(x,y,z+1)
            end select
            edge=edge+1
            p_two(:,edge)=[min(a,b),max(a,b)]
          end do
        end do
      end do
    end do
    if(edge/=NO_two)error stop 'Fixture bond count differs'
    wk_dim=-1; MNTE=6*flips
    write(*,'(a)')'LEX_CAPACITY_PHASE cache'
    flush(output_unit)
    started=omp_get_wtime()
    call make_wk_loc_and_ele(THS)
    cache_seconds=omp_get_wtime()-started
    if(allocated(wk_loc).or.allocated(wk_ele))error stop 'Expected CSR-only cache'
    if(.not.allocated(csr_rowptr).or..not.allocated(csr_target).or..not.allocated(csr_coeff)) &
      error stop 'Missing CSR cache'
    entries=size(csr_coeff,kind=int64)
    if(csr_rowptr(1)/=1_int64.or.csr_rowptr(int(THS,int64)+1_int64)/=entries+1_int64) &
      error stop 'CSR endpoint mismatch'
    !$omp parallel do schedule(static)
    do pos=1_int64,entries
      if(csr_target(pos)<1.or.csr_target(pos)>THS)error stop 'CSR target outside basis'
    end do
    !$omp end parallel do
    !$omp parallel do schedule(static)
    do row=1_int64,int(THS,int64)
      if(csr_rowptr(row+1)-csr_rowptr(row)<1_int64.or. &
         csr_rowptr(row+1)-csr_rowptr(row)>int(6*flips+1,int64))error stop 'Invalid physical CSR row width'
      if(csr_target(csr_rowptr(row))/=row)error stop 'Missing first diagonal record'
    end do
    !$omp end parallel do
    write(*,'(a,i0)')'LEX_CAPACITY_RECORDS ',entries
    write(*,'(a,es25.16)')'LEX_CAPACITY_CACHE_SECONDS ',cache_seconds
    write(*,'(a)')'LEX_CAPACITY_CACHE_PASS'
    flush(output_unit)
    required=checked_offset_add(resident_input_payload_bytes(),current_cache_payload_bytes(),'Fixture resident arrays')
    required=checked_offset_add(required,checked_offset_product(32_int64,int(THS,int64), &
      'Fixture vectors'),'Fixture vector allocation')
    call require_memory_budget(required,'Lex capacity fixture vector allocation')
    allocate(vector(THS),result(THS),stat=ios)
    call require_allocation(ios,'Lex capacity fixture vectors')
    ! In the trivial sector the projected uniform raw state has coefficients
    ! proportional to sqrt(orbit size), hence 1/list_r. The SU(2) descendant
    ! of the fully polarized state has E=3*N/4 for isotropic J=1.
    !$omp parallel do schedule(static)
    do row=1_int64,int(THS,int64)
      vector(row)=cmplx(1.0_real64/list_r(row),0.0_real64,real64)
    end do
    !$omp end parallel do
    norm=dznrm2(THS,vector,1); vector=vector/norm
    call ham_to_vec_wave_vector(result,vector,THS,NODmax,NODmin,list_s,list_r,explist)
    energy=0.75_real64*real(NOS,real64)
    !$omp parallel do schedule(static)
    do row=1_int64,int(THS,int64)
      result(row)=result(row)-energy*vector(row)
    end do
    !$omp end parallel do
    error_norm=dznrm2(THS,result,1)/max(1.0_real64,abs(energy))
    if(.not.real8_is_finite(error_norm).or.error_norm>1.0e-11_real64) &
      error stop 'Analytic uniform-state residual mismatch'
    write(*,'(a,es25.16)')'LEX_CAPACITY_ANALYTIC_REL_RESIDUAL ',error_norm
    write(*,'(a,es25.16)')'LEX_CAPACITY_ANALYTIC_ENERGY ',energy
    call set_vector(1)
    call ham_to_vec_wave_vector(result,vector,THS,NODmax,NODmin,list_s,list_r,explist)
    write(*,'(a)')'LEX_CAPACITY_PHASE hx'
    flush(output_unit)
    reps=1
    started=omp_get_wtime()
    call ham_to_vec_wave_vector(result,vector,THS,NODmax,NODmin,list_s,list_r,explist)
    elapsed=omp_get_wtime()-started
    reps=max(1,min(65536,ceiling(1.25_real64/max(elapsed,1.0e-7_real64))))
    ! Small fixtures do not need long performance blocks.
    if(length<8)reps=min(reps,64)
    blocks=5
    do q=1,blocks
      started=omp_get_wtime()
      do k=1,reps
        call ham_to_vec_wave_vector(result,vector,THS,NODmax,NODmin,list_s,list_r,explist)
      end do
      elapsed=omp_get_wtime()-started
      write(*,'(a,i0,1x,i0,1x,es25.16)')'LEX_CAPACITY_HX_BLOCK ',q,reps,elapsed
      flush(output_unit)
    end do
    open(newunit=unit,file='hx-samples.txt',status='new',iostat=ios)
    call check_io('open Hx')
    do q=1,2
      call set_vector(q)
      call ham_to_vec_wave_vector(result,vector,THS,NODmax,NODmin,list_s,list_r,explist)
      do i=0,32
        sample_row=1_int64+(int(THS,int64)-1_int64)*int(i,int64)/32_int64
        write(unit,'(i0,1x,i0,1x,2(es26.17,1x))',iostat=ios)q,sample_row,result(sample_row)
        call check_io('write Hx sample')
      end do
    end do
    close(unit,iostat=ios)
    call check_io('close Hx')
    write(*,'(a)')'LEX_CAPACITY_HX_PASS'
    deallocate(vector,result)
    flush(output_unit)
    if(trim(stage)=='solve')then
      ! A scalar energy origin shift is confined to this fixture. The native
      ! matrix action and Lanczos implementation remain unmodified. First
      ! entry is the physical diagonal, checked above; other self-target
      ! transition records must NOT be shifted.
      shift_energy=0.75_real64*real(NOS,real64)
      !$omp parallel do schedule(static) private(pos,shifted_diag)
      do row=1_int64,int(THS,int64)
        pos=csr_rowptr(row)
        shifted_diag=real(csr_coeff(pos),real64)-shift_energy
        if(aimag(csr_coeff(pos))/=0.0_real64.or. &
           shifted_diag<real(-3*flips,real64).or.shifted_diag>0.0_real64.or. &
           shifted_diag/=anint(shifted_diag))error stop 'Unexpected physical diagonal before shift'
        csr_coeff(pos)=csr_coeff(pos)-shift_energy
      end do
      !$omp end parallel do
      call random_seed(size=seed_size)
      allocate(seed(seed_size))
      do i=1,seed_size
        seed(i)=104729+37*i+length
      end do
      call random_seed(put=seed)
      deallocate(seed)
      write(*,'(a)')'LEX_CAPACITY_PHASE solve'
      flush(output_unit)
      started=omp_get_wtime()
      call lanczos_routines(energies,THS,eigenvectors)
      write(*,'(a,es25.16)')'LEX_CAPACITY_SOLVER_SECONDS ',omp_get_wtime()-started
      write(*,'(a,i0)')'LEX_CAPACITY_SOLVER_STEPS ',lanczos_steps
      ! The production solver also prints its own residual. Recompute the
      ! Rayleigh quotient, norm and residual from the returned vector.
      required=checked_offset_add(resident_input_payload_bytes(),current_cache_payload_bytes(),'Fixture resident arrays')
      required=checked_offset_add(required,48_int64*int(THS,int64),'Fixture result and verification vectors')
      call require_memory_budget(required,'Fixture eigenpair verification')
      allocate(result(THS),stat=ios)
      call require_allocation(ios,'Fixture eigenpair verification')
      psi_norm=dznrm2(THS,eigenvectors(:,1),1)
      call ham_to_vec_wave_vector(result,eigenvectors(:,1),THS,NODmax,NODmin,list_s,list_r,explist)
      rayleigh=real(zdotc(THS,eigenvectors(:,1),1,result,1),real64)/(psi_norm*psi_norm)
      !$omp parallel do schedule(static)
      do row=1_int64,int(THS,int64)
        result(row)=result(row)-energies(1)*eigenvectors(row,1)
      end do
      !$omp end parallel do
      residual=dznrm2(THS,result,1)
      write(*,'(a,es25.16)')'LEX_CAPACITY_SHIFT ',shift_energy
      write(*,'(a,es25.16)')'LEX_CAPACITY_ENERGY_SHIFTED ',energies(1)
      write(*,'(a,es25.16)')'LEX_CAPACITY_ENERGY_PHYSICAL ',energies(1)+shift_energy
      write(*,'(a,es25.16)')'LEX_CAPACITY_RAYLEIGH_SHIFTED ',rayleigh
      write(*,'(a,es25.16)')'LEX_CAPACITY_PSI_NORM ',psi_norm
      write(*,'(a,es25.16)')'LEX_CAPACITY_RESIDUAL ',residual
      if(.not.real8_is_finite(residual).or..not.real8_is_finite(rayleigh).or. &
         .not.real8_is_finite(energies(1)).or..not.real8_is_finite(psi_norm))error stop 'Nonfinite eigenpair'
      if(abs(psi_norm-1.0_real64)>1.0e-10_real64.or.residual>1.0e-6_real64.or. &
         abs(rayleigh-energies(1))>1.0e-8_real64)error stop 'Eigenpair did not satisfy absolute accuracy gate'
      write(*,'(a)')'LEX_CAPACITY_SOLVER_PASS'
      deallocate(result,eigenvectors,energies)
      flush(output_unit)
    end if
  end if
  write(*,'(a,es25.16)')'LEX_CAPACITY_DRIVER_SECONDS ',omp_get_wtime()-total_started
  write(*,'(a)')'ED2_LEX_CAPACITY_NATIVE_PASS'
  flush(output_unit)
contains
  integer function site(x,y,z)
    integer,intent(in)::x,y,z
    site=1+modulo(x,length)+length*(modulo(y,length)+length*modulo(z,length))
  end function site
  subroutine check_io(context)
    character(*),intent(in)::context
    if(ios/=0)then
      write(*,'(a,a,i0)')'Fixture I/O failed: ',context,ios
      error stop 'Fixture proof I/O failed'
    end if
  end subroutine check_io
  subroutine set_vector(number)
    integer,intent(in)::number
    !$omp parallel do schedule(static)
    do row=1_int64,int(THS,int64)
      if(number==1)then
        vector(row)=cmplx(real(modulo(row*31_int64,103_int64)-51_int64,real64)/103.0_real64, &
          real(modulo(row*43_int64,97_int64)-48_int64,real64)/97.0_real64,real64)
      else
        vector(row)=cmplx(real(modulo(row*37_int64,113_int64)-56_int64,real64)/113.0_real64, &
          real(modulo(row*23_int64,89_int64)-44_int64,real64)/89.0_real64,real64)
      end if
    end do
    !$omp end parallel do
  end subroutine set_vector
end program lex_capacity_driver
