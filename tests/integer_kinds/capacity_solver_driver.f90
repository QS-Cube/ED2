! These calls must reject before any large allocation. The sole real matrix
! is a 256x256 diagonal matrix used to exercise the queried LAPACK-work guard.
program capacity_solver_driver
  use ed2_kinds, only: offset_int,index_int,memory_limit_bytes
  use lanczos, only: lanczos_routines
  use eigen_solver, only: my_trlanczos_routines_complex,Full_diag_routines,fulldia_routines_with_momentum
  implicit none
  character(len=32)::mode
  complex(8),allocatable::vectors(:,:)
  real(8),allocatable::values(:)
  integer::i
  integer(offset_int)::limit
  call get_command_argument(1,mode)
  select case(trim(mode))
  case('parse')
    limit=memory_limit_bytes()
    write(*,'(a,i0)')'MEMORY_LIMIT ',limit
    stop
  case('lanczos')
    call lanczos_routines(values,huge(0_index_int),vectors)
  case('trlanczos')
    call my_trlanczos_routines_complex(values,vectors,huge(0_index_int))
  case('dense')
    call Full_diag_routines(values,vectors,100000_index_int)
  case('dense-query')
    allocate(vectors(256,256),values(256))
    vectors=(0.0d0,0.0d0)
    do i=1,256
      vectors(i,i)=cmplx(real(i,8),0.0d0,8)
    end do
    call fulldia_routines_with_momentum(256_index_int,vectors,values,'V')
  case default
    error stop 'Unknown capacity solver fixture'
  end select
  error stop 'Capacity rejection fixture unexpectedly continued'
end program capacity_solver_driver
