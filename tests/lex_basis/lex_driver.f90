program lex_driver
  use iso_fortran_env, only: int64
  use omp_lib
  use lex_symmetry
  implicit none
  integer :: ns,number,queries,k,j,u,repetitions,pass,team,maxwords,maxstab
  integer :: periods(6),momenta(6),ell(6)
  integer,allocatable :: gens(:,:),caps(:),states(:,:),out(:),ells(:,:),outs(:,:)
  real(8),allocatable :: weights(:)
  integer(int64) :: maxbytes
  logical :: ok
  character(512) :: reason
  read(*,*)ns,number,queries,repetitions,maxwords,maxstab,maxbytes
  allocate(gens(0:ns,6),caps(ns),states(number,queries),out(number))
  read(*,*)periods
  read(*,*)momenta
  read(*,*)caps
  do j=1,6
    read(*,*)gens(:,j)
  end do
  do k=1,queries
    if(number>0)read(*,*)states(:,k)
  end do
  do pass=1,repetitions
    call lex_prepare(ns,gens,periods,momenta,caps,ok,reason, &
      max_words=maxwords,max_stabilizer=maxstab,max_table_bytes=maxbytes)
    if(.not.ok)then
      write(*,'(a,a)')'REJECT ',trim(reason)
      if(lex_ready)error stop 'Failed preparation left lex_ready true'
      stop
    end if
  end do
  write(*,'(a,3(1x,i0))')'PREPARED',lex_group_order,lex_word_count,lex_table_bytes
  write(*,'(a,*(1x,i0))')'ORBIT_MIN',lex_orbit_min
  team=0
  !$omp parallel
  !$omp single
  team=omp_get_num_threads()
  !$omp end single
  !$omp end parallel
  write(*,'(a,i0)')'ACTUAL_TEAM=',team
  allocate(outs(number,queries),ells(6,queries),weights(queries))
  !$omp parallel do private(k)
  do k=1,queries
    call lex_canonical(states(:,k),outs(:,k),ells(:,k))
    call lex_weight(states(:,k),weights(k))
  end do
  !$omp end parallel do
  open(newunit=u,file='lex.dat',status='replace')
  do k=1,queries
    write(u,'(i0,1x,es26.17e3,6(1x,i0),*(1x,i0))')k,weights(k),ells(:,k),outs(:,k)
  end do
  close(u)
  call lex_reset()
  if(lex_ready)error stop 'lex_reset left readiness true'
end program lex_driver
