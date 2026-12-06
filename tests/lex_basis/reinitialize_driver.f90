program reinitialize_driver
  use iso_fortran_env, only: int64
  use lex_symmetry
  implicit none
  integer :: n,i,j,pass,periods(6),momenta(6),ell(6),state(2),answer(2)
  integer,allocatable :: gens(:,:),caps(:)
  logical :: ok
  character(512) :: reason
  do pass=1,12
    n=3+mod(pass,5)
    allocate(gens(0:n,6),caps(n))
    do j=1,6
      do i=0,n
        gens(i,j)=i
      end do
    end do
    do i=1,n
      gens(i,1)=mod(i,n)+1
    end do
    caps=1;periods=1;periods(1)=n;momenta=0
    call lex_prepare(n,gens,periods,momenta,caps,ok,reason)
    if(.not.ok)error stop 'Valid cross-size preparation failed'
    state=[n-1,n]
    call lex_canonical(state,answer,ell)
    if(any(answer/=[1,2]))error stop 'Cross-size canonical image failed'
    ! A failed certificate after allocated valid tables must invalidate them.
    periods(1)=n-1
    call lex_prepare(n,gens,periods,momenta,caps,ok,reason)
    if(ok.or.lex_ready)error stop 'Failed preparation retained a ready group'
    ! A later valid call must recover, rather than seeing partially built data.
    periods(1)=n
    call lex_prepare(n,gens,periods,momenta,caps,ok,reason)
    if(.not.ok)error stop 'Recovery after certificate failure failed'
    call lex_canonical(state,answer,ell)
    if(any(answer/=[1,2]))error stop 'Recovered image failed'
    deallocate(gens,caps)
  end do
  call lex_reset()
  if(lex_ready)error stop 'Final reset failed'
  write(*,'(a)')'CROSS_SIZE_REINITIALIZATION_PASS 36 preparations'
end program reinitialize_driver
