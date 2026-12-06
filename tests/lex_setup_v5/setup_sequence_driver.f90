program setup_sequence_driver
  use iso_fortran_env, only: int64
  use lex_symmetry
  implicit none
  integer :: cases, item, ns, number, queries, expect, maxwords, maxstab, j, k, u
  integer :: periods(6), momenta(6), ell(6)
  integer, allocatable :: gens(:,:), caps(:), states(:,:), answer(:)
  integer(int64) :: maxbytes
  real(8) :: weight
  logical :: ok
  character(512) :: reason
  character(64) :: filename
  read(*,*) cases
  do item=1,cases
    read(*,*) ns,number,queries,expect,maxwords,maxstab,maxbytes
    allocate(gens(0:ns,6),caps(ns),states(number,queries),answer(number))
    read(*,*) periods
    read(*,*) momenta
    read(*,*) caps
    do j=1,6
      read(*,*) gens(:,j)
    end do
    do k=1,queries
      if(number>0)read(*,*)states(:,k)
    end do
    call lex_prepare(ns,gens,periods,momenta,caps,ok,reason, &
                     max_words=maxwords,max_stabilizer=maxstab,max_table_bytes=maxbytes)
    if(expect==0)then
      if(ok.or.lex_ready)error stop 'Rejected setup retained a ready group'
      if(lex_group_order/=0_int64.or.lex_word_count/=0_int64) &
        error stop 'Rejected setup retained group statistics'
      write(*,'(a,i0,1x,a)')'REJECTED ',item,trim(reason)
    else
      if(.not.ok.or..not.lex_ready)then
        write(*,'(a,i0,1x,a)')'UNEXPECTED_REJECTION ',item,trim(reason)
        error stop 'Valid setup failed'
      end if
      write(filename,'(a,i0,a)')'case_',item,'.dat'
      open(newunit=u,file=trim(filename),status='replace')
      do k=1,queries
        call lex_canonical(states(:,k),answer,ell)
        call lex_weight(states(:,k),weight)
        write(u,'(es26.17e3,6(1x,i0),*(1x,i0))')weight,ell,answer
      end do
      close(u)
    end if
    deallocate(gens,caps,states,answer)
  end do
  call lex_reset()
  if(lex_ready)error stop 'Final reset retained readiness'
  write(*,'(a,i0)')'SEQUENCE_COMPLETE ',cases
end program setup_sequence_driver
