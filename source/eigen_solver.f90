module eigen_solver
  use ed2_kinds, only: basis_int, offset_int, index_int, blas_int, checked_index, &
    checked_offset_add, checked_offset_product, require_memory_budget, require_allocation
  use input_param, only: real8_is_finite, resident_input_payload_bytes
  use blas_lapack_interfaces, only: zheevr, dstevx, dlamch, dznrm2, zdotc, &
    zgemm, zcopy, zaxpy, zscal, zdscal, check_lapack_info, &
    zheevr_workspace_lengths
  use ham2vec
  implicit none
  integer(index_int) :: NOE,NOK, NOM, maxitr, ite_lancz, i_vec_min, i_vec_max
  integer(index_int) :: dim
  real(8) :: lnc_ene_conv
  namelist /input_TRLan/ NOE, NOK, NOM, maxitr, lnc_ene_conv, i_vec_min, i_vec_max
contains
  subroutine my_trlanczos_routines_complex(ene,psi,THS) 
    use input_param, only : OUTDIR
    real(8), allocatable, intent(out) :: ene(:)
    complex(8),allocatable, intent(out) :: psi(:,:)
    integer(index_int), intent(in) :: THS
    integer(index_int) :: i
    integer :: istat
    integer(offset_int) :: planned_bytes,m64,k64
    call read_input_TRLan
    dim = THS
    if(dim<NOE.or.dim<NOK.or.dim<NOM) &
      error stop 'TRLan requires NOE <= NOK <= NOM <= THS; use ALG=3 for small spaces'
    m64=int(NOM,offset_int);k64=int(NOK,offset_int)
    planned_bytes=checked_offset_product(int(dim,offset_int),m64+1_offset_int+k64,'TRLan vector count')
    planned_bytes=checked_offset_product(planned_bytes,16_offset_int,'TRLan vector bytes')
    planned_bytes=checked_offset_add(planned_bytes, &
      checked_offset_product(40_offset_int,m64*m64,'TRLan projected matrices'),'TRLan workspace')
    planned_bytes=checked_offset_add(planned_bytes,144_offset_int*m64+24_offset_int+8_offset_int*k64, &
      'TRLan projected vectors')
    call require_memory_budget(checked_offset_add(planned_bytes, &
      checked_offset_add(resident_input_payload_bytes(.false.),current_cache_payload_bytes(),'TRLan resident inputs'), &
      'TRLan total modeled payload'),'Thick restart Lanczos')
    allocate(psi(dim,NOM+1),ene(NOM),stat=istat)
    call require_allocation(istat,'TRLan Krylov vectors')
    write(*,*) "Reduced THS=", THS 
    write(*,'("************************************************************************************")')
    write(*,*) "Eigen solver: my thick restart Lanczos"
    call lancz_eigen_val_complex(ene, psi) 
    write(*,'("***********************************************************************************")')
    write(*,*) "total lanczos step:", ite_lancz
    write(*,'("***********************************************************************************")')
    write(*,'("    i           E(i)")')
    do i = 1, NOE
      write(*,'(i5, 1es25.15)') i, ene(i)
    end do

    !open(10,file=trim(adjustl(OUTDIR))//'energy.dat',position='append')
    !do i = 1, NOE
    !  write(10,'(i5, 1es25.15)') i, ene(i)
    !end do
    !close(10)

    write(*,'("***********************************************************************************")')
    return
  end subroutine my_trlanczos_routines_complex

  subroutine read_input_TRLan 
    read(*,input_TRLan)
    if(.not.real8_is_finite(lnc_ene_conv)) &
      error stop 'TRLan tolerance lnc_ene_conv must be finite'
    write(*,input_TRLan)
    if(NOE<1.or.NOK<NOE.or.maxitr<1.or.lnc_ene_conv<=0.0d0) &
      error stop 'Invalid TRLan eigenvalue count, retained count, iterations, or tolerance'
    NOM=max(NOM,checked_index(2_basis_int*int(NOK,basis_int),'TRLan retained-vector count'))
    if(NOM>huge(NOM)/24)error stop 'TRLan dimension exceeds LP64 workspace limits'
    if(i_vec_min<1.or.i_vec_max<i_vec_min.or.i_vec_max>NOE) &
      error stop 'TRLan vector range must satisfy 1 <= i_vec_min <= i_vec_max <= NOE'
  end subroutine read_input_TRLan

  subroutine Full_diag_routines(ene,psi,THS) 
    real(8),allocatable,intent(out)::ene(:)
    complex(8),allocatable,intent(out)::psi(:,:)
    integer(index_int),intent(in)::THS
    integer(index_int) :: i
    integer :: istat
    integer(offset_int) :: planned_bytes
    dim=THS
    if(dim<1.or.dim>huge(dim)/24) &
      error stop 'Full diagonalization dimension exceeds LP64 workspace limits'
    planned_bytes=checked_offset_product(int(dim,offset_int),int(dim,offset_int),'Dense matrix elements')
    planned_bytes=checked_offset_product(planned_bytes,32_offset_int,'Two dense complex matrices')
    planned_bytes=checked_offset_add(planned_bytes,8_offset_int*int(dim,offset_int),'Dense eigenvalues')
    planned_bytes=checked_offset_add(planned_bytes, &
      checked_offset_add(resident_input_payload_bytes(.false.),current_cache_payload_bytes(),'Dense resident input/cache'), &
      'Dense resident inputs')
    call require_memory_budget(planned_bytes,'Full diagonalization matrices')
    allocate(ene(dim),psi(dim,dim),stat=istat)
    call require_allocation(istat,'Dense matrix and eigenvalues')
    !$omp parallel do
    do i = 1, dim
      psi(:,i) = (0.0d0,0.0d0)
      ene(i)=0.0d0
    end do
    !
    print *, "make ham"
    call make_full_hamiltonian(dim,psi)
    !
    print *, "diag starts"
    call fulldia_routines_with_momentum(dim,psi,ene,'V')

  end subroutine Full_diag_routines

  subroutine lancz_eigen_val_complex(ene, psi) 
    use input_param, only: NODmax, NODmin, list_s, list_r, explist 
    real(8), intent(inout) :: ene(1:NOM)
    complex(8), intent(inout) :: psi(1:dim,1:NOM+1)
    real(8), allocatable :: alpha(:), beta(:), coef(:,:), conv(:)
    complex(8),allocatable:: T(:,:), Qk(:,:), overlap(:),calpha(:),cbeta(:),ccoef(:,:)
    integer(blas_int), allocatable :: isuppz(:), iwork_lanc(:), ifail_lanc(:)
    complex(8), allocatable :: work_lanc(:)
    real(8),allocatable::rwork_lanc(:)
    integer(blas_int) :: count_ne, info, lwork, lrwork,liwork
    integer(index_int) :: i,j,tritr,flag
    integer(offset_int) :: ell,row,workspace_bytes
    integer :: istat
    real(8) :: abstol, max_conv,tmp(2), hnorm
    integer(index_int) t1,t2,t3,t4,t_rate,t_max
    complex(8) :: prdct 
    flag = 0
    allocate(conv(NOK), alpha(NOM), beta(0:NOM), coef(NOM,NOM), isuppz(2*NOM), &
      overlap(NOM), T(NOM, NOM), Qk(dim,NOK),ccoef(NOM,NOM),calpha(NOM),cbeta(0:NOM),stat=istat)
    call require_allocation(istat,'TRLan work arrays')

    !*********************************
    !***** initial lanczos step ******
    !*********************************
    !$OMP parallel do private(tmp)
    do row=1_offset_int,int(dim,offset_int)
      call random_number(tmp)
      psi(row,1)=cmplx(tmp(1),tmp(2),8)
      psi(row,1)=psi(row,1)-(0.5d0,0.5d0)
    end do
    !
    beta(0) = dznrm2( dim, psi(1,1), 1 )
    if(beta(0)<=tiny(1.0d0))error stop 'TRLan starting vector has zero norm'
    do i = 1, NOM
      call zdscal( dim, 1.0d0/beta(i-1), psi(1,i), 1 )
      call system_clock(t1)
      call ham_to_vec_wave_vector(Qk(:,1),psi(:,i),dim,NODmax,NODmin,list_s,list_r,explist) 
      hnorm = dznrm2(dim,Qk(1,1),1)
      call system_clock(t2,t_rate, t_max)
      alpha(i) = dble(zdotc(dim,psi(1,i),1,Qk(:,1),1))
      if(i > 1)then
        !$OMP parallel do private(ell)
        do ell=1_offset_int,int(dim,offset_int)
          psi(ell,i+1) = Qk(ell,1) - alpha(i)*psi(ell,i)-beta(i-1)*psi(ell,i-1)
        end do
        !
        call full_reorthogonalization_complex 
      else
        !$OMP parallel do private(ell)
        do ell=1_offset_int,int(dim,offset_int)
          psi(ell,i+1) = Qk(ell,1) - alpha(i)*psi(ell,i)
        end do
        !
      end if
      beta(i) = dznrm2( dim, psi(1,i+1), 1 )
      call require_krylov_direction(beta(i),hnorm)
    end do
    !
    call zdscal( dim, 1.0d0/beta(NOM), psi(1,NOM+1), 1 )
    !
    abstol = 2.0d0*dlamch('S')
    allocate(iwork_lanc(5*NOM),ifail_lanc(NOM),rwork_lanc(5*NOM),stat=istat)
    call require_allocation(istat,'TRLan projected eigenproblem')
    call dstevx('V', 'A', NOM, alpha, beta(1), 0.0d0, 1.0d0, 1, NOM, abstol, &
      count_ne, ene, coef, NOM, rwork_lanc, iwork_lanc, ifail_lanc, info)
    if(info /= 0)then
      write(*,*) "error in dstevx in eigen_solver.f90. info =", info
      error stop 'TRLan projected eigensolver failed'
    end if
    deallocate(iwork_lanc, ifail_lanc, rwork_lanc)
    allocate(ifail_lanc(2*NOM),stat=istat)
    call require_allocation(istat,'TRLan eigenproblem index work')
    !
    !*********************************
    !***** restart lanczos step ******
    !*********************************
    ccoef = cmplx(coef,0.0d0,8)
    calpha = cmplx(alpha,0.0d0,8)
    cbeta = cmplx(beta,0.0d0,8)
    deallocate(coef,alpha,beta)
    do tritr = 1, maxitr
      call system_clock(t3)
      !
      !ccoef = conjg(ccoef)
      call zgemm('N', 'N', dim, NOK, NOM, (1.0d0,0.0d0), &
        psi, dim, ccoef, NOM, (0.0d0,0.0d0), Qk, dim)
      ! The flattened matrix size can exceed LP64 even when each vector fits.
      do j=1,NOK
        call zcopy(dim,Qk(1,j),1_blas_int,psi(1,j),1_blas_int)
      end do
      conv(1:NOK) = abs(calpha(1:NOK)-ene(1:NOK)) / &
        max(abs(calpha(1:NOK)),abs(ene(1:NOK)),tiny(1.0d0))
      max_conv = maxval(conv)
      if(max_conv < lnc_ene_conv)then
        flag = flag + 1
      else
        flag = 0
      end if
      write(*,'("tritr, ene(NOK), max_conv, flag: ", i5, es25.15, es11.1, i5)') &
        tritr, ene(NOK), max_conv, flag
      if(flag == 2) exit
      if(tritr == maxitr)then
        error stop 'TRLan restart limit reached before convergence'
      end if
      call zcopy(dim,psi(1,NOM+1),1,psi(1,NOK+1),1)
      calpha(1:NOK) = cmplx(ene(1:NOK),0.0d0,8)
      !
      forall(j=1:NOK) cbeta(j) = cbeta(NOM) * ccoef(NOM,j)
      i = NOK+1
      call ham_to_vec_wave_vector(Qk(:,1),psi(:,i),dim,&
        NODmax,NODmin,list_s,list_r,explist) 
      hnorm = dznrm2(dim,Qk(1,1),1)
      calpha(i) = zdotc(dim,psi(1,i),1,Qk(1,1),1)
      do j=1, NOK
        call zaxpy(dim, -cbeta(j),psi(1,j),1,Qk(1,1),1)
      end do
      !$OMP parallel do private(ell)
      do ell=1_offset_int,int(dim,offset_int)
        psi(ell,i+1) = Qk(ell,1) - calpha(i)*psi(ell,i)
      end do
      !
      call full_reorthogonalization_complex
      cbeta(i) = cmplx(dznrm2( dim, psi(1,i+1), 1 ),0.0d0,8)
      call require_krylov_direction(abs(cbeta(i)),hnorm)
      do i = NOK+2, NOM
        call zscal( dim, (1.0d0,0.0d0)/cbeta(i-1), psi(1,i), 1 )
        call ham_to_vec_wave_vector(Qk(:,1),psi(:,i),dim,&
          NODmax,NODmin,list_s,list_r,explist)
        hnorm = dznrm2(dim,Qk(1,1),1)
        calpha(i) = zdotc(dim,psi(1,i),1,Qk(:,1),1)
        !$OMP parallel do private(ell)
        do ell=1_offset_int,int(dim,offset_int)
          psi(ell,i+1) = Qk(ell,1) - calpha(i)*psi(ell,i)-cbeta(i-1)*psi(ell,i-1)
        end do
        !
        call full_reorthogonalization_complex 
        cbeta(i) = cmplx(dznrm2( dim, psi(1,i+1), 1 ),0.0d0,8)
        call require_krylov_direction(abs(cbeta(i)),hnorm)
      end do
      call zscal( dim, (1.0d0,0.0d0)/cbeta(NOM), psi(1,NOM+1), 1 )
      T = (0.0d0,0.0d0)
      do j = 1, NOM
        T(j,j) = calpha(j)
      end do
      call zcopy(NOK,cbeta(1),1,T(1,NOK+1),1)
      do j = NOK+1, NOM-1
        T(j,j+1) = cbeta(j)
      end do
      if(tritr == 1) call get_work_mem_for_zheevr 
      call zheevr('V', 'A', 'U', NOM, T, NOM, 0.0d0, 1.0d0, 1, 1, abstol, &
        count_ne, ene, ccoef, NOM, isuppz, work_lanc, lwork, &
        rwork_lanc, lrwork, iwork_lanc, liwork, info)
      if(info /= 0)then
        write(*,*) "error in dxyevr in eigen_solver.f90. info =", info; stop 4
      end if

      call system_clock(t4,t_rate, t_max)
      !write(*,*) "time for 1 iteration", (t4-t3)/dble(t_rate), "sec"

    end do
    ite_lancz = checked_index(int(tritr,basis_int)*int(NOM,basis_int),'TRLan iteration count')

    !check accuracy: calcu <Phi|H|Phi> 2020/7/30-add
    print *, "Check accuracy <Phi|H|Phi>"
    do j=1, NOE
      call ham_to_vec_wave_vector(Qk(1:dim,j),psi(1:dim,j),dim,&
        NODmax,NODmin,list_s,list_r,explist)
      prdct=(0.0d0,0.0d0)
      do row=1_offset_int,int(dim,offset_int)
        prdct=prdct+conjg(psi(row,j))*Qk(row,j)
      end do
      print *, j, prdct  
      Qk(:,j) = Qk(:,j) - ene(j)*psi(:,j)
      write(*,'("Residual norm for state ",i0," = ",es25.15)') j,dznrm2(dim,Qk(1,j),1)
    end do

    return
  contains
    subroutine require_krylov_direction(norm,scale)
      real(8), intent(in) :: norm,scale
      ! This single-vector restart implementation cannot construct missing
      ! directions in a degenerate invariant subspace. Fail before division
      ! by zero or amplification of roundoff creates invalid eigenvectors.
      if(norm<=32.0d0*epsilon(1.0d0)*max(scale,tiny(1.0d0))) &
        error stop 'TRLan Krylov breakdown: use ALG=3 for a small degenerate space'
    end subroutine require_krylov_direction
    !
    subroutine full_reorthogonalization_complex 
      do j = 1, i-1 
        overlap(j) = zdotc(dim,psi(1,j),1,psi(:,i+1),1) 
        call zaxpy(dim,-overlap(j),psi(1,j),1,psi(:,i+1),1) 
      end do
    end subroutine full_reorthogonalization_complex
    !
    subroutine get_work_mem_for_zheevr 
      abstol = dlamch('S')
      lwork = -1
      lrwork = -1
      liwork= -1
      allocate(iwork_lanc(1), work_lanc(1), rwork_lanc(1))
      call zheevr('V', 'A', 'U', NOM, T, NOM, 0.0d0, 1.0d0, 1, 1, abstol, &
        count_ne, ene, ccoef, NOM, ifail_lanc, work_lanc, lwork, &
        rwork_lanc, lrwork, iwork_lanc, liwork, info)
      if(info /= 0)then
        write(*,*) "error in dxyevr in eigen_solver.f90. info =", info
        stop 3
      end if
      call zheevr_workspace_lengths(NOM,work_lanc(1),rwork_lanc(1),iwork_lanc(1), &
        lwork,lrwork,liwork)
      deallocate(iwork_lanc, work_lanc, rwork_lanc)
      workspace_bytes=16_offset_int*int(lwork,offset_int)+8_offset_int*int(lrwork,offset_int)+ &
        4_offset_int*int(liwork,offset_int)
      workspace_bytes=checked_offset_add(workspace_bytes, &
        checked_offset_product(16_offset_int, &
        checked_offset_add(size(psi,kind=offset_int),size(Qk,kind=offset_int),'TRLan vector elements'), &
        'TRLan complex vectors'),'TRLan LAPACK total')
      workspace_bytes=checked_offset_add(workspace_bytes, &
        16_offset_int*(size(T,kind=offset_int)+size(ccoef,kind=offset_int)+size(overlap,kind=offset_int)+ &
        size(calpha,kind=offset_int)+size(cbeta,kind=offset_int))+ &
        8_offset_int*(size(ene,kind=offset_int)+size(conv,kind=offset_int))+ &
        4_offset_int*(size(isuppz,kind=offset_int)+size(ifail_lanc,kind=offset_int)), &
        'TRLan retained projected arrays')
      workspace_bytes=checked_offset_add(workspace_bytes, &
        checked_offset_add(resident_input_payload_bytes(.false.),current_cache_payload_bytes(),'TRLan live inputs'), &
        'TRLan query workspace peak')
      call require_memory_budget(workspace_bytes,'TRLan queried LAPACK workspace')
      allocate(work_lanc(lwork),iwork_lanc(liwork),rwork_lanc(lrwork),stat=istat)
      call require_allocation(istat,'TRLan LAPACK work arrays')
    end subroutine get_work_mem_for_zheevr
    !
  end subroutine lancz_eigen_val_complex

  subroutine fulldia_routines_with_momentum(n,a,w,jobz) 
    use input_param, only : write_index_ene
    implicit none
    integer(index_int), intent(in) :: n
    real(8),intent(inout) :: w(n)
    complex(8),intent(inout) :: a(n,n)
    character(1), intent(in) :: jobz
    complex(8), allocatable :: z(:,:)
    !
    integer(blas_int) :: m, lda, il, iu, ldz, info
    integer(index_int) :: column
    integer :: istat
    integer(offset_int) :: modeled_bytes
    real(8) :: vl, vu
    integer(blas_int), allocatable :: isuppz(:)
    real(8) :: abstol
    complex(8), allocatable :: work(:)
    integer(blas_int) :: lwork
    real(8), allocatable :: rwork(:)
    integer(blas_int) :: lrwork
    integer(blas_int), allocatable :: iwork(:)
    integer(blas_int) :: liwork
    !
    complex(8) :: ztmp(1)
    real(8) :: dtmp(1)
    integer(blas_int) :: itmp(1)
    !
    if(n<1.or.n>huge(n)/24)error stop 'Full diagonalization dimension exceeds LP64 workspace limits'
    if(jobz=='N')then
      allocate(z(1,1),stat=istat)
      call require_allocation(istat,'Dense eigenvalue-only workspace')
      ldz= 1
    else if(jobz=='V')then
      modeled_bytes=checked_offset_product(int(n,offset_int),int(n,offset_int),'Dense matrix elements')
      modeled_bytes=checked_offset_product(modeled_bytes,32_offset_int,'Dense input and output matrices')
      modeled_bytes=checked_offset_add(modeled_bytes,8_offset_int*int(n,offset_int),'Dense eigenvalues')
      modeled_bytes=checked_offset_add(modeled_bytes, &
        checked_offset_add(resident_input_payload_bytes(.false.),current_cache_payload_bytes(),'Dense live input/cache'), &
        'Dense eigenvector allocation peak')
      call require_memory_budget(modeled_bytes,'Dense LAPACK eigenvectors')
      allocate(z(n,n),stat=istat)
      call require_allocation(istat,'Dense LAPACK eigenvectors')
      ldz= n
    else
      stop 888
    end if
    lda = n
    vl = -999.0d0
    vu =  999.0d0
    il = 1
    iu = n
    abstol = dlamch('S')
    allocate(isuppz(2*n),stat=istat)
    call require_allocation(istat,'Dense eigenvector index work')
    !     Use routine workspace query to get optimal workspace.
    lwork = -1
    lrwork = -1
    liwork = -1
    call zheevr(jobz, 'A', 'U', n, a, lda, vl, vu, il, iu, abstol, &
      m, w, z, ldz, isuppz, ztmp, lwork, dtmp, lrwork, itmp, liwork, info)

    !     Make sure that there is enough workspace for block size nb.
    call zheevr_workspace_lengths(n,ztmp(1),dtmp(1),itmp(1), &
      lwork,lrwork,liwork)
    modeled_bytes=checked_offset_add(size(a,kind=offset_int),size(z,kind=offset_int),'Dense matrix element sum')
    modeled_bytes=checked_offset_product(modeled_bytes,16_offset_int,'Dense matrix payload')
    modeled_bytes=checked_offset_add(modeled_bytes,8_offset_int*int(n,offset_int)+ &
      4_offset_int*size(isuppz,kind=offset_int)+16_offset_int*int(lwork,offset_int)+ &
      8_offset_int*int(lrwork,offset_int)+4_offset_int*int(liwork,offset_int),'Dense queried workspace')
    modeled_bytes=checked_offset_add(modeled_bytes, &
      checked_offset_add(resident_input_payload_bytes(.false.),current_cache_payload_bytes(),'Dense live input/cache'), &
      'Dense LAPACK allocation peak')
    call require_memory_budget(modeled_bytes,'Dense queried LAPACK workspace')
    allocate(work(lwork),rwork(lrwork),iwork(liwork),stat=istat)
    call require_allocation(istat,'Dense queried LAPACK work arrays')

    !     Solve the Hermitian eigenvalue problem
    call zheevr(jobz, 'A', 'U', n, a, lda, vl, vu, il, iu, abstol, &
      m, w, z, ldz, isuppz, work, lwork, rwork, lrwork, iwork, liwork, info)

    if(info==0)then
      print *, "Eigenvalues by Full Diagonalization"
      call write_index_ene(w,n)
      if(jobz=='V')then
        do column=1,n
          call zcopy(n,z(1,column),1_blas_int,a(1,column),1_blas_int)
        end do
      end if
    else 
      print *, "Failure in ZHEEVR. INFO =", info
      error stop 'Full diagonalization failed'
    end if
  end subroutine fulldia_routines_with_momentum

end module eigen_solver
