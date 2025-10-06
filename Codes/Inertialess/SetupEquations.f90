subroutine StokesSolverMPI(urhs,vrhs,wrhs,uvel,vvel,wvel,pres,tolDAGMGUse,tolGMRESUse)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), intent(in) :: tolDAGMGUse,tolGMRESUse
  real(8), dimension(1:local_length_Vel), intent(inout) :: uvel,vvel,wvel
  real(8), dimension(1:local_length_Pres), intent(inout) :: pres
  real(8), dimension(1:local_length_Vel), intent(in) :: urhs,vrhs,wrhs
  real(8), dimension(1:local_length_Pres) :: divergence_local,presdelta
  real(8), dimension(1:local_length_Vel) :: urhs2,vrhs2,wrhs2,ustardelta,vstardelta,wstardelta
  real(8), dimension(1:local_length_Vel) :: GradPResX,GradPResY,GradPResZ
  integer :: iterdagmguse,ifirstlistrankuse
  ! 1. --------------- Obtain Residual for pressure-Schur Equation ---------------
  call GradientLocalIndivEval(pres,GradPResX,GradPResY,GradPResZ)
  urhs2=(urhs-GradPResX)/WeightLapLoc
  vrhs2=(vrhs-GradPResY)/WeightLapLoc
  wrhs2=(wrhs-GradPResZ)/WeightLapLoc
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  call dagmgpar (local_length_Vel , CSRLapALoc,CSRLapJALoc,CSRLapIALoc , urhs2 , uvel ,&
  ijobSolve , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMGUse, &
  MPI_COMM_WORLD, listrank_lap ,ifirstlistrankuse )
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  call dagmgpar (local_length_Vel , CSRLapALoc,CSRLapJALoc,CSRLapIALoc , vrhs2 , vvel ,&
  ijobSolve , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMGUse, &
  MPI_COMM_WORLD, listrank_lap ,ifirstlistrankuse )
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  call dagmgpar (local_length_Vel , CSRLapALoc,CSRLapJALoc,CSRLapIALoc , wrhs2 , wvel ,&
  ijobSolve , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMGUse, &
  MPI_COMM_WORLD, listrank_lap ,ifirstlistrankuse )
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call DivergenceLocalIndivEval(uvel,vvel,wvel,divergence_local)
  call MakeAxisUnique(divergence_local)
  ! 2. ------------------------------ p=S^{-1}h_hat ------------------------------
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call PressureSolveGMRESMPI(presdelta,ustardelta,vstardelta,wstardelta,divergence_local,10,tolDAGMGUse,tolGMRESUse)
  call MakeAxisUnique(presdelta)
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  pres=pres+presdelta
  ! 3. --------------------------- u=K^{-1}j-K^{-1}Gp ----------------------------
  uvel=uvel-ustardelta
  vvel=vvel-vstardelta
  wvel=wvel-wstardelta
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)

  ! call GradientLocalIndivEval(pres,GradPResX,GradPResY,GradPResZ)
  ! urhs2=(urhs-GradPResX)/WeightLapLoc
  ! vrhs2=(vrhs-GradPResY)/WeightLapLoc
  ! wrhs2=(wrhs-GradPResZ)/WeightLapLoc
  ! iterdagmguse=iterdagmg
  ! ifirstlistrankuse=ifirstlistrank
  ! call dagmgpar (local_length_Vel , CSRLapALoc,CSRLapJALoc,CSRLapIALoc , urhs2 , uvel ,&
  ! ijobSolve , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMGUse, &
  ! MPI_COMM_WORLD, listrank_lap ,ifirstlistrankuse )
  ! iterdagmguse=iterdagmg
  ! ifirstlistrankuse=ifirstlistrank
  ! call dagmgpar (local_length_Vel , CSRLapALoc,CSRLapJALoc,CSRLapIALoc , vrhs2 , vvel ,&
  ! ijobSolve , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMGUse, &
  ! MPI_COMM_WORLD, listrank_lap ,ifirstlistrankuse )
  ! iterdagmguse=iterdagmg
  ! ifirstlistrankuse=ifirstlistrank
  ! call dagmgpar (local_length_Vel , CSRLapALoc,CSRLapJALoc,CSRLapIALoc , wrhs2 , wvel ,&
  ! ijobSolve , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMGUse, &
  ! MPI_COMM_WORLD, listrank_lap ,ifirstlistrankuse )


end subroutine StokesSolverMPI

subroutine PressureSolveGMRESMPI(&
  presdelta,ustardelta,vstardelta,wstardelta,divergence_local,maxGMResit,tolDAGMGUse,tolGMRES_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), intent(in) :: tolDAGMGUse,tolGMRES_
  integer, intent(in) :: maxGMResit
  real(8), dimension(1:local_length_Pres), intent(out) :: presdelta
  real(8), dimension(1:local_length_Pres), intent(in) :: divergence_local
  real(8), dimension(1:local_length_Vel), intent(out):: ustardelta,vstardelta,wstardelta
  real(8), dimension(1:maxGMResit) :: sn,cs
  real(8), dimension(1:local_length_Pres,1:maxGMResit+1) :: QQ
  real(8), dimension(1:local_length_Pres,1:maxGMResit+1) :: ustarstore,vstarstore,wstarstore
  real(8), dimension(1:maxGMResit+1,1:maxGMResit) :: HH_GMRES
  real(8), dimension(1:maxGMResit+1) :: betaGMRes
  real(8), dimension(1:maxGMResit) :: yGMRes
  real(8) :: local_divergence_norm,divergence_norm,Local_HH_GMRES_ik,qnorm,&
  local_qnorm,error,errorPrev,errorPrevnm1,temp,errorIni
  integer :: k_sum,k,i,oo,dim,col,row,bb,l
  ustardelta=0.d0;vstardelta=0.d0;wstardelta=0.d0;presdelta=0.d0
  local_divergence_norm=0
  do k_sum=1,local_length_Pres
    local_divergence_norm=local_divergence_norm+divergence_local(k_sum)**2
  enddo
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call  MPI_Reduce(local_divergence_norm, divergence_norm, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
  IF (IRANK.eq.0) divergence_norm=dsqrt(divergence_norm)
  call MPI_Bcast(divergence_norm, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  IF (IRANK.eq.0) print*,'Initial Pressure error:',divergence_norm/float((Nx+1)*(Ny+1)*(Nz+1))
  errorIni=divergence_norm/float((Nx+1)*(Ny+1)*(Nz+1))
  errorPrevnm1=errorIni
  errorPrev=errorIni
  error=errorIni
  sn=0.d0;cs=0.d0; dim=0
  HH_GMRES=0.d0
  QQ=0.d0;
  QQ(1:local_length_Pres,1)=divergence_local/divergence_norm
  betaGMRes(1)=divergence_norm
  do k=1,maxGMResit
    ! --------------------- Start: Arnoldi Iteration ---------------------------
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call SchurMatrixLocal(QQ(1:local_length_Pres,k),QQ(1:local_length_Pres,k+1),ustardelta,vstardelta,wstardelta,tolDAGMGUse)
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    ustarstore(1:local_length_Vel,k)=ustardelta
    vstarstore(1:local_length_Vel,k)=vstardelta
    wstarstore(1:local_length_Vel,k)=wstardelta
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    do i=1,k ! Modified Gram-Schmidt, keeping the Hessenberg matrix
      Local_HH_GMRES_ik=0.d0
      do oo=1,local_length_Pres
        Local_HH_GMRES_ik=Local_HH_GMRES_ik+QQ(oo,k+1)*QQ(oo,i)
      enddo
      call MPI_Barrier(MPI_COMM_WORLD,mpierr)
      call MPI_Reduce(Local_HH_GMRES_ik, HH_GMRES(i,k), 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
      call MPI_Bcast(HH_GMRES(i,k), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
      call MPI_Barrier(MPI_COMM_WORLD,mpierr)
      QQ(1:local_length_Pres,k+1)=QQ(1:local_length_Pres,k+1)-HH_GMRES(i,k)*QQ(1:local_length_Pres,i)
    enddo
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    local_qnorm=0
    do k_sum=1,local_length_Pres
      local_qnorm=local_qnorm+QQ(k_sum,k+1)**2
    enddo
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call  MPI_Reduce(local_qnorm, qnorm, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
    IF (IRANK.eq.0) qnorm=dsqrt(qnorm)
    call MPI_Bcast(qnorm, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    HH_GMRES(k+1,k)=qnorm
    QQ(1:local_length_Pres,k+1)=QQ(1:local_length_Pres,k+1)/qnorm
    ! ----------------------- End: Arnoldi Iteration -----------------------------
    ! ===================== RUNS EXACTLY SAME ON EACH PROCESS ====================
    ! ---------------------- Start: Givens Rotation ----------------------------
    ! eliminate the last element in H ith row and update the rotation matrix
    ! Applying Givens Rotation to H col
    do i=1,k-1! apply for ith column
      temp=cs(i)*HH_GMRES(i,k)+sn(i)*HH_GMRES(i+1,k)
      HH_GMRES(i+1,k)=-sn(i)*HH_GMRES(i,k)+cs(i)*HH_GMRES(i+1,k)
      HH_GMRES(i,k)=temp
    enddo
    !update the next sin cos values for rotation
    temp=dsqrt(HH_GMRES(k,k)**2+HH_GMRES(k+1,k)**2)
    cs(k)=HH_GMRES(k,k)/temp;sn(k)=HH_GMRES(k+1,k)/temp;
    ! eliminate H(k + 1, k)
    HH_GMRES(k,k)=cs(k)*HH_GMRES(k,k)+sn(k)*HH_GMRES(k+1,k)
    HH_GMRES(k+1,k)=0.d0
    dim=dim+1
    ! ----------------------- End: Givens Rotation -----------------------------
    ! ===========================================================================
    ! update the Residual vector on each process
    betaGMRes(k+1) = -1.d0*sn(k) * betaGMRes(k)
    betaGMRes(k)   =       cs(k) * betaGMRes(k)
    errorPrevnm1=errorPrev
    errorPrev=error
    error       = abs(betaGMRes(k + 1))/float((Nx+1)*(Ny+1)*(Nz+1))
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    if (IRANK.eq.0) print*, 'Pressure GMRES iteration', k, 'absolute error', error
    if (.not.(error<1e10)) stop '***** solution has diverged *****'
    if (error<tolGMRES_) then
      if (IRANK.eq.0) print*,'Pressure converged to absolute error', tolGMRES_,'in ', k, 'iterations'
      exit
    elseif (errorPrevnm1/error.lt.1.05d0) then
      if (IRANK.eq.0) print*,'Pressure GMRES stagnated with', tolGMRES_,'in ', k, 'iterations'
      exit
    endif
  enddo
  ! ===========================================================================
  ! calculate the Result
  do l=1,dim
    row=dim-l+1
    yGMRes(row)=betaGMRes(row)
    do col=row+1,dim
      yGMRes(row)=yGMRes(row)-HH_GMRES(row,col)*yGMRes(col)
    end do
    yGMRes(row)=yGMRes(row)/HH_GMRES(row,row)
  end do
  presdelta=0.d0
  do bb=1,local_length_Pres
    do l=1,dim
      presdelta(bb)=presdelta(bb)+QQ(bb,l)*yGMRes(l)
    enddo
  end do
  if (IRANK.eq.NPROC-1) presdelta(local_length_Pres-(NyLocPres)*(NzLocPres)-2-(NyLocPres))=0.d0 ! Anchor about a point
  ustardelta=0.d0;vstardelta=0.d0;wstardelta=0.d0
  do bb=1,local_length_Vel
    do l=1,dim
      ustardelta(bb)=ustardelta(bb)+ustarstore(bb,l)*yGMRes(l)
      vstardelta(bb)=vstardelta(bb)+vstarstore(bb,l)*yGMRes(l)
      wstardelta(bb)=wstardelta(bb)+wstarstore(bb,l)*yGMRes(l)
    enddo
  end do
  ! ===========================================================================
end subroutine PressureSolveGMRESMPI

! _*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_* For Undisturbed stresses: 2 subroutines *_*_*_*_*_*_*_*_*_*_
subroutine PolySolverEuler_0U(Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),intent(inout):: Poly_1,Poly_2,Poly_3
  real(8),intent(inout):: Poly_4,Poly_5,Poly_6
  real(8) :: Residual,Residualini!,beta
  integer :: it,maxit
  Residual=1e20
  if (IRANK.eq.0) then
    maxit=1000
    Poly_1=PsiPoly_1_OU_nm1;Poly_2=PsiPoly_2_OU_nm1;Poly_3=PsiPoly_3_OU_nm1
    Poly_4=PsiPoly_4_OU_nm1;Poly_5=PsiPoly_5_OU_nm1;Poly_6=PsiPoly_6_OU_nm1
    call Poly_Stretch_Relax_Undisturbed(&
    Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6,&
    Stretch_and_Relax_1_OU,Stretch_and_Relax_2_OU,Stretch_and_Relax_3_OU,&
    Stretch_and_Relax_4_OU,Stretch_and_Relax_5_OU,Stretch_and_Relax_6_OU)
    Residualini=1.d0
    do it=1,maxit
      Poly_1=(1.d0-beta_Euler_0U)*Poly_1+beta_Euler_0U*(PsiPoly_1_OU_nm1+Stretch_and_Relax_1_OU*deltat)
      Poly_2=(1.d0-beta_Euler_0U)*Poly_2+beta_Euler_0U*(PsiPoly_2_OU_nm1+Stretch_and_Relax_2_OU*deltat)
      Poly_3=(1.d0-beta_Euler_0U)*Poly_3+beta_Euler_0U*(PsiPoly_3_OU_nm1+Stretch_and_Relax_3_OU*deltat)
      Poly_4=(1.d0-beta_Euler_0U)*Poly_4+beta_Euler_0U*(PsiPoly_4_OU_nm1+Stretch_and_Relax_4_OU*deltat)
      Poly_5=(1.d0-beta_Euler_0U)*Poly_5+beta_Euler_0U*(PsiPoly_5_OU_nm1+Stretch_and_Relax_5_OU*deltat)
      Poly_6=(1.d0-beta_Euler_0U)*Poly_6+beta_Euler_0U*(PsiPoly_6_OU_nm1+Stretch_and_Relax_6_OU*deltat)
      call Poly_Stretch_Relax_Undisturbed(&
      Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6,&
      Stretch_and_Relax_1_OU,Stretch_and_Relax_2_OU,Stretch_and_Relax_3_OU,&
      Stretch_and_Relax_4_OU,Stretch_and_Relax_5_OU,Stretch_and_Relax_6_OU)
      Residual=dsqrt(&
      ((Poly_1-PsiPoly_1_OU_nm1)/deltat-Stretch_and_Relax_1_OU)**2&
      +((Poly_2-PsiPoly_2_OU_nm1)/deltat-Stretch_and_Relax_2_OU)**2&
      +((Poly_3-PsiPoly_3_OU_nm1)/deltat-Stretch_and_Relax_3_OU)**2&
      +((Poly_4-PsiPoly_4_OU_nm1)/deltat-Stretch_and_Relax_4_OU)**2&
      +((Poly_5-PsiPoly_5_OU_nm1)/deltat-Stretch_and_Relax_5_OU)**2&
      +((Poly_6-PsiPoly_6_OU_nm1)/deltat-Stretch_and_Relax_6_OU)**2)
      if (.not.(Residual<1e10)) stop '***** Undisturbed EULER: solution has diverged *****'
      if (it.eq.1)Residualini=Residual
      Residual=Residual/Residualini
      if (Residual<maxErrorElastic.or.Residual .lt.1e-14) exit
    enddo
    if (IRANK.eq.0)print*,'Undisturbed Elastic Iterations converged to relative error', Residual,'in ', it, 'iterations'
  endif
  if (iTimeStep.eq.1)iterprev_CrankNich_0U=it
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call MPI_Bcast(Poly_1, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_2, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_3, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_4, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_5, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_6, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
end subroutine PolySolverEuler_0U

subroutine PolySolverCrankNich_0U(Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),intent(inout):: Poly_1,Poly_2,Poly_3
  real(8),intent(inout):: Poly_4,Poly_5,Poly_6
  real(8) :: Residual,Residualini,Residual_abs
  integer :: it,maxit
  real(8):: dPoly_1_dt,dPoly_2_dt,dPoly_3_dt,dPoly_4_dt,dPoly_5_dt,dPoly_6_dt
  if (IRANK.eq.0) then
    Residual=1e20
    maxit=1000
    Poly_1=PsiPoly_1_OU_nm1;Poly_2=PsiPoly_2_OU_nm1;Poly_3=PsiPoly_3_OU_nm1
    Poly_4=PsiPoly_4_OU_nm1;Poly_5=PsiPoly_5_OU_nm1;Poly_6=PsiPoly_6_OU_nm1
    call Poly_Stretch_Relax_Undisturbed(&
    Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6,&
    Stretch_and_Relax_1_OU,Stretch_and_Relax_2_OU,Stretch_and_Relax_3_OU,&
    Stretch_and_Relax_4_OU,Stretch_and_Relax_5_OU,Stretch_and_Relax_6_OU)
    dPoly_1_dt=(Stretch_and_Relax_1_OU+Stretch_and_Relax_1_OU_nm1)/2.d0
    dPoly_2_dt=(Stretch_and_Relax_2_OU+Stretch_and_Relax_2_OU_nm1)/2.d0
    dPoly_3_dt=(Stretch_and_Relax_3_OU+Stretch_and_Relax_3_OU_nm1)/2.d0
    dPoly_4_dt=(Stretch_and_Relax_4_OU+Stretch_and_Relax_4_OU_nm1)/2.d0
    dPoly_5_dt=(Stretch_and_Relax_5_OU+Stretch_and_Relax_5_OU_nm1)/2.d0
    dPoly_6_dt=(Stretch_and_Relax_6_OU+Stretch_and_Relax_6_OU_nm1)/2.d0
    do it=1,maxit
      Poly_1=(1.d0-beta_CrankNich_0U)*Poly_1+beta_CrankNich_0U*(PsiPoly_1_OU_nm1+dPoly_1_dt*deltat)
      Poly_2=(1.d0-beta_CrankNich_0U)*Poly_2+beta_CrankNich_0U*(PsiPoly_2_OU_nm1+dPoly_2_dt*deltat)
      Poly_3=(1.d0-beta_CrankNich_0U)*Poly_3+beta_CrankNich_0U*(PsiPoly_3_OU_nm1+dPoly_3_dt*deltat)
      Poly_4=(1.d0-beta_CrankNich_0U)*Poly_4+beta_CrankNich_0U*(PsiPoly_4_OU_nm1+dPoly_4_dt*deltat)
      Poly_5=(1.d0-beta_CrankNich_0U)*Poly_5+beta_CrankNich_0U*(PsiPoly_5_OU_nm1+dPoly_5_dt*deltat)
      Poly_6=(1.d0-beta_CrankNich_0U)*Poly_6+beta_CrankNich_0U*(PsiPoly_6_OU_nm1+dPoly_6_dt*deltat)
      call Poly_Stretch_Relax_Undisturbed(&
      Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6,&
      Stretch_and_Relax_1_OU,Stretch_and_Relax_2_OU,Stretch_and_Relax_3_OU,&
      Stretch_and_Relax_4_OU,Stretch_and_Relax_5_OU,Stretch_and_Relax_6_OU)
      dPoly_1_dt=(Stretch_and_Relax_1_OU+Stretch_and_Relax_1_OU_nm1)/2.d0
      dPoly_2_dt=(Stretch_and_Relax_2_OU+Stretch_and_Relax_2_OU_nm1)/2.d0
      dPoly_3_dt=(Stretch_and_Relax_3_OU+Stretch_and_Relax_3_OU_nm1)/2.d0
      dPoly_4_dt=(Stretch_and_Relax_4_OU+Stretch_and_Relax_4_OU_nm1)/2.d0
      dPoly_5_dt=(Stretch_and_Relax_5_OU+Stretch_and_Relax_5_OU_nm1)/2.d0
      dPoly_6_dt=(Stretch_and_Relax_6_OU+Stretch_and_Relax_6_OU_nm1)/2.d0
      Residual_abs=dsqrt(&
      ((Poly_1-PsiPoly_1_OU_nm1)/deltat-dPoly_1_dt)**2&
      +((Poly_2-PsiPoly_2_OU_nm1)/deltat-dPoly_2_dt)**2&
      +((Poly_3-PsiPoly_3_OU_nm1)/deltat-dPoly_3_dt)**2&
      +((Poly_4-PsiPoly_4_OU_nm1)/deltat-dPoly_4_dt)**2&
      +((Poly_5-PsiPoly_5_OU_nm1)/deltat-dPoly_5_dt)**2&
      +((Poly_6-PsiPoly_6_OU_nm1)/deltat-dPoly_6_dt)**2)
      if (.not.(Residual_abs<1e10)) stop '***** Undisturbed PolySolverCrankNich_0U: solution has diverged *****'
      if (it.eq.1)Residualini=Residual_abs
      Residual=Residual_abs/Residualini
      if (Residual.lt.maxErrorElastic) exit
      if (Residual_abs .lt.maxErrorElasticAbs) exit
    enddo
    print*,'Undisturbed Elastic Iterations converged to relative error', Residual, 'and absolute error ',Residual_abs,&
    'in ', it, 'iterations',', previous iteration number', iterprev_CrankNich
    if (it.gt.5+iterprev_CrankNich_0U) then
      if (IRANK.eq.0) print*,'beta_CrankNich_0U changed from ',beta_CrankNich_0U,' to ', max(0.2,beta_CrankNich_0U*0.95d0)
      beta_CrankNich_0U=max(0.2,beta_CrankNich_0U*0.95d0)
      iterprev_CrankNich_0U=it
    endif
    if (iTimeStep.eq.2)iterprev_CrankNich_0U=it
  endif
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call MPI_Bcast(Poly_1, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_2, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_3, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_4, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_5, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_6, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
end subroutine PolySolverCrankNich_0U
! _*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*

! _*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_* For Undisturbed stresses: 2 subroutines *_*_*_*_*_*_*_*_*_*_
subroutine PolySolverEuler_0U_space(Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),intent(inout):: Poly_1,Poly_2,Poly_3
  real(8),intent(inout):: Poly_4,Poly_5,Poly_6
  real(8) :: Residual,Residualini!,beta
  integer :: it,maxit
  Residual=1e20
  if (IRANK.eq.0) then
    maxit=1000
    Poly_1=PsiPoly_1_OU_Space_nm1;Poly_2=PsiPoly_2_OU_Space_nm1;Poly_3=PsiPoly_3_OU_Space_nm1
    Poly_4=PsiPoly_4_OU_Space_nm1;Poly_5=PsiPoly_5_OU_Space_nm1;Poly_6=PsiPoly_6_OU_Space_nm1
    call Poly_Stretch_Relax_Undisturbed_Space(&
    Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6,&
    Stretch_and_Relax_1_OU_Space,Stretch_and_Relax_2_OU_Space,Stretch_and_Relax_3_OU_Space,&
    Stretch_and_Relax_4_OU_Space,Stretch_and_Relax_5_OU_Space,Stretch_and_Relax_6_OU_Space)
    Residualini=1.d0
    do it=1,maxit
      Poly_1=(1.d0-beta_Euler_0U)*Poly_1+beta_Euler_0U*(PsiPoly_1_OU_Space_nm1+Stretch_and_Relax_1_OU_Space*deltat)
      Poly_2=(1.d0-beta_Euler_0U)*Poly_2+beta_Euler_0U*(PsiPoly_2_OU_Space_nm1+Stretch_and_Relax_2_OU_Space*deltat)
      Poly_3=(1.d0-beta_Euler_0U)*Poly_3+beta_Euler_0U*(PsiPoly_3_OU_Space_nm1+Stretch_and_Relax_3_OU_Space*deltat)
      Poly_4=(1.d0-beta_Euler_0U)*Poly_4+beta_Euler_0U*(PsiPoly_4_OU_Space_nm1+Stretch_and_Relax_4_OU_Space*deltat)
      Poly_5=(1.d0-beta_Euler_0U)*Poly_5+beta_Euler_0U*(PsiPoly_5_OU_Space_nm1+Stretch_and_Relax_5_OU_Space*deltat)
      Poly_6=(1.d0-beta_Euler_0U)*Poly_6+beta_Euler_0U*(PsiPoly_6_OU_Space_nm1+Stretch_and_Relax_6_OU_Space*deltat)
      call Poly_Stretch_Relax_Undisturbed_Space(&
      Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6,&
      Stretch_and_Relax_1_OU_Space,Stretch_and_Relax_2_OU_Space,Stretch_and_Relax_3_OU_Space,&
      Stretch_and_Relax_4_OU_Space,Stretch_and_Relax_5_OU_Space,Stretch_and_Relax_6_OU_Space)
      Residual=dsqrt(&
       ((Poly_1-PsiPoly_1_OU_Space_nm1)/deltat-Stretch_and_Relax_1_OU_Space)**2&
      +((Poly_2-PsiPoly_2_OU_Space_nm1)/deltat-Stretch_and_Relax_2_OU_Space)**2&
      +((Poly_3-PsiPoly_3_OU_Space_nm1)/deltat-Stretch_and_Relax_3_OU_Space)**2&
      +((Poly_4-PsiPoly_4_OU_Space_nm1)/deltat-Stretch_and_Relax_4_OU_Space)**2&
      +((Poly_5-PsiPoly_5_OU_Space_nm1)/deltat-Stretch_and_Relax_5_OU_Space)**2&
      +((Poly_6-PsiPoly_6_OU_Space_nm1)/deltat-Stretch_and_Relax_6_OU_Space)**2)
      if (.not.(Residual<1e10)) stop '***** Undisturbed EULER: solution has diverged *****'
      if (it.eq.1)Residualini=Residual
      Residual=Residual/Residualini
      if (Residual<maxErrorElastic.or.Residual .lt.1e-14) exit
    enddo
    if (IRANK.eq.0)print*,'Undisturbed Elastic Iterations converged to relative error', Residual,'in ', it, 'iterations'
  endif
  if (iTimeStep.eq.1)iterprev_CrankNich_0U=it
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call MPI_Bcast(Poly_1, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_2, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_3, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_4, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_5, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_6, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
end subroutine PolySolverEuler_0U_space

subroutine PolySolverCrankNich_0U_space(Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),intent(inout):: Poly_1,Poly_2,Poly_3
  real(8),intent(inout):: Poly_4,Poly_5,Poly_6
  real(8) :: Residual,Residualini,Residual_abs
  integer :: it,maxit
  real(8):: dPoly_1_dt,dPoly_2_dt,dPoly_3_dt,dPoly_4_dt,dPoly_5_dt,dPoly_6_dt
  if (IRANK.eq.0) then
    Residual=1e20
    maxit=1000
    Poly_1=PsiPoly_1_OU_Space_nm1;Poly_2=PsiPoly_2_OU_Space_nm1;Poly_3=PsiPoly_3_OU_Space_nm1
    Poly_4=PsiPoly_4_OU_Space_nm1;Poly_5=PsiPoly_5_OU_Space_nm1;Poly_6=PsiPoly_6_OU_Space_nm1
    call Poly_Stretch_Relax_Undisturbed_Space(&
    Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6,&
    Stretch_and_Relax_1_OU_Space,Stretch_and_Relax_2_OU_Space,Stretch_and_Relax_3_OU_Space,&
    Stretch_and_Relax_4_OU_Space,Stretch_and_Relax_5_OU_Space,Stretch_and_Relax_6_OU_Space)
    dPoly_1_dt=(Stretch_and_Relax_1_OU_Space+Stretch_and_Relax_1_OU_Space_nm1)/2.d0
    dPoly_2_dt=(Stretch_and_Relax_2_OU_Space+Stretch_and_Relax_2_OU_Space_nm1)/2.d0
    dPoly_3_dt=(Stretch_and_Relax_3_OU_Space+Stretch_and_Relax_3_OU_Space_nm1)/2.d0
    dPoly_4_dt=(Stretch_and_Relax_4_OU_Space+Stretch_and_Relax_4_OU_Space_nm1)/2.d0
    dPoly_5_dt=(Stretch_and_Relax_5_OU_Space+Stretch_and_Relax_5_OU_Space_nm1)/2.d0
    dPoly_6_dt=(Stretch_and_Relax_6_OU_Space+Stretch_and_Relax_6_OU_Space_nm1)/2.d0
    do it=1,maxit
      Poly_1=(1.d0-beta_CrankNich_0U)*Poly_1+beta_CrankNich_0U*(PsiPoly_1_OU_Space_nm1+dPoly_1_dt*deltat)
      Poly_2=(1.d0-beta_CrankNich_0U)*Poly_2+beta_CrankNich_0U*(PsiPoly_2_OU_Space_nm1+dPoly_2_dt*deltat)
      Poly_3=(1.d0-beta_CrankNich_0U)*Poly_3+beta_CrankNich_0U*(PsiPoly_3_OU_Space_nm1+dPoly_3_dt*deltat)
      Poly_4=(1.d0-beta_CrankNich_0U)*Poly_4+beta_CrankNich_0U*(PsiPoly_4_OU_Space_nm1+dPoly_4_dt*deltat)
      Poly_5=(1.d0-beta_CrankNich_0U)*Poly_5+beta_CrankNich_0U*(PsiPoly_5_OU_Space_nm1+dPoly_5_dt*deltat)
      Poly_6=(1.d0-beta_CrankNich_0U)*Poly_6+beta_CrankNich_0U*(PsiPoly_6_OU_Space_nm1+dPoly_6_dt*deltat)
      call Poly_Stretch_Relax_Undisturbed_Space(&
      Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6,&
      Stretch_and_Relax_1_OU_Space,Stretch_and_Relax_2_OU_Space,Stretch_and_Relax_3_OU_Space,&
      Stretch_and_Relax_4_OU_Space,Stretch_and_Relax_5_OU_Space,Stretch_and_Relax_6_OU_Space)
      dPoly_1_dt=(Stretch_and_Relax_1_OU_Space+Stretch_and_Relax_1_OU_Space_nm1)/2.d0
      dPoly_2_dt=(Stretch_and_Relax_2_OU_Space+Stretch_and_Relax_2_OU_Space_nm1)/2.d0
      dPoly_3_dt=(Stretch_and_Relax_3_OU_Space+Stretch_and_Relax_3_OU_Space_nm1)/2.d0
      dPoly_4_dt=(Stretch_and_Relax_4_OU_Space+Stretch_and_Relax_4_OU_Space_nm1)/2.d0
      dPoly_5_dt=(Stretch_and_Relax_5_OU_Space+Stretch_and_Relax_5_OU_Space_nm1)/2.d0
      dPoly_6_dt=(Stretch_and_Relax_6_OU_Space+Stretch_and_Relax_6_OU_Space_nm1)/2.d0
      Residual_abs=dsqrt(&
       ((Poly_1-PsiPoly_1_OU_Space_nm1)/deltat-dPoly_1_dt)**2&
      +((Poly_2-PsiPoly_2_OU_Space_nm1)/deltat-dPoly_2_dt)**2&
      +((Poly_3-PsiPoly_3_OU_Space_nm1)/deltat-dPoly_3_dt)**2&
      +((Poly_4-PsiPoly_4_OU_Space_nm1)/deltat-dPoly_4_dt)**2&
      +((Poly_5-PsiPoly_5_OU_Space_nm1)/deltat-dPoly_5_dt)**2&
      +((Poly_6-PsiPoly_6_OU_Space_nm1)/deltat-dPoly_6_dt)**2)
      if (.not.(Residual_abs<1e10)) stop '***** Undisturbed PolySolverCrankNich_0U: solution has diverged *****'
      if (it.eq.1)Residualini=Residual_abs
      Residual=Residual_abs/Residualini
      if (Residual.lt.maxErrorElastic) exit
      if (Residual_abs .lt.maxErrorElasticAbs) exit
    enddo
    print*,'Undisturbed Elastic Iterations converged to relative error', Residual, 'and absolute error ',Residual_abs,&
    'in ', it, 'iterations',', previous iteration number', iterprev_CrankNich
    if (it.gt.5+iterprev_CrankNich_0U) then
      if (IRANK.eq.0) print*,'beta_CrankNich_0U changed from ',beta_CrankNich_0U,' to ', max(0.2,beta_CrankNich_0U*0.95d0)
      beta_CrankNich_0U=max(0.2,beta_CrankNich_0U*0.95d0)
      iterprev_CrankNich_0U=it
    endif
    if (iTimeStep.eq.2)iterprev_CrankNich_0U=it
  endif
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call MPI_Bcast(Poly_1, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_2, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_3, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_4, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_5, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(Poly_6, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
end subroutine PolySolverCrankNich_0U_space
! _*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*_*
subroutine PolySolverEuler(Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_Pres),intent(inout):: Poly_1,Poly_2,Poly_3
  real(8),dimension(1:local_length_Pres),intent(inout):: Poly_4,Poly_5,Poly_6
  real(8),dimension(1:local_length_Pres):: dPoly_1_dt,dPoly_2_dt,dPoly_3_dt
  real(8),dimension(1:local_length_Pres):: dPoly_4_dt,dPoly_5_dt,dPoly_6_dt
  real(8), dimension(1:6)::maxvalPoly
  real(8) :: Residual,Local_Residual,Residualini,maxallPoly_local!,beta
  integer :: it,bb,maxit
  Residual=1e20
  maxit=1000
  Poly_1=Poly_1_local_nm1;Poly_2=Poly_2_local_nm1;Poly_3=Poly_3_local_nm1
  Poly_4=Poly_4_local_nm1;Poly_5=Poly_5_local_nm1;Poly_6=Poly_6_local_nm1
  call ConvectionLocalIndivEval(Poly_1-PsiPoly_1_OU,Poly_1_Conv)
  call ConvectionLocalIndivEval(Poly_2-PsiPoly_2_OU,Poly_2_Conv)
  call ConvectionLocalIndivEval(Poly_3-PsiPoly_3_OU,Poly_3_Conv)
  call ConvectionLocalIndivEval(Poly_4-PsiPoly_4_OU,Poly_4_Conv)
  call ConvectionLocalIndivEval(Poly_5-PsiPoly_5_OU,Poly_5_Conv)
  call ConvectionLocalIndivEval(Poly_6-PsiPoly_6_OU,Poly_6_Conv)

  if (feneP.eq.1.or.feneCR.eq.1) call GetfFunctionFENEfrompsi(&
  Poly_1,Poly_2,Poly_3,&
  Poly_4,Poly_5,Poly_6,&
  local_length_Pres,bPoly,PolymerL,ffeneP_local)
  call Poly_Stretch_Relax(dudx_local,dvdx_local,dwdx_local,&
  dudy_local,dvdy_local,dwdy_local,&
  dudz_local,dvdz_local,dwdz_local,&
  Poly_1,Poly_2,Poly_3,&
  Poly_4,Poly_5,Poly_6,ffeneP_local,&
  Stretch_Relax_local_1,Stretch_Relax_local_2,Stretch_Relax_local_3,&
  Stretch_Relax_local_4,Stretch_Relax_local_5,Stretch_Relax_local_6)
  dPoly_1_dt=(Stretch_Relax_local_1-Poly_1_Conv)
  dPoly_2_dt=(Stretch_Relax_local_2-Poly_2_Conv)
  dPoly_3_dt=(Stretch_Relax_local_3-Poly_3_Conv)
  dPoly_4_dt=(Stretch_Relax_local_4-Poly_4_Conv)
  dPoly_5_dt=(Stretch_Relax_local_5-Poly_5_Conv)
  dPoly_6_dt=(Stretch_Relax_local_6-Poly_6_Conv)
  Residualini=1.d0
  do it=1,maxit
    Poly_1=(1.d0-beta_Euler)*Poly_1+beta_Euler*(Poly_1_local_nm1+(dPoly_1_dt)*deltat)
    Poly_2=(1.d0-beta_Euler)*Poly_2+beta_Euler*(Poly_2_local_nm1+(dPoly_2_dt)*deltat)
    Poly_3=(1.d0-beta_Euler)*Poly_3+beta_Euler*(Poly_3_local_nm1+(dPoly_3_dt)*deltat)
    Poly_4=(1.d0-beta_Euler)*Poly_4+beta_Euler*(Poly_4_local_nm1+(dPoly_4_dt)*deltat)
    Poly_5=(1.d0-beta_Euler)*Poly_5+beta_Euler*(Poly_5_local_nm1+(dPoly_5_dt)*deltat)
    Poly_6=(1.d0-beta_Euler)*Poly_6+beta_Euler*(Poly_6_local_nm1+(dPoly_6_dt)*deltat)
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call ConvectionLocalIndivEval(Poly_1-PsiPoly_1_OU,Poly_1_Conv)
    call ConvectionLocalIndivEval(Poly_2-PsiPoly_2_OU,Poly_2_Conv)
    call ConvectionLocalIndivEval(Poly_3-PsiPoly_3_OU,Poly_3_Conv)
    call ConvectionLocalIndivEval(Poly_4-PsiPoly_4_OU,Poly_4_Conv)
    call ConvectionLocalIndivEval(Poly_5-PsiPoly_5_OU,Poly_5_Conv)
    call ConvectionLocalIndivEval(Poly_6-PsiPoly_6_OU,Poly_6_Conv)

    if (feneP.eq.1.or.feneCR.eq.1) call GetfFunctionFENEfrompsi(&
    Poly_1,Poly_2,Poly_3,&
    Poly_4,Poly_5,Poly_6,&
    local_length_Pres,bPoly,PolymerL,ffeneP_local)
    call Poly_Stretch_Relax(dudx_local,dvdx_local,dwdx_local,&
    dudy_local,dvdy_local,dwdy_local,&
    dudz_local,dvdz_local,dwdz_local,&
    Poly_1,Poly_2,Poly_3,&
    Poly_4,Poly_5,Poly_6,ffeneP_local,&
    Stretch_Relax_local_1,Stretch_Relax_local_2,Stretch_Relax_local_3,&
    Stretch_Relax_local_4,Stretch_Relax_local_5,Stretch_Relax_local_6)
    dPoly_1_dt=(Stretch_Relax_local_1-Poly_1_Conv)
    dPoly_2_dt=(Stretch_Relax_local_2-Poly_2_Conv)
    dPoly_3_dt=(Stretch_Relax_local_3-Poly_3_Conv)
    dPoly_4_dt=(Stretch_Relax_local_4-Poly_4_Conv)
    dPoly_5_dt=(Stretch_Relax_local_5-Poly_5_Conv)
    dPoly_6_dt=(Stretch_Relax_local_6-Poly_6_Conv)
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    Local_Residual=0.d0;
    do bb=1,local_length_pres
      Local_Residual=Local_Residual&
      +((Poly_1(bb)-Poly_1_local_nm1(bb))/deltat-dPoly_1_dt(bb))**2&
      +((Poly_2(bb)-Poly_2_local_nm1(bb))/deltat-dPoly_2_dt(bb))**2&
      +((Poly_3(bb)-Poly_3_local_nm1(bb))/deltat-dPoly_3_dt(bb))**2&
      +((Poly_4(bb)-Poly_4_local_nm1(bb))/deltat-dPoly_4_dt(bb))**2&
      +((Poly_5(bb)-Poly_5_local_nm1(bb))/deltat-dPoly_5_dt(bb))**2&
      +((Poly_6(bb)-Poly_6_local_nm1(bb))/deltat-dPoly_6_dt(bb))**2
    end do
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call  MPI_Reduce(Local_Residual, Residual, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
    IF (IRANK.eq.0) Residual=dsqrt(Residual)/(6.d0*float((Nx+1)*(Ny+1)*(Nz+1)))
    call MPI_Bcast(Residual, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
    if (irank.eq.0 .and. it.eq.1) print*,'Residual and iteration:',it,Residual
    if (.not.(Residual<1e10)) stop '***** PolySolverEuler: solution has diverged *****'
    if (it.eq.1)Residualini=Residual
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    Residual=Residual/Residualini
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    if (Residual<maxErrorElastic.or.Residual .lt.1e-14) exit
  enddo
  iterprev_CrankNich=it
  ! call MakeAxisUnique(Poly_1)
  ! call MakeAxisUnique(Poly_2)
  ! call MakeAxisUnique(Poly_3)
  ! call MakeAxisUnique(Poly_4)
  ! call MakeAxisUnique(Poly_5)
  ! call MakeAxisUnique(Poly_6)
  if (IRANK.eq.0)print*,'Elastic Iterations converged to relative error',&
   Residual,'in ', it, 'iterations'
  maxvalPoly(1)=maxval(abs(Poly_1_Conv))
  maxvalPoly(2)=maxval(abs(Poly_2_Conv))
  maxvalPoly(3)=maxval(abs(Poly_3_Conv))
  maxvalPoly(4)=maxval(abs(Poly_4_Conv))
  maxvalPoly(5)=maxval(abs(Poly_5_Conv))
  maxvalPoly(6)=maxval(abs(Poly_6_Conv))
  maxallPoly_local=maxval(maxvalPoly)
  call MPI_AllReduce(maxallPoly_local, maxallPoly, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD,mpierr)
end subroutine PolySolverEuler


subroutine PolySolverCrankNich(Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_Pres),intent(inout):: Poly_1,Poly_2,Poly_3
  real(8),dimension(1:local_length_Pres),intent(inout):: Poly_4,Poly_5,Poly_6
  real(8),dimension(1:local_length_Pres):: PolyRHS_1_,PolyRHS_2_,PolyRHS_3_
  real(8),dimension(1:local_length_Pres):: PolyRHS_4_,PolyRHS_5_,PolyRHS_6_
  real(8),dimension(1:local_length_Pres):: dPoly_1_dt,dPoly_2_dt,dPoly_3_dt
  real(8),dimension(1:local_length_Pres):: dPoly_4_dt,dPoly_5_dt,dPoly_6_dt
  real(8), dimension(1:6)::maxvalPoly
  real(8) :: Residual,Residual_abs,Residual_abs_prev,Local_Residual,Residualini,maxallPoly_local!,ddtTol!,beta
  integer :: it,bb,maxit
  Residual=1e20
  Residualini=1.d0
  maxit=1000;!ddtTol=1e-8
  Poly_1=Poly_1_local_nm1;Poly_2=Poly_2_local_nm1;Poly_3=Poly_3_local_nm1
  Poly_4=Poly_4_local_nm1;Poly_5=Poly_5_local_nm1;Poly_6=Poly_6_local_nm1
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  PolyRHS_1_=(Stretch_Relax_local_1_nm1-Poly_1_Conv_nm1)/2.d0
  PolyRHS_2_=(Stretch_Relax_local_2_nm1-Poly_2_Conv_nm1)/2.d0
  PolyRHS_3_=(Stretch_Relax_local_3_nm1-Poly_3_Conv_nm1)/2.d0
  PolyRHS_4_=(Stretch_Relax_local_4_nm1-Poly_4_Conv_nm1)/2.d0
  PolyRHS_5_=(Stretch_Relax_local_5_nm1-Poly_5_Conv_nm1)/2.d0
  PolyRHS_6_=(Stretch_Relax_local_6_nm1-Poly_6_Conv_nm1)/2.d0
  call ConvectionLocalIndivEval(Poly_1-PsiPoly_1_OU,Poly_1_Conv)
  call ConvectionLocalIndivEval(Poly_2-PsiPoly_2_OU,Poly_2_Conv)
  call ConvectionLocalIndivEval(Poly_3-PsiPoly_3_OU,Poly_3_Conv)
  call ConvectionLocalIndivEval(Poly_4-PsiPoly_4_OU,Poly_4_Conv)
  call ConvectionLocalIndivEval(Poly_5-PsiPoly_5_OU,Poly_5_Conv)
  call ConvectionLocalIndivEval(Poly_6-PsiPoly_6_OU,Poly_6_Conv)
  call Poly_Stretch_Relax(dudx_local,dvdx_local,dwdx_local,&
  dudy_local,dvdy_local,dwdy_local,&
  dudz_local,dvdz_local,dwdz_local,&
  Poly_1,Poly_2,Poly_3,&
  Poly_4,Poly_5,Poly_6,ffeneP_local,&
  Stretch_Relax_local_1,Stretch_Relax_local_2,Stretch_Relax_local_3,&
  Stretch_Relax_local_4,Stretch_Relax_local_5,Stretch_Relax_local_6)
  dPoly_1_dt=PolyRHS_1_+(Stretch_Relax_local_1-Poly_1_Conv)/2.d0
  dPoly_2_dt=PolyRHS_2_+(Stretch_Relax_local_2-Poly_2_Conv)/2.d0
  dPoly_3_dt=PolyRHS_3_+(Stretch_Relax_local_3-Poly_3_Conv)/2.d0
  dPoly_4_dt=PolyRHS_4_+(Stretch_Relax_local_4-Poly_4_Conv)/2.d0
  dPoly_5_dt=PolyRHS_5_+(Stretch_Relax_local_5-Poly_5_Conv)/2.d0
  dPoly_6_dt=PolyRHS_6_+(Stretch_Relax_local_6-Poly_6_Conv)/2.d0
  do it=1,maxit
    Poly_1=(1.d0-beta_CrankNich)*Poly_1+beta_CrankNich*(Poly_1_local_nm1+dPoly_1_dt*deltat)
    Poly_2=(1.d0-beta_CrankNich)*Poly_2+beta_CrankNich*(Poly_2_local_nm1+dPoly_2_dt*deltat)
    Poly_3=(1.d0-beta_CrankNich)*Poly_3+beta_CrankNich*(Poly_3_local_nm1+dPoly_3_dt*deltat)
    Poly_4=(1.d0-beta_CrankNich)*Poly_4+beta_CrankNich*(Poly_4_local_nm1+dPoly_4_dt*deltat)
    Poly_5=(1.d0-beta_CrankNich)*Poly_5+beta_CrankNich*(Poly_5_local_nm1+dPoly_5_dt*deltat)
    Poly_6=(1.d0-beta_CrankNich)*Poly_6+beta_CrankNich*(Poly_6_local_nm1+dPoly_6_dt*deltat)
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call ConvectionLocalIndivEval(Poly_1-PsiPoly_1_OU,Poly_1_Conv)
    call ConvectionLocalIndivEval(Poly_2-PsiPoly_2_OU,Poly_2_Conv)
    call ConvectionLocalIndivEval(Poly_3-PsiPoly_3_OU,Poly_3_Conv)
    call ConvectionLocalIndivEval(Poly_4-PsiPoly_4_OU,Poly_4_Conv)
    call ConvectionLocalIndivEval(Poly_5-PsiPoly_5_OU,Poly_5_Conv)
    call ConvectionLocalIndivEval(Poly_6-PsiPoly_6_OU,Poly_6_Conv)
    call Poly_Stretch_Relax(dudx_local,dvdx_local,dwdx_local,&
    dudy_local,dvdy_local,dwdy_local,&
    dudz_local,dvdz_local,dwdz_local,&
    Poly_1,Poly_2,Poly_3,&
    Poly_4,Poly_5,Poly_6,ffeneP_local,&
    Stretch_Relax_local_1,Stretch_Relax_local_2,Stretch_Relax_local_3,&
    Stretch_Relax_local_4,Stretch_Relax_local_5,Stretch_Relax_local_6)
    dPoly_1_dt=PolyRHS_1_+(Stretch_Relax_local_1-Poly_1_Conv)/2.d0
    dPoly_2_dt=PolyRHS_2_+(Stretch_Relax_local_2-Poly_2_Conv)/2.d0
    dPoly_3_dt=PolyRHS_3_+(Stretch_Relax_local_3-Poly_3_Conv)/2.d0
    dPoly_4_dt=PolyRHS_4_+(Stretch_Relax_local_4-Poly_4_Conv)/2.d0
    dPoly_5_dt=PolyRHS_5_+(Stretch_Relax_local_5-Poly_5_Conv)/2.d0
    dPoly_6_dt=PolyRHS_6_+(Stretch_Relax_local_6-Poly_6_Conv)/2.d0
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    Local_Residual=0.d0;
    do bb=1,local_length_pres
      Local_Residual=Local_Residual&
      +((Poly_1(bb)-Poly_1_local_nm1(bb))/deltat-dPoly_1_dt(bb))**2&
      +((Poly_2(bb)-Poly_2_local_nm1(bb))/deltat-dPoly_2_dt(bb))**2&
      +((Poly_3(bb)-Poly_3_local_nm1(bb))/deltat-dPoly_3_dt(bb))**2&
      +((Poly_4(bb)-Poly_4_local_nm1(bb))/deltat-dPoly_4_dt(bb))**2&
      +((Poly_5(bb)-Poly_5_local_nm1(bb))/deltat-dPoly_5_dt(bb))**2&
      +((Poly_6(bb)-Poly_6_local_nm1(bb))/deltat-dPoly_6_dt(bb))**2
    end do
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    Residual_abs_prev=Residual_abs
    call  MPI_Reduce(Local_Residual, Residual_abs, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
    IF (IRANK.eq.0) Residual_abs=dsqrt(Residual_abs)/(6.d0*float((Nx+1)*(Ny+1)*(Nz+1)))
    call MPI_Bcast(Residual_abs, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
    ! if (it.gt.5.and.Residual_abs.gt.Residual_abs_prev) beta_CrankNich=max(0.2d0,beta_CrankNich*0.99d0)
    if (irank.eq.0 .and. it.eq.1) print*,'Residual and iteration:',it,Residual_abs
    if (.not.(Residual_abs<1e10)) stop '***** PolySolverCrankNich: solution has diverged *****'
    if (it.eq.1)  Residualini=Residual_abs
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    Residual=Residual_abs/Residualini
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    if (Residual.lt.maxErrorElastic) exit
    if (Residual_abs .lt.maxErrorElasticAbs) exit
  enddo
  if (IRANK.eq.0)print*,'Elastic Iterations converged to relative error', &
  Residual, 'and absolute error ',Residual_abs,&
  'in ', it, 'iterations',', previous iteration number', iterprev_CrankNich,'beta_CrankNich',beta_CrankNich
  if (it.gt.5+iterprev_CrankNich) then
    if (IRANK.eq.0) print*,'beta_CrankNich changed from ',beta_CrankNich,' to ', max(0.2d0,beta_CrankNich*0.95d0)
    beta_CrankNich=max(0.2d0,beta_CrankNich*0.95d0)
    iterprev_CrankNich=it
  endif
  if (iTimeStep.eq.2) iterprev_CrankNich=it
  call MakeAxisUnique(Poly_1)
  call MakeAxisUnique(Poly_2)
  call MakeAxisUnique(Poly_3)
  call MakeAxisUnique(Poly_4)
  call MakeAxisUnique(Poly_5)
  call MakeAxisUnique(Poly_6)
  maxvalPoly(1)=maxval(abs(Poly_1_Conv))
  maxvalPoly(2)=maxval(abs(Poly_2_Conv))
  maxvalPoly(3)=maxval(abs(Poly_3_Conv))
  maxvalPoly(4)=maxval(abs(Poly_4_Conv))
  maxvalPoly(5)=maxval(abs(Poly_5_Conv))
  maxvalPoly(6)=maxval(abs(Poly_6_Conv))
  maxallPoly_local=maxval(maxvalPoly)
  call MPI_AllReduce(maxallPoly_local, maxallPoly, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD,mpierr)
end subroutine PolySolverCrankNich

! subroutine PolySolverEulerFirst(Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6)
!   use module_grid
!   use module_MPI
!   implicit none
!   include 'mpif.h'
!   real(8),dimension(1:local_length_Pres),intent(inout):: Poly_1,Poly_2,Poly_3
!   real(8),dimension(1:local_length_Pres),intent(inout):: Poly_4,Poly_5,Poly_6
!   real(8),dimension(1:local_length_Pres):: dPoly_1_dt,dPoly_2_dt,dPoly_3_dt
!   real(8),dimension(1:local_length_Pres):: dPoly_4_dt,dPoly_5_dt,dPoly_6_dt
!   real(8), dimension(1:6)::maxvalPoly
!   real(8) :: Residual,Local_Residual,Residualini,maxallPoly_local!,beta
!   integer :: it,bb,maxit
!   Residual=1e20
!   maxit=1000
!   Poly_1=Poly_1_local_first_nm1;Poly_2=Poly_2_local_first_nm1;Poly_3=Poly_3_local_first_nm1
!   Poly_4=Poly_4_local_first_nm1;Poly_5=Poly_5_local_first_nm1;Poly_6=Poly_6_local_first_nm1
!
!   call Poly_Stretch_Relax_First(dudx_local_Newt,dvdx_local_Newt,dwdx_local_Newt,&
!   dudy_local_Newt,dvdy_local_Newt,dwdy_local_Newt,&
!   dudz_local_Newt,dvdz_local_Newt,dwdz_local_Newt,&
!   Poly_1,Poly_2,Poly_3,&
!   Poly_4,Poly_5,Poly_6,&
!   Stretch_Relax_local_first_1,Stretch_Relax_local_first_2,Stretch_Relax_local_first_3,&
!   Stretch_Relax_local_first_4,Stretch_Relax_local_first_5,Stretch_Relax_local_first_6)
!   dPoly_1_dt=(Stretch_Relax_local_first_1)
!   dPoly_2_dt=(Stretch_Relax_local_first_2)
!   dPoly_3_dt=(Stretch_Relax_local_first_3)
!   dPoly_4_dt=(Stretch_Relax_local_first_4)
!   dPoly_5_dt=(Stretch_Relax_local_first_5)
!   dPoly_6_dt=(Stretch_Relax_local_first_6)
!   Residualini=1.d0
!   do it=1,maxit
!     Poly_1=(1.d0-beta_Euler)*Poly_1+beta_Euler*(Poly_1_local_first_nm1+(dPoly_1_dt)*deltat)
!     Poly_2=(1.d0-beta_Euler)*Poly_2+beta_Euler*(Poly_2_local_first_nm1+(dPoly_2_dt)*deltat)
!     Poly_3=(1.d0-beta_Euler)*Poly_3+beta_Euler*(Poly_3_local_first_nm1+(dPoly_3_dt)*deltat)
!     Poly_4=(1.d0-beta_Euler)*Poly_4+beta_Euler*(Poly_4_local_first_nm1+(dPoly_4_dt)*deltat)
!     Poly_5=(1.d0-beta_Euler)*Poly_5+beta_Euler*(Poly_5_local_first_nm1+(dPoly_5_dt)*deltat)
!     Poly_6=(1.d0-beta_Euler)*Poly_6+beta_Euler*(Poly_6_local_first_nm1+(dPoly_6_dt)*deltat)
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!
!     call Poly_Stretch_Relax_First(dudx_local_Newt,dvdx_local_Newt,dwdx_local_Newt,&
!     dudy_local_Newt,dvdy_local_Newt,dwdy_local_Newt,&
!     dudz_local_Newt,dvdz_local_Newt,dwdz_local_Newt,&
!     Poly_1,Poly_2,Poly_3,&
!     Poly_4,Poly_5,Poly_6,&
!     Stretch_Relax_local_first_1,Stretch_Relax_local_first_2,Stretch_Relax_local_first_3,&
!     Stretch_Relax_local_first_4,Stretch_Relax_local_first_5,Stretch_Relax_local_first_6)
!     dPoly_1_dt=(Stretch_Relax_local_first_1)
!     dPoly_2_dt=(Stretch_Relax_local_first_2)
!     dPoly_3_dt=(Stretch_Relax_local_first_3)
!     dPoly_4_dt=(Stretch_Relax_local_first_4)
!     dPoly_5_dt=(Stretch_Relax_local_first_5)
!     dPoly_6_dt=(Stretch_Relax_local_first_6)
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!     Local_Residual=0.d0;
!     do bb=1,local_length_pres
!       Local_Residual=Local_Residual&
!       +((Poly_1(bb)-Poly_1_local_first_nm1(bb))/deltat-dPoly_1_dt(bb))**2&
!       +((Poly_2(bb)-Poly_2_local_first_nm1(bb))/deltat-dPoly_2_dt(bb))**2&
!       +((Poly_3(bb)-Poly_3_local_first_nm1(bb))/deltat-dPoly_3_dt(bb))**2&
!       +((Poly_4(bb)-Poly_4_local_first_nm1(bb))/deltat-dPoly_4_dt(bb))**2&
!       +((Poly_5(bb)-Poly_5_local_first_nm1(bb))/deltat-dPoly_5_dt(bb))**2&
!       +((Poly_6(bb)-Poly_6_local_first_nm1(bb))/deltat-dPoly_6_dt(bb))**2
!     end do
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!     call  MPI_Reduce(Local_Residual, Residual, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
!     IF (IRANK.eq.0) Residual=dsqrt(Residual)/(6.d0*float((Nx+1)*(Ny+1)*(Nz+1)))
!     call MPI_Bcast(Residual, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
!     if (irank.eq.0 .and. it.eq.1) print*,'Residual and iteration:',it,Residual
!     if (.not.(Residual<1e10)) stop '***** PolySolverEuler: solution has diverged *****'
!     if (it.eq.1)Residualini=Residual
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!     Residual=Residual/Residualini
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!     if (Residual<maxErrorElastic.or.Residual .lt.1e-14) exit
!   enddo
!   iterprev_CrankNich=it
!   ! call MakeAxisUnique(Poly_1)
!   ! call MakeAxisUnique(Poly_2)
!   ! call MakeAxisUnique(Poly_3)
!   ! call MakeAxisUnique(Poly_4)
!   ! call MakeAxisUnique(Poly_5)
!   ! call MakeAxisUnique(Poly_6)
!   if (IRANK.eq.0)print*,'First Elastic Iterations converged to relative error',&
!    Residual,'in ', it, 'iterations'
!   maxvalPoly(1)=maxval(abs(Poly_1_Conv))
!   maxvalPoly(2)=maxval(abs(Poly_2_Conv))
!   maxvalPoly(3)=maxval(abs(Poly_3_Conv))
!   maxvalPoly(4)=maxval(abs(Poly_4_Conv))
!   maxvalPoly(5)=maxval(abs(Poly_5_Conv))
!   maxvalPoly(6)=maxval(abs(Poly_6_Conv))
!   maxallPoly_local=maxval(maxvalPoly)
!   call MPI_AllReduce(maxallPoly_local, maxallPoly, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD,mpierr)
! end subroutine PolySolverEulerFirst
!
!
! subroutine PolySolverCrankNichfirst(Poly_1,Poly_2,Poly_3,Poly_4,Poly_5,Poly_6)
!   use module_grid
!   use module_MPI
!   implicit none
!   include 'mpif.h'
!   real(8),dimension(1:local_length_Pres),intent(inout):: Poly_1,Poly_2,Poly_3
!   real(8),dimension(1:local_length_Pres),intent(inout):: Poly_4,Poly_5,Poly_6
!   real(8),dimension(1:local_length_Pres):: PolyRHS_1_,PolyRHS_2_,PolyRHS_3_
!   real(8),dimension(1:local_length_Pres):: PolyRHS_4_,PolyRHS_5_,PolyRHS_6_
!   real(8),dimension(1:local_length_Pres):: dPoly_1_dt,dPoly_2_dt,dPoly_3_dt
!   real(8),dimension(1:local_length_Pres):: dPoly_4_dt,dPoly_5_dt,dPoly_6_dt
!   real(8), dimension(1:6)::maxvalPoly
!   real(8) :: Residual,Residual_abs,Residual_abs_prev,Local_Residual,Residualini,maxallPoly_local!,ddtTol!,beta
!   integer :: it,bb,maxit
!   Residual=1e20
!   Residualini=1.d0
!   maxit=1000;!ddtTol=1e-8
!   Poly_1=Poly_1_local_first_nm1;Poly_2=Poly_2_local_first_nm1;Poly_3=Poly_3_local_first_nm1
!   Poly_4=Poly_4_local_first_nm1;Poly_5=Poly_5_local_first_nm1;Poly_6=Poly_6_local_first_nm1
!   call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!   PolyRHS_1_=(Stretch_Relax_local_first_1_nm1)/2.d0
!   PolyRHS_2_=(Stretch_Relax_local_first_2_nm1)/2.d0
!   PolyRHS_3_=(Stretch_Relax_local_first_3_nm1)/2.d0
!   PolyRHS_4_=(Stretch_Relax_local_first_4_nm1)/2.d0
!   PolyRHS_5_=(Stretch_Relax_local_first_5_nm1)/2.d0
!   PolyRHS_6_=(Stretch_Relax_local_first_6_nm1)/2.d0
!
!   call Poly_Stretch_Relax_First(dudx_local_Newt,dvdx_local_Newt,dwdx_local_Newt,&
!   dudy_local_Newt,dvdy_local_Newt,dwdy_local_Newt,&
!   dudz_local_Newt,dvdz_local_Newt,dwdz_local_Newt,&
!   Poly_1,Poly_2,Poly_3,&
!   Poly_4,Poly_5,Poly_6,&
!   Stretch_Relax_local_first_1,Stretch_Relax_local_first_2,Stretch_Relax_local_first_3,&
!   Stretch_Relax_local_first_4,Stretch_Relax_local_first_5,Stretch_Relax_local_first_6)
!
!   dPoly_1_dt=PolyRHS_1_+(Stretch_Relax_local_first_1)/2.d0
!   dPoly_2_dt=PolyRHS_2_+(Stretch_Relax_local_first_2)/2.d0
!   dPoly_3_dt=PolyRHS_3_+(Stretch_Relax_local_first_3)/2.d0
!   dPoly_4_dt=PolyRHS_4_+(Stretch_Relax_local_first_4)/2.d0
!   dPoly_5_dt=PolyRHS_5_+(Stretch_Relax_local_first_5)/2.d0
!   dPoly_6_dt=PolyRHS_6_+(Stretch_Relax_local_first_6)/2.d0
!   do it=1,maxit
!     Poly_1=(1.d0-beta_CrankNich)*Poly_1+beta_CrankNich*(Poly_1_local_first_nm1+dPoly_1_dt*deltat)
!     Poly_2=(1.d0-beta_CrankNich)*Poly_2+beta_CrankNich*(Poly_2_local_first_nm1+dPoly_2_dt*deltat)
!     Poly_3=(1.d0-beta_CrankNich)*Poly_3+beta_CrankNich*(Poly_3_local_first_nm1+dPoly_3_dt*deltat)
!     Poly_4=(1.d0-beta_CrankNich)*Poly_4+beta_CrankNich*(Poly_4_local_first_nm1+dPoly_4_dt*deltat)
!     Poly_5=(1.d0-beta_CrankNich)*Poly_5+beta_CrankNich*(Poly_5_local_first_nm1+dPoly_5_dt*deltat)
!     Poly_6=(1.d0-beta_CrankNich)*Poly_6+beta_CrankNich*(Poly_6_local_first_nm1+dPoly_6_dt*deltat)
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!     call Poly_Stretch_Relax_First(dudx_local_Newt,dvdx_local_Newt,dwdx_local_Newt,&
!     dudy_local_Newt,dvdy_local_Newt,dwdy_local_Newt,&
!     dudz_local_Newt,dvdz_local_Newt,dwdz_local_Newt,&
!     Poly_1,Poly_2,Poly_3,&
!     Poly_4,Poly_5,Poly_6,&
!     Stretch_Relax_local_first_1,Stretch_Relax_local_first_2,Stretch_Relax_local_first_3,&
!     Stretch_Relax_local_first_4,Stretch_Relax_local_first_5,Stretch_Relax_local_first_6)
!
!     dPoly_1_dt=PolyRHS_1_+(Stretch_Relax_local_first_1)/2.d0
!     dPoly_2_dt=PolyRHS_2_+(Stretch_Relax_local_first_2)/2.d0
!     dPoly_3_dt=PolyRHS_3_+(Stretch_Relax_local_first_3)/2.d0
!     dPoly_4_dt=PolyRHS_4_+(Stretch_Relax_local_first_4)/2.d0
!     dPoly_5_dt=PolyRHS_5_+(Stretch_Relax_local_first_5)/2.d0
!     dPoly_6_dt=PolyRHS_6_+(Stretch_Relax_local_first_6)/2.d0
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!     Local_Residual=0.d0;
!     do bb=1,local_length_pres
!       Local_Residual=Local_Residual&
!       +((Poly_1(bb)-Poly_1_local_first_nm1(bb))/deltat-dPoly_1_dt(bb))**2&
!       +((Poly_2(bb)-Poly_2_local_first_nm1(bb))/deltat-dPoly_2_dt(bb))**2&
!       +((Poly_3(bb)-Poly_3_local_first_nm1(bb))/deltat-dPoly_3_dt(bb))**2&
!       +((Poly_4(bb)-Poly_4_local_first_nm1(bb))/deltat-dPoly_4_dt(bb))**2&
!       +((Poly_5(bb)-Poly_5_local_first_nm1(bb))/deltat-dPoly_5_dt(bb))**2&
!       +((Poly_6(bb)-Poly_6_local_first_nm1(bb))/deltat-dPoly_6_dt(bb))**2
!     end do
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!     Residual_abs_prev=Residual_abs
!     call  MPI_Reduce(Local_Residual, Residual_abs, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
!     IF (IRANK.eq.0) Residual_abs=dsqrt(Residual_abs)/(6.d0*float((Nx+1)*(Ny+1)*(Nz+1)))
!     call MPI_Bcast(Residual_abs, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
!     ! if (it.gt.5.and.Residual_abs.gt.Residual_abs_prev) beta_CrankNich=max(0.2d0,beta_CrankNich*0.99d0)
!     if (irank.eq.0 .and. it.eq.1) print*,'Residual and iteration:',it,Residual_abs
!     if (.not.(Residual_abs<1e10)) stop '***** PolySolverCrankNich: solution has diverged *****'
!     if (it.eq.1)  Residualini=Residual_abs
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!     Residual=Residual_abs/Residualini
!     call MPI_Barrier(MPI_COMM_WORLD,mpierr)
!     if (Residual.lt.maxErrorElastic) exit
!     if (Residual_abs .lt.maxErrorElasticAbs) exit
!   enddo
!   if (IRANK.eq.0)print*,'First Elastic Iterations converged to relative error', &
!   Residual, 'and absolute error ',Residual_abs,&
!   'in ', it, 'iterations',', previous iteration number', iterprev_CrankNich,'beta_CrankNich',beta_CrankNich
!   if (it.gt.5+iterprev_CrankNich) then
!     if (IRANK.eq.0) print*,'beta_CrankNich changed from ',beta_CrankNich,' to ', max(0.2d0,beta_CrankNich*0.95d0)
!     beta_CrankNich=max(0.2d0,beta_CrankNich*0.95d0)
!     iterprev_CrankNich=it
!   endif
!   if (iTimeStep.eq.2) iterprev_CrankNich=it
!   call MakeAxisUnique(Poly_1)
!   call MakeAxisUnique(Poly_2)
!   call MakeAxisUnique(Poly_3)
!   call MakeAxisUnique(Poly_4)
!   call MakeAxisUnique(Poly_5)
!   call MakeAxisUnique(Poly_6)
! end subroutine PolySolverCrankNichfirst

subroutine PolySolverEuler_Linear(c_Poly_1_,c_Poly_2_,c_Poly_3_,c_Poly_4_,c_Poly_5_,c_Poly_6_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_Elast_lin),intent(inout):: c_Poly_1_,c_Poly_2_,c_Poly_3_
  real(8),dimension(1:local_length_Elast_lin),intent(inout):: c_Poly_4_,c_Poly_5_,c_Poly_6_
  real(8),dimension(1:local_length_Elast_lin):: dPoly_1_dt,dPoly_2_dt,dPoly_3_dt
  real(8),dimension(1:local_length_Elast_lin):: dPoly_4_dt,dPoly_5_dt,dPoly_6_dt
  real(8) :: Residual,Local_Residual,Residualini!,beta
  integer :: it,bb,maxit
  Residual=10.d0**20.d0
  maxit=1000
  c_Poly_1_=c_Poly_1_lin_local_nm1;c_Poly_2_=c_Poly_2_lin_local_nm1;
  c_Poly_3_=c_Poly_3_lin_local_nm1;c_Poly_4_=c_Poly_4_lin_local_nm1;
  c_Poly_5_=c_Poly_5_lin_local_nm1;c_Poly_6_=c_Poly_6_lin_local_nm1;
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call ConvectionLocalEvalIndivLin(c_Poly_1_,c_Poly_1_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_2_,c_Poly_2_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_3_,c_Poly_3_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_4_,c_Poly_4_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_5_,c_Poly_5_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_6_,c_Poly_6_Conv)
  call Poly_Stretch_Relax_linear(dudx_pert_local,dvdx_pert_local,dwdx_pert_local,&
  dudy_pert_local,dvdy_pert_local,dwdy_pert_local,&
  dudz_pert_local,dvdz_pert_local,dwdz_pert_local,&
  c_Poly_1_,c_Poly_2_,c_Poly_3_,c_Poly_4_,c_Poly_5_,c_Poly_6_,&
  PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU,&
  Stretch_Relax_local_lin_1,Stretch_Relax_local_lin_2,Stretch_Relax_local_lin_3,&
  Stretch_Relax_local_lin_4,Stretch_Relax_local_lin_5,Stretch_Relax_local_lin_6)
  dPoly_1_dt=(Stretch_Relax_local_lin_1-c_Poly_1_Conv)
  dPoly_2_dt=(Stretch_Relax_local_lin_2-c_Poly_2_Conv)
  dPoly_3_dt=(Stretch_Relax_local_lin_3-c_Poly_3_Conv)
  dPoly_4_dt=(Stretch_Relax_local_lin_4-c_Poly_4_Conv)
  dPoly_5_dt=(Stretch_Relax_local_lin_5-c_Poly_5_Conv)
  dPoly_6_dt=(Stretch_Relax_local_lin_6-c_Poly_6_Conv)
  Residualini=1.d0
  do it=1,maxit
    c_Poly_1_=(1.d0-beta_Euler_L)*c_Poly_1_+beta_Euler_L*(c_Poly_1_lin_local_nm1+&
    (dPoly_1_dt)*deltat)
    c_Poly_2_=(1.d0-beta_Euler_L)*c_Poly_2_+beta_Euler_L*(c_Poly_2_lin_local_nm1+&
    (dPoly_2_dt)*deltat)
    c_Poly_3_=(1.d0-beta_Euler_L)*c_Poly_3_+beta_Euler_L*(c_Poly_3_lin_local_nm1+&
    (dPoly_3_dt)*deltat)
    c_Poly_4_=(1.d0-beta_Euler_L)*c_Poly_4_+beta_Euler_L*(c_Poly_4_lin_local_nm1+&
    (dPoly_4_dt)*deltat)
    c_Poly_5_=(1.d0-beta_Euler_L)*c_Poly_5_+beta_Euler_L*(c_Poly_5_lin_local_nm1+&
    (dPoly_5_dt)*deltat)
    c_Poly_6_=(1.d0-beta_Euler_L)*c_Poly_6_+beta_Euler_L*(c_Poly_6_lin_local_nm1+&
    (dPoly_6_dt)*deltat)
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call ConvectionLocalEvalIndivLin(c_Poly_1_,c_Poly_1_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_2_,c_Poly_2_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_3_,c_Poly_3_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_4_,c_Poly_4_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_5_,c_Poly_5_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_6_,c_Poly_6_Conv)
    call Poly_Stretch_Relax_linear(dudx_pert_local,dvdx_pert_local,dwdx_pert_local,&
    dudy_pert_local,dvdy_pert_local,dwdy_pert_local,&
    dudz_pert_local,dvdz_pert_local,dwdz_pert_local,&
    c_Poly_1_,c_Poly_2_,c_Poly_3_,c_Poly_4_,c_Poly_5_,c_Poly_6_,&
    PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU,&
    Stretch_Relax_local_lin_1,Stretch_Relax_local_lin_2,Stretch_Relax_local_lin_3,&
    Stretch_Relax_local_lin_4,Stretch_Relax_local_lin_5,Stretch_Relax_local_lin_6)
    dPoly_1_dt=(Stretch_Relax_local_lin_1-c_Poly_1_Conv)
    dPoly_2_dt=(Stretch_Relax_local_lin_2-c_Poly_2_Conv)
    dPoly_3_dt=(Stretch_Relax_local_lin_3-c_Poly_3_Conv)
    dPoly_4_dt=(Stretch_Relax_local_lin_4-c_Poly_4_Conv)
    dPoly_5_dt=(Stretch_Relax_local_lin_5-c_Poly_5_Conv)
    dPoly_6_dt=(Stretch_Relax_local_lin_6-c_Poly_6_Conv)
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    Local_Residual=0.d0;
    do bb=1,local_length_Elast_lin
      Local_Residual=Local_Residual&
      +((c_Poly_1_(bb))/deltat-dPoly_1_dt(bb))**2&
      +((c_Poly_2_(bb))/deltat-dPoly_2_dt(bb))**2&
      +((c_Poly_3_(bb))/deltat-dPoly_3_dt(bb))**2&
      +((c_Poly_4_(bb))/deltat-dPoly_4_dt(bb))**2&
      +((c_Poly_5_(bb))/deltat-dPoly_5_dt(bb))**2&
      +((c_Poly_6_(bb))/deltat-dPoly_6_dt(bb))**2
    end do
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call  MPI_Reduce(Local_Residual, Residual, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
    IF (IRANK.eq.0) Residual=dsqrt(Residual)/(6.d0*float((Nx+1)*(Ny+1)*(Nz+1)))
    call MPI_Bcast(Residual, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
    if (.not.(Residual<1e10)) stop '***** PolySolverEuler_Linear: solution has diverged *****'
    if (it.eq.1)Residualini=Residual
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    Residual=Residual/Residualini
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    if (Residual<maxErrorElastic.or.Residual .lt.1e-14) exit
  enddo
  iterprev_CrankNich_L=it
  call MakeAxisUniqueLinear(c_Poly_1_)
  call MakeAxisUniqueLinear(c_Poly_2_)
  call MakeAxisUniqueLinear(c_Poly_3_)
  call MakeAxisUniqueLinear(c_Poly_4_)
  call MakeAxisUniqueLinear(c_Poly_5_)
  call MakeAxisUniqueLinear(c_Poly_6_)
  if (IRANK.eq.0)print*,'Linear Elastic Iterations converged to relative error', Residual,'in ', it, 'iterations'
end subroutine PolySolverEuler_Linear

subroutine PolySolverCrankNich_Linear(c_Poly_1_,c_Poly_2_,c_Poly_3_,&
  c_Poly_4_,c_Poly_5_,c_Poly_6_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_Elast_lin),intent(inout):: c_Poly_1_,c_Poly_2_,c_Poly_3_
  real(8),dimension(1:local_length_Elast_lin),intent(inout):: c_Poly_4_,c_Poly_5_,c_Poly_6_
  real(8),dimension(1:local_length_Elast_lin):: PolyRHS_lin_1,PolyRHS_lin_2,PolyRHS_lin_3
  real(8),dimension(1:local_length_Elast_lin):: PolyRHS_lin_4,PolyRHS_lin_5,PolyRHS_lin_6
  real(8),dimension(1:local_length_Elast_lin):: dPoly_1_dt,dPoly_2_dt,dPoly_3_dt
  real(8),dimension(1:local_length_Elast_lin):: dPoly_4_dt,dPoly_5_dt,dPoly_6_dt
  real(8) :: Residual,Residual_abs,Local_Residual,Residualini!,beta
  integer :: it,bb,maxit
  c_Poly_1_=c_Poly_1_lin_local_nm1;c_Poly_2_=c_Poly_2_lin_local_nm1;
  c_Poly_3_=c_Poly_3_lin_local_nm1;c_Poly_4_=c_Poly_4_lin_local_nm1;
  c_Poly_5_=c_Poly_5_lin_local_nm1;c_Poly_6_=c_Poly_6_lin_local_nm1;
  maxit=1000
  PolyRHS_lin_1=(Stretch_Relax_local_lin_1_nm1-c_Poly_1_Conv_nm1)/2.d0!+c_Poly_1_lin_local_nm1
  PolyRHS_lin_2=(Stretch_Relax_local_lin_2_nm1-c_Poly_2_Conv_nm1)/2.d0!+c_Poly_2_lin_local_nm1
  PolyRHS_lin_3=(Stretch_Relax_local_lin_3_nm1-c_Poly_3_Conv_nm1)/2.d0!+c_Poly_3_lin_local_nm1
  PolyRHS_lin_4=(Stretch_Relax_local_lin_4_nm1-c_Poly_4_Conv_nm1)/2.d0!+c_Poly_4_lin_local_nm1
  PolyRHS_lin_5=(Stretch_Relax_local_lin_5_nm1-c_Poly_5_Conv_nm1)/2.d0!+c_Poly_5_lin_local_nm1
  PolyRHS_lin_6=(Stretch_Relax_local_lin_6_nm1-c_Poly_6_Conv_nm1)/2.d0!+c_Poly_6_lin_local_nm1
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call ConvectionLocalEvalIndivLin(c_Poly_1_,c_Poly_1_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_2_,c_Poly_2_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_3_,c_Poly_3_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_4_,c_Poly_4_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_5_,c_Poly_5_Conv)
  call ConvectionLocalEvalIndivLin(c_Poly_6_,c_Poly_6_Conv)
  call Poly_Stretch_Relax_linear(dudx_pert_local,dvdx_pert_local,dwdx_pert_local,&
  dudy_pert_local,dvdy_pert_local,dwdy_pert_local,&
  dudz_pert_local,dvdz_pert_local,dwdz_pert_local,&
  c_Poly_1_,c_Poly_2_,c_Poly_3_,c_Poly_4_,c_Poly_5_,c_Poly_6_,&
  PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU,&
  Stretch_Relax_local_lin_1,Stretch_Relax_local_lin_2,Stretch_Relax_local_lin_3,&
  Stretch_Relax_local_lin_4,Stretch_Relax_local_lin_5,Stretch_Relax_local_lin_6)
  dPoly_1_dt=PolyRHS_lin_1+(Stretch_Relax_local_lin_1-c_Poly_1_Conv)/2.d0
  dPoly_2_dt=PolyRHS_lin_2+(Stretch_Relax_local_lin_2-c_Poly_2_Conv)/2.d0
  dPoly_3_dt=PolyRHS_lin_3+(Stretch_Relax_local_lin_3-c_Poly_3_Conv)/2.d0
  dPoly_4_dt=PolyRHS_lin_4+(Stretch_Relax_local_lin_4-c_Poly_4_Conv)/2.d0
  dPoly_5_dt=PolyRHS_lin_5+(Stretch_Relax_local_lin_5-c_Poly_5_Conv)/2.d0
  dPoly_6_dt=PolyRHS_lin_6+(Stretch_Relax_local_lin_6-c_Poly_6_Conv)/2.d0
  Residualini=1.d0
  do it=1,maxit
    c_Poly_1_=(1.d0-beta_CrankNich_L)*c_Poly_1_+&
    beta_CrankNich_L*(c_Poly_1_lin_local_nm1+(dPoly_1_dt)*deltat)
    c_Poly_2_=(1.d0-beta_CrankNich_L)*c_Poly_2_+&
    beta_CrankNich_L*(c_Poly_2_lin_local_nm1+(dPoly_2_dt)*deltat)
    c_Poly_3_=(1.d0-beta_CrankNich_L)*c_Poly_3_+&
    beta_CrankNich_L*(c_Poly_3_lin_local_nm1+(dPoly_3_dt)*deltat)
    c_Poly_4_=(1.d0-beta_CrankNich_L)*c_Poly_4_+&
    beta_CrankNich_L*(c_Poly_4_lin_local_nm1+(dPoly_4_dt)*deltat)
    c_Poly_5_=(1.d0-beta_CrankNich_L)*c_Poly_5_+&
    beta_CrankNich_L*(c_Poly_5_lin_local_nm1+(dPoly_5_dt)*deltat)
    c_Poly_6_=(1.d0-beta_CrankNich_L)*c_Poly_6_+&
    beta_CrankNich_L*(c_Poly_6_lin_local_nm1+(dPoly_6_dt)*deltat)
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call ConvectionLocalEvalIndivLin(c_Poly_1_,c_Poly_1_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_2_,c_Poly_2_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_3_,c_Poly_3_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_4_,c_Poly_4_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_5_,c_Poly_5_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_6_,c_Poly_6_Conv)
    call Poly_Stretch_Relax_linear(dudx_pert_local,dvdx_pert_local,dwdx_pert_local,&
    dudy_pert_local,dvdy_pert_local,dwdy_pert_local,&
    dudz_pert_local,dvdz_pert_local,dwdz_pert_local,&
    c_Poly_1_,c_Poly_2_,c_Poly_3_,c_Poly_4_,c_Poly_5_,c_Poly_6_,&
    PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU,&
    Stretch_Relax_local_lin_1,Stretch_Relax_local_lin_2,Stretch_Relax_local_lin_3,&
    Stretch_Relax_local_lin_4,Stretch_Relax_local_lin_5,Stretch_Relax_local_lin_6)
    dPoly_1_dt=PolyRHS_lin_1+(Stretch_Relax_local_lin_1-c_Poly_1_Conv)/2.d0
    dPoly_2_dt=PolyRHS_lin_2+(Stretch_Relax_local_lin_2-c_Poly_2_Conv)/2.d0
    dPoly_3_dt=PolyRHS_lin_3+(Stretch_Relax_local_lin_3-c_Poly_3_Conv)/2.d0
    dPoly_4_dt=PolyRHS_lin_4+(Stretch_Relax_local_lin_4-c_Poly_4_Conv)/2.d0
    dPoly_5_dt=PolyRHS_lin_5+(Stretch_Relax_local_lin_5-c_Poly_5_Conv)/2.d0
    dPoly_6_dt=PolyRHS_lin_6+(Stretch_Relax_local_lin_6-c_Poly_6_Conv)/2.d0
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    Local_Residual=0.d0;
    do bb=1,local_length_Elast_lin
      Local_Residual=Local_Residual&
      +((c_Poly_1_(bb)-c_Poly_1_lin_local_nm1(bb))/deltat-dPoly_1_dt(bb))**2&
      +((c_Poly_2_(bb)-c_Poly_2_lin_local_nm1(bb))/deltat-dPoly_2_dt(bb))**2&
      +((c_Poly_3_(bb)-c_Poly_3_lin_local_nm1(bb))/deltat-dPoly_3_dt(bb))**2&
      +((c_Poly_4_(bb)-c_Poly_4_lin_local_nm1(bb))/deltat-dPoly_4_dt(bb))**2&
      +((c_Poly_5_(bb)-c_Poly_5_lin_local_nm1(bb))/deltat-dPoly_5_dt(bb))**2&
      +((c_Poly_6_(bb)-c_Poly_6_lin_local_nm1(bb))/deltat-dPoly_6_dt(bb))**2
    end do
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call  MPI_Reduce(Local_Residual, Residual_abs, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
    IF (IRANK.eq.0) Residual_abs=dsqrt(Residual_abs)/(6.d0*float((Nx+1)*(Ny+1)*(Nz+1)))
    call MPI_Bcast(Residual_abs, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
    if (.not.(Residual_abs<1e10)) stop '***** PolySolverCrankNich_Linear: solution has diverged *****'
    if (it.eq.1)Residualini=Residual_abs
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    Residual=Residual_abs/Residualini
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    if (Residual.lt.maxErrorElastic) exit
    if (Residual_abs .lt.maxErrorElasticAbs) exit
  enddo
  call MakeAxisUniqueLinear(c_Poly_1_)
  call MakeAxisUniqueLinear(c_Poly_2_)
  call MakeAxisUniqueLinear(c_Poly_3_)
  call MakeAxisUniqueLinear(c_Poly_4_)
  call MakeAxisUniqueLinear(c_Poly_5_)
  call MakeAxisUniqueLinear(c_Poly_6_)
  if (IRANK.eq.0)print*,'Linear Elastic Iterations converged to relative error', Residual, 'and absolute error ',Residual_abs,&
  'in ', it, 'iterations, previous iteration number', iterprev_CrankNich_L
  if (it.gt.5+iterprev_CrankNich_L) then
    if (IRANK.eq.0) print*,'beta_CrankNich_L changed from ',beta_CrankNich_L,' to ', max(0.2,beta_CrankNich_L*0.95d0)
    beta_CrankNich_L=max(0.2,beta_CrankNich_L*0.95d0)
    iterprev_CrankNich_L=it
  endif
  if (iTimeStep.eq.2)iterprev_CrankNich_L=it
end subroutine PolySolverCrankNich_Linear
