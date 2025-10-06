!========================================= Reading Parameters ===================================
subroutine ReadParameters
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: in, ierr
  real*8 Vol_Sphd,pi,densitydiff

  namelist /parameters/ Start_for_first_time,& ! Is it a restart or a new run
  NProcX,NProcY,NProcZ,ASratio,RadOuter,& ! Distribution of processors and extent of computational domain
  Nx,Ny,Nz,Ng,Ng2,xform,yform, Nxinternalmax,Nxinternalmin,& ! Grid sizes
  deltat,EndTime,CFL,mindeltat,slowlystart,& ! Time discretization 1/2
  InitialTransientstart,InitialTransientend,adaptivetimestep,MaxStep,& ! Time discretization 2/2
  densityfluid, densityparticle,mu2,& ! Newtonian solvent viscosity, and, fluid & particle density
  De,Bi,PolymerL,polyConcDricWt,polyConcNeumWt,polyConcSurfDric,polyConcSurfGrad,alphaGeisekus,& ! Viscoelastic properties 1/2
  Peclet_polymer_c,&
  Oldroyd,feneP,feneCR,Geisekus,EVP,& ! Viscoelastic properties 2/2
  viscsolve,rheology,partdynamics,extensionalRheology,generalRheology,PISTRegionsCalculations,&! What would the simulation do
  finitedifferenceForSing,& ! What would the simulation do
  Startflowdirection,EULthtdeg,EULphideg,EULpsideg,& ! Starting orientation
  tamesmallomega,fixrotation,fixtranslation,forceFree,torqueFree,& ! Constraints on particle motion 1/2
  rotateatprescribed,moveatprescribed,& ! Constraints on particle motion 2/2
  OmegaX_Imposed,OmegaY_Imposed,OmegaZ_Imposed,& ! Imposed particle angular velocity
  Uparticle_Imposed,Vparticle_Imposed,Wparticle_Imposed,& ! Imposed particle translational velocity
  U_far_Imposed,V_far_Imposed,W_far_Imposed,& ! Imposed far field uniform velocity
  Fardudx,Fardudy,Fardudz,Fardvdx,Fardvdy,Fardvdz,Fardwdx,Fardwdy,Fardwdz,& ! Imposed far field velocity gradients
  LagOrderLapX,LagOrderLapY,LagOrderLapZ,& ! Laplacian operator: spatial discretization order
  LagOrderv2PX,LagOrderv2PY,LagOrderv2PZ,& ! vel to pressure grid differential or interpolation: spatial discretization order
  LagOrderP2VX,LagOrderP2VY,LagOrderP2VZ,& ! pressure to vel grid differential or interpolation: spatial discretization order
  LagOrderE2VX,LagOrderE2VY,LagOrderE2VZ,& ! elsatic to vel grid differential or interpolation: spatial discretization order
  LagOrderElastX1,LagOrderElastY1,LagOrderElastZ1,& ! elastic convection terms: spatial discretization order
  gravity_Imposed,gx,gy,gz,& ! Imposed gravity vector
  Ext_force_Imposed,Ext_force_x,Ext_force_y,Ext_force_z,& ! Imposed external force vector, other than gravity
  Ext_Torque_Imposed,Ext_Torque_x,Ext_Torque_y,Ext_Torque_z,&! Imposed external torque vector
  tolDAGMG,tolGMRES,tolDAGMGElastic,maxErrorElastic, maxErrorElasticAbs,& ! Tolerance related to different iterative algorithms
  iprintDAGMG,iterdagmg,kiterationMax,& ! AGMG parameters and no of inner iterations
  beta_CrankNich_0U,beta_CrankNich,beta_CrankNich_L,& ! Learning rate of weighted Jacobi algorithm for solving polymer constitutive equations
  out_path,checkpointFreq,outputVTSfrequency,& ! Where to store the data and How much to checkpoint and vts output
  outputvtsfile,outputpressurevts,outputvelocityvts,outputlocalDevts,& ! What to output 1/2
  outputpolystretchvts,outputviscousstressvts,outputpolymerstressvts ! What to output 2/2
  in=1

  open(unit=in, file='input', status='old', action='read', iostat=ierr)
  if (ierr .ne. 0) stop 'ReadParameters: error opening input file'
  read(UNIT=in,NML=parameters)
  close(in)

  if (IRANK.eq.0)  call system('mkdir            '//trim(out_path))
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  open(501, file=trim(out_path)//'/output.txt', action='write', iostat=ierr)
  if (ierr .ne. 0) stop 'ReadParameters: error openning output file'
  write(501,NML=parameters)
  close(501)

  WRITE(out_path_ParaView,'(2A,I5.5)') trim(out_path),'/ParaView'
  WRITE(out_path_checkpoint,'(2A,I5.5)') trim(out_path),'/Checkpoint'

  if (IRANK.eq.0)  call system('mkdir            '//trim(adjustl(out_path_ParaView)))
  if (IRANK.eq.0)  call system('mkdir            '//trim(adjustl(out_path_checkpoint)))
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  open(501, file=trim(out_path_ParaView)//'/outputPara.txt', action='write', iostat=ierr)
  if (ierr .ne. 0) stop 'ReadParameters: error opening output file in ParaView'
  write(501,NML=parameters)
  close(501)

  open(501, file=trim(out_path_checkpoint)//'/outputCheck.txt', action='write', iostat=ierr)
  if (ierr .ne. 0) stop 'ReadParameters: error opening output file in ParaView'
  write(501,NML=parameters)
  close(501)

  pi=datan(1.d0)*4.d0!3.1415926535897932384626433832795
  densitydiff=densityparticle-densityfluid
  if (forceFree.eq.1) then
    fixtranslation=0 ! Cant fix translation if forceFree required
    moveatprescribed=0
    Uparticle_Imposed=0.d0;Vparticle_Imposed=0.d0;Wparticle_Imposed=0.d0
  endif
  if (torqueFree.eq.1) then
    fixrotation=0 ! Cant fix rotation if torqueFree required
    rotateatprescribed=0
    OmegaX_Imposed=0.d0;OmegaY_Imposed=0.d0;OmegaZ_Imposed=0.d0
  endif

  if (fixrotation.eq.1) then
  OmegaX_Imposed=0.d0;OmegaY_Imposed=0.d0;OmegaZ_Imposed=0.d0
  endif
  if (fixtranslation.eq.1) then
  Uparticle_Imposed=0.d0;Vparticle_Imposed=0.d0;Wparticle_Imposed=0.d0
  endif

  Vol_Sphd=4.d0*pi/3.d0*Asratio
  grav_space_X=0.d0;grav_space_Y=0.d0;grav_space_Z=0.d0;
  if (abs(gravity_Imposed).gt.1e-05) then
  grav_space_X=gravity_Imposed*dsqrt(gx**2/(gx**2+gy**2+gz**2))*densitydiff*Vol_Sphd
  grav_space_Y=gravity_Imposed*dsqrt(gy**2/(gx**2+gy**2+gz**2))*densitydiff*Vol_Sphd
  grav_space_Z=gravity_Imposed*dsqrt(gz**2/(gx**2+gy**2+gz**2))*densitydiff*Vol_Sphd
  endif

  Ext_force_space_X=0.d0;Ext_force_space_Y=0.d0;Ext_force_space_Z=0.d0;
  if (abs(Ext_force_Imposed).gt.1e-05) then
  Ext_force_space_X=Ext_force_Imposed*dsqrt(Ext_force_x**2/(Ext_force_x**2+Ext_force_y**2+Ext_force_z**2))
  Ext_force_space_Y=Ext_force_Imposed*dsqrt(Ext_force_y**2/(Ext_force_x**2+Ext_force_y**2+Ext_force_z**2))
  Ext_force_space_Z=Ext_force_Imposed*dsqrt(Ext_force_z**2/(Ext_force_x**2+Ext_force_y**2+Ext_force_z**2))
  endif

  Ext_torque_space_X=0.d0;Ext_torque_space_Y=0.d0;Ext_torque_space_Z=0.d0;
  if (abs(Ext_Torque_Imposed).gt.1e-05) then
  Ext_torque_space_X=Ext_Torque_Imposed*dsqrt(Ext_Torque_x**2/(Ext_Torque_x**2+Ext_Torque_y**2+Ext_Torque_z**2))
  Ext_torque_space_Y=Ext_Torque_Imposed*dsqrt(Ext_Torque_y**2/(Ext_Torque_x**2+Ext_Torque_y**2+Ext_Torque_z**2))
  Ext_torque_space_Z=Ext_Torque_Imposed*dsqrt(Ext_Torque_z**2/(Ext_Torque_x**2+Ext_Torque_y**2+Ext_Torque_z**2))
  endif

end subroutine ReadParameters

!=================================================================================================
! 1. Change the euler angles to quaternions
! 2. Obtain the rotation matrix
! 3. Obtain the prescribed initial translation and angluar velocity in body fixed frame
!=================================================================================================
subroutine InitialParticleOrientation
  use module_grid
  implicit none
  real(8) :: EULtht,EULphi,EULpsi
  real*8 pi
  pi=datan(1.d0)*4.d0!3.1415926535897932384626433832795
  ! Convert Euler angles to degrees and get Quaternions
  EULtht=EULthtdeg*pi/180.d0
  EULphi=EULphideg*pi/180.d0
  EULpsi=EULpsideg*pi/180.d0
  if (Startflowdirection.eq.1) then
    ! CHange to flow direction
    EULtht=datan(dtan(EULtht)*Asratio)
    EULphi=pi/2.d0
    EULpsi=0.d0
  endif
  ! Initial Values
  quaternion1=dsin(EULtht/2.d0)*dcos((EULphi-EULpsi)/2.d0)
  quaternion2=dsin(EULtht/2.d0)*dsin((EULphi-EULpsi)/2.d0)
  quaternion3=dcos(EULtht/2.d0)*dsin((EULphi+EULpsi)/2.d0)
  quaternion4=dcos(EULtht/2.d0)*dcos((EULphi+EULpsi)/2.d0)
  !  print*,'Current quaternions:',quaternion1,quaternion2,quaternion3,quaternion4
  call RotationMatrix
  ! Put the input data in body fixed coordinates
end subroutine InitialParticleOrientation

subroutine CreateVolumeGrid
  use module_grid
  use module_MPI
  implicit none
  integer :: i1,i2,i3,i1_local,i2_local,i3_local,bbLocal

  do i1=min_index_Nx_vel,max_index_Nx_vel!2,Nx-1
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bbLocal=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
        xcartbody1(bbLocal)=focus*dsinh(xh(i1)) *dsin(yh(i2))*dcos(zh(i3))
        ycartbody1(bbLocal)=focus*dsinh(xh(i1)) *dsin(yh(i2))*dsin(zh(i3))
        zcartbody1(bbLocal)=focus*dcosh(xh(i1)) *dcos(yh(i2))
      enddo;
    enddo;
  enddo

  do i1=min_index_Nx_pres,max_index_Nx_pres!2,Nx-1
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bbLocal=i2_local+(i3_local-1)*(NylocPres)+(i1_local-1)*(NylocPres)*(NzlocPres)
        xcartbody1_Pgrid(bbLocal)=focus*dsinh(x(i1)) *dsin(y(i2))*dcos(z(i3))
        ycartbody1_Pgrid(bbLocal)=focus*dsinh(x(i1)) *dsin(y(i2))*dsin(z(i3))
        zcartbody1_Pgrid(bbLocal)=focus*dcosh(x(i1)) *dcos(y(i2))
      enddo;
    enddo;
  enddo

  if (inx.eq.1) then
    do i1=1,Nxinternal+1
      do i3=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres);
        i3_local=i3-min_index_Nz_pres+1
        do i2=min_index_Ny_pres,max_index_Ny_pres;
          i2_local=i2-min_index_Ny_pres+1
          bbLocal=i2_local+(i3_local-1)*(NylocPres)+(i1-1)*(NylocPres)*(NzlocPres)
          xcartbody1_internal(bbLocal)=focus*dsinh(xall(i1)) *dsin(y(i2))*dcos(z(i3))
          ycartbody1_internal(bbLocal)=focus*dsinh(xall(i1)) *dsin(y(i2))*dsin(z(i3))
          zcartbody1_internal(bbLocal)=focus*dcosh(xall(i1)) *dcos(y(i2))
        enddo;
      enddo;
    enddo
  endif

  do i1=min_index_Nx_vel,max_index_Nx_vel!2,Nx-1
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bbLocal=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
        xh_3d(bbLocal)=xh(i1)
        yh_3d(bbLocal)=yh(i2)
        zh_3d(bbLocal)=zh(i3)
      enddo;
    enddo;
  enddo

  do i1=min_index_Nx_pres,max_index_Nx_pres!2,Nx-1
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bbLocal=i2_local+(i3_local-1)*(NylocPres)+(i1_local-1)*(NylocPres)*(NzlocPres)
        x_3d(bbLocal)=x(i1)
        y_3d(bbLocal)=y(i2)
        z_3d(bbLocal)=z(i3)
      enddo;
    enddo;
  enddo

end subroutine CreateVolumeGrid

subroutine InitializeElasticity
  use module_MPI
  use module_grid
  implicit none
  mindeltatread=mindeltat;mindeltat=0.d0
  Poly_1_local=0.d0;Poly_2_local=0.d0;Poly_3_local=0.d0;
  Poly_4_local=0.d0;Poly_5_local=0.d0;Poly_6_local=0.d0;
  Poly_1_local_nm1=0.d0;Poly_2_local_nm1=0.d0;Poly_3_local_nm1=0.d0;
  Poly_4_local_nm1=0.d0;Poly_5_local_nm1=0.d0;Poly_6_local_nm1=0.d0;
  ElastStressTrace=0.d0
  ! Poly_1_local_first=0.d0;Poly_2_local_first=0.d0;Poly_3_local_first=0.d0;
  ! Poly_4_local_first=0.d0;Poly_5_local_first=0.d0;Poly_6_local_first=0.d0;
  ! Poly_1_local_first_nm1=0.d0;Poly_2_local_first_nm1=0.d0;Poly_3_local_first_nm1=0.d0;
  ! Poly_4_local_first_nm1=0.d0;Poly_5_local_first_nm1=0.d0;Poly_6_local_first_nm1=0.d0;
  if (rheology.eq.1) then
  c_Poly_1_lin_local=0.d0;c_Poly_2_lin_local=0.d0 ;c_Poly_3_lin_local=0.d0
  c_Poly_4_lin_local=0.d0;c_Poly_5_lin_local=0.d0 ;c_Poly_6_lin_local=0.d0
  endif
  DivElastULocal=0.d0;DivElastVLocal=0.d0;DivElastWLocal=0.d0
  bPoly=1.d0/(1.d0-3.d0/PolymerL**2)
  ffeneP_local=bPoly

  PsiPoly_1_OU=0.d0;PsiPoly_2_OU=0.d0;PsiPoly_3_OU=0.d0;
  PsiPoly_4_OU=0.d0;PsiPoly_5_OU=0.d0;PsiPoly_6_OU=0.d0;
  PsiPoly_1_OU_nm1=0.d0;PsiPoly_2_OU_nm1=0.d0;PsiPoly_3_OU_nm1=0.d0;
  PsiPoly_4_OU_nm1=0.d0;PsiPoly_5_OU_nm1=0.d0;PsiPoly_6_OU_nm1=0.d0;
  Stretch_and_Relax_1_OU=0.d0;Stretch_and_Relax_2_OU=0.d0;Stretch_and_Relax_3_OU=0.d0;
  Stretch_and_Relax_4_OU=0.d0;Stretch_and_Relax_5_OU=0.d0;Stretch_and_Relax_6_OU=0.d0;
  Stretch_and_Relax_1_OU_nm1=0.d0;Stretch_and_Relax_2_OU_nm1=0.d0;Stretch_and_Relax_3_OU_nm1=0.d0;
  Stretch_and_Relax_4_OU_nm1=0.d0;Stretch_and_Relax_5_OU_nm1=0.d0;Stretch_and_Relax_6_OU_nm1=0.d0;

  PsiPoly_1_OU_Space=0.d0;PsiPoly_2_OU_Space=0.d0;PsiPoly_3_OU_Space=0.d0;
  PsiPoly_4_OU_Space=0.d0;PsiPoly_5_OU_Space=0.d0;PsiPoly_6_OU_Space=0.d0;
  PsiPoly_1_OU_Space_nm1=0.d0;PsiPoly_2_OU_Space_nm1=0.d0;PsiPoly_3_OU_Space_nm1=0.d0;
  PsiPoly_4_OU_Space_nm1=0.d0;PsiPoly_5_OU_Space_nm1=0.d0;PsiPoly_6_OU_Space_nm1=0.d0;
  Stretch_and_Relax_1_OU_Space=0.d0;Stretch_and_Relax_2_OU_Space=0.d0;Stretch_and_Relax_3_OU_Space=0.d0;
  Stretch_and_Relax_4_OU_Space=0.d0;Stretch_and_Relax_5_OU_Space=0.d0;Stretch_and_Relax_6_OU_Space=0.d0;
  Stretch_and_Relax_1_OU_Space_nm1=0.d0;Stretch_and_Relax_2_OU_Space_nm1=0.d0;
  Stretch_and_Relax_3_OU_Space_nm1=0.d0;Stretch_and_Relax_4_OU_Space_nm1=0.d0;
  Stretch_and_Relax_5_OU_Space_nm1=0.d0;Stretch_and_Relax_6_OU_Space_nm1=0.d0;

  beta_Euler_0U=beta_CrankNich_0U;
  beta_Euler=beta_CrankNich;
  beta_Euler_L=beta_CrankNich_L;
  iterprev_CrankNich_0U=900;
  iterprev_CrankNich=900;
  iterprev_CrankNich_L=900;

  NetNNTorX=0.d0;NetNNTorY=0.d0;NetNNTorZ=0.d0;
  NetNNTorX_body=0.d0;NetNNTorY_body=0.d0;NetNNTorZ_body=0.d0;
  NetNNForX_body=0.d0;NetNNForY_body=0.d0;NetNNForZ_body=0.d0;
  u_local_NonNewt=0.d0;v_local_NonNewt=0.d0;w_local_NonNewt=0.d0;p_local_NonNewt=0.d0;

  poly_conc_in  = polyConcDricWt*polyConcSurfDric+polyConcNeumWt*polyConcSurfGrad
  poly_conc_out = 0.d0;
  poly_conc     = 0.d0
  if (inx.eq.1) poly_conc(1:NyLoc*NzLoc) = poly_conc_in
  if (inx.eq.NProcX) poly_conc(local_length_Vel-NyLoc*NzLoc+1:local_length_Vel) = poly_conc_out

end subroutine InitializeElasticity

subroutine GetInnerVelocityandBC(uvel,vvel,wvel,uBC,vBC,wBC)
  use module_grid
  use module_MPI
  implicit none
  real(8),dimension(1:local_length_Vel),intent(inout):: uvel,vvel,wvel
  real(8),dimension(1:local_length_Vel),intent(out):: uBC,vBC,wBC
  real(8),dimension(1:Nyloc*Nzloc) :: ucartbodysurf1,vcartbodysurf1,wcartbodysurf1
  real(8),dimension(1:Nyloc*Nzloc) :: UcartLinout1, VcartLinout1, WcartLinout1

  uBC=0.d0
  vBC=0.d0
  wBC=0.d0
  ! ============================================================================
  UcartLinout1=FardudxBody*xcartbodysurf1+FardudyBody*ycartbodysurf1+FardudzBody*zcartbodysurf1
  VcartLinout1=FardvdxBody*xcartbodysurf1+FardvdyBody*ycartbodysurf1+FardvdzBody*zcartbodysurf1
  WcartLinout1=FardwdxBody*xcartbodysurf1+FardwdyBody*ycartbodysurf1+FardwdzBody*zcartbodysurf1
  ! ======== Step 1: Add the translational velocity =======
  ucartbodysurf1=UcartLinout1-utransbody!-omegacrossroutX1
  vcartbodysurf1=VcartLinout1-vtransbody!-omegacrossroutY1
  wcartbodysurf1=WcartLinout1-wtransbody!-omegacrossroutZ1
  if (inx.eq.1) then
    !do k=1,Nz;do j=1,Ny;
    uvel(1:Nyloc*Nzloc)=-1.d0*ucartbodysurf1
    vvel(1:Nyloc*Nzloc)=-1.d0*vcartbodysurf1
    wvel(1:Nyloc*Nzloc)=-1.d0*wcartbodysurf1
    uBC(1:Nyloc*Nzloc)=-1.d0*ucartbodysurf1
    vBC(1:Nyloc*Nzloc)=-1.d0*vcartbodysurf1
    wBC(1:Nyloc*Nzloc)=-1.d0*wcartbodysurf1
  endif

  if (inx.eq.NProcX) then
    uvel(local_length_Vel-Nyloc*Nzloc+1:local_length_Vel)=0.d0
    vvel(local_length_Vel-Nyloc*Nzloc+1:local_length_Vel)=0.d0
    wvel(local_length_Vel-Nyloc*Nzloc+1:local_length_Vel)=0.d0
  endif
  ! ============================================================================
end subroutine GetInnerVelocityandBC
