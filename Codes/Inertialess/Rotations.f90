!=================================================================================================
! ------------------ Rotation matrix based on the current value of quaternions -------------------
!=================================================================================================
subroutine RotationMatrix
  use module_grid
  use module_MPI
  implicit none
  RotMat11=2.d0*(quaternion1**2+quaternion4**2)-1
  RotMat12=2.d0*(quaternion1*quaternion2+quaternion3*quaternion4)
  RotMat13=2.d0*(quaternion1*quaternion3-quaternion2*quaternion4)
  RotMat21=2.d0*(quaternion1*quaternion2-quaternion3*quaternion4)
  RotMat22=2.d0*(quaternion2**2+quaternion4**2)-1
  RotMat23=2.d0*(quaternion2*quaternion3+quaternion1*quaternion4)
  RotMat31=2.d0*(quaternion1*quaternion3+quaternion2*quaternion4)
  RotMat32=2.d0*(quaternion2*quaternion3-quaternion1*quaternion4)
  RotMat33=2.d0*(quaternion3**2+quaternion4**2)-1
end subroutine RotationMatrix

!=================================================================================================
! Evolve Quaternions based on the current angular velocities
!=================================================================================================
subroutine QuaternionEvolve
  use module_grid
  implicit none
  real(8):: sumq,rhs1,rhs2,rhs3,rhs4

  rhs1=(      quaternion4*omegabodyX-1.d0*quaternion3*omegabodyY+     quaternion2*omegabodyZ)/2.d0
  rhs2=(      quaternion3*omegabodyX+     quaternion4*omegabodyY-1.d0*quaternion1*omegabodyZ)/2.d0
  rhs3=(-1.d0*quaternion2*omegabodyX+     quaternion1*omegabodyY+     quaternion4*omegabodyZ)/2.d0
  rhs4=(-1.d0*quaternion1*omegabodyX-1.d0*quaternion2*omegabodyY-1.d0*quaternion3*omegabodyZ)/2.d0
  quaternion_rhs1_nm1=rhs1
  quaternion_rhs2_nm1=rhs2
  quaternion_rhs3_nm1=rhs3
  quaternion_rhs4_nm1=rhs4
  quaternion1=quaternion1+rhs1*deltat
  quaternion2=quaternion2+rhs2*deltat
  quaternion3=quaternion3+rhs3*deltat
  quaternion4=quaternion4+rhs4*deltat

  sumq=dsqrt(quaternion1**2+quaternion2**2+quaternion3**2+quaternion4**2)
  quaternion1=quaternion1/sumq;
  quaternion2=quaternion2/sumq;
  quaternion3=quaternion3/sumq;
  quaternion4=quaternion4/sumq;
end subroutine QuaternionEvolve

subroutine QuaternionEvolveAdamsBash
  use module_grid
  implicit none
  real(8):: sumq,rhs1,rhs2,rhs3,rhs4
  real(8):: rhs1AB,rhs2AB,rhs3AB,rhs4AB
  rhs1=(      quaternion4*omegabodyX-1.d0*quaternion3*omegabodyY+     quaternion2*omegabodyZ)/2.d0
  rhs2=(      quaternion3*omegabodyX+     quaternion4*omegabodyY-1.d0*quaternion1*omegabodyZ)/2.d0
  rhs3=(-1.d0*quaternion2*omegabodyX+     quaternion1*omegabodyY+     quaternion4*omegabodyZ)/2.d0
  rhs4=(-1.d0*quaternion1*omegabodyX-1.d0*quaternion2*omegabodyY-1.d0*quaternion3*omegabodyZ)/2.d0

  rhs1AB=deltatprev/(2.d0*deltat)*((2.d0*deltatprev+deltat)*rhs1-1.d0*deltat*quaternion_rhs1_nm1)
  rhs2AB=deltatprev/(2.d0*deltat)*((2.d0*deltatprev+deltat)*rhs2-1.d0*deltat*quaternion_rhs2_nm1)
  rhs3AB=deltatprev/(2.d0*deltat)*((2.d0*deltatprev+deltat)*rhs3-1.d0*deltat*quaternion_rhs3_nm1)
  rhs4AB=deltatprev/(2.d0*deltat)*((2.d0*deltatprev+deltat)*rhs4-1.d0*deltat*quaternion_rhs4_nm1)

  quaternion_rhs1_nm2=quaternion_rhs1_nm1
  quaternion_rhs2_nm2=quaternion_rhs2_nm1
  quaternion_rhs3_nm2=quaternion_rhs3_nm1
  quaternion_rhs4_nm2=quaternion_rhs4_nm1

  quaternion_rhs1_nm1=rhs1
  quaternion_rhs2_nm1=rhs2
  quaternion_rhs3_nm1=rhs3
  quaternion_rhs4_nm1=rhs4

  quaternion1=quaternion1+rhs1AB
  quaternion2=quaternion2+rhs2AB
  quaternion3=quaternion3+rhs3AB
  quaternion4=quaternion4+rhs4AB
  sumq=dsqrt(quaternion1**2+quaternion2**2+quaternion3**2+quaternion4**2)

  quaternion1=quaternion1/sumq;
  quaternion2=quaternion2/sumq;
  quaternion3=quaternion3/sumq;
  quaternion4=quaternion4/sumq;

end subroutine QuaternionEvolveAdamsBash

subroutine QuaternionEvolveAdamsBashThirdOrder
  use module_grid
  implicit none
  real(8):: sumq,rhs1,rhs2,rhs3,rhs4
  real(8):: rhs1AB,rhs2AB,rhs3AB,rhs4AB
  rhs1=(      quaternion4*omegabodyX-1.d0*quaternion3*omegabodyY+     quaternion2*omegabodyZ)/2.d0
  rhs2=(      quaternion3*omegabodyX+     quaternion4*omegabodyY-1.d0*quaternion1*omegabodyZ)/2.d0
  rhs3=(-1.d0*quaternion2*omegabodyX+     quaternion1*omegabodyY+     quaternion4*omegabodyZ)/2.d0
  rhs4=(-1.d0*quaternion1*omegabodyX-1.d0*quaternion2*omegabodyY-1.d0*quaternion3*omegabodyZ)/2.d0

  rhs1AB=deltat*(23.d0*rhs1-16.d0*quaternion_rhs1_nm1+5.d0*quaternion_rhs1_nm2)/12.d0
  rhs2AB=deltat*(23.d0*rhs2-16.d0*quaternion_rhs2_nm1+5.d0*quaternion_rhs2_nm2)/12.d0
  rhs3AB=deltat*(23.d0*rhs3-16.d0*quaternion_rhs3_nm1+5.d0*quaternion_rhs3_nm2)/12.d0
  rhs4AB=deltat*(23.d0*rhs4-16.d0*quaternion_rhs4_nm1+5.d0*quaternion_rhs4_nm2)/12.d0

  quaternion_rhs1_nm2=quaternion_rhs1_nm1
  quaternion_rhs2_nm2=quaternion_rhs2_nm1
  quaternion_rhs3_nm2=quaternion_rhs3_nm1
  quaternion_rhs4_nm2=quaternion_rhs4_nm1

  quaternion_rhs1_nm1=rhs1
  quaternion_rhs2_nm1=rhs2
  quaternion_rhs3_nm1=rhs3
  quaternion_rhs4_nm1=rhs4

  quaternion1=quaternion1+rhs1AB
  quaternion2=quaternion2+rhs2AB
  quaternion3=quaternion3+rhs3AB
  quaternion4=quaternion4+rhs4AB
  sumq=dsqrt(quaternion1**2+quaternion2**2+quaternion3**2+quaternion4**2)

  quaternion1=quaternion1/sumq;
  quaternion2=quaternion2/sumq;
  quaternion3=quaternion3/sumq;
  quaternion4=quaternion4/sumq;


end subroutine QuaternionEvolveAdamsBashThirdOrder

subroutine ImposedVelGradInBody
  use module_grid
  use module_MPI
  implicit none

  FardudxBody=RotMat11*(RotMat11*Fardudx + RotMat12*Fardudy + RotMat13*Fardudz) &
  + RotMat12*(RotMat11*Fardvdx + RotMat12*Fardvdy + RotMat13*Fardvdz) &
  + RotMat13*(RotMat11*Fardwdx + RotMat12*Fardwdy + RotMat13*Fardwdz)

  FardudyBody=RotMat21*(RotMat11*Fardudx + RotMat12*Fardvdx + RotMat13*Fardwdx) &
  + RotMat22*(RotMat11*Fardudy + RotMat12*Fardvdy + RotMat13*Fardwdy) &
  + RotMat23*(RotMat11*Fardudz + RotMat12*Fardvdz + RotMat13*Fardwdz)

  FardudzBody=RotMat31*(RotMat11*Fardudx + RotMat12*Fardvdx + RotMat13*Fardwdx) &
  + RotMat32*(RotMat11*Fardudy + RotMat12*Fardvdy + RotMat13*Fardwdy) &
  + RotMat33*(RotMat11*Fardudz + RotMat12*Fardvdz + RotMat13*Fardwdz)

  FardvdxBody=RotMat11*(RotMat21*Fardudx + RotMat22*Fardvdx + RotMat23*Fardwdx) &
  + RotMat12*(RotMat21*Fardudy + RotMat22*Fardvdy + RotMat23*Fardwdy) &
  + RotMat13*(RotMat21*Fardudz + RotMat22*Fardvdz + RotMat23*Fardwdz)

  FardvdyBody=RotMat21*(RotMat21*Fardudx + RotMat22*Fardvdx + RotMat23*Fardwdx) &
  + RotMat22*(RotMat21*Fardudy + RotMat22*Fardvdy + RotMat23*Fardwdy) &
  + RotMat23*(RotMat21*Fardudz + RotMat22*Fardvdz + RotMat23*Fardwdz)

  FardvdzBody=RotMat31*(RotMat21*Fardudx + RotMat22*Fardvdx + RotMat23*Fardwdx) &
  + RotMat32*(RotMat21*Fardudy + RotMat22*Fardvdy + RotMat23*Fardwdy) &
  + RotMat33*(RotMat21*Fardudz + RotMat22*Fardvdz + RotMat23*Fardwdz)

  FardwdxBody=RotMat11*(RotMat31*Fardudx + RotMat32*Fardvdx + RotMat33*Fardwdx) &
  + RotMat12*(RotMat31*Fardudy + RotMat32*Fardvdy + RotMat33*Fardwdy) &
  + RotMat13*(RotMat31*Fardudz + RotMat32*Fardvdz + RotMat33*Fardwdz)

  FardwdyBody=RotMat21*(RotMat31*Fardudx + RotMat32*Fardvdx + RotMat33*Fardwdx) &
  + RotMat22*(RotMat31*Fardudy + RotMat32*Fardvdy + RotMat33*Fardwdy) &
  + RotMat23*(RotMat31*Fardudz + RotMat32*Fardvdz + RotMat33*Fardwdz)

  FardwdzBody=RotMat31*(RotMat31*Fardudx + RotMat32*Fardvdx + RotMat33*Fardwdx) &
  + RotMat32*(RotMat31*Fardudy + RotMat32*Fardvdy + RotMat33*Fardwdy) &
  + RotMat33*(RotMat31*Fardudz + RotMat32*Fardvdz + RotMat33*Fardwdz)

  ! if (IRANK.eq.NPROC-1)   then
  !   PRINT*,'Effective Imposed Velocity Gradient in body frame from ImposedVelGradInBody'
  !   PRINT*,FardudxBody,FardvdxBody,FardwdxBody
  !   PRINT*,FardudyBody,FardvdyBody,FardwdyBody
  !   PRINT*,FardudzBody,FardvdzBody,FardwdzBody
  ! endif

end subroutine ImposedVelGradInBody
!=================================================================================================
! ------------------ Velocity Gradient tensor in body fitted coordinates based on ----------------
! ---------------------------the current value of rotation matrix --------------------------------
! ---------- It also includes the effect of the angular velocity -----------
!=================================================================================================
subroutine VelAndVelGradBodyGrid
  use module_grid
  use module_MPI
  implicit none
  real(8):: traceS

  call ImposedVelGradInBody
  if (rotateatprescribed.eq.1) then
    omegabodyX=OmegaX_Imposed;
    omegabodyY=OmegaY_Imposed;
    omegabodyZ=OmegaZ_Imposed;
    call RotateVectorBody(omegabodyX,omegabodyY,omegabodyZ)
  endif
  FardudyBody=FardudyBody+OmegabodyZ
  FardvdxBody=FardvdxBody-OmegabodyZ
  FardudzBody=FardudzBody-OmegabodyY
  FardwdxBody=FardwdxBody+OmegabodyY
  FardvdzBody=FardvdzBody+OmegabodyX
  FardwdyBody=FardwdyBody-OmegabodyX

  ! Straining1=Strain_Flow1*[-0.5,0,0; 0,-0.5,0; 0,0,1]
  ! Straining2=Strain_Flow2*[  1,0,0;    0,-1,0; 0,0,0]
  ! Straining1+Straining2=[Strain_Flow2-0.5*Strain_Flow1,0,0;
  !                        0,-Strain_Flow2-0.5*Strain_Flow1,0; 0,0,Strain_Flow1]
  ! Therefore: Strain_Flow1=FardwdzBody
  ! and        Strain_Flow2=(FardudxBody-FardvdyBody)/2
  traceS=(FardudxBody+FardvdyBody+FardwdzBody)/3.d0
  FardudxBody=FardudxBody-traceS
  FardvdyBody=FardvdyBody-traceS
  FardwdzBody=FardwdzBody-traceS
  Strain_Flow1=FardwdzBody
  Strain_Flow2=(FardudxBody-FardvdyBody)/2.d0
  Strain_Flow3=(FardvdxBody+FardudyBody)/2.d0;
  Strain_Flow4=(FardudzBody+FardwdxBody)/2.d0;
  Strain_Flow5=(FardwdyBody+FardvdzBody)/2.d0;
  Rotation_Flow1=(FardvdxBody-FardudyBody)/2.d0;
  Rotation_Flow2=(FardudzBody-FardwdxBody)/2.d0;
  Rotation_Flow3=(FardwdyBody-FardvdzBody)/2.d0;

  ! Newt_Torqx=(Rotation_Flow3-1.d0*Strain_Flow5*Bretherton)*Resistivty_Torque(1,1)
  ! Newt_Torqy=(Rotation_Flow2+     Strain_Flow4*Bretherton)*Resistivty_Torque(2,2)
  ! Newt_Torqz= Rotation_Flow1*Resistivty_Torque(3,3)
  ! print*,'Newtonian Torque :',Newt_TorqX,Newt_TorqY,Newt_TorqZ

  if (moveatprescribed.eq.1) then
    U_particle_body=Uparticle_Imposed;
    V_particle_body=Vparticle_Imposed;
    W_particle_body=Wparticle_Imposed;
    call RotateVectorBody(U_particle_body,V_particle_body,W_particle_body)
  endif
  U_far_Imposed_body=U_far_Imposed
  V_far_Imposed_body=V_far_Imposed
  W_far_Imposed_body=W_far_Imposed
  call RotateVectorBody(U_far_Imposed_body,V_far_Imposed_body,W_far_Imposed_body)
  U_far_Imposed_body=U_far_Imposed_body-U_particle_body;
  V_far_Imposed_body=V_far_Imposed_body-V_particle_body;
  W_far_Imposed_body=W_far_Imposed_body-W_particle_body;

  Uniform_1_nm1=Uniform_1
  Uniform_2_nm1=Uniform_2
  Uniform_3_nm1=Uniform_3

  Uniform_1=U_far_Imposed_body;
  Uniform_2=V_far_Imposed_body;
  Uniform_3=W_far_Imposed_body

  u_local_Undist=FardudxBody*xcartbody1+FardudyBody*ycartbody1+FardudzBody*zcartbody1+U_far_Imposed_body
  v_local_Undist=FardvdxBody*xcartbody1+FardvdyBody*ycartbody1+FardvdzBody*zcartbody1+V_far_Imposed_body
  w_local_Undist=FardwdxBody*xcartbody1+FardwdyBody*ycartbody1+FardwdzBody*zcartbody1+W_far_Imposed_body

  u_local_Undist_Pgrid=FardudxBody*xcartbody1_Pgrid+FardudyBody*ycartbody1_Pgrid+FardudzBody*zcartbody1_Pgrid&
  +U_far_Imposed_body
  v_local_Undist_Pgrid=FardvdxBody*xcartbody1_Pgrid+FardvdyBody*ycartbody1_Pgrid+FardvdzBody*zcartbody1_Pgrid&
  +V_far_Imposed_body
  w_local_Undist_Pgrid=FardwdxBody*xcartbody1_Pgrid+FardwdyBody*ycartbody1_Pgrid+FardwdzBody*zcartbody1_Pgrid&
  +W_far_Imposed_body

  if (inx.eq.1) then
    u_local_Undist_Pgrid_internal=FardudxBody*xcartbody1_internal+&
    FardudyBody*ycartbody1_internal+FardudzBody*zcartbody1_internal+U_far_Imposed_body
    v_local_Undist_Pgrid_internal=FardvdxBody*xcartbody1_internal+&
    FardvdyBody*ycartbody1_internal+FardvdzBody*zcartbody1_internal+V_far_Imposed_body
    w_local_Undist_Pgrid_internal=FardwdxBody*xcartbody1_internal+&
    FardwdyBody*ycartbody1_internal+FardwdzBody*zcartbody1_internal+W_far_Imposed_body
  endif

  if (IRANK.eq.NPROC-1)   then
    PRINT*,'Effective Imposed Velocity Gradient in body frame'
    PRINT*,FardudxBody,FardvdxBody,FardwdxBody
    PRINT*,FardudyBody,FardvdyBody,FardwdyBody
    PRINT*,FardudzBody,FardvdzBody,FardwdzBody
    PRINT*,'Effective Imposed Velocity in body frame'
    PRINT*,U_far_Imposed_body,V_far_Imposed_body,W_far_Imposed_body
  endif

  infgrad=0
  if(abs(FardudxBody).gt.1e-5.or.&
     abs(FardvdyBody).gt.1e-5.or.&
     abs(FardwdzBody).gt.1e-5.or.&
     abs(FardvdxBody).gt.1e-5.or.&
     abs(FardudyBody).gt.1e-5.or.&
     abs(FardwdxBody).gt.1e-5.or.&
     abs(FardudzBody).gt.1e-5.or.&
     abs(FardwdyBody).gt.1e-5.or.&
     abs(FardvdzBody).gt.1e-5) infgrad=1
  ! print*,'infgrad:',infgrad


  ! Straining1=Strain_Flow1*[-0.5,0,0; 0,-0.5,0; 0,0,1]
  ! Straining2=Strain_Flow2*[  1,0,0;    0,0,0; 0,0,-1]
  ! Straining1+Straining2=[Strain_Flow2-0.5*Strain_Flow1,0,0;
  !                        0,-0.5*Strain_Flow1,0; 0,0,Strain_Flow1-Strain_Flow2]
  ! Therefore: -0.5*Strain_Flow1=FardvdyBody

end subroutine VelAndVelGradBodyGrid

subroutine SymTensorSpace(S11,S22,S33,S12,S13,S23)
  use module_grid
  use module_MPI
  implicit none
  real(8), intent(inout):: S11,S22,S33,S12,S13,S23
  real(8):: S11_temp,S22_temp,S33_temp,S12_temp,S13_temp,S23_temp
  real(8):: R11,R12,R13,R22,R33,R23,R21,R32,R31
  ! R11=RotMat11_prev;R12=RotMat12_prev;R13=RotMat13_prev
  ! R21=RotMat21_prev;R22=RotMat22_prev;R23=RotMat23_prev
  ! R31=RotMat31_prev;R32=RotMat32_prev;R33=RotMat33_prev
  R11=RotMat11;R12=RotMat12;R13=RotMat13
  R21=RotMat21;R22=RotMat22;R23=RotMat23
  R31=RotMat31;R32=RotMat32;R33=RotMat33
  S11_temp=S11*R11**2 + 2.d0*S12*R11*R21 + 2.d0*S13*R11*R31 + S22*R21**2 + 2.d0*S23*R21*R31 + S33*R31**2
  S22_temp=S11*R12**2 + 2.d0*S12*R12*R22 + 2.d0*S13*R12*R32 + S22*R22**2 + 2.d0*S23*R22*R32 + S33*R32**2
  S33_temp=S11*R13**2 + 2.d0*S12*R13*R23 + 2.d0*S13*R13*R33 + S22*R23**2 + 2.d0*S23*R23*R33 + S33*R33**2
  S12_temp=R12*(R11*S11 + R21*S12 + R31*S13) + R22*(R11*S12 + R21*S22 + R31*S23) + R32*(R11*S13 + R21*S23 + R31*S33)
  S13_temp=R13*(R11*S11 + R21*S12 + R31*S13) + R23*(R11*S12 + R21*S22 + R31*S23) + R33*(R11*S13 + R21*S23 + R31*S33)
  S23_temp=R13*(R12*S11 + R22*S12 + R32*S13) + R23*(R12*S12 + R22*S22 + R32*S23) + R33*(R12*S13 + R22*S23 + R32*S33)
  S11=S11_temp
  S22=S22_temp
  S33=S33_temp
  S12=S12_temp
  S13=S13_temp
  S23=S23_temp
end subroutine SymTensorSpace

subroutine RotateVectorBody(xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_, zcartbody1_Pgrid_pad_)
  use module_grid
  use module_MPI
  implicit none
  real(8), intent(inout) :: &
  xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_,zcartbody1_Pgrid_pad_

  real(8):: &
  xcartbody1_Pgrid_pad_temp_,ycartbody1_Pgrid_pad_temp_,zcartbody1_Pgrid_pad_temp_
  real(8):: R11,R12,R13,R22,R33,R23,R21,R32,R31

  R11=RotMat11;R12=RotMat12;R13=RotMat13
  R21=RotMat21;R22=RotMat22;R23=RotMat23
  R31=RotMat31;R32=RotMat32;R33=RotMat33

  xcartbody1_Pgrid_pad_temp_=R11*xcartbody1_Pgrid_pad_ + R12*ycartbody1_Pgrid_pad_ + R13*zcartbody1_Pgrid_pad_
  ycartbody1_Pgrid_pad_temp_=R21*xcartbody1_Pgrid_pad_ + R22*ycartbody1_Pgrid_pad_ + R23*zcartbody1_Pgrid_pad_
  zcartbody1_Pgrid_pad_temp_=R31*xcartbody1_Pgrid_pad_ + R32*ycartbody1_Pgrid_pad_ + R33*zcartbody1_Pgrid_pad_

  xcartbody1_Pgrid_pad_=xcartbody1_Pgrid_pad_temp_
  ycartbody1_Pgrid_pad_=ycartbody1_Pgrid_pad_temp_
  zcartbody1_Pgrid_pad_=zcartbody1_Pgrid_pad_temp_
end subroutine RotateVectorBody

subroutine RotateVectorSpace(xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_, zcartbody1_Pgrid_pad_)
  use module_grid
  use module_MPI
  implicit none
  real(8), intent(inout) :: &
  xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_,zcartbody1_Pgrid_pad_

  real(8):: &
  xcartbody1_Pgrid_pad_temp_,ycartbody1_Pgrid_pad_temp_,zcartbody1_Pgrid_pad_temp_
  real(8):: R11,R12,R13,R22,R33,R23,R21,R32,R31

  R11=RotMat11;R12=RotMat12;R13=RotMat13
  R21=RotMat21;R22=RotMat22;R23=RotMat23
  R31=RotMat31;R32=RotMat32;R33=RotMat33

  xcartbody1_Pgrid_pad_temp_=R11*xcartbody1_Pgrid_pad_ + R21*ycartbody1_Pgrid_pad_ + R31*zcartbody1_Pgrid_pad_
  ycartbody1_Pgrid_pad_temp_=R12*xcartbody1_Pgrid_pad_ + R22*ycartbody1_Pgrid_pad_ + R32*zcartbody1_Pgrid_pad_
  zcartbody1_Pgrid_pad_temp_=R13*xcartbody1_Pgrid_pad_ + R23*ycartbody1_Pgrid_pad_ + R33*zcartbody1_Pgrid_pad_

  xcartbody1_Pgrid_pad_=xcartbody1_Pgrid_pad_temp_
  ycartbody1_Pgrid_pad_=ycartbody1_Pgrid_pad_temp_
  zcartbody1_Pgrid_pad_=zcartbody1_Pgrid_pad_temp_
end subroutine RotateVectorSpace


subroutine RotateGridSpace(xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_, zcartbody1_Pgrid_pad_,&
                     NyLocPresPAD,NxLocPresPAD)
  use module_grid
  use module_MPI
  implicit none
  integer,intent(in)::NyLocPresPAD,NxLocPresPAD
  real(8),dimension(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)), intent(inout) :: &
  xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_,zcartbody1_Pgrid_pad_

  real(8),dimension(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)):: &
  xcartbody1_Pgrid_pad_temp_,ycartbody1_Pgrid_pad_temp_,zcartbody1_Pgrid_pad_temp_
  real(8):: R11,R12,R13,R22,R33,R23,R21,R32,R31

  R11=RotMat11_prev;R12=RotMat12_prev;R13=RotMat13_prev
  R21=RotMat21_prev;R22=RotMat22_prev;R23=RotMat23_prev
  R31=RotMat31_prev;R32=RotMat32_prev;R33=RotMat33_prev

  xcartbody1_Pgrid_pad_temp_=R11*xcartbody1_Pgrid_pad_ + R21*ycartbody1_Pgrid_pad_ + R31*zcartbody1_Pgrid_pad_
  ycartbody1_Pgrid_pad_temp_=R12*xcartbody1_Pgrid_pad_ + R22*ycartbody1_Pgrid_pad_ + R32*zcartbody1_Pgrid_pad_
  zcartbody1_Pgrid_pad_temp_=R13*xcartbody1_Pgrid_pad_ + R23*ycartbody1_Pgrid_pad_ + R33*zcartbody1_Pgrid_pad_

  xcartbody1_Pgrid_pad_=xcartbody1_Pgrid_pad_temp_
  ycartbody1_Pgrid_pad_=ycartbody1_Pgrid_pad_temp_
  zcartbody1_Pgrid_pad_=zcartbody1_Pgrid_pad_temp_
end subroutine RotateGridSpace

subroutine SymTensorRotateSpace(S11,S22,S33,S12,S13,S23,&
                     NyLocPresPAD,NxLocPresPAD)
  use module_grid
  use module_MPI
  implicit none
  integer,intent(in)::NyLocPresPAD,NxLocPresPAD
  real(8),dimension(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)), intent(inout):: &
  S11,S22,S33,S12,S13,S23
  real(8),dimension(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)):: &
  S11_temp,S22_temp,S33_temp,S12_temp,S13_temp,S23_temp
  real(8):: R11,R12,R13,R22,R33,R23,R21,R32,R31
  R11=RotMat11_prev;R12=RotMat12_prev;R13=RotMat13_prev
  R21=RotMat21_prev;R22=RotMat22_prev;R23=RotMat23_prev
  R31=RotMat31_prev;R32=RotMat32_prev;R33=RotMat33_prev
  S11_temp=S11*R11**2 + 2.d0*S12*R11*R21 + 2.d0*S13*R11*R31 + S22*R21**2 + 2.d0*S23*R21*R31 + S33*R31**2
  S22_temp=S11*R12**2 + 2.d0*S12*R12*R22 + 2.d0*S13*R12*R32 + S22*R22**2 + 2.d0*S23*R22*R32 + S33*R32**2
  S33_temp=S11*R13**2 + 2.d0*S12*R13*R23 + 2.d0*S13*R13*R33 + S22*R23**2 + 2.d0*S23*R23*R33 + S33*R33**2
  S12_temp=R12*(R11*S11 + R21*S12 + R31*S13) + R22*(R11*S12 + R21*S22 + R31*S23) + R32*(R11*S13 + R21*S23 + R31*S33)
  S13_temp=R13*(R11*S11 + R21*S12 + R31*S13) + R23*(R11*S12 + R21*S22 + R31*S23) + R33*(R11*S13 + R21*S23 + R31*S33)
  S23_temp=R13*(R12*S11 + R22*S12 + R32*S13) + R23*(R12*S12 + R22*S22 + R32*S23) + R33*(R12*S13 + R22*S23 + R32*S33)
  S11=S11_temp
  S22=S22_temp
  S33=S33_temp
  S12=S12_temp
  S13=S13_temp
  S23=S23_temp
end subroutine SymTensorRotateSpace

!=================================================================================================
! ------------------ 4X4 matrix inversion for quatenion evolution --------------------------------
!=================================================================================================
subroutine matrixinv(A,B)
  implicit none
  !! Performs a direct calculation of the inverse of a 4×4 matrix.
  real(8),dimension(4,4), intent(in) :: A  !! Matrix
  real(8),dimension(4,4), intent(out):: B   !! Inverse matrix
  real(8)             :: detinv

  ! Calculate the inverse determinant of the matrix
  detinv = &
  1.d0/(A(1,1)*(A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))&
  +A(2,3)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))&
  +A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2)))&
  - A(1,2)*(A(2,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))&
  +A(2,3)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))&
  +A(2,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1)))&
  + A(1,3)*(A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))&
  +A(2,2)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))&
  +A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))&
  - A(1,4)*(A(2,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))&
  +A(2,2)*(A(3,3)*A(4,1)-A(3,1)*A(4,3))+A(2,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1))))

  ! Calculate the inverse of the matrix
  B(1,1) = detinv*(A(2,2)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))&
  +A(2,3)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))+A(2,4)*(A(3,2)*A(4,3)-A(3,3)*A(4,2)))
  B(2,1) = detinv*(A(2,1)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))&
  +A(2,3)*(A(3,1)*A(4,4)-A(3,4)*A(4,1))+A(2,4)*(A(3,3)*A(4,1)-A(3,1)*A(4,3)))
  B(3,1) = detinv*(A(2,1)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))&
  +A(2,2)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(2,4)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))
  B(4,1) = detinv*(A(2,1)*(A(3,3)*A(4,2)-A(3,2)*A(4,3))&
  +A(2,2)*(A(3,1)*A(4,3)-A(3,3)*A(4,1))+A(2,3)*(A(3,2)*A(4,1)-A(3,1)*A(4,2)))
  B(1,2) = detinv*(A(1,2)*(A(3,4)*A(4,3)-A(3,3)*A(4,4))&
  +A(1,3)*(A(3,2)*A(4,4)-A(3,4)*A(4,2))+A(1,4)*(A(3,3)*A(4,2)-A(3,2)*A(4,3)))
  B(2,2) = detinv*(A(1,1)*(A(3,3)*A(4,4)-A(3,4)*A(4,3))&
  +A(1,3)*(A(3,4)*A(4,1)-A(3,1)*A(4,4))+A(1,4)*(A(3,1)*A(4,3)-A(3,3)*A(4,1)))
  B(3,2) = detinv*(A(1,1)*(A(3,4)*A(4,2)-A(3,2)*A(4,4))&
  +A(1,2)*(A(3,1)*A(4,4)-A(3,4)*A(4,1))+A(1,4)*(A(3,2)*A(4,1)-A(3,1)*A(4,2)))
  B(4,2) = detinv*(A(1,1)*(A(3,2)*A(4,3)-A(3,3)*A(4,2))&
  +A(1,2)*(A(3,3)*A(4,1)-A(3,1)*A(4,3))+A(1,3)*(A(3,1)*A(4,2)-A(3,2)*A(4,1)))
  B(1,3) = detinv*(A(1,2)*(A(2,3)*A(4,4)-A(2,4)*A(4,3))&
  +A(1,3)*(A(2,4)*A(4,2)-A(2,2)*A(4,4))+A(1,4)*(A(2,2)*A(4,3)-A(2,3)*A(4,2)))
  B(2,3) = detinv*(A(1,1)*(A(2,4)*A(4,3)-A(2,3)*A(4,4))&
  +A(1,3)*(A(2,1)*A(4,4)-A(2,4)*A(4,1))+A(1,4)*(A(2,3)*A(4,1)-A(2,1)*A(4,3)))
  B(3,3) = detinv*(A(1,1)*(A(2,2)*A(4,4)-A(2,4)*A(4,2))&
  +A(1,2)*(A(2,4)*A(4,1)-A(2,1)*A(4,4))+A(1,4)*(A(2,1)*A(4,2)-A(2,2)*A(4,1)))
  B(4,3) = detinv*(A(1,1)*(A(2,3)*A(4,2)-A(2,2)*A(4,3))&
  +A(1,2)*(A(2,1)*A(4,3)-A(2,3)*A(4,1))+A(1,3)*(A(2,2)*A(4,1)-A(2,1)*A(4,2)))
  B(1,4) = detinv*(A(1,2)*(A(2,4)*A(3,3)-A(2,3)*A(3,4))&
  +A(1,3)*(A(2,2)*A(3,4)-A(2,4)*A(3,2))+A(1,4)*(A(2,3)*A(3,2)-A(2,2)*A(3,3)))
  B(2,4) = detinv*(A(1,1)*(A(2,3)*A(3,4)-A(2,4)*A(3,3))&
  +A(1,3)*(A(2,4)*A(3,1)-A(2,1)*A(3,4))+A(1,4)*(A(2,1)*A(3,3)-A(2,3)*A(3,1)))
  B(3,4) = detinv*(A(1,1)*(A(2,4)*A(3,2)-A(2,2)*A(3,4))&
  +A(1,2)*(A(2,1)*A(3,4)-A(2,4)*A(3,1))+A(1,4)*(A(2,2)*A(3,1)-A(2,1)*A(3,2)))
  B(4,4) = detinv*(A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))&
  +A(1,2)*(A(2,3)*A(3,1)-A(2,1)*A(3,3))+A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1)))
end subroutine matrixinv
