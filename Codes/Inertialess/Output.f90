subroutine outputOrientationAngularVel(nf,out_path_)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::nf
  character(len=200),intent(in):: out_path_
  character(len=200) :: prefix1
  integer :: err,unt
  logical           :: file_opened
  if (IRANK.eq.0) then
    WRITE(prefix1,'(2A,I5.5)') trim(out_path_),'/OrientationandAngular.dat'
    unt=99
    inquire(unit=unt, opened=file_opened)
    do while (file_opened .and. unt /= 0)
      unt = unt - 1
      inquire(unit=unt, opened=file_opened)
    end do
    if (nf.eq.0) then
      open(unit=unt, file=prefix1, form="FORMATTED", status="replace", &
      action="write", iostat=err)
    else
      open(unit=unt, file=prefix1, form="FORMATTED", position="append", &
      action="write", iostat=err)
    endif
    write(unit=unt,fmt='(50es17.6e3)') time,RotMat31,RotMat32,RotMat33,&
    OmegabodyX,OmegabodyY,OmegabodyZ,&
    U_particle_body,V_particle_body,W_particle_body
    close(unit=unt)
  endif
end subroutine outputOrientationAngularVel

subroutine OutputForcesTorques(nf,charlen,FileN,&
  Newt_TorqX,Newt_TorqY,Newt_TorqZ,&
  Non_Newt_StrainTorqX,Non_Newt_StrainTorqY,Non_Newt_StrainTorqZ,&
  Non_Newt_PresTorqx,Non_Newt_PresTorqy,Non_Newt_PresTorqz,&
  Elast_Toq_x,Elast_Toq_y,Elast_Toq_z)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::nf
  integer,intent(in):: charlen
  character(len=charlen),intent(in):: FileN

  real(8),intent(in):: Newt_TorqX,Newt_TorqY,Newt_TorqZ
  ! real(8),intent(in):: Newt_PresTorqx,Newt_PresTorqy,Newt_PresTorqz
  real(8),intent(in):: Non_Newt_StrainTorqX,Non_Newt_StrainTorqY,Non_Newt_StrainTorqZ
  real(8),intent(in):: Non_Newt_PresTorqx,Non_Newt_PresTorqy,Non_Newt_PresTorqz
  real(8),intent(in):: Elast_Toq_x,Elast_Toq_y,Elast_Toq_z
  character(len=200) :: prefixTime
  integer :: err,unt
  logical           :: file_opened
    WRITE(prefixTime,'(3A)') trim(out_path),'/',FileN
    unt=99
    inquire(unit=unt, opened=file_opened)
    do while (file_opened .and. unt /= 0)
      unt = unt - 1
      inquire(unit=unt, opened=file_opened)
    end do
    if (nf.eq.0) then
      open(unit=unt, file=prefixTime, form="FORMATTED", status="replace", &
      action="write", iostat=err)
    else
      open(unit=unt, file=prefixTime, form="FORMATTED", position="append", &
      action="write", iostat=err)
    endif
    write(unit=unt,fmt='(50es17.6e3)') time,&
    Newt_TorqX,Newt_TorqY,Newt_TorqZ,&
      Non_Newt_StrainTorqX,Non_Newt_StrainTorqY,Non_Newt_StrainTorqZ,&
      Non_Newt_PresTorqx,Non_Newt_PresTorqy,Non_Newt_PresTorqz,&
      Elast_Toq_x,Elast_Toq_y,Elast_Toq_z
    close(unit=unt)
end subroutine OutputForcesTorques

subroutine OutputRotationRates(nf,&
                         p1dot_JeffRate,p2dot_JeffRate,p3dot_JeffRate,&
                         p1dot_ElastRate,p2dot_ElastRate,p3dot_ElastRate,&
                         p1dot_PISTRate,p2dot_PISTRate,p3dot_PISTRate,&
                         p1,p2,p3,c_zeta_BR)
  use module_grid
  use module_MPI
  implicit none

  integer, intent(in) ::nf

  real(8),intent(in) :: p1dot_JeffRate,p2dot_JeffRate,p3dot_JeffRate
  real(8),intent(in) :: p1dot_ElastRate,p2dot_ElastRate,p3dot_ElastRate
  real(8),intent(in) :: p1dot_PISTRate,p2dot_PISTRate,p3dot_PISTRate
  real(8),intent(in) :: p1,p2,p3,c_zeta_BR

  character(len=200) :: prefixTime
  integer :: err,unt
  logical           :: file_opened
    WRITE(prefixTime,'(2A)') trim(out_path),'/RotationRates.dat'
    unt=99
    inquire(unit=unt, opened=file_opened)
    do while (file_opened .and. unt /= 0)
      unt = unt - 1
      inquire(unit=unt, opened=file_opened)
    end do
    if (nf.eq.0) then
      open(unit=unt, file=prefixTime, form="FORMATTED", status="replace", &
      action="write", iostat=err)
    else
      open(unit=unt, file=prefixTime, form="FORMATTED", position="append", &
      action="write", iostat=err)
    endif
    write(unit=unt,fmt='(50es17.6e3)') time,&
    p1dot_JeffRate,p2dot_JeffRate,p3dot_JeffRate,&
    p1dot_ElastRate,p2dot_ElastRate,p3dot_ElastRate,&
    p1dot_PISTRate,p2dot_PISTRate,p3dot_PISTRate,&
    p1,p2,p3,c_zeta_BR
    close(unit=unt)

end subroutine OutputRotationRates

subroutine OutputVelocities(nf,&
  U_Stokes,V_Stokes,W_Stokes,U_Elast,V_Elast,W_Elast,U_PIST,V_PIST,W_PIST)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::nf
  real(8),intent(in) :: U_Stokes,V_Stokes,W_Stokes,U_Elast,V_Elast,W_Elast,U_PIST,V_PIST,W_PIST
  character(len=200) :: prefixTime
  integer :: err,unt
  logical           :: file_opened
    WRITE(prefixTime,'(2A)') trim(out_path),'/VelocityDecomposition.dat'
    unt=99
    inquire(unit=unt, opened=file_opened)
    do while (file_opened .and. unt /= 0)
      unt = unt - 1
      inquire(unit=unt, opened=file_opened)
    end do
    if (nf.eq.0) then
      open(unit=unt, file=prefixTime, form="FORMATTED", status="replace", &
      action="write", iostat=err)
    else
      open(unit=unt, file=prefixTime, form="FORMATTED", position="append", &
      action="write", iostat=err)
    endif
    write(unit=unt,fmt='(50es17.6e3)') time,&
    U_Stokes,V_Stokes,W_Stokes,&
    U_Elast,V_Elast,W_Elast,U_PIST,V_PIST,W_PIST
    close(unit=unt)

end subroutine OutputVelocities

subroutine Output_Kinetics
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'


  real(8) :: Newt_ForcX,Newt_ForcY,Newt_ForcZ

  real(8) :: Newt_Torqx,Newt_Torqy,Newt_Torqz


  if (irank.eq.NProcCentral) then
  Newt_ForcX=0.d0; Newt_ForcY=0.d0; Newt_ForcZ=0.d0
  Newt_ForcX=Uniform_1*Resistivty_Force(1,1)
  Newt_ForcY=Uniform_2*Resistivty_Force(2,2)
  Newt_ForcZ=Uniform_3*Resistivty_Force(3,3)
  Newt_Torqx=0.d0; Newt_Torqy=0.d0; Newt_Torqz=0.d0

  Newt_Torqx=(Rotation_Flow3-1.d0*Strain_Flow5*Bretherton)*Resistivty_Torque(1,1)
  Newt_Torqy=(Rotation_Flow2+     Strain_Flow4*Bretherton)*Resistivty_Torque(2,2)
  Newt_Torqz= Rotation_Flow1*Resistivty_Torque(3,3)
  print*,'-------------------------- Forces in Body Frame -----------------------------------------------'
  print*,'Newtonian Force :',Newt_ForcX,Newt_ForcY,Newt_ForcZ
  print*,'Non-Newtonian Strain Force :',Non_Newt_StrainForcX_body,Non_Newt_StrainForcY_body,Non_Newt_StrainForcZ_body
  print*,'Non-Newtonian Pressure Force :',Non_Newt_PresForcx_body,Non_Newt_PresForcy_body,Non_Newt_PresForcZ_body
  print*,'Polymer Force :',Elast_For_X_body,Elast_For_Y_body,Elast_For_Z_body
  print*,'-------------------------- Torques in Body Frame -----------------------------------------------'
  print*,'Newtonian Torque :',Newt_TorqX,Newt_TorqY,Newt_TorqZ
  print*,'Non-Newtonian Strain Torque :',Non_Newt_StrainTorqX_body,Non_Newt_StrainTorqY_body,Non_Newt_StrainTorqZ_body
  print*,'Non-Newtonian Pressure Torque :',Non_Newt_PresTorqx_body,Non_Newt_PresTorqy_body,Non_Newt_PresTorqZ_body
  print*,'Polymer Torque :',Elast_Tor_X_body,Elast_Tor_Y_body,Elast_Tor_Z_body

  call RotateVectorSpace(Newt_ForcX,Newt_ForcY,Newt_ForcZ)
  call RotateVectorSpace(Non_Newt_StrainForcX_body,Non_Newt_StrainForcY_body,Non_Newt_StrainForcZ_body)
  call RotateVectorSpace(Non_Newt_PresForcx_body,Non_Newt_PresForcy_body,Non_Newt_PresForcZ_body)
  call RotateVectorSpace(Elast_For_X_body,Elast_For_Y_body,Elast_For_Z_body)
  call RotateVectorSpace(Newt_TorqX,Newt_TorqY,Newt_TorqZ)
  call RotateVectorSpace(Non_Newt_StrainTorqX_body,Non_Newt_StrainTorqY_body,Non_Newt_StrainTorqZ_body)
  call RotateVectorSpace(Non_Newt_PresTorqx_body,Non_Newt_PresTorqy_body,Non_Newt_PresTorqZ_body)
  call RotateVectorSpace(Elast_Tor_X_body,Elast_Tor_Y_body,Elast_Tor_Z_body)
  print*,'-------------------------- Forces in Space Frame -----------------------------------------------'
  print*,'Newtonian Force :',Newt_ForcX,Newt_ForcY,Newt_ForcZ
  print*,'Non-Newtonian Strain Force :',Non_Newt_StrainForcX_body,Non_Newt_StrainForcY_body,Non_Newt_StrainForcZ_body
  print*,'Non-Newtonian Pressure Force :',Non_Newt_PresForcx_body,Non_Newt_PresForcy_body,Non_Newt_PresForcZ_body
  print*,'Polymer Force :',Elast_For_X_body,Elast_For_Y_body,Elast_For_Z_body
  print*,'Net Non-Newtonian Force :',NetNNForX,NetNNForY,NetNNForZ
  print*,'Gravity Force',grav_space_X,grav_space_Y,grav_space_Z
  print*,'Net Force :',NetNNForX+Newt_ForcX+grav_space_X,&
                       NetNNForY+Newt_ForcY+grav_space_Y,&
                       NetNNForZ+Newt_ForcZ+grav_space_Z
  call OutputForcesTorques(iTimeStep,20,'TorqueSpaceFrame.dat',&
  Newt_TorqX,Newt_TorqY,Newt_TorqZ,&
  Non_Newt_StrainTorqX_body,Non_Newt_StrainTorqY_body,Non_Newt_StrainTorqZ_body,&
  Non_Newt_PresTorqx_body,Non_Newt_PresTorqy_body,Non_Newt_PresTorqZ_body,&
  Elast_Tor_X_body,Elast_Tor_Y_body,Elast_Tor_Z_body)
  ! call VelocityDecompositions(& !Uses body frame forces
  ! Elast_For_x_body,Elast_For_y_body,Elast_For_z_body,&
  ! Non_Newt_StrainForcX_body+Non_Newt_PresForcx_body,&
  ! Non_Newt_StrainForcY_body+Non_Newt_PresForcy_body,&
  ! Non_Newt_StrainForcZ_body+Non_Newt_PresForcz_body,&
  ! iTimeStep)


  print*,'-------------------------- Torques in Space Frame -----------------------------------------------'
  print*,'Newtonian Torque :',Newt_TorqX,Newt_TorqY,Newt_TorqZ
  print*,'Non-Newtonian Strain Torque :',Non_Newt_StrainTorqX_body,Non_Newt_StrainTorqY_body,Non_Newt_StrainTorqZ_body
  print*,'Non-Newtonian Pressure Torque :',Non_Newt_PresTorqx_body,Non_Newt_PresTorqy_body,Non_Newt_PresTorqZ_body
  print*,'Polymer Torque :',Elast_Tor_X_body,Elast_Tor_Y_body,Elast_Tor_Z_body
  print*,'Net-Non Newtonian Torque :',NetNNTorX,NetNNTorY,NetNNTorZ
  print*,'Net Torque :',NetNNTorX+Newt_TorqX,&
                        NetNNTorY+Newt_TorqY,&
                        NetNNTorZ+Newt_TorqZ
  print*,'----------------------------------------------------------------------------------------------------------'
  call OutputForcesTorques(iTimeStep,19,'ForceSpaceFrame.dat',&
  Newt_ForcX,Newt_ForcY,Newt_ForcZ,&
  Non_Newt_StrainForcX_body,Non_Newt_StrainForcY_body,Non_Newt_StrainForcZ_body,&
  Non_Newt_PresForcx_body,Non_Newt_PresForcy_body,Non_Newt_PresForcZ_body,&
  Elast_For_X_body,Elast_For_Y_body,Elast_For_Z_body)
  ! call RotationRates(Elast_Tor_X_body,Elast_Tor_Y_body,Elast_Tor_Z_body,&
  !                    NetNNTorX,NetNNTorY,NetNNTorZ,iTimeStep)
  endif
end subroutine Output_Kinetics

subroutine VelocityDecompositions(&
Elast_For_x,Elast_For_y,Elast_For_z,&
PISF_X,PISF_Y,PISF_Z,nf)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),intent(in):: Elast_For_x,Elast_For_y,Elast_For_z
  real(8),intent(in):: PISF_X,PISF_Y,PISF_Z
  integer,intent(in):: nf
  real(8) :: U_Stokes,V_Stokes,W_Stokes
  real(8) :: U_Elast,V_Elast,W_Elast,U_PIST,V_PIST,W_PIST

  U_Stokes=Mobility_Force(1,1)*grav_body_X+Mobility_Force(1,2)*grav_body_Y+Mobility_Force(1,3)*grav_body_Z
  V_Stokes=Mobility_Force(2,1)*grav_body_X+Mobility_Force(2,2)*grav_body_Y+Mobility_Force(2,3)*grav_body_Z
  W_Stokes=Mobility_Force(3,1)*grav_body_X+Mobility_Force(3,2)*grav_body_Y+Mobility_Force(3,3)*grav_body_Z

  U_Elast=Mobility_Force(1,1)*Elast_For_X+Mobility_Force(1,2)*Elast_For_Y+Mobility_Force(1,3)*Elast_For_Z
  V_Elast=Mobility_Force(2,1)*Elast_For_X+Mobility_Force(2,2)*Elast_For_Y+Mobility_Force(2,3)*Elast_For_Z
  W_Elast=Mobility_Force(3,1)*Elast_For_X+Mobility_Force(3,2)*Elast_For_Y+Mobility_Force(3,3)*Elast_For_Z

  U_PIST=Mobility_Force(1,1)*PISF_X+Mobility_Force(1,2)*PISF_Y+Mobility_Force(1,3)*PISF_Z
  V_PIST=Mobility_Force(2,1)*PISF_X+Mobility_Force(2,2)*PISF_Y+Mobility_Force(2,3)*PISF_Z
  W_PIST=Mobility_Force(3,1)*PISF_X+Mobility_Force(3,2)*PISF_Y+Mobility_Force(3,3)*PISF_Z

  call RotateVectorSpace(U_Stokes,V_Stokes,W_Stokes)
  U_Stokes=U_Stokes+U_far_Imposed
  V_Stokes=V_Stokes+V_far_Imposed
  W_Stokes=W_Stokes+W_far_Imposed
  call RotateVectorSpace(U_Elast,V_Elast,W_Elast)
  call RotateVectorSpace(U_PIST,V_PIST,W_PIST)
  print*,'-------------------------- Velocities -----------------------------------------------'
  print*,'Stokes:',U_Stokes,V_Stokes,W_Stokes
  print*,'Elastic:',U_Elast,V_Elast,W_Elast
  print*,'PIST:',U_PIST,V_PIST,W_PIST
  print*,'Net:',U_Stokes+U_Elast+U_PIST,V_Stokes+V_Elast+V_PIST,W_Stokes+W_Elast+W_PIST
  call OutputVelocities(nf,U_Stokes,V_Stokes,W_Stokes,&
                        U_Elast,V_Elast,W_Elast,U_PIST,V_PIST,W_PIST)
end subroutine VelocityDecompositions

subroutine RotationRates(Elast_Toq_x,Elast_Toq_y,Elast_Toq_z,&
  PIST_X,PIST_Y,PIST_Z,nf)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'

  real(8),intent(in):: Elast_Toq_x,Elast_Toq_y,Elast_Toq_z

  real(8),intent(in):: PIST_X,PIST_Y,PIST_Z

  integer,intent(in):: nf
  real(8) :: p1,p2,p3

  real(8) :: p1dot_JeffRate,p2dot_JeffRate,p3dot_JeffRate
  real(8) :: p1dot_ElastRate,p2dot_ElastRate,p3dot_ElastRate
  real(8) :: p1dot_PISTRate,p2dot_PISTRate,p3dot_PISTRate
  real(8) :: c_zeta,C,BR,pi

  pi=datan(1.d0)*4.d0

  p1=RotMat31;  p2=RotMat32;  p3=RotMat33

  p1dot_JeffRate=p2/2.d0+(Asratio**2-1.d0)/(Asratio**2+1.d0)*(p2/2.d0-p1**2*p2)
  p2dot_JeffRate=-1.d0*p1/2.d0+(Asratio**2-1.d0)/(Asratio**2+1.d0)*(p1/2.d0-p2**2*p1)
  p3dot_JeffRate=-1.d0*(Asratio**2-1.d0)/(Asratio**2+1.d0)*p1*p2*p3

  C =dsqrt(Asratio**2-1.d0)*atanh(dsqrt(Asratio**2-1)/Asratio)
  BR=dsqrt(Asratio**2-1.d0)*(Asratio**2+1.d0)/(4.d0*(-2.d0*C*Asratio**2+C+Asratio**3-Asratio))
  c_zeta=-64.d0*pi/3.d0*(dsqrt(Asratio**2-1.d0))**3

  p1dot_ElastRate=(Elast_Toq_Y*p3-Elast_Toq_Z*p2)/(c_zeta*BR)
  p2dot_ElastRate=(Elast_Toq_Z*p1-Elast_Toq_X*p3)/(c_zeta*BR)
  p3dot_ElastRate=(Elast_Toq_X*p2-Elast_Toq_Y*p1)/(c_zeta*BR)

  p1dot_PISTRate=(PIST_Y*p3-PIST_Z*p2)/(c_zeta*BR)
  p2dot_PISTRate=(PIST_Z*p1-PIST_X*p3)/(c_zeta*BR)
  p3dot_PISTRate=(PIST_X*p2-PIST_Y*p1)/(c_zeta*BR)

  ! print*,'-------------------------- Rotation Rates -----------------------------------------------'
  ! print*,'Jeffery Rate:',p1dot_JeffRate,p2dot_JeffRate,p3dot_JeffRate
  ! print*,'Elastic Rate :',p1dot_ElastRate,p2dot_ElastRate,p3dot_ElastRate
  ! print*,'PIST Rate:',p1dot_PISTRate,p2dot_PISTRate,p3dot_PISTRate
  ! print*,'Net Rate:',p1dot_JeffRate+p1dot_ElastRate+p1dot_PISTRate,&
  !                    p2dot_JeffRate+p2dot_ElastRate+p2dot_PISTRate,&
  !                    p3dot_JeffRate+p3dot_ElastRate+p3dot_PISTRate
  ! print*,'----------------------------------------------------------------------------------------------------------'

  ! call OutputRotationRates(nf,p1dot_JeffRate,p2dot_JeffRate,p3dot_JeffRate,&
  !                          p1dot_ElastRate,p2dot_ElastRate,p3dot_ElastRate,&
  !                          p1dot_PISTRate,p2dot_PISTRate,p3dot_PISTRate,&
  !                          p1,p2,p3,c_zeta*BR)

end subroutine RotationRates

subroutine OutputPIST_(nf,num_rad_store,charin,filename,&
  rad_store,Pist_minor_rad_X,Pist_minor_rad_Y,Pist_minor_rad_Z)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::nf,num_rad_store,charin
  character(len=charin),intent(in)::filename
  real(8),dimension(1:num_rad_store),intent(in):: rad_store,Pist_minor_rad_X,Pist_minor_rad_Y,Pist_minor_rad_Z
  character(len=200) :: prefixTime
  integer :: err,unt,ii
  logical           :: file_opened
  !print*,'OutputPIST',nf
    WRITE(prefixTime,'(4A)') trim(out_path),'/',filename,'.dat'
    unt=99
    inquire(unit=unt, opened=file_opened)
    do while (file_opened .and. unt /= 0)
      unt = unt - 1
      inquire(unit=unt, opened=file_opened)
    end do
    if (nf.eq.0) then
      open(unit=unt, file=prefixTime, form="FORMATTED", status="replace", &
      action="write", iostat=err)
    else
      open(unit=unt, file=prefixTime, form="FORMATTED", position="append", &
      action="write", iostat=err)
    endif
    do ii=1,num_rad_store
      write(unit=unt,fmt='(50es17.6e3)') time,rad_store(ii),&
      Pist_minor_rad_X(ii),Pist_minor_rad_Y(ii),Pist_minor_rad_Z(ii)
    end do
    close(unit=unt)
end subroutine OutputPIST_


subroutine outputStresslet(nf,out_path_)
  use module_grid
  use module_rheology
  use module_MPI
  implicit none
  integer, intent(in) ::nf
  character(len=200),intent(in):: out_path_
  character(len=200) :: prefix1,prefix2,prefix3,prefix4,prefix5,prefix6
  integer :: err,unt
  logical           :: file_opened

  WRITE(prefix1,'(2A)') trim(out_path_),'/UndistStresslets.dat'
  WRITE(prefix2,'(2A)') trim(out_path_),'/ElasticStresslets.dat'
  WRITE(prefix3,'(2A)') trim(out_path_),'/NewtonianStresslets.dat'
  WRITE(prefix5,'(2A)') trim(out_path_),'/NonNewtonianViscousStresslets.dat'
  WRITE(prefix6,'(2A)') trim(out_path_),'/NonNewtonianPressureStresslets.dat'
  unt=99
  inquire(unit=unt, opened=file_opened)
  do while (file_opened .and. unt /= 0)
    unt = unt - 1
    inquire(unit=unt, opened=file_opened)
  end do
  if (nf.eq.0) then
    open(unit=unt, file=prefix1, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix1, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  ElastStress11_U0_Stresslet,ElastStress22_U0_Stresslet,ElastStress33_U0_Stresslet,&
  ElastStress12_U0_Stresslet,ElastStress13_U0_Stresslet,ElastStress23_U0_Stresslet
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix2, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix2, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  Elastic_Stresslet_11,Elastic_Stresslet_22,Elastic_Stresslet_33,&
  Elastic_Stresslet_12,Elastic_Stresslet_13,Elastic_Stresslet_23
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix3, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix3, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  Stresslet_11_Newt,Stresslet_22_Newt,Stresslet_33_Newt,&
  Stresslet_12_Newt,Stresslet_13_Newt,Stresslet_23_Newt
  close(unit=unt)
  if (nf.eq.0) then
    open(unit=unt, file=prefix5, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix5, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  Visc_Stresslet_11_NonNewt,Visc_Stresslet_22_NonNewt,Visc_Stresslet_33_NonNewt,&
  Visc_Stresslet_12_NonNewt,Visc_Stresslet_13_NonNewt,Visc_Stresslet_23_NonNewt
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix6, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix6, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  Pres_Stresslet_11_NonNewt,Pres_Stresslet_22_NonNewt,Pres_Stresslet_33_NonNewt,&
  Pres_Stresslet_12_NonNewt,Pres_Stresslet_13_NonNewt,Pres_Stresslet_23_NonNewt
  close(unit=unt)

end subroutine outputStresslet

subroutine outputPIPSgaussRegions(nf,out_path_)
  use module_grid
  use module_rheology
  use module_MPI
  implicit none
  integer, intent(in) ::nf
  character(len=200),intent(in):: out_path_
  character(len=200) :: prefix0,prefix1,prefix2,prefix3,prefix4,prefix5,prefix6,prefix7
  character(len=200) :: prefix1b,prefix2b,prefix3b,prefix4b,prefix5b,prefix6b,prefix7b
  integer :: err,unt
  logical           :: file_opened

  WRITE(prefix0,'(2A)') trim(out_path_),'/PIPSGaussParticle.dat'

  WRITE(prefix1,'(2A)') trim(out_path_),'/PIPSGaussRegions1.dat'
  WRITE(prefix2,'(2A)') trim(out_path_),'/PIPSGaussRegions2.dat'
  WRITE(prefix3,'(2A)') trim(out_path_),'/PIPSGaussRegions3.dat'
  WRITE(prefix4,'(2A)') trim(out_path_),'/PIPSGaussRegions4.dat'
  WRITE(prefix5,'(2A)') trim(out_path_),'/PIPSGaussRegions5.dat'
  WRITE(prefix6,'(2A)') trim(out_path_),'/PIPSGaussRegions6.dat'
  WRITE(prefix7,'(2A)') trim(out_path_),'/PIPSGaussRegions7.dat'

  WRITE(prefix1b,'(2A)') trim(out_path_),'/PIPSGaussRegions1b.dat'
  WRITE(prefix2b,'(2A)') trim(out_path_),'/PIPSGaussRegions2b.dat'
  WRITE(prefix3b,'(2A)') trim(out_path_),'/PIPSGaussRegions3b.dat'
  WRITE(prefix4b,'(2A)') trim(out_path_),'/PIPSGaussRegions4b.dat'
  WRITE(prefix5b,'(2A)') trim(out_path_),'/PIPSGaussRegions5b.dat'
  WRITE(prefix6b,'(2A)') trim(out_path_),'/PIPSGaussRegions6b.dat'
  WRITE(prefix7b,'(2A)') trim(out_path_),'/PIPSGaussRegions7b.dat'
  unt=99
  inquire(unit=unt, opened=file_opened)
  do while (file_opened .and. unt /= 0)
    unt = unt - 1
    inquire(unit=unt, opened=file_opened)
  end do

  if (nf.eq.0) then
    open(unit=unt, file=prefix0, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix0, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,PIPSDeviat_Partl
  close(unit=unt)


  if (nf.eq.0) then
    open(unit=unt, file=prefix1, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix1, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_1,PIPSDeviat_Fluid_near_1,PIPSDeviat_Fluid_mid_1,PIPSDeviat_Fluid_far_1
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix2, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix2, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_2,PIPSDeviat_Fluid_near_2,PIPSDeviat_Fluid_mid_2,PIPSDeviat_Fluid_far_2
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix3, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix3, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_3,PIPSDeviat_Fluid_near_3,PIPSDeviat_Fluid_mid_3,PIPSDeviat_Fluid_far_3
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix4, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix4, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_4,PIPSDeviat_Fluid_near_4,PIPSDeviat_Fluid_mid_4,PIPSDeviat_Fluid_far_4
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix5, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix5, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_5,PIPSDeviat_Fluid_near_5,PIPSDeviat_Fluid_mid_5,PIPSDeviat_Fluid_far_5
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix6, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix6, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_6,PIPSDeviat_Fluid_near_6,PIPSDeviat_Fluid_mid_6,PIPSDeviat_Fluid_far_6
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix7, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix7, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_7,PIPSDeviat_Fluid_near_7,PIPSDeviat_Fluid_mid_7,PIPSDeviat_Fluid_far_7
  close(unit=unt)


  if (nf.eq.0) then
    open(unit=unt, file=prefix1b, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix1b, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_1b,PIPSDeviat_Fluid_near_1b,PIPSDeviat_Fluid_mid_1b,PIPSDeviat_Fluid_far_1b
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix2b, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix2b, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_2b,PIPSDeviat_Fluid_near_2b,PIPSDeviat_Fluid_mid_2b,PIPSDeviat_Fluid_far_2b
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix3b, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix3b, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_3b,PIPSDeviat_Fluid_near_3b,PIPSDeviat_Fluid_mid_3b,PIPSDeviat_Fluid_far_3b
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix4b, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix4b, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_4b,PIPSDeviat_Fluid_near_4b,PIPSDeviat_Fluid_mid_4b,PIPSDeviat_Fluid_far_4b
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix5b, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix5b, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_5b,PIPSDeviat_Fluid_near_5b,PIPSDeviat_Fluid_mid_5b,PIPSDeviat_Fluid_far_5b
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix6b, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix6b, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_6b,PIPSDeviat_Fluid_near_6b,PIPSDeviat_Fluid_mid_6b,PIPSDeviat_Fluid_far_6b
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix7b, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix7b, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_regions_7b,PIPSDeviat_Fluid_near_7b,PIPSDeviat_Fluid_mid_7b,PIPSDeviat_Fluid_far_7b
  close(unit=unt)

end subroutine outputPIPSgaussRegions


subroutine outputPIPSgauss2(nf,out_path_)
  use module_grid
  use module_rheology
  use module_MPI
  implicit none
  integer, intent(in) ::nf
  character(len=200),intent(in):: out_path_
  character(len=200) :: prefix0,prefix1
  integer :: err,unt
  logical           :: file_opened

  WRITE(prefix0,'(2A)') trim(out_path_),'/PIPS2GaussParticle.dat'

  WRITE(prefix1,'(2A)') trim(out_path_),'/PIPS2Gauss.dat'

  unt=99
  inquire(unit=unt, opened=file_opened)
  do while (file_opened .and. unt /= 0)
    unt = unt - 1
    inquire(unit=unt, opened=file_opened)
  end do

  if (nf.eq.0) then
    open(unit=unt, file=prefix0, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix0, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,PIPSDeviat_Partl2
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix1, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix1, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_1,PIPSDeviat_Fluid2_Only_StreamlineThresh_2,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_3,PIPSDeviat_Fluid2_Only_StreamlineThresh_4,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_5,PIPSDeviat_Fluid2_Only_StreamlineThresh_6,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_7
  close(unit=unt)

end subroutine outputPIPSgauss2

subroutine outputPIPSgaussGen(nf,out_path_)
  use module_grid
  use module_rheology
  use module_MPI
  implicit none
  integer, intent(in) ::nf
  character(len=200),intent(in):: out_path_
  character(len=200) :: prefix0,prefix1,prefix2,prefix3,prefix4,prefix5,prefix6,prefix7
  integer :: err,unt
  logical           :: file_opened

  WRITE(prefix0,'(2A)') trim(out_path_),'/PIPSGaussGenParticle.dat'

  WRITE(prefix1,'(2A)') trim(out_path_),'/PIPSGaussGenRegions1.dat'
  WRITE(prefix2,'(2A)') trim(out_path_),'/PIPSGaussGenRegions2.dat'
  WRITE(prefix3,'(2A)') trim(out_path_),'/PIPSGaussGenRegions3.dat'
  WRITE(prefix4,'(2A)') trim(out_path_),'/PIPSGaussGenRegions4.dat'
  WRITE(prefix5,'(2A)') trim(out_path_),'/PIPSGaussGenRegions5.dat'
  WRITE(prefix6,'(2A)') trim(out_path_),'/PIPSGaussGenRegions6.dat'
  WRITE(prefix7,'(2A)') trim(out_path_),'/PIPSGaussGenRegions7.dat'

  unt=99
  inquire(unit=unt, opened=file_opened)
  do while (file_opened .and. unt /= 0)
    unt = unt - 1
    inquire(unit=unt, opened=file_opened)
  end do

  if (nf.eq.0) then
    open(unit=unt, file=prefix0, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix0, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,PIPS11_Partl,PIPS22_Partl,PIPS33_Partl,&
                                          PIPS12_Partl,PIPS13_Partl,PIPS23_Partl
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix1, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix1, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_near_1,PIPS11_Fluid_mid_1,PIPS11_Fluid_far_1,&
  PIPS22_Fluid_near_1,PIPS22_Fluid_mid_1,PIPS22_Fluid_far_1,&
  PIPS33_Fluid_near_1,PIPS33_Fluid_mid_1,PIPS33_Fluid_far_1,&
  PIPS12_Fluid_near_1,PIPS12_Fluid_mid_1,PIPS12_Fluid_far_1,&
  PIPS13_Fluid_near_1,PIPS13_Fluid_mid_1,PIPS13_Fluid_far_1,&
  PIPS23_Fluid_near_1,PIPS23_Fluid_mid_1,PIPS23_Fluid_far_1
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix2, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix2, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_near_2,PIPS11_Fluid_mid_2,PIPS11_Fluid_far_2,&
  PIPS22_Fluid_near_2,PIPS22_Fluid_mid_2,PIPS22_Fluid_far_2,&
  PIPS33_Fluid_near_2,PIPS33_Fluid_mid_2,PIPS33_Fluid_far_2,&
  PIPS12_Fluid_near_2,PIPS12_Fluid_mid_2,PIPS12_Fluid_far_2,&
  PIPS13_Fluid_near_2,PIPS13_Fluid_mid_2,PIPS13_Fluid_far_2,&
  PIPS23_Fluid_near_2,PIPS23_Fluid_mid_2,PIPS23_Fluid_far_2
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix3, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix3, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_near_3,PIPS11_Fluid_mid_3,PIPS11_Fluid_far_3,&
  PIPS22_Fluid_near_3,PIPS22_Fluid_mid_3,PIPS22_Fluid_far_3,&
  PIPS33_Fluid_near_3,PIPS33_Fluid_mid_3,PIPS33_Fluid_far_3,&
  PIPS12_Fluid_near_3,PIPS12_Fluid_mid_3,PIPS12_Fluid_far_3,&
  PIPS13_Fluid_near_3,PIPS13_Fluid_mid_3,PIPS13_Fluid_far_3,&
  PIPS23_Fluid_near_3,PIPS23_Fluid_mid_3,PIPS23_Fluid_far_3
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix4, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix4, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_near_4,PIPS11_Fluid_mid_4,PIPS11_Fluid_far_4,&
  PIPS22_Fluid_near_4,PIPS22_Fluid_mid_4,PIPS22_Fluid_far_4,&
  PIPS33_Fluid_near_4,PIPS33_Fluid_mid_4,PIPS33_Fluid_far_4,&
  PIPS12_Fluid_near_4,PIPS12_Fluid_mid_4,PIPS12_Fluid_far_4,&
  PIPS13_Fluid_near_4,PIPS13_Fluid_mid_4,PIPS13_Fluid_far_4,&
  PIPS23_Fluid_near_4,PIPS23_Fluid_mid_4,PIPS23_Fluid_far_4
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix5, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix5, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_near_5,PIPS11_Fluid_mid_5,PIPS11_Fluid_far_5,&
  PIPS22_Fluid_near_5,PIPS22_Fluid_mid_5,PIPS22_Fluid_far_5,&
  PIPS33_Fluid_near_5,PIPS33_Fluid_mid_5,PIPS33_Fluid_far_5,&
  PIPS12_Fluid_near_5,PIPS12_Fluid_mid_5,PIPS12_Fluid_far_5,&
  PIPS13_Fluid_near_5,PIPS13_Fluid_mid_5,PIPS13_Fluid_far_5,&
  PIPS23_Fluid_near_5,PIPS23_Fluid_mid_5,PIPS23_Fluid_far_5
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix6, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix6, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_near_6,PIPS11_Fluid_mid_6,PIPS11_Fluid_far_6,&
  PIPS22_Fluid_near_6,PIPS22_Fluid_mid_6,PIPS22_Fluid_far_6,&
  PIPS33_Fluid_near_6,PIPS33_Fluid_mid_6,PIPS33_Fluid_far_6,&
  PIPS12_Fluid_near_6,PIPS12_Fluid_mid_6,PIPS12_Fluid_far_6,&
  PIPS13_Fluid_near_6,PIPS13_Fluid_mid_6,PIPS13_Fluid_far_6,&
  PIPS23_Fluid_near_6,PIPS23_Fluid_mid_6,PIPS23_Fluid_far_6
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix7, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix7, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_near_7,PIPS11_Fluid_mid_7,PIPS11_Fluid_far_7,&
  PIPS22_Fluid_near_7,PIPS22_Fluid_mid_7,PIPS22_Fluid_far_7,&
  PIPS33_Fluid_near_7,PIPS33_Fluid_mid_7,PIPS33_Fluid_far_7,&
  PIPS12_Fluid_near_7,PIPS12_Fluid_mid_7,PIPS12_Fluid_far_7,&
  PIPS13_Fluid_near_7,PIPS13_Fluid_mid_7,PIPS13_Fluid_far_7,&
  PIPS23_Fluid_near_7,PIPS23_Fluid_mid_7,PIPS23_Fluid_far_7
  close(unit=unt)

end subroutine outputPIPSgaussGen

subroutine outputPIPSgaussGen2(nf,out_path_)
  use module_grid
  use module_rheology
  use module_MPI
  implicit none
  integer, intent(in) ::nf
  character(len=200),intent(in):: out_path_
  character(len=200) :: prefix0,prefix1,prefix2,prefix3,prefix4,prefix5,prefix6,prefix7
  integer :: err,unt
  logical           :: file_opened

  WRITE(prefix0,'(2A)') trim(out_path_),'/PIPSGaussGen2Particle.dat'

  WRITE(prefix1,'(2A)') trim(out_path_),'/PIPSGaussGen2Regions1.dat'
  WRITE(prefix2,'(2A)') trim(out_path_),'/PIPSGaussGen2Regions2.dat'
  WRITE(prefix3,'(2A)') trim(out_path_),'/PIPSGaussGen2Regions3.dat'
  WRITE(prefix4,'(2A)') trim(out_path_),'/PIPSGaussGen2Regions4.dat'
  WRITE(prefix5,'(2A)') trim(out_path_),'/PIPSGaussGen2Regions5.dat'
  WRITE(prefix6,'(2A)') trim(out_path_),'/PIPSGaussGen2Regions6.dat'
  WRITE(prefix7,'(2A)') trim(out_path_),'/PIPSGaussGen2Regions7.dat'

  unt=99
  inquire(unit=unt, opened=file_opened)
  do while (file_opened .and. unt /= 0)
    unt = unt - 1
    inquire(unit=unt, opened=file_opened)
  end do

  if (nf.eq.0) then
    open(unit=unt, file=prefix0, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix0, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,PIPS11_Partl_2,PIPS22_Partl_2,PIPS33_Partl_2,&
                                          PIPS12_Partl_2,PIPS13_Partl_2,PIPS23_Partl_2
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix1, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix1, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_2_near_1,PIPS11_Fluid_2_mid_1,PIPS11_Fluid_2_far_1,&
  PIPS22_Fluid_2_near_1,PIPS22_Fluid_2_mid_1,PIPS22_Fluid_2_far_1,&
  PIPS33_Fluid_2_near_1,PIPS33_Fluid_2_mid_1,PIPS33_Fluid_2_far_1,&
  PIPS12_Fluid_2_near_1,PIPS12_Fluid_2_mid_1,PIPS12_Fluid_2_far_1,&
  PIPS13_Fluid_2_near_1,PIPS13_Fluid_2_mid_1,PIPS13_Fluid_2_far_1,&
  PIPS23_Fluid_2_near_1,PIPS23_Fluid_2_mid_1,PIPS23_Fluid_2_far_1
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix2, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix2, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_2_near_2,PIPS11_Fluid_2_mid_2,PIPS11_Fluid_2_far_2,&
  PIPS22_Fluid_2_near_2,PIPS22_Fluid_2_mid_2,PIPS22_Fluid_2_far_2,&
  PIPS33_Fluid_2_near_2,PIPS33_Fluid_2_mid_2,PIPS33_Fluid_2_far_2,&
  PIPS12_Fluid_2_near_2,PIPS12_Fluid_2_mid_2,PIPS12_Fluid_2_far_2,&
  PIPS13_Fluid_2_near_2,PIPS13_Fluid_2_mid_2,PIPS13_Fluid_2_far_2,&
  PIPS23_Fluid_2_near_2,PIPS23_Fluid_2_mid_2,PIPS23_Fluid_2_far_2
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix3, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix3, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_2_near_3,PIPS11_Fluid_2_mid_3,PIPS11_Fluid_2_far_3,&
  PIPS22_Fluid_2_near_3,PIPS22_Fluid_2_mid_3,PIPS22_Fluid_2_far_3,&
  PIPS33_Fluid_2_near_3,PIPS33_Fluid_2_mid_3,PIPS33_Fluid_2_far_3,&
  PIPS12_Fluid_2_near_3,PIPS12_Fluid_2_mid_3,PIPS12_Fluid_2_far_3,&
  PIPS13_Fluid_2_near_3,PIPS13_Fluid_2_mid_3,PIPS13_Fluid_2_far_3,&
  PIPS23_Fluid_2_near_3,PIPS23_Fluid_2_mid_3,PIPS23_Fluid_2_far_3
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix4, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix4, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_2_near_4,PIPS11_Fluid_2_mid_4,PIPS11_Fluid_2_far_4,&
  PIPS22_Fluid_2_near_4,PIPS22_Fluid_2_mid_4,PIPS22_Fluid_2_far_4,&
  PIPS33_Fluid_2_near_4,PIPS33_Fluid_2_mid_4,PIPS33_Fluid_2_far_4,&
  PIPS12_Fluid_2_near_4,PIPS12_Fluid_2_mid_4,PIPS12_Fluid_2_far_4,&
  PIPS13_Fluid_2_near_4,PIPS13_Fluid_2_mid_4,PIPS13_Fluid_2_far_4,&
  PIPS23_Fluid_2_near_4,PIPS23_Fluid_2_mid_4,PIPS23_Fluid_2_far_4
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix5, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix5, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_2_near_5,PIPS11_Fluid_2_mid_5,PIPS11_Fluid_2_far_5,&
  PIPS22_Fluid_2_near_5,PIPS22_Fluid_2_mid_5,PIPS22_Fluid_2_far_5,&
  PIPS33_Fluid_2_near_5,PIPS33_Fluid_2_mid_5,PIPS33_Fluid_2_far_5,&
  PIPS12_Fluid_2_near_5,PIPS12_Fluid_2_mid_5,PIPS12_Fluid_2_far_5,&
  PIPS13_Fluid_2_near_5,PIPS13_Fluid_2_mid_5,PIPS13_Fluid_2_far_5,&
  PIPS23_Fluid_2_near_5,PIPS23_Fluid_2_mid_5,PIPS23_Fluid_2_far_5
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix6, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix6, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_2_near_6,PIPS11_Fluid_2_mid_6,PIPS11_Fluid_2_far_6,&
  PIPS22_Fluid_2_near_6,PIPS22_Fluid_2_mid_6,PIPS22_Fluid_2_far_6,&
  PIPS33_Fluid_2_near_6,PIPS33_Fluid_2_mid_6,PIPS33_Fluid_2_far_6,&
  PIPS12_Fluid_2_near_6,PIPS12_Fluid_2_mid_6,PIPS12_Fluid_2_far_6,&
  PIPS13_Fluid_2_near_6,PIPS13_Fluid_2_mid_6,PIPS13_Fluid_2_far_6,&
  PIPS23_Fluid_2_near_6,PIPS23_Fluid_2_mid_6,PIPS23_Fluid_2_far_6
  close(unit=unt)

  if (nf.eq.0) then
    open(unit=unt, file=prefix7, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefix7, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(50es17.6e3)') time-deltat,&
  PIPS11_Fluid_2_near_7,PIPS11_Fluid_2_mid_7,PIPS11_Fluid_2_far_7,&
  PIPS22_Fluid_2_near_7,PIPS22_Fluid_2_mid_7,PIPS22_Fluid_2_far_7,&
  PIPS33_Fluid_2_near_7,PIPS33_Fluid_2_mid_7,PIPS33_Fluid_2_far_7,&
  PIPS12_Fluid_2_near_7,PIPS12_Fluid_2_mid_7,PIPS12_Fluid_2_far_7,&
  PIPS13_Fluid_2_near_7,PIPS13_Fluid_2_mid_7,PIPS13_Fluid_2_far_7,&
  PIPS23_Fluid_2_near_7,PIPS23_Fluid_2_mid_7,PIPS23_Fluid_2_far_7
  close(unit=unt)

end subroutine outputPIPSgaussGen2

subroutine OutputVTS(out_path_)
use VTS
use module_grid
use module_MPI
implicit none
include 'mpif.h'
type(VTS_file_handle) :: fd,fdSurf
character(len=200),intent(in):: out_path_
character(len=200) :: prefix,prefixsurf,prefixTime,prefixALL,prefixALLSurf
integer :: err,kkk,NyLocPresPAD,NxLocPresPAD,unt
real(8),dimension(:),allocatable :: xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_,zcartbody1_Pgrid_pad_
real(8),dimension(:),allocatable :: p_local_pad_,uonp_local_pad_, vonp_local_pad_, wonp_local_pad_,pressurf,p_local_mod
real(8),dimension(:),allocatable :: localDe_local_,localDe_local_pad_,Polystretchdiff_pad_
real(8),dimension(:),allocatable :: V11_,V22_,V33_,V12_,V13_,V23_
real(8),dimension(:),allocatable :: V11_pad_,V22_pad_,V33_pad_,V12_pad_,V13_pad_,V23_pad_
real(8),dimension(:),allocatable :: E11_pad_,E22_pad_,E33_pad_,E12_pad_,E13_pad_,E23_pad_
logical           :: file_opened
if (outputvtsfile.eq.1) then
WRITE(prefix,'(2A,I5.5)') trim(out_path_),'/VelPresElasticData',counterVTSOUT
WRITE(prefixsurf,'(2A,I5.5)') trim(out_path_),'/VelPresElasticSurface',counterVTSOUT
WRITE(prefixTime,'(2A,I5.5)') trim(out_path_),'/TimeSeries.dat'
WRITE(prefixALL,'(2A)') trim(out_path_),'/FullSeries'
WRITE(prefixALLSurf,'(2A)') trim(out_path_),'/SurfFullSeries'

call VTS_open_file(prefix, IRANK, NPROC,  fd)
NyLocPresPAD=NyLocPres
NxLocPresPAD=NxLocPres
if(iny.lt.NProcY) NyLocPresPAD=NyLocPresPAD+1
if(inx.lt.NProcX) NxLocPresPAD=NxLocPresPAD+1
allocate(xcartbody1_Pgrid_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
allocate(ycartbody1_Pgrid_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
allocate(zcartbody1_Pgrid_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
call PadValues(xcartbody1_Pgrid,xcartbody1_Pgrid_pad_,NyLocPresPAD,NxLocPresPAD)
call PadValues(ycartbody1_Pgrid,ycartbody1_Pgrid_pad_,NyLocPresPAD,NxLocPresPAD)
call PadValues(zcartbody1_Pgrid,zcartbody1_Pgrid_pad_,NyLocPresPAD,NxLocPresPAD)
call VTS_write_mesh_3d(fd, "xyzData",&
 xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_, zcartbody1_Pgrid_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)

if (IRANK.eq.0) then
  unt=99
  inquire(unit=unt, opened=file_opened)
  do while (file_opened .and. unt /= 0)
    unt = unt - 1
    inquire(unit=unt, opened=file_opened)
  end do
  if (counterVTSOUT.eq.0) then
    open(unit=unt, file=prefixTime, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefixTime, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(I5.5,50es17.6e3)') counterVTSOUT,time-deltat
  close(unit=unt)
endif
! counterVTSOUT=counterVTSOUT+1

! if (outputpressurevts.eq.1) then
! allocate(pressurf(1:NyLocPres*NzLocPres))
! allocate(p_local_mod(1:local_length_Pres))
! call PtoSurfUgrid(LagOrderLapX,p_local_Newt+p_local_NonNewt,pressurf)
! p_local_mod=p_local_Newt+p_local_NonNewt
! p_local_mod(1:NyLocPres*NzLocPres)=pressurf
! allocate(p_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
! call PadValues(p_local_mod,p_local_pad_,NyLocPresPAD,NxLocPresPAD)
! call VTS_write_scalar_3d(fd, "Pressure", p_local_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
! endif

if (outputvelocityvts.eq.1) then
allocate(uonp_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
allocate(vonp_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
allocate(wonp_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
call PadValues(uonp_local,uonp_local_pad_,NyLocPresPAD,NxLocPresPAD)
call PadValues(vonp_local,vonp_local_pad_,NyLocPresPAD,NxLocPresPAD)
call PadValues(wonp_local,wonp_local_pad_,NyLocPresPAD,NxLocPresPAD)
call VTS_write_vector_3d(fd, "Velocity",&
 uonp_local_pad_, vonp_local_pad_, wonp_local_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
endif

if (outputlocalDevts.eq.1) then
allocate(localDe_local_(1:local_length_pres))
allocate(localDe_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
localDe_local_= dsqrt( (dudx_local**2+dvdy_local**2+dwdz_local**2+&
0.5d0*((dvdx_local+dudy_local)**2+(dwdx_local+dudz_local)**2+(dwdy_local+dvdz_local)**2))/&
(FardudxBody**2+FardvdyBody**2+FardwdzBody**2+&
0.5d0*((FardvdxBody+FardudyBody)**2+(FardwdxBody+FardudzBody)**2+(FardwdyBody+FardvdzBody)**2)) )-1.d0
call PadValues(localDe_local_,localDe_local_pad_,NyLocPresPAD,NxLocPresPAD)
call VTS_write_scalar_3d(fd, "LocalDe", localDe_local_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
endif

if (outputpolystretchvts.eq.1) then
  allocate(Polystretchdiff_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  call PadValues(Polystretchdiff,Polystretchdiff_pad_,NyLocPresPAD,NxLocPresPAD)
  call VTS_write_scalar_3d(fd, "Polystretchdiff", Polystretchdiff_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
endif

if (outputviscousstressvts.eq.1) then
  allocate(V11_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V22_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V33_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V12_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V13_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V23_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  V11_=mu2*(2.d0*dudx_local);
  V22_=mu2*(2.d0*dvdy_local);
  V33_=mu2*(2.d0*dwdz_local);
  V12_=mu2*(dvdx_local+dudy_local);
  V13_=mu2*(dwdx_local+dudz_local);
  V23_=mu2*(dvdz_local+dwdy_local);
  allocate(V11_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V22_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V33_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V12_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V13_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V23_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  call PadValues(V11_,V11_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V22_,V22_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V33_,V33_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V12_,V12_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V13_,V13_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V23_,V23_pad_,NyLocPresPAD,NxLocPresPAD)
  deallocate(V11_,V22_,V33_,V12_,V13_,V23_)
endif

if (outputpolymerstressvts.eq.1) then
  allocate(E11_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E22_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E33_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E12_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E13_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E23_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  call PadValues(ElastStress11,E11_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress22,E22_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress33,E33_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress12,E12_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress13,E13_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress23,E23_pad_,NyLocPresPAD,NxLocPresPAD)
endif

call VTS_close_file(fd)
call VTS_collect_file(fd,counterVTSOUT-1,time-deltat)
call VTS_collect_file_all(fd,prefixALL,counterVTSOUT-1,time-deltat,NPROC,irank)

if (inx.eq.1) then
  call VTS_open_file(prefixsurf, iny-1, NprocY,  fdSurf)
  call VTS_write_mesh_3d(fdSurf,  "xyzDataSurf",&
  xcartbody1_Pgrid_pad_(1:NyLocPresPAD*(NzLocPres-1)),&
  ycartbody1_Pgrid_pad_(1:NyLocPresPAD*(NzLocPres-1)),&
  zcartbody1_Pgrid_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  if (outputpressurevts.eq.1) call VTS_write_scalar_3d(fdSurf, "PressureSurf",&
  p_local_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  if (outputlocalDevts.eq.1) call VTS_write_scalar_3d(fdSurf, "LocalDeSurf",&
  localDe_local_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  if (outputpolystretchvts.eq.1) call VTS_write_scalar_3d(fdSurf, "PolystretchdiffSurf",&
  Polystretchdiff_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  if (outputviscousstressvts.eq.1) then
    call VTS_write_scalar_3d(fdSurf, "Visc11Surf",&
    V11_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc22Surf",&
    V22_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc33Surf",&
    V33_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc12Surf",&
    V12_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc13Surf",&
    V13_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc23Surf",&
    V23_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  endif
  if (outputpolymerstressvts.eq.1) then
    call VTS_write_scalar_3d(fdSurf, "Elast11Surf",&
    E11_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast22Surf",&
    E22_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast33Surf",&
    E33_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast12Surf",&
    E12_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast13Surf",&
    E13_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast23Surf",&
    E23_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  endif
  call VTS_close_file(fdSurf)
  call VTS_collect_file(fdSurf,counterVTSOUT-1,time-deltat)
  call VTS_collect_file_all(fdSurf,prefixALLSurf,counterVTSOUT-1,time-deltat,NprocY,irank)
endif

deallocate(xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_,zcartbody1_Pgrid_pad_)
if (outputpressurevts.eq.1) deallocate(p_local_pad_,pressurf,p_local_mod)
if (outputvelocityvts.eq.1) deallocate(uonp_local_pad_, vonp_local_pad_, wonp_local_pad_)
if (outputlocalDevts.eq.1) deallocate(localDe_local_,localDe_local_pad_)
if (outputpolystretchvts.eq.1) deallocate(Polystretchdiff_pad_)
if (outputviscousstressvts.eq.1) deallocate(V11_pad_,V22_pad_,V33_pad_,V12_pad_,V13_pad_,V23_pad_)
if (outputpolymerstressvts.eq.1) deallocate(E11_pad_,E22_pad_,E33_pad_,E12_pad_,E13_pad_,E23_pad_)
endif
end subroutine OutputVTS


subroutine OutputVTSRotate(out_path_)
use VTS
use module_grid
use module_MPI
implicit none
include 'mpif.h'
type(VTS_file_handle) :: fd,fdSurf
character(len=200),intent(in):: out_path_
character(len=200) :: prefix,prefixsurf,prefixTime,prefixALL,prefixALLSurf
integer :: err,kkk,NyLocPresPAD,NxLocPresPAD,unt
real(8),dimension(:),allocatable :: xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_,zcartbody1_Pgrid_pad_,xi2_pad_,xi3_pad_
real(8),dimension(:),allocatable :: p_local_pad_,p_local_pad_NN_,pressurf,p_local_mod
real(8),dimension(:),allocatable :: uonp_local_pad_, vonp_local_pad_, wonp_local_pad_
real(8),dimension(:),allocatable :: localDe_local_,localDe_local_pad_,Polystretchdiff_pad_
real(8),dimension(:),allocatable :: V11_,V22_,V33_,V12_,V13_,V23_
real(8),dimension(:),allocatable :: V11_pad_,V22_pad_,V33_pad_,V12_pad_,V13_pad_,V23_pad_,n_Visc_n_
real(8),dimension(:),allocatable :: E11_pad_,E22_pad_,E33_pad_,E12_pad_,E13_pad_,E23_pad_,n_Elas_n_
logical           :: file_opened
if (outputvtsfile.eq.1) then
WRITE(prefix,'(2A,I5.5)') trim(out_path_),'/VelPresElasticData',counterVTSOUT
WRITE(prefixsurf,'(2A,I5.5)') trim(out_path_),'/VelPresElasticSurface',counterVTSOUT
WRITE(prefixTime,'(2A)') trim(out_path_),'/TimeSeries.dat'
WRITE(prefixALL,'(2A)') trim(out_path_),'/FullSeries'
WRITE(prefixALLSurf,'(2A)') trim(out_path_),'/SurfFullSeries'

call VTS_open_file(prefix, IRANK, NPROC,  fd)
NyLocPresPAD=NyLocPres
NxLocPresPAD=NxLocPres
if(iny.lt.NProcY) NyLocPresPAD=NyLocPresPAD+1
if(inx.lt.NProcX) NxLocPresPAD=NxLocPresPAD+1
allocate(xcartbody1_Pgrid_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
allocate(ycartbody1_Pgrid_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
allocate(zcartbody1_Pgrid_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))


allocate(xi2_pad_(1:NyLocPresPAD), xi3_pad_(1:Nz-1))
if(iny.lt.NProcY) xi2_pad_=y(min_index_Ny_pres:max_index_Ny_pres+1)
if(iny.eq.NProcY) xi2_pad_=y(min_index_Ny_pres:max_index_Ny_pres)
xi3_pad_=z(2:Nz)

call PadValues(xcartbody1_Pgrid,xcartbody1_Pgrid_pad_,NyLocPresPAD,NxLocPresPAD)
call PadValues(ycartbody1_Pgrid,ycartbody1_Pgrid_pad_,NyLocPresPAD,NxLocPresPAD)
call PadValues(zcartbody1_Pgrid,zcartbody1_Pgrid_pad_,NyLocPresPAD,NxLocPresPAD)

call RotateGridSpace(xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_,zcartbody1_Pgrid_pad_,&
                     NyLocPresPAD,NxLocPresPAD)

call VTS_write_mesh_3d(fd, "xyzData",&
 xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_, zcartbody1_Pgrid_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)

if (IRANK.eq.0) then
  unt=99
  inquire(unit=unt, opened=file_opened)
  do while (file_opened .and. unt /= 0)
    unt = unt - 1
    inquire(unit=unt, opened=file_opened)
  end do
  if (counterVTSOUT.eq.0) then
    open(unit=unt, file=prefixTime, form="FORMATTED", status="replace", &
    action="write", iostat=err)
  else
    open(unit=unt, file=prefixTime, form="FORMATTED", position="append", &
    action="write", iostat=err)
  endif
  write(unit=unt,fmt='(I5.5,50es17.6e3)') counterVTSOUT,time-deltat
  close(unit=unt)
endif
! counterVTSOUT=counterVTSOUT+1

if (outputpressurevts.eq.1) then
allocate(pressurf(1:NyLocPres*NzLocPres))
allocate(p_local_mod(1:local_length_Pres))
call PtoSurfUgrid(LagOrderLapX,p_local_Newt,pressurf)
p_local_mod=p_local_Newt
p_local_mod(1:NyLocPres*NzLocPres)=pressurf
allocate(p_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
call PadValues(p_local_mod,p_local_pad_,NyLocPresPAD,NxLocPresPAD)
call VTS_write_scalar_3d(fd, "PressureNewtonian", p_local_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)

call PtoSurfUgrid(LagOrderLapX,p_local_NonNewt,pressurf)
p_local_mod=p_local_NonNewt
p_local_mod(1:NyLocPres*NzLocPres)=pressurf
allocate(p_local_pad_NN_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
call PadValues(p_local_mod,p_local_pad_NN_,NyLocPresPAD,NxLocPresPAD)
call VTS_write_scalar_3d(fd, "PressureNonNewtonian", p_local_pad_NN_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)

endif

if (outputvelocityvts.eq.1) then
allocate(uonp_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
allocate(vonp_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
allocate(wonp_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
call PadValues(uonp_local_Newt,uonp_local_pad_,NyLocPresPAD,NxLocPresPAD)
call PadValues(vonp_local_Newt,vonp_local_pad_,NyLocPresPAD,NxLocPresPAD)
call PadValues(wonp_local_Newt,wonp_local_pad_,NyLocPresPAD,NxLocPresPAD)
call RotateGridSpace(uonp_local_pad_,vonp_local_pad_,wonp_local_pad_,&
                     NyLocPresPAD,NxLocPresPAD)
call VTS_write_vector_3d(fd, "Velocity Newt",&
 uonp_local_pad_, vonp_local_pad_, wonp_local_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
 call PadValues(uonp_local_NonNewt,uonp_local_pad_,NyLocPresPAD,NxLocPresPAD)
 call PadValues(vonp_local_NonNewt,vonp_local_pad_,NyLocPresPAD,NxLocPresPAD)
 call PadValues(wonp_local_NonNewt,wonp_local_pad_,NyLocPresPAD,NxLocPresPAD)
 call RotateGridSpace(uonp_local_pad_,vonp_local_pad_,wonp_local_pad_,&
                      NyLocPresPAD,NxLocPresPAD)
 call VTS_write_vector_3d(fd, "Velocity Non Newt",&
  uonp_local_pad_, vonp_local_pad_, wonp_local_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
endif

if (outputlocalDevts.eq.1) then
allocate(localDe_local_(1:local_length_pres))
allocate(localDe_local_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
localDe_local_= dsqrt( (dudx_local**2+dvdy_local**2+dwdz_local**2+&
0.5d0*((dvdx_local+dudy_local)**2+(dwdx_local+dudz_local)**2+(dwdy_local+dvdz_local)**2))/&
(FardudxBody**2+FardvdyBody**2+FardwdzBody**2+&
0.5d0*((FardvdxBody+FardudyBody)**2+(FardwdxBody+FardudzBody)**2+(FardwdyBody+FardvdzBody)**2)) )-1.d0
call PadValues(localDe_local_,localDe_local_pad_,NyLocPresPAD,NxLocPresPAD)
call VTS_write_scalar_3d(fd, "LocalDe", localDe_local_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
endif

if (outputpolystretchvts.eq.1) then
  allocate(Polystretchdiff_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  call PadValues(Polystretchdiff,Polystretchdiff_pad_,NyLocPresPAD,NxLocPresPAD)
  call VTS_write_scalar_3d(fd, "Polystretchdiff", Polystretchdiff_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
endif

if (outputviscousstressvts.eq.1) then
  allocate(V11_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V22_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V33_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V12_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V13_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V23_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  V11_=mu2*(2.d0*dudx_local);
  V22_=mu2*(2.d0*dvdy_local);
  V33_=mu2*(2.d0*dwdz_local);
  V12_=mu2*(dvdx_local+dudy_local);
  V13_=mu2*(dwdx_local+dudz_local);
  V23_=mu2*(dvdz_local+dwdy_local);
  allocate(V11_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V22_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V33_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V12_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V13_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(V23_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  call PadValues(V11_,V11_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V22_,V22_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V33_,V33_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V12_,V12_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V13_,V13_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(V23_,V23_pad_,NyLocPresPAD,NxLocPresPAD)
  if (inx.eq.1) then
  allocate(n_Visc_n_(1:NyLocPresPAD*(NzLocPres-1)))
  call ndotsurfstress(n_Visc_n_,V11_pad_,V22_pad_,V33_pad_,V12_pad_,V13_pad_,V23_pad_,&
  xi2_pad_,xi3_pad_,NyLocPresPAD,NxLocPresPAD)
  endif
  call SymTensorRotateSpace(V11_pad_,V22_pad_,V33_pad_,V12_pad_,V13_pad_,V23_pad_,&
                       NyLocPresPAD,NxLocPresPAD)
  deallocate(V11_,V22_,V33_,V12_,V13_,V23_)
endif

if (outputpolymerstressvts.eq.1) then
  allocate(E11_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E22_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E33_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E12_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E13_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  allocate(E23_pad_(1:NyLocPresPAD*NxLocPresPAD*(NzLocPres-1)))
  call PadValues(ElastStress11+ElastStress11_U0,E11_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress22+ElastStress22_U0,E22_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress33+ElastStress33_U0,E33_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress12+ElastStress12_U0,E12_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress13+ElastStress13_U0,E13_pad_,NyLocPresPAD,NxLocPresPAD)
  call PadValues(ElastStress23+ElastStress23_U0,E23_pad_,NyLocPresPAD,NxLocPresPAD)


  if (inx.eq.1) then
  allocate(n_Elas_n_(1:NyLocPresPAD*(NzLocPres-1)))
  call ndotsurfstress(n_Elas_n_,E11_pad_,E22_pad_,E33_pad_,E12_pad_,E13_pad_,E23_pad_,&
  xi2_pad_,xi3_pad_,NyLocPresPAD,NxLocPresPAD)
endif
call SymTensorRotateSpace(E11_pad_,E22_pad_,E33_pad_,E12_pad_,E13_pad_,E23_pad_,&
NyLocPresPAD,NxLocPresPAD)

call VTS_write_scalar_3d(fd, "E11", E11_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
call VTS_write_scalar_3d(fd, "E22", E22_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
call VTS_write_scalar_3d(fd, "E33", E33_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
call VTS_write_scalar_3d(fd, "E12", E12_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
call VTS_write_scalar_3d(fd, "E13", E13_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)
call VTS_write_scalar_3d(fd, "E23", E23_pad_,NyLocPresPAD,(NzLocPres-1),NxLocPresPAD)

endif

call VTS_close_file(fd)
call VTS_collect_file(fd,counterVTSOUT-1,time-deltat)
call VTS_collect_file_all(fd,prefixALL,counterVTSOUT-1,time-deltat,NPROC,irank)

! call VTS_collect_file_parallelS1(fd,Ny,Nz,Nx,IRANK,&
!                 outputpressurevts,outputvelocityvts,outputlocalDevts,outputpolystretchvts)
! do kkk=0,NPROC-1
!   if (IRANK.eq.kkk) call VTS_collect_file_parallelS2(fd,IRANK,&
!                 min_index_Ny_pres,min(max_index_Ny_pres+1,Ny+1),&
!                 min_index_Nz_pres,max_index_Nz_pres,min_index_Nx_pres,min(max_index_Nx_pres+1,Nx+1))
!   call MPI_Barrier(MPI_COMM_WORLD,mpierr)
! enddo
! call VTS_collect_file_parallelS3(fd,IRANK)

if (inx.eq.1) then
  call VTS_open_file(prefixsurf, iny-1, NprocY,  fdSurf)
  call VTS_write_mesh_3d(fdSurf,  "xyzDataSurf",&
  xcartbody1_Pgrid_pad_(1:NyLocPresPAD*(NzLocPres-1)),&
  ycartbody1_Pgrid_pad_(1:NyLocPresPAD*(NzLocPres-1)),&
  zcartbody1_Pgrid_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  if (outputpressurevts.eq.1) call VTS_write_scalar_3d(fdSurf, "PressureSurf",&
  p_local_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  if (outputpressurevts.eq.1) call VTS_write_scalar_3d(fdSurf, "PressureNonNewtSurf",&
  p_local_pad_NN_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  if (outputlocalDevts.eq.1) call VTS_write_scalar_3d(fdSurf, "LocalDeSurf",&
  localDe_local_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  if (outputpolystretchvts.eq.1) call VTS_write_scalar_3d(fdSurf, "PolystretchdiffSurf",&
  Polystretchdiff_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
  if (outputviscousstressvts.eq.1) then
    call VTS_write_scalar_3d(fdSurf, "Visc11Surf",&
    V11_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc22Surf",&
    V22_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc33Surf",&
    V33_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc12Surf",&
    V12_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc13Surf",&
    V13_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Visc23Surf",&
    V23_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "ViscousSurfNormal",&
    n_Visc_n_,NyLocPresPAD,(NzLocPres-1),1)
    deallocate(n_visc_n_)
  endif
  if (outputpolymerstressvts.eq.1) then
    call VTS_write_scalar_3d(fdSurf, "Elast11Surf",&
    E11_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast22Surf",&
    E22_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast33Surf",&
    E33_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast12Surf",&
    E12_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast13Surf",&
    E13_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "Elast23Surf",&
    E23_pad_(1:NyLocPresPAD*(NzLocPres-1)),NyLocPresPAD,(NzLocPres-1),1)
    call VTS_write_scalar_3d(fdSurf, "ElasticSurfNormal",&
    n_Elas_n_,NyLocPresPAD,(NzLocPres-1),1)
    deallocate(n_Elas_n_)
  endif
  call VTS_close_file(fdSurf)
  call VTS_collect_file(fdSurf,counterVTSOUT-1,time-deltat)
  call VTS_collect_file_all(fdSurf,prefixALLSurf,counterVTSOUT-1,time-deltat,NprocY,irank)
endif

deallocate(xcartbody1_Pgrid_pad_,ycartbody1_Pgrid_pad_,zcartbody1_Pgrid_pad_,xi2_pad_,xi3_pad_)
if (outputpressurevts.eq.1) deallocate(p_local_pad_,p_local_pad_NN_,pressurf,p_local_mod)
if (outputvelocityvts.eq.1) deallocate(uonp_local_pad_, vonp_local_pad_, wonp_local_pad_)
if (outputlocalDevts.eq.1) deallocate(localDe_local_,localDe_local_pad_)
if (outputpolystretchvts.eq.1) deallocate(Polystretchdiff_pad_)
if (outputviscousstressvts.eq.1) deallocate(V11_pad_,V22_pad_,V33_pad_,V12_pad_,V13_pad_,V23_pad_)
if (outputpolymerstressvts.eq.1) deallocate(E11_pad_,E22_pad_,E33_pad_,E12_pad_,E13_pad_,E23_pad_)

endif
end subroutine OutputVTSRotate

subroutine OutputElasticStressNL(nf,out_path_,VarOut)!,VarOut2,VarOut3)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: i,j,zloc
  integer, intent(in) ::nf
  character BB1*7
  character(len=200),intent(in):: out_path_
  real(8), dimension(1:Ny+1,1:Nz+1,1:max_index_Nx_pres-min_index_Nx_pres+1), intent(in) ::&
   VarOut!,VarOut2,VarOut3
   real(8):: xcart,ycart,zcart
  write(BB1,'(i7.7)') nf !iTimeStep
  zloc=2
  OPEN(UNIT=7,FILE=trim(out_path_)//'/ElastStressNLloc1'//BB1//'.dat',action='write',position='append')
  do i=min_index_Nx_pres,max_index_Nx_pres
    do j=1,Ny+1
      xcart=focus*dsinh(x(i)) *dsin(y(j))*dcos(z((Nz-1)/2+zloc))
      ycart=focus*dsinh(x(i)) *dsin(y(j))*dsin(z((Nz-1)/2+zloc))
      zcart=focus*dcosh(x(i)) *dcos(y(j))
      write(7,1200) dsqrt(xcart**2+ycart**2)*dcos(z((Nz-1)/2+zloc))/abs(dcos(z((Nz-1)/2+zloc))),&
      zcart,&
      VarOut (j,(Nz-1)/2+zloc,i-min_index_Nx_pres+1)!,&
      !VarOut2(j,(Nz-1)/2+zloc,i-min_index_Nx_pres+1),&
      !VarOut3(j,(Nz-1)/2+zloc,i-min_index_Nx_pres+1)
    end do
    do j=1,Ny+1
      xcart=focus*dsinh(x(i)) *dsin(y(j))*dcos(z(zloc))
      ycart=focus*dsinh(x(i)) *dsin(y(j))*dsin(z(zloc))
      zcart=focus*dcosh(x(i)) *dcos(y(j))
      write(7,1200) dsqrt(xcart**2+ycart**2)*dcos(z(zloc))/abs(dcos(z(zloc))),&
      zcart,&
      VarOut (j,zloc,i-min_index_Nx_pres+1)!,&
      !VarOut2(j,zloc,i-min_index_Nx_pres+1),&
      !VarOut3(j,zloc,i-min_index_Nx_pres+1)
    end do
  enddo
  close(7)

  zloc=Nz/3
  OPEN(UNIT=7,FILE=trim(out_path_)//'/ElastStressNLloc2'//BB1//'.dat',action='write',position='append')
  do i=min_index_Nx_pres,max_index_Nx_pres
    do j=1,Ny+1
      xcart=focus*dsinh(x(i)) *dsin(y(j))*dcos(z((Nz-1)/2+zloc))
      ycart=focus*dsinh(x(i)) *dsin(y(j))*dsin(z((Nz-1)/2+zloc))
      zcart=focus*dcosh(x(i)) *dcos(y(j))
      write(7,1200) dsqrt(xcart**2+ycart**2)*dcos(z((Nz-1)/2+zloc))/abs(dcos(z((Nz-1)/2+zloc))),&
      zcart,&
      VarOut (j,(Nz-1)/2+zloc,i-min_index_Nx_pres+1)!,&
      !VarOut2(j,(Nz-1)/2+zloc,i-min_index_Nx_pres+1),&
      !VarOut3(j,(Nz-1)/2+zloc,i-min_index_Nx_pres+1)
    end do
    do j=1,Ny+1
      xcart=focus*dsinh(x(i)) *dsin(y(j))*dcos(z(zloc))
      ycart=focus*dsinh(x(i)) *dsin(y(j))*dsin(z(zloc))
      zcart=focus*dcosh(x(i)) *dcos(y(j))
      write(7,1200) dsqrt(xcart**2+ycart**2)*dcos(z(zloc))/abs(dcos(z(zloc))),&
      zcart,&
      VarOut (j,zloc,i-min_index_Nx_pres+1)!,&
      !VarOut2(j,zloc,i-min_index_Nx_pres+1),&
      !VarOut3(j,zloc,i-min_index_Nx_pres+1)
    end do
  enddo
  close(7)

  zloc=Nz/2
  OPEN(UNIT=7,FILE=trim(out_path_)//'/ElastStressNLloc3'//BB1//'.dat',action='write',position='append')
  do i=min_index_Nx_pres,max_index_Nx_pres
    do j=1,Ny+1
      xcart=focus*dsinh(x(i)) *dsin(y(j))*dcos(z((Nz-1)/2+zloc))
      ycart=focus*dsinh(x(i)) *dsin(y(j))*dsin(z((Nz-1)/2+zloc))
      zcart=focus*dcosh(x(i)) *dcos(y(j))
      write(7,1200) dsqrt(xcart**2+ycart**2)*dcos(z((Nz-1)/2+zloc))/abs(dcos(z((Nz-1)/2+zloc))),&
      zcart,&
      VarOut (j,(Nz-1)/2+zloc,i-min_index_Nx_pres+1)!,&
      !VarOut2(j,(Nz-1)/2+zloc,i-min_index_Nx_pres+1),&
      !VarOut3(j,(Nz-1)/2+zloc,i-min_index_Nx_pres+1)
    end do
    do j=1,Ny+1
      xcart=focus*dsinh(x(i)) *dsin(y(j))*dcos(z(zloc))
      ycart=focus*dsinh(x(i)) *dsin(y(j))*dsin(z(zloc))
      zcart=focus*dcosh(x(i)) *dcos(y(j))
      write(7,1200) dsqrt(xcart**2+ycart**2)*dcos(z(zloc))/abs(dcos(z(zloc))),&
      zcart,&
      VarOut (j,zloc,i-min_index_Nx_pres+1)!,&
      !VarOut2(j,zloc,i-min_index_Nx_pres+1),&
      !VarOut3(j,zloc,i-min_index_Nx_pres+1)
    end do
  enddo
  close(7)

  1200 FORMAT(50es17.6e3)

end subroutine OutputElasticStressNL


subroutine OutputDatExtensionalSphere(nf,out_path_)!,VarOut2,VarOut3)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: i,j,zloc,bb
  integer, intent(in) ::nf
  character BB1*7
  character(len=200),intent(in):: out_path_
  character(len=200) :: prefixTime
  real(8), dimension(1:local_length_Pres) :: localDe_local_!,VarOut2,VarOut3
   real(8):: xcart,ycart,zcart
   integer :: err,unt
   logical           :: file_opened
   WRITE(prefixTime,'(2A)') trim(out_path_),'/TimeSeries.dat'
   if (IRANK.eq.0) then
     unt=99
     inquire(unit=unt, opened=file_opened)
     do while (file_opened .and. unt /= 0)
       unt = unt - 1
       inquire(unit=unt, opened=file_opened)
     end do

       open(unit=unt, file=prefixTime, form="FORMATTED", status="replace", &
       action="write", iostat=err)
     else
       open(unit=unt, file=prefixTime, form="FORMATTED", position="append", &
       action="write", iostat=err)
     endif
     write(unit=unt,fmt='(I5.5,50es17.6e3)') counterExtOUT,time-deltat
     close(unit=unt)

   counterExtOUT=counterExtOUT+1


   localDe_local_= dsqrt( (dudx_local**2+dvdy_local**2+dwdz_local**2+&
   0.5d0*((dvdx_local+dudy_local)**2+(dwdx_local+dudz_local)**2+(dwdy_local+dvdz_local)**2))/&
   (FardudxBody**2+FardvdyBody**2+FardwdzBody**2+&
   0.5d0*((FardvdxBody+FardudyBody)**2+(FardwdxBody+FardudzBody)**2+(FardwdyBody+FardvdzBody)**2)) )-1.d0

  write(BB1,'(i7.7)') nf !iTimeStep
  zloc=2
  if (IRANK.eq.0) open(UNIT=7,FILE=trim(out_path_)//'/DataForMatlab'//BB1//'.dat',&
   status="replace", action="write", iostat=err)
  if (IRANK.ne.0)  OPEN(UNIT=7,FILE=trim(out_path_)//'/DataForMatlab'//BB1//'.dat',&
   action='write',   position='append', iostat=err)

  do i=min_index_Nx_pres,max_index_Nx_pres
    do j=min_index_Ny_pres,max_index_Ny_pres
      bb=j-min_index_Ny_pres+1+(zloc-1)*NylocPres+(i-min_index_Nx_pres)*NylocPres*NzlocPres
      xcart=focus*dsinh(x(i)) *dsin(y(j))*dcos(z(zloc))
      ycart=focus*dsinh(x(i)) *dsin(y(j))*dsin(z(zloc))
      zcart=focus*dcosh(x(i)) *dcos(y(j))
      write(7,1200) &
      dsqrt(xcart**2+ycart**2)*dcos(z(zloc))/abs(dcos(z(zloc))),&
      zcart,&
      ElastStress11(bb),ElastStress22(bb),ElastStress33(bb),&
      Polystretchdiff(bb),&
      localDe_local_(bb),&
      p_local_Newt(bb)+p_local_NonNewt(bb),&
      dwdz_local(bb)
    end do
  enddo
  close(7)

  1200 FORMAT(50es17.6e3)

end subroutine OutputDatExtensionalSphere

subroutine OutputDat_vel_tilde(fname,charlen,u_local_sing,v_local_sing,w_local_sing)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer,intent(in):: charlen
  character(len=charlen),intent(in):: fname
  real(8),dimension(1:local_length_Vel),intent(in)::u_local_sing,v_local_sing,w_local_sing
  real(8),dimension(1:local_length_Vel)::r
  character(len=200) :: Filename_
  integer :: i,j,zloc,bb
  integer :: err,unt
  logical:: file_opened

   unt=99
   inquire(unit=unt, opened=file_opened)
   do while (file_opened .and. unt /= 0)
     unt = unt - 1
     inquire(unit=unt, opened=file_opened)
   end do
   WRITE(Filename_,'(3A)') trim(out_path),'/',trim(fname)

  if (IRANK.eq.0) open(UNIT=unt,FILE=Filename_, form="FORMATTED",&
   status="replace", action="write", iostat=err)
  if (IRANK.ne.0)  OPEN(UNIT=unt,FILE=Filename_, form="FORMATTED",&
   action='write',   position='append', iostat=err)

   zloc=1
   r=dsqrt(xcartbody1**2+ycartbody1**2)*dcos(z(zloc))/abs(dcos(z(zloc)))
   do i=min_index_Nx_vel,max_index_Nx_vel
     do j=min_index_Ny_vel,max_index_Ny_vel
       bb=j-min_index_Ny_vel+1+(zloc-1)*Nyloc+(i-min_index_Nx_vel)*Nyloc*Nzloc
       write(unit=unt,fmt='(7es17.6e3)') &
       r(bb),xcartbody1(bb),ycartbody1(bb),zcartbody1(bb),&
       u_local_sing(bb),v_local_sing(bb),w_local_sing(bb)
     end do
   enddo
   zloc=zloc+(Nz-1)/2+1
   r=dsqrt(xcartbody1**2+ycartbody1**2)*dcos(z(zloc))/abs(dcos(z(zloc)))
   do i=min_index_Nx_vel,max_index_Nx_vel
     do j=min_index_Ny_vel,max_index_Ny_vel
       bb=j-min_index_Ny_vel+1+(zloc-1)*Nyloc+(i-min_index_Nx_vel)*Nyloc*Nzloc
       write(unit=unt,fmt='(7es17.6e3)') &
       r(bb),xcartbody1(bb),ycartbody1(bb),zcartbody1(bb),&
       u_local_sing(bb),v_local_sing(bb),w_local_sing(bb)
     end do
   enddo
   close(unit=unt)

end subroutine OutputDat_vel_tilde

subroutine writeVelGonVel
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'

  real(8),dimension(1:local_length_Vel)::&
  dudx_local_NonNewt_VelGrid,dvdx_local_NonNewt_VelGrid,dwdx_local_NonNewt_VelGrid,&
  dudy_local_NonNewt_VelGrid,dvdy_local_NonNewt_VelGrid,dwdy_local_NonNewt_VelGrid,&
  dudz_local_NonNewt_VelGrid,dvdz_local_NonNewt_VelGrid,dwdz_local_NonNewt_VelGrid

  real(8),dimension(1:local_length_Vel)::&
    dudx_local_Newt_VelGrid,dvdx_local_Newt_VelGrid,dwdx_local_Newt_VelGrid,&
    dudy_local_Newt_VelGrid,dvdy_local_Newt_VelGrid,dwdy_local_Newt_VelGrid,&
    dudz_local_Newt_VelGrid,dvdz_local_Newt_VelGrid,dwdz_local_Newt_VelGrid

  ! real(8),dimension(1:local_length_Vel)::&
  !   dudx_local_VelGrid,dudy_local_VelGrid,dudz_local_VelGrid,&
  !   dvdx_local_VelGrid,dvdy_local_VelGrid,dvdz_local_VelGrid,&
  !   dwdx_local_VelGrid,dwdy_local_VelGrid,dwdz_local_VelGrid

    call VelgradsLocalIndivEval_VelGrid(u_local_NonNewt,v_local_NonNewt,w_local_NonNewt,&
    dudx_local_NonNewt_VelGrid,dvdx_local_NonNewt_VelGrid,dwdx_local_NonNewt_VelGrid,&
    dudy_local_NonNewt_VelGrid,dvdy_local_NonNewt_VelGrid,dwdy_local_NonNewt_VelGrid,&
    dudz_local_NonNewt_VelGrid,dvdz_local_NonNewt_VelGrid,dwdz_local_NonNewt_VelGrid)

  call VelGradLocalEvalAnalytical_VelGrid(&
    dudx_local_Newt_VelGrid,dvdx_local_Newt_VelGrid,dwdx_local_Newt_VelGrid,&
    dudy_local_Newt_VelGrid,dvdy_local_Newt_VelGrid,dwdy_local_Newt_VelGrid,&
    dudz_local_Newt_VelGrid,dvdz_local_Newt_VelGrid,dwdz_local_Newt_VelGrid)

  dudx_local_VelGrid=dudx_local_NonNewt_VelGrid+dudx_local_Newt_VelGrid
  dvdx_local_VelGrid=dvdx_local_NonNewt_VelGrid+dvdx_local_Newt_VelGrid
  dwdx_local_VelGrid=dwdx_local_NonNewt_VelGrid+dwdx_local_Newt_VelGrid

  dudy_local_VelGrid=dudy_local_NonNewt_VelGrid+dudy_local_Newt_VelGrid
  dvdy_local_VelGrid=dvdy_local_NonNewt_VelGrid+dvdy_local_Newt_VelGrid
  dwdy_local_VelGrid=dwdy_local_NonNewt_VelGrid+dwdy_local_Newt_VelGrid

  dudz_local_VelGrid=dudz_local_NonNewt_VelGrid+dudz_local_Newt_VelGrid
  dvdz_local_VelGrid=dvdz_local_NonNewt_VelGrid+dvdz_local_Newt_VelGrid
  dwdz_local_VelGrid=dwdz_local_NonNewt_VelGrid+dwdz_local_Newt_VelGrid

end subroutine writeVelGonVel

subroutine OutputDat_conc(nf,fname,charlen,poly_conc_sing_,u_vel_,v_vel_,w_vel_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer,intent(in):: nf,charlen
  character(len=charlen),intent(in):: fname

  character BB1*7
  real(8),dimension(1:local_length_Vel),intent(in)::poly_conc_sing_,u_vel_,v_vel_,w_vel_
  real(8),dimension(1:local_length_Vel)::r

  ! real(8),dimension(1:local_length_Vel)::&
  ! dudx_local_NonNewt_VelGrid,dvdx_local_NonNewt_VelGrid,dwdx_local_NonNewt_VelGrid,&
  ! dudy_local_NonNewt_VelGrid,dvdy_local_NonNewt_VelGrid,dwdy_local_NonNewt_VelGrid,&
  ! dudz_local_NonNewt_VelGrid,dvdz_local_NonNewt_VelGrid,dwdz_local_NonNewt_VelGrid

  ! real(8),dimension(1:local_length_Vel)::&
  !   dudx_local_Newt_VelGrid,dvdx_local_Newt_VelGrid,dwdx_local_Newt_VelGrid,&
  !   dudy_local_Newt_VelGrid,dvdy_local_Newt_VelGrid,dwdy_local_Newt_VelGrid,&
  !   dudz_local_Newt_VelGrid,dvdz_local_Newt_VelGrid,dwdz_local_Newt_VelGrid

  ! real(8),dimension(1:local_length_Vel)::&
  !   dudx_local_VelGrid,dudy_local_VelGrid,dudz_local_VelGrid,&
  !   dvdx_local_VelGrid,dvdy_local_VelGrid,dvdz_local_VelGrid,&
  !   dwdx_local_VelGrid,dwdy_local_VelGrid,dwdz_local_VelGrid
  ! character(len=200) :: Filename_
  integer :: i,j,zloc,bb
  integer :: err,unt
  logical:: file_opened

  write(BB1,'(i7.7)') nf


   unt=99
   inquire(unit=unt, opened=file_opened)
   do while (file_opened .and. unt /= 0)
     unt = unt - 1
     inquire(unit=unt, opened=file_opened)
   end do
   ! WRITE(Filename_,'(3A)') trim(out_path),'/',trim(fname)

   if (IRANK.eq.0) open(UNIT=unt,FILE=trim(out_path)//'/'//trim(fname)//BB1//'.dat',&
    status="replace", action="write", iostat=err)
   if (IRANK.ne.0) open(UNIT=unt,FILE=trim(out_path)//'/'//trim(fname)//BB1//'.dat',&
    action='write',   position='append', iostat=err)

  ! if (IRANK.eq.0) open(UNIT=unt,FILE=Filename_, form="FORMATTED",&
  !  status="replace", action="write", iostat=err)
  ! if (IRANK.ne.0)  OPEN(UNIT=unt,FILE=Filename_, form="FORMATTED",&
  !  action='write',   position='append', iostat=err)
   
   zloc=1
   r=dsqrt(xcartbody1**2+ycartbody1**2)*dcos(zh(zloc))/abs(dcos(zh(zloc)))
   do i=min_index_Nx_vel,max_index_Nx_vel
     do j=min_index_Ny_vel,max_index_Ny_vel
       bb=j-min_index_Ny_vel+1+(zloc-1)*Nyloc+(i-min_index_Nx_vel)*Nyloc*Nzloc
       write(unit=unt,fmt='(50es17.6e3)') &
        time,r(bb),xcartbody1(bb),ycartbody1(bb),zcartbody1(bb),poly_conc_sing_(bb),&
        u_vel_(bb),v_vel_(bb),w_vel_(bb),&
        dudx_local_VelGrid(bb),dudy_local_VelGrid(bb),dudz_local_VelGrid(bb),&
        dvdx_local_VelGrid(bb),dvdy_local_VelGrid(bb),dvdz_local_VelGrid(bb),&
        dwdx_local_VelGrid(bb),dwdy_local_VelGrid(bb),dwdz_local_VelGrid(bb)
     end do
   enddo
  zloc=zloc+(Nz-1)/2
  r=dsqrt(xcartbody1**2+ycartbody1**2)*dcos(zh(zloc))/abs(dcos(zh(zloc)))
  do i=min_index_Nx_vel,max_index_Nx_vel
    do j=min_index_Ny_vel,max_index_Ny_vel
      bb=j-min_index_Ny_vel+1+(zloc-1)*Nyloc+(i-min_index_Nx_vel)*Nyloc*Nzloc
      write(unit=unt,fmt='(50es17.6e3)') &
        time,r(bb),xcartbody1(bb),ycartbody1(bb),zcartbody1(bb),poly_conc_sing_(bb),&
        u_vel_(bb),v_vel_(bb),w_vel_(bb),&
        dudx_local_VelGrid(bb),dudy_local_VelGrid(bb),dudz_local_VelGrid(bb),&
        dvdx_local_VelGrid(bb),dvdy_local_VelGrid(bb),dvdz_local_VelGrid(bb),&
        dwdx_local_VelGrid(bb),dwdy_local_VelGrid(bb),dwdz_local_VelGrid(bb)
    end do
  enddo
   close(unit=unt)

end subroutine OutputDat_conc


subroutine Store_Checkpoint(out_path_)
  ! out_path_ is the path for checkpointing data
  use module_grid
  use module_MPI
  IMPLICIT NONE
! writing binary files to store the total U, V, W and TH at each interation
character(len=200),intent(in):: out_path_
character(len=250) :: filename
integer :: err,unt
character BB1*3
write(BB1,'(i3.3)') IRANK !iTimeStep
unt=100

  ! -------------------- START: Write the time and delta time step information --------------------
  WRITE(filename,'(4A)') trim(out_path_)//'/TimeSteps_'//BB1//'.dat'
  open(unit=unt, file=filename, form="FORMATTED", status="replace", &
  action="write", iostat=err)
  write(unit=unt,fmt='(5I7.1,10es17.6e3)') &
  iTimeStep,deltatChanged,&
  iterprev_CrankNich,iterprev_CrankNich_L,iterprev_CrankNich_0U,&
  beta_CrankNich,beta_CrankNich_L,beta_CrankNich_0U,&
  deltatprev,deltat,deltatfirst,deltatread,mindeltat,mindeltatread,time
  close (unit=unt)
  ! -------------------- END: Write the time and delta time step information --------------------

  ! -------------------- START: Write the info about rotation and particle orientation --------------------
  write(filename,'(4A)') trim(out_path_)//'/PartOrientations_'//BB1//'.dat'
  open(unit=unt, file=filename, form="FORMATTED", status="replace", &
  action="write", iostat=err)
  write(unit=unt,fmt='(50es17.6e3)') RotMat11,RotMat12,RotMat13,&
                                     RotMat21,RotMat22,RotMat23,&
                                     RotMat31,RotMat32,RotMat33
  write(unit=unt,fmt='(50es17.6e3)') OmegabodyX,OmegabodyY,OmegabodyZ,utransbody,vtransbody,wtransbody
  write(unit=unt,fmt='(50es17.6e3)') quaternion_rhs1_nm1,quaternion_rhs2_nm1,quaternion_rhs3_nm1,quaternion_rhs4_nm1
  write(unit=unt,fmt='(50es17.6e3)') quaternion_rhs1_nm2,quaternion_rhs2_nm2,quaternion_rhs3_nm2,quaternion_rhs4_nm2
  write(unit=unt,fmt='(50es17.6e3)') quaternion1,quaternion2,quaternion3,quaternion4
  write(unit=unt,fmt='(50es17.6e3)') RotMat11_prev,RotMat12_prev,RotMat13_prev,&
                                     RotMat21_prev,RotMat22_prev,RotMat23_prev,&
                                     RotMat31_prev,RotMat32_prev,RotMat33_prev
  close(unit=unt)
  ! -------------------- END: Write the info about rotation and particle orientation --------------------
  if (viscsolve.eq.1)then
    WRITE(filename,'(4A)') trim(out_path_)//'/UndisturbedPolymers_'//BB1//'.dat'
    open(unit=unt, file=filename, form="FORMATTED", status="replace", &
    action="write", iostat=err)
    write(unit=unt,fmt='(6es17.6e3)') PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,&
    PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU
    write(unit=unt,fmt='(6es17.6e3)') Stretch_and_Relax_1_OU,Stretch_and_Relax_2_OU,&
    Stretch_and_Relax_3_OU,Stretch_and_Relax_4_OU,&
    Stretch_and_Relax_5_OU,Stretch_and_Relax_6_OU
    close (unit=unt)
  call Writing_Bin_Checkpoint_Files(out_path_,6,'ffeneP',ffeneP_local,local_length_Pres)

  call Writing_Bin_Checkpoint_Files(out_path_,6,'Poly_1',Poly_1_local,local_length_Pres)
  call Writing_Bin_Checkpoint_Files(out_path_,6,'Poly_2',Poly_2_local,local_length_Pres)
  call Writing_Bin_Checkpoint_Files(out_path_,6,'Poly_3',Poly_3_local,local_length_Pres)
  call Writing_Bin_Checkpoint_Files(out_path_,6,'Poly_4',Poly_4_local,local_length_Pres)
  call Writing_Bin_Checkpoint_Files(out_path_,6,'Poly_5',Poly_5_local,local_length_Pres)
  call Writing_Bin_Checkpoint_Files(out_path_,6,'Poly_6',Poly_6_local,local_length_Pres)

  if (rheology.eq.1)then

  call Writing_Bin_Checkpoint_Files(out_path_,12,'c_Poly_1_lin',c_Poly_1_lin_local,&
  local_length_Elast_lin)
  call Writing_Bin_Checkpoint_Files(out_path_,12,'c_Poly_2_lin',c_Poly_2_lin_local,&
  local_length_Elast_lin)
  call Writing_Bin_Checkpoint_Files(out_path_,12,'c_Poly_3_lin',c_Poly_3_lin_local,&
  local_length_Elast_lin)
  call Writing_Bin_Checkpoint_Files(out_path_,12,'c_Poly_4_lin',c_Poly_4_lin_local,&
  local_length_Elast_lin)
  call Writing_Bin_Checkpoint_Files(out_path_,12,'c_Poly_5_lin',c_Poly_5_lin_local,&
  local_length_Elast_lin)
  call Writing_Bin_Checkpoint_Files(out_path_,12,'c_Poly_6_lin',c_Poly_6_lin_local,&
  local_length_Elast_lin)
  endif

  call Writing_Bin_Checkpoint_Files(out_path_, 9,'poly_conc',poly_conc,local_length_Vel)
  call Writing_Bin_Checkpoint_Files(out_path_,15,'u_local_NonNewt',u_local_NonNewt,local_length_Vel)
  call Writing_Bin_Checkpoint_Files(out_path_,15,'v_local_NonNewt',v_local_NonNewt,local_length_Vel)
  call Writing_Bin_Checkpoint_Files(out_path_,15,'w_local_NonNewt',w_local_NonNewt,local_length_Vel)
  call Writing_Bin_Checkpoint_Files(out_path_,15,'p_local_NonNewt',p_local_NonNewt,local_length_Pres)
  endif
end subroutine Store_Checkpoint

subroutine Read_Checkpoint(out_path_)
  ! out_path_ is the path for checkpointing data
  use module_grid
  use module_MPI
  IMPLICIT NONE
! writing binary files to store the total U, V, W and TH at each interation
character(len=200),intent(in):: out_path_
character(len=250) :: filename
integer :: err,unt
character BB1*3
write(BB1,'(i3.3)') IRANK !iTimeStep
unt=100
  ! -------------------- START: Write the time and delta time step information --------------------
  WRITE(filename,'(4A)') trim(out_path_)//'/TimeSteps_'//BB1//'.dat'
  open(unit=unt, file=filename, form="FORMATTED", status="old", &
  action="read", iostat=err)
  read(unit=unt,fmt='(5I7.1,10es17.6e3)') &
  iTimeStep,deltatChanged,&
  iterprev_CrankNich,iterprev_CrankNich_L,iterprev_CrankNich_0U,&
  beta_CrankNich,beta_CrankNich_L,beta_CrankNich_0U,&
  deltatprev,deltat,deltatfirst,deltatread,mindeltat,mindeltatread,time
  close (unit=unt)
  ! -------------------- END: Write the time and delta time step information --------------------

  ! -------------------- START: Write the info about rotation and particle orientation --------------------
  WRITE(filename,'(4A)') trim(out_path_)//'/PartOrientations_'//BB1//'.dat'
  open(unit=unt, file=filename, form="FORMATTED", status="old", &
  action="read", iostat=err)
  read(unit=unt,fmt='(50es17.6e3)') RotMat11,RotMat12,RotMat13,&
                                     RotMat21,RotMat22,RotMat23,&
                                     RotMat31,RotMat32,RotMat33
  read(unit=unt,fmt='(50es17.6e3)') OmegabodyX,OmegabodyY,OmegabodyZ,utransbody,vtransbody,wtransbody
  read(unit=unt,fmt='(50es17.6e3)') quaternion_rhs1_nm1,quaternion_rhs2_nm1,quaternion_rhs3_nm1,quaternion_rhs4_nm1
  read(unit=unt,fmt='(50es17.6e3)') quaternion_rhs1_nm2,quaternion_rhs2_nm2,quaternion_rhs3_nm2,quaternion_rhs4_nm2
  read(unit=unt,fmt='(50es17.6e3)') quaternion1,quaternion2,quaternion3,quaternion4
  read(unit=unt,fmt='(50es17.6e3)') RotMat11_prev,RotMat12_prev,RotMat13_prev,&
                                    RotMat21_prev,RotMat22_prev,RotMat23_prev,&
                                    RotMat31_prev,RotMat32_prev,RotMat33_prev
  close(unit=unt)
  ! -------------------- END: Write the info about rotation and particle orientation --------------------
  if (viscsolve.eq.1)then
  write(filename,'(4A)') trim(out_path_)//'/UndisturbedPolymers_'//BB1//'.dat'
  open(unit=unt, file=filename, form="FORMATTED", status="old", &
  action="read", iostat=err)
  read(unit=unt,fmt='(6es17.6e3)') PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,&
  PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU
  read(unit=unt,fmt='(6es17.6e3)') Stretch_and_Relax_1_OU,Stretch_and_Relax_2_OU,&
  Stretch_and_Relax_3_OU,Stretch_and_Relax_4_OU,&
  Stretch_and_Relax_5_OU,Stretch_and_Relax_6_OU
  close (unit=unt)
  call Reading_Bin_Checkpoint_Files(out_path_,6,'ffeneP',ffeneP_local,local_length_Pres)
  call Reading_Bin_Checkpoint_Files(out_path_,6,'Poly_1',Poly_1_local,local_length_Pres)
  call Reading_Bin_Checkpoint_Files(out_path_,6,'Poly_2',Poly_2_local,local_length_Pres)
  call Reading_Bin_Checkpoint_Files(out_path_,6,'Poly_3',Poly_3_local,local_length_Pres)
  call Reading_Bin_Checkpoint_Files(out_path_,6,'Poly_4',Poly_4_local,local_length_Pres)
  call Reading_Bin_Checkpoint_Files(out_path_,6,'Poly_5',Poly_5_local,local_length_Pres)
  call Reading_Bin_Checkpoint_Files(out_path_,6,'Poly_6',Poly_6_local,local_length_Pres)

  if (rheology.eq.1)then
  call Reading_Bin_Checkpoint_Files(out_path_,12,'c_Poly_1_lin',c_Poly_1_lin_local,&
  local_length_Elast_lin)
  call Reading_Bin_Checkpoint_Files(out_path_,12,'c_Poly_2_lin',c_Poly_2_lin_local,&
  local_length_Elast_lin)
  call Reading_Bin_Checkpoint_Files(out_path_,12,'c_Poly_3_lin',c_Poly_3_lin_local,&
  local_length_Elast_lin)
  call Reading_Bin_Checkpoint_Files(out_path_,12,'c_Poly_4_lin',c_Poly_4_lin_local,&
  local_length_Elast_lin)
  call Reading_Bin_Checkpoint_Files(out_path_,12,'c_Poly_5_lin',c_Poly_5_lin_local,&
  local_length_Elast_lin)
  call Reading_Bin_Checkpoint_Files(out_path_,12,'c_Poly_6_lin',c_Poly_6_lin_local,&
  local_length_Elast_lin)
  endif

  call Reading_Bin_Checkpoint_Files(out_path_, 9,'poly_conc',poly_conc,local_length_Vel)
  call Reading_Bin_Checkpoint_Files(out_path_,15,'u_local_NonNewt',u_local_NonNewt,local_length_Vel)
  call Reading_Bin_Checkpoint_Files(out_path_,15,'v_local_NonNewt',v_local_NonNewt,local_length_Vel)
  call Reading_Bin_Checkpoint_Files(out_path_,15,'w_local_NonNewt',w_local_NonNewt,local_length_Vel)
  call Reading_Bin_Checkpoint_Files(out_path_,15,'p_local_NonNewt',p_local_NonNewt,local_length_Pres)
  endif
end subroutine Read_Checkpoint


subroutine Writing_Bin_Checkpoint_Files(out_path_,charlen,variablename,var_in_,length_vary)
  use module_grid
  use module_MPI
  IMPLICIT NONE
  integer,intent(in):: charlen
  character(len=200),intent(in):: out_path_
  character(len=charlen),intent(in):: variablename
  integer,intent(in)::length_vary
  real(8), dimension(1:length_vary), intent(in) :: var_in_
  character(len=250) :: filename
  integer :: i1
  integer :: err,unt
  character BB1*3
  write(BB1,'(i3.3)') IRANK !iTimeStep
  unt=100000


  WRITE(filename,'(6A)') trim(out_path_)//'/'//trim(variablename)//'_'//BB1//'.bin'
  open(unit=unt, file=filename, form="unformatted", status="replace", &
  action="write", iostat=err)
  write(unit=unt) (var_in_(i1),i1=1,length_vary)
  close(unit=unt)

end subroutine Writing_Bin_Checkpoint_Files


subroutine Reading_Bin_Checkpoint_Files(out_path_,charlen,variablename,var_out_,length_vary)
  use module_grid
  use module_MPI
  IMPLICIT NONE
  integer,intent(in):: charlen
  character(len=200),intent(in):: out_path_
  character(len=charlen),intent(in):: variablename
  integer,intent(in)::length_vary
  real(8), dimension(1:length_vary), intent(out) :: var_out_
  character(len=250) :: filename
  integer :: err,unt
  character BB1*3
  write(BB1,'(i3.3)') IRANK !iTimeStep
  unt=100000

  WRITE(filename,'(6A)') trim(out_path_)//'/'//trim(variablename)//'_'//BB1//'.bin'
  open(unit=unt, file=filename, form="unformatted", status="old", &
  action="read", iostat=err)
  read(unit=unt) var_out_
  close(unit=unt)

end subroutine Reading_Bin_Checkpoint_Files

subroutine WriteCheckpointFiles
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: Checkpointwrite,kkk
  Checkpointwrite=0
  if (mod(itimeStep,checkpointFreq).eq.0 &
      .or.itimestep-PreviousCheckpoint .gt.checkpointFreq) Checkpointwrite=1
  if (Checkpointwrite.eq.1) then
    PreviousCheckpoint=itimestep
  do kkk=0,NPROC-1
  if (IRANK.eq.kkk) call Store_Checkpoint(out_path_checkpoint)
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  enddo
  endif
end subroutine WriteCheckpointFiles

subroutine outputPolyConcIntegral(nf,out_path_)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::nf
  character(len=200),intent(in):: out_path_
  character(len=200) :: prefix1
  integer :: err,unt
  logical           :: file_opened
  if (IRANK.eq.0) then 
    WRITE(prefix1,'(2A,I5.5)') trim(out_path_),'/PolyConcInt.dat'
    unt=99
    inquire(unit=unt, opened=file_opened)
    do while (file_opened .and. unt /= 0)
      unt = unt - 1
      inquire(unit=unt, opened=file_opened)
    end do
    if (nf.eq.0) then
      open(unit=unt, file=prefix1, form="FORMATTED", status="replace", &
      action="write", iostat=err)
    else 
      open(unit=unt, file=prefix1, form="FORMATTED", position="append", &
      action="write", iostat=err)  
    endif 
    write(unit=unt,fmt='(50es17.6e3)') time,polyconc_vol_int
    close(unit=unt)
  endif 
end subroutine outputPolyConcIntegral



subroutine OutputDatcheck(nf,out_path_,VarOut1,VarOut2,VarOut3)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: k,j,zloc,bb
  integer, intent(in) ::nf
  character BB1*7
  character(len=200),intent(in):: out_path_
  real(8), dimension(1:local_length_Pres) :: VarOut1,VarOut2,VarOut3
   real(8):: xcart,ycart,zcart
   integer :: err,unt
   logical           :: file_opened

  write(BB1,'(i7.7)') nf !iTimeStep
  if (IRANK.eq.0) open(UNIT=7,FILE=trim(out_path_)//'/Datacheck'//BB1//'.dat',&
   status="replace", action="write", iostat=err)
  if (IRANK.ne.0)  OPEN(UNIT=7,FILE=trim(out_path_)//'/Datacheck'//BB1//'.dat',&
   action='write',   position='append', iostat=err)

    do k=2,Nz
      do j=min_index_Ny_pres,max_index_Ny_pres
      bb=j-min_index_Ny_pres+1+(k-1)*NylocPres+(max_index_Nx_pres-min_index_Nx_pres)*NylocPres*NzlocPres
      xcart=focus*dsinh(x(Nx+1)) *dsin(y(j))*dcos(z(k))
      ycart=focus*dsinh(x(Nx+1)) *dsin(y(j))*dsin(z(k))
      zcart=focus*dcosh(x(Nx+1)) *dcos(y(j))
      write(7,1200) &
      dsqrt(xcart**2+ycart**2+zcart**2),y(j),z(k),VarOut1(bb),VarOut2(bb),VarOut3(bb)
    end do
  enddo
  close(7)

  1200 FORMAT(50es17.6e3)

end subroutine OutputDatcheck
