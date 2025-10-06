subroutine VelGradLocalEvalAnalytical(&
  dudx_,dvdx_,dwdx_,&
  dudy_,dvdy_,dwdy_,&
  dudz_,dvdz_,dwdz_,&
  uonp_,vonp_,wonp_,&
  dudx_pert_,dvdx_pert_,dwdx_pert_,&
  dudy_pert_,dvdy_pert_,dwdy_pert_,&
  dudz_pert_,dvdz_pert_,dwdz_pert_,&
  u_undist_,v_undist_,w_undist_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer::bb,bb2,i,j,k,j_local,k_local,i_local
  real(8), dimension(1:local_length_Pres), intent(out) :: dudx_,dvdx_,dwdx_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudy_,dvdy_,dwdy_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudz_,dvdz_,dwdz_
  real(8), dimension(1:local_length_Pres), intent(out) :: uonp_,vonp_,wonp_
  real(8), dimension(1:local_length_Elast_lin), intent(out) :: dudx_pert_,dvdx_pert_,dwdx_pert_
  real(8), dimension(1:local_length_Elast_lin), intent(out) :: dudy_pert_,dvdy_pert_,dwdy_pert_
  real(8), dimension(1:local_length_Elast_lin), intent(out) :: dudz_pert_,dvdz_pert_,dwdz_pert_
  real(8), dimension(1:local_length_Elast_lin), intent(out) :: u_undist_,v_undist_,w_undist_
  real(8),dimension(:),allocatable :: tracevelg_
  real(8) :: Fluxxi1,FFa
  integer :: a1

  real(8),dimension(:),allocatable :: U_velx,U_vely,U_velz,V_velx,V_vely,V_velz,W_velx,W_vely,W_velz
  real(8),dimension(:),allocatable :: omega1_velx,omega1_vely,omega1_velz
  real(8),dimension(:),allocatable :: omega2_velx,omega2_vely,omega2_velz
  real(8),dimension(:),allocatable :: omega3_velx,omega3_vely,omega3_velz
  real(8),dimension(:),allocatable :: strain1_velx,strain1_vely,strain1_velz
  real(8),dimension(:),allocatable :: strain2_velx,strain2_vely,strain2_velz
  real(8),dimension(:),allocatable :: strain3_velx,strain3_vely,strain3_velz
  real(8),dimension(:),allocatable :: strain4_velx,strain4_vely,strain4_velz
  real(8),dimension(:),allocatable :: strain5_velx,strain5_vely,strain5_velz


  real(8),dimension(:),allocatable :: U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz
  real(8),dimension(:),allocatable :: V_ux,V_uy,V_uz,V_vx,V_vy,V_vz,V_wx,V_wy,V_wz
  real(8),dimension(:),allocatable :: W_ux,W_uy,W_uz,W_vx,W_vy,W_vz,W_wx,W_wy,W_wz
  real(8),dimension(:),allocatable :: uomega1_ux,uomega1_uy,uomega1_uz,uomega1_vx
  real(8),dimension(:),allocatable :: uomega1_vy,uomega1_vz,uomega1_wx,uomega1_wy,uomega1_wz
  real(8),dimension(:),allocatable :: uomega2_ux,uomega2_uy,uomega2_uz,uomega2_vx
  real(8),dimension(:),allocatable :: uomega2_vy,uomega2_vz,uomega2_wx,uomega2_wy,uomega2_wz
  real(8),dimension(:),allocatable :: uomega3_ux,uomega3_uy,uomega3_uz,uomega3_vx
  real(8),dimension(:),allocatable :: uomega3_vy,uomega3_vz,uomega3_wx,uomega3_wy,uomega3_wz
  real(8),dimension(:),allocatable :: ustrain1_ux,ustrain1_uy,ustrain1_uz,ustrain1_vx
  real(8),dimension(:),allocatable :: ustrain1_vy,ustrain1_vz,ustrain1_wx,ustrain1_wy,ustrain1_wz
  real(8),dimension(:),allocatable :: ustrain2_ux,ustrain2_uy,ustrain2_uz,ustrain2_vx
  real(8),dimension(:),allocatable :: ustrain2_vy,ustrain2_vz,ustrain2_wx,ustrain2_wy,ustrain2_wz
  real(8),dimension(:),allocatable :: ustrain3_ux,ustrain3_uy,ustrain3_uz,ustrain3_vx
  real(8),dimension(:),allocatable :: ustrain3_vy,ustrain3_vz,ustrain3_wx,ustrain3_wy,ustrain3_wz
  real(8),dimension(:),allocatable :: ustrain4_ux,ustrain4_uy,ustrain4_uz,ustrain4_vx
  real(8),dimension(:),allocatable :: ustrain4_vy,ustrain4_vz,ustrain4_wx,ustrain4_wy,ustrain4_wz
  real(8),dimension(:),allocatable :: ustrain5_ux,ustrain5_uy,ustrain5_uz,ustrain5_vx
  real(8),dimension(:),allocatable :: ustrain5_vy,ustrain5_vz,ustrain5_wx,ustrain5_wy,ustrain5_wz

  allocate(U_velx(1:local_length_pres),U_vely(1:local_length_pres),U_velz(1:local_length_pres))
  allocate(V_velx(1:local_length_pres),V_vely(1:local_length_pres),V_velz(1:local_length_pres))
  allocate(W_velx(1:local_length_pres),W_vely(1:local_length_pres),W_velz(1:local_length_pres))
  allocate(omega1_velx(1:local_length_pres),omega1_vely(1:local_length_pres),omega1_velz(1:local_length_pres))
  allocate(omega2_velx(1:local_length_pres),omega2_vely(1:local_length_pres),omega2_velz(1:local_length_pres))
  allocate(omega3_velx(1:local_length_pres),omega3_vely(1:local_length_pres),omega3_velz(1:local_length_pres))
  allocate(strain1_velx(1:local_length_pres),strain1_vely(1:local_length_pres),strain1_velz(1:local_length_pres))
  allocate(strain2_velx(1:local_length_pres),strain2_vely(1:local_length_pres),strain2_velz(1:local_length_pres))
  allocate(strain3_velx(1:local_length_pres),strain3_vely(1:local_length_pres),strain3_velz(1:local_length_pres))
  allocate(strain4_velx(1:local_length_pres),strain4_vely(1:local_length_pres),strain4_velz(1:local_length_pres))
  allocate(strain5_velx(1:local_length_pres),strain5_vely(1:local_length_pres),strain5_velz(1:local_length_pres))
  ! These are the perturbation velocities
  ! call translation_pres_U(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,U_pres);
  ! call translation_pres_V(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,V_pres)
  ! call translation_pres_W(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,W_pres);
  call translation_U_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,U_velx,U_vely,U_velz)
  call translation_V_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,V_velx,V_vely,V_velz)
  call translation_W_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,W_velx,W_vely,W_velz)
  call rot_omega1_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,omega1_velx,omega1_vely,omega1_velz)
  call rot_omega2_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,omega2_velx,omega2_vely,omega2_velz)
  call rot_omega3_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,omega3_velx,omega3_vely,omega3_velz)
  call strain_1_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,strain1_velx,strain1_vely,strain1_velz)
  call strain_2_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,strain2_velx,strain2_vely,strain2_velz)
  call strain_3_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,strain3_velx,strain3_vely,strain3_velz)
  call strain_4_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,strain4_velx,strain4_vely,strain4_velz)
  call strain_5_vel(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,strain5_velx,strain5_vely,strain5_velz)

  uonp_=Uniform_1*U_velx+Uniform_2*V_velx+Uniform_3*W_velx &
    +Strain_Flow1*strain1_velx+Strain_Flow2*strain2_velx+Strain_Flow3*strain3_velx &
    +Strain_Flow4*strain4_velx+Strain_Flow5*strain5_velx &
    +Rotation_Flow3*omega1_velx+Rotation_Flow2*omega2_velx+Rotation_Flow1*omega3_velx
  vonp_=Uniform_1*U_vely+Uniform_2*V_vely+Uniform_3*W_vely &
    +Strain_Flow1*strain1_vely+Strain_Flow2*strain2_vely+Strain_Flow3*strain3_vely &
    +Strain_Flow4*strain4_vely+Strain_Flow5*strain5_vely &
    +Rotation_Flow3*omega1_vely+Rotation_Flow2*omega2_vely+Rotation_Flow1*omega3_vely
  wonp_=Uniform_1*U_velz+Uniform_2*V_velz+Uniform_3*W_velz &
    +Strain_Flow1*strain1_velz+Strain_Flow2*strain2_velz+Strain_Flow3*strain3_velz &
    +Strain_Flow4*strain4_velz+Strain_Flow5*strain5_velz &
    +Rotation_Flow3*omega1_velz+Rotation_Flow2*omega2_velz+Rotation_Flow1*omega3_velz

  allocate(U_ux(1:local_length_pres),U_uy(1:local_length_pres),U_uz(1:local_length_pres))
  allocate(U_vx(1:local_length_pres),U_vy(1:local_length_pres),U_vz(1:local_length_pres))
  allocate(U_wx(1:local_length_pres),U_wy(1:local_length_pres),U_wz(1:local_length_pres))
  allocate(V_ux(1:local_length_pres),V_uy(1:local_length_pres),V_uz(1:local_length_pres))
  allocate(V_vx(1:local_length_pres),V_vy(1:local_length_pres),V_vz(1:local_length_pres))
  allocate(V_wx(1:local_length_pres),V_wy(1:local_length_pres),V_wz(1:local_length_pres))
  allocate(W_ux(1:local_length_pres),W_uy(1:local_length_pres),W_uz(1:local_length_pres))
  allocate(W_vx(1:local_length_pres),W_vy(1:local_length_pres),W_vz(1:local_length_pres))
  allocate(W_wx(1:local_length_pres),W_wy(1:local_length_pres),W_wz(1:local_length_pres))
  allocate(uomega1_ux(1:local_length_pres),uomega1_uy(1:local_length_pres),uomega1_uz(1:local_length_pres))
  allocate(uomega1_vx(1:local_length_pres),uomega1_vy(1:local_length_pres),uomega1_vz(1:local_length_pres))
  allocate(uomega1_wx(1:local_length_pres),uomega1_wy(1:local_length_pres),uomega1_wz(1:local_length_pres))
  allocate(uomega2_ux(1:local_length_pres),uomega2_uy(1:local_length_pres),uomega2_uz(1:local_length_pres))
  allocate(uomega2_vx(1:local_length_pres),uomega2_vy(1:local_length_pres),uomega2_vz(1:local_length_pres))
  allocate(uomega2_wx(1:local_length_pres),uomega2_wy(1:local_length_pres),uomega2_wz(1:local_length_pres))
  allocate(uomega3_ux(1:local_length_pres),uomega3_uy(1:local_length_pres),uomega3_uz(1:local_length_pres))
  allocate(uomega3_vx(1:local_length_pres),uomega3_vy(1:local_length_pres),uomega3_vz(1:local_length_pres))
  allocate(uomega3_wx(1:local_length_pres),uomega3_wy(1:local_length_pres),uomega3_wz(1:local_length_pres))
  allocate(ustrain1_ux(1:local_length_pres),ustrain1_uy(1:local_length_pres),ustrain1_uz(1:local_length_pres))
  allocate(ustrain1_vx(1:local_length_pres),ustrain1_vy(1:local_length_pres),ustrain1_vz(1:local_length_pres))
  allocate(ustrain1_wx(1:local_length_pres),ustrain1_wy(1:local_length_pres),ustrain1_wz(1:local_length_pres))
  allocate(ustrain2_ux(1:local_length_pres),ustrain2_uy(1:local_length_pres),ustrain2_uz(1:local_length_pres))
  allocate(ustrain2_vx(1:local_length_pres),ustrain2_vy(1:local_length_pres),ustrain2_vz(1:local_length_pres))
  allocate(ustrain2_wx(1:local_length_pres),ustrain2_wy(1:local_length_pres),ustrain2_wz(1:local_length_pres))
  allocate(ustrain3_ux(1:local_length_pres),ustrain3_uy(1:local_length_pres),ustrain3_uz(1:local_length_pres))
  allocate(ustrain3_vx(1:local_length_pres),ustrain3_vy(1:local_length_pres),ustrain3_vz(1:local_length_pres))
  allocate(ustrain3_wx(1:local_length_pres),ustrain3_wy(1:local_length_pres),ustrain3_wz(1:local_length_pres))
  allocate(ustrain4_ux(1:local_length_pres),ustrain4_uy(1:local_length_pres),ustrain4_uz(1:local_length_pres))
  allocate(ustrain4_vx(1:local_length_pres),ustrain4_vy(1:local_length_pres),ustrain4_vz(1:local_length_pres))
  allocate(ustrain4_wx(1:local_length_pres),ustrain4_wy(1:local_length_pres),ustrain4_wz(1:local_length_pres))
  allocate(ustrain5_ux(1:local_length_pres),ustrain5_uy(1:local_length_pres),ustrain5_uz(1:local_length_pres))
  allocate(ustrain5_vx(1:local_length_pres),ustrain5_vy(1:local_length_pres),ustrain5_vz(1:local_length_pres))
  allocate(ustrain5_wx(1:local_length_pres),ustrain5_wy(1:local_length_pres),ustrain5_wz(1:local_length_pres))

  ! These are perturbation gradients which for the translation problem are the gradients
   call translation_U_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz)
   call translation_V_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          V_ux,V_uy,V_uz,V_vx,V_vy,V_vz,V_wx,V_wy,V_wz)
   call translation_W_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          W_ux,W_uy,W_uz,W_vx,W_vy,W_vz,W_wx,W_wy,W_wz)

  call strain_1_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          ustrain1_ux,ustrain1_uy,ustrain1_uz,ustrain1_vx,ustrain1_vy,ustrain1_vz,&
          ustrain1_wx,ustrain1_wy,ustrain1_wz)
  call strain_2_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          ustrain2_ux,ustrain2_uy,ustrain2_uz,ustrain2_vx,ustrain2_vy,ustrain2_vz,&
          ustrain2_wx,ustrain2_wy,ustrain2_wz)
  call strain_3_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          ustrain3_ux,ustrain3_uy,ustrain3_uz,ustrain3_vx,ustrain3_vy,ustrain3_vz,&
          ustrain3_wx,ustrain3_wy,ustrain3_wz)
  call strain_4_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          ustrain4_ux,ustrain4_uy,ustrain4_uz,ustrain4_vx,ustrain4_vy,ustrain4_vz,&
          ustrain4_wx,ustrain4_wy,ustrain4_wz)
  call strain_5_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          ustrain5_ux,ustrain5_uy,ustrain5_uz,ustrain5_vx,ustrain5_vy,ustrain5_vz,&
          ustrain5_wx,ustrain5_wy,ustrain5_wz)

  call rot_omega1_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          uomega1_ux,uomega1_uy,uomega1_uz,uomega1_vx,uomega1_vy,uomega1_vz,&
          uomega1_wx,uomega1_wy,uomega1_wz)
  call rot_omega2_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          uomega2_ux,uomega2_uy,uomega2_uz,uomega2_vx,uomega2_vy,uomega2_vz,&
          uomega2_wx,uomega2_wy,uomega2_wz)
  call rot_omega3_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
          uomega3_ux,uomega3_uy,uomega3_uz,uomega3_vx,uomega3_vy,uomega3_vz,&
          uomega3_wx,uomega3_wy,uomega3_wz)


  dudx_=Uniform_1*U_ux+Uniform_2*V_ux+Uniform_3*W_ux&
     +Strain_Flow1*ustrain1_ux+Strain_Flow2*ustrain2_ux+Strain_Flow3*ustrain3_ux&
     +Strain_Flow4*ustrain4_ux+Strain_Flow5*ustrain5_ux&
     +Rotation_Flow3*uomega1_ux+Rotation_Flow2*uomega2_ux+Rotation_Flow1*uomega3_ux

  dudy_=Uniform_1*U_uy+Uniform_2*V_uy+Uniform_3*W_uy&
     +Strain_Flow1*ustrain1_uy+Strain_Flow2*ustrain2_uy+Strain_Flow3*ustrain3_uy&
     +Strain_Flow4*ustrain4_uy+Strain_Flow5*ustrain5_uy&
     +Rotation_Flow3*uomega1_uy+Rotation_Flow2*uomega2_uy+Rotation_Flow1*uomega3_uy

  dudz_=Uniform_1*U_uz+Uniform_2*V_uz+Uniform_3*W_uz&
     +Strain_Flow1*ustrain1_uz+Strain_Flow2*ustrain2_uz+Strain_Flow3*ustrain3_uz&
     +Strain_Flow4*ustrain4_uz+Strain_Flow5*ustrain5_uz&
     +Rotation_Flow3*uomega1_uz+Rotation_Flow2*uomega2_uz+Rotation_Flow1*uomega3_uz

  dvdx_=Uniform_1*U_vx+Uniform_2*V_vx+Uniform_3*W_vx&
     +Strain_Flow1*ustrain1_vx+Strain_Flow2*ustrain2_vx+Strain_Flow3*ustrain3_vx&
     +Strain_Flow4*ustrain4_vx+Strain_Flow5*ustrain5_vx&
     +Rotation_Flow3*uomega1_vx+Rotation_Flow2*uomega2_vx+Rotation_Flow1*uomega3_vx

  dvdy_=Uniform_1*U_vy+Uniform_2*V_vy+Uniform_3*W_vy&
     +Strain_Flow1*ustrain1_vy+Strain_Flow2*ustrain2_vy+Strain_Flow3*ustrain3_vy&
     +Strain_Flow4*ustrain4_vy+Strain_Flow5*ustrain5_vy&
     +Rotation_Flow3*uomega1_vy+Rotation_Flow2*uomega2_vy+Rotation_Flow1*uomega3_vy

  dvdz_=Uniform_1*U_vz+Uniform_2*V_vz+Uniform_3*W_vz&
     +Strain_Flow1*ustrain1_vz+Strain_Flow2*ustrain2_vz+Strain_Flow3*ustrain3_vz&
     +Strain_Flow4*ustrain4_vz+Strain_Flow5*ustrain5_vz&
     +Rotation_Flow3*uomega1_vz+Rotation_Flow2*uomega2_vz+Rotation_Flow1*uomega3_vz

  dwdx_=Uniform_1*U_wx+Uniform_2*V_wx+Uniform_3*W_wx&
     +Strain_Flow1*ustrain1_wx+Strain_Flow2*ustrain2_wx+Strain_Flow3*ustrain3_wx&
     +Strain_Flow4*ustrain4_wx+Strain_Flow5*ustrain5_wx&
     +Rotation_Flow3*uomega1_wx+Rotation_Flow2*uomega2_wx+Rotation_Flow1*uomega3_wx

  dwdy_=Uniform_1*U_wy+Uniform_2*V_wy+Uniform_3*W_wy&
     +Strain_Flow1*ustrain1_wy+Strain_Flow2*ustrain2_wy+Strain_Flow3*ustrain3_wy&
     +Strain_Flow4*ustrain4_wy+Strain_Flow5*ustrain5_wy&
     +Rotation_Flow3*uomega1_wy+Rotation_Flow2*uomega2_wy+Rotation_Flow1*uomega3_wy

  dwdz_=Uniform_1*U_wz+Uniform_2*V_wz+Uniform_3*W_wz&
     +Strain_Flow1*ustrain1_wz+Strain_Flow2*ustrain2_wz+Strain_Flow3*ustrain3_wz&
     +Strain_Flow4*ustrain4_wz+Strain_Flow5*ustrain5_wz&
     +Rotation_Flow3*uomega1_wz+Rotation_Flow2*uomega2_wz+Rotation_Flow1*uomega3_wz

  deallocate(U_velx,U_vely,U_velz)
  deallocate(V_velx,V_vely,V_velz)
  deallocate(W_velx,W_vely,W_velz)
  deallocate(omega1_velx,omega1_vely,omega1_velz)
  deallocate(omega2_velx,omega2_vely,omega2_velz)
  deallocate(omega3_velx,omega3_vely,omega3_velz)
  deallocate(strain1_velx,strain1_vely,strain1_velz)
  deallocate(strain2_velx,strain2_vely,strain2_velz)
  deallocate(strain3_velx,strain3_vely,strain3_velz)
  deallocate(strain4_velx,strain4_vely,strain4_velz)
  deallocate(strain5_velx,strain5_vely,strain5_velz)


  deallocate(U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz)
  deallocate(V_ux,V_uy,V_uz,V_vx,V_vy,V_vz,V_wx,V_wy,V_wz)
  deallocate(W_ux,W_uy,W_uz,W_vx,W_vy,W_vz,W_wx,W_wy,W_wz)
  deallocate(uomega1_ux,uomega1_uy,uomega1_uz,uomega1_vx)
  deallocate(uomega1_vy,uomega1_vz,uomega1_wx,uomega1_wy,uomega1_wz)
  deallocate(uomega2_ux,uomega2_uy,uomega2_uz,uomega2_vx)
  deallocate(uomega2_vy,uomega2_vz,uomega2_wx,uomega2_wy,uomega2_wz)
  deallocate(uomega3_ux,uomega3_uy,uomega3_uz,uomega3_vx)
  deallocate(uomega3_vy,uomega3_vz,uomega3_wx,uomega3_wy,uomega3_wz)
  deallocate(ustrain1_ux,ustrain1_uy,ustrain1_uz,ustrain1_vx)
  deallocate(ustrain1_vy,ustrain1_vz,ustrain1_wx,ustrain1_wy,ustrain1_wz)
  deallocate(ustrain2_ux,ustrain2_uy,ustrain2_uz,ustrain2_vx)
  deallocate(ustrain2_vy,ustrain2_vz,ustrain2_wx,ustrain2_wy,ustrain2_wz)
  deallocate(ustrain3_ux,ustrain3_uy,ustrain3_uz,ustrain3_vx)
  deallocate(ustrain3_vy,ustrain3_vz,ustrain3_wx,ustrain3_wy,ustrain3_wz)
  deallocate(ustrain4_ux,ustrain4_uy,ustrain4_uz,ustrain4_vx)
  deallocate(ustrain4_vy,ustrain4_vz,ustrain4_wx,ustrain4_wy,ustrain4_wz)
  deallocate(ustrain5_ux,ustrain5_uy,ustrain5_uz,ustrain5_vx)
  deallocate(ustrain5_vy,ustrain5_vz,ustrain5_wx,ustrain5_wy,ustrain5_wz)


  if (inx.eq.1) then
    dudx_pert_(1:(Nxinternal+1)*(NyLocPres*NzLocPres))=-1.d0*FardudxBody;
    dvdx_pert_(1:(Nxinternal+1)*(NyLocPres*NzLocPres))=-1.d0*FardvdxBody;
    dwdx_pert_(1:(Nxinternal+1)*(NyLocPres*NzLocPres))=-1.d0*FardwdxBody
    dudy_pert_(1:(Nxinternal+1)*(NyLocPres*NzLocPres))=-1.d0*FardudyBody;
    dvdy_pert_(1:(Nxinternal+1)*(NyLocPres*NzLocPres))=-1.d0*FardvdyBody;
    dwdy_pert_(1:(Nxinternal+1)*(NyLocPres*NzLocPres))=-1.d0*FardwdyBody
    dudz_pert_(1:(Nxinternal+1)*(NyLocPres*NzLocPres))=-1.d0*FardudzBody;
    dvdz_pert_(1:(Nxinternal+1)*(NyLocPres*NzLocPres))=-1.d0*FardvdzBody;
    dwdz_pert_(1:(Nxinternal+1)*(NyLocPres*NzLocPres))=-1.d0*FardwdzBody
    u_undist_ (1:(Nxinternal+1)*(NyLocPres*NzLocPres))=u_local_Undist_Pgrid_internal
    v_undist_ (1:(Nxinternal+1)*(NyLocPres*NzLocPres))=v_local_Undist_Pgrid_internal
    w_undist_ (1:(Nxinternal+1)*(NyLocPres*NzLocPres))=w_local_Undist_Pgrid_internal

    a1=1+(Nxinternal+1)*(NyLocPres*NzLocPres)
    dudx_pert_(a1:local_length_Elast_lin)=dudx_(NyLocPres*NzLocPres+1:local_length_Pres)
    dvdx_pert_(a1:local_length_Elast_lin)=dvdx_(NyLocPres*NzLocPres+1:local_length_Pres)
    dwdx_pert_(a1:local_length_Elast_lin)=dwdx_(NyLocPres*NzLocPres+1:local_length_Pres)
    dudy_pert_(a1:local_length_Elast_lin)=dudy_(NyLocPres*NzLocPres+1:local_length_Pres)
    dvdy_pert_(a1:local_length_Elast_lin)=dvdy_(NyLocPres*NzLocPres+1:local_length_Pres)
    dwdy_pert_(a1:local_length_Elast_lin)=dwdy_(NyLocPres*NzLocPres+1:local_length_Pres)
    dudz_pert_(a1:local_length_Elast_lin)=dudz_(NyLocPres*NzLocPres+1:local_length_Pres)
    dvdz_pert_(a1:local_length_Elast_lin)=dvdz_(NyLocPres*NzLocPres+1:local_length_Pres)
    dwdz_pert_(a1:local_length_Elast_lin)=dwdz_(NyLocPres*NzLocPres+1:local_length_Pres)
    u_undist_ (a1:local_length_Elast_lin)=u_local_Undist_Pgrid(NyLocPres*NzLocPres+1:local_length_Pres)
    v_undist_ (a1:local_length_Elast_lin)=v_local_Undist_Pgrid(NyLocPres*NzLocPres+1:local_length_Pres)
    w_undist_ (a1:local_length_Elast_lin)=w_local_Undist_Pgrid(NyLocPres*NzLocPres+1:local_length_Pres)
  else
    dudx_pert_=dudx_
    dvdx_pert_=dvdx_
    dwdx_pert_=dwdx_
    dudy_pert_=dudy_
    dvdy_pert_=dvdy_
    dwdy_pert_=dwdy_
    dudz_pert_=dudz_
    dvdz_pert_=dvdz_
    dwdz_pert_=dwdz_
    u_undist_ =u_local_Undist_Pgrid
    v_undist_ =v_local_Undist_Pgrid
    w_undist_ =w_local_Undist_Pgrid

  endif
  dudx_=dudx_+FardudxBody;dudy_=dudy_+FardudyBody;dudz_=dudz_+FardudzBody;
  dvdx_=dvdx_+FardvdxBody;dvdy_=dvdy_+FardvdyBody;dvdz_=dvdz_+FardvdzBody;
  dwdx_=dwdx_+FardwdxBody;dwdy_=dwdy_+FardwdyBody;dwdz_=dwdz_+FardwdzBody;
  uonp_=uonp_+u_local_Undist_Pgrid;
  vonp_=vonp_+v_local_Undist_Pgrid;
  wonp_=wonp_+w_local_Undist_Pgrid;

  if (inx.eq.NProcX) then
    !!!! --------- Making convection zero at the incoming boundary points is equivalent to applying bcs  ---------
    do k=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        bb =j_local+(k_local-1)*NyLocPres+(NxLocPres -1)*NyLocPres*NzLocPres
        bb2=j_local+(k_local-1)*NyLocPres+(NxLocElast-1)*NyLocPres*NzLocPres
        FFa=(dsinh(x(Nx+1))**2+dsin(y(j))**2)*focus
        Fluxxi1= (dcosh(x(Nx+1))*dsin(y(j))*dcos(z(k))/FFa)*uonp_(bb)&
        +(dcosh(x(Nx+1))*dsin(y(j))*dsin(z(k))/FFa)*vonp_(bb)&
        +(dsinh(x(Nx+1))*dcos(y(j))           /FFa)*wonp_(bb)
        if(Fluxxi1.le.0.d0) then ! Apply the Bounday Condition if incoming streamline
          uonp_(bb)=0.d0
          vonp_(bb)=0.d0
          wonp_(bb)=0.d0
          u_undist_ (bb2)=0.d0
          v_undist_ (bb2)=0.d0
          w_undist_ (bb2)=0.d0
        endif
      enddo;
    enddo
  endif

  ! **** Getting rid of values on z=1, Nz+1 ****
  do i=min_index_Nx_pres,max_index_Nx_pres;
    i_local=i-min_index_Nx_pres+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        if (k.eq.1.or.k.eq.Nz+1)then
          bb=j_local+(k_local-1)*NyLocPres+(i_local-1)*NyLocPres*NzLocPres
          dudx_(bb)=0.d0;dvdx_(bb)=0.d0;dwdx_(bb)=0.d0;
          dudy_(bb)=0.d0;dvdy_(bb)=0.d0;dwdy_(bb)=0.d0;
          dudz_(bb)=0.d0;dvdz_(bb)=0.d0;dwdz_(bb)=0.d0;
          uonp_(bb)=0.d0;vonp_(bb)=0.d0;wonp_(bb)=0.d0;
        endif
      enddo;
    enddo;
  enddo
  do i=min_index_Nx_elast,max_index_Nx_elast;
    i_local=i-min_index_Nx_elast+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        if (k.eq.1.or.k.eq.Nz+1)then
          bb=j_local+(k_local-1)*NyLocPres+(i_local-1)*NyLocPres*NzLocPres
          dudx_pert_(bb)=0.d0;dvdx_pert_(bb)=0.d0;dwdx_pert_(bb)=0.d0;
          dudy_pert_(bb)=0.d0;dvdy_pert_(bb)=0.d0;dwdy_pert_(bb)=0.d0;
          dudz_pert_(bb)=0.d0;dvdz_pert_(bb)=0.d0;dwdz_pert_(bb)=0.d0;
          u_undist_(bb)=0.d0;v_undist_(bb)=0.d0;w_undist_(bb)=0.d0;
        endif
      enddo;
    enddo;
  enddo
  if (IRANK.eq.0) print*,'Vel Decompositions',&
  Uniform_1,Uniform_2,Uniform_3,&
  Strain_Flow1,Strain_Flow2,Strain_Flow3,Strain_Flow4,Strain_Flow5,&
  Rotation_Flow1,Rotation_Flow2,Rotation_Flow3
  if (IRANK.eq.0) print*,'Vel Gradients',&
  maxval(dudx_),maxval(dvdx_),maxval(dwdx_),&
  maxval(dudy_),maxval(dvdy_),maxval(dwdy_),&
  maxval(dudz_),maxval(dvdz_),maxval(dwdz_),&
  maxval(uonp_),maxval(vonp_),maxval(wonp_)
end subroutine VelGradLocalEvalAnalytical

subroutine VelGradLocalEvalAnalytical_VelGrid(&
  dudx_,dvdx_,dwdx_,&
  dudy_,dvdy_,dwdy_,&
  dudz_,dvdz_,dwdz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer::bb,bb2,i,j,k,j_local,k_local,i_local
  real(8), dimension(1:local_length_Vel), intent(out) :: dudx_,dvdx_,dwdx_
  real(8), dimension(1:local_length_Vel), intent(out) :: dudy_,dvdy_,dwdy_
  real(8), dimension(1:local_length_Vel), intent(out) :: dudz_,dvdz_,dwdz_
  real(8),dimension(:),allocatable :: tracevelg_
  real(8) :: Fluxxi1,FFa
  integer :: a1

  real(8),dimension(:),allocatable :: U_velx,U_vely,U_velz,V_velx,V_vely,V_velz,W_velx,W_vely,W_velz
  real(8),dimension(:),allocatable :: omega1_velx,omega1_vely,omega1_velz
  real(8),dimension(:),allocatable :: omega2_velx,omega2_vely,omega2_velz
  real(8),dimension(:),allocatable :: omega3_velx,omega3_vely,omega3_velz
  real(8),dimension(:),allocatable :: strain1_velx,strain1_vely,strain1_velz
  real(8),dimension(:),allocatable :: strain2_velx,strain2_vely,strain2_velz
  real(8),dimension(:),allocatable :: strain3_velx,strain3_vely,strain3_velz
  real(8),dimension(:),allocatable :: strain4_velx,strain4_vely,strain4_velz
  real(8),dimension(:),allocatable :: strain5_velx,strain5_vely,strain5_velz


  real(8),dimension(:),allocatable :: U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz
  real(8),dimension(:),allocatable :: V_ux,V_uy,V_uz,V_vx,V_vy,V_vz,V_wx,V_wy,V_wz
  real(8),dimension(:),allocatable :: W_ux,W_uy,W_uz,W_vx,W_vy,W_vz,W_wx,W_wy,W_wz
  real(8),dimension(:),allocatable :: uomega1_ux,uomega1_uy,uomega1_uz,uomega1_vx
  real(8),dimension(:),allocatable :: uomega1_vy,uomega1_vz,uomega1_wx,uomega1_wy,uomega1_wz
  real(8),dimension(:),allocatable :: uomega2_ux,uomega2_uy,uomega2_uz,uomega2_vx
  real(8),dimension(:),allocatable :: uomega2_vy,uomega2_vz,uomega2_wx,uomega2_wy,uomega2_wz
  real(8),dimension(:),allocatable :: uomega3_ux,uomega3_uy,uomega3_uz,uomega3_vx
  real(8),dimension(:),allocatable :: uomega3_vy,uomega3_vz,uomega3_wx,uomega3_wy,uomega3_wz
  real(8),dimension(:),allocatable :: ustrain1_ux,ustrain1_uy,ustrain1_uz,ustrain1_vx
  real(8),dimension(:),allocatable :: ustrain1_vy,ustrain1_vz,ustrain1_wx,ustrain1_wy,ustrain1_wz
  real(8),dimension(:),allocatable :: ustrain2_ux,ustrain2_uy,ustrain2_uz,ustrain2_vx
  real(8),dimension(:),allocatable :: ustrain2_vy,ustrain2_vz,ustrain2_wx,ustrain2_wy,ustrain2_wz
  real(8),dimension(:),allocatable :: ustrain3_ux,ustrain3_uy,ustrain3_uz,ustrain3_vx
  real(8),dimension(:),allocatable :: ustrain3_vy,ustrain3_vz,ustrain3_wx,ustrain3_wy,ustrain3_wz
  real(8),dimension(:),allocatable :: ustrain4_ux,ustrain4_uy,ustrain4_uz,ustrain4_vx
  real(8),dimension(:),allocatable :: ustrain4_vy,ustrain4_vz,ustrain4_wx,ustrain4_wy,ustrain4_wz
  real(8),dimension(:),allocatable :: ustrain5_ux,ustrain5_uy,ustrain5_uz,ustrain5_vx
  real(8),dimension(:),allocatable :: ustrain5_vy,ustrain5_vz,ustrain5_wx,ustrain5_wy,ustrain5_wz

  allocate(U_velx(1:local_length_vel),U_vely(1:local_length_vel),U_velz(1:local_length_vel))
  allocate(V_velx(1:local_length_vel),V_vely(1:local_length_vel),V_velz(1:local_length_vel))
  allocate(W_velx(1:local_length_vel),W_vely(1:local_length_vel),W_velz(1:local_length_vel))
  allocate(omega1_velx(1:local_length_vel),omega1_vely(1:local_length_vel),omega1_velz(1:local_length_vel))
  allocate(omega2_velx(1:local_length_vel),omega2_vely(1:local_length_vel),omega2_velz(1:local_length_vel))
  allocate(omega3_velx(1:local_length_vel),omega3_vely(1:local_length_vel),omega3_velz(1:local_length_vel))
  allocate(strain1_velx(1:local_length_vel),strain1_vely(1:local_length_vel),strain1_velz(1:local_length_vel))
  allocate(strain2_velx(1:local_length_vel),strain2_vely(1:local_length_vel),strain2_velz(1:local_length_vel))
  allocate(strain3_velx(1:local_length_vel),strain3_vely(1:local_length_vel),strain3_velz(1:local_length_vel))
  allocate(strain4_velx(1:local_length_vel),strain4_vely(1:local_length_vel),strain4_velz(1:local_length_vel))
  allocate(strain5_velx(1:local_length_vel),strain5_vely(1:local_length_vel),strain5_velz(1:local_length_vel))
  ! These are the perturbation velocities
  ! call translation_vel_U(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,U_vel);
  ! call translation_vel_V(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,V_vel)
  ! call translation_vel_W(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,W_vel);
  call translation_U_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,U_velx,U_vely,U_velz)
  call translation_V_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,V_velx,V_vely,V_velz)
  call translation_W_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,W_velx,W_vely,W_velz)
  call rot_omega1_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,omega1_velx,omega1_vely,omega1_velz)
  call rot_omega2_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,omega2_velx,omega2_vely,omega2_velz)
  call rot_omega3_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,omega3_velx,omega3_vely,omega3_velz)
  call strain_1_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain1_velx,strain1_vely,strain1_velz)
  call strain_2_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain2_velx,strain2_vely,strain2_velz)
  call strain_3_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain3_velx,strain3_vely,strain3_velz)
  call strain_4_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain4_velx,strain4_vely,strain4_velz)
  call strain_5_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain5_velx,strain5_vely,strain5_velz)

  allocate(U_ux(1:local_length_vel),U_uy(1:local_length_vel),U_uz(1:local_length_vel))
  allocate(U_vx(1:local_length_vel),U_vy(1:local_length_vel),U_vz(1:local_length_vel))
  allocate(U_wx(1:local_length_vel),U_wy(1:local_length_vel),U_wz(1:local_length_vel))
  allocate(V_ux(1:local_length_vel),V_uy(1:local_length_vel),V_uz(1:local_length_vel))
  allocate(V_vx(1:local_length_vel),V_vy(1:local_length_vel),V_vz(1:local_length_vel))
  allocate(V_wx(1:local_length_vel),V_wy(1:local_length_vel),V_wz(1:local_length_vel))
  allocate(W_ux(1:local_length_vel),W_uy(1:local_length_vel),W_uz(1:local_length_vel))
  allocate(W_vx(1:local_length_vel),W_vy(1:local_length_vel),W_vz(1:local_length_vel))
  allocate(W_wx(1:local_length_vel),W_wy(1:local_length_vel),W_wz(1:local_length_vel))
  allocate(uomega1_ux(1:local_length_vel),uomega1_uy(1:local_length_vel),uomega1_uz(1:local_length_vel))
  allocate(uomega1_vx(1:local_length_vel),uomega1_vy(1:local_length_vel),uomega1_vz(1:local_length_vel))
  allocate(uomega1_wx(1:local_length_vel),uomega1_wy(1:local_length_vel),uomega1_wz(1:local_length_vel))
  allocate(uomega2_ux(1:local_length_vel),uomega2_uy(1:local_length_vel),uomega2_uz(1:local_length_vel))
  allocate(uomega2_vx(1:local_length_vel),uomega2_vy(1:local_length_vel),uomega2_vz(1:local_length_vel))
  allocate(uomega2_wx(1:local_length_vel),uomega2_wy(1:local_length_vel),uomega2_wz(1:local_length_vel))
  allocate(uomega3_ux(1:local_length_vel),uomega3_uy(1:local_length_vel),uomega3_uz(1:local_length_vel))
  allocate(uomega3_vx(1:local_length_vel),uomega3_vy(1:local_length_vel),uomega3_vz(1:local_length_vel))
  allocate(uomega3_wx(1:local_length_vel),uomega3_wy(1:local_length_vel),uomega3_wz(1:local_length_vel))
  allocate(ustrain1_ux(1:local_length_vel),ustrain1_uy(1:local_length_vel),ustrain1_uz(1:local_length_vel))
  allocate(ustrain1_vx(1:local_length_vel),ustrain1_vy(1:local_length_vel),ustrain1_vz(1:local_length_vel))
  allocate(ustrain1_wx(1:local_length_vel),ustrain1_wy(1:local_length_vel),ustrain1_wz(1:local_length_vel))
  allocate(ustrain2_ux(1:local_length_vel),ustrain2_uy(1:local_length_vel),ustrain2_uz(1:local_length_vel))
  allocate(ustrain2_vx(1:local_length_vel),ustrain2_vy(1:local_length_vel),ustrain2_vz(1:local_length_vel))
  allocate(ustrain2_wx(1:local_length_vel),ustrain2_wy(1:local_length_vel),ustrain2_wz(1:local_length_vel))
  allocate(ustrain3_ux(1:local_length_vel),ustrain3_uy(1:local_length_vel),ustrain3_uz(1:local_length_vel))
  allocate(ustrain3_vx(1:local_length_vel),ustrain3_vy(1:local_length_vel),ustrain3_vz(1:local_length_vel))
  allocate(ustrain3_wx(1:local_length_vel),ustrain3_wy(1:local_length_vel),ustrain3_wz(1:local_length_vel))
  allocate(ustrain4_ux(1:local_length_vel),ustrain4_uy(1:local_length_vel),ustrain4_uz(1:local_length_vel))
  allocate(ustrain4_vx(1:local_length_vel),ustrain4_vy(1:local_length_vel),ustrain4_vz(1:local_length_vel))
  allocate(ustrain4_wx(1:local_length_vel),ustrain4_wy(1:local_length_vel),ustrain4_wz(1:local_length_vel))
  allocate(ustrain5_ux(1:local_length_vel),ustrain5_uy(1:local_length_vel),ustrain5_uz(1:local_length_vel))
  allocate(ustrain5_vx(1:local_length_vel),ustrain5_vy(1:local_length_vel),ustrain5_vz(1:local_length_vel))
  allocate(ustrain5_wx(1:local_length_vel),ustrain5_wy(1:local_length_vel),ustrain5_wz(1:local_length_vel))

  ! These are perturbation gradients which for the translation problem are the gradients
   call translation_U_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz)
   call translation_V_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          V_ux,V_uy,V_uz,V_vx,V_vy,V_vz,V_wx,V_wy,V_wz)
   call translation_W_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          W_ux,W_uy,W_uz,W_vx,W_vy,W_vz,W_wx,W_wy,W_wz)

  call strain_1_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          ustrain1_ux,ustrain1_uy,ustrain1_uz,ustrain1_vx,ustrain1_vy,ustrain1_vz,&
          ustrain1_wx,ustrain1_wy,ustrain1_wz)
  call strain_2_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          ustrain2_ux,ustrain2_uy,ustrain2_uz,ustrain2_vx,ustrain2_vy,ustrain2_vz,&
          ustrain2_wx,ustrain2_wy,ustrain2_wz)
  call strain_3_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          ustrain3_ux,ustrain3_uy,ustrain3_uz,ustrain3_vx,ustrain3_vy,ustrain3_vz,&
          ustrain3_wx,ustrain3_wy,ustrain3_wz)
  call strain_4_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          ustrain4_ux,ustrain4_uy,ustrain4_uz,ustrain4_vx,ustrain4_vy,ustrain4_vz,&
          ustrain4_wx,ustrain4_wy,ustrain4_wz)
  call strain_5_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          ustrain5_ux,ustrain5_uy,ustrain5_uz,ustrain5_vx,ustrain5_vy,ustrain5_vz,&
          ustrain5_wx,ustrain5_wy,ustrain5_wz)

  call rot_omega1_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          uomega1_ux,uomega1_uy,uomega1_uz,uomega1_vx,uomega1_vy,uomega1_vz,&
          uomega1_wx,uomega1_wy,uomega1_wz)
  call rot_omega2_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          uomega2_ux,uomega2_uy,uomega2_uz,uomega2_vx,uomega2_vy,uomega2_vz,&
          uomega2_wx,uomega2_wy,uomega2_wz)
  call rot_omega3_vel_grads(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,&
          uomega3_ux,uomega3_uy,uomega3_uz,uomega3_vx,uomega3_vy,uomega3_vz,&
          uomega3_wx,uomega3_wy,uomega3_wz)


  dudx_=Uniform_1*U_ux+Uniform_2*V_ux+Uniform_3*W_ux&
     +Strain_Flow1*ustrain1_ux+Strain_Flow2*ustrain2_ux+Strain_Flow3*ustrain3_ux&
     +Strain_Flow4*ustrain4_ux+Strain_Flow5*ustrain5_ux&
     +Rotation_Flow3*uomega1_ux+Rotation_Flow2*uomega2_ux+Rotation_Flow1*uomega3_ux

  dudy_=Uniform_1*U_uy+Uniform_2*V_uy+Uniform_3*W_uy&
     +Strain_Flow1*ustrain1_uy+Strain_Flow2*ustrain2_uy+Strain_Flow3*ustrain3_uy&
     +Strain_Flow4*ustrain4_uy+Strain_Flow5*ustrain5_uy&
     +Rotation_Flow3*uomega1_uy+Rotation_Flow2*uomega2_uy+Rotation_Flow1*uomega3_uy

  dudz_=Uniform_1*U_uz+Uniform_2*V_uz+Uniform_3*W_uz&
     +Strain_Flow1*ustrain1_uz+Strain_Flow2*ustrain2_uz+Strain_Flow3*ustrain3_uz&
     +Strain_Flow4*ustrain4_uz+Strain_Flow5*ustrain5_uz&
     +Rotation_Flow3*uomega1_uz+Rotation_Flow2*uomega2_uz+Rotation_Flow1*uomega3_uz

  dvdx_=Uniform_1*U_vx+Uniform_2*V_vx+Uniform_3*W_vx&
     +Strain_Flow1*ustrain1_vx+Strain_Flow2*ustrain2_vx+Strain_Flow3*ustrain3_vx&
     +Strain_Flow4*ustrain4_vx+Strain_Flow5*ustrain5_vx&
     +Rotation_Flow3*uomega1_vx+Rotation_Flow2*uomega2_vx+Rotation_Flow1*uomega3_vx

  dvdy_=Uniform_1*U_vy+Uniform_2*V_vy+Uniform_3*W_vy&
     +Strain_Flow1*ustrain1_vy+Strain_Flow2*ustrain2_vy+Strain_Flow3*ustrain3_vy&
     +Strain_Flow4*ustrain4_vy+Strain_Flow5*ustrain5_vy&
     +Rotation_Flow3*uomega1_vy+Rotation_Flow2*uomega2_vy+Rotation_Flow1*uomega3_vy

  dvdz_=Uniform_1*U_vz+Uniform_2*V_vz+Uniform_3*W_vz&
     +Strain_Flow1*ustrain1_vz+Strain_Flow2*ustrain2_vz+Strain_Flow3*ustrain3_vz&
     +Strain_Flow4*ustrain4_vz+Strain_Flow5*ustrain5_vz&
     +Rotation_Flow3*uomega1_vz+Rotation_Flow2*uomega2_vz+Rotation_Flow1*uomega3_vz

  dwdx_=Uniform_1*U_wx+Uniform_2*V_wx+Uniform_3*W_wx&
     +Strain_Flow1*ustrain1_wx+Strain_Flow2*ustrain2_wx+Strain_Flow3*ustrain3_wx&
     +Strain_Flow4*ustrain4_wx+Strain_Flow5*ustrain5_wx&
     +Rotation_Flow3*uomega1_wx+Rotation_Flow2*uomega2_wx+Rotation_Flow1*uomega3_wx

  dwdy_=Uniform_1*U_wy+Uniform_2*V_wy+Uniform_3*W_wy&
     +Strain_Flow1*ustrain1_wy+Strain_Flow2*ustrain2_wy+Strain_Flow3*ustrain3_wy&
     +Strain_Flow4*ustrain4_wy+Strain_Flow5*ustrain5_wy&
     +Rotation_Flow3*uomega1_wy+Rotation_Flow2*uomega2_wy+Rotation_Flow1*uomega3_wy

  dwdz_=Uniform_1*U_wz+Uniform_2*V_wz+Uniform_3*W_wz&
     +Strain_Flow1*ustrain1_wz+Strain_Flow2*ustrain2_wz+Strain_Flow3*ustrain3_wz&
     +Strain_Flow4*ustrain4_wz+Strain_Flow5*ustrain5_wz&
     +Rotation_Flow3*uomega1_wz+Rotation_Flow2*uomega2_wz+Rotation_Flow1*uomega3_wz

  deallocate(U_velx,U_vely,U_velz)
  deallocate(V_velx,V_vely,V_velz)
  deallocate(W_velx,W_vely,W_velz)
  deallocate(omega1_velx,omega1_vely,omega1_velz)
  deallocate(omega2_velx,omega2_vely,omega2_velz)
  deallocate(omega3_velx,omega3_vely,omega3_velz)
  deallocate(strain1_velx,strain1_vely,strain1_velz)
  deallocate(strain2_velx,strain2_vely,strain2_velz)
  deallocate(strain3_velx,strain3_vely,strain3_velz)
  deallocate(strain4_velx,strain4_vely,strain4_velz)
  deallocate(strain5_velx,strain5_vely,strain5_velz)


  deallocate(U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz)
  deallocate(V_ux,V_uy,V_uz,V_vx,V_vy,V_vz,V_wx,V_wy,V_wz)
  deallocate(W_ux,W_uy,W_uz,W_vx,W_vy,W_vz,W_wx,W_wy,W_wz)
  deallocate(uomega1_ux,uomega1_uy,uomega1_uz,uomega1_vx)
  deallocate(uomega1_vy,uomega1_vz,uomega1_wx,uomega1_wy,uomega1_wz)
  deallocate(uomega2_ux,uomega2_uy,uomega2_uz,uomega2_vx)
  deallocate(uomega2_vy,uomega2_vz,uomega2_wx,uomega2_wy,uomega2_wz)
  deallocate(uomega3_ux,uomega3_uy,uomega3_uz,uomega3_vx)
  deallocate(uomega3_vy,uomega3_vz,uomega3_wx,uomega3_wy,uomega3_wz)
  deallocate(ustrain1_ux,ustrain1_uy,ustrain1_uz,ustrain1_vx)
  deallocate(ustrain1_vy,ustrain1_vz,ustrain1_wx,ustrain1_wy,ustrain1_wz)
  deallocate(ustrain2_ux,ustrain2_uy,ustrain2_uz,ustrain2_vx)
  deallocate(ustrain2_vy,ustrain2_vz,ustrain2_wx,ustrain2_wy,ustrain2_wz)
  deallocate(ustrain3_ux,ustrain3_uy,ustrain3_uz,ustrain3_vx)
  deallocate(ustrain3_vy,ustrain3_vz,ustrain3_wx,ustrain3_wy,ustrain3_wz)
  deallocate(ustrain4_ux,ustrain4_uy,ustrain4_uz,ustrain4_vx)
  deallocate(ustrain4_vy,ustrain4_vz,ustrain4_wx,ustrain4_wy,ustrain4_wz)
  deallocate(ustrain5_ux,ustrain5_uy,ustrain5_uz,ustrain5_vx)
  deallocate(ustrain5_vy,ustrain5_vz,ustrain5_wx,ustrain5_wy,ustrain5_wz)


  dudx_=dudx_+FardudxBody;dudy_=dudy_+FardudyBody;dudz_=dudz_+FardudzBody;
  dvdx_=dvdx_+FardvdxBody;dvdy_=dvdy_+FardvdyBody;dvdz_=dvdz_+FardvdzBody;
  dwdx_=dwdx_+FardwdxBody;dwdy_=dwdy_+FardwdyBody;dwdz_=dwdz_+FardwdzBody;

end subroutine VelGradLocalEvalAnalytical_VelGrid



subroutine AnalyticalVelGrid(u_,v_,w_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer::bb,bb2,i,j,k,j_local,k_local,i_local
  real(8), dimension(1:local_length_Vel), intent(out) :: u_,v_,w_
  real(8),dimension(:),allocatable :: tracevelg_
  real(8) :: Fluxxi1,FFa
  integer :: a1

  real(8),dimension(:),allocatable :: U_velx,U_vely,U_velz,V_velx,V_vely,V_velz,W_velx,W_vely,W_velz
  real(8),dimension(:),allocatable :: omega1_velx,omega1_vely,omega1_velz
  real(8),dimension(:),allocatable :: omega2_velx,omega2_vely,omega2_velz
  real(8),dimension(:),allocatable :: omega3_velx,omega3_vely,omega3_velz
  real(8),dimension(:),allocatable :: strain1_velx,strain1_vely,strain1_velz
  real(8),dimension(:),allocatable :: strain2_velx,strain2_vely,strain2_velz
  real(8),dimension(:),allocatable :: strain3_velx,strain3_vely,strain3_velz
  real(8),dimension(:),allocatable :: strain4_velx,strain4_vely,strain4_velz
  real(8),dimension(:),allocatable :: strain5_velx,strain5_vely,strain5_velz

  allocate(U_velx(1:local_length_vel),U_vely(1:local_length_vel),U_velz(1:local_length_vel))
  allocate(V_velx(1:local_length_vel),V_vely(1:local_length_vel),V_velz(1:local_length_vel))
  allocate(W_velx(1:local_length_vel),W_vely(1:local_length_vel),W_velz(1:local_length_vel))
  allocate(omega1_velx(1:local_length_vel),omega1_vely(1:local_length_vel),omega1_velz(1:local_length_vel))
  allocate(omega2_velx(1:local_length_vel),omega2_vely(1:local_length_vel),omega2_velz(1:local_length_vel))
  allocate(omega3_velx(1:local_length_vel),omega3_vely(1:local_length_vel),omega3_velz(1:local_length_vel))
  allocate(strain1_velx(1:local_length_vel),strain1_vely(1:local_length_vel),strain1_velz(1:local_length_vel))
  allocate(strain2_velx(1:local_length_vel),strain2_vely(1:local_length_vel),strain2_velz(1:local_length_vel))
  allocate(strain3_velx(1:local_length_vel),strain3_vely(1:local_length_vel),strain3_velz(1:local_length_vel))
  allocate(strain4_velx(1:local_length_vel),strain4_vely(1:local_length_vel),strain4_velz(1:local_length_vel))
  allocate(strain5_velx(1:local_length_vel),strain5_vely(1:local_length_vel),strain5_velz(1:local_length_vel))

  ! These are the perturbation velocities
  call translation_U_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,U_velx,U_vely,U_velz)
  call translation_V_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,V_velx,V_vely,V_velz)
  call translation_W_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,W_velx,W_vely,W_velz)
  call rot_omega1_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,omega1_velx,omega1_vely,omega1_velz)
  call rot_omega2_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,omega2_velx,omega2_vely,omega2_velz)
  call rot_omega3_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,omega3_velx,omega3_vely,omega3_velz)
  call strain_1_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain1_velx,strain1_vely,strain1_velz)
  call strain_2_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain2_velx,strain2_vely,strain2_velz)
  call strain_3_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain3_velx,strain3_vely,strain3_velz)
  call strain_4_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain4_velx,strain4_vely,strain4_velz)
  call strain_5_vel(xh(1),local_length_vel,xh_3D,yh_3D,zh_3D,focus,strain5_velx,strain5_vely,strain5_velz)

  u_=Uniform_1*U_velx+Uniform_2*V_velx+Uniform_3*W_velx &
    +Strain_Flow1*strain1_velx+Strain_Flow2*strain2_velx+Strain_Flow3*strain3_velx &
    +Strain_Flow4*strain4_velx+Strain_Flow5*strain5_velx &
    +Rotation_Flow3*omega1_velx+Rotation_Flow2*omega2_velx+Rotation_Flow1*omega3_velx
  v_=Uniform_1*U_vely+Uniform_2*V_vely+Uniform_3*W_vely &
    +Strain_Flow1*strain1_vely+Strain_Flow2*strain2_vely+Strain_Flow3*strain3_vely &
    +Strain_Flow4*strain4_vely+Strain_Flow5*strain5_vely &
    +Rotation_Flow3*omega1_vely+Rotation_Flow2*omega2_vely+Rotation_Flow1*omega3_vely
  w_=Uniform_1*U_velz+Uniform_2*V_velz+Uniform_3*W_velz &
    +Strain_Flow1*strain1_velz+Strain_Flow2*strain2_velz+Strain_Flow3*strain3_velz &
    +Strain_Flow4*strain4_velz+Strain_Flow5*strain5_velz &
    +Rotation_Flow3*omega1_velz+Rotation_Flow2*omega2_velz+Rotation_Flow1*omega3_velz

  u_=u_+u_local_Undist;
  v_=v_+v_local_Undist;
  w_=w_+w_local_Undist;

  deallocate(U_velx,U_vely,U_velz)
  deallocate(V_velx,V_vely,V_velz)
  deallocate(W_velx,W_vely,W_velz)
  deallocate(omega1_velx,omega1_vely,omega1_velz)
  deallocate(omega2_velx,omega2_vely,omega2_velz)
  deallocate(omega3_velx,omega3_vely,omega3_velz)
  deallocate(strain1_velx,strain1_vely,strain1_velz)
  deallocate(strain2_velx,strain2_vely,strain2_velz)
  deallocate(strain3_velx,strain3_vely,strain3_velz)
  deallocate(strain4_velx,strain4_vely,strain4_velz)
  deallocate(strain5_velx,strain5_vely,strain5_velz)

end subroutine AnalyticalVelGrid

subroutine VelGradLocalEvalNonNewt(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_,dvdx_,dwdx_,&
  dudy_,dvdy_,dwdy_,&
  dudz_,dvdz_,dwdz_,&
  uonp_,vonp_,wonp_,&
  dudx_pert_,dvdx_pert_,dwdx_pert_,&
  dudy_pert_,dvdy_pert_,dwdy_pert_,&
  dudz_pert_,dvdz_pert_,dwdz_pert_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer::bb,i,j,k,j_local,k_local,i_local
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_,vel_y_in_,vel_z_in_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudx_,dvdx_,dwdx_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudy_,dvdy_,dwdy_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudz_,dvdz_,dwdz_
  real(8), dimension(1:local_length_Pres), intent(out) :: uonp_,vonp_,wonp_
  real(8), dimension(1:local_length_Elast_lin), intent(out) :: dudx_pert_,dvdx_pert_,dwdx_pert_
  real(8), dimension(1:local_length_Elast_lin), intent(out) :: dudy_pert_,dvdy_pert_,dwdy_pert_
  real(8), dimension(1:local_length_Elast_lin), intent(out) :: dudz_pert_,dvdz_pert_,dwdz_pert_
  integer :: a1
  real(8),dimension(:),allocatable :: tracevelg_

  call VelgradsLocalIndivEval(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_,dvdx_,dwdx_,dudy_,dvdy_,dwdy_,dudz_,dvdz_,dwdz_,uonp_,vonp_,wonp_)
  dudx_pert_=0.d0;dvdx_pert_=0.d0;dwdx_pert_=0.d0
  dudy_pert_=0.d0;dvdy_pert_=0.d0;dwdy_pert_=0.d0
  dudz_pert_=0.d0;dvdz_pert_=0.d0;dwdz_pert_=0.d0
  allocate(tracevelg_(1:local_length_Pres))
  tracevelg_=(dudx_+dvdy_+dwdz_)/3.d0
  dudx_=dudx_-tracevelg_
  dvdy_=dvdy_-tracevelg_
  dwdz_=dwdz_-tracevelg_
  deallocate(tracevelg_)
  if (inx.eq.1) then
    a1=1+(Nxinternal+1)*(NyLocPres*NzLocPres)
    dudx_pert_(a1:local_length_Elast_lin)=dudx_(NyLocPres*NzLocPres+1:local_length_Pres)
    dvdx_pert_(a1:local_length_Elast_lin)=dvdx_(NyLocPres*NzLocPres+1:local_length_Pres)
    dwdx_pert_(a1:local_length_Elast_lin)=dwdx_(NyLocPres*NzLocPres+1:local_length_Pres)
    dudy_pert_(a1:local_length_Elast_lin)=dudy_(NyLocPres*NzLocPres+1:local_length_Pres)
    dvdy_pert_(a1:local_length_Elast_lin)=dvdy_(NyLocPres*NzLocPres+1:local_length_Pres)
    dwdy_pert_(a1:local_length_Elast_lin)=dwdy_(NyLocPres*NzLocPres+1:local_length_Pres)
    dudz_pert_(a1:local_length_Elast_lin)=dudz_(NyLocPres*NzLocPres+1:local_length_Pres)
    dvdz_pert_(a1:local_length_Elast_lin)=dvdz_(NyLocPres*NzLocPres+1:local_length_Pres)
    dwdz_pert_(a1:local_length_Elast_lin)=dwdz_(NyLocPres*NzLocPres+1:local_length_Pres)
  else
    dudx_pert_=dudx_
    dvdx_pert_=dvdx_
    dwdx_pert_=dwdx_
    dudy_pert_=dudy_
    dvdy_pert_=dvdy_
    dwdy_pert_=dwdy_
    dudz_pert_=dudz_
    dvdz_pert_=dvdz_
    dwdz_pert_=dwdz_
  endif
  if (inx.eq.1) then
    uonp_(1:NyLocPres*NzLocPres)=0.d0
    vonp_(1:NyLocPres*NzLocPres)=0.d0
    wonp_(1:NyLocPres*NzLocPres)=0.d0
  endif
  if (inx.eq.NProcX) then
    ! Boundary point must always have undisturbed velocity and velocity gradients
    !!!!  local_length_Pres-NyLocPres*NzLocPres= (NxLocPres-1)*NyLocPres*NzLocPres
    uonp_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0
    vonp_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0
    wonp_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0

    dudx_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0;
    dudy_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0;
    dudz_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0
    dvdx_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0;
    dvdy_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0;
    dvdz_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0
    dwdx_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0;
    dwdy_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0;
    dwdz_((NxLocPres-1)*NyLocPres*NzLocPres+1:local_length_Pres)=0.d0

    !!!!  local_length_Elast_lin-NyLocPres*NzLocPres= (NxLocElast-1)*NyLocPres*NzLocPres
    dudx_pert_((NxLocElast-1)*NyLocPres*NzLocPres+1:local_length_Elast_lin)=0.d0;
    dudy_pert_((NxLocElast-1)*NyLocPres*NzLocPres+1:local_length_Elast_lin)=0.d0;
    dudz_pert_((NxLocElast-1)*NyLocPres*NzLocPres+1:local_length_Elast_lin)=0.d0
    dvdx_pert_((NxLocElast-1)*NyLocPres*NzLocPres+1:local_length_Elast_lin)=0.d0;
    dvdy_pert_((NxLocElast-1)*NyLocPres*NzLocPres+1:local_length_Elast_lin)=0.d0;
    dvdz_pert_((NxLocElast-1)*NyLocPres*NzLocPres+1:local_length_Elast_lin)=0.d0
    dwdx_pert_((NxLocElast-1)*NyLocPres*NzLocPres+1:local_length_Elast_lin)=0.d0;
    dwdy_pert_((NxLocElast-1)*NyLocPres*NzLocPres+1:local_length_Elast_lin)=0.d0;
    dwdz_pert_((NxLocElast-1)*NyLocPres*NzLocPres+1:local_length_Elast_lin)=0.d0
  endif

  do i=min_index_Nx_pres,max_index_Nx_pres;
    i_local=i-min_index_Nx_pres+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        if (k.eq.1.or.k.eq.Nz+1)then
          bb=j_local+(k_local-1)*NyLocPres+(i_local-1)*NyLocPres*NzLocPres
          dudx_(bb)=0.d0;dvdx_(bb)=0.d0;dwdx_(bb)=0.d0;
          dudy_(bb)=0.d0;dvdy_(bb)=0.d0;dwdy_(bb)=0.d0;
          dudz_(bb)=0.d0;dvdz_(bb)=0.d0;dwdz_(bb)=0.d0;
          uonp_(bb)=0.d0;vonp_(bb)=0.d0;wonp_(bb)=0.d0;
        endif
      enddo;
    enddo;
  enddo

  do i=min_index_Nx_elast,max_index_Nx_elast;
    i_local=i-min_index_Nx_elast+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        if (k.eq.1.or.k.eq.Nz+1)then
          bb=j_local+(k_local-1)*NyLocPres+(i_local-1)*NyLocPres*NzLocPres
          dudx_pert_(bb)=0.d0;dvdx_pert_(bb)=0.d0;dwdx_pert_(bb)=0.d0;
          dudy_pert_(bb)=0.d0;dvdy_pert_(bb)=0.d0;dwdy_pert_(bb)=0.d0;
          dudz_pert_(bb)=0.d0;dvdz_pert_(bb)=0.d0;dwdz_pert_(bb)=0.d0;
        endif
      enddo;
    enddo;
  enddo

end subroutine VelGradLocalEvalNonNewt

!===============================================================================
! Multiplies R.D.R^T: R is the eigenvector matrix and D is a diagonal matrix of
! eigenvalues, their log or exponential.
!===============================================================================
pure subroutine R_Diag_RT(R,D,MatOut)
  implicit none
  real(8),dimension(1:3,1:3),intent(in ):: R
  real(8),dimension(1:3    ),intent(in ):: D
  real(8),dimension(1:6    ),intent(out):: MatOut

  MatOut(1)=D(1)*R(1,1)**2 + D(2)*R(1,2)**2  + D(3)*R(1,3)**2
  MatOut(2)=D(1)*R(2,1)**2 + D(2)*R(2,2)**2  + D(3)*R(2,3)**2
  MatOut(3)=D(1)*R(3,1)**2 + D(2)*R(3,2)**2  + D(3)*R(3,3)**2
  MatOut(4)=D(1)*R(1,1)*R(2,1) + D(2)*R(1,2)*R(2,2)  + D(3)*R(1,3)*R(2,3)
  MatOut(5)=D(1)*R(1,1)*R(3,1) + D(2)*R(1,2)*R(3,2)  + D(3)*R(1,3)*R(3,3)
  MatOut(6)=D(1)*R(2,1)*R(3,1) + D(2)*R(2,2)*R(3,2)  + D(3)*R(2,3)*R(3,3)
end subroutine R_Diag_RT


!===============================================================================
! Stretching terms in constitutive equation : pointwise calling expected
!===============================================================================
! Inputs: R, L, Psi and VelocityGradient
! Output 1: OmegaPsimPsiOmega = Omega . Psi - Psi . Omega
! Output 2: B
subroutine PolymerStretch(R,L,LogL,&
  dudx,dvdx,dwdx,&
  dudy,dvdy,dwdy,&
  dudz,dvdz,dwdz,&
  PolyStretch)
  implicit none

  real(8),dimension(1:3,1:3),intent(in ):: R
  real(8),dimension(1:3    ),intent(in ):: L,LogL

  real(8),intent(in ) :: dudx,dudy,dudz,dvdx,dvdy,dvdz,dwdx,dwdy,dwdz

  real(8),dimension(1:6    ),intent(out):: PolyStretch

  real(8),dimension(1:3,1:3):: GradUTranspose,MTilde
  real(8),dimension(1:6):: StretchTilde

  real(8) :: R11, R12, R13, R21, R22, R23, R31, R32, R33
  integer :: i1,i2,i3,i4

  if (abs(L(1)-L(2)).lt.1e-12 .and. abs(L(2)-L(3)).lt.1e-12.and. abs(L(3)-L(1)).lt.1e-12) then
    PolyStretch(1)=2.d0*dudx;
    PolyStretch(2)=2.d0*dvdy;
    PolyStretch(3)=2.d0*dwdz;
    PolyStretch(4)=dudy+dvdx;
    PolyStretch(5)=dudz+dwdx;
    PolyStretch(6)=dvdz+dwdy;
  else

    GradUTranspose(1,1)=dudx;GradUTranspose(1,2)=dudy;GradUTranspose(1,3)=dudz;
    GradUTranspose(2,1)=dvdx;GradUTranspose(2,2)=dvdy;GradUTranspose(2,3)=dvdz;
    GradUTranspose(3,1)=dwdx;GradUTranspose(3,2)=dwdy;GradUTranspose(3,3)=dwdz;
    MTilde=0.d0
    do i1=1,3;do i2=1,3; do i3=1,3; do i4=1,3
      MTilde(i2,i1)=MTilde(i2,i1)+R(i3,i2)*GradUTranspose(i3,i4)*R(i4,i1)
    end do;end do;end do;end do;
    !MTilde=matmul(matmul(transpose(R),GradUTranspose),R)
    StretchTilde(1)=2.d0*MTilde(1,1)
    StretchTilde(2)=2.d0*MTilde(2,2)
    StretchTilde(3)=2.d0*MTilde(3,3)

    StretchTilde(4)=(LogL(1)-LogL(2))/(L(1)-L(2))*(L(1)*MTilde(2,1)+L(2)*MTilde(1,2))
    StretchTilde(5)=(LogL(1)-LogL(3))/(L(1)-L(3))*(L(1)*MTilde(3,1)+L(3)*MTilde(1,3))
    StretchTilde(6)=(LogL(2)-LogL(3))/(L(2)-L(3))*(L(2)*MTilde(3,2)+L(3)*MTilde(2,3))

    if (abs(L(1)-L(2)).lt.1e-12) StretchTilde(4)=MTilde(1,2)+MTilde(2,1)
    if (abs(L(1)-L(3)).lt.1e-12) StretchTilde(5)=MTilde(1,3)+MTilde(3,1)
    if (abs(L(2)-L(3)).lt.1e-12) StretchTilde(6)=MTilde(2,3)+MTilde(3,2)

    R11=R(1,1);R12=R(1,2);R13=R(1,3);
    R21=R(2,1);R22=R(2,2);R23=R(2,3);
    R31=R(3,1);R32=R(3,2);R33=R(3,3);

    PolyStretch(1)=R12**2*StretchTilde(2) + R13**2*StretchTilde(3) + &
    R11*(R11*StretchTilde(1) + 2.d0*R12*StretchTilde(4) + &
    2.d0*R13*StretchTilde(5)) + 2.d0*R12*R13*StretchTilde(6)

    PolyStretch(2)=R22**2*StretchTilde(2) + R23**2*StretchTilde(3) + &
    R21*(R21*StretchTilde(1) + 2.d0*R22*StretchTilde(4) + &
    2.d0*R23*StretchTilde(5)) + 2.d0*R22*R23*StretchTilde(6)

    PolyStretch(3)=R32**2*StretchTilde(2) + R33**2*StretchTilde(3) + &
    R31*(R31*StretchTilde(1) + 2.d0*R32*StretchTilde(4) + &
    2.d0*R33*StretchTilde(5)) + 2.d0*R32*R33*StretchTilde(6)

    PolyStretch(4)=R11*(R21*StretchTilde(1) + R22*StretchTilde(4) + R23*StretchTilde(5)) + &
    R13*(R23*StretchTilde(3) + R21*StretchTilde(5) + R22*StretchTilde(6)) + &
    R12*(R22*StretchTilde(2) + R21*StretchTilde(4) + R23*StretchTilde(6))

    PolyStretch(5)=R11*(R31*StretchTilde(1) + R32*StretchTilde(4) + R33*StretchTilde(5)) + &
    R13*(R33*StretchTilde(3) + R31*StretchTilde(5) + R32*StretchTilde(6)) + &
    R12*(R32*StretchTilde(2) + R31*StretchTilde(4) + R33*StretchTilde(6))

    PolyStretch(6)=R21*(R31*StretchTilde(1) + R32*StretchTilde(4) + R33*StretchTilde(5)) + &
    R23*(R33*StretchTilde(3) + R31*StretchTilde(5) + R32*StretchTilde(6)) + &
    R22*(R32*StretchTilde(2) + R31*StretchTilde(4) + R33*StretchTilde(6))
  end if
end subroutine PolymerStretch

subroutine Poly_Stretch_Relax(dudx,dvdx,dwdx,dudy,dvdy,dwdy,dudz,dvdz,dwdz,&
  PsiPoly_1,PsiPoly_2,PsiPoly_3,PsiPoly_4,PsiPoly_5,PsiPoly_6,ffenep,&
  Stretch_and_Relax_1,Stretch_and_Relax_2,Stretch_and_Relax_3,&
  Stretch_and_Relax_4,Stretch_and_Relax_5,Stretch_and_Relax_6)
  use module_MPI
  use module_grid
  implicit none
  real(8),dimension(1:local_length_Pres),intent(in ):: dudx,dvdx,dwdx,dudy,dvdy,dwdy,dudz,dvdz,dwdz
  real(8),dimension(1:local_length_Pres),intent(in ):: PsiPoly_1,PsiPoly_2,PsiPoly_3
  real(8),dimension(1:local_length_Pres),intent(in ):: PsiPoly_4,PsiPoly_5,PsiPoly_6,ffenep
  real(8),dimension(1:local_length_Pres),intent(out):: Stretch_and_Relax_1,Stretch_and_Relax_2,Stretch_and_Relax_3
  real(8),dimension(1:local_length_Pres),intent(out):: Stretch_and_Relax_4,Stretch_and_Relax_5,Stretch_and_Relax_6

  real(8),dimension(1:3,1:3)::Psimatrix,R
  real(8),dimension(1:3):: L,LogL,Linv
  real(8),dimension(1:6):: c,cinv,PolyRelax,PolyStretch
  real(8) :: invariant,gg
  integer :: bb,i,j,k,i_local,j_local,k_local
  Stretch_and_Relax_1=0.d0;Stretch_and_Relax_2=0.d0;Stretch_and_Relax_3=0.d0
  Stretch_and_Relax_4=0.d0;Stretch_and_Relax_5=0.d0;Stretch_and_Relax_6=0.d0
  do i=min_index_Nx_pres,max_index_Nx_pres;
    i_local=i-min_index_Nx_pres+1
    do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres);
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NyLocPres+(i_local-1)*NyLocPres*NzLocPres
        ! 1) =-=-=--=-=-=-=-=--=-=-= Get the stretching term -=-=--=-=-=-=-=--=-=-=-
        ! a) Obtain eigensystem of Psi=Log(c)
        Psimatrix(1,1)=PsiPoly_1(bb);Psimatrix(1,2)=PsiPoly_4(bb);Psimatrix(1,3)=PsiPoly_5(bb);
        Psimatrix(2,1)=PsiPoly_4(bb);Psimatrix(2,2)=PsiPoly_2(bb);Psimatrix(2,3)=PsiPoly_6(bb);
        Psimatrix(3,1)=PsiPoly_5(bb);Psimatrix(3,2)=PsiPoly_6(bb);Psimatrix(3,3)=PsiPoly_3(bb);
        call DSYEVJ3(Psimatrix, R, LogL)
        L(1)=exp(LogL(1));L(2)=exp(LogL(2));L(3)=exp(LogL(3));
        ! b) Get stretch
        call PolymerStretch(  R,L,LogL,&
        dudx(bb),dvdx(bb),dwdx(bb),&
        dudy(bb),dvdy(bb),dwdy(bb),&
        dudz(bb),dvdz(bb),dwdz(bb),&
        PolyStretch     )
        ! -=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=-=-=
        ! 2) =-=-=--=-=-=-=-=--=-=-= Get the relaxation term -=-=--=-=-=-=-=--=-=-=-
        ! a) Obtain c= R.exp(Log(L)).R^T
        call R_Diag_RT(R,L,c)
        ! b) Obtain c^-1= R.exp(-Log(L)).R^T
        Linv(1)=exp(-1.d0*LogL(1));Linv(2)=exp(-1.d0*LogL(2));Linv(3)=exp(-1.d0*LogL(3));
        !Linv(1)=1.d0/L(1);Linv(2)=1.d0/L(2);Linv(3)=1.d0/L(3)
        call R_Diag_RT(R,Linv,cinv)
        ! c) Get relaxation
        if (Oldroyd.eq.1) then
          PolyRelax(1)=(cinv(1)-1.d0)/De;
          PolyRelax(2)=(cinv(2)-1.d0)/De;
          PolyRelax(3)=(cinv(3)-1.d0)/De;
          PolyRelax(4)=cinv(4)/De;
          PolyRelax(5)=cinv(5)/De;
          PolyRelax(6)=cinv(6)/De
        elseif (feneP.eq.1) then
          PolyRelax(1)=(bPoly*cinv(1)-ffenep(bb))/De;
          PolyRelax(2)=(bPoly*cinv(2)-ffenep(bb))/De;
          PolyRelax(3)=(bPoly*cinv(3)-ffenep(bb))/De;
          PolyRelax(4)=bPoly*cinv(4)/De;
          PolyRelax(5)=bPoly*cinv(5)/De;
          PolyRelax(6)=bPoly*cinv(6)/De
        elseif (feneCR.eq.1) then
          PolyRelax(1)=(cinv(1)-1.d0)*ffenep(bb)/De;
          PolyRelax(2)=(cinv(2)-1.d0)*ffenep(bb)/De;
          PolyRelax(3)=(cinv(3)-1.d0)*ffenep(bb)/De;
          PolyRelax(4)=ffenep(bb)*cinv(4)/De;
          PolyRelax(5)=ffenep(bb)*cinv(5)/De;
          PolyRelax(6)=ffenep(bb)*cinv(6)/De
        elseif (Geisekus.eq.1) then
          PolyRelax(1)=(cinv(1)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(1)+(2.d0*alphaGeisekus-1.d0))/De;
          PolyRelax(2)=(cinv(2)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(2)+(2.d0*alphaGeisekus-1.d0))/De;
          PolyRelax(3)=(cinv(3)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(3)+(2.d0*alphaGeisekus-1.d0))/De;
          PolyRelax(4)=(cinv(4)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(4))/De;
          PolyRelax(5)=(cinv(5)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(5))/De;
          PolyRelax(6)=(cinv(6)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(6))/De;
        elseif (EVP.eq.1) then
          invariant=mu2*poly_conc_pres(bb)/De*sqrt( 0.5d0*(c(1)**2+c(2)**2+c(3)**2)+c(4)**2+c(5)**2+c(6)**2 )
          if (invariant.gt.Bi) then
            gg=(invariant-Bi)/invariant
            PolyRelax(1)=(cinv(1)*(1.d0-alphaGeisekus*gg)-1.d0*alphaGeisekus*gg*c(1)+(2.d0*alphaGeisekus*gg-1.d0))/De;
            PolyRelax(2)=(cinv(2)*(1.d0-alphaGeisekus*gg)-1.d0*alphaGeisekus*gg*c(2)+(2.d0*alphaGeisekus*gg-1.d0))/De;
            PolyRelax(3)=(cinv(3)*(1.d0-alphaGeisekus*gg)-1.d0*alphaGeisekus*gg*c(3)+(2.d0*alphaGeisekus*gg-1.d0))/De;
            PolyRelax(4)=(cinv(4)*(1.d0-alphaGeisekus*gg)-1.d0*alphaGeisekus*gg*c(4))/De;
            PolyRelax(5)=(cinv(5)*(1.d0-alphaGeisekus*gg)-1.d0*alphaGeisekus*gg*c(5))/De;
            PolyRelax(6)=(cinv(6)*(1.d0-alphaGeisekus*gg)-1.d0*alphaGeisekus*gg*c(6))/De;
          else
            PolyRelax=0.d0
          endif
        else
          STOP '***** Need to have some constitutive model *****'
        endif

        Stretch_and_Relax_1(bb)=PolyStretch(1)+PolyRelax(1)
        Stretch_and_Relax_2(bb)=PolyStretch(2)+PolyRelax(2)
        Stretch_and_Relax_3(bb)=PolyStretch(3)+PolyRelax(3)
        Stretch_and_Relax_4(bb)=PolyStretch(4)+PolyRelax(4)
        Stretch_and_Relax_5(bb)=PolyStretch(5)+PolyRelax(5)
        Stretch_and_Relax_6(bb)=PolyStretch(6)+PolyRelax(6)
        ! -=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=-=-=
      enddo;
    enddo;
  enddo
  !enddo
  call MakeAxisUnique(Stretch_and_Relax_1)
  call MakeAxisUnique(Stretch_and_Relax_2)
  call MakeAxisUnique(Stretch_and_Relax_3)
  call MakeAxisUnique(Stretch_and_Relax_4)
  call MakeAxisUnique(Stretch_and_Relax_5)
  call MakeAxisUnique(Stretch_and_Relax_6)
end subroutine Poly_Stretch_Relax


subroutine Poly_Stretch_Relax_Undisturbed(&
  PsiPoly_1,PsiPoly_2,PsiPoly_3,PsiPoly_4,PsiPoly_5,PsiPoly_6,&
  Stretch_and_Relax_1,Stretch_and_Relax_2,Stretch_and_Relax_3,&
  Stretch_and_Relax_4,Stretch_and_Relax_5,Stretch_and_Relax_6)
  use module_MPI
  use module_grid
  implicit none
  real(8),intent(in ):: PsiPoly_1,PsiPoly_2,PsiPoly_3
  real(8),intent(in ):: PsiPoly_4,PsiPoly_5,PsiPoly_6
  real(8),intent(out):: Stretch_and_Relax_1,Stretch_and_Relax_2,Stretch_and_Relax_3
  real(8),intent(out):: Stretch_and_Relax_4,Stretch_and_Relax_5,Stretch_and_Relax_6

  real(8),dimension(1:3,1:3)::Psimatrix,R
  real(8),dimension(1:3):: L,LogL,Linv
  real(8),dimension(1:6):: c,cinv,PolyRelax,PolyStretch
  real(8):: ffenep,TraceC,invariant,gg

  ! 1) =-=-=--=-=-=-=-=--=-=-= Get the stretching term -=-=--=-=-=-=-=--=-=-=-
  ! a) Obtain eigensystem of Psi=Log(c)
  Psimatrix(1,1)=PsiPoly_1;Psimatrix(1,2)=PsiPoly_4;Psimatrix(1,3)=PsiPoly_5;
  Psimatrix(2,1)=PsiPoly_4;Psimatrix(2,2)=PsiPoly_2;Psimatrix(2,3)=PsiPoly_6;
  Psimatrix(3,1)=PsiPoly_5;Psimatrix(3,2)=PsiPoly_6;Psimatrix(3,3)=PsiPoly_3;
  call DSYEVJ3(Psimatrix, R, LogL)
  L(1)=exp(LogL(1));L(2)=exp(LogL(2));L(3)=exp(LogL(3));
  ! b) Get stretch
  call PolymerStretch(  R,L,LogL,&
  FardudxBody,FardvdxBody,FardwdxBody,&
  FardudyBody,FardvdyBody,FardwdyBody,&
  FardudzBody,FardvdzBody,FardwdzBody,&
  PolyStretch     )
  ! -=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=-=-=
  ! 2) =-=-=--=-=-=-=-=--=-=-= Get the relaxation term -=-=--=-=-=-=-=--=-=-=-
  ! a) Obtain c= R.exp(Log(L)).R^T
  call R_Diag_RT(R,L,c)
  TraceC=c(1)+c(2)+c(3)
  ffenep=1.d0/(1.d0-TraceC/PolymerL**2)
  ! b) Obtain c^-1= R.exp(-Log(L)).R^T
  !  Linv(1)=1.d0/L(1);Linv(2)=1.d0/L(2);Linv(3)=1.d0/L(3)
  Linv(1)=exp(-1.d0*LogL(1));Linv(2)=exp(-1.d0*LogL(2));Linv(3)=exp(-1.d0*LogL(3));
  call R_Diag_RT(R,Linv,cinv)
  ! c) Get relaxation
  if (Oldroyd.eq.1) then
    PolyRelax(1)=(cinv(1)-1.d0)/De;
    PolyRelax(2)=(cinv(2)-1.d0)/De;
    PolyRelax(3)=(cinv(3)-1.d0)/De;
    PolyRelax(4)=cinv(4)/De;
    PolyRelax(5)=cinv(5)/De;
    PolyRelax(6)=cinv(6)/De
  elseif (feneP.eq.1) then
    if (ffenep<0.d0) stop '***** something wrong in relaxation of undisturbed *****'
    PolyRelax(1)=(bPoly*cinv(1)-ffenep)/De;
    PolyRelax(2)=(bPoly*cinv(2)-ffenep)/De;
    PolyRelax(3)=(bPoly*cinv(3)-ffenep)/De;
    PolyRelax(4)=bPoly*cinv(4)/De;
    PolyRelax(5)=bPoly*cinv(5)/De;
    PolyRelax(6)=bPoly*cinv(6)/De
  elseif (feneCR.eq.1) then
    if (ffenep<0.d0) stop '***** something wrong in relaxation of undisturbed *****'
    PolyRelax(1)=(cinv(1)-1.d0)*ffenep/De;
    PolyRelax(2)=(cinv(2)-1.d0)*ffenep/De;
    PolyRelax(3)=(cinv(3)-1.d0)*ffenep/De;
    PolyRelax(4)=ffenep*cinv(4)/De;
    PolyRelax(5)=ffenep*cinv(5)/De;
    PolyRelax(6)=ffenep*cinv(6)/De
  elseif (Geisekus.eq.1) then
    PolyRelax(1)=(cinv(1)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(1)+(2.d0*alphaGeisekus-1.d0))/De;
    PolyRelax(2)=(cinv(2)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(2)+(2.d0*alphaGeisekus-1.d0))/De;
    PolyRelax(3)=(cinv(3)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(3)+(2.d0*alphaGeisekus-1.d0))/De;
    PolyRelax(4)=(cinv(4)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(4))/De;
    PolyRelax(5)=(cinv(5)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(5))/De;
    PolyRelax(6)=(cinv(6)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(6))/De;
  else
    STOP '***** Need to have some constitutive model *****'
  endif
  Stretch_and_Relax_1=PolyStretch(1)+PolyRelax(1)
  Stretch_and_Relax_2=PolyStretch(2)+PolyRelax(2)
  Stretch_and_Relax_3=PolyStretch(3)+PolyRelax(3)
  Stretch_and_Relax_4=PolyStretch(4)+PolyRelax(4)
  Stretch_and_Relax_5=PolyStretch(5)+PolyRelax(5)
  Stretch_and_Relax_6=PolyStretch(6)+PolyRelax(6)
  ! -=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=-=-=
end subroutine Poly_Stretch_Relax_Undisturbed


subroutine Poly_Stretch_Relax_Undisturbed_Space(&
  PsiPoly_1,PsiPoly_2,PsiPoly_3,PsiPoly_4,PsiPoly_5,PsiPoly_6,&
  Stretch_and_Relax_1,Stretch_and_Relax_2,Stretch_and_Relax_3,&
  Stretch_and_Relax_4,Stretch_and_Relax_5,Stretch_and_Relax_6)
  use module_MPI
  use module_grid
  implicit none
  real(8),intent(in ):: PsiPoly_1,PsiPoly_2,PsiPoly_3
  real(8),intent(in ):: PsiPoly_4,PsiPoly_5,PsiPoly_6
  real(8),intent(out):: Stretch_and_Relax_1,Stretch_and_Relax_2,Stretch_and_Relax_3
  real(8),intent(out):: Stretch_and_Relax_4,Stretch_and_Relax_5,Stretch_and_Relax_6

  real(8),dimension(1:3,1:3)::Psimatrix,R
  real(8),dimension(1:3):: L,LogL,Linv
  real(8),dimension(1:6):: c,cinv,PolyRelax,PolyStretch
  real(8):: ffenep,TraceC,invariant,gg

  ! 1) =-=-=--=-=-=-=-=--=-=-= Get the stretching term -=-=--=-=-=-=-=--=-=-=-
  ! a) Obtain eigensystem of Psi=Log(c)
  Psimatrix(1,1)=PsiPoly_1;Psimatrix(1,2)=PsiPoly_4;Psimatrix(1,3)=PsiPoly_5;
  Psimatrix(2,1)=PsiPoly_4;Psimatrix(2,2)=PsiPoly_2;Psimatrix(2,3)=PsiPoly_6;
  Psimatrix(3,1)=PsiPoly_5;Psimatrix(3,2)=PsiPoly_6;Psimatrix(3,3)=PsiPoly_3;
  call DSYEVJ3(Psimatrix, R, LogL)
  L(1)=exp(LogL(1));L(2)=exp(LogL(2));L(3)=exp(LogL(3));
  ! b) Get stretch
  call PolymerStretch(  R,L,LogL,&
  Fardudx,Fardvdx,Fardwdx,&
  Fardudy,Fardvdy,Fardwdy,&
  Fardudz,Fardvdz,Fardwdz,&
  PolyStretch     )
  ! -=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=-=-=
  ! 2) =-=-=--=-=-=-=-=--=-=-= Get the relaxation term -=-=--=-=-=-=-=--=-=-=-
  ! a) Obtain c= R.exp(Log(L)).R^T
  call R_Diag_RT(R,L,c)
  TraceC=c(1)+c(2)+c(3)
  ffenep=1.d0/(1.d0-TraceC/PolymerL**2)
  ! b) Obtain c^-1= R.exp(-Log(L)).R^T
  !  Linv(1)=1.d0/L(1);Linv(2)=1.d0/L(2);Linv(3)=1.d0/L(3)
  Linv(1)=exp(-1.d0*LogL(1));Linv(2)=exp(-1.d0*LogL(2));Linv(3)=exp(-1.d0*LogL(3));
  call R_Diag_RT(R,Linv,cinv)
  ! c) Get relaxation
  if (Oldroyd.eq.1) then
    PolyRelax(1)=(cinv(1)-1.d0)/De;
    PolyRelax(2)=(cinv(2)-1.d0)/De;
    PolyRelax(3)=(cinv(3)-1.d0)/De;
    PolyRelax(4)=cinv(4)/De;
    PolyRelax(5)=cinv(5)/De;
    PolyRelax(6)=cinv(6)/De
  elseif (feneP.eq.1) then
    if (ffenep<0.d0) stop '***** something wrong in relaxation of undisturbed *****'
    PolyRelax(1)=(bPoly*cinv(1)-ffenep)/De;
    PolyRelax(2)=(bPoly*cinv(2)-ffenep)/De;
    PolyRelax(3)=(bPoly*cinv(3)-ffenep)/De;
    PolyRelax(4)=bPoly*cinv(4)/De;
    PolyRelax(5)=bPoly*cinv(5)/De;
    PolyRelax(6)=bPoly*cinv(6)/De
  elseif (feneCR.eq.1) then
    if (ffenep<0.d0) stop '***** something wrong in relaxation of undisturbed *****'
    PolyRelax(1)=(cinv(1)-1.d0)*ffenep/De;
    PolyRelax(2)=(cinv(2)-1.d0)*ffenep/De;
    PolyRelax(3)=(cinv(3)-1.d0)*ffenep/De;
    PolyRelax(4)=ffenep*cinv(4)/De;
    PolyRelax(5)=ffenep*cinv(5)/De;
    PolyRelax(6)=ffenep*cinv(6)/De
  elseif (Geisekus.eq.1) then
    PolyRelax(1)=(cinv(1)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(1)+(2.d0*alphaGeisekus-1.d0))/De;
    PolyRelax(2)=(cinv(2)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(2)+(2.d0*alphaGeisekus-1.d0))/De;
    PolyRelax(3)=(cinv(3)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(3)+(2.d0*alphaGeisekus-1.d0))/De;
    PolyRelax(4)=(cinv(4)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(4))/De;
    PolyRelax(5)=(cinv(5)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(5))/De;
    PolyRelax(6)=(cinv(6)*(1.d0-alphaGeisekus)-1.d0*alphaGeisekus*c(6))/De;
  else
    STOP '***** Need to have some constitutive model *****'
  endif
  Stretch_and_Relax_1=PolyStretch(1)+PolyRelax(1)
  Stretch_and_Relax_2=PolyStretch(2)+PolyRelax(2)
  Stretch_and_Relax_3=PolyStretch(3)+PolyRelax(3)
  Stretch_and_Relax_4=PolyStretch(4)+PolyRelax(4)
  Stretch_and_Relax_5=PolyStretch(5)+PolyRelax(5)
  Stretch_and_Relax_6=PolyStretch(6)+PolyRelax(6)
  ! -=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=--=-=-=-=-=-=-=
end subroutine Poly_Stretch_Relax_Undisturbed_Space

subroutine Poly_Stretch_Relax_linear(dudxpert,dvdxpert,dwdxpert,&
  dudypert,dvdypert,dwdypert,dudzpert,dvdzpert,dwdzpert,&
  c_Poly_Lin_1,c_Poly_Lin_2,c_Poly_Lin_3,c_Poly_Lin_4,c_Poly_Lin_5,c_Poly_Lin_6,&
  PsiPoly_1_OU_,PsiPoly_2_OU_,PsiPoly_3_OU_,&
  PsiPoly_4_OU_,PsiPoly_5_OU_,PsiPoly_6_OU_,&
  Stretch_and_Relax_1,Stretch_and_Relax_2,Stretch_and_Relax_3,&
  Stretch_and_Relax_4,Stretch_and_Relax_5,Stretch_and_Relax_6)
  use module_MPI
  use module_grid
  implicit none
  real(8),intent(in ):: PsiPoly_1_OU_,PsiPoly_2_OU_,PsiPoly_3_OU_
  real(8),intent(in ):: PsiPoly_4_OU_,PsiPoly_5_OU_,PsiPoly_6_OU_
  real(8),dimension(1:local_length_Elast_lin),intent(in ):: dudxpert,dvdxpert,dwdxpert
  real(8),dimension(1:local_length_Elast_lin),intent(in ):: dudypert,dvdypert,dwdypert
  real(8),dimension(1:local_length_Elast_lin),intent(in ):: dudzpert,dvdzpert,dwdzpert
  real(8),dimension(1:local_length_Elast_lin),intent(in ):: c_Poly_Lin_1,c_Poly_Lin_2,c_Poly_Lin_3
  real(8),dimension(1:local_length_Elast_lin),intent(in ):: c_Poly_Lin_4,c_Poly_Lin_5,c_Poly_Lin_6
  real(8),dimension(1:local_length_Elast_lin),intent(out):: Stretch_and_Relax_1,Stretch_and_Relax_2
  real(8),dimension(1:local_length_Elast_lin),intent(out):: Stretch_and_Relax_3,Stretch_and_Relax_4
  real(8),dimension(1:local_length_Elast_lin),intent(out):: Stretch_and_Relax_5,Stretch_and_Relax_6

  real(8),dimension(1:local_length_Elast_lin):: Stretch_1,Stretch_2
  real(8),dimension(1:local_length_Elast_lin):: Stretch_3,Stretch_4
  real(8),dimension(1:local_length_Elast_lin):: Stretch_5,Stretch_6

  real(8),dimension(1:local_length_Elast_lin):: Relax_1,Relax_2
  real(8),dimension(1:local_length_Elast_lin):: Relax_3,Relax_4
  real(8),dimension(1:local_length_Elast_lin):: Relax_5,Relax_6

  real(8),dimension(1:local_length_Elast_lin):: ffenep_L
  real(8),dimension(1:3,1:3)::Psimatrix,R
  real(8),dimension(1:3):: L,LogL
  real(8),dimension(1:6):: c_OU
  real(8):: ffenep_OU,TraceC
  integer::bb,i,j,k,i_local,j_local,k_local
  Stretch_and_Relax_1=0.d0;Stretch_and_Relax_2=0.d0;Stretch_and_Relax_3=0.d0;
  Stretch_and_Relax_4=0.d0;Stretch_and_Relax_5=0.d0;Stretch_and_Relax_6=0.d0;

  Psimatrix(1,1)=PsiPoly_1_OU_;Psimatrix(1,2)=PsiPoly_4_OU_;Psimatrix(1,3)=PsiPoly_5_OU_;
  Psimatrix(2,1)=PsiPoly_4_OU_;Psimatrix(2,2)=PsiPoly_2_OU_;Psimatrix(2,3)=PsiPoly_6_OU_;
  Psimatrix(3,1)=PsiPoly_5_OU_;Psimatrix(3,2)=PsiPoly_6_OU_;Psimatrix(3,3)=PsiPoly_3_OU_;
  call DSYEVJ3(Psimatrix, R, LogL)
  L(1)=exp(LogL(1));L(2)=exp(LogL(2));L(3)=exp(LogL(3));
  call R_Diag_RT(R,L,c_OU)
  TraceC=c_OU(1)+c_OU(2)+c_OU(3)

  Stretch_1=2.d0*(dudxpert*c_OU(1)+dudypert*c_OU(4)+dudzpert*c_OU(5))+&
  2.d0*(FardudxBody*c_Poly_Lin_1+FardudyBody*c_Poly_Lin_4+FardudzBody*c_Poly_Lin_5)
  Stretch_2=2.d0*(dvdxpert*c_OU(4)+dvdypert*c_OU(2)+dvdzpert*c_OU(6))+&
  2.d0*(FardvdxBody*c_Poly_Lin_4+FardvdyBody*c_Poly_Lin_2+FardvdzBody*c_Poly_Lin_6)
  Stretch_3=2.d0*(dwdxpert*c_OU(5)+dwdypert*c_OU(6)+dwdzpert*c_OU(3))+&
  2.d0*(FardwdxBody*c_Poly_Lin_5+FardwdyBody*c_Poly_Lin_6+FardwdzBody*c_Poly_Lin_3)
  Stretch_4=dvdxpert*c_OU(1)+dudypert*c_OU(2)+(dudxpert+dvdypert)*c_OU(4)+&
  dvdzpert*c_OU(5)+dudzpert*c_OU(6)+&
  FardvdxBody*c_Poly_Lin_1+FardudyBody*c_Poly_Lin_2+(FardudxBody+FardvdyBody)*c_Poly_Lin_4+&
  FardvdzBody*c_Poly_Lin_5+FardudzBody*c_Poly_Lin_6
  Stretch_5=dwdxpert*c_OU(1)+dudzpert*c_OU(3)+dwdypert*c_OU(4)+&
  (dudxpert+dwdzpert)*c_OU(5)+dudypert*c_OU(6)+&
  FardwdxBody*c_Poly_Lin_1+FardudzBody*c_Poly_Lin_3+FardwdyBody*c_Poly_Lin_4+&
  (FardudxBody+FardwdzBody)*c_Poly_Lin_5+FardudyBody*c_Poly_Lin_6
  Stretch_6=dwdypert*c_OU(2)+dvdzpert*c_OU(3)+dwdxpert*c_OU(4)+&
  dvdxpert*c_OU(5)+(dvdypert+dwdzpert)*c_OU(6)+&
  FardwdyBody*c_Poly_Lin_2+FardvdzBody*c_Poly_Lin_3+FardwdxBody*c_Poly_Lin_4+&
  FardvdxBody*c_Poly_Lin_5+(FardvdyBody+FardwdzBody)*c_Poly_Lin_6

  if (Oldroyd.eq.1) then
    Relax_1=-1.d0*(c_Poly_Lin_1)/De;
    Relax_2=-1.d0*(c_Poly_Lin_2)/De;
    Relax_3=-1.d0*(c_Poly_Lin_3)/De;
    Relax_4=-1.d0*(c_Poly_Lin_4)/De;
    Relax_5=-1.d0*(c_Poly_Lin_5)/De;
    Relax_6=-1.d0*(c_Poly_Lin_6)/De;
  elseif (feneP.eq.1) then
    ffenep_OU=1.d0/(1.d0-TraceC/PolymerL**2)
    ffenep_L=(c_Poly_Lin_1+c_Poly_Lin_2+c_Poly_Lin_3)*(ffenep_OU/PolymerL)**2
    Relax_1=-1.d0*(ffenep_OU*c_Poly_Lin_1+ffenep_L*c_OU(1))/De;
    Relax_2=-1.d0*(ffenep_OU*c_Poly_Lin_2+ffenep_L*c_OU(2))/De;
    Relax_3=-1.d0*(ffenep_OU*c_Poly_Lin_3+ffenep_L*c_OU(3))/De;
    Relax_4=-1.d0*(ffenep_OU*c_Poly_Lin_4+ffenep_L*c_OU(4))/De;
    Relax_5=-1.d0*(ffenep_OU*c_Poly_Lin_5+ffenep_L*c_OU(5))/De;
    Relax_6=-1.d0*(ffenep_OU*c_Poly_Lin_6+ffenep_L*c_OU(6))/De;
  elseif (feneCR.eq.1) then
    ffenep_OU=1.d0/(1.d0-TraceC/PolymerL**2)
    ffenep_L=(c_Poly_Lin_1+c_Poly_Lin_2+c_Poly_Lin_3)*(ffenep_OU/PolymerL)**2
    Relax_1=-1.d0*(ffenep_OU*c_Poly_Lin_1+ffenep_L*(c_OU(1)-1.d0))/De;
    Relax_2=-1.d0*(ffenep_OU*c_Poly_Lin_2+ffenep_L*(c_OU(2)-1.d0))/De;
    Relax_3=-1.d0*(ffenep_OU*c_Poly_Lin_3+ffenep_L*(c_OU(3)-1.d0))/De;
    Relax_4=-1.d0*(ffenep_OU*c_Poly_Lin_4+ffenep_L*c_OU(4))/De;
    Relax_5=-1.d0*(ffenep_OU*c_Poly_Lin_5+ffenep_L*c_OU(5))/De;
    Relax_6=-1.d0*(ffenep_OU*c_Poly_Lin_6+ffenep_L*c_OU(6))/De;
  elseif (Geisekus.eq.1) then
    Relax_1=-1.d0*(c_Poly_Lin_1*(1.d0-2.d0*alphaGeisekus)+&
    2.d0*alphaGeisekus*(c_Poly_Lin_1*c_OU(1)+c_Poly_Lin_4*c_OU(4)+c_Poly_Lin_5*c_OU(5)))/De;
    Relax_2=-1.d0*(c_Poly_Lin_2*(1.d0-2.d0*alphaGeisekus)+&
    2.d0*alphaGeisekus*(c_Poly_Lin_2*c_OU(2)+c_Poly_Lin_4*c_OU(4)+c_Poly_Lin_6*c_OU(6)))/De;
    Relax_3=-1.d0*(c_Poly_Lin_3*(1.d0-2.d0*alphaGeisekus)+&
    2.d0*alphaGeisekus*(c_Poly_Lin_3*c_OU(3)+c_Poly_Lin_5*c_OU(5)+c_Poly_Lin_6*c_OU(6)))/De;
    Relax_4=-1.d0*(c_Poly_Lin_4*(1.d0-2.d0*alphaGeisekus)+&
    alphaGeisekus*(c_Poly_Lin_4*(c_OU(1)+c_OU(2))+(c_Poly_Lin_1+c_Poly_Lin_2)*c_OU(4)+&
    c_Poly_Lin_5*c_OU(6)+c_Poly_Lin_6*c_OU(5)))/De;
    Relax_5=-1.d0*(c_Poly_Lin_5*(1.d0-2.d0*alphaGeisekus)+&
    alphaGeisekus*(c_Poly_Lin_5*(c_OU(1)+c_OU(3))+(c_Poly_Lin_1+c_Poly_Lin_3)*c_OU(5)+&
    c_Poly_Lin_4*c_OU(6)+c_Poly_Lin_6*c_OU(4)))/De;
    Relax_6=-1.d0*(c_Poly_Lin_6*(1.d0-2.d0*alphaGeisekus)+&
    alphaGeisekus*(c_Poly_Lin_6*(c_OU(2)+c_OU(3))+(c_Poly_Lin_2+c_Poly_Lin_3)*c_OU(6)+&
    c_Poly_Lin_4*c_OU(5)+c_Poly_Lin_5*c_OU(4)))/De;
  elseif (EVP.eq.1) then
    Relax_1=0.d0;
    Relax_2=0.d0;
    Relax_3=0.d0;
    Relax_4=0.d0;
    Relax_5=0.d0;
    Relax_6=0.d0;
  else
    STOP '***** Need to have some constitutive model *****'
  endif
  do i=min_index_Nx_elast,max_index_Nx_elast;
    i_local=i-min_index_Nx_elast+1
    do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres);
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NyLocPres+(i_local-1)*NyLocPres*NzLocPres
        Stretch_and_Relax_1(bb)=Stretch_1(bb)+Relax_1(bb)
        Stretch_and_Relax_2(bb)=Stretch_2(bb)+Relax_2(bb)
        Stretch_and_Relax_3(bb)=Stretch_3(bb)+Relax_3(bb)
        Stretch_and_Relax_4(bb)=Stretch_4(bb)+Relax_4(bb)
        Stretch_and_Relax_5(bb)=Stretch_5(bb)+Relax_5(bb)
        Stretch_and_Relax_6(bb)=Stretch_6(bb)+Relax_6(bb)
      enddo;
    enddo;
  enddo
  call MakeAxisUniqueLinear(Stretch_and_Relax_1)
  call MakeAxisUniqueLinear(Stretch_and_Relax_2)
  call MakeAxisUniqueLinear(Stretch_and_Relax_3)
  call MakeAxisUniqueLinear(Stretch_and_Relax_4)
  call MakeAxisUniqueLinear(Stretch_and_Relax_5)
  call MakeAxisUniqueLinear(Stretch_and_Relax_6)

end subroutine Poly_Stretch_Relax_linear


subroutine GetfFunctionFENEfrompsi(PsiPoly_1,PsiPoly_2,PsiPoly_3,PsiPoly_4,PsiPoly_5,PsiPoly_6,&
  local_length_Pres,bPoly,PolymerL,fFENEPStr)
  implicit none
  integer,intent(in ):: local_length_Pres
  real(8),intent(in ):: bPoly,PolymerL
  real(8),dimension(1:local_length_Pres),intent(in ):: PsiPoly_1,PsiPoly_2,PsiPoly_3
  real(8),dimension(1:local_length_Pres),intent(in ):: PsiPoly_4,PsiPoly_5,PsiPoly_6
  real(8),dimension(1:local_length_Pres),intent(out):: fFENEPStr
  real(8),dimension(1:3,1:3)::Psimatrix,R
  real(8),dimension(1:3):: L,LogL
  real(8),dimension(1:6):: c
  real(8)::TraceC
  integer :: bb
  fFENEPStr=bPoly
  do bb=1,local_length_Pres
    ! 1) =-=-=--=-=-=-=-=--=-=-= Get the stretching term -=-=--=-=-=-=-=--=-=-=-
    ! a) Obtain eigensystem of Psi=Log(c)
    Psimatrix(1,1)=PsiPoly_1(bb);Psimatrix(1,2)=PsiPoly_4(bb);Psimatrix(1,3)=PsiPoly_5(bb);
    Psimatrix(2,1)=PsiPoly_4(bb);Psimatrix(2,2)=PsiPoly_2(bb);Psimatrix(2,3)=PsiPoly_6(bb);
    Psimatrix(3,1)=PsiPoly_5(bb);Psimatrix(3,2)=PsiPoly_6(bb);Psimatrix(3,3)=PsiPoly_3(bb);
    call DSYEVJ3(Psimatrix, R, LogL)
    L(1)=exp(LogL(1));L(2)=exp(LogL(2));L(3)=exp(LogL(3));
    call R_Diag_RT(R,L,c)
    TraceC=c(1)+c(2)+c(3)
    fFENEPStr(bb)=1.d0/(1.d0-TraceC/PolymerL**2)
    if (fFENEPStr(bb)<0.d0) then
      print*,c,TraceC,PolymerL,PsiPoly_1(bb),PsiPoly_2(bb),PsiPoly_3(bb),PsiPoly_4(bb),PsiPoly_5(bb),PsiPoly_6(bb)
      stop '***** something wrong in relaxation: over-stretch in first two steps *****'
    endif
  enddo
  call MakeAxisUnique(fFENEPStr)

end subroutine GetfFunctionFENEfrompsi

subroutine getonebyffenepstart(fFENEPStr,PsiPoly_1_OU_,PsiPoly_2_OU_,PsiPoly_3_OU_,&
  PsiPoly_4_OU_,PsiPoly_5_OU_,PsiPoly_6_OU_,onebyffenep)
  use module_MPI
  use module_grid
  implicit none
  real(8),dimension(1:local_length_Pres),intent(in ):: fFENEPStr
  real(8),intent(in ):: PsiPoly_1_OU_,PsiPoly_2_OU_,PsiPoly_3_OU_
  real(8),intent(in ):: PsiPoly_4_OU_,PsiPoly_5_OU_,PsiPoly_6_OU_

  real(8),dimension(1:local_length_Pres),intent(out ):: onebyffenep

  real(8),dimension(1:3,1:3)::Psimatrix,R
  real(8),dimension(1:3):: L,LogL
  real(8),dimension(1:6):: c_OU
  integer :: bb
  real(8):: ffenep_OU,TraceC
  Psimatrix(1,1)=PsiPoly_1_OU_;Psimatrix(1,2)=PsiPoly_4_OU_;Psimatrix(1,3)=PsiPoly_5_OU_;
  Psimatrix(2,1)=PsiPoly_4_OU_;Psimatrix(2,2)=PsiPoly_2_OU_;Psimatrix(2,3)=PsiPoly_6_OU_;
  Psimatrix(3,1)=PsiPoly_5_OU_;Psimatrix(3,2)=PsiPoly_6_OU_;Psimatrix(3,3)=PsiPoly_3_OU_;
  call DSYEVJ3(Psimatrix, R, LogL)
  L(1)=exp(LogL(1));L(2)=exp(LogL(2));L(3)=exp(LogL(3));
  call R_Diag_RT(R,L,c_OU)
  TraceC=c_OU(1)+c_OU(2)+c_OU(3)
  ffenep_OU=1.d0/(1.d0-TraceC/PolymerL**2)

  do bb=1,local_length_Pres
    onebyffenep(bb)=1.d0/fFENEPStr(bb)-1.d0/ffenep_OU
  enddo

end subroutine getonebyffenepstart


! Obtain f in FENE-P using Richter, Iaccarino and Shaqfeh's scheme
subroutine GetfFunctionFENERichter(fFENEPStr,&
  dudx,dvdx,dwdx,dudy,dvdy,dwdy,dudz,dvdz,dwdz,&
  PsiPoly_1,PsiPoly_2,PsiPoly_3,&
  PsiPoly_4,PsiPoly_5,PsiPoly_6,&
  PsiPoly_1_OU_,PsiPoly_2_OU_,PsiPoly_3_OU_,&
  PsiPoly_4_OU_,PsiPoly_5_OU_,PsiPoly_6_OU_)
  use module_MPI
  use module_grid
  implicit none
  real(8),dimension(1:local_length_Pres),intent(in ):: PsiPoly_1,PsiPoly_2,PsiPoly_3
  real(8),dimension(1:local_length_Pres),intent(in ):: PsiPoly_4,PsiPoly_5,PsiPoly_6
  real(8),intent(in ):: PsiPoly_1_OU_,PsiPoly_2_OU_,PsiPoly_3_OU_
  real(8),intent(in ):: PsiPoly_4_OU_,PsiPoly_5_OU_,PsiPoly_6_OU_
  real(8),dimension(1:local_length_Pres),intent(in ):: dudx,dvdx,dwdx,dudy,dvdy,dwdy,dudz,dvdz,dwdz

  real(8),dimension(1:local_length_Pres),intent(inout):: fFENEPStr

  real(8),dimension(1:local_length_Pres):: onebyffenep,Convec

  real(8):: Rkk,root,det,midterm
  real(8),dimension(1:3,1:3)::Psimatrix,R
  real(8),dimension(1:3):: L,LogL
  real(8),dimension(1:6):: c,c_OU
  integer :: bb
  real(8):: ffenep_OU,TraceC
  Psimatrix(1,1)=PsiPoly_1_OU_;Psimatrix(1,2)=PsiPoly_4_OU_;Psimatrix(1,3)=PsiPoly_5_OU_;
  Psimatrix(2,1)=PsiPoly_4_OU_;Psimatrix(2,2)=PsiPoly_2_OU_;Psimatrix(2,3)=PsiPoly_6_OU_;
  Psimatrix(3,1)=PsiPoly_5_OU_;Psimatrix(3,2)=PsiPoly_6_OU_;Psimatrix(3,3)=PsiPoly_3_OU_;
  call DSYEVJ3(Psimatrix, R, LogL)
  L(1)=exp(LogL(1));L(2)=exp(LogL(2));L(3)=exp(LogL(3));
  call R_Diag_RT(R,L,c_OU)
  TraceC=c_OU(1)+c_OU(2)+c_OU(3)
  ffenep_OU=1.d0/(1.d0-TraceC/PolymerL**2)

  do bb=1,local_length_Pres
    onebyffenep(bb)=1.d0/fFENEPStr(bb)
  enddo
  call ConvectionLocalIndivEval(onebyffenep-1.d0/ffenep_OU,Convec)

  do bb=1,local_length_Pres
    ! 1) =-=-=--=-=-=-=-=--=-=-= Get the stretching term -=-=--=-=-=-=-=--=-=-=-
    ! a) Obtain eigensystem of Psi=Log(c)
    Psimatrix(1,1)=PsiPoly_1(bb);Psimatrix(1,2)=PsiPoly_4(bb);Psimatrix(1,3)=PsiPoly_5(bb);
    Psimatrix(2,1)=PsiPoly_4(bb);Psimatrix(2,2)=PsiPoly_2(bb);Psimatrix(2,3)=PsiPoly_6(bb);
    Psimatrix(3,1)=PsiPoly_5(bb);Psimatrix(3,2)=PsiPoly_6(bb);Psimatrix(3,3)=PsiPoly_3(bb);
    call DSYEVJ3(Psimatrix, R, LogL)
    L(1)=exp(LogL(1));L(2)=exp(LogL(2));L(3)=exp(LogL(3));
    call R_Diag_RT(R,L,c)
    ! =============================================================================
    Rkk=2.d0/polymerL**2*&
    (c(1)*dudx(bb)+c(2)*dvdy(bb)+c(3)*dwdz(bb)+&
    c(4)*(dudy(bb)+dvdx(bb))+&
    c(5)*(dudz(bb)+dwdx(bb))+&
    c(6)*(dvdz(bb)+dwdy(bb)))+Convec(bb)
    if (feneP.eq.1) then
      midterm=-1.d0*onebyffenep(bb)+deltat*(Rkk+&
      (onebyffenep(bb)-0.5d0)/(onebyffenep(bb)*De)+3.0d0*bPoly/(De*polymerL**2))
      det=midterm**2+2.d0*deltat/De
    elseif (feneCR.eq.1) then
      midterm=-1.d0*onebyffenep(bb)+deltat*(Rkk+&
      (onebyffenep(bb)-(0.5d0-1.5d0/polymerL**2))/(onebyffenep(bb)*De))
      det=midterm**2+2.d0*deltat/De*(1.d0-3.d0/polymerL**2)
    endif
    root=(dsqrt(det)-midterm)/2.d0
    fFENEPStr(bb)=1.d0/root
    if (fFENEPStr(bb)<0.d0) then
      print*, det,midterm,root
      stop '***** something wrong in relaxation: both roots negative *****'
    endif
    ! =============================================================================
  enddo
  call MakeAxisUnique(fFENEPStr)

end subroutine GetfFunctionFENERichter


subroutine ElasticStressesandGradientsIndivLocalDirectGrad
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'

  real(8),dimension(1:local_length_Vel):: c11_onV_,c11dxi1_,c11dxi2_,c11dxi3_
  real(8),dimension(1:local_length_Vel):: c22_onV_,c22dxi1_,c22dxi2_,c22dxi3_
  real(8),dimension(1:local_length_Vel):: c33_onV_,c33dxi1_,c33dxi2_,c33dxi3_
  real(8),dimension(1:local_length_Vel):: c12_onV_,c12dxi1_,c12dxi2_,c12dxi3_
  real(8),dimension(1:local_length_Vel):: c13_onV_,c13dxi1_,c13dxi2_,c13dxi3_
  real(8),dimension(1:local_length_Vel):: c23_onV_,c23dxi1_,c23dxi2_,c23dxi3_

  real(8),dimension(1:3,1:3)::R,Psimatrix
  real(8),dimension(1:3):: LogL,L
  real(8),dimension(1:6):: c,c_OU,c_OU_Space,Strain_OU,Strain_OU_space
  integer:: bb,i,j,k,i_local,j_local,k_local
  real(8):: ffenep_OU,TraceC,ffenep_OU_Space,TraceC_Space
  real(8) :: DivElastULocalmax,DivElastULocalmin,DivElastVLocalmax,DivElastVLocalmin,DivElastWLocalmax,DivElastWLocalmin

  real(8)::   PsiPoly_1_OU_,PsiPoly_2_OU_,PsiPoly_3_OU_
  real(8)::   PsiPoly_4_OU_,PsiPoly_5_OU_,PsiPoly_6_OU_
  real(8), dimension(1:local_length_Pres) :: ElastStress_first_Trace
  ElastStress11=0.d0;ElastStress22=0.d0;ElastStress33=0.d0;
  ElastStress12=0.d0;ElastStress13=0.d0;ElastStress23=0.d0;

  do i=min_index_Nx_pres,max_index_Nx_pres;
    i_local=i-min_index_Nx_pres+1
    do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres);
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NyLocPres+(i_local-1)*NyLocPres*NzLocPres
        ! a) Obtain eigensystem of Psi=Log(c)
        Psimatrix(1,1)=Poly_1_local(bb);Psimatrix(1,2)=Poly_4_local(bb);Psimatrix(1,3)=Poly_5_local(bb);
        Psimatrix(2,1)=Poly_4_local(bb);Psimatrix(2,2)=Poly_2_local(bb);Psimatrix(2,3)=Poly_6_local(bb);
        Psimatrix(3,1)=Poly_5_local(bb);Psimatrix(3,2)=Poly_6_local(bb);Psimatrix(3,3)=Poly_3_local(bb);
        call DSYEVJ3(Psimatrix, R, LogL)
        L(1)=exp(LogL(1));L(2)=exp(LogL(2));L(3)=exp(LogL(3));
        ! b) Obtain c= R.exp(Log(L)).R^T
        call R_Diag_RT(R,L,c)
        Polystretchdiff(bb)=dsqrt(c(1)+c(2)+c(3))-dsqrt(TraceC)
        !c11(bb)=c(1);c22(bb)=c(2);c33(bb)=c(3);c12(bb)=c(4);c13(bb)=c(5);c23(bb)=c(6);
        if (Oldroyd.eq.1.or.Geisekus.eq.1.or.EVP.eq.1) then 
          ElastStress11(bb)=mu2*poly_conc_pres(bb)/De*(c(1)-1.d0)
          ElastStress22(bb)=mu2*poly_conc_pres(bb)/De*(c(2)-1.d0)
          ElastStress33(bb)=mu2*poly_conc_pres(bb)/De*(c(3)-1.d0)
          ElastStress12(bb)=mu2*poly_conc_pres(bb)/De*(c(4))
          ElastStress13(bb)=mu2*poly_conc_pres(bb)/De*(c(5))
          ElastStress23(bb)=mu2*poly_conc_pres(bb)/De*(c(6))
        elseif (feneP.eq.1)then 
          if (ffeneP_local(bb)<0.d0) stop '***** polymer overstretched MOMENTUM RHS*****'
          ElastStress11(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*c(1)-bPoly)
          ElastStress22(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*c(2)-bPoly)
          ElastStress33(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*c(3)-bPoly)
          ElastStress12(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*c(4))
          ElastStress13(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*c(5))
          ElastStress23(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*c(6))
        elseif (feneCR.eq.1)then 
          if (ffeneP_local(bb)<0.d0) stop '***** polymer overstretched MOMENTUM RHS*****'
          ElastStress11(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*(c(1)-1.d0))
          ElastStress22(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*(c(2)-1.d0))
          ElastStress33(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*(c(3)-1.d0))
          ElastStress12(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*c(4))
          ElastStress13(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*c(5))
          ElastStress23(bb)=mu2*poly_conc_pres(bb)/De*(ffeneP_local(bb)*c(6))
        else 
          STOP '***** Need to have some constitutive model *****'
        endif 
        !TraceDiff(bb)=c(1)+c(2)+c(3)-(c_OU(1)+c_OU(2)+c_OU(3))
      enddo;
    enddo;
  enddo

  call MakeAxisUnique(ElastStress11)
  call MakeAxisUnique(ElastStress22)
  call MakeAxisUnique(ElastStress33)
  call MakeAxisUnique(ElastStress12)
  call MakeAxisUnique(ElastStress13)
  call MakeAxisUnique(ElastStress23)

  call ElasticGradientLocalIndivEval(ElastStress11,c11_onV_,c11dxi1_,c11dxi2_,c11dxi3_)
  call ElasticGradientLocalIndivEval(ElastStress22,c22_onV_,c22dxi1_,c22dxi2_,c22dxi3_)
  call ElasticGradientLocalIndivEval(ElastStress33,c33_onV_,c33dxi1_,c33dxi2_,c33dxi3_)
  call ElasticGradientLocalIndivEval(ElastStress12,c12_onV_,c12dxi1_,c12dxi2_,c12dxi3_)
  call ElasticGradientLocalIndivEval(ElastStress13,c13_onV_,c13dxi1_,c13dxi2_,c13dxi3_)
  call ElasticGradientLocalIndivEval(ElastStress23,c23_onV_,c23dxi1_,c23dxi2_,c23dxi3_)

  DivElastULocal=(DxiDx1_pgrad*c11dxi1_+DxiDx2_pgrad*c11dxi2_+DxiDx3_pgrad*c11dxi3_+&
  DxiDx4_pgrad*c12dxi1_+DxiDx5_pgrad*c12dxi2_+DxiDx6_pgrad*c12dxi3_+&
  DxiDx7_pgrad*c13dxi1_+DxiDx8_pgrad*c13dxi2_)

  DivElastVLocal=(DxiDx1_pgrad*c12dxi1_+DxiDx2_pgrad*c12dxi2_+DxiDx3_pgrad*c12dxi3_+&
  DxiDx4_pgrad*c22dxi1_+DxiDx5_pgrad*c22dxi2_+DxiDx6_pgrad*c22dxi3_+&
  DxiDx7_pgrad*c23dxi1_+DxiDx8_pgrad*c23dxi2_)

  DivElastWLocal=(DxiDx1_pgrad*c13dxi1_+DxiDx2_pgrad*c13dxi2_+DxiDx3_pgrad*c13dxi3_+&
  DxiDx4_pgrad*c23dxi1_+DxiDx5_pgrad*c23dxi2_+DxiDx6_pgrad*c23dxi3_+&
  DxiDx7_pgrad*c33dxi1_+DxiDx8_pgrad*c33dxi2_)

  call MPI_AllReduce(maxval(DivElastULocal),DivElastULocalmax,  1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD,mpierr)
  call MPI_AllReduce(maxval(DivElastVLocal),DivElastVLocalmax,  1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD,mpierr)
  call MPI_AllReduce(maxval(DivElastWLocal),DivElastWLocalmax,  1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD,mpierr)
  call MPI_AllReduce(minval(DivElastULocal),DivElastULocalmin,  1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD,mpierr)
  call MPI_AllReduce(minval(DivElastVLocal),DivElastVLocalmin,  1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD,mpierr)
  call MPI_AllReduce(minval(DivElastWLocal),DivElastWLocalmin,  1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD,mpierr)
  if (irank.eq.0) print*,'Elastic forces:',DivElastULocalmax,DivElastULocalmin,&
       DivElastVLocalmax,DivElastVLocalmin,DivElastWLocalmax,DivElastWLocalmin

end subroutine ElasticStressesandGradientsIndivLocalDirectGrad

subroutine Elastic_Convection_Operator_NonConsv_Indiv(&
  uvelLoc,vvelLoc,wvelLoc,CSRA_X_,CSRJA_X_,CSRIA_X_,&
  CSRA_Y_,CSRJA_Y_,CSRIA_Y_,CSRA_Z_,CSRJA_Z_,CSRIA_Z_)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_Pres),intent(in ):: uvelLoc,vvelLoc,wvelLoc
  real(8),dimension(1:ElemCSRPsiConv_X),intent(out ):: CSRA_X_
  integer,dimension(1:ElemCSRPsiConv_X),intent(out ):: CSRJA_X_
  real(8),dimension(1:ElemCSRPsiConv_Y),intent(out ):: CSRA_Y_
  integer,dimension(1:ElemCSRPsiConv_Y),intent(out ):: CSRJA_Y_
  real(8),dimension(1:ElemCSRPsiConv_Z),intent(out ):: CSRA_Z_
  integer,dimension(1:ElemCSRPsiConv_Z),intent(out ):: CSRJA_Z_
  integer,dimension(1:local_length_Pres+1),intent(out ):: CSRIA_X_,CSRIA_Y_,CSRIA_Z_

  real(8),dimension(1:LagOrderElastZ1):: Stencilzchose
  integer,dimension(1:NzLocPres,1:LagOrderElastZ1):: addzchose

  real(8),dimension(1:local_length_Pres):: Fluxxi1,Fluxxi2,Fluxxi3,Sphd_Vel_3
  real(8) :: FFa
  integer :: i,j,k,ct,bb,uu,vv,ww,indy,indz,adjst,cc,i_local,j_local,k_local,kk


  Fluxxi1=0.d0;Fluxxi2=0.d0;Fluxxi3=0.d0

  do i=min_index_Nx_pres,max_index_Nx_pres;
    i_local=i-min_index_Nx_pres+1
    do k=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres

        FFa=(dsinh(x(i))**2+dsin(y(j))**2)*focus
        Fluxxi1(bb)=    (dcosh(x(i))*dsin(y(j))*dcos(z(k))/FFa)*uvelLoc(bb)&
        + (dcosh(x(i))*dsin(y(j))*dsin(z(k))/FFa)*vvelLoc(bb)&
        + (dsinh(x(i))*dcos(y(j))/FFa)*wvelLoc(bb)
        Fluxxi2(bb)=    (dsinh(x(i))*dcos(y(j))*dcos(z(k))/FFa)*uvelLoc(bb)&
        + (dsinh(x(i))*dcos(y(j))*dsin(z(k))/FFa)*vvelLoc(bb)&
        + (-1.d0*dcosh(x(i))*dsin(y(j))/FFa)*wvelLoc(bb)
        if (j.gt.1.and.j.lt.Ny+1) then
          Fluxxi3(bb)=    (-1.d0*dsin(z(k))/(focus*dsin(y(j))*dsinh(x(i))))*uvelLoc(bb)&
          + (      dcos(z(k))/(focus*dsin(y(j))*dsinh(x(i))))*vvelLoc(bb)
        else
          Fluxxi3(bb)=    (-1.d0*dsin(z(k))/(focus*dcos(y(j))*dsinh(x(i))))*uvelLoc(bb)&
          + (      dcos(z(k))/(focus*dcos(y(j))*dsinh(x(i))))*vvelLoc(bb)
        endif
        ! Spheroidal velocity 1 and 2 are same as the variables Fluxxi 1 and 2 upto a postive number
        Sphd_Vel_3(bb)=-1.d0*dsin(z(k))*uvelLoc(bb)+dcos(z(k))*vvelLoc(bb)
      enddo;
    enddo;
  enddo
    do kk=1,NProcY
      if (irank.eq.ProcFarAry(kk)) then
        do k=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
          k_local=k-min_index_Nz_pres+1
          do j=min_index_Ny_pres,max_index_Ny_pres;
            j_local=j-min_index_Ny_pres+1
            bb=j_local+(k_local-1)*NylocPres+(NxLocPres-1)*NylocPres*NzlocPres
            if(Fluxxi1(bb).le.0.d0) then
              bb_undist=bb
              ProcFar=irank
            endif
          enddo;
        enddo;
      endif
      call MPI_Bcast(ProcFar, 1, MPI_INT, ProcFarAry(kk), MPI_COMM_WORLD,mpierr);
      call MPI_Bcast(bb_undist, 1, MPI_INT, ProcFarAry(kk), MPI_COMM_WORLD,mpierr);
      call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    enddo
!  print*,'ProcFar',irank,ProcFar,bb_undist


  ct=0
  CSRA_X_=0.d0;CSRJA_X_=0
  CSRIA_X_(1)=1
  do i=min_index_Nx_pres,max_index_Nx_pres;
    i_local=i-min_index_Nx_pres+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
        if(k.gt.1.and.k.lt.Nz+1.and.i.gt.1) then
          if (Fluxxi1(bb).gt.0.d0)then
            ! --- xi1 direction: left to right ---
            CSRA_X_(ct+1:ct+LagOrderElastX1)=Fluxxi1(bb)*dljdxPve_HOUC1(i_local,1:LagOrderElastX1)
            do uu=1,LagOrderElastX1
              CSRJA_X_(ct+uu)=j_local+(k_local-1)*NylocPres+(add_dljdxPve_HOUC1(i_local,uu)-1)*NylocPres*NzlocPres
            enddo
          elseif (Fluxxi1(bb).le.0.d0)then
            ! --- xi1 direction: right to left ---
            CSRA_X_(ct+1:ct+LagOrderElastX1)=Fluxxi1(bb)*dljdxNve_HOUC1(i_local,1:LagOrderElastX1)
            do uu=1,LagOrderElastX1
              CSRJA_X_(ct+uu)=j_local+(k_local-1)*NylocPres+(add_dljdxNve_HOUC1(i_local,uu)-1)*NylocPres*NzlocPres
            enddo
          endif
          ! Apply the Boundary Condition if incoming streamline
          if (i.eq.Nx+1.and.Fluxxi1(bb).le.0.d0) CSRA_X_(ct+1:ct+LagOrderElastX1)=0.d0
          ct=ct+LagOrderElastX1
        endif
        CSRIA_X_(bb+1)=ct+1
      enddo;
    enddo;
  enddo

  ct=0
  CSRA_Y_=0.d0;CSRJA_Y_=0
  CSRIA_Y_(1)=1
  do i=min_index_Nx_pres,max_index_Nx_pres;
    i_local=i-min_index_Nx_pres+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
        if(k.gt.1.and.k.lt.Nz+1.and.i.gt.1) then
          ! --- xi2 direction ---
          if (Fluxxi2(bb).gt.0.d0)then
            ! --- xi2 direction: left to right ---
            CSRA_Y_(ct+1:ct+LagOrderElastY1)=Fluxxi2(bb)*dljdyPve_HOUC1(j_local,1:LagOrderElastY1)
            CSRJA_Y_(ct+1:ct+LagOrderElastY1)=AddressElasConvdljdyPve_HOUC1(bb,1:LagOrderElastY1)
          elseif (Fluxxi2(bb).le.0.d0)then
            ! --- xi2 direction: right to left ---
            CSRA_Y_(ct+1:ct+LagOrderElastY1)=Fluxxi2(bb)*dljdyNve_HOUC1(j_local,1:LagOrderElastY1)
            CSRJA_Y_(ct+1:ct+LagOrderElastY1)=AddressElasConvdljdyNve_HOUC1(bb,1:LagOrderElastY1)
          endif
          if (i.eq.Nx+1.and.Fluxxi1(bb).le.0.d0) CSRA_Y_(ct+1:ct+LagOrderElastY1)=0.d0
          ct=ct+LagOrderElastY1
        endif
        CSRIA_Y_(bb+1)=ct+1
      enddo;
    enddo;
  enddo

  ct=0
  CSRA_Z_=0.d0;CSRJA_Z_=0
  CSRIA_Z_(1)=1
  do i=min_index_Nx_pres,max_index_Nx_pres;
    i_local=i-min_index_Nx_pres+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
        if(k.gt.1.and.k.lt.Nz+1.and.i.gt.1) then
          ! --- xi3 direction ---
          if (j.gt.1.and.j.lt.Ny+1) then
            if (Sphd_Vel_3(bb).gt.0.d0)then
              CSRA_Z_(ct+1:ct+LagOrderElastZ1)=Fluxxi3(bb)*dljdzPve_HOUC1(k_local,1:LagOrderElastZ1)
              do uu=1,LagOrderElastZ1
                CSRJA_Z_(ct+uu)=j_local+(add_dljdzPve_HOUC1(k_local,uu)-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
              enddo
            elseif (Sphd_Vel_3(bb).le.0.d0) then
              CSRA_Z_(ct+1:ct+LagOrderElastZ1)=Fluxxi3(bb)*dljdzNve_HOUC1(k_local,1:LagOrderElastZ1)
              do uu=1,LagOrderElastZ1
                CSRJA_Z_(ct+uu)=j_local+(add_dljdzNve_HOUC1(k_local,uu)-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
              enddo
            endif
            !if (i.eq.Nx+1.and.Fluxxi1(bb).le.0.d0) CSRA_Z_(ct+1:ct+LagOrderElastZ1)=0.d0
            ct=ct+LagOrderElastZ1
          elseif (j.eq.1.or.j.eq.Ny+1) then
            if (j.eq.1) adjst=1
            if (j.eq.Ny+1) adjst=2
            if (Sphd_Vel_3(bb).gt.0.d0)then
              Stencilzchose=dljdzPve_HOUC1(k_local,1:LagOrderElastZ1)
              addzchose=add_dljdzPve_HOUC1
            elseif (Sphd_Vel_3(bb).le.0.d0)then
              Stencilzchose=dljdzNve_HOUC1(k_local,1:LagOrderElastZ1)
              addzchose=add_dljdzNve_HOUC1
            endif
            cc=0
            do vv=1,LagOrderElastY1+1;
              do ww=1,LagOrderElastZ1
                cc=cc+1
                CSRA_Z_(ct+cc)=Fluxxi3(bb)*dljdyElastConvEven_HOUC1(adjst,vv)*Stencilzchose(ww)
                indy=add_ljdyElastConvEven_HOUC1(adjst,vv) ! Index is already adjusted for
                if (indz_ljdyElastConvEven_HOUC1(adjst,vv).eq.1) then
                  indz=addzchose(k_local,ww)
                else
                  if (k.le.(Nz-1)/2+1) then ! Other side of the axis
                    indz=addzchose((Nz-1)/2+k,ww)
                  else
                    indz=addzchose(k-(Nz-1)/2,ww)
                  endif
                endif
                CSRJA_Z_(ct+cc)=indy+(indz-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
              enddo;
            enddo
            if (i.eq.Nx+1.and.Fluxxi1(bb).le.0.d0) CSRA_Z_(ct+1:ct+LagOrderElastZ1*(LagOrderElastY1+1))=0.d0
            ct=ct+LagOrderElastZ1*(LagOrderElastY1+1)
          endif
        endif
        CSRIA_Z_(bb+1)=ct+1
      enddo;
    enddo;
  enddo
end subroutine Elastic_Convection_Operator_NonConsv_Indiv

subroutine Elastic_Convection_Operator_conc(&
  uvelLoc,vvelLoc,wvelLoc,CSRA_X_,CSRJA_X_,CSRIA_X_,&
  CSRA_Y_,CSRJA_Y_,CSRIA_Y_,CSRA_Z_,CSRJA_Z_,CSRIA_Z_)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_vel),intent(in ):: uvelLoc,vvelLoc,wvelLoc 
  real(8),dimension(1:ElemCSRPsiConv_conc_X),intent(out ):: CSRA_X_
  integer,dimension(1:ElemCSRPsiConv_conc_X),intent(out ):: CSRJA_X_
  real(8),dimension(1:ElemCSRPsiConv_conc_Y),intent(out ):: CSRA_Y_
  integer,dimension(1:ElemCSRPsiConv_conc_Y),intent(out ):: CSRJA_Y_
  real(8),dimension(1:ElemCSRPsiConv_conc_Z),intent(out ):: CSRA_Z_
  integer,dimension(1:ElemCSRPsiConv_conc_Z),intent(out ):: CSRJA_Z_
  integer,dimension(1:local_length_vel+1),intent(out ):: CSRIA_X_,CSRIA_Y_,CSRIA_Z_
  
  real(8),dimension(1:LagOrderElastZ1):: Stencilzchose
  integer,dimension(1:NzLoc,1:LagOrderElastZ1):: addzchose
  
  real(8),dimension(1:local_length_vel):: Fluxxi1,Fluxxi2,Fluxxi3,Sphd_Vel_3
  real(8) :: FFa
  integer :: i,j,k,ct,bb,uu,vv,ww,indy,indz,adjst,cc,i_local,j_local,k_local,kk
  
  
  Fluxxi1=0.d0;Fluxxi2=0.d0;Fluxxi3=0.d0
  
  do i=max(min_index_Nx_vel,2),min(Nx-1,max_index_Nx_vel)
    i_local=i-min_index_Nx_vel+1
    do k=min_index_Nz_vel,max_index_Nz_vel
      k_local=k-min_index_Nz_vel+1
      do j=min_index_Ny_vel,max_index_Ny_vel
        j_local=j-min_index_Ny_vel+1
        bb=j_local+(k_local-1)*Nyloc+(i_local-1)*Nyloc*Nzloc
        FFa=(dsinh(xh(i))**2+dsin(yh(j))**2)*focus   
        Fluxxi1(bb)=    (dcosh(xh(i))*dsin(yh(j))*dcos(zh(k))/FFa)*uvelLoc(bb)&
        + (dcosh(xh(i))*dsin(yh(j))*dsin(zh(k))/FFa)*vvelLoc(bb)&
        + (dsinh(xh(i))*dcos(yh(j))/FFa)*wvelLoc(bb)
        Fluxxi2(bb)=    (dsinh(xh(i))*dcos(yh(j))*dcos(zh(k))/FFa)*uvelLoc(bb)&
        + (dsinh(xh(i))*dcos(yh(j))*dsin(zh(k))/FFa)*vvelLoc(bb)&
        + (-1.d0*dcosh(xh(i))*dsin(yh(j))/FFa)*wvelLoc(bb)
        Fluxxi3(bb)=    (-1.d0*dsin(zh(k))/(focus*dsin(yh(j))*dsinh(xh(i))))*uvelLoc(bb)&
          + (      dcos(zh(k))/(focus*dsin(yh(j))*dsinh(xh(i))))*vvelLoc(bb)
        ! Spheroidal velocity 1 and 2 are same as the variables Fluxxi 1 and 2 upto a postive number
        Sphd_Vel_3(bb)=-1.d0*dsin(zh(k))*uvelLoc(bb)+dcos(zh(k))*vvelLoc(bb)
  enddo;enddo;enddo

  
  ct=0
  CSRA_X_=0.d0;CSRJA_X_=0
  CSRIA_X_(1)=1
  do i=min_index_Nx_vel,max_index_Nx_vel;
    i_local=i-min_index_Nx_vel+1
    do k=min_index_Nz_vel,max_index_Nz_vel;
      k_local=k-min_index_Nz_vel+1
      do j=min_index_Ny_vel,max_index_Ny_vel; 
        j_local=j-min_index_Ny_vel+1
        bb=j_local+(k_local-1)*Nyloc+(i_local-1)*Nyloc*Nzloc
        if(i.gt.1.and.i.lt.Nx) then 
          if (Fluxxi1(bb).gt.0.d0)then      
            ! --- xi1 direction: left to right ---
            CSRA_X_(ct+1:ct+LagOrderElastX1)=Fluxxi1(bb)*dljdxPve_HOUC_conc(i_local,1:LagOrderElastX1)
            do uu=1,LagOrderElastX1
              CSRJA_X_(ct+uu)=j_local+(k_local-1)*Nyloc+(add_dljdxPve_HOUC_conc(i_local,uu)-1)*Nyloc*Nzloc
            enddo
          elseif (Fluxxi1(bb).le.0.d0)then    
            ! --- xi1 direction: right to left ---
            CSRA_X_(ct+1:ct+LagOrderElastX1)=Fluxxi1(bb)*dljdxNve_HOUC_conc(i_local,1:LagOrderElastX1)
            do uu=1,LagOrderElastX1
              CSRJA_X_(ct+uu)=j_local+(k_local-1)*Nyloc+(add_dljdxNve_HOUC_conc(i_local,uu)-1)*Nyloc*Nzloc
            enddo
          endif  
          ct=ct+LagOrderElastX1
        endif  
        CSRIA_X_(bb+1)=ct+1
      enddo;
    enddo;
  enddo  
  
  ct=0
  CSRA_Y_=0.d0;CSRJA_Y_=0
  CSRIA_Y_(1)=1
  do i=min_index_Nx_vel,max_index_Nx_vel;
    i_local=i-min_index_Nx_vel+1
    do k=min_index_Nz_vel,max_index_Nz_vel;
      k_local=k-min_index_Nz_vel+1
      do j=min_index_Ny_vel,max_index_Ny_vel; 
        j_local=j-min_index_Ny_vel+1
        bb=j_local+(k_local-1)*Nyloc+(i_local-1)*Nyloc*Nzloc
        if(i.gt.1.and.i.lt.Nx) then 
          ! --- xi2 direction ---
          if (Fluxxi2(bb).gt.0.d0)then      
            ! --- xi2 direction: left to right ---
            CSRA_Y_(ct+1:ct+LagOrderElastY1)=Fluxxi2(bb)*dljdyPve_HOUC_conc(j_local,1:LagOrderElastY1)
            CSRJA_Y_(ct+1:ct+LagOrderElastY1)=AddressElasConvdljdyPve_HOUC_conc(bb,1:LagOrderElastY1)
          elseif (Fluxxi2(bb).le.0.d0)then      
            ! --- xi2 direction: right to left ---
            CSRA_Y_(ct+1:ct+LagOrderElastY1)=Fluxxi2(bb)*dljdyNve_HOUC_conc(j_local,1:LagOrderElastY1)
            CSRJA_Y_(ct+1:ct+LagOrderElastY1)=AddressElasConvdljdyNve_HOUC_conc(bb,1:LagOrderElastY1)
          endif  
          ct=ct+LagOrderElastY1
        endif  
        CSRIA_Y_(bb+1)=ct+1
  enddo;enddo;enddo
  
  ct=0
  CSRA_Z_=0.d0;CSRJA_Z_=0
  CSRIA_Z_(1)=1
  do i=min_index_Nx_vel,max_index_Nx_vel;
    i_local=i-min_index_Nx_vel+1
    do k=min_index_Nz_vel,max_index_Nz_vel;
      k_local=k-min_index_Nz_vel+1
      do j=min_index_Ny_vel,max_index_Ny_vel; 
        j_local=j-min_index_Ny_vel+1
        bb=j_local+(k_local-1)*Nyloc+(i_local-1)*Nyloc*Nzloc
        if(i.gt.1.and.i.lt.Nx) then 
          ! --- xi3 direction ---
            if (Sphd_Vel_3(bb).gt.0.d0)then
              CSRA_Z_(ct+1:ct+LagOrderElastZ1)=Fluxxi3(bb)*dljdzPve_HOUC_conc(k_local,1:LagOrderElastZ1)
              do uu=1,LagOrderElastZ1
                CSRJA_Z_(ct+uu)=j_local+(add_dljdzPve_HOUC_conc(k_local,uu)-1)*Nyloc+(i_local-1)*Nyloc*Nzloc
              enddo
            elseif (Sphd_Vel_3(bb).le.0.d0) then    
              CSRA_Z_(ct+1:ct+LagOrderElastZ1)=Fluxxi3(bb)*dljdzNve_HOUC_conc(k_local,1:LagOrderElastZ1)
              do uu=1,LagOrderElastZ1
                CSRJA_Z_(ct+uu)=j_local+(add_dljdzNve_HOUC_conc(k_local,uu)-1)*Nyloc+(i_local-1)*Nyloc*Nzloc
              enddo
            endif 
            ct=ct+LagOrderElastZ1
        endif 
        CSRIA_Z_(bb+1)=ct+1
  enddo;enddo;enddo
end subroutine Elastic_Convection_Operator_conc


subroutine Elastic_Linear_Convection_Operator_NonConsv_Indiv(&
  uvelLoc,vvelLoc,wvelLoc,CSRA_X_,CSRJA_X_,CSRIA_X_,&
  CSRA_Y_,CSRJA_Y_,CSRIA_Y_,CSRA_Z_,CSRJA_Z_,CSRIA_Z_)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_Elast_lin),intent(in ):: uvelLoc,vvelLoc,wvelLoc
  real(8),dimension(1:ElemCSRPsiConv_Linear_X),intent(out ):: CSRA_X_
  integer,dimension(1:ElemCSRPsiConv_Linear_X),intent(out ):: CSRJA_X_
  real(8),dimension(1:ElemCSRPsiConv_Linear_Y),intent(out ):: CSRA_Y_
  integer,dimension(1:ElemCSRPsiConv_Linear_Y),intent(out ):: CSRJA_Y_
  real(8),dimension(1:ElemCSRPsiConv_Linear_Z),intent(out ):: CSRA_Z_
  integer,dimension(1:ElemCSRPsiConv_Linear_Z),intent(out ):: CSRJA_Z_
  integer,dimension(1:local_length_Elast_lin+1),intent(out ):: CSRIA_X_,CSRIA_Y_,CSRIA_Z_

  real(8),dimension(1:LagOrderElastZ1):: Stencilzchose
  integer,dimension(1:NzLocPres,1:LagOrderElastZ1):: addzchose

  real(8),dimension(1:local_length_Elast_lin):: Fluxxi1,Fluxxi2,Fluxxi3,Sphd_Vel_3
  real(8) :: FFa
  integer :: i,j,k,ct,bb,uu,vv,ww,indy,indz,adjst,cc,i_local,j_local,k_local


  Fluxxi1=0.d0;Fluxxi2=0.d0;Fluxxi3=0.d0

  do i=min_index_Nx_elast,max_index_Nx_elast;
    i_local=i-min_index_Nx_elast+1
    do k=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres

        FFa=(dsinh(xall(i))**2+dsin(y(j))**2)*focus
        Fluxxi1(bb)=    (dcosh(xall(i))*dsin(y(j))*dcos(z(k))/FFa)*uvelLoc(bb)&
        + (dcosh(xall(i))*dsin(y(j))*dsin(z(k))/FFa)*vvelLoc(bb)&
        + (dsinh(xall(i))*dcos(y(j))/FFa)*wvelLoc(bb)
        Fluxxi2(bb)=    (dsinh(xall(i))*dcos(y(j))*dcos(z(k))/FFa)*uvelLoc(bb)&
        + (dsinh(xall(i))*dcos(y(j))*dsin(z(k))/FFa)*vvelLoc(bb)&
        + (-1.d0*dcosh(xall(i))*dsin(y(j))/FFa)*wvelLoc(bb)
        if (j.gt.1.and.j.lt.Ny+1) then
          Fluxxi3(bb)=    (-1.d0*dsin(z(k))/(focus*dsin(y(j))*dsinh(xall(i))))*uvelLoc(bb)&
          + (      dcos(z(k))/(focus*dsin(y(j))*dsinh(xall(i))))*vvelLoc(bb)
        else
          Fluxxi3(bb)=    (-1.d0*dsin(z(k))/(focus*dcos(y(j))*dsinh(xall(i))))*uvelLoc(bb)&
          + (      dcos(z(k))/(focus*dcos(y(j))*dsinh(xall(i))))*vvelLoc(bb)
        endif
        ! Spheroidal velocity 1 and 2 are same as the variables Fluxxi 1 and 2 upto a postive number
        Sphd_Vel_3(bb)=-1.d0*dsin(z(k))*uvelLoc(bb)+dcos(z(k))*vvelLoc(bb)
      enddo;
    enddo;
  enddo

  ct=0
  CSRA_X_=0.d0;CSRJA_X_=0
  CSRIA_X_(1)=1
  do i=min_index_Nx_elast,max_index_Nx_elast;
    i_local=i-min_index_Nx_elast+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
        if(k.gt.1.and.k.lt.Nz+1) then
          if (Fluxxi1(bb).gt.0.d0)then
            ! --- xi1 direction: left to right ---
            CSRA_X_(ct+1:ct+LagOrderElastX1)=Fluxxi1(bb)*dljdxInternalPve_HOUC1(i_local,1:LagOrderElastX1)
            do uu=1,LagOrderElastX1
              CSRJA_X_(ct+uu)=j_local+(k_local-1)*NylocPres+(add_dljdxInternalPve_HOUC1(i_local,uu)-1)*NylocPres*NzlocPres
            enddo
          elseif (Fluxxi1(bb).le.0.d0)then
            ! --- xi1 direction: right to left ---
            CSRA_X_(ct+1:ct+LagOrderElastX1)=Fluxxi1(bb)*dljdxInternalNve_HOUC1(i_local,1:LagOrderElastX1)
            do uu=1,LagOrderElastX1
              CSRJA_X_(ct+uu)=j_local+(k_local-1)*NylocPres+(add_dljdxInternalNve_HOUC1(i_local,uu)-1)*NylocPres*NzlocPres
            enddo
          endif
          ! Apply the Boundary Condition if incoming streamline
          if (i.eq.Nx+1+Nxinternal.and.Fluxxi1(bb).le.0.d0) CSRA_X_(ct+1:ct+LagOrderElastX1)=0.d0
          ct=ct+LagOrderElastX1
        endif
        CSRIA_X_(bb+1)=ct+1
      enddo;
    enddo;
  enddo

  ct=0
  CSRA_Y_=0.d0;CSRJA_Y_=0
  CSRIA_Y_(1)=1
  do i=min_index_Nx_elast,max_index_Nx_elast;
    i_local=i-min_index_Nx_elast+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
        if(k.gt.1.and.k.lt.Nz+1) then
          ! --- xi2 direction ---
          if (Fluxxi2(bb).gt.0.d0)then
            ! --- xi2 direction: left to right ---
            CSRA_Y_(ct+1:ct+LagOrderElastY1)=Fluxxi2(bb)*dljdyPve_HOUC1(j_local,1:LagOrderElastY1)
            CSRJA_Y_(ct+1:ct+LagOrderElastY1)=AddressElasLinearConvdljdyPve_HOUC1(bb,1:LagOrderElastY1)
          elseif (Fluxxi2(bb).le.0.d0)then
            ! --- xi2 direction: right to left ---
            CSRA_Y_(ct+1:ct+LagOrderElastY1)=Fluxxi2(bb)*dljdyNve_HOUC1(j_local,1:LagOrderElastY1)
            CSRJA_Y_(ct+1:ct+LagOrderElastY1)=AddressElasLinearConvdljdyNve_HOUC1(bb,1:LagOrderElastY1)
          endif
          if (i.eq.Nx+1+Nxinternal.and.Fluxxi1(bb).le.0.d0) CSRA_Y_(ct+1:ct+LagOrderElastY1)=0.d0
          ct=ct+LagOrderElastY1
        endif
        CSRIA_Y_(bb+1)=ct+1
      enddo;
    enddo;
  enddo

  ct=0
  CSRA_Z_=0.d0;CSRJA_Z_=0
  CSRIA_Z_(1)=1
  do i=min_index_Nx_elast,max_index_Nx_elast;
    i_local=i-min_index_Nx_elast+1
    do k=min_index_Nz_pres,max_index_Nz_pres;
      k_local=k-min_index_Nz_pres+1
      do j=min_index_Ny_pres,max_index_Ny_pres;
        j_local=j-min_index_Ny_pres+1
        bb=j_local+(k_local-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
        if(k.gt.1.and.k.lt.Nz+1) then
          ! --- xi3 direction ---
          if (j.gt.1.and.j.lt.Ny+1) then
            if (Sphd_Vel_3(bb).gt.0.d0)then
              CSRA_Z_(ct+1:ct+LagOrderElastZ1)=Fluxxi3(bb)*dljdzPve_HOUC1(k_local,1:LagOrderElastZ1)
              do uu=1,LagOrderElastZ1
                CSRJA_Z_(ct+uu)=j_local+(add_dljdzPve_HOUC1(k_local,uu)-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
              enddo
            elseif (Sphd_Vel_3(bb).le.0.d0) then
              CSRA_Z_(ct+1:ct+LagOrderElastZ1)=Fluxxi3(bb)*dljdzNve_HOUC1(k_local,1:LagOrderElastZ1)
              do uu=1,LagOrderElastZ1
                CSRJA_Z_(ct+uu)=j_local+(add_dljdzNve_HOUC1(k_local,uu)-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
              enddo
            endif
            !if (i.eq.Nx+1.and.Fluxxi1(bb).le.0.d0) CSRA_Z_(ct+1:ct+LagOrderElastZ1)=0.d0
            ct=ct+LagOrderElastZ1
          elseif (j.eq.1.or.j.eq.Ny+1) then
            if (j.eq.1) adjst=1
            if (j.eq.Ny+1) adjst=2
            if (Sphd_Vel_3(bb).gt.0.d0)then
              Stencilzchose=dljdzPve_HOUC1(k_local,1:LagOrderElastZ1)
              addzchose=add_dljdzPve_HOUC1
            elseif (Sphd_Vel_3(bb).le.0.d0)then
              Stencilzchose=dljdzNve_HOUC1(k_local,1:LagOrderElastZ1)
              addzchose=add_dljdzNve_HOUC1
            endif
            cc=0
            do vv=1,LagOrderElastY1+1;
              do ww=1,LagOrderElastZ1
                cc=cc+1
                CSRA_Z_(ct+cc)=Fluxxi3(bb)*dljdyElastConvEven_HOUC1(adjst,vv)*Stencilzchose(ww)
                indy=add_ljdyElastConvEven_HOUC1(adjst,vv) ! Index is already adjusted for
                if (indz_ljdyElastConvEven_HOUC1(adjst,vv).eq.1) then
                  indz=addzchose(k_local,ww)
                else
                  if (k.le.(Nz-1)/2+1) then ! Other side of the axis
                    indz=addzchose((Nz-1)/2+k,ww)
                  else
                    indz=addzchose(k-(Nz-1)/2,ww)
                  endif
                endif
                CSRJA_Z_(ct+cc)=indy+(indz-1)*NylocPres+(i_local-1)*NylocPres*NzlocPres
              enddo;
            enddo
            if (i.eq.Nx+1+Nxinternal.and.Fluxxi1(bb).le.0.d0) CSRA_Z_(ct+1:ct+LagOrderElastZ1*(LagOrderElastY1+1))=0.d0
            ct=ct+LagOrderElastZ1*(LagOrderElastY1+1)
          endif
        endif
        CSRIA_Z_(bb+1)=ct+1
      enddo;
    enddo;
  enddo
end subroutine Elastic_Linear_Convection_Operator_NonConsv_Indiv
