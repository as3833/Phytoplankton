subroutine translation_U_vel(xval0,dims,xval,yval,zval,focus,U_velx,U_vely,U_velz)
  implicit none
  integer,intent(in)::dims
  real(8),intent(in):: xval0,focus
  real(8),dimension(1:dims),intent(in):: xval,yval,zval
  real(8),dimension(1:dims),intent(out):: U_velx,U_vely,U_velz
  real(8) :: xi0,d,Bux,acothxi0
  real(8),dimension(1:dims) :: xi,eta,phi,acothxi
  integer :: ii
  d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
  acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
  acothxi=0.5d0*dlog((xi+1.d0)/(xi-1.d0))
  Bux=1.d0/(xi0 - (-3.d0 + xi0**2)*acothxi0)
  U_velx=   (Bux*(-1.d0 + xi**2)*(xi*(eta - xi0)*(eta + xi0) + &
            (-eta + xi)*(eta + xi)*(-3.d0 + xi0**2)*acothxi) + &
         Bux*(-1.d0 + eta**2)*xi*(xi - xi0)*(xi + xi0)*dcos(2.d0*phi))/&
       ((eta - xi)*(-1.d0 + xi)*(1.d0 + xi)*(eta + xi))
  U_vely=(Bux*(-1.d0 + eta**2)*xi*(xi**2 - xi0**2)*dsin(2.d0*phi))/((eta**2 - xi**2)*(-1.d0 + xi**2))
  U_velz=   (2.d0*Bux*eta*(-1.d0 + eta**2)*(xi**2 - xi0**2)*dcos(phi))/&
       ((eta**2 - xi**2)*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2))))
  do ii=1,dims
    if (dabs(dsin(yval(ii))).lt.1e-8) U_velz(ii)=0.d0
  enddo

  U_velx=-1.d0*U_velx;U_vely=-1.d0*U_vely;U_velz=-1.d0*U_velz
end subroutine translation_U_vel

subroutine translation_V_vel(xval0,dims,xval,yval,zval,focus,V_velx,V_vely,V_velz)
    implicit none
    integer,intent(in)::dims
    real(8),intent(in):: xval0,focus
    real(8),dimension(1:dims),intent(in):: xval,yval,zval
    real(8),dimension(1:dims),intent(out):: V_velx,V_vely,V_velz
    real(8) :: xi0,d,Bux,acothxi0
    real(8),dimension(1:dims) :: xi,eta,phi,acothxi
    integer :: ii
    d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
    acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
    acothxi=0.5d0*dlog((xi+1.d0)/(xi-1.d0))
    Bux=1.d0/(xi0 - (-3.d0 + xi0**2)*acothxi0)
    V_velx=(Bux*(-1.d0 + eta**2)*xi*(xi**2 - xi0**2)*dsin(2.d0*phi))/((eta**2 - xi**2)*(-1.d0 + xi**2))
    V_vely=    (Bux*(-1.d0 + xi**2)*(xi*(eta - xi0)*(eta + xi0) + &
              (-eta + xi)*(eta + xi)*(-3.d0 + xi0**2)*acothxi) - &
           Bux*(-1.d0 + eta**2)*xi*(xi - xi0)*(xi + xi0)*dcos(2.d0*phi))/&
         ((eta - xi)*(-1.d0 + xi)*(1.d0 + xi)*(eta + xi))
    V_velz=    (2.d0*Bux*eta*(-1.d0 + eta**2)*(xi**2 - xi0**2)*dsin(phi))/&
         ((eta**2 - xi**2)*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2))))

    do ii=1,dims
      if (dabs(dsin(yval(ii))).lt.1e-8) V_velz(ii)=0.d0
    enddo
    V_velx=-1.d0*V_velx;V_vely=-1.d0*V_vely;V_velz=-1.d0*V_velz;
end subroutine translation_V_vel


subroutine translation_W_vel(xval0,dims,xval,yval,zval,focus,W_velx,W_vely,W_velz)
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: W_velx,W_vely,W_velz
      real(8) :: xi0,d,Buz,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
      acothxi=0.5d0*dlog((xi+1.d0)/(xi-1.d0))
      Buz=1.d0/(xi0 - (1.d0 + xi0**2)*acothxi0)
      W_velx=(Buz*eta*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*(xi**2 - xi0**2)*dcos(phi))/(eta**2 - xi**2)
      W_vely=(Buz*eta*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*(xi**2 - xi0**2)*dsin(phi))/(eta**2 - xi**2)
      W_velz=Buz*((xi*(eta**2 - xi0**2))/(eta**2 - xi**2) - (1.d0 + xi0**2)*acothxi)

      W_velx=-1.d0*W_velx;W_vely=-1.d0*W_vely;W_velz=-1.d0*W_velz;
end subroutine translation_W_vel

subroutine translation_U_vel_grads(xval0,dims,xval,yval,zval,focus,&
  U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz)
  implicit none
  integer,intent(in)::dims
  real(8),intent(in):: xval0,focus
  real(8),dimension(1:dims),intent(in):: xval,yval,zval
  real(8),dimension(1:dims),intent(out):: U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz
  real(8) :: xi0,d,Bux,acothxi0
  real(8),dimension(1:dims) :: xi,eta,phi
  integer :: ii
  d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
  acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
  Bux=1.d0/(xi0 - (-3.d0 + xi0**2)*acothxi0)
  U_ux=        -1.d0*(Bux*dSqrt(1.d0 - eta**2)*xi*dCos(phi)*&
         (xi**6 + xi**2*xi0**2 + xi**4*(-3.d0 + xi0**2) + &
           eta**2*(3.d0*xi**2 + 4.d0*xi**4 - 3.d0*xi**6 + (3.d0 - 12.d0*xi**2 + 5.d0*xi**4)*xi0**2) - &
           eta**4*(4.d0+ xi**4 - 3.d0*xi0**2 + xi**2*(-3.d0 + xi0**2)) - &
           (-1.d0 + eta**2)*(xi**4 + 3.d0*xi**6 + eta**2*xi**2*(-5.d0 + xi**2) + &
              (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*xi0**2)*dCos(2.d0*phi)))/&
       (d*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
  ! U_ux=(Bux*dsqrt(1.d0 - eta**2)*xi*dcos(phi)*&
  !         (eta**4*(4.d0 - 3.d0*xi**2 + xi**4 + (-3.d0 + xi**2)*xi0**2) +&
  !           eta**2*(xi**2*(-3.d0 - 4.d0*xi**2 + 3.d0*xi**4) + (-3.d0 + 12.d0*xi**2 - 5.d0*xi**4)*xi0**2) -&
  !           xi**2*(xi0**2 + xi**2*(-3.d0 + xi**2 + xi0**2)) +&
  !           (-1.d0 + eta**2)*(xi**4 + 3.d0*xi**6 + eta**2*xi**2*(-5.d0 + xi**2) +&
  !              (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*xi0**2)*dcos(2.d0*phi)))/&
  !       (d*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
  U_vx=   -0.5d0*(Bux*dsqrt(1.d0 - eta**2)*(xi*(-1.d0 + xi**2)*&
              (xi**2*(eta**4 + xi**2 + eta**2*(-5.d0 + 3.d0*xi**2)) +&
                (eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*xi0**2)*dsin(phi) +&
             (-1.d0 + eta**2)*xi*(xi**4 + 3*xi**6 + eta**2*xi**2*(-5.d0 + xi**2) +&
                (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*xi0**2)*dsin(3.d0*phi)))/&
         (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
  U_wx=-((Bux*eta*((-1.d0 + xi**2)*(eta**2*(-3.d0 + eta**2)*xi**2 + (-1.d0 + 3.d0*eta**2)*xi**4 +&
                 (eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 5.d0*xi**2))*xi0**2) +&
              (-1.d0 + eta**2)*(-3.d0*eta**2*xi**2 + (-1.d0 + eta**2)*xi**4 + 3.d0*xi**6 +&
                 (eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*xi0**2)*dcos(2.d0*phi)))/&
          (d*(eta - xi)**3*(eta + xi)**3*(-1 + xi**2)))
  U_uy=    (Bux*dsqrt(1.d0 - eta**2)*xi*(-5.d0*xi**6 - xi**2*xi0**2 + 3.d0*xi**4*(1.d0 + xi0**2) +&
            eta**4*(4.d0 + xi**4 + xi0**2 + xi**2*(-7.d0 + xi0**2)) +&
            eta**2*(3.d0*xi**6 - 3.d0*xi0**2 + xi**4*(4.d0 - 5.d0*xi0**2) + xi**2*(-3.d0 + 4.d0*xi0**2)) +&
            (-1.d0 + eta**2)*(xi**4 + 3*xi**6 + eta**2*xi**2*(-5.d0 + xi**2) +&
               (xi**2 - 5*xi**4 + eta**2*(3.d0 + xi**2))*xi0**2)*dcos(2.d0*phi))*dsin(phi))/&
        (d*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
  U_vy=    -0.5d0*(Bux*dsqrt(1.d0 - eta**2)*(xi*(-1.d0 + xi**2)*&
              (xi**2*(eta**4 + xi**2 + eta**2*(-5.d0 + 3.d0*xi**2)) +&
                (eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*xi0**2)*dcos(phi) -&
             (-1.d0 + eta**2)*xi*(xi**4 + 3.d0*xi**6 + eta**2*xi**2*(-5.d0 + xi**2) +&
                (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*xi0**2)*dcos(3.d0*phi)))/&
         (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
  U_wy=(Bux*eta*(-1.d0 + eta**2)*(3.d0*xi**6 + 3.d0*xi**2*xi0**2 - xi**4*(1.d0 + 5.d0*xi0**2) +&
            eta**2*(xi**4 + xi0**2 + xi**2*(-3.d0 + xi0**2)))*dsin(2.d0*phi))/&
        (d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)
  U_uz= (Bux*eta*((-1.d0 + xi**2)*(-3.d0*xi**4 + xi**2*xi0**2 + eta**4*(-4.d0 + xi**2 + xi0**2) +&
               eta**2*(xi**4 + xi0**2 + xi**2*(5.d0 - 3.d0*xi0**2))) +&
            (-1.d0 + eta**2)*(4.d0*xi**2*(-1 + xi**2)*(xi - xi0)*(xi + xi0)*dcos(phi)**2 +&
               (xi**4 + xi**6 + eta**2*xi**2*(-3.d0 + xi**2) +&
                  (xi**2 - 3.d0*xi**4 + eta**2*(1.d0 + xi**2))*xi0**2)*dcos(2.d0*phi))))/&
        ((eta - xi)**3*(eta + xi)**3*(d - d*xi**2))
  U_vz= (Bux*eta*(-1.d0 + eta**2)*(3.d0*xi**6 + 3.d0*xi**2*xi0**2 - xi**4*(1.d0 + 5.d0*xi0**2) +&
            eta**2*(xi**4 + xi0**2 + xi**2*(-3.d0 + xi0**2)))*dsin(2.d0*phi))/&
        (d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)
  U_wz=    (-2.d0*Bux*(-1.d0 + eta**2)*xi*(-xi**4 + xi**2*xi0**2 + eta**4*(-2.d0 + xi**2 + xi0**2) +&
            eta**2*(3.d0*xi**4 + 3.d0*xi0**2 - xi**2*(1.d0 + 5.d0*xi0**2)))*dcos(phi))/&
        (d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2))))

  do ii=1,dims
    if (dabs(dsin(yval(ii))).lt.1e-8) U_wz(ii)=0.d0
  enddo
  U_ux=-1.d0*U_ux;  U_uy=-1.d0*U_uy;  U_uz=-1.d0*U_uz;
  U_vx=-1.d0*U_vx;  U_vy=-1.d0*U_vy;  U_vz=-1.d0*U_vz;
  U_wx=-1.d0*U_wx;  U_wy=-1.d0*U_wy;  U_wz=-1.d0*U_wz;
end subroutine translation_U_vel_grads

subroutine translation_V_vel_grads(xval0,dims,xval,yval,zval,focus,&
  V_ux,V_uy,V_uz,V_vx,V_vy,V_vz,V_wx,V_wy,V_wz)
  implicit none
  integer,intent(in)::dims
  real(8),intent(in):: xval0,focus
  real(8),dimension(1:dims),intent(in):: xval,yval,zval
  real(8),dimension(1:dims),intent(out):: V_ux,V_uy,V_uz,V_vx,V_vy,V_vz,V_wx,V_wy,V_wz
  real(8) :: xi0,d,Bux,acothxi0
  real(8),dimension(1:dims) :: xi,eta,phi
  integer :: ii
  d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
  acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
  Bux=1.d0/(xi0 - (-3.d0 + xi0**2)*acothxi0)

  V_ux= -0.5d0*(Bux*dsqrt(1.d0 - eta**2)*(xi*(-1.d0 + xi**2)*&
              (xi**2*(eta**4 + xi**2 + eta**2*(-5.d0 + 3.d0*xi**2)) +&
                (eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*xi0**2)*dsin(phi) +&
             (-1.d0 + eta**2)*xi*(xi**4 + 3.d0*xi**6 + eta**2*xi**2*(-5.d0 + xi**2) +&
                (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*xi0**2)*dsin(3.d0*phi)))/&
         (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
  V_vx= (Bux*dsqrt(1.d0 - eta**2)*xi*dcos(phi)*&
          (-5.d0*xi**6 - xi**2*xi0**2 + 3.d0*xi**4*(1.d0 + xi0**2) +&
            eta**4*(4.d0 + xi**4 + xi0**2 + xi**2*(-7.d0 + xi0**2)) +&
            eta**2*(3.d0*xi**6 - 3.d0*xi0**2 + xi**4*(4.d0 - 5.d0*xi0**2) + xi**2*(-3.d0 + 4.d0*xi0**2)) -&
            (-1.d0 + eta**2)*(xi**4 + 3.d0*xi**6 + eta**2*xi**2*(-5.d0 + xi**2) +&
               (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*xi0**2)*dcos(2.d0*phi)))/&
        (d*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
  V_wx=(Bux*eta*(-1.d0 + eta**2)*(3.d0*xi**6 + 3.d0*xi**2*xi0**2 - xi**4*(1.d0 + 5.d0*xi0**2) +&
            eta**2*(xi**4 + xi0**2 + xi**2*(-3.d0 + xi0**2)))*dsin(2.d0*phi))/&
        (d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)
  V_uy=-0.5d0*(Bux*dsqrt(1.d0 - eta**2)*(xi*(-1.d0 + xi**2)*&
              (xi**2*(eta**4 + xi**2 + eta**2*(-5.d0 + 3.d0*xi**2)) +&
                (eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*xi0**2)*dcos(phi) -&
             (-1.d0 + eta**2)*xi*(xi**4 + 3.d0*xi**6 + eta**2*xi**2*(-5.d0 + xi**2) +&
                (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*xi0**2)*dcos(3.d0*phi)))/&
         (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
  V_vy= -((Bux*dsqrt(1.d0 - eta**2)*xi*(xi**6 + xi**2*xi0**2 + xi**4*(-3.d0 + xi0**2) +&
              eta**2*(3.d0*xi**2 + 4.d0*xi**4 - 3.d0*xi**6 + (3.d0 - 12.d0*xi**2 + 5.d0*xi**4)*xi0**2) -&
              eta**4*(4.d0 + xi**4 - 3.d0*xi0**2 + xi**2*(-3.d0 + xi0**2)) +&
              (-1.d0 + eta**2)*(xi**4 + 3.d0*xi**6 + eta**2*xi**2*(-5.d0 + xi**2) +&
                 (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*xi0**2)*dcos(2.d0*phi))*dsin(phi))/&
          (d*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3))
  V_wy= (Bux*eta*(-((-1.d0 + xi)*(1.d0 + xi)*(eta**2*(-3.d0 + eta**2)*xi**2 + (-1.d0 + 3.d0*eta**2)*xi**4 +&
                 (eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 5.d0*xi**2))*xi0**2)) +&
            (-1.d0 + eta**2)*(-3.d0*eta**2*xi**2 + (-1.d0 + eta**2)*xi**4 + 3.d0*xi**6 +&
               (eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*xi0**2)*dcos(2.d0*phi)))/&
        (d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2))
  V_uz=(Bux*eta*(-1.d0 + eta**2)*(3.d0*xi**6 + 3.d0*xi**2*xi0**2 - xi**4*(1.d0 + 5.d0*xi0**2) +&
            eta**2*(xi**4 + xi0**2 + xi**2*(-3.d0 + xi0**2)))*dsin(2.d0*phi))/&
        (d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)
  V_vz=(Bux*eta*(-((-1.d0 + eta**2)*(xi**4 + xi**6 + eta**2*xi**2*(-3.d0 + xi**2) +&
                 (xi**2 - 3.d0*xi**4 + eta**2*(1.d0 + xi**2))*xi0**2)*dcos(2.d0*phi)) +&
            (-1.d0 + xi**2)*(-3.d0*xi**4 + xi**2*xi0**2 + eta**4*(-4.d0 + xi**2 + xi0**2) +&
               eta**2*(xi**4 + xi0**2 + xi**2*(5.d0 - 3.d0*xi0**2)) +&
               4.d0*(-1.d0 + eta**2)*xi**2*(xi - xi0)*(xi + xi0)*dsin(phi)**2)))/&
        ((eta - xi)**3*(eta + xi)**3*(d - d*xi**2))
  V_wz=(-2.d0*Bux*(-1.d0 + eta**2)*xi*(-xi**4 + xi**2*xi0**2 + eta**4*(-2.d0 + xi**2 + xi0**2) +&
            eta**2*(3.d0*xi**4 + 3.d0*xi0**2 - xi**2*(1.d0 + 5.d0*xi0**2)))*dsin(phi))/&
        (d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2))))
  do ii=1,dims
    if (dabs(dsin(yval(ii))).lt.1e-8) V_wz(ii)=0.d0
  enddo
  V_ux=-1.d0*V_ux;  V_uy=-1.d0*V_uy;  V_uz=-1.d0*V_uz;
  V_vx=-1.d0*V_vx;  V_vy=-1.d0*V_vy;  V_vz=-1.d0*V_vz;
  V_wx=-1.d0*V_wx;  V_wy=-1.d0*V_wy;  V_wz=-1.d0*V_wz;
end subroutine translation_V_vel_grads


subroutine translation_W_vel_grads(xval0,dims,xval,yval,zval,focus,&
  W_ux,W_uy,W_uz,W_vx,W_vy,W_vz,W_wx,W_wy,W_wz)
  implicit none
  integer,intent(in)::dims
  real(8),intent(in):: xval0,focus
  real(8),dimension(1:dims),intent(in):: xval,yval,zval
  real(8),dimension(1:dims),intent(out):: W_ux,W_uy,W_uz,W_vx,W_vy,W_vz,W_wx,W_wy,W_wz
  real(8) :: xi0,d,Buz,acothxi0
  real(8),dimension(1:dims) :: xi,eta,phi
  ! integer :: ii
  d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
  acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
  Buz=1.d0/(xi0 - (1.d0 + xi0**2)*acothxi0)

  W_ux=(Buz*eta*((xi**2*(xi**2 - 2.d0*xi**4 + eta**4*(-2.d0 + xi**2) + eta**2*(3.d0 - 4.d0*xi**2 + 3.d0*xi**4)) +&
               (-eta**2 + (-3.d0 + 4.d0*eta**2 + eta**4)*xi**2 + (4.d0 - 5.d0*eta**2)*xi**4)*xi0**2)*dcos(phi)**2&
             + (eta - xi)**2*(eta + xi)**2*(xi - xi0)*(xi + xi0)*dsin(phi)**2))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
  W_vx=(Buz*eta*(-1.d0 + eta**2)*(3.d0*xi**6 + 3.d0*xi**2*xi0**2 - xi**4*(1.d0 + 5.d0*xi0**2) +&
            eta**2*(xi**4 + xi0**2 + xi**2*(-3.d0 + xi0**2)))*dsin(2*phi))/&
        (2.d0*d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
  W_wx=(Buz*xi*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*&
          (xi**2*(eta**4 + xi**2 + eta**2*(-5.d0 + 3.d0*xi**2)) +&
            (eta**4 + xi**2 + eta**2*(3 - 5.d0*xi**2))*xi0**2)*dcos(phi))/(d*(-eta**2 + xi**2)**3)
  W_uy=(Buz*eta*(-1.d0 + eta**2)*(3.d0*xi**6 + 3.d0*xi**2*xi0**2 - xi**4*(1.d0 + 5.d0*xi0**2) +&
            eta**2*(xi**4 + xi0**2 + xi**2*(-3.d0 + xi0**2)))*dsin(2.d0*phi))/&
        (2.d0*d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
  W_vy=(Buz*eta*((eta - xi)**2*(eta + xi)**2*(xi - xi0)*(xi + xi0)*dcos(phi)**2 +&
            (xi**2*(xi**2 - 2.d0*xi**4 + eta**4*(-2.d0 + xi**2) + eta**2*(3.d0 - 4.d0*xi**2 + 3.d0*xi**4)) +&
               (-eta**2 + (-3.d0 + 4*eta**2 + eta**4)*xi**2 + (4.d0 - 5.d0*eta**2)*xi**4)*xi0**2)*dsin(phi)**2))&
         /(d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
  W_wy=(Buz*xi*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*&
          (xi**2*(eta**4 + xi**2 + eta**2*(-5.d0 + 3.d0*xi**2)) +&
            (eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*xi0**2)*dsin(phi))/(d*(-eta**2 + xi**2)**3)
  W_uz=      (Buz*xi*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*&
          (-xi**4 + xi**2*xi0**2 + eta**4*(-2.d0 + xi**2 + xi0**2) +&
            eta**2*(3.d0*xi**4 + 3.d0*xi0**2 - xi**2*(1.d0 + 5.d0*xi0**2)))*dcos(phi))/(d*(-eta**2 + xi**2)**3)
  W_vz=(Buz*xi*dsqrt((1 - eta**2)/(-1 + xi**2))*&
          (-xi**4 + xi**2*xi0**2 + eta**4*(-2.d0 + xi**2 + xi0**2) +&
            eta**2*(3.d0*xi**4 + 3.d0*xi0**2 - xi**2*(1.d0 + 5.d0*xi0**2)))*dsin(phi))/(d*(-eta**2 + xi**2)**3)
  W_wz=(Buz*eta*(xi**4 - eta**2*xi**2*(-3.d0 + eta**2 + 3.d0*xi**2) -&
            (eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 5.d0*xi**2))*xi0**2))/(d*(eta**2 - xi**2)**3)

  W_ux=-1.d0*W_ux;  W_uy=-1.d0*W_uy;  W_uz=-1.d0*W_uz;
  W_vx=-1.d0*W_vx;  W_vy=-1.d0*W_vy;  W_vz=-1.d0*W_vz;
  W_wx=-1.d0*W_wx;  W_wy=-1.d0*W_wy;  W_wz=-1.d0*W_wz;
end subroutine translation_W_vel_grads


subroutine rot_omega1_vel(xval0,dims,xval,yval,zval,focus,Uomega1_velx,Uomega1_vely,Uomega1_velz)
  ! Velocity DISTURBANCE created by a fixed spheroid in Stokes flow with imposed rotational flow:
  ! U = r.[0 0 0; 0 0 1; 0 -1 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: Uomega1_velx,Uomega1_vely,Uomega1_velz
      real(8) :: xi0,d,Auomega2,Buomega2,acothxi0,Legendreq113xi0,LegendreQ213xi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi=0.5d0*dlog((xi+1.d0)/(xi-1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
      Legendreq113xi0=(-xi0 + (-1.d0 + xi0**2)*acothxi0)/(dSqrt(-1.d0 + xi0)*dSqrt(1.d0 + xi0))
      LegendreQ213xi0=(2.d0 - 3.d0*xi0**2 + 3.d0*xi0*(-1.d0 + xi0**2)*acothxi0)/dSqrt(-1.d0 + xi0**2)
      Auomega2= (d*(-(xi0*Legendreq113xi0) + &
           dSqrt(-1.d0 + xi0**2)*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))/ &
      (LegendreQ213xi0*(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
           xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))
      Buomega2= (d - 2.d0*d*xi0**2)/(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
         xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0)))

      Uomega1_velx= (Auomega2*eta*(-1.d0 + eta**2)*(xi**2 - xi0**2)*dSin(2.d0*phi))/ &
       ((eta**2 - xi**2)*(-1.d0 + xi**2))
      Uomega1_vely= (2.d0*eta*(-1.d0 + xi**2)*(-2.d0*Buomega2*(eta - xi)*(eta + xi) - &
            Auomega2*(xi0**2 + eta**2*(2.d0 - 3.d0*xi0**2) + 3.d0*xi**2*(-1.d0 + xi0**2)) + &
            (eta - xi)*xi*(eta + xi)*(2.d0*Buomega2 - 3.d0*Auomega2*(-1.d0 + xi0**2))* &
             acothxi) - 2.d0*Auomega2*eta*(-1.d0 + eta**2)*(xi - xi0)*(xi + xi0)* &
          dCos(2.d0*phi))/(2.d0*(eta - xi)*(-1.d0 + xi)*(1.d0 + xi)*(eta + xi))
      Uomega1_velz= (dSqrt(-(((-1.d0 + eta**2)*(1.d0 + xi))/(-1.d0 + xi)))* &
         (xi*(2*Auomega2*eta**2 + Buomega2*(eta - xi)*(eta + xi) + &
              Auomega2*(-2.d0 - 3.d0*eta**2 + 3.d0*xi**2)*xi0**2) + &
           (-1.d0 + xi)*(1.d0 + xi)*(-eta + xi)*(eta + xi)*(Buomega2 - 3.d0*Auomega2*xi0**2)* &
            acothxi)*dSin(phi))/((1.d0 + xi)*(-eta**2 + xi**2))

end subroutine rot_omega1_vel

subroutine rot_omega2_vel(xval0,dims,xval,yval,zval,focus,Uomega2_velx,Uomega2_vely,Uomega2_velz)
  ! Velocity DISTURBANCE created by a fixed spheroid in Stokes flow with imposed rotational flow:
  ! U = r.[0 0 -1; 0 0 0; 1 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: Uomega2_velx,Uomega2_vely,Uomega2_velz
      real(8) :: xi0,d,Auomega2,Buomega2,acothxi0,Legendreq113xi0,LegendreQ213xi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi=0.5d0*dlog((xi+1.d0)/(xi-1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
      Legendreq113xi0=(-xi0 + (-1.d0 + xi0**2)*acothxi0)/(dSqrt(-1.d0 + xi0)*dSqrt(1.d0 + xi0))
      LegendreQ213xi0=(2.d0 - 3.d0*xi0**2 + 3.d0*xi0*(-1.d0 + xi0**2)*acothxi0)/dSqrt(-1.d0 + xi0**2)
      Auomega2= (d*(-(xi0*Legendreq113xi0) + &
           dSqrt(-1.d0 + xi0**2)*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))/ &
      (LegendreQ213xi0*(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
           xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))
      Buomega2= (d - 2.d0*d*xi0**2)/(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
         xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0)))

      Uomega2_velx= (2.d0*eta*(-1.d0 + xi**2)*(2.d0*Buomega2*(eta - xi)*(eta + xi) +&
            Auomega2*(xi0**2 + eta**2*(2.d0 - 3.d0*xi0**2) + 3.d0*xi**2*(-1.d0 + xi0**2)) +&
            (eta - xi)*xi*(eta + xi)*(-2.d0*Buomega2 + 3.d0*Auomega2*(-1.d0 + xi0**2))*&
             acothxi) - 2.d0*Auomega2*(-1.d0 + eta)*eta*(1.d0 + eta)*(xi - xi0)*(xi + xi0)*&
          dCos(2.d0*phi))/(2.d0*(eta - xi)*(-1.d0 + xi)*(1.d0 + xi)*(eta + xi))
      Uomega2_vely= -((Auomega2*eta*(-1.d0 + eta**2)*(xi**2 - xi0**2)*dSin(2.d0*phi))/&
         ((eta**2 - xi**2)*(-1.d0 + xi**2)))
      Uomega2_velz= (dSqrt(-(((-1.d0 + eta**2)*(1.d0 + xi))/(-1.d0 + xi)))*&
         (xi*(-2.d0*Auomega2*eta**2 + Buomega2*(-eta**2 + xi**2) +&
              Auomega2*(2.d0 + 3.d0*eta**2 - 3.d0*xi**2)*xi0**2) +&
           (eta**2 - xi**2)*(-1.d0 + xi**2)*(Buomega2 - 3.d0*Auomega2*xi0**2)*&
            acothxi)*dCos(phi))/((1.d0 + xi)*(-eta**2 + xi**2))

end subroutine rot_omega2_vel

subroutine rot_omega3_vel(xval0,dims,xval,yval,zval,focus,Uomega3_velx,Uomega3_vely,Uomega3_velz)
  ! Velocity DISTURBANCE created by a fixed spheroid in Stokes flow with imposed rotational flow:
  ! U = r.[0 1 0; -1 0 0; 0 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: Uomega3_velx,Uomega3_vely,Uomega3_velz
      real(8) :: xi0,d,Buomega3,acothxi0,Legendreq113xi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
      Legendreq113xi0=(-xi0 + (-1.d0 + xi0**2)*acothxi0)/(dSqrt(-1.d0 + xi0)*dSqrt(1.d0 + xi0))
      Buomega3= (2.d0*d*dSqrt(-1.d0 + xi0**2))/Legendreq113xi0

      Uomega3_velx=(Buomega3*dSqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*&
                   (-xi + (-1.d0 + xi**2)*acothxi)*dSin(phi))/2.d0
      Uomega3_vely= (Buomega3*dSqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*&
         (xi + acothxi - xi**2*acothxi)*dCos(phi))/2.d0
      Uomega3_velz=0.d0

end subroutine rot_omega3_vel


subroutine rot_omega1_vel_grads(xval0,dims,xval,yval,zval,focus,&
  Uomega1_ux,Uomega1_uy,Uomega1_uz,Uomega1_vx,Uomega1_vy,Uomega1_vz,Uomega1_wx,Uomega1_wy,Uomega1_wz)
  ! Velocity gradient DISTURBANCE created by a fixed spheroid in Stokes flow with imposed rotational flow:
  ! U = r.[0 0 0; 0 0 1; 0 -1 0] at infinity. BC on the surface is no-slip. 3 is the major axis

  implicit none
  integer,intent(in)::dims
  real(8),intent(in):: xval0,focus
  real(8),dimension(1:dims),intent(in):: xval,yval,zval
  real(8),dimension(1:dims),intent(out):: Uomega1_ux,Uomega1_uy,Uomega1_uz
  real(8),dimension(1:dims),intent(out):: Uomega1_vx,Uomega1_vy,Uomega1_vz
  real(8),dimension(1:dims),intent(out):: Uomega1_wx,Uomega1_wy,Uomega1_wz
  real(8) :: xi0,d,Auomega2,Buomega2,acothxi0,Legendreq113xi0,LegendreQ213xi0
  real(8),dimension(1:dims) :: xi,eta,phi,acothxi
  integer :: ii
  d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
  acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
  acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))

  Legendreq113xi0=(-xi0 + (-1.d0 + xi0**2)*acothxi0)/(dSqrt(-1.d0 + xi0)*dSqrt(1.d0 + xi0))
  LegendreQ213xi0=(2.d0 - 3.d0*xi0**2 + 3.d0*xi0*(-1.d0 + xi0**2)*acothxi0)/dSqrt(-1.d0 + xi0**2)
  Auomega2= (d*(-(xi0*Legendreq113xi0) + &
       dSqrt(-1.d0 + xi0**2)*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))/ &
  (LegendreQ213xi0*(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
       xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))
  Buomega2= (d - 2.d0*d*xi0**2)/(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
     xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0)))


  Uomega1_ux=(Auomega2*eta*(-1.d0 + eta**2)*&
         ((-1.d0 + xi**2)*(-(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))) +&
              (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dsin(phi) -&
           (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
              (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dsin(3.d0*phi)))/&
       (2.d0*d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)**3)))
  Uomega1_uy=(Auomega2*eta*(-1.d0 + eta**2)*&
         ((-1.d0 + xi**2)*(-(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))) +&
              (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dcos(phi) +&
           (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
              (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(3.d0*phi)))/&
       (2.d0*d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)**3)))
  Uomega1_uz=(Auomega2*(-1 + eta**2)*xi*(xi**4 - xi**2*xi0**2 +&
           eta**4*(2 + xi**2 - 3*xi0**2) +&
           eta**2*(-5*xi**4 - 3*xi0**2 + xi**2*(1 + 7*xi0**2)))*dsin(2*phi))/&
       (d*(eta**2 - xi**2)**3*(-1 + xi**2))

  Uomega1_vx=-0.5d0*(eta*dsqrt(1.d0 - eta**2)*((-1.d0 + xi**2)*&
             (-4.d0*Buomega2*(eta**2 - xi**2)**2 +&
               Auomega2*(-5.d0*xi**4 + 3.d0*xi**2*xi0**2 - eta**4*(4.d0 + xi**2 - 3.d0*xi0**2) +&
                  eta**2*(5.d0*xi**4 + xi0**2 + xi**2*(5.d0 - 7.d0*xi0**2))))*dcos(phi) +&
            Auomega2*(-1.d0 + eta**2)*&
             (xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(3.d0*phi)))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
  Uomega1_vy=(eta*dsqrt(1.d0 - eta**2)*(-2.d0*Buomega2*(eta**2 - xi**2)**2*(-1.d0 + xi**2) +&
           Auomega2*(-(xi**2*(-3.d0 + xi**2)*(xi - xi0)*(xi + xi0)) +&
              eta**4*(2.d0 + xi**2 - xi**4 + (-5.d0 + 3.d0*xi**2)*xi0**2) +&
              eta**2*(xi**2*(-1.d0 - 8.d0*xi**2 + 5.d0*xi**4) +&
                 (-1.d0 + 12.d0*xi**2 - 7.d0*xi**4)*xi0**2)) +&
           Auomega2*(-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
              (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(2.d0*phi))*dsin(phi))/&
       (d*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
  Uomega1_vz=((-1.d0 + xi**2)*(2*xi*(-2.d0*Buomega2*(eta**2 - xi**2)**2 +&
               Auomega2*(-eta**6 + xi**2*xi0**2 + 3.d0*xi**4*(-1.d0 + xi0**2) +&
                  eta**4*(-4.d0 + 5.d0*xi**2 + 2.d0*xi0**2) +&
                  3.d0*eta**2*(xi0**2 + xi**2*(1.d0 - 3.d0*xi0**2)))) +&
            2.d0*(eta - xi)**3*(eta + xi)**3*(-2.d0*Buomega2 + 3.d0*Auomega2*(-1.d0 + xi0**2))*&
             acothxi) + 2.d0*Auomega2*(-1.d0 + eta**2)*xi*&
          (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
            eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dcos(2.d0*phi))/&
       (2.d0*d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)

  Uomega1_wx=    ((-1.d0 + eta**2)*xi*(Buomega2*(eta**2 - xi**2)**2 +&
           Auomega2*eta**2*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4) -&
           Auomega2*(3.d0*eta**4 + xi**2 + eta**2*(3.d0 - 7.d0*xi**2))*xi0**2)*dsin(2.d0*phi))/&
       (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
  Uomega1_wy=    -0.5d0*((-1.d0 + xi**2)*(2.d0*xi*(-(eta**4*(Auomega2 + Buomega2 + Auomega2*eta**2)) +&
                eta**2*(2.d0*Buomega2 + Auomega2*(-3.d0 + 5.d0*eta**2))*xi**2 -&
                Buomega2*xi**4 + Auomega2*&
                 (2.d0*eta**4 + xi**2 + 3.d0*xi**4 + eta**2*(3.d0 - 9.d0*xi**2))*xi0**2) -&
             2.d0*(eta**2 - xi**2)**3*(Buomega2 - 3.d0*Auomega2*xi0**2)*acothxi) +&
          2.d0*(-1.d0 + eta**2)*xi*(Buomega2*(eta**2 - xi**2)**2 +&
             Auomega2*eta**2*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4) -&
             Auomega2*(3.d0*eta**4 + xi**2 + eta**2*(3.d0 - 7.d0*xi**2))*xi0**2)*dcos(2.d0*phi))/&
        (d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2))
  Uomega1_wz=    (2.d0*eta*(-1.d0 + eta**2)*(Buomega2*(eta**2 - xi**2)**2 +&
           Auomega2*(2.d0*xi**4 - 3.d0*xi**2*xi0**2 + eta**4*(1.d0 + xi**2 - 3.d0*xi0**2) +&
              eta**2*(xi**2 - 5.d0*xi**4 - xi0**2 + 7.d0*xi**2*xi0**2)))*dsin(phi))/&
       (d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2))))

     do ii=1,dims
       if (dabs(dsin(yval(ii))).lt.1e-8) then
         Uomega1_ux(ii)=0.d0
         Uomega1_uy(ii)=0.d0
         Uomega1_wz(ii)=0.d0
       endif
     enddo

end subroutine rot_omega1_vel_grads


subroutine rot_omega2_vel_grads(xval0,dims,xval,yval,zval,focus,&
  Uomega2_ux,Uomega2_uy,Uomega2_uz,Uomega2_vx,Uomega2_vy,Uomega2_vz,Uomega2_wx,Uomega2_wy,Uomega2_wz)
  ! Velocity gradient DISTURBANCE created by a fixed spheroid in Stokes flow with imposed rotational flow:
  ! U = r.[0 0 -1; 0 0 0; 1 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis

  implicit none
  integer,intent(in)::dims
  real(8),intent(in):: xval0,focus
  real(8),dimension(1:dims),intent(in):: xval,yval,zval
  real(8),dimension(1:dims),intent(out):: Uomega2_ux,Uomega2_uy,Uomega2_uz
  real(8),dimension(1:dims),intent(out):: Uomega2_vx,Uomega2_vy,Uomega2_vz
  real(8),dimension(1:dims),intent(out):: Uomega2_wx,Uomega2_wy,Uomega2_wz
  real(8) :: xi0,d,Auomega2,Buomega2,acothxi0,Legendreq113xi0,LegendreQ213xi0
  real(8),dimension(1:dims) :: xi,eta,phi,acothxi
  integer :: ii
  d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
  acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
  acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))

  Legendreq113xi0=(-xi0 + (-1.d0 + xi0**2)*acothxi0)/(dSqrt(-1.d0 + xi0)*dSqrt(1.d0 + xi0))
  LegendreQ213xi0=(2.d0 - 3.d0*xi0**2 + 3.d0*xi0*(-1.d0 + xi0**2)*acothxi0)/dSqrt(-1.d0 + xi0**2)
  Auomega2= (d*(-(xi0*Legendreq113xi0) + &
       dSqrt(-1.d0 + xi0**2)*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))/ &
  (LegendreQ213xi0*(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
       xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))
  Buomega2= (d - 2.d0*d*xi0**2)/(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
     xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0)))


  Uomega2_ux=(eta*dsqrt(1.d0 - eta**2)*dcos(phi)*&
         (2.d0*Buomega2*(eta**2 - xi**2)**2*(-1.d0 + xi**2) +&
           Auomega2*(xi**2*(-3.d0 + xi**2)*(xi - xi0)*(xi + xi0) +&
              eta**4*(-2.d0 + 5*xi0**2 + xi**2*(-1.d0 + xi**2 - 3.d0*xi0**2)) +&
              eta**2*(xi0**2 + xi**2*(1.d0 + 8.d0*xi**2 - 5.d0*xi**4 + (-12.d0 + 7.d0*xi**2)*xi0**2)))&
             + Auomega2*(-1.d0 + eta**2)*&
            (xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
              (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(2.d0*phi)))/&
       (d*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
  Uomega2_uy=-0.5d0*(eta*dsqrt(1.d0 - eta**2)*((-1.d0 + xi**2)*&
             (4.d0*Buomega2*(eta**2 - xi**2)**2 +&
               Auomega2*(5.d0*xi**4 - 3.d0*xi**2*xi0**2 + eta**4*(4.d0 + xi**2 - 3.d0*xi0**2) -&
                  eta**2*(5.d0*xi**4 + xi0**2 + xi**2*(5.d0 - 7.d0*xi0**2))))*dsin(phi) +&
            Auomega2*(-1.d0 + eta**2)*&
             (xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dsin(3.d0*phi)))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
  Uomega2_uz=-0.5d0*((-1.d0 + xi**2)*(2.d0*xi*(-2.d0*Buomega2*(eta**2 - xi**2)**2 +&
                Auomega2*(-eta**6 + xi**2*xi0**2 + 3.d0*xi**4*(-1.d0 + xi0**2) +&
                   eta**4*(-4.d0 + 5.d0*xi**2 + 2.d0*xi0**2) +&
                   3.d0*eta**2*(xi0**2 + xi**2*(1.d0 - 3.d0*xi0**2)))) +&
             2.d0*(eta - xi)**3*(eta + xi)**3*(-2.d0*Buomega2 + 3.d0*Auomega2*(-1.d0 + xi0**2))*&
              acothxi) - 2.d0*Auomega2*(-1.d0 + eta**2)*xi*&
           (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
             eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dcos(2.d0*phi))/&
        (d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)

  Uomega2_vx=(Auomega2*eta*(-1.d0 + eta**2)*&
         ((-1.d0 + xi**2)*(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2)) -&
              (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dsin(phi) +&
           (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
              (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dsin(3.d0*phi)))/&
       (2.d0*d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)**3)))
  Uomega2_vy=(Auomega2*eta*(-1 + eta**2)*&
         ((-1.d0 + xi**2)*(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2)) -&
              (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dcos(phi) -&
           (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
              (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(3.d0*phi)))/&
       (2.d0*d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)**3)))
  Uomega2_vz=(Auomega2*(-1.d0 + eta**2)*xi*(xi**4 - xi**2*xi0**2 +&
           eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
           eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dsin(2.d0*phi))/&
       (d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)

  Uomega2_wx=-0.5d0*((-1.d0 + xi**2)*(2.d0*xi*(Buomega2*(eta**2 - xi**2)**2 +&
                Auomega2*eta**2*(eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 5.d0*xi**2)) -&
                Auomega2*(2.d0*eta**4 + xi**2 + 3.d0*xi**4 + eta**2*(3.d0 - 9.d0*xi**2))*xi0**2) +&
             2.d0*(eta**2 - xi**2)**3*(Buomega2 - 3.d0*Auomega2*xi0**2)*acothxi) +&
          2.d0*(-1.d0 + eta**2)*xi*(Buomega2*(eta**2 - xi**2)**2 +&
             Auomega2*eta**2*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4) -&
             Auomega2*(3.d0*eta**4 + xi**2 + eta**2*(3.d0 - 7.d0*xi**2))*xi0**2)*dcos(2.d0*phi))/&
        (d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2))
  Uomega2_wy=-(((-1.d0 + eta**2)*xi*(Buomega2*(eta**2 - xi**2)**2 +&
             Auomega2*eta**2*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4) -&
             Auomega2*(3.d0*eta**4 + xi**2 + eta**2*(3.d0 - 7.d0*xi**2))*xi0**2)*dsin(2.d0*phi))/&
         (d*(eta**2 - xi**2)**3*(-1 + xi**2)))
  Uomega2_wz=(-2.d0*eta*(-1.d0 + eta**2)*(Buomega2*(eta**2 - xi**2)**2 +&
           Auomega2*(2.d0*xi**4 - 3.d0*xi**2*xi0**2 + eta**4*(1.d0 + xi**2 - 3.d0*xi0**2) +&
              eta**2*(xi**2 - 5.d0*xi**4 - xi0**2 + 7.d0*xi**2*xi0**2)))*dcos(phi))/&
       (d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2))))

     do ii=1,dims
       if (dabs(dsin(yval(ii))).lt.1e-8) then
         Uomega2_vx(ii)=0.d0
         Uomega2_vy(ii)=0.d0
         Uomega2_wz(ii)=0.d0
       endif
     enddo

end subroutine rot_omega2_vel_grads


subroutine rot_omega3_vel_grads(xval0,dims,xval,yval,zval,focus,&
  Uomega3_ux,Uomega3_uy,Uomega3_uz,Uomega3_vx,Uomega3_vy,Uomega3_vz,Uomega3_wx,Uomega3_wy,Uomega3_wz)
  ! Velocity gradient DISTURBANCE created by a fixed spheroid in Stokes flow with imposed rotational flow:
  ! U = r.[0 1 0; -1 0 0; 0 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis

  implicit none
  integer,intent(in)::dims
  real(8),intent(in):: xval0,focus
  real(8),dimension(1:dims),intent(in):: xval,yval,zval
  real(8),dimension(1:dims),intent(out):: Uomega3_ux,Uomega3_uy,Uomega3_uz
  real(8),dimension(1:dims),intent(out):: Uomega3_vx,Uomega3_vy,Uomega3_vz
  real(8),dimension(1:dims),intent(out):: Uomega3_wx,Uomega3_wy,Uomega3_wz
  real(8) :: xi0,d,Buomega3,acothxi0,Legendreq113xi0
  real(8),dimension(1:dims) :: xi,eta,phi,acothxi
  integer :: ii
  d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)

  acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
  acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
  Legendreq113xi0=(-xi0 + (-1.d0 + xi0**2)*acothxi0)/(dSqrt(-1.d0 + xi0)*dSqrt(1.d0 + xi0))
  Buomega3= (2.d0*d*dSqrt(-1.d0 + xi0**2))/Legendreq113xi0

  Uomega3_ux=(Buomega3*(-1.d0 + eta**2)*xi*dcos(phi)*dsin(phi))/(d*(eta**2 - xi**2)*(-1.d0 + xi**2))
  Uomega3_uy=(2*Buomega3*(-1.d0 + xi**2)*(xi + (eta - xi)*(eta + xi)*acothxi) -&
         2.d0*Buomega3*(-1.d0 + eta**2)*xi*dcos(2*phi))/&
       (4.d0*d*(eta - xi)*(eta + xi)*(-1.d0 + xi**2))
  Uomega3_uz=(Buomega3*eta*(-1.d0 + eta**2)*dsin(phi))/&
       (d*(eta**2 - xi**2)*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2))))

  Uomega3_vx=(Buomega3*(-1.d0 + xi**2)*(-xi + (-eta + xi)*(eta + xi)*acothxi) -&
         Buomega3*(-1.d0 + eta**2)*xi*dcos(2*phi))/&
       (2.d0*d*(eta - xi)*(eta + xi)*(-1.d0 + xi**2))
  Uomega3_vy=(Buomega3*(-1.d0 + eta**2)*xi*dcos(phi)*dsin(phi))/(d*(-1.d0 + xi**2)*(-eta**2 + xi**2))
  Uomega3_vz=(Buomega3*eta*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*dcos(phi))/(d*eta**2 - d*xi**2)

  Uomega3_wx=0.d0
  Uomega3_wy=0.d0
  Uomega3_wz=0.d0

  do ii=1,dims
    if (dabs(dsin(yval(ii))).lt.1e-8) then
      Uomega3_uz(ii)=0.d0
    endif
  enddo

end subroutine rot_omega3_vel_grads



subroutine strain_1_vel(xval0,dims,xval,yval,zval,focus,strain1_velx,strain1_vely,strain1_velz)
  ! Velocity DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[-0.5 0 0; 0 -0.5 0; 0 0 1.0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain1_velx,strain1_vely,strain1_velz
      real(8) :: xi0,d,AuStrain1,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain1=-(d/(3.d0*xi0 + acothxi0 - 3.d0*xi0**2*acothxi0))

      strain1_velx=(AuStrain1*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*&
          (3.d0*eta**2*xi - xi**3 + xi*(-2.d0 - 3.d0*eta**2 + 3.d0*xi**2)*xi0**2 +&
            (eta - xi)*(eta + xi)*(-1.d0 + xi**2)*(-1.d0 + 3.d0*xi0**2)*acothxi)*dcos(phi))/&
        (2.d0*(eta - xi)*(eta + xi))
      strain1_vely=(AuStrain1*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*&
          (3.d0*eta**2*xi - xi**3 + xi*(-2.d0 - 3.d0*eta**2 + 3.d0*xi**2)*xi0**2 +&
            (eta - xi)*(eta + xi)*(-1.d0 + xi**2)*(-1.d0 + 3.d0*xi0**2)*acothxi)*dsin(phi))/&
        (2.d0*(eta - xi)*(eta + xi))
      strain1_velz=(AuStrain1*eta*(xi**2 + (-1.d0 + 3.d0*eta**2 - 3.d0*xi**2)*xi0**2 +&
            xi*(-eta + xi)*(eta + xi)*(-1.d0 + 3.d0*xi0**2)*acothxi))/&
        ((eta - xi)*(eta + xi))

end subroutine strain_1_vel


subroutine strain_2_vel(xval0,dims,xval,yval,zval,focus,strain2_velx,strain2_vely,strain2_velz)
  ! Velocity DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[1 0 0; 0 -1 0; 0 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain2_velx,strain2_vely,strain2_velz
      real(8) :: xi0,d,AuStrain2,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain2=(d*(-1.d0 + xi0**2))/(5.d0*xi0 - 3.d0*xi0**3 + 3.d0*(-1.d0 + xi0**2)**2*acothxi0)

      strain2_velx=-0.5d0*(AuStrain2*dsqrt(1.d0 - eta**2)*dcos(phi)*&
           ((eta - xi)*(eta + xi)*(-1.d0 + xi0**2)*&
              (2.d0*xi*(-5.d0 + 3.d0*xi**2) - 6.d0*(-1.d0 + xi**2)**2*acothxi) -&
             8.d0*(-1.d0 + eta**2)*xi*(xi - xi0)*(xi + xi0)*dcos(2*phi)))/&
         ((-1.d0 + xi**2)**1.5*(-eta**2 + xi**2))
      strain2_vely=(AuStrain2*dsqrt(1.d0 - eta**2)*&
          ((eta - xi)*(eta + xi)*(-1.d0 + xi0**2)*&
             (2.d0*xi*(-5.d0 + 3*xi**2) - 6.d0*(-1.d0 + xi**2)**2*acothxi) +&
            8.d0*(-1.d0 + eta**2)*xi*(xi - xi0)*(xi + xi0)*dcos(2.d0*phi))*dsin(phi))/&
        (2.d0*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2))
      strain2_velz=(-4.d0*AuStrain2*eta*(-1.d0 + eta**2)*(xi**2 - xi0**2)*dcos(2.d0*phi))/&
        ((eta**2 - xi**2)*(-1.d0 + xi**2))

end subroutine strain_2_vel


subroutine strain_3_vel(xval0,dims,xval,yval,zval,focus,strain3_velx,strain3_vely,strain3_velz)
  ! Velocity DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[0 1 0; 1 0 0; 0 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain3_velx,strain3_vely,strain3_velz
      real(8) :: xi0,d,AuStrain2,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain2=(d*(-1.d0 + xi0**2))/(5.d0*xi0 - 3.d0*xi0**3 + 3.d0*(-1.d0 + xi0**2)**2*acothxi0)

      strain3_velx=(AuStrain2*dsqrt(1.d0 - eta**2)*&
          (16.d0*(-1.d0 + eta**2)*xi*(-1.d0 + xi**2)*dcos(phi)**2 +&
            (-1.d0 + xi0**2)*(6.d0*(eta - xi)*(eta + xi)*(-1.d0 + xi**2)**2*acothxi +&
               2.d0*xi*(4.d0 + eta**2 - (5.d0 + 3.d0*eta**2)*xi**2 + 3.d0*xi**4 -&
                  4.d0*(-1.d0 + eta**2)*dcos(2.d0*phi))))*dsin(phi))/&
        (2.d0*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2))
      strain3_vely=(AuStrain2*dsqrt(1.d0 - eta**2)*dcos(phi)*&
          (3.d0*(eta - xi)*(eta + xi)*(-1.d0 + xi**2)**2*(-1.d0 + xi0**2)*acothxi +&
            xi*(-5.d0*eta**2 + xi**2 + 7.d0*eta**2*xi**2 - 3.d0*xi**4 +&
               (4.d0 + eta**2 - (5.d0 + 3.d0*eta**2)*xi**2 + 3.d0*xi**4)*xi0**2 -&
               4.d0*(-1.d0 + eta**2)*(xi - xi0)*(xi + xi0)*dcos(2.d0*phi))))/&
        ((-1.d0 + xi**2)**1.5*(-eta**2 + xi**2))
      strain3_velz=(-4.d0*AuStrain2*eta*(-1.d0 + eta**2)*(xi**2 - xi0**2)*dsin(2.d0*phi))/&
        ((eta**2 - xi**2)*(-1.d0 + xi**2))

end subroutine strain_3_vel


subroutine strain_4_vel(xval0,dims,xval,yval,zval,focus,strain4_velx,strain4_vely,strain4_velz)
  ! Velocity DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[0 0 1; 0 0 0; 1 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain4_velx,strain4_vely,strain4_velz
      real(8) :: xi0,d,AuStrain4,BuStrain4,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain4= (d*(2.d0 - xi0**2 + xi0*(-1.d0+ xi0**2)*acothxi0))/&
       ((2.d0 - 3.d0*xi0**2 + 3*xi0*(-1.d0 + xi0**2)*acothxi0)*&
         (-xi0 + (1.d0 + xi0**2)*acothxi0))
      BuStrain4=d/(xi0 - acothxi0 - xi0**2*acothxi0)

      strain4_velx=(eta*((-1.d0 + xi**2)*(-2.d0*BuStrain4*(eta - xi)*(eta + xi) -&
               AuStrain4*(xi0**2 + eta**2*(2.d0 - 3.d0*xi0**2) + 3.d0*xi**2*(-1.d0 + xi0**2)) +&
               (eta - xi)*xi*(eta + xi)*(2.d0*BuStrain4 - 3.d0*AuStrain4*(-1.d0 + xi0**2))*&
                acothxi) + AuStrain4*(-1.d0 + eta**2)*(xi - xi0)*(xi + xi0)*dcos(2.d0*phi))&
          )/((eta - xi)*(-1.d0 + xi)*(1.d0 + xi)*(eta + xi))
      strain4_vely=(AuStrain4*eta*(-1.d0 + eta**2)*(xi**2 - xi0**2)*dsin(2.d0*phi))/&
        ((eta**2 - xi**2)*(-1.d0 + xi**2))
      strain4_velz=(dsqrt(-(((-1.d0 + eta**2)*(1.d0 + xi))/(-1.d0 + xi)))*&
          (xi*(2*AuStrain4*eta**2 + BuStrain4*(eta - xi)*(eta + xi) +&
               AuStrain4*(-2.d0 - 3.d0*eta**2 + 3.d0*xi**2)*xi0**2) +&
            (-1.d0 + xi)*(1.d0 + xi)*(-eta + xi)*(eta + xi)*(BuStrain4 - 3.d0*AuStrain4*xi0**2)*&
             acothxi)*dcos(phi))/((1.d0 + xi)*(-eta**2 + xi**2))

end subroutine strain_4_vel


subroutine strain_5_vel(xval0,dims,xval,yval,zval,focus,strain5_velx,strain5_vely,strain5_velz)
  ! Velocity DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[0 0 0; 0 0 1; 0 1 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain5_velx,strain5_vely,strain5_velz
      real(8) :: xi0,d,AuStrain4,BuStrain4,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain4= (d*(2.d0 - xi0**2 + xi0*(-1.d0+ xi0**2)*acothxi0))/&
       ((2.d0 - 3.d0*xi0**2 + 3*xi0*(-1.d0 + xi0**2)*acothxi0)*&
         (-xi0 + (1.d0 + xi0**2)*acothxi0))
      BuStrain4=d/(xi0 - acothxi0 - xi0**2*acothxi0)

      strain5_velx=(AuStrain4*eta*(-1.d0 + eta**2)*(xi**2 - xi0**2)*dsin(2.d0*phi))/&
        ((eta**2 - xi**2)*(-1.d0 + xi**2))
      strain5_vely=(2.d0*eta*(-1.d0 + xi**2)*(-2.d0*BuStrain4*(eta - xi)*(eta + xi) -&
             AuStrain4*(xi0**2 + eta**2*(2.d0 - 3.d0*xi0**2) + 3.d0*xi**2*(-1.d0 + xi0**2)) +&
             (eta - xi)*xi*(eta + xi)*(2.d0*BuStrain4 - 3.d0*AuStrain4*(-1.d0 + xi0**2))*&
              acothxi) - 2.d0*AuStrain4*eta*(-1.d0 + eta**2)*(xi - xi0)*(xi + xi0)*&
           dcos(2*phi))/(2.d0*(eta - xi)*(-1.d0 + xi)*(1.d0 + xi)*(eta + xi))
      strain5_velz=(dsqrt(-(((-1.d0 + eta**2)*(1.d0 + xi))/(-1.d0 + xi)))*&
          (xi*(2.d0*AuStrain4*eta**2 + BuStrain4*(eta - xi)*(eta + xi) +&
               AuStrain4*(-2.d0 - 3.d0*eta**2 + 3.d0*xi**2)*xi0**2) +&
            (-1.d0 + xi)*(1.d0 + xi)*(-eta + xi)*(eta + xi)*(BuStrain4 - 3.d0*AuStrain4*xi0**2)*&
             acothxi)*dsin(phi))/((1.d0 + xi)*(-eta**2 + xi**2))

end subroutine strain_5_vel


subroutine strain_1_vel_grads(xval0,dims,xval,yval,zval,focus,&
  strain1_ux,strain1_uy,strain1_uz,strain1_vx,strain1_vy,strain1_vz,strain1_wx,strain1_wy,strain1_wz)
  ! Velocity gradient DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[-0.5 0 0; 0 -0.5 0; 0 0 1.0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain1_ux,strain1_uy,strain1_uz
      real(8),dimension(1:dims),intent(out):: strain1_vx,strain1_vy,strain1_vz
      real(8),dimension(1:dims),intent(out):: strain1_wx,strain1_wy,strain1_wz
      real(8) :: xi0,d,AuStrain1,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      integer :: ii
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain1=-(d/(3.d0*xi0 + acothxi0 - 3.d0*xi0**2*acothxi0))

      strain1_ux=-0.25d0*(AuStrain1*((-1.d0 + xi**2)*&
              (2.d0*xi*(2.d0*eta**4 + eta**6 + eta**2*xi**2 - 5.d0*eta**4*xi**2 + xi**4 -&
                   (2.d0*eta**4 + xi**2 + 3.d0*xi**4 + eta**2*(3.d0 - 9.d0*xi**2))*xi0**2) -&
                2.d0*(eta**2 - xi**2)**3*(-1.d0 + 3.d0*xi0**2)*acothxi) +&
             2.d0*(-1.d0 + eta**2)*xi*(xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
                eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dcos(2.d0*phi)))/&
         (d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2))
      strain1_uy=-0.5d0*(AuStrain1*(-1.d0 + eta**2)*xi*&
           (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
             eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dsin(2.d0*phi))/&
         (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain1_uz=-((AuStrain1*eta*(-1.d0 + eta**2)*&
            (3.d0*xi**2*(xi - xi0)*(xi + xi0) + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) -&
              eta**2*(5.d0*xi**4 + xi0**2 + xi**2*(1.d0 - 7.d0*xi0**2)))*dcos(phi))/&
          (d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))))
      strain1_vx=-0.5d0*(AuStrain1*(-1.d0 + eta**2)*xi*&
           (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
             eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dsin(2.d0*phi))/&
         (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain1_vy=-0.25d0*(AuStrain1*((-1.d0 + xi**2)*&
              (2.d0*xi*(2.d0*eta**4 + eta**6 + eta**2*xi**2 - 5.d0*eta**4*xi**2 + xi**4 -&
                   (2.d0*eta**4 + xi**2 + 3.d0*xi**4 + eta**2*(3.d0 - 9.d0*xi**2))*xi0**2) -&
                2.d0*(eta**2 - xi**2)**3*(-1.d0 + 3.d0*xi0**2)*acothxi) -&
             2.d0*(-1.d0 + eta**2)*xi*(xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
                eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dcos(2.d0*phi)))/&
         (d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2))
      strain1_vz=-((AuStrain1*eta*(-1 + eta**2)*&
            (3.d0*xi**2*(xi - xi0)*(xi + xi0) + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) -&
              eta**2*(5.d0*xi**4 + xi0**2 + xi**2*(1.d0 - 7.d0*xi0**2)))*dsin(phi))/&
          (d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))))
      strain1_wx=(AuStrain1*eta*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*&
          (xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2)) -&
            (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dcos(phi))/&
        (d*(eta**2 - xi**2)**3)
      strain1_wy=(AuStrain1*eta*dsqrt((1.d0 - eta**2)/(-1.d0 + xi**2))*&
          (xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2)) -&
            (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dsin(phi))/&
        (d*(eta**2 - xi**2)**3)
      strain1_wz=(AuStrain1*((2.d0*xi*(2.d0*eta**4 + eta**6 + eta**2*xi**2 - 5.d0*eta**4*xi**2 + xi**4 -&
                 (2.d0*eta**4 + xi**2 + 3.d0*xi**4 + eta**2*(3.d0 - 9.d0*xi**2))*xi0**2))/&
             (eta**2 - xi**2)**3 + (2.d0 - 6.d0*xi0**2)*acothxi))/(2.d0*d)

 do ii=1,dims
   if (dabs(dsin(yval(ii))).lt.1e-8) then
     strain1_uz(ii)=0.d0
     strain1_vz(ii)=0.d0
   endif
 enddo

end subroutine strain_1_vel_grads


subroutine strain_2_vel_grads(xval0,dims,xval,yval,zval,focus,&
  strain2_ux,strain2_uy,strain2_uz,strain2_vx,strain2_vy,strain2_vz,strain2_wx,strain2_wy,strain2_wz)
  ! Velocity gradient DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[1 0 0; 0 -1 0; 0 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain2_ux,strain2_uy,strain2_uz
      real(8),dimension(1:dims),intent(out):: strain2_vx,strain2_vy,strain2_vz
      real(8),dimension(1:dims),intent(out):: strain2_wx,strain2_wy,strain2_wz
      real(8) :: xi0,d,AuStrain2,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      integer :: ii
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain2=(d*(-1.d0 + xi0**2))/(5.d0*xi0 - 3.d0*xi0**3 + 3.d0*(-1.d0 + xi0**2)**2*acothxi0)

      strain2_ux=(AuStrain2*(-((-1.d0 + xi**2)**2*&
               (2.d0*xi*(-eta**6 + xi**2*xi0**2 + 3.d0*xi**4*(-1.d0 + xi0**2) +&
                    eta**4*(-4.d0 + 5.d0*xi**2 + 2.d0*xi0**2) +&
                    3.d0*eta**2*(xi0**2 + xi**2*(1.d0 - 3.d0*xi0**2))) +&
                 6.d0*(eta**2 - xi**2)**3*(-1.d0 + xi0**2)*acothxi)) +&
            4.d0*(-1.d0 + eta**2)*xi*(-1.d0 + xi**2)*&
             (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
               eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dcos(2.d0*phi) +&
            2.d0*(-1.d0 + eta**2)**2*xi*(eta**2*(xi**2*(5.d0 + xi**2) - 3.d0*(1.d0 + xi**2)*xi0**2) -&
               xi**2*(5.d0*xi**4 + xi0**2 + xi**2*(1.d0 - 7.d0*xi0**2)))*dcos(4.d0*phi)))/&
        (2.d0*d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2)**2)
      strain2_uy=(-2.d0*AuStrain2*(-1.d0 + eta**2)*xi*&
          (2.d0*(eta**2 - xi**2)**2*(-1.d0 + xi**2) +&
            (-1.d0 + eta**2)*(5.d0*eta**2*xi**2 + (-1.d0 + eta**2)*xi**4 - 5.d0*xi**6 -&
               (xi**2 - 7.d0*xi**4 + 3.d0*eta**2*(1.d0 + xi**2))*xi0**2)*dcos(2.d0*phi))*dsin(2.d0*phi))/&
        (d*(-1.d0 + xi**2)**2*(-eta**2 + xi**2)**3)
      strain2_uz=(-4.d0*AuStrain2*eta*(-1.d0 + eta**2)**2*dcos(phi)*&
          (2.d0*(eta**2 - xi**2)**2*(-1.d0 + xi0**2) +&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(2.d0*phi)))/&
        (d*(eta - xi)**3*(eta + xi)**3*(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))**1.5)
      strain2_vx=(-2.d0*AuStrain2*(-1.d0 + eta**2)*xi*&
          (-2.d0*(eta**2 - xi**2)**2*(-1.d0 + xi**2) +&
            (-1.d0 + eta**2)*(5*eta**2*xi**2 + (-1.d0 + eta**2)*xi**4 - 5.d0*xi**6 -&
               (xi**2 - 7.d0*xi**4 + 3.d0*eta**2*(1.d0 + xi**2))*xi0**2)*dcos(2.d0*phi))*dsin(2.d0*phi))/&
        (d*(-1.d0 + xi**2)**2*(-eta**2 + xi**2)**3)
      strain2_vy=-0.5d0*(AuStrain2*(-((-1.d0 + xi**2)**2*&
                (2.d0*xi*(-eta**6 + xi**2*xi0**2 + 3.d0*xi**4*(-1.d0 + xi0**2) +&
                     eta**4*(-4.d0 + 5.d0*xi**2 + 2.d0*xi0**2) +&
                     3.d0*eta**2*(xi0**2 + xi**2*(1.d0 - 3.d0*xi0**2))) +&
                  6.d0*(eta**2 - xi**2)**3*(-1.d0 + xi0**2)*acothxi)) -&
             4.d0*(-1.d0 + eta**2)*xi*(-1.d0 + xi**2)*&
              (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
                eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dcos(2.d0*phi) +&
             2.d0*(-1.d0 + eta**2)**2*xi*(eta**2*(xi**2*(5.d0 + xi**2) - 3.d0*(1.d0 + xi**2)*xi0**2) -&
                xi**2*(5.d0*xi**4 + xi0**2 + xi**2*(1.d0 - 7.d0*xi0**2)))*dcos(4.d0*phi)))/&
         (d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2)**2)
      strain2_vz=(-4.d0*AuStrain2*eta*(-1.d0 + eta**2)**2*&
          (-2.d0*(eta**2 - xi**2)**2*(-1.d0 + xi0**2) +&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(2.d0*phi))*dsin(phi))/&
        (d*(eta - xi)**3*(eta + xi)**3*(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))**1.5)
      strain2_wx=(-4*AuStrain2*eta*(-1.d0 + eta**2)**2*dcos(phi)*&
          (-2.d0*(eta - xi)**2*(eta + xi)**2*(xi - xi0)*(xi + xi0) +&
            (-1.d0 + eta**2)*(xi**4 - 5*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(2.d0*phi)))/&
        (d*(eta - xi)**3*(eta + xi)**3*(-((-1.d0+ eta**2)*(-1.d0 + xi**2)))**1.5)
      strain2_wy=(-4*AuStrain2*eta*(-1.d0 + eta**2)**2*&
          (2.d0*(eta - xi)**2*(eta + xi)**2*(xi - xi0)*(xi + xi0) +&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(2.d0*phi))*dsin(phi))/&
        (d*(eta - xi)**3*(eta + xi)**3*(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))**1.5)
      strain2_wz=(4.d0*AuStrain2*(-1.d0 + eta**2)*xi*&
          (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
            eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dcos(2.d0*phi))/&
        (d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)

        do ii=1,dims
          if (dabs(dsin(yval(ii))).lt.1e-8) then
            strain2_uz(ii)=0.d0
            strain2_vz(ii)=0.d0
            strain2_wx(ii)=0.d0
            strain2_wy(ii)=0.d0
          endif
        enddo

end subroutine strain_2_vel_grads


subroutine strain_3_vel_grads(xval0,dims,xval,yval,zval,focus,&
  strain3_ux,strain3_uy,strain3_uz,strain3_vx,strain3_vy,strain3_vz,strain3_wx,strain3_wy,strain3_wz)
  ! Velocity gradient DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[0 1 0; 1 0 0; 0 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain3_ux,strain3_uy,strain3_uz
      real(8),dimension(1:dims),intent(out):: strain3_vx,strain3_vy,strain3_vz
      real(8),dimension(1:dims),intent(out):: strain3_wx,strain3_wy,strain3_wz
      real(8) :: xi0,d,AuStrain2,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain2=(d*(-1.d0 + xi0**2))/(5.d0*xi0 - 3.d0*xi0**3 + 3.d0*(-1.d0 + xi0**2)**2*acothxi0)

      strain3_ux=(AuStrain2*(-1.d0 + eta**2)*(2.d0*xi*(-1.d0 + xi**2)*&
             (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
               eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dsin(2.d0*phi) +&
            (-1.d0 + eta**2)*xi*(5.d0*eta**2*xi**2 + (-1.d0 + eta**2)*xi**4 - 5.d0*xi**6 -&
               (xi**2 - 7.d0*xi**4 + 3.d0*eta**2*(1.d0 + xi**2))*xi0**2)*dsin(4.d0*phi)))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**2)
      strain3_uy=-0.5d0*(AuStrain2*((-1.d0 + xi**2)**2*&
              (2.d0*xi*(-eta**6 + xi**2*xi0**2 + 3.d0*xi**4*(-1.d0 + xi0**2) +&
                   eta**4*(-4.d0 + 5.d0*xi**2 + 2.d0*xi0**2) +&
                   3.d0*eta**2*(xi0**2 + xi**2*(1.d0 - 3.d0*xi0**2))) +&
                6.d0*(eta**2 - xi**2)**3*(-1.d0 + xi0**2)*acothxi) +&
             8.d0*(-1.d0 + eta**2)*xi*(eta**2 - xi**2)**2*(-1.d0 + xi**2)*dcos(2.d0*phi) +&
             2.d0*(-1.d0 + eta**2)**2*xi*(eta**2*(xi**2*(5.d0 + xi**2) - 3.d0*(1.d0 + xi**2)*xi0**2) -&
                xi**2*(5.d0*xi**4 + xi0**2 + xi**2*(1.d0 - 7.d0*xi0**2)))*dcos(4.d0*phi)))/&
         (d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2)**2)
      strain3_uz=(-2.d0*AuStrain2*eta*dsqrt(1.d0 - eta**2)*&
          ((-1.d0 + xi**2)*(5.d0*xi**4 - 3.d0*xi**2*xi0**2 + eta**4*(4.d0 + xi**2 - 3.d0*xi0**2) -&
               eta**2*(5.d0*xi**4 + xi0**2 + xi**2*(5.d0 - 7.d0*xi0**2)))*dsin(phi) +&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0+ eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dsin(3.d0*phi)))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
      strain3_vx=-0.5d0*(AuStrain2*((-1.d0 + xi**2)**2*&
              (2.d0*xi*(-eta**6 + xi**2*xi0**2 + 3.d0*xi**4*(-1.d0 + xi0**2) +&
                   eta**4*(-4.d0 + 5.d0*xi**2 + 2.d0*xi0**2) +&
                   3.d0*eta**2*(xi0**2 + xi**2*(1.d0 - 3.d0*xi0**2))) +&
                6.d0*(eta**2 - xi**2)**3*(-1.d0 + xi0**2)*acothxi) -&
             8.d0*(-1.d0 + eta**2)*xi*(eta**2 - xi**2)**2*(-1.d0 + xi**2)*dcos(2.d0*phi) +&
             2.d0*(-1.d0 + eta**2)**2*xi*(eta**2*(xi**2*(5.d0 + xi**2) - 3.d0*(1.d0 + xi**2)*xi0**2) -&
                xi**2*(5.d0*xi**4 + xi0**2 + xi**2*(1.d0 - 7.d0*xi0**2)))*dcos(4.d0*phi)))/&
         (d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2)**2)
      strain3_vy=(AuStrain2*(-1.d0 + eta**2)*(2*xi*(-1.d0 + xi**2)*&
             (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
               eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dsin(2.d0*phi) -&
            (-1.d0 + eta**2)*xi*(5.d0*eta**2*xi**2 + (-1.d0 + eta**2)*xi**4 - 5.d0*xi**6 -&
               (xi**2 - 7.d0*xi**4 + 3.d0*eta**2*(1.d0 + xi**2))*xi0**2)*dsin(4.d0*phi)))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**2)
      strain3_vz=(-2.d0*AuStrain2*eta*dsqrt(1.d0 - eta**2)*&
          ((-1.d0 + xi**2)*(5.d0*xi**4 - 3.d0*xi**2*xi0**2 + eta**4*(4.d0 + xi**2 - 3.d0*xi0**2) -&
               eta**2*(5.d0*xi**4 + xi0**2 + xi**2*(5.d0 - 7*xi0**2)))*dcos(phi) -&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(3.d0*phi)))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
      strain3_wx=(-2*AuStrain2*eta*dsqrt(1.d0 - eta**2)*&
          ((-1.d0 + xi**2)*(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2)) -&
               (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dsin(phi) +&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dsin(3.d0*phi)))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
      strain3_wy=(-2.d0*AuStrain2*eta*dsqrt(1.d0 - eta**2)*&
          ((-1.d0 + xi**2)*(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2)) -&
               (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dcos(phi) -&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(3.d0*phi)))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
      strain3_wz=(4.d0*AuStrain2*(-1.d0 + eta**2)*xi*&
          (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
            eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dsin(2.d0*phi))/&
        (d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)

end subroutine strain_3_vel_grads


subroutine strain_4_vel_grads(xval0,dims,xval,yval,zval,focus,&
  strain4_ux,strain4_uy,strain4_uz,strain4_vx,strain4_vy,strain4_vz,strain4_wx,strain4_wy,strain4_wz)
  ! Velocity gradient DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[0 0 1; 0 0 0; 1 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain4_ux,strain4_uy,strain4_uz
      real(8),dimension(1:dims),intent(out):: strain4_vx,strain4_vy,strain4_vz
      real(8),dimension(1:dims),intent(out):: strain4_wx,strain4_wy,strain4_wz
      real(8) :: xi0,d,AuStrain4,BuStrain4,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      integer :: ii
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain4= (d*(2.d0 - xi0**2 + xi0*(-1.d0+ xi0**2)*acothxi0))/&
       ((2.d0 - 3.d0*xi0**2 + 3*xi0*(-1.d0 + xi0**2)*acothxi0)*&
         (-xi0 + (1.d0 + xi0**2)*acothxi0))
      BuStrain4=d/(xi0 - acothxi0 - xi0**2*acothxi0)

      strain4_ux=-((eta*dsqrt(1.d0 - eta**2)*dcos(phi)*&
            (2*BuStrain4*(eta**2 - xi**2)**2*(-1.d0 + xi**2) +&
              AuStrain4*(xi**2*(-3.d0 + xi**2)*(xi - xi0)*(xi + xi0) +&
                 eta**4*(-2.d0 + 5.d0*xi0**2 + xi**2*(-1.d0 + xi**2 - 3.d0*xi0**2)) +&
                 eta**2*(xi0**2 + xi**2*&
                     (1.d0 + 8.d0*xi**2 - 5.d0*xi**4 + (-12.d0 + 7.d0*xi**2)*xi0**2))) +&
              AuStrain4*(-1.d0 + eta**2)*&
               (xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
                 (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(2.d0*phi)))/&
          (d*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3))
      strain4_uy=-0.5d0*(eta*dsqrt(1.d0 - eta**2)*((-1.d0 + xi**2)*&
              (-4.d0*BuStrain4*(eta**2 - xi**2)**2 +&
                AuStrain4*(-5.d0*xi**4 + 3.d0*xi**2*xi0**2 - eta**4*(4.d0 + xi**2 - 3.d0*xi0**2) +&
                   eta**2*(5.d0*xi**4 + xi0**2 + xi**2*(5.d0 - 7.d0*xi0**2))))*dsin(phi) -&
             AuStrain4*(-1.d0 + eta**2)*&
              (xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
                (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dsin(3.d0*phi)))/&
         (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
      strain4_uz=((-1.d0 + xi**2)*(2.d0*xi*(-2.d0*BuStrain4*(eta**2 - xi**2)**2 +&
                AuStrain4*(-eta**6 + xi**2*xi0**2 + 3.d0*xi**4*(-1.d0 + xi0**2) +&
                   eta**4*(-4.d0 + 5.d0*xi**2 + 2.d0*xi0**2) +&
                   3.d0*eta**2*(xi0**2 + xi**2*(1.d0 - 3.d0*xi0**2)))) +&
             2.d0*(eta - xi)**3*(eta + xi)**3*(-2.d0*BuStrain4 + 3.d0*AuStrain4*(-1.d0 + xi0**2))*&
              acothxi) - 2.d0*AuStrain4*(-1.d0 + eta**2)*xi*&
           (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
             eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dcos(2.d0*phi))/&
        (2.d0*d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)
      strain4_vx=(AuStrain4*eta*(-1.d0 + eta**2)*&
          ((-1.d0 + xi**2)*(-(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))) +&
               (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dsin(phi) -&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dsin(3.d0*phi)))/&
        (2.d0*d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)**3)))
      strain4_vy=(AuStrain4*eta*(-1.d0 + eta**2)*&
          ((-1.d0 + xi**2)*(-(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))) +&
               (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dcos(phi) +&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(3.d0*phi)))/&
        (2.d0*d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)**3)))
      strain4_vz=(AuStrain4*(-1.d0 + eta**2)*xi*&
          (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
            eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dsin(2.d0*phi))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain4_wx=((-1.d0 + xi**2)*(2.d0*xi*(BuStrain4*(eta**2 - xi**2)**2 +&
                AuStrain4*eta**2*(eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 5.d0*xi**2)) -&
                AuStrain4*(2.d0*eta**4 + xi**2 + 3.d0*xi**4 + eta**2*(3.d0 - 9.d0*xi**2))*xi0**2) +&
             2.d0*(eta**2 - xi**2)**3*(BuStrain4 - 3.d0*AuStrain4*xi0**2)*acothxi) +&
          2.d0*(-1.d0 + eta**2)*xi*(BuStrain4*(eta**2 - xi**2)**2 +&
             AuStrain4*eta**2*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4) -&
             AuStrain4*(3.d0*eta**4 + xi**2 + eta**2*(3.d0 - 7.d0*xi**2))*xi0**2)*dcos(2.d0*phi))/&
        (2.d0*d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2))
      strain4_wy=((-1.d0 + eta**2)*xi*(BuStrain4*(eta**2 - xi**2)**2 +&
            AuStrain4*eta**2*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4) -&
            AuStrain4*(3.d0*eta**4 + xi**2 + eta**2*(3.d0 - 7.d0*xi**2))*xi0**2)*dsin(2.d0*phi))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain4_wz=(2.d0*eta*(-1.d0 + eta**2)*(BuStrain4*(eta**2 - xi**2)**2 +&
            AuStrain4*(2.d0*xi**4 - 3.d0*xi**2*xi0**2 + eta**4*(1.d0 + xi**2 - 3.d0*xi0**2) +&
               eta**2*(xi**2 - 5.d0*xi**4 - xi0**2 + 7.d0*xi**2*xi0**2)))*dcos(phi))/&
        (d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2))))

        do ii=1,dims
          if (dabs(dsin(yval(ii))).lt.1e-8) then
            strain4_vx(ii)=0.d0
            strain4_vy(ii)=0.d0
            strain4_wz(ii)=0.d0
          endif
        enddo

end subroutine strain_4_vel_grads


subroutine strain_5_vel_grads(xval0,dims,xval,yval,zval,focus,&
  strain5_ux,strain5_uy,strain5_uz,strain5_vx,strain5_vy,strain5_vz,strain5_wx,strain5_wy,strain5_wz)
  ! Velocity gradient DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[0 0 0; 0 0 1; 0 1 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain5_ux,strain5_uy,strain5_uz
      real(8),dimension(1:dims),intent(out):: strain5_vx,strain5_vy,strain5_vz
      real(8),dimension(1:dims),intent(out):: strain5_wx,strain5_wy,strain5_wz
      real(8) :: xi0,d,AuStrain4,BuStrain4,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      integer :: ii
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain4= (d*(2.d0 - xi0**2 + xi0*(-1.d0+ xi0**2)*acothxi0))/&
       ((2.d0 - 3.d0*xi0**2 + 3*xi0*(-1.d0 + xi0**2)*acothxi0)*&
         (-xi0 + (1.d0 + xi0**2)*acothxi0))
      BuStrain4=d/(xi0 - acothxi0 - xi0**2*acothxi0)

      strain5_ux=(AuStrain4*eta*(-1.d0 + eta**2)*&
          ((-1.d0 + xi**2)*(-(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))) +&
               (3.d0*eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dsin(phi) -&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dsin(3.d0*phi)))/&
        (2.d0*d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)**3)))
      strain5_uy=(AuStrain4*eta*(-1.d0 + eta**2)*&
          ((-1.d0 + xi**2)*(-(xi**2*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))) +&
               (3.d0*eta**4 + 3*xi**2 + eta**2*(1.d0 - 7.d0*xi**2))*xi0**2)*dcos(phi) +&
            (-1.d0 + eta**2)*(xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(3.d0*phi)))/&
        (2.d0*d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)**3)))
      strain5_uz=(AuStrain4*(-1.d0 + eta**2)*xi*&
          (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
            eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dsin(2.d0*phi))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain5_vx=-0.5d0*(eta*dsqrt(1.d0 - eta**2)*((-1.d0 + xi**2)*&
              (-4.d0*BuStrain4*(eta**2 - xi**2)**2 +&
                AuStrain4*(-5.d0*xi**4 + 3.d0*xi**2*xi0**2 - eta**4*(4.d0 + xi**2 - 3.d0*xi0**2) +&
                   eta**2*(5.d0*xi**4 + xi0**2 + xi**2*(5.d0 - 7.d0*xi0**2))))*dcos(phi) +&
             AuStrain4*(-1.d0 + eta)*(1.d0 + eta)*&
              (xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
                (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(3.d0*phi)))/&
         (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2)**1.5)
      strain5_vy=(eta*dsqrt(1.d0 - eta**2)*(-2.d0*BuStrain4*(eta**2 - xi**2)**2*(-1.d0 + xi**2) +&
            AuStrain4*(-(xi**2*(-3.d0 + xi**2)*(xi - xi0)*(xi + xi0)) +&
               eta**4*(2.d0 + xi**2 - xi**4 + (-5.d0 + 3.d0*xi**2)*xi0**2) +&
               eta**2*(xi**2*(-1.d0 - 8.d0*xi**2 + 5.d0*xi**4) +&
                  (-1.d0 + 12.d0*xi**2 - 7.d0*xi**4)*xi0**2)) +&
            AuStrain4*(-1.d0 + eta**2)*&
             (xi**4 - 5.d0*xi**6 + eta**2*xi**2*(3.d0 + xi**2) -&
               (eta**2 + 3.d0*(1.d0 + eta**2)*xi**2 - 7.d0*xi**4)*xi0**2)*dcos(2.d0*phi))*dsin(phi))/&
        (d*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
      strain5_vz=((-1.d0 + xi**2)*(2.d0*xi*(-2.d0*BuStrain4*(eta**2 - xi**2)**2 +&
                AuStrain4*(-eta**6 + xi**2*xi0**2 + 3.d0*xi**4*(-1.d0 + xi0**2) +&
                   eta**4*(-4.d0 + 5.d0*xi**2 + 2.d0*xi0**2) +&
                   3.d0*eta**2*(xi0**2 + xi**2*(1.d0 - 3.d0*xi0**2)))) +&
             2.d0*(eta - xi)**3*(eta + xi)**3*(-2.d0*BuStrain4 + 3.d0*AuStrain4*(-1.d0 + xi0**2))*&
              acothxi) + 2.d0*AuStrain4*(-1.d0 + eta**2)*xi*&
           (xi**4 - xi**2*xi0**2 + eta**4*(2.d0 + xi**2 - 3.d0*xi0**2) +&
             eta**2*(-5.d0*xi**4 - 3.d0*xi0**2 + xi**2*(1.d0 + 7.d0*xi0**2)))*dcos(2.d0*phi))/&
        (2.d0*d*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)
      strain5_wx=((-1.d0 + eta**2)*xi*(BuStrain4*(eta**2 - xi**2)**2 +&
            AuStrain4*eta**2*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4) -&
            AuStrain4*(3.d0*eta**4 + xi**2 + eta**2*(3.d0 - 7.d0*xi**2))*xi0**2)*dsin(2.d0*phi))/&
        (d*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain5_wy=-0.5d0*((-1.d0 + xi**2)*(2.d0*xi*(-(eta**4*&
                    (AuStrain4 + BuStrain4 + AuStrain4*eta**2)) +&
                 eta**2*(2.d0*BuStrain4 + AuStrain4*(-3.d0 + 5.d0*eta**2))*xi**2 -&
                 BuStrain4*xi**4 + AuStrain4*&
                  (2.d0*eta**4 + xi**2 + 3.d0*xi**4 + eta**2*(3.d0 - 9.d0*xi**2))*xi0**2) -&
              2.d0*(eta**2 - xi**2)**3*(BuStrain4 - 3.d0*AuStrain4*xi0**2)*acothxi) +&
           2.d0*(-1.d0 + eta**2)*xi*(BuStrain4*(eta**2 - xi**2)**2 +&
              AuStrain4*eta**2*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4) -&
              AuStrain4*(3.d0*eta**4 + xi**2 + eta**2*(3.d0 - 7.d0*xi**2))*xi0**2)*dcos(2.d0*phi))/&
         (d*(eta - xi)**3*(eta + xi)**3*(-1.d0 + xi**2))
      strain5_wz=(2.d0*eta*(-1.d0 + eta**2)*(BuStrain4*(eta**2 - xi**2)**2 +&
            AuStrain4*(2.d0*xi**4 - 3.d0*xi**2*xi0**2 + eta**4*(1.d0 + xi**2 - 3.d0*xi0**2) +&
               eta**2*(xi**2 - 5.d0*xi**4 - xi0**2 + 7.d0*xi**2*xi0**2)))*dsin(phi))/&
        (d*(eta**2 - xi**2)**3*dsqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2))))

        do ii=1,dims
          if (dabs(dsin(yval(ii))).lt.1e-8) then
            strain5_ux(ii)=0.d0
            strain5_uy(ii)=0.d0
            strain5_wz(ii)=0.d0
          endif
        enddo

end subroutine strain_5_vel_grads


subroutine translation_U_presGrad(xval0,dims,xval,yval,zval,focus,U_px,U_py,U_pz)
  implicit none
  integer,intent(in)::dims
  real(8),intent(in):: xval0,focus
  real(8),dimension(1:dims),intent(in):: xval,yval,zval
  real(8),dimension(1:dims),intent(out):: U_px,U_py,U_pz
  real(8) :: xi0,d,Bux,acothxi0
  real(8),dimension(1:dims) :: xi,eta,phi

  d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
  acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
  Bux=1.d0/(xi0 - (-3.d0 + xi0**2)*acothxi0)
  U_px=(-4.d0*Bux*xi*((xi**2 - 2.d0*xi**4 + eta**4*(-2.d0 + xi**2) + &
              eta**2*(3.d0 - 4.d0*xi**2 + 3.d0*xi**4))*dCos(phi)**2 + &
           (eta**2 - xi**2)**2.d0*dSin(phi)**2))/(d**2*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)
  U_py=(2.d0*Bux*(-1.d0 + eta**2)*xi*(eta**2*(-3.d0 + xi**2) + xi**2*(-1.d0 + 3.d0*xi**2))*dSin(2.d0*phi))/&
       (d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
  U_pz=(-4.d0*Bux*eta*dSqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))*(eta**2 + 3.d0*xi**2)*dCos(phi))/&
       (d**2*(eta**2 - xi**2)**3)
end subroutine translation_U_presGrad

subroutine translation_V_presGrad(xval0,dims,xval,yval,zval,focus,V_px,V_py,V_pz)
    implicit none
    integer,intent(in)::dims
    real(8),intent(in):: xval0,focus
    real(8),dimension(1:dims),intent(in):: xval,yval,zval
    real(8),dimension(1:dims),intent(out):: V_px,V_py,V_pz
    real(8) :: xi0,d,Bux,acothxi0
    real(8),dimension(1:dims) :: xi,eta,phi

    d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
    acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
    Bux=1.d0/(xi0 - (-3.d0 + xi0**2)*acothxi0)
    V_px=(2.d0*Bux*(-1 + eta**2)*xi*(eta**2*(-3.d0 + xi**2) + xi**2*(-1.d0 + 3*xi**2))*dSin(2.d0*phi))/ &
       (d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
    V_py=(-4.d0*Bux*xi*((eta**2 - xi**2)**2.d0*dCos(phi)**2 +  &
           (xi**2 - 2.d0*xi**4 + eta**4*(-2.d0 + xi**2) + eta**2*(3.d0 - 4.d0*xi**2 + 3.d0*xi**4))* &
            dSin(phi)**2))/(d**2*(-1.d0 + xi**2)*(-eta**2 + xi**2)**3)
    V_pz=(-4.d0*Bux*eta*dSqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))*(eta**2 + 3.d0*xi**2)*dSin(phi))/ &
       (d**2*(eta**2 - xi**2)**3)
end subroutine translation_V_presGrad


subroutine translation_W_presGrad(xval0,dims,xval,yval,zval,focus,W_px,W_py,W_pz)
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: W_px,W_py,W_pz
      real(8) :: xi0,d,Buz,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
      Buz=1.d0/(xi0 - (1.d0 + xi0**2)*acothxi0)
      W_px= (2.d0*Buz*eta*dSqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))*(eta**2 + 3.d0*xi**2)*dCos(phi))/ &
       (d**2*(eta**2 - xi**2)**3)
      W_py= (2.d0*Buz*eta*dSqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))*(eta**2 + 3.d0*xi**2)*dSin(phi))/ &
       (d**2*(eta**2 - xi**2)**3)
      W_pz= (2.d0*Buz*xi*(eta**4 - xi**2 + 3.d0*eta**2*(-1.d0 + xi**2)))/(d**2*(eta**2 - xi**2)**3)
end subroutine translation_W_presGrad


subroutine rot_omega1_presGrad(xval0,dims,xval,yval,zval,focus,Uomega1_px,Uomega1_py,Uomega1_pz)
  ! pressure DISTURBANCE created by a fixed spheroid in Stokes flow with imposed rotational flow:
  ! U = r.[0 0 0; 0 0 1; 0 -1 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: Uomega1_px,Uomega1_py,Uomega1_pz
      real(8) :: xi0,d,Auomega2,Buomega2,acothxi0,Legendreq113xi0,LegendreQ213xi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi=0.5d0*dlog((xi+1.d0)/(xi-1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
      Legendreq113xi0=(-xi0 + (-1.d0 + xi0**2)*acothxi0)/(dSqrt(-1.d0 + xi0)*dSqrt(1.d0 + xi0))
      LegendreQ213xi0=(2.d0 - 3.d0*xi0**2 + 3.d0*xi0*(-1.d0 + xi0**2)*acothxi0)/dSqrt(-1.d0 + xi0**2)
      Auomega2= (d*(-(xi0*Legendreq113xi0) + &
           dSqrt(-1.d0 + xi0**2)*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))/ &
      (LegendreQ213xi0*(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
           xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))
      Buomega2= (d - 2.d0*d*xi0**2)/(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
         xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0)))

      Uomega1_px= (2.d0*Auomega2*eta*(-1.d0 + eta**2)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*&
         dSin(2.d0*phi))/(d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      Uomega1_py= (2.d0*Auomega2*eta*((-1.d0 + xi**2)*(eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 5.d0*xi**2)) -&
           (-1.d0 + eta)*(1.d0 + eta)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*dCos(2.d0*phi)))/&
       (d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      Uomega1_pz= (4.d0*Auomega2*xi*dSqrt(-(((-1.d0 + eta**2)*(1.d0 + xi))/(-1.d0 + xi)))*&
         (eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*dSin(phi))/&
       (d**2*(1.d0 + xi)*(-eta**2 + xi**2)**3)

end subroutine rot_omega1_presGrad

subroutine rot_omega2_presGrad(xval0,dims,xval,yval,zval,focus,Uomega2_px,Uomega2_py,Uomega2_pz)
  ! pressure DISTURBANCE created by a fixed spheroid in Stokes flow with imposed rotational flow:
  ! U = r.[0 0 -1; 0 0 0; 1 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: Uomega2_px,Uomega2_py,Uomega2_pz
      real(8) :: xi0,d,Auomega2,Buomega2,acothxi0,Legendreq113xi0,LegendreQ213xi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi=0.5d0*dlog((xi+1.d0)/(xi-1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
      Legendreq113xi0=(-xi0 + (-1.d0 + xi0**2)*acothxi0)/(dSqrt(-1.d0 + xi0)*dSqrt(1.d0 + xi0))
      LegendreQ213xi0=(2.d0 - 3.d0*xi0**2 + 3.d0*xi0*(-1.d0 + xi0**2)*acothxi0)/dSqrt(-1.d0 + xi0**2)
      Auomega2= (d*(-(xi0*Legendreq113xi0) + &
           dSqrt(-1.d0 + xi0**2)*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))/ &
      (LegendreQ213xi0*(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
           xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0))))
      Buomega2= (d - 2.d0*d*xi0**2)/(dSqrt(-1.d0 + xi0**2)*Legendreq113xi0 + &
         xi0*(2.d0 + xi0*dLog(-1.d0 + xi0) - xi0*dLog(1.d0 + xi0)))

      Uomega2_px= (-2.d0*Auomega2*eta*(-1.d0 + xi**2)*(eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 5.d0*xi**2)) -&
         2.d0*Auomega2*(-1.d0 + eta)*eta*(1.d0 + eta)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*&
          dCos(2.d0*phi))/(d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      Uomega2_py= (-2.d0*Auomega2*eta*(-1.d0 + eta**2)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*&
         dSin(2.d0*phi))/(d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      Uomega2_pz= (-4.d0*Auomega2*xi*dSqrt(-(((-1.d0 + eta**2)*(1.d0 + xi))/(-1.d0 + xi)))*&
         (eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*dCos(phi))/&
       (d**2*(1.d0 + xi)*(-eta**2 + xi**2)**3)

end subroutine rot_omega2_presGrad

! subroutine rot_omega3_presGrad(xval0,dims,xval,yval,zval,focus,Uomega3_px,Uomega3_py,Uomega3_pz)
!   ! pressure DISTURBANCE created by a fixed spheroid in Stokes flow with imposed rotational flow:
!   ! U = r.[0 1 0; -1 0 0; 0 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
!       implicit none
!       integer,intent(in)::dims
!       real(8),intent(in):: xval0,focus
!       real(8),dimension(1:dims),intent(in):: xval,yval,zval
!       real(8),dimension(1:dims),intent(out):: Uomega3_px,Uomega3_py,Uomega3_pz
!
!       Uomega3_px= 0.d0
!       Uomega3_py= 0.d0
!       Uomega3_pz= 0.d0
!
! end subroutine rot_omega3_presGrad



subroutine strain_1_presGrad(xval0,dims,xval,yval,zval,focus,strain1_px,strain1_py,strain1_pz)
  ! pressure DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[-0.5 0 0; 0 -0.5 0; 0 0 1.0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain1_px,strain1_py,strain1_pz
      real(8) :: xi0,d,AuStrain1,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      integer :: ii
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain1=-(d/(3.d0*xi0 + acothxi0 - 3.d0*xi0**2*acothxi0))

      strain1_px= (2.d0*AuStrain1*(-1.d0 + eta**2)*xi*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*dCos(phi))/&
       (d**2*dSqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))*(-eta**2 + xi**2)**3)
      strain1_py= (2.d0*AuStrain1*(-1.d0 + eta**2)*xi*(eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*dSin(phi))/&
       (d**2*dSqrt(-((-1.d0 + eta**2)*(-1.d0 + xi**2)))*(-eta**2 + xi**2)**3)
      strain1_pz=     (2.d0*AuStrain1*eta*(eta**2 + eta**4 + 3.d0*xi**2 - 5.d0*eta**2*xi**2))/&
       (d**2*(eta**2 - xi**2)**3)

      do ii=1,dims
        if (dabs(dsin(yval(ii))).lt.1e-8) then
          strain1_px(ii)=0.d0
          strain1_py(ii)=0.d0
        endif
      enddo

end subroutine strain_1_presGrad


subroutine strain_2_presGrad(xval0,dims,xval,yval,zval,focus,strain2_px,strain2_py,strain2_pz)
  ! pressure DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[1 0 0; 0 -1 0; 0 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain2_px,strain2_py,strain2_pz
      real(8) :: xi0,d,AuStrain2,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain2=(d*(-1.d0 + xi0**2))/(5.d0*xi0 - 3.d0*xi0**3 + 3.d0*(-1.d0 + xi0**2)**2*acothxi0)

      strain2_px= (8.d0*AuStrain2*dSqrt(1.d0 - eta**2)*xi*dCos(phi)*&
         (-2.d0*(eta**2 - xi**2)**2 + &
           (-1.d0 + eta)*(1.d0 + eta)*(xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*dCos(2.d0*phi)))/&
       (d**2*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
      strain2_py= (8.d0*AuStrain2*dSqrt(1.d0 - eta**2)*xi*&
         (2.d0*(eta**2 - xi**2)**2 + (-1.d0 + eta)*(1.d0 + eta)*&
            (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*dCos(2.d0*phi))*dSin(phi))/&
       (d**2*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
      strain2_pz= (-8.d0*AuStrain2*eta*(-1.d0 + eta**2)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*&
         dCos(2.d0*phi))/(d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))

end subroutine strain_2_presGrad


subroutine strain_3_presGrad(xval0,dims,xval,yval,zval,focus,strain3_px,strain3_py,strain3_pz)
  ! pressure DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[0 1 0; 1 0 0; 0 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain3_px,strain3_py,strain3_pz
      real(8) :: xi0,d,AuStrain2,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain2=(d*(-1.d0 + xi0**2))/(5.d0*xi0 - 3.d0*xi0**3 + 3.d0*(-1.d0 + xi0**2)**2*acothxi0)

      strain3_px= (8.d0*AuStrain2*dSqrt(1.d0 - eta**2)*xi*&
         (eta**2*(-3.d0 + eta**2) + (-1.d0 + 4.d0*eta**2 + eta**4)*xi**2 + &
           (3.d0 - 5.d0*eta**2)*xi**4 + (-1.d0 + eta)*(1.d0 + eta)*&
            (xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*dCos(2.d0*phi))*dSin(phi))/&
       (d**2*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
      strain3_py= (-8.d0*AuStrain2*dSqrt(1.d0 - eta**2)*xi*dCos(phi)*&
         (xi**2 - 3.d0*xi**4 - eta**4*(1.d0 + xi**2) + eta**2*(3.d0 - 4.d0*xi**2 + 5.d0*xi**4) + &
           (-1.d0 + eta)*(1.d0 + eta)*(xi**2 - 5.d0*xi**4 + eta**2*(3.d0 + xi**2))*dCos(2.d0*phi)))/&
       (d**2*(-1.d0 + xi**2)**1.5*(-eta**2 + xi**2)**3)
      strain3_pz= (-8.d0*AuStrain2*eta*(-1.d0 + eta**2)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*&
         dSin(2.d0*phi))/(d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))

end subroutine strain_3_presGrad


subroutine strain_4_presGrad(xval0,dims,xval,yval,zval,focus,strain4_px,strain4_py,strain4_pz)
  ! pressure DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[0 0 1; 0 0 0; 1 0 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain4_px,strain4_py,strain4_pz
      real(8) :: xi0,d,AuStrain4,BuStrain4,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain4= (d*(2.d0 - xi0**2 + xi0*(-1.d0+ xi0**2)*acothxi0))/&
       ((2.d0 - 3.d0*xi0**2 + 3*xi0*(-1.d0 + xi0**2)*acothxi0)*&
         (-xi0 + (1.d0 + xi0**2)*acothxi0))
      BuStrain4=d/(xi0 - acothxi0 - xi0**2*acothxi0)

      strain4_px= (2.d0*AuStrain4*eta*((-1.d0 + xi**2)*(eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 5.d0*xi**2)) + &
           (-1.d0 + eta)*(1.d0 + eta)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*dCos(2.d0*phi)))/&
       (d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain4_py= (2.d0*AuStrain4*eta*(-1.d0 + eta**2)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*&
         dSin(2.d0*phi))/(d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain4_pz= (4.d0*AuStrain4*xi*dSqrt(-(((-1.d0 + eta**2)*(1.d0 + xi))/(-1.d0 + xi)))*&
         (eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*dCos(phi))/&
       (d**2*(1.d0 + xi)*(-eta**2 + xi**2)**3)

end subroutine strain_4_presGrad


subroutine strain_5_presGrad(xval0,dims,xval,yval,zval,focus,strain5_px,strain5_py,strain5_pz)
  ! pressure DISTURBANCE created by a fixed spheroid in Stokes flow with imposed straining flow:
  ! U = r.[0 0 0; 0 0 1; 0 1 0] at infinity. BC on the surface is no-slip. 3 is the major axis
      implicit none
      integer,intent(in)::dims
      real(8),intent(in):: xval0,focus
      real(8),dimension(1:dims),intent(in):: xval,yval,zval
      real(8),dimension(1:dims),intent(out):: strain5_px,strain5_py,strain5_pz
      real(8) :: xi0,d,AuStrain4,BuStrain4,acothxi0
      real(8),dimension(1:dims) :: xi,eta,phi,acothxi
      d=focus; phi=zval; xi=dcosh(xval); eta=dcos(yval); xi0=dcosh(xval0)
      acothxi =0.5d0*dlog((xi +1.d0)/(xi -1.d0))
      acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

      AuStrain4= (d*(2.d0 - xi0**2 + xi0*(-1.d0+ xi0**2)*acothxi0))/&
       ((2.d0 - 3.d0*xi0**2 + 3*xi0*(-1.d0 + xi0**2)*acothxi0)*&
         (-xi0 + (1.d0 + xi0**2)*acothxi0))
      BuStrain4=d/(xi0 - acothxi0 - xi0**2*acothxi0)

      strain5_px= (2.d0*AuStrain4*eta*(-1.d0 + eta**2)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*&
         dsin(2.d0*phi))/(d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain5_py= (2.d0*AuStrain4*eta*((-1.d0 + xi**2)*(eta**4 + 3.d0*xi**2 + eta**2*(1.d0 - 5.d0*xi**2)) - &
           (-1.d0 + eta)*(1.d0 + eta)*(eta**2 + (3.d0 + eta**2)*xi**2 - 5.d0*xi**4)*dcos(2.d0*phi)))/&
       (d**2*(eta**2 - xi**2)**3*(-1.d0 + xi**2))
      strain5_pz= (4.d0*AuStrain4*xi*dsqrt(-(((-1.d0 + eta**2)*(1.d0 + xi))/(-1.d0 + xi)))*&
         (eta**4 + xi**2 + eta**2*(3.d0 - 5.d0*xi**2))*dsin(phi))/&
       (d**2*(1.d0 + xi)*(-eta**2 + xi**2)**3)

end subroutine strain_5_presGrad
