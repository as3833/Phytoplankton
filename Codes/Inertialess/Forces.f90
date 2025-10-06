subroutine Integratoryzpar(var_local_,Ny_loc,Ny_glb,Nz_glb,NyOther,&
  yvar,zvar,integral,yalign,periodic)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer,intent(in) :: Ny_loc,Ny_glb,Nz_glb,yalign,periodic
  integer,dimension(1:NProcY),intent(in) :: NyOther
  real(8),dimension(1:Ny_glb),intent(in)::yvar
  real(8),dimension(1:Nz_glb),intent(in)::zvar
  real(8),dimension(1:Ny_loc,1:Nz_glb),intent(in)::var_local_
  real(8),intent(out)::integral

  !real(8),dimension(1:Ny_loc*Nz_glb)::var_glbal_
  real(8),dimension(1:Ny_loc)::integralz
  real(8),dimension(1:Ny_glb)::integralz_collect
  integer::status(MPI_STATUS_SIZE),j,k,sender,BlockyArraySt,BlockyArrayElem
  real(8) :: pi
  pi=datan(1.d0)*4.d0
  ! --------------------------- START: 1 Collect in z if required ---------------------------
  ! To be completed for parallelization in z
  ! --------------------------- END: 1 Collect in z if required ---------------------------
  ! --------------------------- START: 2 Integrate in z ---------------------------
  !if(inz.eq.1.or.iny.eq.1.or.iny.eq.NProcY)  then ! ######## START: IF LOOP INZ=1 ########
  integralz=0;
  do j=1,Ny_loc
    if (periodic.eq.1) then ! If fracional grid in z then use periodicity
      do k=2,Nz_glb-2
        integralz(j)=integralz(j)+(var_local_(j,k+1)+var_local_(j,k))*(zvar(k+1)-zvar(k))*0.5d0
      enddo;
      integralz(j)=integralz(j)+(var_local_(j,2)+var_local_(j,Nz_glb-1))*(zvar(Nz_glb)-zvar(Nz_glb-1)+zvar(2))*0.5d0
    else
      do k=1,Nz_glb-1
        integralz(j)=integralz(j)+(var_local_(j,k+1)+var_local_(j,k))*(zvar(k+1)-zvar(k))*0.5d0
      enddo;
    endif
  enddo;
  ! --------------------------- END: 2 Integrate in z ---------------------------
  ! --------------------------- START: 3 Collect in y if required ---------------------------
  if (iny.gt.1) call mpi_send(integralz(1),Ny_loc,MPI_DOUBLE,NProcCentral,120408,MPI_COMM_WORLD,mpierr)
  if (iny.eq.1) then   ! ######## START: IF LOOP INY=1 ########
    integralz_collect(1:Ny_loc)=integralz
    BlockyArraySt=1+Ny_loc
    do j=1,NProcY-2
      BlockyArrayElem=NyOther(j+1)
      call mpi_recv(integralz_collect(BlockyArraySt),BlockyArrayElem,MPI_DOUBLE,&
      j-1,120408,MPI_COMM_WORLD,status,mpierr)
      BlockyArraySt=BlockyArraySt+BlockyArrayElem
    enddo;
    sender=NProcCentral+NprocX
    BlockyArrayElem=NyOther(NProcY)
    if (NProcY.gt.1) &
    call mpi_recv(integralz_collect(BlockyArraySt),BlockyArrayElem,MPI_DOUBLE,sender,&
    120408,MPI_COMM_WORLD,status,mpierr)
    ! --------------------------- END: 3 Collect in y if required ---------------------------

    ! --------------------------- START: 4 Integrate in y ---------------------------
    integral=0
    do j=1,Ny_glb-1
      integral=integral+(integralz_collect(j+1)+integralz_collect(j))*(yvar(j+1)-yvar(j))*0.5d0
    enddo
    if (yalign.eq.0) integral=integral+integralz_collect(Ny_glb)*(pi-yvar(Ny_glb))*0.5d0&
    +integralz_collect(1)*yvar(1)*0.5d0
    ! --------------------------- END: 4 Integrate in y ---------------------------
  endif ! ######## END: IF LOOP INY=1 ########

end subroutine Integratoryzpar

subroutine checkareacalcs
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8) :: SurfaceElementForPressure_sum,SurfaceElementForPressure_sum_loc
  real(8) :: SurfaceElementForVelocity_sum,SurfaceElementForVelocity_sum_loc,AnalyticalArea
  real(8):: pi
  pi=datan(1.d0)*4.d0

  AnalyticalArea=2.d0*pi*(1.d0 + (Asratio**2*datan(dSqrt(-1.d0 + Asratio**2)))/dSqrt(-1.d0 + Asratio**2))
  SurfaceElementForVelocity_sum_loc=sum(SurfaceElementForVelocity)
  SurfaceElementForPressure_sum_loc=sum(SurfaceElementForPressure)
  call MPI_Reduce(SurfaceElementForPressure_sum_loc,SurfaceElementForPressure_sum,  1,&
   MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD, mpierr)
  call MPI_Reduce(SurfaceElementForVelocity_sum_loc,SurfaceElementForVelocity_sum,  1,&
   MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD, mpierr)
   call MPI_Bcast(SurfaceElementForPressure_sum, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
   call MPI_Bcast(SurfaceElementForVelocity_sum, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  !IF (IRANK.eq.0) then
    print*,irank,inx,iny,'Surface Area of spheroid',&
    SurfaceElementForVelocity_sum,SurfaceElementForPressure_sum,SurfaceElementForPressure_sum/AnalyticalArea
  !endif
end subroutine checkareacalcs

subroutine addSurfaceIntegrands(N_elem,SurfaceElement_,Integ)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer,intent(in) :: N_elem

  real(8),dimension(1:N_elem),intent(in) :: SurfaceElement_
  real(8),intent(out) :: Integ
  real(8) :: SurfaceElement_sum_loc_
  SurfaceElement_sum_loc_=sum(SurfaceElement_)
  call MPI_Reduce(SurfaceElement_sum_loc_,Integ,  1,&
   MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD, mpierr)
   call MPI_Bcast(Integ, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
end subroutine addSurfaceIntegrands

! ===============================================================================
! Lagrange First Derivative dUdx on the surface.
! Input:  1. Order of interpolation
!         2. U velocity on u grid
! Output: 1. dUdx on the surface with fractional y grid and fractional z grid.
! Points at the bdry at y=0 and pi are not really needed since the term is multiplied with sin(y)
! 2 points at z=0 and 2*pi are modified
! ===============================================================================
subroutine DuDxsurfaceUgrid(Order,uin,dUdxsurf)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::  Order
  integer ::  N, jmin,jmax,pp,m,Length,w,p,i2,i3,k
  real(8),dimension(1:NyLoc,1:NzLoc,1:NxLoc ),intent(in):: uin
  real(8),dimension(1:NyLoc,1:NzLoc),intent(out):: dUdxsurf
  real(8), dimension(1:Order+1):: lagdUdx
  real(8), dimension(1:Order+1):: xhuse
  real(8) :: ljpre
  integer :: i2_local,i3_local

  N=Order/2
  lagdUdx=0.d0

  Length=Order+1
  jmin=1;jmax=1+Order
  xhuse=0.d0
  do w=1,Length
    xhuse(w)=xh(jmin+w-1)
  enddo
  do pp=1,Length
    do p=1,length
      if (p.ne.pp) then
        ljpre=1.d0/(xhuse(pp)-xhuse(p))
        do m=1,Length
          if (m.ne.pp .and. m.ne.p) then
            ljpre=ljpre*(xh(1)-xhuse(m))/(xhuse(pp)-xhuse(m))
          endif
        enddo
        lagdUdx(pp)=lagdUdx(pp)+ljpre
      endif
    enddo
  enddo

  dUdxsurf=0.d0;
  ! Differentiate in x
  do i3=min_index_Nz_vel,max_index_Nz_vel
    i3_local=i3-min_index_Nz_vel+1
    do i2=min_index_Ny_vel,max_index_Ny_vel;
      i2_local=i2-min_index_Ny_vel+1
      do k=1,Order+1
        !  bblocal=i2+(i3-1)*Ny+(k-1)*Ny*Nz
        dUdxsurf(i2_local,i3_local)=dUdxsurf(i2_local,i3_local)+lagdUdx(k)*uin(i2_local,i3_local,k)!bblocal)
      enddo
    enddo
  enddo
end subroutine DuDxsurfaceUgrid


!===============================================================================
! Lagrange Extrapolation: Interpolating P to U grid on the surface
! Required to calculate the force
! Input:  1. Order of extrapolation
!         2. P velocity on P grid
! Output: 1. Pressure on the surface with fractional y and z grid, but,
!                    4 points altered to have bdry at y=0 and pi, z=0 and 2*pi

!===============================================================================
subroutine PtoSurfUgrid(Order,pin,psurf)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::  Order
  integer :: i2,i3,j,m
  real(8),dimension(1:Order):: lj
  real(8),dimension(1:NyLocPres,1:NzLocPres,1:NxLocPres),intent(in):: pin
  real(8),dimension(1:NyLocPres,1:NzLocPres),intent(out):: psurf
  integer :: i2_local,i3_local
  psurf=0.d0;
  ! No communication needed, because we are extrapolaitng in x and all the
  ! required x points should be within the sub-domain

  ! cannot use previously defined because we need an extrapolation
  ! and the previous one that interpolated v used boundary value of v
  do j=2,Order+1
    lj(j-1)=1.d0
    do m=2,Order+1
      if (m.ne.j) then
        lj(j-1)=lj(j-1)*(xh(1)-x(m))/(x(j)-x(m))
      endif
    enddo
  enddo

  do i3=min_index_Nz_pres,max_index_Nz_pres
    i3_local=i3-min_index_Nz_pres+1
    do i2=min_index_Ny_pres,max_index_Ny_pres;
      i2_local=i2-min_index_Ny_pres+1
      ! Not assuming dpdx=0 on the boundary since the laplace equation is solved for pressure correction
      do j=1,Order
        ! Use dpdx=0 on the boundary to get surface pressure (same as PressureBC)
        ! psurf(i2,i3)=psurf(i2,i3)-lagdVdx(1,k)*pin(k,i2,i3)/lagdVdx(1,1)
        psurf(i2_local,i3_local)=psurf(i2_local,i3_local)+lj(j)*pin(i2_local,i3_local,j+1)
      enddo
    enddo
  enddo;

end subroutine PtoSurfUgrid

subroutine VelGradalongsurfonsurf(vel_in_,d_vel_dy_,d_vel_dz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_in_
  real(8), dimension(1:NyLoc*NzLoc), intent(out)  :: d_vel_dy_,d_vel_dz_
  real(8), dimension(1:Nxloc*Nyloc*Nzloc+Block2Elemvel+Block3Elemvel) :: vel_in_Y_
  integer :: bb,bbchose,i2,i3,w,i2_local,i3_local

  call CollectBlock23(vel_in_,vel_in_Y_,Nxloc*Nyloc*Nzloc,Block2ElemVel,Block3ElemVel,&
  Nx_local_block,Ny_local_block,Nz_local_block)

  d_vel_dy_=0.d0;d_vel_dz_=0.d0;

    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc
        do w=1,LagOrderLapY+1
          d_vel_dy_(bb)=d_vel_dy_(bb)+vel_in_Y_(Addr_dljdy_velgrid(bb,w))*dljdy_velgrid(i2_local,w)
        enddo
        do w=1,LagOrderLapZ+1
          bbchose=i2_local+(add_dljdz_velgrid(i3_local,w)-1)*Nyloc!+(i1_local-1)*Nyloc*Nzloc
          d_vel_dz_(bb)=d_vel_dz_(bb)+vel_in_(bbchose)*dljdz_velgrid(i3_local,w)
        enddo
      enddo;
    enddo;
end subroutine VelGradalongsurfonsurf

subroutine SymTenIndex(i,j,k)
  integer, intent(in)::i,j
  integer, intent(out)::k
  if(i.eq.1.and.j.eq.1) k=1
  if(i.eq.2.and.j.eq.2) k=2
  if(i.eq.3.and.j.eq.3) k=3
  if(i.eq.1.and.j.eq.2) k=4
  if(i.eq.2.and.j.eq.1) k=4
  if(i.eq.1.and.j.eq.3) k=5
  if(i.eq.3.and.j.eq.1) k=5
  if(i.eq.2.and.j.eq.3) k=6
  if(i.eq.3.and.j.eq.2) k=6
end subroutine SymTenIndex
!===============================================================================
!======================== Calculate Force and Torque ===========================
!===============================================================================
subroutine CalcSolventForceTorque(pressure,uvel,vvel,wvel,Order,&
  StrainForceX,StrainForceY,StrainForceZ,PresForcex,PresForcey,PresForcez,&
  StrainTorqueX,StrainTorqueY,StrainTorqueZ,PresTorqx,PresTorqy)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::  Order
  real(8),dimension(1:local_length_Vel ),intent(in):: uvel,vvel,wvel
  real(8),dimension(1:local_length_Pres),intent(in):: pressure
  real(8),intent(out):: StrainTorqueX,StrainTorqueY,StrainTorqueZ,PresTorqx,PresTorqy
  real(8),intent(out):: PresForcex,PresForcey,PresForcez,StrainForceX,StrainForceY,StrainForceZ

  real(8),dimension(1:NyLocPres,1:NzLocPres):: pressurf,p_integrand_x,p_integrand_y,p_integrand_z
  real(8),dimension(1:NyLocPres,1:NzLocPres):: PresTorqueIntegrandX,PresTorqueIntegrandY

  real(8),dimension(1:NyLoc ,1:NzLoc ):: dUdxsurf,v1_integrand_x,v1_integrand_y,v1_integrand_z
  real(8),dimension(1:NyLoc ,1:NzLoc ):: V1TorqueIntegrandX,V1TorqueIntegrandY,V1TorqueIntegrandZ

  real(8),dimension(1:NyLoc  ,1:NzLoc ):: dVdxsurf,v2_integrand_x,v2_integrand_y,v2_integrand_z
  real(8),dimension(1:NyLoc  ,1:NzLoc ):: V2TorqueIntegrandX,V2TorqueIntegrandY,V2TorqueIntegrandZ

  real(8),dimension(1:NyLoc  ,1:NzLoc  ):: dWdxsurf,v3_integrand_x,v3_integrand_y,v3_integrand_z
  real(8),dimension(1:NyLoc  ,1:NzLoc  ):: V3TorqueIntegrandX,V3TorqueIntegrandY

  real(8),dimension(1:Nz+1):: zfrac
  real(8):: g,PresTorqueCoef
  real(8):: v1Torqx,v1Torqy,v1Torqz,v2Torqx,v2Torqy,v2Torqz,v3Torqx,v3Torqy
  real(8):: v1x,v1y,v1z,v2x,v2y,v2z,v3x,v3y,v3z, pi
  integer:: j,k,j_local,k_local
  pi=datan(1.d0)*4.d0

  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)

  ! We don't need interpolation on either axis because everythin is multiplied with sin(y)
  ! so the coefficient on the y axis does not matter and we should be using periodicity in z even for integration
  call PtoSurfUgrid(Order,pressure,pressurf)
  call DuDxsurfaceUgrid(Order,uvel,dUdxsurf)
  call DuDxsurfaceUgrid(Order,vvel,dVdxsurf)
  call DuDxsurfaceUgrid(Order,wvel,dWdxsurf)

  ! integrands
  p_integrand_x=0.d0;p_integrand_y=0.d0;p_integrand_z=0.d0;
  PresTorqueIntegrandX=0.d0;PresTorqueIntegrandY=0.d0
  v1_integrand_x=0.d0;v1_integrand_y=0.d0;v1_integrand_z=0.d0
  V1TorqueIntegrandX=0.d0;V1TorqueIntegrandY=0.d0;V1TorqueIntegrandZ=0.d0
  v2_integrand_x=0.d0;v2_integrand_y=0.d0;v2_integrand_z=0.d0
  V2TorqueIntegrandX=0.d0;V2TorqueIntegrandY=0.d0;V2TorqueIntegrandZ=0.d0
  v3_integrand_x=0.d0;v3_integrand_y=0.d0;;v3_integrand_z=0.d0;
  V3TorqueIntegrandX=0.d0;V3TorqueIntegrandY=0.d0

  do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
    k_local=k-min_index_Nz_pres+1
    do j=min_index_Ny_pres,max_index_Ny_pres
      j_local=j-min_index_Ny_pres+1

      p_integrand_x(j_local,k_local)=-1.d0*Asratio*pressurf(j_local,k)*dsin(y(j))**2*dcos(zfrac(k))
      p_integrand_y(j_local,k_local)=-1.d0*Asratio*pressurf(j_local,k)*dsin(y(j))**2*dsin(zfrac(k))
      p_integrand_z(j_local,k_local)=-1.d0*        pressurf(j_local,k)*dsin(y(j))*dcos(y(j))

      PresTorqueCoef=  (Asratio**2-1.d0)*dsin(y(j))**2*dcos(y(j))*pressurf(j_local,k_local)
      PresTorqueIntegrandX(j_local,k_local) =       PresTorqueCoef*dsin(zfrac(k))
      PresTorqueIntegrandY(j_local,k_local) = -1.d0*PresTorqueCoef*dcos(zfrac(k))
    enddo;
  enddo

  do k=min_index_Nz_vel,max_index_Nz_vel
    k_local=k-min_index_Nz_vel+1
    do j=min_index_Ny_vel,max_index_Ny_vel
      j_local=j-min_index_Ny_vel+1
      g=dcos(yh(j))**2+(Asratio*dsin(yh(j)))**2

      v1_integrand_x(j_local,k_local)=mu2*dUdxsurf(j_local,k_local)*dsin(yh(j))*(1.d0+(Asratio*dsin(yh(j))*dcos(zh(k)))**2/g)!@
      v1_integrand_y(j_local,k_local)=mu2*dUdxsurf(j_local,k_local)*Asratio**2 *dsin(yh(j))**3 *dcos(zh(k))*dsin(zh(k))/g!£!
      v1_integrand_z(j_local,k_local)=mu2*dUdxsurf(j_local,k_local)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))**2/g!$!

      v2_integrand_x(j_local,k_local)=mu2*dVdxsurf(j_local,k_local)*Asratio**2 *dsin(yh(j))**3 *dcos(zh(k))*dsin(zh(k))/g!£!
      v2_integrand_y(j_local,k_local)=mu2*dVdxsurf(j_local,k_local)*dsin(yh(j))*(1.d0+(Asratio*dsin(yh(j))*dsin(zh(k)))**2/g)!~
      v2_integrand_z(j_local,k_local)=mu2*dVdxsurf(j_local,k_local)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))**2/g!!!

      v3_integrand_x(j_local,k_local)=mu2*dWdxsurf(j_local,k_local)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))**2/g!$!
      v3_integrand_y(j_local,k_local)=mu2*dWdxsurf(j_local,k_local)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))**2/g!!!
      v3_integrand_z(j_local,k_local)=mu2*dWdxsurf(j_local,k_local)*(1.d0+dcos(yh(j))**2/g)*dsin(yh(j))!^

      V1TorqueIntegrandX(j_local,k_local) = mu2*dUdxsurf(j_local,k_local)/g*Asratio*(1.d0-Asratio**2)&
      *dcos(yh(j))*dsin(yh(j))**3*dcos(zh(k))*dsin(zh(k))
      V1TorqueIntegrandY(j_local,k_local) = mu2*dUdxsurf(j_local,k_local)/g*Asratio*dsin(2.d0*yh(j))*(2.d0*dcos(yh(j))**2&
      +(-2.d0*dcos(zh(k))**2+Asratio**2*(3.d0+dcos(2.d0*zh(k))))*dsin(yh(j))**2)*0.25d0
      V1TorqueIntegrandZ(j_local,k_local) = mu2*dUdxsurf(j_local,k_local)*(-1.d0*dsin(yh(j))**2*dsin(zh(k)))

      V2TorqueIntegrandX(j_local,k_local) = mu2*dVdxsurf(j_local,k_local)/g*Asratio*(-1.d0*dsin(2.d0*yh(j)))*( 2.d0*dcos(yh(j))**2&
      - dsin(yh(j))**2 *(Asratio**2*(-3.d0+dcos(2.d0*zh(k)))+2.d0*dsin(zh(k))**2))*0.25d0
      V2TorqueIntegrandY(j_local,k_local) = mu2*dVdxsurf(j_local,k_local)/g*Asratio*(-1.d0&
      +Asratio**2)*dcos(yh(j))*dsin(yh(j))**3*dcos(zh(k))*dsin(zh(k))
      V2TorqueIntegrandZ(j_local,k_local) = mu2*dVdxsurf(j_local,k_local)  *       dsin(yh(j))**2*dcos(zh(k))

      V3TorqueIntegrandX(j_local,k_local) = mu2*dWdxsurf(j_local,k_local)/g*(1.d0&
      +(1.d0-Asratio**2)*dcos(2.d0*yh(j)))*dsin(yh(j))**2*dsin(zh(k))
      V3TorqueIntegrandY(j_local,k_local) = mu2*dWdxsurf(j_local,k_local)/g*(-1.d0&
      -(1.d0-Asratio**2)*dcos(2.d0*yh(j)))*dsin(yh(j))**2*dcos(zh(k))
    end do;
  end do

  call Integratoryzpar(p_integrand_x,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,PresForcex,1,1)
  call Integratoryzpar(p_integrand_y,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,PresForcey,1,1)
  call Integratoryzpar(p_integrand_z,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,PresForcez,1,1)
  call Integratoryzpar(PresTorqueIntegrandX,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,PresTorqx,1,1)
  call Integratoryzpar(PresTorqueIntegrandY,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,PresTorqy,1,1)

  call Integratoryzpar(v1_integrand_x,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v1x,0,0)
  call Integratoryzpar(v1_integrand_y,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v1y,0,0)
  call Integratoryzpar(v1_integrand_z,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v1z,0,0)
  call Integratoryzpar(V1TorqueIntegrandX,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v1Torqx,0,0)
  call Integratoryzpar(V1TorqueIntegrandY,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v1Torqy,0,0)
  call Integratoryzpar(V1TorqueIntegrandZ,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v1Torqz,0,0)

  call Integratoryzpar(v2_integrand_x,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v2x,0,0)
  call Integratoryzpar(v2_integrand_y,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v2y,0,0)
  call Integratoryzpar(v2_integrand_z,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v2z,0,0)
  call Integratoryzpar(V2TorqueIntegrandX,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v2Torqx,0,0)
  call Integratoryzpar(V2TorqueIntegrandY,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v2Torqy,0,0)
  call Integratoryzpar(V2TorqueIntegrandZ,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v2Torqz,0,0)

  call Integratoryzpar(v3_integrand_x,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v3x,0,0)
  call Integratoryzpar(v3_integrand_y,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v3y,0,0)
  call Integratoryzpar(v3_integrand_z,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v3z,0,0)
  call Integratoryzpar(v3TorqueIntegrandX,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v3Torqx,0,0)
  call Integratoryzpar(v3TorqueIntegrandY,NyLoc,&
  Ny,Nz,Ny_others_vel,yh,zh,v3Torqy,0,0)

  if (irank.eq.NProcCentral) then
    StrainForceX=v1x+v2x+v3x
    StrainForceY=v1y+v2y+v3y
    StrainForceZ=v1z+v2z+v3z
    StrainTorqueX=v1Torqx+v2Torqx+v3Torqx
    StrainTorqueY=v1Torqy+v2Torqy+v3Torqy
    StrainTorqueZ=v1Torqz+v2Torqz
  endif

  !print*,'Pressure        Force  :',PresForcex,PresForcey,PresForcez
  !print*,'Strain          Force  :',StrainForceX,StrainForceY,StrainForceZ
  !print*,'Pressure        Torque :',PresTorqx,PresTorqy,0.d0
  !print*,'Strain          Torque :',StrainTorqueX,StrainTorqueY,StrainTorqueZ

end subroutine CalcSolventForceTorque

!===============================================================================
!======================== Calculate Elastic Force and Torque ===========================
!===============================================================================
subroutine CalcElasticForceTorque( Config11,Config22,Config33,&
  Config12,Config13,Config23,ffeneP,&
  Elast_For_x,Elast_For_y,Elast_For_z,&
  Elast_Toq_x,Elast_Toq_y,Elast_Toq_z )
  use module_grid
  use module_MPI
  implicit none
  real(8),dimension(1:local_length_Pres ),intent(in):: Config11,Config22,Config33
  real(8),dimension(1:local_length_Pres ),intent(in):: Config12,Config13,Config23,ffeneP
  real(8),intent(out):: Elast_For_x,Elast_For_y,Elast_For_z
  real(8),intent(out):: Elast_Toq_x,Elast_Toq_y,Elast_Toq_z

  real(8),dimension(1:NyLocPres,1:NzLocPres):: For1,For2,For3,Tor1,Tor2,Tor3
  real(8),dimension(1:Nz+1):: zfrac

  integer:: j,k,bblocal,j_local,k_local
  real(8),dimension(1:3,1:3)::R,Psimatrix
  real(8),dimension(1:3):: LogL,L
  real(8),dimension(1:6):: c
  real(8):: T11,T22,T33,T12,T13,T23,pi
  pi=datan(1.d0)*4.d0
  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)
  For1=0.d0;For2=0.d0;For3=0.d0;
  Tor1=0.d0;Tor2=0.d0;Tor3=0.d0;
  do  k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
    k_local=k-min_index_Nz_pres+1
    do j=min_index_Ny_pres,max_index_Ny_pres
      j_local=j-min_index_Ny_pres+1
      bblocal=j_local+(k_local-1)*NyLocPres
      Psimatrix(1,1)=Config11(bblocal);Psimatrix(1,2)=Config12(bblocal);Psimatrix(1,3)=Config13(bblocal);
      Psimatrix(2,1)=Config12(bblocal);Psimatrix(2,2)=Config22(bblocal);Psimatrix(2,3)=Config23(bblocal);
      Psimatrix(3,1)=Config13(bblocal);Psimatrix(3,2)=Config23(bblocal);Psimatrix(3,3)=Config33(bblocal);
      call DSYEVJ3(Psimatrix, R, LogL)
      L(1)=dexp(LogL(1));L(2)=dexp(LogL(2));L(3)=dexp(LogL(3));
      ! b) Obtain c= R.exp(Log(L)).R^T
      call R_Diag_RT(R,L,c)
      !call cFromPsi(R,L,c)
      if (feneP.eq.1) then
        T11=mu2*(fFENEP(bblocal)*c(1)-bPoly)*poly_conc_pres(bblocal)/De;
        T22=mu2*(fFENEP(bblocal)*c(2)-bPoly)*poly_conc_pres(bblocal)/De;
        T33=mu2*(fFENEP(bblocal)*c(3)-bPoly)*poly_conc_pres(bblocal)/De;
        T12=mu2*(fFENEP(bblocal)*c(4))*poly_conc_pres(bblocal)/De;
        T13=mu2*(fFENEP(bblocal)*c(5))*poly_conc_pres(bblocal)/De;
        T23=mu2*(fFENEP(bblocal)*c(6))*poly_conc_pres(bblocal)/De;
      elseif (feneCR.eq.1) then
        T11=mu2*fFENEP(bblocal)*(c(1)-1.d0)*poly_conc_pres(bblocal)/De;
        T22=mu2*fFENEP(bblocal)*(c(2)-1.d0)*poly_conc_pres(bblocal)/De;
        T33=mu2*fFENEP(bblocal)*(c(3)-1.d0)*poly_conc_pres(bblocal)/De;
        T12=mu2*(fFENEP(bblocal)*c(4))*poly_conc_pres(bblocal)/De;
        T13=mu2*(fFENEP(bblocal)*c(5))*poly_conc_pres(bblocal)/De;
        T23=mu2*(fFENEP(bblocal)*c(6))*poly_conc_pres(bblocal)/De;
      elseif (Oldroyd.eq.1.or.Geisekus.eq.1.or.EVP.eq.1) then
        T11=mu2*(c(1)-1.d0)*poly_conc_pres(bblocal)/De;
        T22=mu2*(c(2)-1.d0)*poly_conc_pres(bblocal)/De;
        T33=mu2*(c(3)-1.d0)*poly_conc_pres(bblocal)/De;
        T12=mu2*(c(4)     )*poly_conc_pres(bblocal)/De;
        T13=mu2*(c(5)     )*poly_conc_pres(bblocal)/De;
        T23=mu2*(c(6)     )*poly_conc_pres(bblocal)/De;
      else
        STOP '***** Need to have some constitutive model *****'
      endif

      For1(j_local,k_local)=T13*dcos(y(j))*dsin(y(j))+Asratio*dsin(y(j))**2*(T11*dcos(zfrac(k))+T12*dsin(zfrac(k)))
      For2(j_local,k_local)=T23*dcos(y(j))*dsin(y(j))+Asratio*dsin(y(j))**2*(T12*dcos(zfrac(k))+T22*dsin(zfrac(k)))
      For3(j_local,k_local)=T33*dcos(y(j))*dsin(y(j))+Asratio*dsin(y(j))**2*(T13*dcos(zfrac(k))+T23*dsin(zfrac(k)))

      Tor1(j_local,k_local)=dsin(y(j))*(-Asratio*T23*dcos(y(j))**2 + &
      Asratio*dsin(y(j))**2*dsin(zfrac(k))*(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))) - &
      dcos(y(j))*dsin(y(j))*(Asratio**2*T12*dcos(zfrac(k)) + (Asratio**2*T22 - T33)*dsin(zfrac(k))))

      Tor2(j_local,k_local)=dsin(y(j))*(Asratio*T13*dcos(y(j))**2 + &
      dcos(y(j))*dsin(y(j))*((Asratio**2*T11 - T33)*dcos(zfrac(k)) + Asratio**2*T12*dsin(zfrac(k))) - &
      Asratio*dcos(zfrac(k))*dsin(y(j))**2 *(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))))

      Tor3(j_local,k_local)=dsin(y(j))**2*(dcos(y(j))*(T23*dcos(zfrac(k)) - T13*dsin(zfrac(k))) + &
      Asratio*dsin(y(j))* (T12*dcos(2.d0*zfrac(k)) + (-T11 + T22)*dcos(zfrac(k))*dsin(zfrac(k))))
    end do ;
  end do

  call Integratoryzpar(For1,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Elast_For_x,1,1)
  call Integratoryzpar(For2,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Elast_For_y,1,1)
  call Integratoryzpar(For3,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Elast_For_z,1,1)
  call Integratoryzpar(Tor1,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Elast_Toq_x,1,1)
  call Integratoryzpar(Tor2,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Elast_Toq_y,1,1)
  call Integratoryzpar(Tor3,NyLocPres,&
  Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Elast_Toq_z,1,1)
end subroutine CalcElasticForceTorque

!===============================================================================
!======================== Calculate Force and Torque ===========================
!===============================================================================
subroutine CalcSolventForceTorque_Sphd(pressure,uvel,vvel,wvel,Order,&
  StrainForceX,StrainForceY,StrainForceZ,PresForcex,PresForcey,PresForcez,&
  StrainTorqueX,StrainTorqueY,StrainTorqueZ,PresTorqx,PresTorqy)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::  Order
  real(8),dimension(1:local_length_Vel ),intent(in):: uvel,vvel,wvel
  real(8),dimension(1:local_length_Pres),intent(in):: pressure
  real(8),intent(out):: StrainTorqueX,StrainTorqueY,StrainTorqueZ,PresTorqx,PresTorqy
  real(8),intent(out):: PresForcex,PresForcey,PresForcez,StrainForceX,StrainForceY,StrainForceZ

  real(8),dimension(1:NyLocPres*NzLocPres):: pressurf,p_integrand_x,p_integrand_y,p_integrand_z
  real(8),dimension(1:NyLocPres*NzLocPres):: PresTorqueIntegrandX,PresTorqueIntegrandY

  real(8),dimension(1:NyLoc*NzLoc ):: dUdxsurf,v1_integrand_x,v1_integrand_y,v1_integrand_z
  real(8),dimension(1:NyLoc*NzLoc ):: V1TorqueIntegrandX,V1TorqueIntegrandY,V1TorqueIntegrandZ

  real(8),dimension(1:NyLoc*NzLoc ):: dVdxsurf,v2_integrand_x,v2_integrand_y,v2_integrand_z
  real(8),dimension(1:NyLoc*NzLoc ):: V2TorqueIntegrandX,V2TorqueIntegrandY,V2TorqueIntegrandZ

  real(8),dimension(1:NyLoc*NzLoc  ):: dWdxsurf,v3_integrand_x,v3_integrand_y,v3_integrand_z
  real(8),dimension(1:NyLoc*NzLoc  ):: V3TorqueIntegrandX,V3TorqueIntegrandY

  real(8),dimension(1:NyLocPres*NzLocPres  ):: PresForcex_int,PresForcey_int,PresForcez_int
  real(8),dimension(1:NyLoc*NzLoc  ):: StrainForceX_int,StrainForceY_int,StrainForceZ_int
  real(8),dimension(1:NyLocPres*NzLocPres  ):: PresTorqx_int,PresTorqy_int
  real(8),dimension(1:NyLoc*NzLoc  ):: StrainTorqueX_int,StrainTorqueY_int,StrainTorqueZ_int

  real(8),dimension(1:Nz+1):: zfrac
  real(8):: g,PresTorqueCoef,surfmetric_tilde, pi!,p_integrand_x_check
  integer:: j,k,j_local,k_local,bb

  ! integrands

  PresForcex_int=0.d0;PresForcey_int=0.d0;PresForcez_int=0.d0;
  StrainForceX_int=0.d0;StrainForceY_int=0.d0;StrainForceZ_int=0.d0;
  StrainTorqueX_int=0.d0;StrainTorqueY_int=0.d0;StrainTorqueZ_int=0.d0;
  PresTorqx_int=0.d0;PresTorqy_int=0.d0;

  if (inx.eq.1) then
  pi=datan(1.d0)*4.d0
  p_integrand_x=0.d0;p_integrand_y=0.d0;p_integrand_z=0.d0;
  PresTorqueIntegrandX=0.d0;PresTorqueIntegrandY=0.d0
  v1_integrand_x=0.d0;v1_integrand_y=0.d0;v1_integrand_z=0.d0
  V1TorqueIntegrandX=0.d0;V1TorqueIntegrandY=0.d0;V1TorqueIntegrandZ=0.d0
  v2_integrand_x=0.d0;v2_integrand_y=0.d0;v2_integrand_z=0.d0
  V2TorqueIntegrandX=0.d0;V2TorqueIntegrandY=0.d0;V2TorqueIntegrandZ=0.d0
  v3_integrand_x=0.d0;v3_integrand_y=0.d0;;v3_integrand_z=0.d0;
  V3TorqueIntegrandX=0.d0;V3TorqueIntegrandY=0.d0
  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)
  call PtoSurfUgrid(Order,pressure,pressurf)
  call DuDxsurfaceUgrid(Order,uvel,dUdxsurf)
  call DuDxsurfaceUgrid(Order,vvel,dVdxsurf)
  call DuDxsurfaceUgrid(Order,wvel,dWdxsurf)

  do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
    k_local=k-min_index_Nz_pres+1
    do j=min_index_Ny_pres,max_index_Ny_pres
      j_local=j-min_index_Ny_pres+1
      bb=j_local+(k_local-1)*NyLocPres
      surfmetric_tilde= dsqrt(Asratio**2*dsin(y(j))**2+dcos(y(j))**2)
      p_integrand_x(bb)=-1.d0*Asratio*pressurf(bb)*dsin(y(j))*dcos(zfrac(k))/surfmetric_tilde
      p_integrand_y(bb)=-1.d0*Asratio*pressurf(bb)*dsin(y(j))*dsin(zfrac(k))/surfmetric_tilde
      p_integrand_z(bb)=-1.d0*        pressurf(bb)*dcos(y(j))/surfmetric_tilde

      PresTorqueCoef=  (Asratio**2-1.d0)*dsin(y(j))*dcos(y(j))*pressurf(bb)/surfmetric_tilde
      PresTorqueIntegrandX(bb) =       PresTorqueCoef*dsin(zfrac(k))
      PresTorqueIntegrandY(bb) = -1.d0*PresTorqueCoef*dcos(zfrac(k))
    enddo;
  enddo

  do k=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel)
    k_local=k-min_index_Nz_vel+1
    do j=min_index_Ny_vel,max_index_Ny_vel
      j_local=j-min_index_Ny_vel+1
      bb=j_local+(k_local-1)*Nyloc
      g=dcos(yh(j))**2+(Asratio*dsin(yh(j)))**2
      surfmetric_tilde= dsqrt(Asratio**2*dsin(yh(j))**2+dcos(yh(j))**2)
      v1_integrand_x(bb)=mu2*dUdxsurf(bb)*(1.d0+(Asratio*dsin(yh(j))*dcos(zh(k)))**2/g)/surfmetric_tilde
      v1_integrand_y(bb)=mu2*dUdxsurf(bb)*Asratio**2 *dsin(yh(j))**2 *dcos(zh(k))*dsin(zh(k))/g/surfmetric_tilde
      v1_integrand_z(bb)=mu2*dUdxsurf(bb)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))/g/surfmetric_tilde

      v2_integrand_x(bb)=mu2*dVdxsurf(bb)*Asratio**2 *dsin(yh(j))**2 *dcos(zh(k))*dsin(zh(k))/g/surfmetric_tilde
      v2_integrand_y(bb)=mu2*dVdxsurf(bb)*(1.d0+(Asratio*dsin(yh(j))*dsin(zh(k)))**2/g)/surfmetric_tilde
      v2_integrand_z(bb)=mu2*dVdxsurf(bb)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))/g/surfmetric_tilde

      v3_integrand_x(bb)=mu2*dWdxsurf(bb)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))/g/surfmetric_tilde
      v3_integrand_y(bb)=mu2*dWdxsurf(bb)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))/g/surfmetric_tilde
      v3_integrand_z(bb)=mu2*dWdxsurf(bb)*(1.d0+dcos(yh(j))**2/g)/surfmetric_tilde

      V1TorqueIntegrandX(bb) = mu2*dUdxsurf(bb)/g*Asratio*(1.d0-Asratio**2)&
      *dcos(yh(j))*dsin(yh(j))**2*dcos(zh(k))*dsin(zh(k))/surfmetric_tilde
      V1TorqueIntegrandY(bb) = mu2*dUdxsurf(bb)/g*Asratio*2.d0*dcos(yh(j))*(2.d0*dcos(yh(j))**2&
      +(-2.d0*dcos(zh(k))**2+Asratio**2*(3.d0+dcos(2.d0*zh(k))))*dsin(yh(j))**2)*0.25d0 /surfmetric_tilde
      V1TorqueIntegrandZ(bb) = mu2*dUdxsurf(bb)*(-1.d0*dsin(yh(j))*dsin(zh(k)))/surfmetric_tilde

      V2TorqueIntegrandX(bb) = mu2*dVdxsurf(bb)/g*Asratio*(-2.d0*dcos(yh(j)))*( 2.d0*dcos(yh(j))**2&
      - dsin(yh(j))**2 *(Asratio**2*(-3.d0+dcos(2.d0*zh(k)))+2.d0*dsin(zh(k))**2))*0.25d0/surfmetric_tilde
      V2TorqueIntegrandY(bb) = mu2*dVdxsurf(bb)/g*Asratio*(-1.d0&
      +Asratio**2)*dcos(yh(j))*dsin(yh(j))**2*dcos(zh(k))*dsin(zh(k))/surfmetric_tilde
      V2TorqueIntegrandZ(bb) = mu2*dVdxsurf(bb)*dsin(yh(j))*dcos(zh(k))/surfmetric_tilde

      V3TorqueIntegrandX(bb) = mu2*dWdxsurf(bb)/g*(1.d0&
      +(1.d0-Asratio**2)*dcos(2.d0*yh(j)))*dsin(yh(j))*dsin(zh(k))/surfmetric_tilde
      V3TorqueIntegrandY(bb) = mu2*dWdxsurf(bb)/g*(-1.d0&
      -(1.d0-Asratio**2)*dcos(2.d0*yh(j)))*dsin(yh(j))*dcos(zh(k))/surfmetric_tilde
    end do;
  end do

  StrainForceX_int=(v1_integrand_x+v2_integrand_x+v3_integrand_x)*SurfaceElementForVelocity
  StrainForceY_int=(v1_integrand_y+v2_integrand_y+v3_integrand_y)*SurfaceElementForVelocity
  StrainForceZ_int=(v1_integrand_z+v2_integrand_z+v3_integrand_z)*SurfaceElementForVelocity

  StrainTorqueX_int=(V1TorqueIntegrandX+V2TorqueIntegrandX+V3TorqueIntegrandX)*SurfaceElementForVelocity
  StrainTorqueY_int=(V1TorqueIntegrandY+V2TorqueIntegrandY+V3TorqueIntegrandY)*SurfaceElementForVelocity
  StrainTorqueZ_int=(V1TorqueIntegrandZ+V2TorqueIntegrandZ)*SurfaceElementForVelocity

  PresForcex_int=p_integrand_x*SurfaceElementForPressure
  PresForcey_int=p_integrand_y*SurfaceElementForPressure
  PresForcez_int=p_integrand_z*SurfaceElementForPressure

  PresTorqx_int=PresTorqueIntegrandX*SurfaceElementForPressure
  PresTorqy_int=PresTorqueIntegrandY*SurfaceElementForPressure
  endif

  call addSurfaceIntegrands(NyLoc*NzLoc,StrainForceX_int,StrainForceX)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainForceY_int,StrainForceY)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainForceZ_int,StrainForceZ)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainTorqueX_int,StrainTorqueX)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainTorqueY_int,StrainTorqueY)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainTorqueZ_int,StrainTorqueZ)

  call addSurfaceIntegrands(NyLocPres*NzLocPres,PresForcex_int,PresForcex)
  call addSurfaceIntegrands(NyLocPres*NzLocPres,PresForcey_int,PresForcey)
  call addSurfaceIntegrands(NyLocPres*NzLocPres,PresForcez_int,PresForcez)
  call addSurfaceIntegrands(NyLocPres*NzLocPres,PresTorqx_int,PresTorqx)
  call addSurfaceIntegrands(NyLocPres*NzLocPres,PresTorqy_int,PresTorqy)

  ! if (irank.eq.0) print*,'Strain Torque:',StrainTorqueX,StrainTorqueY,StrainTorqueZ
  ! if (irank.eq.0) print*,'Strain Force:',StrainForceX,StrainForceY,StrainForceZ
  ! if (irank.eq.0) print*,'Pressure Force:',PresForcex,PresForcey,PresForcez
  ! if (irank.eq.0) print*,'Pressure Torque:',PresTorqx,PresTorqy
  !call SurfaceIntegralIndivEval(p_integrand_x,p_integrand_x_check)
  !if(irank.eq.0) print*,'PresForcex_int check:',PresForcex,p_integrand_x_check
end subroutine CalcSolventForceTorque_Sphd

!===============================================================================
!======================== Calculate Force and Torque ===========================
!===============================================================================
subroutine CalcSolventForceTorque_Strain_Sphd(uvel,vvel,wvel,Order)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::  Order
  real(8),dimension(1:local_length_Vel ),intent(in):: uvel,vvel,wvel
  real(8) :: StrainTorqueX,StrainTorqueY,StrainTorqueZ
  real(8) :: StrainForceX,StrainForceY,StrainForceZ

  real(8),dimension(1:NyLoc*NzLoc ):: dUdxsurf,v1_integrand_x,v1_integrand_y,v1_integrand_z
  real(8),dimension(1:NyLoc*NzLoc ):: V1TorqueIntegrandX,V1TorqueIntegrandY,V1TorqueIntegrandZ

  real(8),dimension(1:NyLoc*NzLoc ):: dVdxsurf,v2_integrand_x,v2_integrand_y,v2_integrand_z
  real(8),dimension(1:NyLoc*NzLoc ):: V2TorqueIntegrandX,V2TorqueIntegrandY,V2TorqueIntegrandZ

  real(8),dimension(1:NyLoc*NzLoc  ):: dWdxsurf,v3_integrand_x,v3_integrand_y,v3_integrand_z
  real(8),dimension(1:NyLoc*NzLoc  ):: V3TorqueIntegrandX,V3TorqueIntegrandY

  real(8),dimension(1:NyLoc*NzLoc  ):: StrainForceX_int,StrainForceY_int,StrainForceZ_int
  real(8),dimension(1:NyLoc*NzLoc  ):: StrainTorqueX_int,StrainTorqueY_int,StrainTorqueZ_int

  real(8),dimension(1:Nz+1):: zfrac
  real(8):: g,PresTorqueCoef,surfmetric_tilde, pi!,p_integrand_x_check
  integer:: j,k,j_local,k_local,bb

  ! integrands

  StrainForceX_int=0.d0;StrainForceY_int=0.d0;StrainForceZ_int=0.d0;
  StrainTorqueX_int=0.d0;StrainTorqueY_int=0.d0;StrainTorqueZ_int=0.d0;

  if (inx.eq.1) then
  pi=datan(1.d0)*4.d0
  v1_integrand_x=0.d0;v1_integrand_y=0.d0;v1_integrand_z=0.d0
  V1TorqueIntegrandX=0.d0;V1TorqueIntegrandY=0.d0;V1TorqueIntegrandZ=0.d0
  v2_integrand_x=0.d0;v2_integrand_y=0.d0;v2_integrand_z=0.d0
  V2TorqueIntegrandX=0.d0;V2TorqueIntegrandY=0.d0;V2TorqueIntegrandZ=0.d0
  v3_integrand_x=0.d0;v3_integrand_y=0.d0;;v3_integrand_z=0.d0;
  V3TorqueIntegrandX=0.d0;V3TorqueIntegrandY=0.d0
  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)
  call DuDxsurfaceUgrid(Order,uvel,dUdxsurf)
  call DuDxsurfaceUgrid(Order,vvel,dVdxsurf)
  call DuDxsurfaceUgrid(Order,wvel,dWdxsurf)


  do k=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel)
    k_local=k-min_index_Nz_vel+1
    do j=min_index_Ny_vel,max_index_Ny_vel
      j_local=j-min_index_Ny_vel+1
      bb=j_local+(k_local-1)*Nyloc
      g=dcos(yh(j))**2+(Asratio*dsin(yh(j)))**2
      surfmetric_tilde= dsqrt(Asratio**2*dsin(yh(j))**2+dcos(yh(j))**2)
      v1_integrand_x(bb)=mu2*dUdxsurf(bb)*(1.d0+(Asratio*dsin(yh(j))*dcos(zh(k)))**2/g)/surfmetric_tilde
      v1_integrand_y(bb)=mu2*dUdxsurf(bb)*Asratio**2 *dsin(yh(j))**2 *dcos(zh(k))*dsin(zh(k))/g/surfmetric_tilde
      v1_integrand_z(bb)=mu2*dUdxsurf(bb)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))/g/surfmetric_tilde

      v2_integrand_x(bb)=mu2*dVdxsurf(bb)*Asratio**2 *dsin(yh(j))**2 *dcos(zh(k))*dsin(zh(k))/g/surfmetric_tilde
      v2_integrand_y(bb)=mu2*dVdxsurf(bb)*(1.d0+(Asratio*dsin(yh(j))*dsin(zh(k)))**2/g)/surfmetric_tilde
      v2_integrand_z(bb)=mu2*dVdxsurf(bb)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))/g/surfmetric_tilde

      v3_integrand_x(bb)=mu2*dWdxsurf(bb)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))/g/surfmetric_tilde
      v3_integrand_y(bb)=mu2*dWdxsurf(bb)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))/g/surfmetric_tilde
      v3_integrand_z(bb)=mu2*dWdxsurf(bb)*(1.d0+dcos(yh(j))**2/g)/surfmetric_tilde

      V1TorqueIntegrandX(bb) = mu2*dUdxsurf(bb)/g*Asratio*(1.d0-Asratio**2)&
      *dcos(yh(j))*dsin(yh(j))**2*dcos(zh(k))*dsin(zh(k))/surfmetric_tilde
      V1TorqueIntegrandY(bb) = mu2*dUdxsurf(bb)/g*Asratio*2.d0*dcos(yh(j))*(2.d0*dcos(yh(j))**2&
      +(-2.d0*dcos(zh(k))**2+Asratio**2*(3.d0+dcos(2.d0*zh(k))))*dsin(yh(j))**2)*0.25d0 /surfmetric_tilde
      V1TorqueIntegrandZ(bb) = mu2*dUdxsurf(bb)*(-1.d0*dsin(yh(j))*dsin(zh(k)))/surfmetric_tilde

      V2TorqueIntegrandX(bb) = mu2*dVdxsurf(bb)/g*Asratio*(-2.d0*dcos(yh(j)))*( 2.d0*dcos(yh(j))**2&
      - dsin(yh(j))**2 *(Asratio**2*(-3.d0+dcos(2.d0*zh(k)))+2.d0*dsin(zh(k))**2))*0.25d0/surfmetric_tilde
      V2TorqueIntegrandY(bb) = mu2*dVdxsurf(bb)/g*Asratio*(-1.d0&
      +Asratio**2)*dcos(yh(j))*dsin(yh(j))**2*dcos(zh(k))*dsin(zh(k))/surfmetric_tilde
      V2TorqueIntegrandZ(bb) = mu2*dVdxsurf(bb)*dsin(yh(j))*dcos(zh(k))/surfmetric_tilde

      V3TorqueIntegrandX(bb) = mu2*dWdxsurf(bb)/g*(1.d0&
      +(1.d0-Asratio**2)*dcos(2.d0*yh(j)))*dsin(yh(j))*dsin(zh(k))/surfmetric_tilde
      V3TorqueIntegrandY(bb) = mu2*dWdxsurf(bb)/g*(-1.d0&
      -(1.d0-Asratio**2)*dcos(2.d0*yh(j)))*dsin(yh(j))*dcos(zh(k))/surfmetric_tilde
    end do;
  end do

  StrainForceX_int=(v1_integrand_x+v2_integrand_x+v3_integrand_x)*SurfaceElementForVelocity
  StrainForceY_int=(v1_integrand_y+v2_integrand_y+v3_integrand_y)*SurfaceElementForVelocity
  StrainForceZ_int=(v1_integrand_z+v2_integrand_z+v3_integrand_z)*SurfaceElementForVelocity

  StrainTorqueX_int=(V1TorqueIntegrandX+V2TorqueIntegrandX+V3TorqueIntegrandX)*SurfaceElementForVelocity
  StrainTorqueY_int=(V1TorqueIntegrandY+V2TorqueIntegrandY+V3TorqueIntegrandY)*SurfaceElementForVelocity
  StrainTorqueZ_int=(V1TorqueIntegrandZ+V2TorqueIntegrandZ)*SurfaceElementForVelocity
  endif

  call addSurfaceIntegrands(NyLoc*NzLoc,StrainForceX_int,StrainForceX)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainForceY_int,StrainForceY)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainForceZ_int,StrainForceZ)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainTorqueX_int,StrainTorqueX)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainTorqueY_int,StrainTorqueY)
  call addSurfaceIntegrands(NyLoc*NzLoc,StrainTorqueZ_int,StrainTorqueZ)

  if (irank.eq.0) print*,'Strain Torque:',StrainTorqueX,StrainTorqueY,StrainTorqueZ
  if (irank.eq.0) print*,'Strain Force:',StrainForceX,StrainForceY,StrainForceZ

end subroutine CalcSolventForceTorque_Strain_Sphd

!===============================================================================
!======================== Calculate Elastic Force and Torque ===========================
!===============================================================================
subroutine CalcElasticForceTorque_sphd( Config11,Config22,Config33,&
  Config12,Config13,Config23,ffeneP,&
  Elast_For_x,Elast_For_y,Elast_For_z,&
  Elast_Toq_x,Elast_Toq_y,Elast_Toq_z )
  use module_grid
  use module_MPI
  implicit none
  real(8),dimension(1:local_length_Pres ),intent(in):: Config11,Config22,Config33
  real(8),dimension(1:local_length_Pres ),intent(in):: Config12,Config13,Config23,ffeneP
  real(8),intent(out):: Elast_For_x,Elast_For_y,Elast_For_z
  real(8),intent(out):: Elast_Toq_x,Elast_Toq_y,Elast_Toq_z

  real(8),dimension(1:NyLocPres*NzLocPres):: For1,For2,For3,Tor1,Tor2,Tor3
  real(8),dimension(1:Nz+1):: zfrac

  integer:: j,k,bblocal,j_local,k_local
  real(8),dimension(1:3,1:3)::R,Psimatrix
  real(8),dimension(1:3):: LogL,L
  real(8),dimension(1:6):: c
  real(8):: T11,T22,T33,T12,T13,T23,pi,surfmetric_tilde
  For1=0.d0;For2=0.d0;For3=0.d0;
  Tor1=0.d0;Tor2=0.d0;Tor3=0.d0;
  if(inx.eq.1) then
  pi=datan(1.d0)*4.d0
  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)
  do  k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
    k_local=k-min_index_Nz_pres+1
    do j=min_index_Ny_pres,max_index_Ny_pres
      j_local=j-min_index_Ny_pres+1
      bblocal=j_local+(k_local-1)*NyLocPres
      Psimatrix(1,1)=Config11(bblocal);Psimatrix(1,2)=Config12(bblocal);Psimatrix(1,3)=Config13(bblocal);
      Psimatrix(2,1)=Config12(bblocal);Psimatrix(2,2)=Config22(bblocal);Psimatrix(2,3)=Config23(bblocal);
      Psimatrix(3,1)=Config13(bblocal);Psimatrix(3,2)=Config23(bblocal);Psimatrix(3,3)=Config33(bblocal);
      call DSYEVJ3(Psimatrix, R, LogL)
      L(1)=dexp(LogL(1));L(2)=dexp(LogL(2));L(3)=dexp(LogL(3));
      ! b) Obtain c= R.exp(Log(L)).R^T
      call R_Diag_RT(R,L,c)
      !call cFromPsi(R,L,c)
      if (feneP.eq.1) then
        T11=mu2*(fFENEP(bblocal)*c(1)-bPoly)*poly_conc_pres(bblocal)/De;
        T22=mu2*(fFENEP(bblocal)*c(2)-bPoly)*poly_conc_pres(bblocal)/De;
        T33=mu2*(fFENEP(bblocal)*c(3)-bPoly)*poly_conc_pres(bblocal)/De;
        T12=mu2*(fFENEP(bblocal)*c(4))*poly_conc_pres(bblocal)/De;
        T13=mu2*(fFENEP(bblocal)*c(5))*poly_conc_pres(bblocal)/De;
        T23=mu2*(fFENEP(bblocal)*c(6))*poly_conc_pres(bblocal)/De;
      elseif (feneCR.eq.1) then
        T11=mu2*fFENEP(bblocal)*(c(1)-1.d0)*poly_conc_pres(bblocal)/De;
        T22=mu2*fFENEP(bblocal)*(c(2)-1.d0)*poly_conc_pres(bblocal)/De;
        T33=mu2*fFENEP(bblocal)*(c(3)-1.d0)*poly_conc_pres(bblocal)/De;
        T12=mu2*(fFENEP(bblocal)*c(4))*poly_conc_pres(bblocal)/De;
        T13=mu2*(fFENEP(bblocal)*c(5))*poly_conc_pres(bblocal)/De;
        T23=mu2*(fFENEP(bblocal)*c(6))*poly_conc_pres(bblocal)/De;
      elseif (Oldroyd.eq.1.or.Geisekus.eq.1.or.EVP.eq.1) then
        T11=mu2*(c(1)-1.d0)*poly_conc_pres(bblocal)/De;
        T22=mu2*(c(2)-1.d0)*poly_conc_pres(bblocal)/De;
        T33=mu2*(c(3)-1.d0)*poly_conc_pres(bblocal)/De;
        T12=mu2*(c(4)     )*poly_conc_pres(bblocal)/De;
        T13=mu2*(c(5)     )*poly_conc_pres(bblocal)/De;
        T23=mu2*(c(6)     )*poly_conc_pres(bblocal)/De;
      else
        STOP '***** Need to have some constitutive model *****'
      endif
      surfmetric_tilde= dsqrt(Asratio**2*dsin(y(j))**2+dcos(y(j))**2)

      For1(bbLocal)=(T13*dcos(y(j))+Asratio*dsin(y(j))*(T11*dcos(zfrac(k))+T12*dsin(zfrac(k))))/surfmetric_tilde
      For2(bbLocal)=(T23*dcos(y(j))+Asratio*dsin(y(j))*(T12*dcos(zfrac(k))+T22*dsin(zfrac(k))))/surfmetric_tilde
      For3(bbLocal)=(T33*dcos(y(j))+Asratio*dsin(y(j))*(T13*dcos(zfrac(k))+T23*dsin(zfrac(k))))/surfmetric_tilde

      Tor1(bbLocal)=(-Asratio*T23*dcos(y(j))**2 + &
      Asratio*dsin(y(j))**2*dsin(zfrac(k))*(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))) - &
      dcos(y(j))*dsin(y(j))*(Asratio**2*T12*dcos(zfrac(k)) + (Asratio**2*T22 - T33)*dsin(zfrac(k))))/surfmetric_tilde

      Tor2(bbLocal)=(Asratio*T13*dcos(y(j))**2 + &
      dcos(y(j))*dsin(y(j))*((Asratio**2*T11 - T33)*dcos(zfrac(k)) + Asratio**2*T12*dsin(zfrac(k))) - &
      Asratio*dcos(zfrac(k))*dsin(y(j))**2 *(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))))/surfmetric_tilde

      Tor3(bbLocal)=dsin(y(j))*(dcos(y(j))*(T23*dcos(zfrac(k)) - T13*dsin(zfrac(k))) + &
      Asratio*dsin(y(j))* (T12*dcos(2.d0*zfrac(k)) + (-T11 + T22)*dcos(zfrac(k))*dsin(zfrac(k))))/surfmetric_tilde
    end do ;
  end do
  endif
  call addSurfaceIntegrands(NyLocPres*NzLocPres,For1*SurfaceElementForPressure,Elast_For_x)
  call addSurfaceIntegrands(NyLocPres*NzLocPres,For2*SurfaceElementForPressure,Elast_For_y)
  call addSurfaceIntegrands(NyLocPres*NzLocPres,For3*SurfaceElementForPressure,Elast_For_z)
  call addSurfaceIntegrands(NyLocPres*NzLocPres,Tor1*SurfaceElementForPressure,Elast_Toq_x)
  call addSurfaceIntegrands(NyLocPres*NzLocPres,Tor2*SurfaceElementForPressure,Elast_Toq_y)
  call addSurfaceIntegrands(NyLocPres*NzLocPres,Tor3*SurfaceElementForPressure,Elast_Toq_z)

end subroutine CalcElasticForceTorque_sphd

subroutine ndotsurfstress(n_Force_n_,T11_,T22_,T33_,T12_,T13_,T23_,&
xi2_,xi3_,&
NyLocPresPAD,NxLocPresPAD)
use module_MPI
use module_grid
implicit none
integer, intent(in):: NyLocPresPAD,NxLocPresPAD
real(8), dimension(1:NyLocPresPAD,1:NzLocPres-1,1:NxLocPresPAD), intent(in) :: &
T11_,T22_,T33_,T12_,T13_,T23_
real(8), dimension(1:NyLocPresPAD), intent(in):: xi2_
real(8), dimension(1:(NzLocPres-1)), intent(in):: xi3_
real(8), dimension(1:NyLocPresPAD,1:NzLocPres-1), intent(out) :: n_Force_n_

integer:: i2,i3

do i3=1,(NzLocPres-1)
  do i2=1,NyLocPresPAD
    n_Force_n_(i2,i3)=&
    (T33_(i2,i3,1)*dcos(xi2_(i2))**2 + &
    Asratio*(Asratio*T11_(i2,i3,1)*dcos(xi3_(i3))**2*dsin(xi2_(i2))**2 + &
    T13_(i2,i3,1)*dcos(xi3_(i3))*dsin(2.d0*xi2_(i2)) + &
    dsin(xi3_(i3))* (T23_(i2,i3,1)*dsin(2.d0*xi2_(i2))+ &
    Asratio*dsin(xi2_(i2))**2*(2.d0*T12_(i2,i3,1)*dcos(xi3_(i3)) + &
    T22_(i2,i3,1)*dsin(xi3_(i3))) ) ) )/(dcos(xi2_(i2))**2 + Asratio**2*dsin(xi2_(i2))**2)
  end do
end do

end subroutine ndotsurfstress

!===============================================================================
!======================== Calculate Elastic Stresslet ===========================
!===============================================================================

subroutine CalcElasticStresslet( Stresslet_11,Stresslet_22,Stresslet_33,&
  Stresslet_12,Stresslet_13,Stresslet_23 )
  use module_grid
  use module_MPI
  implicit none
  real(8),intent(out):: Stresslet_11,Stresslet_22,Stresslet_33
  real(8),intent(out):: Stresslet_12,Stresslet_13,Stresslet_23


  real(8),dimension(1:NyLocPres,1:NzLocPres):: Str11,Str22,Str33,Str12,Str13,Str23

  real(8),dimension(1:Nz+1):: zfrac

  integer:: j,k,bblocal,j_local,k_local
  real(8):: T11,T22,T33,T12,T13,T23,pi

  pi=datan(1.d0)*4.d0

  if (irank.eq.NProcCentral) print*,'Undisturbed Elastic Stresslet components :',&
  ElastStress11_U0*4.d0*pi/3.d0*Asratio,ElastStress22_U0*4.d0*pi/3.d0*Asratio,ElastStress33_U0*4.d0*pi/3.d0*Asratio,&
  ElastStress12_U0*4.d0*pi/3.d0*Asratio,ElastStress13_U0*4.d0*pi/3.d0*Asratio,ElastStress23_U0*4.d0*pi/3.d0*Asratio

  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)

  Str11=0.d0;Str22=0.d0;Str33=0.d0;
  Str12=0.d0;Str13=0.d0;Str23=0.d0;
  !  do k=2,Nz; do j=2,Ny
  !  bblocal=j+(k-1)*(Ny+1)
  do  k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
    k_local=k-min_index_Nz_pres+1
    do j=min_index_Ny_pres,max_index_Ny_pres
      j_local=j-min_index_Ny_pres+1
      bblocal=j_local+(k_local-1)*NyLocPres

      T11=ElastStress11(bblocal)+ElastStress11_U0
      T22=ElastStress22(bblocal)+ElastStress22_U0
      T33=ElastStress33(bblocal)+ElastStress33_U0
      T12=ElastStress12(bblocal)+ElastStress12_U0
      T13=ElastStress13(bblocal)+ElastStress13_U0
      T23=ElastStress23(bblocal)+ElastStress23_U0

      Str11(j_local,k_local)=1.d0/3.d0* dsin(y(j))*(-Asratio*T33*dcos(y(j))**2  &
      + 2.d0*Asratio*T11*dcos(zfrac(k))**2*dsin(y(j))**2 -Asratio*T22*dsin(y(j))**2*dsin(zfrac(k))**2 - &
      dcos(y(j))*dsin(y(j))*(Asratio**2*T13*dcos(zfrac(k)) + (1.d0 + Asratio**2)*T23*dsin(zfrac(k))) + &
      dcos(zfrac(k))*(T13* dsin(2.d0*y(j)) + Asratio*T12*dsin(y(j))**2*dsin(zfrac(k))))

      Str22(j_local,k_local)=   -(1.d0/3.d0)*dsin(y(j))*(Asratio*T33*dcos(y(j))**2 + &
      dcos(y(j))*dsin(y(j))*((1.d0 + Asratio**2)*T13*dcos(zfrac(k)) + (-2.d0 + Asratio**2)*T23*dsin(zfrac(k))) + &
      Asratio*dsin(y(j))**2*(T11*dcos(zfrac(k))**2 - T12*dcos(zfrac(k))*dsin(zfrac(k)) - 2.d0*T22*dsin(zfrac(k))**2))

      Str33(j_local,k_local)=1.d0/3.d0*dsin(y(j))*(2.d0 *Asratio*T33*dcos(y(j))**2 &
      + (-1.d0 + 2.d0* Asratio**2)*dcos(y(j))*dsin(y(j))* (T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))) - &
      Asratio*dsin(y(j))**2*(T11*dcos(zfrac(k))**2 + T22*dsin(zfrac(k))**2 + T12*dsin(2.d0*zfrac(k))))

      Str12(j_local,k_local)=1.d0*0.5d0*dsin(y(j))**2*(dcos(y(j))*(T23*dcos(zfrac(k)) + T13*dsin(zfrac(k))) + &
      Asratio*dsin(y(j))*(T12 + (T11 + T22)*dcos(zfrac(k))*dsin(zfrac(k))))

      Str13(j_local,k_local)=1.d0*0.5d0*dsin(y(j))*(Asratio*T13*dcos(y(j))**2 + &
      dcos(y(j))*dsin(y(j))*((Asratio**2*T11 + T33)*dcos(zfrac(k)) + Asratio**2*T12*dsin(zfrac(k))) + &
      Asratio*dcos(zfrac(k))*dsin(y(j))**2*(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))))

      Str23(j_local,k_local)=1.d0*0.5d0*dsin(y(j))*(Asratio*T23*dcos(y(j))**2 + &
      Asratio*dsin(y(j))**2*dsin(zfrac(k))*(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))) + &
      dcos(y(j))*dsin(y(j))*(Asratio**2*T12*dcos(zfrac(k)) + (Asratio**2*T22 + T33)*dsin(zfrac(k))))

    end do ;
  end do

  call Integratoryzpar(Str11,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_11,1,1)
  call Integratoryzpar(Str22,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_22,1,1)
  call Integratoryzpar(Str33,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_33,1,1)
  call Integratoryzpar(Str12,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_12,1,1)
  call Integratoryzpar(Str13,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_13,1,1)
  call Integratoryzpar(Str23,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_23,1,1)

  !print*,'_____________________ Elastic Stresslet Start ____________________'
  !print*,'Elastic Stresslet trace and deviatoric :',&
  !Stresslet_11+Stresslet_22+Stresslet_33,Stresslet_33-(Stresslet_11+Stresslet_22+Stresslet_33)/3.d0

  !print*,'_________________________ Elastic Stresslet End   ________________________'

end subroutine CalcElasticStresslet

subroutine CalcViscousStresslet( dudx_,dvdx_,dwdx_,&
  dudy_,dvdy_,dwdy_,&
  dudz_,dvdz_,dwdz_,&
  Stresslet_11,Stresslet_22,Stresslet_33,&
  Stresslet_12,Stresslet_13,Stresslet_23 )
  use module_grid
  use module_MPI
  implicit none
  real(8), dimension(1:local_length_Pres),intent(in) :: dudx_,dvdx_,dwdx_
  real(8), dimension(1:local_length_Pres),intent(in) :: dudy_,dvdy_,dwdy_
  real(8), dimension(1:local_length_Pres),intent(in) :: dudz_,dvdz_,dwdz_

  real(8),intent(out):: Stresslet_11,Stresslet_22,Stresslet_33
  real(8),intent(out):: Stresslet_12,Stresslet_13,Stresslet_23

  real(8),dimension(1:NyLocPres,1:NzLocPres):: Str11,Str22,Str33,Str12,Str13,Str23

  real(8),dimension(1:Nz+1):: zfrac

  integer:: j,k,bblocal,j_local,k_local
  real(8):: T11,T22,T33,T12,T13,T23,pi
  pi=datan(1.d0)*4.d0

  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)


  Str11=0.d0;Str22=0.d0;Str33=0.d0;
  Str12=0.d0;Str13=0.d0;Str23=0.d0;
  !do k=2,Nz; do j=2,Ny
  !bblocal=j+(k-1)*(Ny+1)
  do  k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
    k_local=k-min_index_Nz_pres+1
    do j=min_index_Ny_pres,max_index_Ny_pres
      j_local=j-min_index_Ny_pres+1
      bblocal=j_local+(k_local-1)*NyLocPres
      T11=mu2*(2.d0*dudx_(bblocal));
      T22=mu2*(2.d0*dvdy_(bblocal));
      T33=mu2*(2.d0*dwdz_(bblocal));
      T12=mu2*(dvdx_(bblocal)+dudy_(bblocal));
      T13=mu2*(dwdx_(bblocal)+dudz_(bblocal));
      T23=mu2*(dvdz_(bblocal)+dwdy_(bblocal));

      Str11(j_local,k_local)=1.d0/3.d0* dsin(y(j))*(-Asratio*T33*dcos(y(j))**2  &
      + 2.d0*Asratio*T11*dcos(zfrac(k))**2*dsin(y(j))**2 -Asratio*T22*dsin(y(j))**2*dsin(zfrac(k))**2 - &
      dcos(y(j))*dsin(y(j))*(Asratio**2*T13*dcos(zfrac(k)) + (1.d0 + Asratio**2)*T23*dsin(zfrac(k))) + &
      dcos(zfrac(k))*(T13* dsin(2.d0*y(j)) + Asratio*T12*dsin(y(j))**2*dsin(zfrac(k))))

      Str22(j_local,k_local)=   -(1.d0/3.d0)*dsin(y(j))*(Asratio*T33*dcos(y(j))**2 + &
      dcos(y(j))*dsin(y(j))*((1.d0 + Asratio**2)*T13*dcos(zfrac(k)) + (-2.d0 + Asratio**2)*T23*dsin(zfrac(k))) + &
      Asratio*dsin(y(j))**2*(T11*dcos(zfrac(k))**2 - T12*dcos(zfrac(k))*dsin(zfrac(k)) - 2.d0*T22*dsin(zfrac(k))**2))

      Str33(j_local,k_local)=1.d0/3.d0*dsin(y(j))*(2.d0 *Asratio*T33*dcos(y(j))**2 &
      + (-1.d0 + 2.d0* Asratio**2)*dcos(y(j))*dsin(y(j))* (T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))) - &
      Asratio*dsin(y(j))**2*(T11*dcos(zfrac(k))**2 + T22*dsin(zfrac(k))**2 + T12*dsin(2.d0*zfrac(k))))

      Str12(j_local,k_local)=1.d0*0.5d0*dsin(y(j))**2*(dcos(y(j))*(T23*dcos(zfrac(k)) + T13*dsin(zfrac(k))) + &
      Asratio*dsin(y(j))*(T12 + (T11 + T22)*dcos(zfrac(k))*dsin(zfrac(k))))

      Str13(j_local,k_local)=1.d0*0.5d0*dsin(y(j))*(Asratio*T13*dcos(y(j))**2 + &
      dcos(y(j))*dsin(y(j))*((Asratio**2*T11 + T33)*dcos(zfrac(k)) + Asratio**2*T12*dsin(zfrac(k))) + &
      Asratio*dcos(zfrac(k))*dsin(y(j))**2*(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))))

      Str23(j_local,k_local)=1.d0*0.5d0*dsin(y(j))*(Asratio*T23*dcos(y(j))**2 + &
      Asratio*dsin(y(j))**2*dsin(zfrac(k))*(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))) + &
      dcos(y(j))*dsin(y(j))*(Asratio**2*T12*dcos(zfrac(k)) + (Asratio**2*T22 + T33)*dsin(zfrac(k))))

    end do ;
  end do

  call Integratoryzpar(Str11,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_11,1,1)
  call Integratoryzpar(Str22,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_22,1,1)
  call Integratoryzpar(Str33,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_33,1,1)
  call Integratoryzpar(Str12,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_12,1,1)
  call Integratoryzpar(Str13,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_13,1,1)
  call Integratoryzpar(Str23,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_23,1,1)

  !print*,'_____________________ Viscous Stresslet Start ____________________'
  !print*,'Viscous Stresslet  :',&
  !Stresslet_11,Stresslet_22,Stresslet_33,Stresslet_12,Stresslet_13,Stresslet_23
  !print*,'Viscous Stresslet trace and deviatoric :',&
  !Stresslet_11+Stresslet_22+Stresslet_33,Stresslet_33-(Stresslet_11+Stresslet_22+Stresslet_33)/3.d0
  !print*,'_________________________ Viscous Stresslet End   ________________________'

end subroutine CalcViscousStresslet

subroutine CalcPressureStresslet( pressure,Stresslet_11,Stresslet_22,Stresslet_33,&
  Stresslet_12,Stresslet_13,Stresslet_23 )
  use module_grid
  use module_MPI
  implicit none
  real(8), dimension(1:local_length_Pres),intent(in) :: pressure

  real(8),intent(out):: Stresslet_11,Stresslet_22,Stresslet_33
  real(8),intent(out):: Stresslet_12,Stresslet_13,Stresslet_23

  real(8),dimension(1:NyLocPres,1:NzLocPres):: Str11,Str22,Str33,Str12,Str13,Str23
  real(8),dimension(1:NyLocPres,1:NzLocPres):: pressurf
  real(8),dimension(1:Nz+1):: zfrac

  integer:: j,k,bblocal,j_local,k_local
  real(8):: T11,T22,T33,T12,T13,T23,pi
  pi=datan(1.d0)*4.d0

  call PtoSurfUgrid(LagOrderLapX,pressure,pressurf)

  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)


  Str11=0.d0;Str22=0.d0;Str33=0.d0;
  Str12=0.d0;Str13=0.d0;Str23=0.d0;
  T12=0.d0; T13=0.d0; T23=0.d0;
  !  do k=2,Nz; do j=2,Ny
  !    bblocal=j+(k-1)*(Ny+1)
  do  k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
    k_local=k-min_index_Nz_pres+1
    do j=min_index_Ny_pres,max_index_Ny_pres
      j_local=j-min_index_Ny_pres+1
      bblocal=j_local+(k_local-1)*NyLocPres
      T11=-1.d0*pressurf(j_local,k_local);
      T22=-1.d0*pressurf(j_local,k_local);
      T33=-1.d0*pressurf(j_local,k_local);

      Str11(j_local,k_local)=1.d0/3.d0* dsin(y(j))*(-Asratio*T33*dcos(y(j))**2  &
      + 2.d0*Asratio*T11*dcos(zfrac(k))**2*dsin(y(j))**2 -Asratio*T22*dsin(y(j))**2*dsin(zfrac(k))**2 - &
      dcos(y(j))*dsin(y(j))*(Asratio**2*T13*dcos(zfrac(k)) + (1.d0 + Asratio**2)*T23*dsin(zfrac(k))) + &
      dcos(zfrac(k))*(T13* dsin(2.d0*y(j)) + Asratio*T12*dsin(y(j))**2*dsin(zfrac(k))))

      Str22(j_local,k_local)=   -(1.d0/3.d0)*dsin(y(j))*(Asratio*T33*dcos(y(j))**2 + &
      dcos(y(j))*dsin(y(j))*((1.d0 + Asratio**2)*T13*dcos(zfrac(k)) + (-2.d0 + Asratio**2)*T23*dsin(zfrac(k))) + &
      Asratio*dsin(y(j))**2*(T11*dcos(zfrac(k))**2 - T12*dcos(zfrac(k))*dsin(zfrac(k)) - 2.d0*T22*dsin(zfrac(k))**2))

      Str33(j_local,k_local)=1.d0/3.d0*dsin(y(j))*(2.d0 *Asratio*T33*dcos(y(j))**2 &
      + (-1.d0 + 2.d0* Asratio**2)*dcos(y(j))*dsin(y(j))* (T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))) - &
      Asratio*dsin(y(j))**2*(T11*dcos(zfrac(k))**2 + T22*dsin(zfrac(k))**2 + T12*dsin(2.d0*zfrac(k))))

      Str12(j_local,k_local)=1.d0*0.5d0*dsin(y(j))**2*(dcos(y(j))*(T23*dcos(zfrac(k)) + T13*dsin(zfrac(k))) + &
      Asratio*dsin(y(j))*(T12 + (T11 + T22)*dcos(zfrac(k))*dsin(zfrac(k))))

      Str13(j_local,k_local)=1.d0*0.5d0*dsin(y(j))*(Asratio*T13*dcos(y(j))**2 + &
      dcos(y(j))*dsin(y(j))*((Asratio**2*T11 + T33)*dcos(zfrac(k)) + Asratio**2*T12*dsin(zfrac(k))) + &
      Asratio*dcos(zfrac(k))*dsin(y(j))**2*(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))))

      Str23(j_local,k_local)=1.d0*0.5d0*dsin(y(j))*(Asratio*T23*dcos(y(j))**2 + &
      Asratio*dsin(y(j))**2*dsin(zfrac(k))*(T13*dcos(zfrac(k)) + T23*dsin(zfrac(k))) + &
      dcos(y(j))*dsin(y(j))*(Asratio**2*T12*dcos(zfrac(k)) + (Asratio**2*T22 + T33)*dsin(zfrac(k))))

    end do ;
  end do

  call Integratoryzpar(Str11,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_11,1,1)
  call Integratoryzpar(Str22,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_22,1,1)
  call Integratoryzpar(Str33,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_33,1,1)
  call Integratoryzpar(Str12,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_12,1,1)
  call Integratoryzpar(Str13,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_13,1,1)
  call Integratoryzpar(Str23,NyLocPres,Ny+1,Nz+1,Ny_others_Pres,y,zfrac,Stresslet_23,1,1)

  !print*,'_____________________ Pressure Stresslet Start ____________________'
  !print*,'Pressure Stresslet  :',&
  !Stresslet_11,Stresslet_22,Stresslet_33,Stresslet_12,Stresslet_13,Stresslet_23
  !print*,'Pressure Stresslet trace and deviatoric :',&
  !Stresslet_11+Stresslet_22+Stresslet_33,Stresslet_33-(Stresslet_11+Stresslet_22+Stresslet_33)/3.d0
  !print*,'_________________________ Newtonian Stresslet End   ________________________'

end subroutine CalcPressureStresslet

! ===============================================================================
subroutine CalcElasticPIPSQuadGauss(PIPSDeviat_Partl_,&
  PIPSDeviat_Fluid_StreamlineThresh_,PIPSDeviat_Fluid_StreamlineThresh_b_,&
  PIPSDeviat_regions_1_,PIPSDeviat_Fluid_near_1_,PIPSDeviat_Fluid_mid_1_,PIPSDeviat_Fluid_far_1_,&
  PIPSDeviat_regions_2_,PIPSDeviat_Fluid_near_2_,PIPSDeviat_Fluid_mid_2_,PIPSDeviat_Fluid_far_2_,&
  PIPSDeviat_regions_3_,PIPSDeviat_Fluid_near_3_,PIPSDeviat_Fluid_mid_3_,PIPSDeviat_Fluid_far_3_,&
  PIPSDeviat_regions_4_,PIPSDeviat_Fluid_near_4_,PIPSDeviat_Fluid_mid_4_,PIPSDeviat_Fluid_far_4_,&
  PIPSDeviat_regions_5_,PIPSDeviat_Fluid_near_5_,PIPSDeviat_Fluid_mid_5_,PIPSDeviat_Fluid_far_5_,&
  PIPSDeviat_regions_6_,PIPSDeviat_Fluid_near_6_,PIPSDeviat_Fluid_mid_6_,PIPSDeviat_Fluid_far_6_,&
  PIPSDeviat_regions_7_,PIPSDeviat_Fluid_near_7_,PIPSDeviat_Fluid_mid_7_,PIPSDeviat_Fluid_far_7_,&
  PIPSDeviat_regions_1b_,PIPSDeviat_Fluid_near_1b_,PIPSDeviat_Fluid_mid_1b_,PIPSDeviat_Fluid_far_1b_,&
  PIPSDeviat_regions_2b_,PIPSDeviat_Fluid_near_2b_,PIPSDeviat_Fluid_mid_2b_,PIPSDeviat_Fluid_far_2b_,&
  PIPSDeviat_regions_3b_,PIPSDeviat_Fluid_near_3b_,PIPSDeviat_Fluid_mid_3b_,PIPSDeviat_Fluid_far_3b_,&
  PIPSDeviat_regions_4b_,PIPSDeviat_Fluid_near_4b_,PIPSDeviat_Fluid_mid_4b_,PIPSDeviat_Fluid_far_4b_,&
  PIPSDeviat_regions_5b_,PIPSDeviat_Fluid_near_5b_,PIPSDeviat_Fluid_mid_5b_,PIPSDeviat_Fluid_far_5b_,&
  PIPSDeviat_regions_6b_,PIPSDeviat_Fluid_near_6b_,PIPSDeviat_Fluid_mid_6b_,PIPSDeviat_Fluid_far_6b_,&
  PIPSDeviat_regions_7b_,PIPSDeviat_Fluid_near_7b_,PIPSDeviat_Fluid_mid_7b_,PIPSDeviat_Fluid_far_7b_)

  use module_grid
  use module_MPI

  implicit none
  include 'mpif.h'

  real(8),intent(out):: PIPSDeviat_Fluid_StreamlineThresh_
  real(8),intent(out):: PIPSDeviat_Fluid_StreamlineThresh_b_
  real(8),intent(out):: PIPSDeviat_Partl_
  real(8),intent(out):: PIPSDeviat_regions_1_,PIPSDeviat_Fluid_near_1_,PIPSDeviat_Fluid_mid_1_,PIPSDeviat_Fluid_far_1_
  real(8),intent(out):: PIPSDeviat_regions_2_,PIPSDeviat_Fluid_near_2_,PIPSDeviat_Fluid_mid_2_,PIPSDeviat_Fluid_far_2_
  real(8),intent(out):: PIPSDeviat_regions_3_,PIPSDeviat_Fluid_near_3_,PIPSDeviat_Fluid_mid_3_,PIPSDeviat_Fluid_far_3_
  real(8),intent(out):: PIPSDeviat_regions_4_,PIPSDeviat_Fluid_near_4_,PIPSDeviat_Fluid_mid_4_,PIPSDeviat_Fluid_far_4_
  real(8),intent(out):: PIPSDeviat_regions_5_,PIPSDeviat_Fluid_near_5_,PIPSDeviat_Fluid_mid_5_,PIPSDeviat_Fluid_far_5_
  real(8),intent(out):: PIPSDeviat_regions_6_,PIPSDeviat_Fluid_near_6_,PIPSDeviat_Fluid_mid_6_,PIPSDeviat_Fluid_far_6_
  real(8),intent(out):: PIPSDeviat_regions_7_,PIPSDeviat_Fluid_near_7_,PIPSDeviat_Fluid_mid_7_,PIPSDeviat_Fluid_far_7_

  real(8),intent(out):: PIPSDeviat_regions_1b_,PIPSDeviat_Fluid_near_1b_,PIPSDeviat_Fluid_mid_1b_,PIPSDeviat_Fluid_far_1b_
  real(8),intent(out):: PIPSDeviat_regions_2b_,PIPSDeviat_Fluid_near_2b_,PIPSDeviat_Fluid_mid_2b_,PIPSDeviat_Fluid_far_2b_
  real(8),intent(out):: PIPSDeviat_regions_3b_,PIPSDeviat_Fluid_near_3b_,PIPSDeviat_Fluid_mid_3b_,PIPSDeviat_Fluid_far_3b_
  real(8),intent(out):: PIPSDeviat_regions_4b_,PIPSDeviat_Fluid_near_4b_,PIPSDeviat_Fluid_mid_4b_,PIPSDeviat_Fluid_far_4b_
  real(8),intent(out):: PIPSDeviat_regions_5b_,PIPSDeviat_Fluid_near_5b_,PIPSDeviat_Fluid_mid_5b_,PIPSDeviat_Fluid_far_5b_
  real(8),intent(out):: PIPSDeviat_regions_6b_,PIPSDeviat_Fluid_near_6b_,PIPSDeviat_Fluid_mid_6b_,PIPSDeviat_Fluid_far_6b_
  real(8),intent(out):: PIPSDeviat_regions_7b_,PIPSDeviat_Fluid_near_7b_,PIPSDeviat_Fluid_mid_7b_,PIPSDeviat_Fluid_far_7b_

  real(8),dimension(1:local_length_Pres):: ElastStress11Fluid,ElastStress22Fluid,ElastStress33Fluid,&
  ElastStressDeviatFluid
  real(8),dimension(1:local_length_Pres):: ElastStress11Fluid_b,ElastStress22Fluid_b,ElastStress33Fluid_b,&
  ElastStressDeviatFluid_b
  real(8),dimension(1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)::&
  ElasticStressParticle11,ElasticStressParticle22,ElasticStressParticle33,ElasticStressParticleDeviat
  real(8) :: ElastStress11Fluidmin,ElastStress22Fluidmin,ElastStress33Fluidmin
  integer :: bb

  ElastStress11Fluid=ElastStress11-Linear_ElastStress11(1+local_length_Elast_lin_internal:local_length_Elast_lin)
  ElastStress22Fluid=ElastStress22-Linear_ElastStress22(1+local_length_Elast_lin_internal:local_length_Elast_lin)
  ElastStress33Fluid=ElastStress33-Linear_ElastStress33(1+local_length_Elast_lin_internal:local_length_Elast_lin)
  ElastStressDeviatFluid=ElastStress33Fluid-1.d0*(ElastStress11Fluid+ElastStress22Fluid+ElastStress33Fluid)/3.d0

  if (inx.eq.1) then
    ElasticStressParticle11=-1.d0*(Linear_ElastStress11(1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)+ElastStress11_U0)
    ElasticStressParticle22=-1.d0*(Linear_ElastStress22(1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)+ElastStress22_U0)
    ElasticStressParticle33=-1.d0*(Linear_ElastStress33(1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)+ElastStress33_U0)
  endif
  ElasticStressParticleDeviat=ElasticStressParticle33&
  -1.d0*(ElasticStressParticle11+ElasticStressParticle22+ElasticStressParticle33)/3.d0
  if (IRANK.eq.ProcFar) then
    ElastStress11Fluidmin=abs(ElastStress11Fluid(bb_undist))!sum(abs(ElastStress11Fluid(bb1:bb2)))/dfloat((Ny+1)*(Nz+1)*layer)
    ElastStress22Fluidmin=abs(ElastStress22Fluid(bb_undist))!sum(abs(ElastStress22Fluid(bb1:bb2)))/dfloat((Ny+1)*(Nz+1)*layer)
    ElastStress33Fluidmin=abs(ElastStress33Fluid(bb_undist))!sum(abs(ElastStress33Fluid(bb1:bb2)))/dfloat((Ny+1)*(Nz+1)*layer)
  endif
  call MPI_Bcast(ElastStress11Fluidmin, 1, MPI_DOUBLE, ProcFar, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(ElastStress22Fluidmin, 1, MPI_DOUBLE, ProcFar, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(ElastStress33Fluidmin, 1, MPI_DOUBLE, ProcFar, MPI_COMM_WORLD,mpierr);
  do bb=1,local_length_Pres
    if (abs(ElastStress11Fluid(bb)).lt.ElastStress11Fluidmin*5.d0)  ElastStress11Fluid(bb)=0.d0
    if (abs(ElastStress22Fluid(bb)).lt.ElastStress22Fluidmin*5.d0)  ElastStress22Fluid(bb)=0.d0
    if (abs(ElastStress33Fluid(bb)).lt.ElastStress33Fluidmin*5.d0)  ElastStress33Fluid(bb)=0.d0
  enddo
  ElastStress11Fluid_b=ElastStress11Fluid
  ElastStress22Fluid_b=ElastStress22Fluid
  ElastStress33Fluid_b=ElastStress33Fluid

  ! Make everything outside a particular streamline zero
  do bb=1,local_length_Pres
    if (r_cart(bb)**2*abs(z_cart(bb)).gt.25.d0**3) then
      ElastStress11Fluid(bb)=0.d0
      ElastStress22Fluid(bb)=0.d0
      ElastStress33Fluid(bb)=0.d0
    endif
    if (r_cart(bb)**2*abs(z_cart(bb)).gt.50.d0**3) then
      ElastStress11Fluid_b(bb)=0.d0
      ElastStress22Fluid_b(bb)=0.d0
      ElastStress33Fluid_b(bb)=0.d0
    endif
  enddo
  ElastStressDeviatFluid=ElastStress33Fluid-1.d0*(ElastStress11Fluid+ElastStress22Fluid+ElastStress33Fluid)/3.d0
  ElastStressDeviatFluid_b=ElastStress33Fluid_b-1.d0*(ElastStress11Fluid_b+ElastStress22Fluid_b+ElastStress33Fluid_b)/3.d0

  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_StreamlineThresh_,0.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_near_1_,0.d0,10.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_near_2_,0.d0,20.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_near_3_,0.d0,30.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_near_4_,0.d0,40.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_near_5_,0.d0,50.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_near_6_,0.d0,60.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_near_7_,0.d0,70.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_mid_1_,10.d0,20.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_mid_2_,20.d0,30.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_mid_3_,30.d0,40.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_mid_4_,40.d0,50.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_mid_5_,50.d0,60.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_mid_6_,60.d0,70.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_mid_7_,70.d0,80.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_far_1_,20.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_far_2_,30.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_far_3_,40.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_far_4_,50.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_far_5_,60.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_far_6_,70.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid,PIPSDeviat_Fluid_far_7_,80.d0,RadOuter*2.d0)

  PIPSDeviat_regions_1_=PIPSDeviat_Fluid_near_1_+PIPSDeviat_Fluid_mid_1_
  PIPSDeviat_regions_2_=PIPSDeviat_Fluid_near_2_+PIPSDeviat_Fluid_mid_2_
  PIPSDeviat_regions_3_=PIPSDeviat_Fluid_near_3_+PIPSDeviat_Fluid_mid_3_
  PIPSDeviat_regions_4_=PIPSDeviat_Fluid_near_4_+PIPSDeviat_Fluid_mid_4_
  PIPSDeviat_regions_5_=PIPSDeviat_Fluid_near_5_+PIPSDeviat_Fluid_mid_5_
  PIPSDeviat_regions_6_=PIPSDeviat_Fluid_near_6_+PIPSDeviat_Fluid_mid_6_
  PIPSDeviat_regions_7_=PIPSDeviat_Fluid_near_7_+PIPSDeviat_Fluid_mid_7_

  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_StreamlineThresh_b_,0.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_near_1b_,0.d0,10.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_near_2b_,0.d0,20.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_near_3b_,0.d0,30.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_near_4b_,0.d0,40.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_near_5b_,0.d0,50.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_near_6b_,0.d0,60.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_near_7b_,0.d0,70.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_mid_1b_,10.d0,20.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_mid_2b_,20.d0,30.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_mid_3b_,30.d0,40.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_mid_4b_,40.d0,50.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_mid_5b_,50.d0,60.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_mid_6b_,60.d0,70.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_mid_7b_,70.d0,80.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_far_1b_,20.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_far_2b_,30.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_far_3b_,40.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_far_4b_,50.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_far_5b_,60.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_far_6b_,70.d0,RadOuter*2.d0)
  call FluidVolumeIntegralIndivEval(ElastStressDeviatFluid_b,PIPSDeviat_Fluid_far_7b_,80.d0,RadOuter*2.d0)

  PIPSDeviat_regions_1b_=PIPSDeviat_Fluid_near_1b_+PIPSDeviat_Fluid_mid_1b_
  PIPSDeviat_regions_2b_=PIPSDeviat_Fluid_near_2b_+PIPSDeviat_Fluid_mid_2b_
  PIPSDeviat_regions_3b_=PIPSDeviat_Fluid_near_3b_+PIPSDeviat_Fluid_mid_3b_
  PIPSDeviat_regions_4b_=PIPSDeviat_Fluid_near_4b_+PIPSDeviat_Fluid_mid_4b_
  PIPSDeviat_regions_5b_=PIPSDeviat_Fluid_near_5b_+PIPSDeviat_Fluid_mid_5b_
  PIPSDeviat_regions_6b_=PIPSDeviat_Fluid_near_6b_+PIPSDeviat_Fluid_mid_6b_
  PIPSDeviat_regions_7b_=PIPSDeviat_Fluid_near_7b_+PIPSDeviat_Fluid_mid_7b_

  call ParticleVolumeIntegralIndivEval(ElasticStressParticleDeviat,PIPSDeviat_Partl_)
!  if (IRANK.eq.NProcCentral) then
!    print*,' PIPS Total: Regions, min and stream thresh R out 25:',PIPSDeviat_Partl_+PIPSDeviat_Fluid_StreamlineThresh_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_1_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_2_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_3_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_4_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_5_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_6_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_7_
!    print*,' PIPS Total: Regions, min and stream thresh R out 50:',PIPSDeviat_Partl_+PIPSDeviat_Fluid_StreamlineThresh_b_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_1b_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_2b_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_3b_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_4b_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_5b_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_6b_,&
!    PIPSDeviat_Partl_+PIPSDeviat_regions_7b_

    !print*, '************************************************************************'
  !endif

end subroutine CalcElasticPIPSQuadGauss


! ===============================================================================
subroutine CalcElasticPIPSQuad2Gauss(&
  PIPSDeviat_Fluid_Only_StreamlineThresh_1_,&
  PIPSDeviat_Fluid_Only_StreamlineThresh_2_,&
  PIPSDeviat_Fluid_Only_StreamlineThresh_3_,&
  PIPSDeviat_Fluid_Only_StreamlineThresh_4_,&
  PIPSDeviat_Fluid_Only_StreamlineThresh_5_,&
  PIPSDeviat_Fluid_Only_StreamlineThresh_6_,&
  PIPSDeviat_Fluid_Only_StreamlineThresh_7_,&
  PIPSDeviat_Partl_)
  use module_grid
  use module_MPI

  implicit none
  include 'mpif.h'

  real(8),intent(out) :: PIPSDeviat_Fluid_Only_StreamlineThresh_1_
  real(8),intent(out) :: PIPSDeviat_Fluid_Only_StreamlineThresh_2_
  real(8),intent(out) :: PIPSDeviat_Fluid_Only_StreamlineThresh_3_
  real(8),intent(out) :: PIPSDeviat_Fluid_Only_StreamlineThresh_4_
  real(8),intent(out) :: PIPSDeviat_Fluid_Only_StreamlineThresh_5_
  real(8),intent(out) :: PIPSDeviat_Fluid_Only_StreamlineThresh_6_
  real(8),intent(out):: PIPSDeviat_Fluid_Only_StreamlineThresh_7_
  real(8),intent(out):: PIPSDeviat_Partl_

  real(8),dimension(1:local_length_Pres):: ElastStress11Fluid,ElastStress22Fluid,ElastStress33Fluid,&
  ElastStressDeviatFluid
  real(8),dimension(1:local_length_Pres):: ElastStress11Fluid_noThresh,ElastStress22Fluid_noThresh,&
  ElastStress33Fluid_noThresh
  real(8),dimension(1:local_length_Pres):: ElastStressDeviatFluid_noThresh_1
  real(8),dimension(1:local_length_Pres):: ElastStressDeviatFluid_noThresh_2
  real(8),dimension(1:local_length_Pres):: ElastStressDeviatFluid_noThresh_3
  real(8),dimension(1:local_length_Pres):: ElastStressDeviatFluid_noThresh_4
  real(8),dimension(1:local_length_Pres):: ElastStressDeviatFluid_noThresh_5
  real(8),dimension(1:local_length_Pres):: ElastStressDeviatFluid_noThresh_6
  real(8),dimension(1:local_length_Pres):: ElastStressDeviatFluid_noThresh_7
  real(8):: pi,Routside
  integer :: bb

  pi=datan(1.d0)*4.d0

  PIPSDeviat_Partl_=-4.d0*pi/3.d0*Asratio*(ElastStress33_U0&
  -1.d0*(ElastStress11_U0+ElastStress22_U0+ElastStress33_U0)/3.d0)

  ElastStress11Fluid=ElastStress11
  ElastStress22Fluid=ElastStress22
  ElastStress33Fluid=ElastStress33
  ElastStressDeviatFluid=ElastStress33Fluid-1.d0*(ElastStress11Fluid+ElastStress22Fluid+ElastStress33Fluid)/3.d0

  ElastStress11Fluid_noThresh=ElastStress11Fluid
  ElastStress22Fluid_noThresh=ElastStress22Fluid
  ElastStress33Fluid_noThresh=ElastStress33Fluid
  ! Make everything outside a particular streamline zero
  Routside=60.d0
  do bb=1,local_length_Pres
    if (r_cart(bb)**2*abs(z_cart(bb)).gt.Routside**3) then
      ElastStress11Fluid_noThresh(bb)=0.d0
      ElastStress22Fluid_noThresh(bb)=0.d0
      ElastStress33Fluid_noThresh(bb)=0.d0
    endif
  enddo
  ElastStressDeviatFluid_noThresh_1=ElastStress33Fluid_noThresh&
  -1.d0*(ElastStress11Fluid_noThresh+ElastStress22Fluid_noThresh+ElastStress33Fluid_noThresh)/3.d0
  call FluidVolumeIntegralIndivEval(&
  ElastStressDeviatFluid_noThresh_1,PIPSDeviat_Fluid_Only_StreamlineThresh_1_,0.d0,RadOuter*2.d0)
  ! Make everything outside a particular streamline zero
  ElastStress11Fluid_noThresh=ElastStress11Fluid
  ElastStress22Fluid_noThresh=ElastStress22Fluid
  ElastStress33Fluid_noThresh=ElastStress33Fluid
  Routside=50.d0
  do bb=1,local_length_Pres
    if (r_cart(bb)**2*abs(z_cart(bb)).gt.Routside**3) then
      ElastStress11Fluid_noThresh(bb)=0.d0
      ElastStress22Fluid_noThresh(bb)=0.d0
      ElastStress33Fluid_noThresh(bb)=0.d0
    endif
  enddo
  ElastStressDeviatFluid_noThresh_2=ElastStress33Fluid_noThresh&
  -1.d0*(ElastStress11Fluid_noThresh+ElastStress22Fluid_noThresh+ElastStress33Fluid_noThresh)/3.d0
  call FluidVolumeIntegralIndivEval(&
  ElastStressDeviatFluid_noThresh_2,PIPSDeviat_Fluid_Only_StreamlineThresh_2_,0.d0,RadOuter*2.d0)
  ElastStress11Fluid_noThresh=ElastStress11Fluid
  ElastStress22Fluid_noThresh=ElastStress22Fluid
  ElastStress33Fluid_noThresh=ElastStress33Fluid
  Routside=40.d0
  do bb=1,local_length_Pres
    if (r_cart(bb)**2*abs(z_cart(bb)).gt.Routside**3) then
      ElastStress11Fluid_noThresh(bb)=0.d0
      ElastStress22Fluid_noThresh(bb)=0.d0
      ElastStress33Fluid_noThresh(bb)=0.d0
    endif
  enddo
  ElastStressDeviatFluid_noThresh_3=ElastStress33Fluid_noThresh&
  -1.d0*(ElastStress11Fluid_noThresh+ElastStress22Fluid_noThresh+ElastStress33Fluid_noThresh)/3.d0
  call FluidVolumeIntegralIndivEval(&
  ElastStressDeviatFluid_noThresh_3,PIPSDeviat_Fluid_Only_StreamlineThresh_3_,0.d0,RadOuter*2.d0)
  ElastStress11Fluid_noThresh=ElastStress11Fluid
  ElastStress22Fluid_noThresh=ElastStress22Fluid
  ElastStress33Fluid_noThresh=ElastStress33Fluid
  Routside=30.d0
  do bb=1,local_length_Pres
    if (r_cart(bb)**2*abs(z_cart(bb)).gt.Routside**3) then
      ElastStress11Fluid_noThresh(bb)=0.d0
      ElastStress22Fluid_noThresh(bb)=0.d0
      ElastStress33Fluid_noThresh(bb)=0.d0
    endif
  enddo
  ElastStressDeviatFluid_noThresh_4=ElastStress33Fluid_noThresh&
  -1.d0*(ElastStress11Fluid_noThresh+ElastStress22Fluid_noThresh+ElastStress33Fluid_noThresh)/3.d0
  call FluidVolumeIntegralIndivEval(&
  ElastStressDeviatFluid_noThresh_4,PIPSDeviat_Fluid_Only_StreamlineThresh_4_,0.d0,RadOuter*2.d0)
  ElastStress11Fluid_noThresh=ElastStress11Fluid
  ElastStress22Fluid_noThresh=ElastStress22Fluid
  ElastStress33Fluid_noThresh=ElastStress33Fluid
  Routside=20.d0
  do bb=1,local_length_Pres
    if (r_cart(bb)**2*abs(z_cart(bb)).gt.Routside**3) then
      ElastStress11Fluid_noThresh(bb)=0.d0
      ElastStress22Fluid_noThresh(bb)=0.d0
      ElastStress33Fluid_noThresh(bb)=0.d0
    endif
  enddo
  ElastStressDeviatFluid_noThresh_5=ElastStress33Fluid_noThresh&
  -1.d0*(ElastStress11Fluid_noThresh+ElastStress22Fluid_noThresh+ElastStress33Fluid_noThresh)/3.d0
  call FluidVolumeIntegralIndivEval(&
  ElastStressDeviatFluid_noThresh_5,PIPSDeviat_Fluid_Only_StreamlineThresh_5_,0.d0,RadOuter*2.d0)
  ElastStress11Fluid_noThresh=ElastStress11Fluid
  ElastStress22Fluid_noThresh=ElastStress22Fluid
  ElastStress33Fluid_noThresh=ElastStress33Fluid
  Routside=10.d0
  do bb=1,local_length_Pres
    if (r_cart(bb)**2*abs(z_cart(bb)).gt.Routside**3) then
      ElastStress11Fluid_noThresh(bb)=0.d0
      ElastStress22Fluid_noThresh(bb)=0.d0
      ElastStress33Fluid_noThresh(bb)=0.d0
    endif
  enddo
  ElastStressDeviatFluid_noThresh_6=ElastStress33Fluid_noThresh&
  -1.d0*(ElastStress11Fluid_noThresh+ElastStress22Fluid_noThresh+ElastStress33Fluid_noThresh)/3.d0
  call FluidVolumeIntegralIndivEval(&
  ElastStressDeviatFluid_noThresh_6,PIPSDeviat_Fluid_Only_StreamlineThresh_6_,0.d0,RadOuter*2.d0)
  ElastStress11Fluid_noThresh=ElastStress11Fluid
  ElastStress22Fluid_noThresh=ElastStress22Fluid
  ElastStress33Fluid_noThresh=ElastStress33Fluid
  Routside=5.d0
  do bb=1,local_length_Pres
    if (r_cart(bb)**2*abs(z_cart(bb)).gt.Routside**3) then
      ElastStress11Fluid_noThresh(bb)=0.d0
      ElastStress22Fluid_noThresh(bb)=0.d0
      ElastStress33Fluid_noThresh(bb)=0.d0
    endif
  enddo
  ElastStressDeviatFluid_noThresh_7=ElastStress33Fluid_noThresh&
  -1.d0*(ElastStress11Fluid_noThresh+ElastStress22Fluid_noThresh+ElastStress33Fluid_noThresh)/3.d0
  call FluidVolumeIntegralIndivEval(&
  ElastStressDeviatFluid_noThresh_7,PIPSDeviat_Fluid_Only_StreamlineThresh_7_,0.d0,RadOuter*2.d0)


  ! if (IRANK.eq.0) then
  !  print*, ' PIPS 2 total (Only Streamline Threshold)', &
  !  PIPSDeviat_Fluid_Only_StreamlineThresh_1_, &
  !  PIPSDeviat_Fluid_Only_StreamlineThresh_2_, &
  !  PIPSDeviat_Fluid_Only_StreamlineThresh_3_, &
  !  PIPSDeviat_Fluid_Only_StreamlineThresh_4_, &
  !  PIPSDeviat_Fluid_Only_StreamlineThresh_5_, &
  !  PIPSDeviat_Fluid_Only_StreamlineThresh_6_, &
  !  PIPSDeviat_Fluid_Only_StreamlineThresh_7_,PIPSDeviat_Partl_
  !   print*, '************************************************************************'
  ! endif
end subroutine CalcElasticPIPSQuad2Gauss

subroutine CalcElasticPIPSijQuadGauss(compt,ElastStressij_U0_,ElastStressij_,Linear_ElastStressij_,&
  PIPSij_Fluid_near_1_,PIPSij_Fluid_mid_1_,PIPSij_Fluid_far_1_,&
  PIPSij_Fluid_near_2_,PIPSij_Fluid_mid_2_,PIPSij_Fluid_far_2_,&
  PIPSij_Fluid_near_3_,PIPSij_Fluid_mid_3_,PIPSij_Fluid_far_3_,&
  PIPSij_Fluid_near_4_,PIPSij_Fluid_mid_4_,PIPSij_Fluid_far_4_,&
  PIPSij_Fluid_near_5_,PIPSij_Fluid_mid_5_,PIPSij_Fluid_far_5_,&
  PIPSij_Fluid_near_6_,PIPSij_Fluid_mid_6_,PIPSij_Fluid_far_6_,&
  PIPSij_Fluid_near_7_,PIPSij_Fluid_mid_7_,PIPSij_Fluid_far_7_,PIPSij_Partl_)

  use module_grid
  use module_MPI

  implicit none
  include 'mpif.h'

  integer,intent(in):: compt
  real(8),intent(in):: ElastStressij_U0_
  real(8),dimension(1:local_length_Pres),intent(in) :: ElastStressij_
  real(8),dimension(1:local_length_Elast_lin),intent(in) :: Linear_ElastStressij_

  real(8),dimension(1:local_length_Elast_lin) :: Linear_ElastStressij_mod
  real(8),intent(out) :: PIPSij_Fluid_near_1_,PIPSij_Fluid_mid_1_,PIPSij_Fluid_far_1_
  real(8),intent(out) :: PIPSij_Fluid_near_2_,PIPSij_Fluid_mid_2_,PIPSij_Fluid_far_2_
  real(8),intent(out) :: PIPSij_Fluid_near_3_,PIPSij_Fluid_mid_3_,PIPSij_Fluid_far_3_
  real(8),intent(out) :: PIPSij_Fluid_near_4_,PIPSij_Fluid_mid_4_,PIPSij_Fluid_far_4_
  real(8),intent(out) :: PIPSij_Fluid_near_5_,PIPSij_Fluid_mid_5_,PIPSij_Fluid_far_5_
  real(8),intent(out) :: PIPSij_Fluid_near_6_,PIPSij_Fluid_mid_6_,PIPSij_Fluid_far_6_
  real(8),intent(out) :: PIPSij_Fluid_near_7_,PIPSij_Fluid_mid_7_,PIPSij_Fluid_far_7_
  real(8),intent(out) :: PIPSij_Partl_

  real(8),dimension(1:local_length_Pres):: ElastStressijFluid_
  real(8),dimension(1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)::ElasticStressParticleij_
  real(8) :: ElastStressijFluidmin
  integer :: bb

  ! ElastStressijFluid_=ElastStressij_-Linear_ElastStressij_(1+local_length_Elast_lin_internal:local_length_Elast_lin)
  !
  ! if (inx.eq.1) then
  !   ElasticStressParticleij_=-1.d0*(Linear_ElastStressij_(1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)+ElastStressij_U0_)
  ! endif

  Linear_ElastStressij_mod=Linear_ElastStressij_
  if (inx.eq.1) then
    ElasticStressParticleij_=-1.d0*(Linear_ElastStressij_(1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)+ElastStressij_U0_)
  ! Modify the NxInternal+1 layer of Linear_ElastStressij_. At the moment I am just taking an average.
  ! But I should replace it with a higher order interpolation.
  Linear_ElastStressij_mod(local_length_Elast_lin_internal+1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)=&
  0.5d0*(Linear_ElastStressij_(local_length_Elast_lin_internal+1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)+&
  Linear_ElastStressij_(local_length_Elast_lin_internal-NyLocPres*NzLocPres+1:local_length_Elast_lin_internal))
  endif
  ElastStressijFluid_=ElastStressij_-Linear_ElastStressij_mod(1+local_length_Elast_lin_internal:local_length_Elast_lin)


  if (IRANK.eq.ProcFar) then
    ElastStressijFluidmin=abs(ElastStressijFluid_(bb_undist))
  endif
  call MPI_Bcast(ElastStressijFluidmin, 1, MPI_DOUBLE, ProcFar, MPI_COMM_WORLD,mpierr);
  do bb=1,local_length_Pres
    if (abs(ElastStressijFluid_(bb)).lt.ElastStressijFluidmin*5.d0)  ElastStressijFluid_(bb)=0.d0
  enddo
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_1_,0.d0,10.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_1_,10.d0,20.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_1_,20.d0,RadOuter*2.d0)

  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_2_,0.d0,20.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_2_,20.d0,30.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_2_,30.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_3_,0.d0,30.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_3_,30.d0,40.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_3_,40.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_4_,0.d0,40.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_4_,40.d0,50.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_4_,50.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_5_,0.d0,50.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_5_,50.d0,60.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_5_,60.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_6_,0.d0,60.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_6_,60.d0,70.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_6_,70.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_7_,0.d0,70.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_7_,70.d0,80.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_7_,80.d0,RadOuter*2.d0)

  call ParticleVolumeIntegralIndivEval(ElasticStressParticleij_,PIPSij_Partl_)


!if (IRANK.eq.0) then
  ! print*, ' ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ '
  !print*,' PIPS ',compt, 'Total in radius:',30,PIPSij_Partl_ +  PIPSij_Fluid_near_3_
  !print*,10,PIPSij_Partl_ +  PIPSij_Fluid_near_1_
  !print*,20,PIPSij_Partl_ +  PIPSij_Fluid_near_2_
  !print*,30,PIPSij_Partl_ +  PIPSij_Fluid_near_3_
  !print*,40,PIPSij_Partl_ +  PIPSij_Fluid_near_4_
  !print*,50,PIPSij_Partl_ +  PIPSij_Fluid_near_5_
  !print*,60,PIPSij_Partl_ +  PIPSij_Fluid_near_6_
  !print*,70,PIPSij_Partl_ +  PIPSij_Fluid_near_7_
  !print*, ' ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ '
!endif

end subroutine CalcElasticPIPSijQuadGauss


subroutine CalcElasticPIPSijQuadGauss2(compt,ElastStressij_U0_,ElastStressij_,&
  PIPSij_Fluid_near_1_,PIPSij_Fluid_mid_1_,PIPSij_Fluid_far_1_,&
  PIPSij_Fluid_near_2_,PIPSij_Fluid_mid_2_,PIPSij_Fluid_far_2_,&
  PIPSij_Fluid_near_3_,PIPSij_Fluid_mid_3_,PIPSij_Fluid_far_3_,&
  PIPSij_Fluid_near_4_,PIPSij_Fluid_mid_4_,PIPSij_Fluid_far_4_,&
  PIPSij_Fluid_near_5_,PIPSij_Fluid_mid_5_,PIPSij_Fluid_far_5_,&
  PIPSij_Fluid_near_6_,PIPSij_Fluid_mid_6_,PIPSij_Fluid_far_6_,&
  PIPSij_Fluid_near_7_,PIPSij_Fluid_mid_7_,PIPSij_Fluid_far_7_,PIPSij_Partl_)

  use module_grid
  use module_MPI

  implicit none
  include 'mpif.h'

  integer,intent(in):: compt
  real(8),intent(in):: ElastStressij_U0_
  real(8),dimension(1:local_length_Pres),intent(in) :: ElastStressij_

  real(8),intent(out) :: PIPSij_Fluid_near_1_,PIPSij_Fluid_mid_1_,PIPSij_Fluid_far_1_
  real(8),intent(out) :: PIPSij_Fluid_near_2_,PIPSij_Fluid_mid_2_,PIPSij_Fluid_far_2_
  real(8),intent(out) :: PIPSij_Fluid_near_3_,PIPSij_Fluid_mid_3_,PIPSij_Fluid_far_3_
  real(8),intent(out) :: PIPSij_Fluid_near_4_,PIPSij_Fluid_mid_4_,PIPSij_Fluid_far_4_
  real(8),intent(out) :: PIPSij_Fluid_near_5_,PIPSij_Fluid_mid_5_,PIPSij_Fluid_far_5_
  real(8),intent(out) :: PIPSij_Fluid_near_6_,PIPSij_Fluid_mid_6_,PIPSij_Fluid_far_6_
  real(8),intent(out) :: PIPSij_Fluid_near_7_,PIPSij_Fluid_mid_7_,PIPSij_Fluid_far_7_
  real(8),intent(out) :: PIPSij_Partl_

  real(8),dimension(1:local_length_Pres):: ElastStressijFluid_
  real(8),dimension(1:local_length_Elast_lin_internal+NyLocPres*NzLocPres)::ElasticStressParticleij_
  real(8) :: ElastStressijFluidmin,pi
  integer :: bb

  pi=datan(1.d0)*4.d0
  PIPSij_Partl_=-4.d0*pi/3.d0*Asratio*ElastStressij_U0_
  ElastStressijFluid_=ElastStressij_

  if (IRANK.eq.ProcFar) then
  ElastStressijFluidmin=abs(ElastStressijFluid_(bb_undist))
  endif
  call MPI_Bcast(ElastStressijFluidmin, 1, MPI_DOUBLE, ProcFar, MPI_COMM_WORLD,mpierr);
  do bb=1,local_length_Pres
    if (abs(ElastStressijFluid_(bb)).lt.ElastStressijFluidmin*5.d0)  ElastStressijFluid_(bb)=0.d0
  enddo
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_1_,0.d0,10.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_1_,10.d0,20.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_1_,20.d0,RadOuter*2.d0)

  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_2_,0.d0,20.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_2_,20.d0,30.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_2_,30.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_3_,0.d0,30.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_3_,30.d0,40.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_3_,40.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_4_,0.d0,40.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_4_,40.d0,50.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_4_,50.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_5_,0.d0,50.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_5_,50.d0,60.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_5_,60.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_6_,0.d0,60.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_6_,60.d0,70.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_6_,70.d0,RadOuter*2.d0)


  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_near_7_,0.d0,70.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_mid_7_,70.d0,80.d0)
  call FluidVolumeIntegralIndivEval(ElastStressijFluid_,PIPSij_Fluid_far_7_,80.d0,RadOuter*2.d0)

  call ParticleVolumeIntegralIndivEval(ElasticStressParticleij_,PIPSij_Partl_)

!if (IRANK.eq.0) then
  !print*, ' ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ '
  !print*,' PIPS 2',compt, 'Total in radius:',30,PIPSij_Partl_ + PIPSij_Fluid_near_3_
  !print*,10,PIPSij_Partl_ + PIPSij_Fluid_near_1_
  !print*,20,PIPSij_Partl_ + PIPSij_Fluid_near_2_
  !print*,30,PIPSij_Partl_ + PIPSij_Fluid_near_3_
  !print*,40,PIPSij_Partl_ + PIPSij_Fluid_near_4_
  !print*,50,PIPSij_Partl_ + PIPSij_Fluid_near_5_
  !print*,60,PIPSij_Partl_ + PIPSij_Fluid_near_6_
  !print*,70,PIPSij_Partl_ + PIPSij_Fluid_near_7_
  !print*, ' ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ '
!endif

end subroutine CalcElasticPIPSijQuadGauss2

subroutine CalculateandPrintRheology
  use module_rheology
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: kkk
  real(8) ::pi
  pi=datan(1.d0)*4.d0
  Stresslet_11_Newt=-0.5d0*Stresslet_Strain_Flow1_33*Strain_Flow1+Stresslet_Strain_Flow2_11*Strain_Flow2
  Stresslet_22_Newt=-0.5d0*Stresslet_Strain_Flow1_33*Strain_Flow1-1.d0*Stresslet_Strain_Flow2_11*Strain_Flow2
  Stresslet_33_Newt=Stresslet_Strain_Flow1_33*Strain_Flow1
  Stresslet_12_Newt=Stresslet_Strain_Flow2_11*Strain_Flow3
  Stresslet_13_Newt=Stresslet_Strain_Flow4_13*Strain_Flow4-1.d0*Stresslet_Rotation_Flow1_23*Rotation_Flow2
  Stresslet_23_Newt=Stresslet_Strain_Flow4_13*Strain_Flow5+Stresslet_Rotation_Flow1_23*Rotation_Flow1
if (viscsolve.eq.1) then
  if (inx.eq.1) then
    ElastStress11_U0_Stresslet=ElastStress11_U0*4.d0*pi/3.d0*Asratio
    ElastStress22_U0_Stresslet=ElastStress22_U0*4.d0*pi/3.d0*Asratio
    ElastStress33_U0_Stresslet=ElastStress33_U0*4.d0*pi/3.d0*Asratio
    ElastStress12_U0_Stresslet=ElastStress12_U0*4.d0*pi/3.d0*Asratio
    ElastStress13_U0_Stresslet=ElastStress13_U0*4.d0*pi/3.d0*Asratio
    ElastStress23_U0_Stresslet=ElastStress23_U0*4.d0*pi/3.d0*Asratio
  call CalcViscousStresslet( dudx_local_NonNewt,dvdx_local_NonNewt,dwdx_local_NonNewt,&
                dudy_local_NonNewt,dvdy_local_NonNewt,dwdy_local_NonNewt,&
                dudz_local_NonNewt,dvdz_local_NonNewt,dwdz_local_NonNewt,&
                Visc_Stresslet_11_NonNewt,Visc_Stresslet_22_NonNewt,Visc_Stresslet_33_NonNewt,&
                Visc_Stresslet_12_NonNewt,Visc_Stresslet_13_NonNewt,Visc_Stresslet_23_NonNewt )
  call CalcPressureStresslet( p_local_NonNewt,Pres_Stresslet_11_NonNewt,Pres_Stresslet_22_NonNewt,Pres_Stresslet_33_NonNewt,&
                             Pres_Stresslet_12_NonNewt,Pres_Stresslet_13_NonNewt,Pres_Stresslet_23_NonNewt )
  call CalcElasticStresslet( Elastic_Stresslet_11,Elastic_Stresslet_22,Elastic_Stresslet_33,&
                             Elastic_Stresslet_12,Elastic_Stresslet_13,Elastic_Stresslet_23 )
  endif
  if (extensionalRheology.eq.1) then
  !if (IRANK.eq.0) print*,'_____________________ Exten PIPS Start ____________________'
  call CalcElasticPIPSQuadGauss(PIPSDeviat_Partl,&
    PIPSDeviat_Fluid_StreamlineThresh,PIPSDeviat_Fluid_StreamlineThresh_b,&
  PIPSDeviat_regions_1,PIPSDeviat_Fluid_near_1,PIPSDeviat_Fluid_mid_1,PIPSDeviat_Fluid_far_1,&
  PIPSDeviat_regions_2,PIPSDeviat_Fluid_near_2,PIPSDeviat_Fluid_mid_2,PIPSDeviat_Fluid_far_2,&
  PIPSDeviat_regions_3,PIPSDeviat_Fluid_near_3,PIPSDeviat_Fluid_mid_3,PIPSDeviat_Fluid_far_3,&
  PIPSDeviat_regions_4,PIPSDeviat_Fluid_near_4,PIPSDeviat_Fluid_mid_4,PIPSDeviat_Fluid_far_4,&
  PIPSDeviat_regions_5,PIPSDeviat_Fluid_near_5,PIPSDeviat_Fluid_mid_5,PIPSDeviat_Fluid_far_5,&
  PIPSDeviat_regions_6,PIPSDeviat_Fluid_near_6,PIPSDeviat_Fluid_mid_6,PIPSDeviat_Fluid_far_6,&
  PIPSDeviat_regions_7,PIPSDeviat_Fluid_near_7,PIPSDeviat_Fluid_mid_7,PIPSDeviat_Fluid_far_7,&
  PIPSDeviat_regions_1b,PIPSDeviat_Fluid_near_1b,PIPSDeviat_Fluid_mid_1b,PIPSDeviat_Fluid_far_1b,&
  PIPSDeviat_regions_2b,PIPSDeviat_Fluid_near_2b,PIPSDeviat_Fluid_mid_2b,PIPSDeviat_Fluid_far_2b,&
  PIPSDeviat_regions_3b,PIPSDeviat_Fluid_near_3b,PIPSDeviat_Fluid_mid_3b,PIPSDeviat_Fluid_far_3b,&
  PIPSDeviat_regions_4b,PIPSDeviat_Fluid_near_4b,PIPSDeviat_Fluid_mid_4b,PIPSDeviat_Fluid_far_4b,&
  PIPSDeviat_regions_5b,PIPSDeviat_Fluid_near_5b,PIPSDeviat_Fluid_mid_5b,PIPSDeviat_Fluid_far_5b,&
  PIPSDeviat_regions_6b,PIPSDeviat_Fluid_near_6b,PIPSDeviat_Fluid_mid_6b,PIPSDeviat_Fluid_far_6b,&
  PIPSDeviat_regions_7b,PIPSDeviat_Fluid_near_7b,PIPSDeviat_Fluid_mid_7b,PIPSDeviat_Fluid_far_7b)
  call CalcElasticPIPSQuad2Gauss(&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_1,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_2,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_3,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_4,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_5,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_6,&
  PIPSDeviat_Fluid2_Only_StreamlineThresh_7,&
  PIPSDeviat_Partl2)
endif

if (generalRheology.eq.1) then

  call CalcElasticPIPSijQuadGauss(11,ElastStress11_U0,ElastStress11,Linear_ElastStress11,&
    PIPS11_Fluid_near_1,PIPS11_Fluid_mid_1,PIPS11_Fluid_far_1,&
    PIPS11_Fluid_near_2,PIPS11_Fluid_mid_2,PIPS11_Fluid_far_2,&
    PIPS11_Fluid_near_3,PIPS11_Fluid_mid_3,PIPS11_Fluid_far_3,&
    PIPS11_Fluid_near_4,PIPS11_Fluid_mid_4,PIPS11_Fluid_far_4,&
    PIPS11_Fluid_near_5,PIPS11_Fluid_mid_5,PIPS11_Fluid_far_5,&
    PIPS11_Fluid_near_6,PIPS11_Fluid_mid_6,PIPS11_Fluid_far_6,&
    PIPS11_Fluid_near_7,PIPS11_Fluid_mid_7,PIPS11_Fluid_far_7,PIPS11_Partl)

  call CalcElasticPIPSijQuadGauss(22,ElastStress22_U0,ElastStress22,Linear_ElastStress22,&
    PIPS22_Fluid_near_1,PIPS22_Fluid_mid_1,PIPS22_Fluid_far_1,&
    PIPS22_Fluid_near_2,PIPS22_Fluid_mid_2,PIPS22_Fluid_far_2,&
    PIPS22_Fluid_near_3,PIPS22_Fluid_mid_3,PIPS22_Fluid_far_3,&
    PIPS22_Fluid_near_4,PIPS22_Fluid_mid_4,PIPS22_Fluid_far_4,&
    PIPS22_Fluid_near_5,PIPS22_Fluid_mid_5,PIPS22_Fluid_far_5,&
    PIPS22_Fluid_near_6,PIPS22_Fluid_mid_6,PIPS22_Fluid_far_6,&
    PIPS22_Fluid_near_7,PIPS22_Fluid_mid_7,PIPS22_Fluid_far_7,PIPS22_Partl)

  call CalcElasticPIPSijQuadGauss(33,ElastStress33_U0,ElastStress33,Linear_ElastStress33,&
    PIPS33_Fluid_near_1,PIPS33_Fluid_mid_1,PIPS33_Fluid_far_1,&
    PIPS33_Fluid_near_2,PIPS33_Fluid_mid_2,PIPS33_Fluid_far_2,&
    PIPS33_Fluid_near_3,PIPS33_Fluid_mid_3,PIPS33_Fluid_far_3,&
    PIPS33_Fluid_near_4,PIPS33_Fluid_mid_4,PIPS33_Fluid_far_4,&
    PIPS33_Fluid_near_5,PIPS33_Fluid_mid_5,PIPS33_Fluid_far_5,&
    PIPS33_Fluid_near_6,PIPS33_Fluid_mid_6,PIPS33_Fluid_far_6,&
    PIPS33_Fluid_near_7,PIPS33_Fluid_mid_7,PIPS33_Fluid_far_7,PIPS33_Partl)

  call CalcElasticPIPSijQuadGauss(12,ElastStress12_U0,ElastStress12,Linear_ElastStress12,&
    PIPS12_Fluid_near_1,PIPS12_Fluid_mid_1,PIPS12_Fluid_far_1,&
    PIPS12_Fluid_near_2,PIPS12_Fluid_mid_2,PIPS12_Fluid_far_2,&
    PIPS12_Fluid_near_3,PIPS12_Fluid_mid_3,PIPS12_Fluid_far_3,&
    PIPS12_Fluid_near_4,PIPS12_Fluid_mid_4,PIPS12_Fluid_far_4,&
    PIPS12_Fluid_near_5,PIPS12_Fluid_mid_5,PIPS12_Fluid_far_5,&
    PIPS12_Fluid_near_6,PIPS12_Fluid_mid_6,PIPS12_Fluid_far_6,&
    PIPS12_Fluid_near_7,PIPS12_Fluid_mid_7,PIPS12_Fluid_far_7,PIPS12_Partl)

  call CalcElasticPIPSijQuadGauss(13,ElastStress13_U0,ElastStress13,Linear_ElastStress13,&
    PIPS13_Fluid_near_1,PIPS13_Fluid_mid_1,PIPS13_Fluid_far_1,&
    PIPS13_Fluid_near_2,PIPS13_Fluid_mid_2,PIPS13_Fluid_far_2,&
    PIPS13_Fluid_near_3,PIPS13_Fluid_mid_3,PIPS13_Fluid_far_3,&
    PIPS13_Fluid_near_4,PIPS13_Fluid_mid_4,PIPS13_Fluid_far_4,&
    PIPS13_Fluid_near_5,PIPS13_Fluid_mid_5,PIPS13_Fluid_far_5,&
    PIPS13_Fluid_near_6,PIPS13_Fluid_mid_6,PIPS13_Fluid_far_6,&
    PIPS13_Fluid_near_7,PIPS13_Fluid_mid_7,PIPS13_Fluid_far_7,PIPS13_Partl)

  call CalcElasticPIPSijQuadGauss(23,ElastStress23_U0,ElastStress23,Linear_ElastStress23,&
    PIPS23_Fluid_near_1,PIPS23_Fluid_mid_1,PIPS23_Fluid_far_1,&
    PIPS23_Fluid_near_2,PIPS23_Fluid_mid_2,PIPS23_Fluid_far_2,&
    PIPS23_Fluid_near_3,PIPS23_Fluid_mid_3,PIPS23_Fluid_far_3,&
    PIPS23_Fluid_near_4,PIPS23_Fluid_mid_4,PIPS23_Fluid_far_4,&
    PIPS23_Fluid_near_5,PIPS23_Fluid_mid_5,PIPS23_Fluid_far_5,&
    PIPS23_Fluid_near_6,PIPS23_Fluid_mid_6,PIPS23_Fluid_far_6,&
    PIPS23_Fluid_near_7,PIPS23_Fluid_mid_7,PIPS23_Fluid_far_7,PIPS23_Partl)

  call CalcElasticPIPSijQuadGauss2(11,ElastStress11_U0,ElastStress11,&
    PIPS11_Fluid_2_near_1,PIPS11_Fluid_2_mid_1,PIPS11_Fluid_2_far_1,&
    PIPS11_Fluid_2_near_2,PIPS11_Fluid_2_mid_2,PIPS11_Fluid_2_far_2,&
    PIPS11_Fluid_2_near_3,PIPS11_Fluid_2_mid_3,PIPS11_Fluid_2_far_3,&
    PIPS11_Fluid_2_near_4,PIPS11_Fluid_2_mid_4,PIPS11_Fluid_2_far_4,&
    PIPS11_Fluid_2_near_5,PIPS11_Fluid_2_mid_5,PIPS11_Fluid_2_far_5,&
    PIPS11_Fluid_2_near_6,PIPS11_Fluid_2_mid_6,PIPS11_Fluid_2_far_6,&
    PIPS11_Fluid_2_near_7,PIPS11_Fluid_2_mid_7,PIPS11_Fluid_2_far_7,PIPS11_Partl_2)

  call CalcElasticPIPSijQuadGauss2(22,ElastStress22_U0,ElastStress22,&
    PIPS22_Fluid_2_near_1,PIPS22_Fluid_2_mid_1,PIPS22_Fluid_2_far_1,&
    PIPS22_Fluid_2_near_2,PIPS22_Fluid_2_mid_2,PIPS22_Fluid_2_far_2,&
    PIPS22_Fluid_2_near_3,PIPS22_Fluid_2_mid_3,PIPS22_Fluid_2_far_3,&
    PIPS22_Fluid_2_near_4,PIPS22_Fluid_2_mid_4,PIPS22_Fluid_2_far_4,&
    PIPS22_Fluid_2_near_5,PIPS22_Fluid_2_mid_5,PIPS22_Fluid_2_far_5,&
    PIPS22_Fluid_2_near_6,PIPS22_Fluid_2_mid_6,PIPS22_Fluid_2_far_6,&
    PIPS22_Fluid_2_near_7,PIPS22_Fluid_2_mid_7,PIPS22_Fluid_2_far_7,PIPS22_Partl_2)

  call CalcElasticPIPSijQuadGauss2(33,ElastStress33_U0,ElastStress33,&
    PIPS33_Fluid_2_near_1,PIPS33_Fluid_2_mid_1,PIPS33_Fluid_2_far_1,&
    PIPS33_Fluid_2_near_2,PIPS33_Fluid_2_mid_2,PIPS33_Fluid_2_far_2,&
    PIPS33_Fluid_2_near_3,PIPS33_Fluid_2_mid_3,PIPS33_Fluid_2_far_3,&
    PIPS33_Fluid_2_near_4,PIPS33_Fluid_2_mid_4,PIPS33_Fluid_2_far_4,&
    PIPS33_Fluid_2_near_5,PIPS33_Fluid_2_mid_5,PIPS33_Fluid_2_far_5,&
    PIPS33_Fluid_2_near_6,PIPS33_Fluid_2_mid_6,PIPS33_Fluid_2_far_6,&
    PIPS33_Fluid_2_near_7,PIPS33_Fluid_2_mid_7,PIPS33_Fluid_2_far_7,PIPS33_Partl_2)

  call CalcElasticPIPSijQuadGauss2(12,ElastStress12_U0,ElastStress12,&
    PIPS12_Fluid_2_near_1,PIPS12_Fluid_2_mid_1,PIPS12_Fluid_2_far_1,&
    PIPS12_Fluid_2_near_2,PIPS12_Fluid_2_mid_2,PIPS12_Fluid_2_far_2,&
    PIPS12_Fluid_2_near_3,PIPS12_Fluid_2_mid_3,PIPS12_Fluid_2_far_3,&
    PIPS12_Fluid_2_near_4,PIPS12_Fluid_2_mid_4,PIPS12_Fluid_2_far_4,&
    PIPS12_Fluid_2_near_5,PIPS12_Fluid_2_mid_5,PIPS12_Fluid_2_far_5,&
    PIPS12_Fluid_2_near_6,PIPS12_Fluid_2_mid_6,PIPS12_Fluid_2_far_6,&
    PIPS12_Fluid_2_near_7,PIPS12_Fluid_2_mid_7,PIPS12_Fluid_2_far_7,PIPS12_Partl_2)

  call CalcElasticPIPSijQuadGauss2(13,ElastStress13_U0,ElastStress13,&
    PIPS13_Fluid_2_near_1,PIPS13_Fluid_2_mid_1,PIPS13_Fluid_2_far_1,&
    PIPS13_Fluid_2_near_2,PIPS13_Fluid_2_mid_2,PIPS13_Fluid_2_far_2,&
    PIPS13_Fluid_2_near_3,PIPS13_Fluid_2_mid_3,PIPS13_Fluid_2_far_3,&
    PIPS13_Fluid_2_near_4,PIPS13_Fluid_2_mid_4,PIPS13_Fluid_2_far_4,&
    PIPS13_Fluid_2_near_5,PIPS13_Fluid_2_mid_5,PIPS13_Fluid_2_far_5,&
    PIPS13_Fluid_2_near_6,PIPS13_Fluid_2_mid_6,PIPS13_Fluid_2_far_6,&
    PIPS13_Fluid_2_near_7,PIPS13_Fluid_2_mid_7,PIPS13_Fluid_2_far_7,PIPS13_Partl_2)

  call CalcElasticPIPSijQuadGauss2(23,ElastStress23_U0,ElastStress23,&
    PIPS23_Fluid_2_near_1,PIPS23_Fluid_2_mid_1,PIPS23_Fluid_2_far_1,&
    PIPS23_Fluid_2_near_2,PIPS23_Fluid_2_mid_2,PIPS23_Fluid_2_far_2,&
    PIPS23_Fluid_2_near_3,PIPS23_Fluid_2_mid_3,PIPS23_Fluid_2_far_3,&
    PIPS23_Fluid_2_near_4,PIPS23_Fluid_2_mid_4,PIPS23_Fluid_2_far_4,&
    PIPS23_Fluid_2_near_5,PIPS23_Fluid_2_mid_5,PIPS23_Fluid_2_far_5,&
    PIPS23_Fluid_2_near_6,PIPS23_Fluid_2_mid_6,PIPS23_Fluid_2_far_6,&
    PIPS23_Fluid_2_near_7,PIPS23_Fluid_2_mid_7,PIPS23_Fluid_2_far_7,PIPS23_Partl_2)

    do kkk=0,NPROC-1
    if (IRANK.eq.kkk) call OutputDatExtensionalSphere(iTimeStep,out_path)
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    enddo
endif
endif
if (IRANK.eq.NProcCentral) then
  call RotateRheology
  call PrintRheology
  call outputStresslet(itimestep-1,out_path) ! This rheology is for previous time
  if (extensionalRheology.eq.1)then
    call outputPIPSgauss2(itimestep-1,out_path)
    call outputPIPSgaussRegions(itimestep-1,out_path)
  endif
  if (generalRheology.eq.1) call outputPIPSgaussGen(itimestep-1,out_path)
endif

end subroutine CalculateandPrintRheology


! ===============================================================================
subroutine Calc_PIST_Diff_Regions_Gauss(Pist_intVol_X_,Pist_intVol_Y_,Pist_intVol_Z_,&
  Total_intVol_X_,Total_intVol_Y_,Total_intVol_Z_)
  use module_grid
  use module_MPI

  implicit none
  include 'mpif.h'

  real(8),dimension(1:local_length_Vel),intent(in):: Pist_intVol_X_,Pist_intVol_Y_,Pist_intVol_Z_
  real(8),dimension(1:local_length_Pres),intent(in):: Total_intVol_X_,Total_intVol_Y_,Total_intVol_Z_
  real(8),dimension(1:local_length_Pres):: Pist_intVol_X_Pres_,Pist_intVol_Y_Pres_,Pist_intVol_Z_Pres_

  integer :: xi1_in,xi1_out,xi2_in,xi2_out,i1,i2,minrad,polarangle,calc_strands
  real(8),dimension(1:50) :: Pist_minor_rad_X,Pist_minor_rad_Y,Pist_minor_rad_Z,rad_store
  real(8),dimension(1:20) :: Pist_strand_L_X,Pist_strand_L_Y,Pist_strand_L_Z,polaranglestore
  real(8),dimension(1:20) :: Pist_strand_R_X,Pist_strand_R_Y,Pist_strand_R_Z
  real(8),dimension(1:20) :: Pist_strand_L_5Rad_X,Pist_strand_L_5Rad_Y,Pist_strand_L_5Rad_Z
  real(8),dimension(1:20) :: Pist_strand_R_5Rad_X,Pist_strand_R_5Rad_Y,Pist_strand_R_5Rad_Z

  real(8),dimension(1:50) :: Total_minor_rad_X,Total_minor_rad_Y,Total_minor_rad_Z
  real(8),dimension(1:20) :: Total_strand_L_X,Total_strand_L_Y,Total_strand_L_Z
  real(8),dimension(1:20) :: Total_strand_R_X,Total_strand_R_Y,Total_strand_R_Z
  real(8),dimension(1:20) :: Total_strand_L_5Rad_X,Total_strand_L_5Rad_Y,Total_strand_L_5Rad_Z
  real(8),dimension(1:20) :: Total_strand_R_5Rad_X,Total_strand_R_5Rad_Y,Total_strand_R_5Rad_Z

  real(8) :: pi
  pi=datan(1.d0)*4.d0

  call FromVel2Pres(Pist_intVol_X_,Pist_intVol_Y_,Pist_intVol_Z_,&
    Pist_intVol_X_Pres_,Pist_intVol_Y_Pres_,Pist_intVol_Z_Pres_)

  ! 1st: integrate within different minor radius
  Pist_minor_rad_X=0.d0;Pist_minor_rad_Y=0.d0;Pist_minor_rad_Z=0.d0;
  Total_minor_rad_X=0.d0;Total_minor_rad_Y=0.d0;Total_minor_rad_Z=0.d0;
  do minrad=1,50
    xi1_in=0;xi1_out=1;xi2_in=0;xi2_out=Ny+2;
    do i1=1,Nx
      !if (irank.eq.0)print*,i1,focus*dsinh(xh(i1))
      if (focus*dsinh(xh(i1)).lt. dfloat(minrad)) xi1_out=i1
    enddo
    rad_store(minrad)=focus*dsinh(xh(xi1_out))
    call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_X_Pres_,Pist_minor_rad_X(minrad),xi1_in,xi1_out,xi2_in,xi2_out)
    call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Y_Pres_,Pist_minor_rad_Y(minrad),xi1_in,xi1_out,xi2_in,xi2_out)
    call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Z_Pres_,Pist_minor_rad_Z(minrad),xi1_in,xi1_out,xi2_in,xi2_out)
    call RotateVectorSpace(Pist_minor_rad_X(minrad),Pist_minor_rad_Y(minrad),Pist_minor_rad_Z(minrad))
    call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_X_,Total_minor_rad_X(minrad),xi1_in,xi1_out,xi2_in,xi2_out)
    call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Y_,Total_minor_rad_Y(minrad),xi1_in,xi1_out,xi2_in,xi2_out)
    call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Z_,Total_minor_rad_Z(minrad),xi1_in,xi1_out,xi2_in,xi2_out)
    call RotateVectorSpace(Total_minor_rad_X(minrad),Total_minor_rad_Y(minrad),Total_minor_rad_Z(minrad))
    !if (irank.eq.0) print*,minrad,xi1_out,focus*dsinh(xh(xi1_out)),&
    !Pist_minor_rad_X(minrad),Pist_minor_rad_Y(minrad),Pist_minor_rad_Z(minrad)
  enddo
  if (irank.eq.0)&
  call OutputPIST_(iTimeStep,50,len('PISTIndiffxi1'),'PISTIndiffxi1',&
  rad_store,Pist_minor_rad_X,Pist_minor_rad_Y,Pist_minor_rad_Z)
  if (irank.eq.0)&
  call OutputPIST_(iTimeStep,50,len('TotalIndiffxi1'),'TotalIndiffxi1',&
  rad_store,Total_minor_rad_X,Total_minor_rad_Y,Total_minor_rad_Z)

  calc_strands=1
  if (calc_strands.eq.1)then
    ! 2nd: integrate different right strands (near xi2=0) within 5 minor radii
    Pist_strand_R_5Rad_X=0.d0;Pist_strand_R_5Rad_Y=0.d0;Pist_strand_R_5Rad_Z=0.d0;
    Total_strand_R_5Rad_X=0.d0;Total_strand_R_5Rad_Y=0.d0;Total_strand_R_5Rad_Z=0.d0;
    ! 3rd: integrate different left strands (near xi2=pi) within 5 minor radii
    Pist_strand_L_5Rad_X=0.d0;Pist_strand_L_5Rad_Y=0.d0;Pist_strand_L_5Rad_Z=0.d0;
    Total_strand_L_5Rad_X=0.d0;Total_strand_L_5Rad_Y=0.d0;Total_strand_L_5Rad_Z=0.d0;
    ! 4th: integrate different right strands (near xi2=0) within one aspect ratio
    Pist_strand_R_X=0.d0;Pist_strand_R_Y=0.d0;Pist_strand_R_Z=0.d0;
    Total_strand_R_X=0.d0;Total_strand_R_Y=0.d0;Total_strand_R_Z=0.d0;
    ! 5th: integrate different left strands (near xi2=pi) within one aspect ratio
    Pist_strand_L_X=0.d0;Pist_strand_L_Y=0.d0;Pist_strand_L_Z=0.d0;
    Total_strand_L_X=0.d0;Total_strand_L_Y=0.d0;Total_strand_L_Z=0.d0;
    do polarangle=1,20
      xi1_in=0;xi1_out=Nx;
      do i1=1,Nx
        if (focus*dsinh(xh(i1)).lt. 5.d0) xi1_out=i1
      enddo
      xi2_in=0;xi2_out=Ny+2;
      do i2=1,Ny
        if (yh(i2).lt. pi/2.d0/20.d0*dfloat(polarangle)) xi2_out=i2
      enddo
      polaranglestore(polarangle)=pi/2.d0/20.d0*dfloat(polarangle)
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_X_Pres_,Pist_strand_R_5Rad_X(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Y_Pres_,Pist_strand_R_5Rad_Y(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Z_Pres_,Pist_strand_R_5Rad_Z(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_X_,Total_strand_R_5Rad_X(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Y_,Total_strand_R_5Rad_Y(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Z_,Total_strand_R_5Rad_Z(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      xi2_in=0;xi2_out=Ny+2;
      do i2=1,Ny
        if (yh(i2).le. pi-pi/2.d0/20.d0*dfloat(polarangle)) xi2_in=i2
      enddo
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_X_Pres_,Pist_strand_L_5Rad_X(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Y_Pres_,Pist_strand_L_5Rad_Y(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Z_Pres_,Pist_strand_L_5Rad_Z(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_X_,Total_strand_L_5Rad_X(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Y_,Total_strand_L_5Rad_Y(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Z_,Total_strand_L_5Rad_Z(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      xi1_in=0;xi1_out=Nx;
      xi2_in=0;xi2_out=Ny+2;
      do i1=1,Nx
        if (focus*dcosh(xh(i1)).lt. Asratio) xi1_out=i1
      enddo
      do i2=1,Ny
        if (yh(i2).lt. pi/2.d0/20.d0*dfloat(polarangle)) xi2_out=i2
      enddo
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_X_Pres_,Pist_strand_R_X(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Y_Pres_,Pist_strand_R_Y(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Z_Pres_,Pist_strand_R_Z(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_X_,Total_strand_R_X(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Y_,Total_strand_R_Y(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Z_,Total_strand_R_Z(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      xi2_in=0;xi2_out=Ny+2;
      do i2=1,Ny
        if (yh(i2).le. pi-pi/2.d0/20.d0*dfloat(polarangle)) xi2_in=i2
      enddo
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_X_Pres_,Pist_strand_L_X(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Y_Pres_,Pist_strand_L_Y(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Pist_intVol_Z_Pres_,Pist_strand_L_Z(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_X_,Total_strand_L_X(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Y_,Total_strand_L_Y(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)
      call FluidVolumeIntegral_Fix_xi1_xi2(Total_intVol_Z_,Total_strand_L_Z(polarangle),xi1_in,xi1_out,xi2_in,xi2_out)

      call RotateVectorSpace(Pist_strand_R_5Rad_X(polarangle),Pist_strand_R_5Rad_Y(polarangle),Pist_strand_R_5Rad_Z(polarangle))
      call RotateVectorSpace(Total_strand_R_5Rad_X(polarangle),Total_strand_R_5Rad_Y(polarangle),Total_strand_R_5Rad_Z(polarangle))
      call RotateVectorSpace(Pist_strand_L_5Rad_X(polarangle),Pist_strand_L_5Rad_Y(polarangle),Pist_strand_L_5Rad_Z(polarangle))
      call RotateVectorSpace(Total_strand_L_5Rad_X(polarangle),Total_strand_L_5Rad_Y(polarangle),Total_strand_L_5Rad_Z(polarangle))
      call RotateVectorSpace(Pist_strand_R_X(polarangle),Pist_strand_R_Y(polarangle),Pist_strand_R_Z(polarangle))
      call RotateVectorSpace(Total_strand_R_X(polarangle),Total_strand_R_Y(polarangle),Total_strand_R_Z(polarangle))
      call RotateVectorSpace(Pist_strand_L_X(polarangle),Pist_strand_L_Y(polarangle),Pist_strand_L_Z(polarangle))
      call RotateVectorSpace(Total_strand_L_X(polarangle),Total_strand_L_Y(polarangle),Total_strand_L_Z(polarangle))
    enddo
    if (irank.eq.0)&
    call OutputPIST_(iTimeStep,20,len('PISTIn_xi1_5_diffxi2'),'PISTIn_xi1_5_diffxi2',&
         polaranglestore,Pist_strand_R_5Rad_X+Pist_strand_L_5Rad_X,&
         Pist_strand_R_5Rad_Y+Pist_strand_L_5Rad_Y,&
         Pist_strand_R_5Rad_Z+Pist_strand_L_5Rad_Z)
    if (irank.eq.0)&
    call OutputPIST_(iTimeStep,20,len('TotalIn_xi1_5_diffxi2'),'TotalIn_xi1_5_diffxi2',&
         polaranglestore,Total_strand_R_5Rad_X+Total_strand_L_5Rad_X,&
         Total_strand_R_5Rad_Y+Total_strand_L_5Rad_Y,&
         Total_strand_R_5Rad_Z+Total_strand_L_5Rad_Z)
    if (irank.eq.0)&
    call OutputPIST_(iTimeStep,20,len('PISTIn_xi1_AR_diffxi2'),'PISTIn_xi1_AR_diffxi2',&
         polaranglestore,Pist_strand_R_X+Pist_strand_L_X,&
         Pist_strand_R_Y+Pist_strand_L_Y,&
         Pist_strand_R_Z+Pist_strand_L_Z)
    if (irank.eq.0)&
    call OutputPIST_(iTimeStep,20,len('TotalIn_xi1_AR_diffxi2'),'TotalIn_xi1_AR_diffxi2',&
         polaranglestore,Total_strand_R_X+Total_strand_L_X,&
         Total_strand_R_Y+Total_strand_L_Y,&
         Total_strand_R_Z+Total_strand_L_Z)
      endif
end subroutine Calc_PIST_Diff_Regions_Gauss


subroutine RotateRheology
  use module_grid
  use module_MPI
  use module_rheology
  implicit none

  call SymTensorSpace(Stresslet_11_Newt,Stresslet_22_Newt,Stresslet_33_Newt,&
  Stresslet_12_Newt,Stresslet_13_Newt,Stresslet_23_Newt)


  if (viscsolve.eq.1) then
  call SymTensorSpace(ElastStress11_U0_Stresslet,ElastStress22_U0_Stresslet,ElastStress33_U0_Stresslet,&
  ElastStress12_U0_Stresslet,ElastStress13_U0_Stresslet,ElastStress23_U0_Stresslet)
  call SymTensorSpace(Visc_Stresslet_11_NonNewt,Visc_Stresslet_22_NonNewt,Visc_Stresslet_33_NonNewt,&
  Visc_Stresslet_12_NonNewt,Visc_Stresslet_13_NonNewt,Visc_Stresslet_23_NonNewt )
  call SymTensorSpace(Pres_Stresslet_11_NonNewt,Pres_Stresslet_22_NonNewt,Pres_Stresslet_33_NonNewt,&
                             Pres_Stresslet_12_NonNewt,Pres_Stresslet_13_NonNewt,Pres_Stresslet_23_NonNewt )
  call SymTensorSpace(Elastic_Stresslet_11,Elastic_Stresslet_22,Elastic_Stresslet_33,&
                             Elastic_Stresslet_12,Elastic_Stresslet_13,Elastic_Stresslet_23)

  if (generalRheology.eq.1) then
    call SymTensorSpace(PIPS11_Fluid_near_1,PIPS22_Fluid_near_1,PIPS33_Fluid_near_1,&
                        PIPS12_Fluid_near_1,PIPS13_Fluid_near_1,PIPS23_Fluid_near_1)
    call SymTensorSpace(PIPS11_Fluid_near_2,PIPS22_Fluid_near_2,PIPS33_Fluid_near_2,&
                        PIPS12_Fluid_near_2,PIPS13_Fluid_near_2,PIPS23_Fluid_near_2)
    call SymTensorSpace(PIPS11_Fluid_near_3,PIPS22_Fluid_near_3,PIPS33_Fluid_near_3,&
                        PIPS12_Fluid_near_3,PIPS13_Fluid_near_3,PIPS23_Fluid_near_3)
    call SymTensorSpace(PIPS11_Fluid_near_4,PIPS22_Fluid_near_4,PIPS33_Fluid_near_4,&
                        PIPS12_Fluid_near_4,PIPS13_Fluid_near_4,PIPS23_Fluid_near_4)
    call SymTensorSpace(PIPS11_Fluid_near_5,PIPS22_Fluid_near_5,PIPS33_Fluid_near_5,&
                        PIPS12_Fluid_near_5,PIPS13_Fluid_near_5,PIPS23_Fluid_near_5)
    call SymTensorSpace(PIPS11_Fluid_near_6,PIPS22_Fluid_near_6,PIPS33_Fluid_near_6,&
                        PIPS12_Fluid_near_6,PIPS13_Fluid_near_6,PIPS23_Fluid_near_6)
    call SymTensorSpace(PIPS11_Fluid_near_7,PIPS22_Fluid_near_7,PIPS33_Fluid_near_7,&
                        PIPS12_Fluid_near_7,PIPS13_Fluid_near_7,PIPS23_Fluid_near_7)


    call SymTensorSpace(PIPS11_Fluid_mid_1,PIPS22_Fluid_mid_1,PIPS33_Fluid_mid_1,&
                        PIPS12_Fluid_mid_1,PIPS13_Fluid_mid_1,PIPS23_Fluid_mid_1)
    call SymTensorSpace(PIPS11_Fluid_mid_2,PIPS22_Fluid_mid_2,PIPS33_Fluid_mid_2,&
                        PIPS12_Fluid_mid_2,PIPS13_Fluid_mid_2,PIPS23_Fluid_mid_2)
    call SymTensorSpace(PIPS11_Fluid_mid_3,PIPS22_Fluid_mid_3,PIPS33_Fluid_mid_3,&
                        PIPS12_Fluid_mid_3,PIPS13_Fluid_mid_3,PIPS23_Fluid_mid_3)
    call SymTensorSpace(PIPS11_Fluid_mid_4,PIPS22_Fluid_mid_4,PIPS33_Fluid_mid_4,&
                        PIPS12_Fluid_mid_4,PIPS13_Fluid_mid_4,PIPS23_Fluid_mid_4)
    call SymTensorSpace(PIPS11_Fluid_mid_5,PIPS22_Fluid_mid_5,PIPS33_Fluid_mid_5,&
                        PIPS12_Fluid_mid_5,PIPS13_Fluid_mid_5,PIPS23_Fluid_mid_5)
    call SymTensorSpace(PIPS11_Fluid_mid_6,PIPS22_Fluid_mid_6,PIPS33_Fluid_mid_6,&
                        PIPS12_Fluid_mid_6,PIPS13_Fluid_mid_6,PIPS23_Fluid_mid_6)
    call SymTensorSpace(PIPS11_Fluid_mid_7,PIPS22_Fluid_mid_7,PIPS33_Fluid_mid_7,&
                        PIPS12_Fluid_mid_7,PIPS13_Fluid_mid_7,PIPS23_Fluid_mid_7)


    call SymTensorSpace(PIPS11_Fluid_far_1,PIPS22_Fluid_far_1,PIPS33_Fluid_far_1,&
                        PIPS12_Fluid_far_1,PIPS13_Fluid_far_1,PIPS23_Fluid_far_1)
    call SymTensorSpace(PIPS11_Fluid_far_2,PIPS22_Fluid_far_2,PIPS33_Fluid_far_2,&
                        PIPS12_Fluid_far_2,PIPS13_Fluid_far_2,PIPS23_Fluid_far_2)
    call SymTensorSpace(PIPS11_Fluid_far_3,PIPS22_Fluid_far_3,PIPS33_Fluid_far_3,&
                        PIPS12_Fluid_far_3,PIPS13_Fluid_far_3,PIPS23_Fluid_far_3)
    call SymTensorSpace(PIPS11_Fluid_far_4,PIPS22_Fluid_far_4,PIPS33_Fluid_far_4,&
                        PIPS12_Fluid_far_4,PIPS13_Fluid_far_4,PIPS23_Fluid_far_4)
    call SymTensorSpace(PIPS11_Fluid_far_5,PIPS22_Fluid_far_5,PIPS33_Fluid_far_5,&
                        PIPS12_Fluid_far_5,PIPS13_Fluid_far_5,PIPS23_Fluid_far_5)
    call SymTensorSpace(PIPS11_Fluid_far_6,PIPS22_Fluid_far_6,PIPS33_Fluid_far_6,&
                        PIPS12_Fluid_far_6,PIPS13_Fluid_far_6,PIPS23_Fluid_far_6)
    call SymTensorSpace(PIPS11_Fluid_far_7,PIPS22_Fluid_far_7,PIPS33_Fluid_far_7,&
                        PIPS12_Fluid_far_7,PIPS13_Fluid_far_7,PIPS23_Fluid_far_7)

    call SymTensorSpace(PIPS11_Partl,PIPS22_Partl,PIPS33_Partl,&
                        PIPS12_Partl,PIPS13_Partl,PIPS23_Partl)

    call SymTensorSpace(PIPS11_Fluid_2_near_1,PIPS22_Fluid_2_near_1,PIPS33_Fluid_2_near_1,&
                        PIPS12_Fluid_2_near_1,PIPS13_Fluid_2_near_1,PIPS23_Fluid_2_near_1)
    call SymTensorSpace(PIPS11_Fluid_2_near_2,PIPS22_Fluid_2_near_2,PIPS33_Fluid_2_near_2,&
                        PIPS12_Fluid_2_near_2,PIPS13_Fluid_2_near_2,PIPS23_Fluid_2_near_2)
    call SymTensorSpace(PIPS11_Fluid_2_near_3,PIPS22_Fluid_2_near_3,PIPS33_Fluid_2_near_3,&
                        PIPS12_Fluid_2_near_3,PIPS13_Fluid_2_near_3,PIPS23_Fluid_2_near_3)
    call SymTensorSpace(PIPS11_Fluid_2_near_4,PIPS22_Fluid_2_near_4,PIPS33_Fluid_2_near_4,&
                        PIPS12_Fluid_2_near_4,PIPS13_Fluid_2_near_4,PIPS23_Fluid_2_near_4)
    call SymTensorSpace(PIPS11_Fluid_2_near_5,PIPS22_Fluid_2_near_5,PIPS33_Fluid_2_near_5,&
                        PIPS12_Fluid_2_near_5,PIPS13_Fluid_2_near_5,PIPS23_Fluid_2_near_5)
    call SymTensorSpace(PIPS11_Fluid_2_near_6,PIPS22_Fluid_2_near_6,PIPS33_Fluid_2_near_6,&
                        PIPS12_Fluid_2_near_6,PIPS13_Fluid_2_near_6,PIPS23_Fluid_2_near_6)
    call SymTensorSpace(PIPS11_Fluid_2_near_7,PIPS22_Fluid_2_near_7,PIPS33_Fluid_2_near_7,&
                        PIPS12_Fluid_2_near_7,PIPS13_Fluid_2_near_7,PIPS23_Fluid_2_near_7)


    call SymTensorSpace(PIPS11_Fluid_2_mid_1,PIPS22_Fluid_2_mid_1,PIPS33_Fluid_2_mid_1,&
                        PIPS12_Fluid_2_mid_1,PIPS13_Fluid_2_mid_1,PIPS23_Fluid_2_mid_1)
    call SymTensorSpace(PIPS11_Fluid_2_mid_2,PIPS22_Fluid_2_mid_2,PIPS33_Fluid_2_mid_2,&
                        PIPS12_Fluid_2_mid_2,PIPS13_Fluid_2_mid_2,PIPS23_Fluid_2_mid_2)
    call SymTensorSpace(PIPS11_Fluid_2_mid_3,PIPS22_Fluid_2_mid_3,PIPS33_Fluid_2_mid_3,&
                        PIPS12_Fluid_2_mid_3,PIPS13_Fluid_2_mid_3,PIPS23_Fluid_2_mid_3)
    call SymTensorSpace(PIPS11_Fluid_2_mid_4,PIPS22_Fluid_2_mid_4,PIPS33_Fluid_2_mid_4,&
                        PIPS12_Fluid_2_mid_4,PIPS13_Fluid_2_mid_4,PIPS23_Fluid_2_mid_4)
    call SymTensorSpace(PIPS11_Fluid_2_mid_5,PIPS22_Fluid_2_mid_5,PIPS33_Fluid_2_mid_5,&
                        PIPS12_Fluid_2_mid_5,PIPS13_Fluid_2_mid_5,PIPS23_Fluid_2_mid_5)
    call SymTensorSpace(PIPS11_Fluid_2_mid_6,PIPS22_Fluid_2_mid_6,PIPS33_Fluid_2_mid_6,&
                        PIPS12_Fluid_2_mid_6,PIPS13_Fluid_2_mid_6,PIPS23_Fluid_2_mid_6)
    call SymTensorSpace(PIPS11_Fluid_2_mid_7,PIPS22_Fluid_2_mid_7,PIPS33_Fluid_2_mid_7,&
                        PIPS12_Fluid_2_mid_7,PIPS13_Fluid_2_mid_7,PIPS23_Fluid_2_mid_7)


    call SymTensorSpace(PIPS11_Fluid_2_far_1,PIPS22_Fluid_2_far_1,PIPS33_Fluid_2_far_1,&
                        PIPS12_Fluid_2_far_1,PIPS13_Fluid_2_far_1,PIPS23_Fluid_2_far_1)
    call SymTensorSpace(PIPS11_Fluid_2_far_2,PIPS22_Fluid_2_far_2,PIPS33_Fluid_2_far_2,&
                        PIPS12_Fluid_2_far_2,PIPS13_Fluid_2_far_2,PIPS23_Fluid_2_far_2)
    call SymTensorSpace(PIPS11_Fluid_2_far_3,PIPS22_Fluid_2_far_3,PIPS33_Fluid_2_far_3,&
                        PIPS12_Fluid_2_far_3,PIPS13_Fluid_2_far_3,PIPS23_Fluid_2_far_3)
    call SymTensorSpace(PIPS11_Fluid_2_far_4,PIPS22_Fluid_2_far_4,PIPS33_Fluid_2_far_4,&
                        PIPS12_Fluid_2_far_4,PIPS13_Fluid_2_far_4,PIPS23_Fluid_2_far_4)
    call SymTensorSpace(PIPS11_Fluid_2_far_5,PIPS22_Fluid_2_far_5,PIPS33_Fluid_2_far_5,&
                        PIPS12_Fluid_2_far_5,PIPS13_Fluid_2_far_5,PIPS23_Fluid_2_far_5)
    call SymTensorSpace(PIPS11_Fluid_2_far_6,PIPS22_Fluid_2_far_6,PIPS33_Fluid_2_far_6,&
                        PIPS12_Fluid_2_far_6,PIPS13_Fluid_2_far_6,PIPS23_Fluid_2_far_6)
    call SymTensorSpace(PIPS11_Fluid_2_far_7,PIPS22_Fluid_2_far_7,PIPS33_Fluid_2_far_7,&
                        PIPS12_Fluid_2_far_7,PIPS13_Fluid_2_far_7,PIPS23_Fluid_2_far_7)

    call SymTensorSpace(PIPS11_Partl_2,PIPS22_Partl_2,PIPS33_Partl_2,&
                        PIPS12_Partl_2,PIPS13_Partl_2,PIPS23_Partl_2)

  endif
  endif
end subroutine RotateRheology


subroutine PrintRheology
  use module_grid
  use module_MPI
  use module_rheology
  implicit none
  print*,'--------------------------------------------------------------------------------------- ',&
        ' Rheology ',&
        ' ---------------------------------------------------------------------------------------'
  if (generalRheology.eq.1) &
  print*,'Newtonian Stresslet    :',&
  Stresslet_11_Newt,Stresslet_22_Newt,Stresslet_33_Newt,&
  Stresslet_12_Newt,Stresslet_13_Newt,Stresslet_23_Newt
  if (extensionalRheology.eq.1) &
  print*,'Newtonian Stresslet trace and deviatoric     :',&
  Stresslet_11_Newt+Stresslet_22_Newt+Stresslet_33_Newt,&
  Stresslet_11_Newt-(Stresslet_11_Newt+Stresslet_22_Newt+Stresslet_33_Newt)/3.d0,&
  Stresslet_22_Newt-(Stresslet_11_Newt+Stresslet_22_Newt+Stresslet_33_Newt)/3.d0,&
  Stresslet_33_Newt-(Stresslet_11_Newt+Stresslet_22_Newt+Stresslet_33_Newt)/3.d0,&
  Stresslet_12_Newt,Stresslet_13_Newt,Stresslet_23_Newt

  if (viscsolve.eq.1) then
    print*,'Undrb Elastic Stresslet:',&
                               ElastStress11_U0_Stresslet,ElastStress22_U0_Stresslet,ElastStress33_U0_Stresslet,&
                               ElastStress12_U0_Stresslet,ElastStress13_U0_Stresslet,ElastStress23_U0_Stresslet
    print*,'Elastic Stresslet      :',&
    Elastic_Stresslet_11,Elastic_Stresslet_22,Elastic_Stresslet_33,&
    Elastic_Stresslet_12,Elastic_Stresslet_13,Elastic_Stresslet_23


    if (extensionalRheology.eq.1) then
    print*,'Non Newtonian Stresslet trace and deviatoric :',&
      Visc_Stresslet_11_NonNewt+Visc_Stresslet_22_NonNewt+Visc_Stresslet_33_NonNewt+&
      Pres_Stresslet_11_NonNewt+Pres_Stresslet_22_NonNewt+Pres_Stresslet_33_NonNewt,&
      Visc_Stresslet_11_NonNewt+Pres_Stresslet_11_NonNewt,Visc_Stresslet_22_NonNewt+&
      Pres_Stresslet_22_NonNewt,Visc_Stresslet_33_NonNewt+Pres_Stresslet_33_NonNewt-&
      (Visc_Stresslet_11_NonNewt+Visc_Stresslet_22_NonNewt+Visc_Stresslet_33_NonNewt+&
       Pres_Stresslet_11_NonNewt+Pres_Stresslet_22_NonNewt+Pres_Stresslet_33_NonNewt)/3.d0
    print*,'PIPS: Regions, min and stream thresh R out 25:',PIPSDeviat_Partl+PIPSDeviat_Fluid_StreamlineThresh,&
    PIPSDeviat_Partl+PIPSDeviat_regions_1,&
    PIPSDeviat_Partl+PIPSDeviat_regions_2,&
    PIPSDeviat_Partl+PIPSDeviat_regions_3,&
    PIPSDeviat_Partl+PIPSDeviat_regions_4,&
    PIPSDeviat_Partl+PIPSDeviat_regions_5,&
    PIPSDeviat_Partl+PIPSDeviat_regions_6,&
    PIPSDeviat_Partl+PIPSDeviat_regions_7
    print*,'PIPS: Regions, min and stream thresh R out 50:',PIPSDeviat_Partl+PIPSDeviat_Fluid_StreamlineThresh_b,&
     PIPSDeviat_Partl+PIPSDeviat_regions_1b,&
     PIPSDeviat_Partl+PIPSDeviat_regions_2b,&
     PIPSDeviat_Partl+PIPSDeviat_regions_3b,&
     PIPSDeviat_Partl+PIPSDeviat_regions_4b,&
     PIPSDeviat_Partl+PIPSDeviat_regions_5b,&
     PIPSDeviat_Partl+PIPSDeviat_regions_6b,&
     PIPSDeviat_Partl+PIPSDeviat_regions_7b
    print*,'PIPS 2 (Only Streamline Threshold)           :', &
     PIPSDeviat_Fluid2_Only_StreamlineThresh_1+PIPSDeviat_Partl2, &
     PIPSDeviat_Fluid2_Only_StreamlineThresh_2+PIPSDeviat_Partl2, &
     PIPSDeviat_Fluid2_Only_StreamlineThresh_3+PIPSDeviat_Partl2, &
     PIPSDeviat_Fluid2_Only_StreamlineThresh_4+PIPSDeviat_Partl2, &
     PIPSDeviat_Fluid2_Only_StreamlineThresh_5+PIPSDeviat_Partl2, &
     PIPSDeviat_Fluid2_Only_StreamlineThresh_6+PIPSDeviat_Partl2, &
     PIPSDeviat_Fluid2_Only_StreamlineThresh_7+PIPSDeviat_Partl2
    endif

    if (generalRheology.eq.1) then
    print*,'Non-Newtonian Stresslet:',&
    Visc_Stresslet_11_NonNewt+Pres_Stresslet_11_NonNewt,&
    Visc_Stresslet_22_NonNewt+Pres_Stresslet_22_NonNewt,&
    Visc_Stresslet_33_NonNewt+Pres_Stresslet_33_NonNewt,&
    Visc_Stresslet_12_NonNewt+Pres_Stresslet_12_NonNewt,&
    Visc_Stresslet_13_NonNewt+Pres_Stresslet_13_NonNewt,&
    Visc_Stresslet_23_NonNewt+Pres_Stresslet_23_NonNewt

    print*,'PIPS   in particle    :', PIPS11_Partl,PIPS22_Partl,&
                                      PIPS33_Partl,PIPS12_Partl,&
                                      PIPS13_Partl,PIPS23_Partl

    print*,'PIPS   in radius 20    :',PIPS11_Partl+PIPS11_Fluid_near_2,PIPS22_Partl+PIPS22_Fluid_near_2,&
                                  PIPS33_Partl+PIPS33_Fluid_near_2,PIPS12_Partl+PIPS12_Fluid_near_2,&
                                  PIPS13_Partl+PIPS13_Fluid_near_2,PIPS23_Partl+PIPS23_Fluid_near_2

    print*,'PIPS   in radius 40    :',PIPS11_Partl+PIPS11_Fluid_near_4,PIPS22_Partl+PIPS22_Fluid_near_4,&
                                  PIPS33_Partl+PIPS33_Fluid_near_4,PIPS12_Partl+PIPS12_Fluid_near_4,&
                                  PIPS13_Partl+PIPS13_Fluid_near_4,PIPS23_Partl+PIPS23_Fluid_near_4

    print*,'PIPS   in radius 60    :',PIPS11_Partl+PIPS11_Fluid_near_6,PIPS22_Partl+PIPS22_Fluid_near_6,&
                                  PIPS33_Partl+PIPS33_Fluid_near_6,PIPS12_Partl+PIPS12_Fluid_near_6,&
                                  PIPS13_Partl+PIPS13_Fluid_near_6,PIPS23_Partl+PIPS23_Fluid_near_6


    print*,'PIPS 2 in radius 20    :',PIPS11_Partl_2+PIPS11_Fluid_2_near_2,PIPS22_Partl_2+PIPS22_Fluid_2_near_2,&
                                  PIPS33_Partl_2+PIPS33_Fluid_2_near_2,PIPS12_Partl_2+PIPS12_Fluid_2_near_2,&
                                  PIPS13_Partl_2+PIPS13_Fluid_2_near_2,PIPS23_Partl_2+PIPS23_Fluid_2_near_2

    print*,'PIPS 2 in radius 40    :',PIPS11_Partl_2+PIPS11_Fluid_2_near_4,PIPS22_Partl_2+PIPS22_Fluid_2_near_4,&
                                  PIPS33_Partl_2+PIPS33_Fluid_2_near_4,PIPS12_Partl_2+PIPS12_Fluid_2_near_4,&
                                  PIPS13_Partl_2+PIPS13_Fluid_2_near_4,PIPS23_Partl_2+PIPS23_Fluid_2_near_4

    print*,'PIPS 2 in radius 60    :',PIPS11_Partl_2+PIPS11_Fluid_2_near_6,PIPS22_Partl_2+PIPS22_Fluid_2_near_6,&
                                  PIPS33_Partl_2+PIPS33_Fluid_2_near_6,PIPS12_Partl_2+PIPS12_Fluid_2_near_6,&
                                  PIPS13_Partl_2+PIPS13_Fluid_2_near_6,PIPS23_Partl_2+PIPS23_Fluid_2_near_6

    endif


  endif

  print*,'----------------------------------------------------------------------------------------',&
        '----------',&
        '----------------------------------------------------------------------------------------'

end subroutine PrintRheology


subroutine utildeStressdotnOld(mu_,u_tilde,v_tilde,w_tilde,p_tilde,Order,&
  Viscdotn_x,Viscdotn_y,Viscdotn_z,pdotn_x,pdotn_y,pdotn_z)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::  Order
  real(8), intent(in) ::  mu_
  real(8),dimension(1:local_length_Vel ),intent(in):: u_tilde,v_tilde,w_tilde
  real(8),dimension(1:local_length_Pres),intent(in):: p_tilde
  real(8),dimension(1:NyLoc ,1:NzLoc ),intent(out):: Viscdotn_x,Viscdotn_y,Viscdotn_z
  real(8),dimension(1:NyLocPres,1:NzLocPres),intent(out):: pdotn_x,pdotn_y,pdotn_z

  real(8),dimension(1:NyLoc ,1:NzLoc ):: dUdxsurf,u1_integrand_x,v1_integrand_x,w1_integrand_x
  real(8),dimension(1:NyLoc ,1:NzLoc ):: dVdxsurf,u1_integrand_y,v1_integrand_y,w1_integrand_y
  real(8),dimension(1:NyLoc ,1:NzLoc ):: dWdxsurf,u1_integrand_z,v1_integrand_z,w1_integrand_z
  real(8),dimension(1:NyLoc  ,1:NzLoc ):: dUdysurf,u2_integrand_x,v2_integrand_x,w2_integrand_x
  real(8),dimension(1:NyLoc  ,1:NzLoc ):: dVdysurf,u2_integrand_y,v2_integrand_y,w2_integrand_y
  real(8),dimension(1:NyLoc  ,1:NzLoc ):: dWdysurf,u2_integrand_z,v2_integrand_z,w2_integrand_z
  real(8),dimension(1:NyLoc  ,1:NzLoc  ):: dUdzsurf,u3_integrand_x,v3_integrand_x,w3_integrand_x
  real(8),dimension(1:NyLoc  ,1:NzLoc  ):: dVdzsurf,u3_integrand_y,v3_integrand_y,w3_integrand_y
  real(8),dimension(1:NyLoc  ,1:NzLoc  ):: dWdzsurf,u3_integrand_z,v3_integrand_z,w3_integrand_z

  real(8),dimension(1:NyLocPres,1:NzLocPres):: pressurf

  real(8),dimension(1:Nz+1):: zfrac
  real(8):: g, pi
  integer:: j,k,j_local,k_local

  pi=datan(1.d0)*4.d0
  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)

  call PtoSurfUgrid(Order,p_tilde,pressurf)
  call DuDxsurfaceUgrid(Order,u_tilde,dUdxsurf)
  call DuDxsurfaceUgrid(Order,v_tilde,dVdxsurf)
  call DuDxsurfaceUgrid(Order,w_tilde,dWdxsurf)

  ! ------- Maybe Replace these with analytical functions for greens function -------
  call VelGradalongsurfonsurf(u_tilde,dUdysurf,dUdzsurf)
  call VelGradalongsurfonsurf(v_tilde,dVdysurf,dVdzsurf)
  call VelGradalongsurfonsurf(w_tilde,dWdysurf,dWdzsurf)

  u1_integrand_x=0.d0;u1_integrand_y=0.d0;u1_integrand_z=0.d0
  u2_integrand_x=0.d0;u2_integrand_y=0.d0;u2_integrand_z=0.d0
  u3_integrand_x=0.d0;u3_integrand_y=0.d0;u3_integrand_z=0.d0

  v1_integrand_x=0.d0;v1_integrand_y=0.d0;v1_integrand_z=0.d0
  v2_integrand_x=0.d0;v2_integrand_y=0.d0;v2_integrand_z=0.d0
  v3_integrand_x=0.d0;v3_integrand_y=0.d0;v3_integrand_z=0.d0

  w1_integrand_x=0.d0;w1_integrand_y=0.d0;w1_integrand_z=0.d0
  w2_integrand_x=0.d0;w2_integrand_y=0.d0;w2_integrand_z=0.d0
  w3_integrand_x=0.d0;w3_integrand_y=0.d0;w3_integrand_z=0.d0
  do k=min_index_Nz_vel,max_index_Nz_vel
    k_local=k-min_index_Nz_vel+1
    do j=min_index_Ny_vel,max_index_Ny_vel
      j_local=j-min_index_Ny_vel+1
      g=dcos(yh(j))**2+(Asratio*dsin(yh(j)))**2

      u1_integrand_x(j_local,k_local)=mu_*dUdxsurf(j_local,k_local)*dsin(yh(j))*(1.d0+(Asratio*dsin(yh(j))*dcos(zh(k)))**2/g)!@
      u1_integrand_y(j_local,k_local)=mu_*dUdxsurf(j_local,k_local)*Asratio**2 *dsin(yh(j))**3 *dcos(zh(k))*dsin(zh(k))/g!£!
      u1_integrand_z(j_local,k_local)=mu_*dUdxsurf(j_local,k_local)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))**2/g!$!

      v1_integrand_x(j_local,k_local)=mu_*dVdxsurf(j_local,k_local)*Asratio**2 *dsin(yh(j))**3 *dcos(zh(k))*dsin(zh(k))/g!£!
      v1_integrand_y(j_local,k_local)=mu_*dVdxsurf(j_local,k_local)*dsin(yh(j))*(1.d0+(Asratio*dsin(yh(j))*dsin(zh(k)))**2/g)!~
      v1_integrand_z(j_local,k_local)=mu_*dVdxsurf(j_local,k_local)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))**2/g!!!

      w1_integrand_x(j_local,k_local)=mu_*dWdxsurf(j_local,k_local)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))**2/g!$!
      w1_integrand_y(j_local,k_local)=mu_*dWdxsurf(j_local,k_local)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))**2/g!!!
      w1_integrand_z(j_local,k_local)=mu_*dWdxsurf(j_local,k_local)*(1.d0 + dcos(yh(j))**2/g)*dsin(yh(j))!^

      !--------------------------------------------------------------------------------------------------------------------------
      !--------------------------------------------------------------------------------------------------------------------------

      u2_integrand_x(j_local,k_local)=mu_*dUdysurf(j_local,k_local)*Asratio*dcos(yh(j))*dcos(zh(k))**2*dsin(yh(j))**2/g!@
      u2_integrand_y(j_local,k_local)=mu_*dUdysurf(j_local,k_local)*Asratio*dcos(yh(j))*dcos(zh(k))*dsin(yh(j))**2*dsin(zh(k))/g!£!
      u2_integrand_z(j_local,k_local)=-mu_*dUdysurf(j_local,k_local)*Asratio**2*dcos(zh(k))*dsin(yh(j))**3/g!$!

      v2_integrand_x(j_local,k_local)=mu_*dVdysurf(j_local,k_local)*Asratio*dcos(yh(j))*dcos(zh(k))*dsin(yh(j))**2*dsin(zh(k))/g!£!
      v2_integrand_y(j_local,k_local)=mu_*dVdysurf(j_local,k_local)*Asratio*dcos(yh(j))*dsin(zh(k))**2*dsin(yh(j))**2/g!~
      v2_integrand_z(j_local,k_local)=-mu_*dVdysurf(j_local,k_local)*Asratio**2*dsin(yh(j))**3*dsin(zh(k))/g!!!

      w2_integrand_x(j_local,k_local)=mu_*dWdysurf(j_local,k_local)*dcos(yh(j))**2*dcos(zh(k))*dsin(yh(j))/g!$!
      w2_integrand_y(j_local,k_local)=mu_*dWdysurf(j_local,k_local)*dcos(yh(j))**2*dsin(zh(k))*dsin(yh(j))/g!!!
      w2_integrand_z(j_local,k_local)=-mu_*dWdysurf(j_local,k_local)*Asratio*0.5d0*dsin(yh(j))*dsin(2*yh(j))/g!^

      !--------------------------------------------------------------------------------------------------------------------------
      !--------------------------------------------------------------------------------------------------------------------------
      u3_integrand_x(j_local,k_local)=-mu_*dUdzsurf(j_local,k_local)*Asratio*0.5d0*dsin(yh(j))*dsin(2*zh(k))!@
      u3_integrand_y(j_local,k_local)=mu_*dUdzsurf(j_local,k_local)*Asratio*dsin(yh(j))*dcos(zh(k))**2!@
      u3_integrand_z(j_local,k_local)=0.0d0!$!

      v3_integrand_x(j_local,k_local)=-mu_*dVdzsurf(j_local,k_local)*Asratio*dsin(yh(j))*dsin(zh(k))**2!£!
      v3_integrand_y(j_local,k_local)=mu_*dVdzsurf(j_local,k_local)*Asratio*dcos(zh(k))*dsin(yh(j))*dsin(zh(k))!~
      v3_integrand_z(j_local,k_local)=0.0d0!!!

      w3_integrand_x(j_local,k_local)=-mu_*dWdzsurf(j_local,k_local)*dcos(yh(j))*dsin(zh(k))!$!
      w3_integrand_y(j_local,k_local)=mu_*dWdzsurf(j_local,k_local)*dcos(yh(j))*dcos(zh(k))!!!
      w3_integrand_z(j_local,k_local)=0.0d0
      !---------------------------------------------------------------------------------------------------------------------------
    end do;
  end do

  Viscdotn_x=u1_integrand_x+u2_integrand_x+u3_integrand_x+&
              v1_integrand_x+v2_integrand_x+v3_integrand_x+&
              w1_integrand_x+w2_integrand_x+w3_integrand_x

  Viscdotn_y=u1_integrand_y+u2_integrand_y+u3_integrand_y+&
              v1_integrand_y+v2_integrand_y+v3_integrand_y+&
              w1_integrand_y+w2_integrand_y+w3_integrand_y

  Viscdotn_z=u1_integrand_z+u2_integrand_z+u3_integrand_z+&
              v1_integrand_z+v2_integrand_z+v3_integrand_z+&
              w1_integrand_z+w2_integrand_z+w3_integrand_z

 pdotn_x=0.d0;pdotn_y=0.d0;pdotn_z=0.d0;
 do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
   k_local=k-min_index_Nz_pres+1
   do j=min_index_Ny_pres,max_index_Ny_pres
     j_local=j-min_index_Ny_pres+1
     pdotn_x(j_local,k_local)=-1.d0*Asratio*pressurf(j_local,k)*dsin(y(j))**2*dcos(zfrac(k))
     pdotn_y(j_local,k_local)=-1.d0*Asratio*pressurf(j_local,k)*dsin(y(j))**2*dsin(zfrac(k))
     pdotn_z(j_local,k_local)=-1.d0*        pressurf(j_local,k)*dsin(y(j))*dcos(y(j))
   enddo;
 enddo

end subroutine utildeStressdotnOld


subroutine utildeStressdotn(mu_,u_tilde,v_tilde,w_tilde,p_tilde,Order,&
  Viscdotn_x,Viscdotn_y,Viscdotn_z,pdotn_x,pdotn_y,pdotn_z)
  use module_grid
  use module_MPI
  implicit none
  integer, intent(in) ::  Order
  real(8), intent(in) ::  mu_
  real(8),dimension(1:local_length_Vel ),intent(in):: u_tilde,v_tilde,w_tilde
  real(8),dimension(1:local_length_Pres),intent(in):: p_tilde
  real(8),dimension(1:NyLoc*NzLoc ),intent(out):: Viscdotn_x,Viscdotn_y,Viscdotn_z
  real(8),dimension(1:NyLocPres*NzLocPres),intent(out):: pdotn_x,pdotn_y,pdotn_z

  real(8),dimension(1:NyLoc*NzLoc ):: dUdxsurf,u1_integrand_x,v1_integrand_x,w1_integrand_x
  real(8),dimension(1:NyLoc*NzLoc ):: dVdxsurf,u1_integrand_y,v1_integrand_y,w1_integrand_y
  real(8),dimension(1:NyLoc*NzLoc ):: dWdxsurf,u1_integrand_z,v1_integrand_z,w1_integrand_z
  real(8),dimension(1:NyLoc*NzLoc ):: dUdysurf,u2_integrand_x,v2_integrand_x,w2_integrand_x
  real(8),dimension(1:NyLoc*NzLoc ):: dVdysurf,u2_integrand_y,v2_integrand_y,w2_integrand_y
  real(8),dimension(1:NyLoc*NzLoc ):: dWdysurf,u2_integrand_z,v2_integrand_z,w2_integrand_z
  real(8),dimension(1:NyLoc*NzLoc  ):: dUdzsurf,u3_integrand_x,v3_integrand_x,w3_integrand_x
  real(8),dimension(1:NyLoc*NzLoc  ):: dVdzsurf,u3_integrand_y,v3_integrand_y,w3_integrand_y
  real(8),dimension(1:NyLoc*NzLoc  ):: dWdzsurf,u3_integrand_z,v3_integrand_z,w3_integrand_z

  real(8),dimension(1:NyLocPres*NzLocPres):: pressurf
  real(8),dimension(1:Nz+1):: zfrac
  real(8):: g, pi,surfmetric_tilde
  integer:: j,k,j_local,k_local,bblocal

  pi=datan(1.d0)*4.d0
  zfrac=z;zfrac(1)=zh(1);zfrac(Nz+1)=zh(Nz)

  call PtoSurfUgrid(Order,p_tilde,pressurf)
  call DuDxsurfaceUgrid(Order,u_tilde,dUdxsurf)
  call DuDxsurfaceUgrid(Order,v_tilde,dVdxsurf)
  call DuDxsurfaceUgrid(Order,w_tilde,dWdxsurf)

  ! ------- Maybe Replace these with analytical functions for greens function -------
  call VelGradalongsurfonsurf(u_tilde,dUdysurf,dUdzsurf)
  call VelGradalongsurfonsurf(v_tilde,dVdysurf,dVdzsurf)
  call VelGradalongsurfonsurf(w_tilde,dWdysurf,dWdzsurf)

  u1_integrand_x=0.d0;u1_integrand_y=0.d0;u1_integrand_z=0.d0
  u2_integrand_x=0.d0;u2_integrand_y=0.d0;u2_integrand_z=0.d0
  u3_integrand_x=0.d0;u3_integrand_y=0.d0;u3_integrand_z=0.d0

  v1_integrand_x=0.d0;v1_integrand_y=0.d0;v1_integrand_z=0.d0
  v2_integrand_x=0.d0;v2_integrand_y=0.d0;v2_integrand_z=0.d0
  v3_integrand_x=0.d0;v3_integrand_y=0.d0;v3_integrand_z=0.d0

  w1_integrand_x=0.d0;w1_integrand_y=0.d0;w1_integrand_z=0.d0
  w2_integrand_x=0.d0;w2_integrand_y=0.d0;w2_integrand_z=0.d0
  w3_integrand_x=0.d0;w3_integrand_y=0.d0;w3_integrand_z=0.d0
  do k=min_index_Nz_vel,max_index_Nz_vel
    k_local=k-min_index_Nz_vel+1
    do j=min_index_Ny_vel,max_index_Ny_vel
      j_local=j-min_index_Ny_vel+1
      bbLocal=j_local+(k_local-1)*NyLoc
      g=dcos(yh(j))**2+(Asratio*dsin(yh(j)))**2
      surfmetric_tilde= dsqrt(Asratio**2*dsin(yh(j))**2+dcos(yh(j))**2)

      u1_integrand_x(bbLocal)=mu_*dUdxsurf(bbLocal)*(1.d0+(Asratio*dsin(yh(j))*dcos(zh(k)))**2/g)/surfmetric_tilde!@
      u1_integrand_y(bbLocal)=mu_*dUdxsurf(bbLocal)*Asratio**2 *dsin(yh(j))**2 *dcos(zh(k))*dsin(zh(k))/g/surfmetric_tilde!£!
      u1_integrand_z(bbLocal)=mu_*dUdxsurf(bbLocal)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))/g/surfmetric_tilde!$!

      v1_integrand_x(bbLocal)=mu_*dVdxsurf(bbLocal)*Asratio**2 *dsin(yh(j))**2 *dcos(zh(k))*dsin(zh(k))/g/surfmetric_tilde!£!
      v1_integrand_y(bbLocal)=mu_*dVdxsurf(bbLocal)*dsin(yh(j))*(1.d0+(Asratio*dsin(zh(k)))**2/g)/surfmetric_tilde!~
      v1_integrand_z(bbLocal)=mu_*dVdxsurf(bbLocal)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))/g/surfmetric_tilde!!!

      w1_integrand_x(bbLocal)=mu_*dWdxsurf(bbLocal)*Asratio    *dcos(yh(j))    *dcos(zh(k))*dsin(yh(j))/g/surfmetric_tilde!$!
      w1_integrand_y(bbLocal)=mu_*dWdxsurf(bbLocal)*Asratio    *dcos(yh(j))    *dsin(zh(k))*dsin(yh(j))/g/surfmetric_tilde!!!
      w1_integrand_z(bbLocal)=mu_*dWdxsurf(bbLocal)*(1.d0 + dcos(yh(j))**2/g)/surfmetric_tilde!^
      !--------------------------------------------------------------------------------------------------------------------------
      !--------------------------------------------------------------------------------------------------------------------------
      u2_integrand_x(bbLocal)=mu_*dUdysurf(bbLocal)*Asratio*dcos(yh(j))*dcos(zh(k))**2*dsin(yh(j))/g/surfmetric_tilde!@
      u2_integrand_y(bbLocal)=mu_*dUdysurf(bbLocal)*Asratio*dcos(yh(j))*dcos(zh(k))*dsin(yh(j))*dsin(zh(k))/g/surfmetric_tilde!£!
      u2_integrand_z(bbLocal)=-mu_*dUdysurf(bbLocal)*Asratio**2*dcos(zh(k))*dsin(yh(j))**2/g/surfmetric_tilde!$!

      v2_integrand_x(bbLocal)=mu_*dVdysurf(bbLocal)*Asratio*dcos(yh(j))*dcos(zh(k))*dsin(yh(j))*dsin(zh(k))/g/surfmetric_tilde!£!
      v2_integrand_y(bbLocal)=mu_*dVdysurf(bbLocal)*Asratio*dcos(yh(j))*dsin(zh(k))**2*dsin(yh(j))/g/surfmetric_tilde!~
      v2_integrand_z(bbLocal)=-mu_*dVdysurf(bbLocal)*Asratio**2*dsin(yh(j))**2*dsin(zh(k))/g/surfmetric_tilde!!!

      w2_integrand_x(bbLocal)=mu_*dWdysurf(bbLocal)*dcos(yh(j))**2*dcos(zh(k))/g/surfmetric_tilde!$!
      w2_integrand_y(bbLocal)=mu_*dWdysurf(bbLocal)*dcos(yh(j))**2*dsin(zh(k))/g/surfmetric_tilde!!!
      w2_integrand_z(bbLocal)=-mu_*dWdysurf(bbLocal)*Asratio*0.5d0*dsin(2*yh(j))/g/surfmetric_tilde!^
      !--------------------------------------------------------------------------------------------------------------------------
      !--------------------------------------------------------------------------------------------------------------------------
      u3_integrand_x(bbLocal)=-mu_*dUdzsurf(bbLocal)*Asratio*0.5d0*dsin(2*zh(k))/surfmetric_tilde!@
      u3_integrand_y(bbLocal)=mu_*dUdzsurf(bbLocal)*Asratio*dcos(zh(k))**2/surfmetric_tilde!@
      u3_integrand_z(bbLocal)=0.0d0!$!

      v3_integrand_x(bbLocal)=-mu_*dVdzsurf(bbLocal)*Asratio*dsin(zh(k))**2/surfmetric_tilde!£!
      v3_integrand_y(bbLocal)=mu_*dVdzsurf(bbLocal)*Asratio*dcos(zh(k))*dsin(zh(k))/surfmetric_tilde!~
      v3_integrand_z(bbLocal)=0.0d0!!!

      w3_integrand_x(bbLocal)=-mu_*dWdzsurf(bbLocal)*dcos(yh(j))*dsin(zh(k))/surfmetric_tilde/dsin(yh(j))!$!
      w3_integrand_y(bbLocal)=mu_*dWdzsurf(bbLocal)*dcos(yh(j))*dcos(zh(k))/surfmetric_tilde/dsin(yh(j))!!!
      w3_integrand_z(bbLocal)=0.0d0
      !---------------------------------------------------------------------------------------------------------------------------
    end do;
  end do

  Viscdotn_x=u1_integrand_x+u2_integrand_x+u3_integrand_x+&
              v1_integrand_x+v2_integrand_x+v3_integrand_x+&
              w1_integrand_x+w2_integrand_x+w3_integrand_x

  Viscdotn_y=u1_integrand_y+u2_integrand_y+u3_integrand_y+&
              v1_integrand_y+v2_integrand_y+v3_integrand_y+&
              w1_integrand_y+w2_integrand_y+w3_integrand_y

  Viscdotn_z=u1_integrand_z+u2_integrand_z+u3_integrand_z+&
              v1_integrand_z+v2_integrand_z+v3_integrand_z+&
              w1_integrand_z+w2_integrand_z+w3_integrand_z

 pdotn_x=0.d0;pdotn_y=0.d0;pdotn_z=0.d0;
 do k=2,Nz;do j=min_index_Ny_pres,max_index_Ny_pres
   k_local=k-min_index_Nz_pres+1;j_local=j-min_index_Ny_pres+1
   bbLocal=j_local+(k_local-2)*NyLocPres ! We only want to store values from 2 to Nz
   surfmetric_tilde= dsqrt(Asratio**2*dsin(y(j))**2+dcos(y(j))**2)
   pdotn_x(bbLocal)=-1.d0*Asratio*pressurf(bbLocal)*dsin(y(j))**2*dcos(zfrac(k))/surfmetric_tilde
   pdotn_y(bbLocal)=-1.d0*Asratio*pressurf(bbLocal)*dsin(y(j))**2*dsin(zfrac(k))/surfmetric_tilde
   pdotn_z(bbLocal)=-1.d0*        pressurf(bbLocal)*dsin(y(j))*dcos(y(j))/surfmetric_tilde
  enddo; enddo

end subroutine utildeStressdotn

! ===============================================================================
subroutine Calcconcintegral(polyconc_,polyconc_int_)

  use module_grid
  use module_MPI

  implicit none
  include 'mpif.h'

  real(8),dimension(1:local_length_Pres),intent(in) :: polyconc_
  real(8),dimension(1:local_length_Pres) :: polyconc_use_
  real(8),dimension(1:numpolycint),intent(out)      :: polyconc_int_
  real(8) :: polyconc_max,polyconc_max_local
  integer :: ii  , bb
  polyconc_use_=polyconc_
  polyconc_max_local=maxval(polyconc_use_)
  call MPI_Reduce(polyconc_max_local, polyconc_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD,mpierr)
  do bb=1,local_length_Pres
    if (abs(polyconc_use_(bb)).lt.0.01d0*polyconc_max_local)  polyconc_use_(bb)=0.d0
  enddo

  ! The arguments of FluidVolumeIntegralIndivEval(a,b,c,d) are:
  ! a: Field that needs to be integrated,
  ! b: Volume Integrated variable
  ! c: Inner major radius of integration
  ! d: Outer major radius of integration
  do ii=1,numpolycint
  call FluidVolumeIntegralIndivEval(polyconc_use_,polyconc_int_(ii),0.d0,majorradout(ii))
  enddo
end subroutine Calcconcintegral
