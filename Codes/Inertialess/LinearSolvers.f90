subroutine SchurMatrixLocal(x_GMRES_Pres,S_p,ustar,vstar,wstar,tolDAGMGUse)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), intent(in) :: tolDAGMGUse
  real(8), dimension(1:local_length_Pres), intent(in) :: x_GMRES_Pres
  real(8), dimension(1:local_length_Pres), intent(out) :: S_p
  real(8), dimension(1:local_length_Vel), intent(inout) :: ustar,vstar,wstar
  real(8), dimension(1:local_length_Vel) :: GradPResX,GradPResY,GradPResZ
  integer :: iterdagmguse,ifirstlistrankuse
  call GradientLocalIndivEval(x_GMRES_Pres,GradPResX,GradPResY,GradPResZ)

  GradPResX=GradPResX/WeightLapLoc
  GradPResY=GradPResY/WeightLapLoc
  GradPResZ=GradPResZ/WeightLapLoc
  !print*,NProc,'Solving U equation in Local Schur'
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  !listrank_lapuse=listrank_lap

  call dagmgpar (local_length_Vel , CSRLapALoc,CSRLapJALoc,CSRLapIALoc , GradPResX , ustar ,&
  202 , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMGUse, &
  MPI_COMM_WORLD, listrank_lap ,ifirstlistrankuse )

  !print*,NProc,'Solving V equation in Local Schur'
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  !listrank_lapuse=listrank_lap
  call dagmgpar (local_length_Vel , CSRLapALoc,CSRLapJALoc,CSRLapIALoc , GradPResY , vstar ,&
  202 , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMGUse, &
  MPI_COMM_WORLD, listrank_lap ,ifirstlistrankuse )

  !print*,NProc,'Solving W equation in Local Schur'
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  !listrank_lapuse=listrank_lap
  call dagmgpar (local_length_Vel , CSRLapALoc,CSRLapJALoc,CSRLapIALoc , GradPResZ , wstar ,&
  202 , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMGUse, &
  MPI_COMM_WORLD, listrank_lap ,ifirstlistrankuse )

  call DivergenceLocalIndivEval(ustar,vstar,wstar,S_p)
  call MakeAxisUnique(S_p)
end subroutine SchurMatrixLocal

subroutine MakeAxisUnique(Poly_or_Pressure)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_Pres),intent(inout):: Poly_or_Pressure
  integer :: bb,i,k,ilocal
  real(8)::CorrectVar
  if (iny.eq.1 .or. iny.eq.NProcY) then
    if(NzlocPres.ne.Nz+1.or.min_index_Nz_pres.ne.1.or.max_index_Nz_pres.ne.Nz+1) STOP 'Error in MakeAxisUnique 1'
  endif
  if(iny.eq.1) then
    do i=min_index_Nx_pres,max_index_Nx_pres;
      ilocal=i-min_index_Nx_pres+1
      CorrectVar=0.d0
      do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
        bb=1+(k-min_index_Nz_pres)*NylocPres+(ilocal-1)*NylocPres*NzlocPres
        CorrectVar=CorrectVar+Poly_or_Pressure(bb)
      enddo;
      CorrectVar=CorrectVar/dfloat(Nz-1)
      do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
        ilocal=i-min_index_Nx_pres+1
        bb=1+(k-min_index_Nz_pres)*NylocPres+(ilocal-1)*NylocPres*NzlocPres
        Poly_or_Pressure(bb)=CorrectVar
      enddo
    enddo
  endif
  if(iny.eq.NProcY) then
    do i=min_index_Nx_pres,max_index_Nx_pres;
      ilocal=i-min_index_Nx_pres+1
      CorrectVar=0.d0
      do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
        bb=NylocPres+(k-min_index_Nz_pres)*NylocPres+(ilocal-1)*NylocPres*NzlocPres
        CorrectVar=CorrectVar+Poly_or_Pressure(bb)
      enddo;
      CorrectVar=CorrectVar/dfloat(Nz-1)
      do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
        ilocal=i-min_index_Nx_pres+1
        bb=NylocPres+(k-min_index_Nz_pres)*NylocPres+(ilocal-1)*NylocPres*NzlocPres
        Poly_or_Pressure(bb)=CorrectVar
      enddo
    enddo
  endif
end subroutine MakeAxisUnique

subroutine MakeAxisUniqueLinear(Poly_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_Elast_lin),intent(inout):: Poly_
  integer :: bb,i,k,ilocal
  real(8)::CorrectVar
  if(iny.eq.1) then
  if (min_index_Ny_pres.eq.1 .or. max_index_Ny_pres.eq.Ny+1) then
    if(NzlocPres.ne.Nz+1.or.min_index_Nz_pres.ne.1.or.max_index_Nz_pres.ne.Nz+1) STOP 'Error in MakeAxisUnique 1'
    do i=min_index_Nx_elast,max_index_Nx_elast;
      ilocal=i-min_index_Nx_elast+1
      CorrectVar=0.d0
      do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
        bb=1+(k-min_index_Nz_pres)*NylocPres+(ilocal-1)*NylocPres*NzlocPres
        CorrectVar=CorrectVar+Poly_(bb)
      enddo;
      CorrectVar=CorrectVar/dfloat(Nz-1)
      do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
        ilocal=i-min_index_Nx_elast+1
        bb=1+(k-min_index_Nz_pres)*NylocPres+(ilocal-1)*NylocPres*NzlocPres
        Poly_(bb)=CorrectVar
      enddo
    enddo
  endif
  if(iny.eq.NProcY) then
    do i=min_index_Nx_elast,max_index_Nx_elast;
      ilocal=i-min_index_Nx_elast+1
      CorrectVar=0.d0
      do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
        bb=NylocPres+(k-min_index_Nz_pres)*NylocPres+(ilocal-1)*NylocPres*NzlocPres
        CorrectVar=CorrectVar+Poly_(bb)
      enddo;
      CorrectVar=CorrectVar/dfloat(Nz-1)
      do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
        ilocal=i-min_index_Nx_elast+1
        bb=NylocPres+(k-min_index_Nz_pres)*NylocPres+(ilocal-1)*NylocPres*NzlocPres
        Poly_(bb)=CorrectVar
      enddo
    enddo
  endif
endif
end subroutine MakeAxisUniqueLinear

subroutine DivergenceLocalIndivEval(vel_x_in_,vel_y_in_,vel_z_in_,local_divergence_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_,vel_y_in_,vel_z_in_
  real(8), dimension(1:local_length_Pres), intent(out) :: local_divergence_

  real(8), dimension(1:local_length_Pres) :: dudx_xyz_,dvdx_xyz_,dwdx_xyz_
  real(8), dimension(1:local_length_Pres) :: dudy_xyz_,dvdy_xyz_,dwdy_xyz_
  real(8), dimension(1:local_length_Pres) :: dudz_xyz_,dvdz_xyz_,dwdz_xyz_
  real(8), dimension(1:local_length_Pres) :: u_xyz_,v_xyz_,w_xyz_

  call VelGradwithelasticcoordLocalIndivEval(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_xyz_,dvdx_xyz_,dwdx_xyz_,&
  dudy_xyz_,dvdy_xyz_,dwdy_xyz_,&
  dudz_xyz_,dvdz_xyz_,dwdz_xyz_,&
  u_xyz_,v_xyz_,w_xyz_,0)

  local_divergence_ = DxiDx1_div*dudx_xyz_+DxiDx2_div*dudy_xyz_+DxiDx3_div*dudz_xyz_+&
  DxiDx4_div*dvdx_xyz_+DxiDx5_div*dvdy_xyz_+DxiDx6_div*dvdz_xyz_+&
  DxiDx7_div*dwdx_xyz_+DxiDx8_div*dwdy_xyz_
  if (inx.eq.1) local_divergence_(1:NylocPres*NzlocPres)=0.d0
  if (inx.eq.NProcX) local_divergence_(local_length_Pres-NylocPres*NzlocPres+1:local_length_Pres)=0.d0
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine DivergenceLocalIndivEval

subroutine VelgradsLocalIndivEval_Newt(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_,dvdx_,dwdx_,dudy_,dvdy_,dwdy_,dudz_,dvdz_,dwdz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_,vel_y_in_,vel_z_in_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudx_,dvdx_,dwdx_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudy_,dvdy_,dwdy_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudz_,dvdz_,dwdz_
  real(8), dimension(1:local_length_Pres) :: u_xyz_,v_xyz_,w_xyz_

  real(8), dimension(1:local_length_Pres) :: dudx_xyz_,dvdx_xyz_,dwdx_xyz_
  real(8), dimension(1:local_length_Pres) :: dudy_xyz_,dvdy_xyz_,dwdy_xyz_
  real(8), dimension(1:local_length_Pres) :: dudz_xyz_,dvdz_xyz_,dwdz_xyz_

  call VelGradwithelasticcoordLocalIndivEval_Newt(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_xyz_,dvdx_xyz_,dwdx_xyz_,&
  dudy_xyz_,dvdy_xyz_,dwdy_xyz_,&
  dudz_xyz_,dvdz_xyz_,dwdz_xyz_)

  dudx_ = DxiDx1_VG*dudx_xyz_+DxiDx2_VG*dudy_xyz_+DxiDx3_VG*dudz_xyz_
  dudy_ = DxiDx4_VG*dudx_xyz_+DxiDx5_VG*dudy_xyz_+DxiDx6_VG*dudz_xyz_
  dudz_ = DxiDx7_VG*dudx_xyz_+DxiDx8_VG*dudy_xyz_

  dvdx_ = DxiDx1_VG*dvdx_xyz_+DxiDx2_VG*dvdy_xyz_+DxiDx3_VG*dvdz_xyz_
  dvdy_ = DxiDx4_VG*dvdx_xyz_+DxiDx5_VG*dvdy_xyz_+DxiDx6_VG*dvdz_xyz_
  dvdz_ = DxiDx7_VG*dvdx_xyz_+DxiDx8_VG*dvdy_xyz_

  dwdx_ = DxiDx1_VG*dwdx_xyz_+DxiDx2_VG*dwdy_xyz_+DxiDx3_VG*dwdz_xyz_
  dwdy_ = DxiDx4_VG*dwdx_xyz_+DxiDx5_VG*dwdy_xyz_+DxiDx6_VG*dwdz_xyz_
  dwdz_ = DxiDx7_VG*dwdx_xyz_+DxiDx8_VG*dwdy_xyz_

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine VelgradsLocalIndivEval_Newt

subroutine VelgradsLocalIndivEval(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_,dvdx_,dwdx_,dudy_,dvdy_,dwdy_,dudz_,dvdz_,dwdz_,u_xyz_,v_xyz_,w_xyz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_,vel_y_in_,vel_z_in_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudx_,dvdx_,dwdx_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudy_,dvdy_,dwdy_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudz_,dvdz_,dwdz_
  real(8), dimension(1:local_length_Pres), intent(out) :: u_xyz_,v_xyz_,w_xyz_

  real(8), dimension(1:local_length_Pres) :: dudx_xyz_,dvdx_xyz_,dwdx_xyz_
  real(8), dimension(1:local_length_Pres) :: dudy_xyz_,dvdy_xyz_,dwdy_xyz_
  real(8), dimension(1:local_length_Pres) :: dudz_xyz_,dvdz_xyz_,dwdz_xyz_

  call VelGradwithelasticcoordLocalIndivEval(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_xyz_,dvdx_xyz_,dwdx_xyz_,&
  dudy_xyz_,dvdy_xyz_,dwdy_xyz_,&
  dudz_xyz_,dvdz_xyz_,dwdz_xyz_,&
  u_xyz_,v_xyz_,w_xyz_,1)

  dudx_ = DxiDx1_VG*dudx_xyz_+DxiDx2_VG*dudy_xyz_+DxiDx3_VG*dudz_xyz_
  dudy_ = DxiDx4_VG*dudx_xyz_+DxiDx5_VG*dudy_xyz_+DxiDx6_VG*dudz_xyz_
  dudz_ = DxiDx7_VG*dudx_xyz_+DxiDx8_VG*dudy_xyz_

  dvdx_ = DxiDx1_VG*dvdx_xyz_+DxiDx2_VG*dvdy_xyz_+DxiDx3_VG*dvdz_xyz_
  dvdy_ = DxiDx4_VG*dvdx_xyz_+DxiDx5_VG*dvdy_xyz_+DxiDx6_VG*dvdz_xyz_
  dvdz_ = DxiDx7_VG*dvdx_xyz_+DxiDx8_VG*dvdy_xyz_

  dwdx_ = DxiDx1_VG*dwdx_xyz_+DxiDx2_VG*dwdy_xyz_+DxiDx3_VG*dwdz_xyz_
  dwdy_ = DxiDx4_VG*dwdx_xyz_+DxiDx5_VG*dwdy_xyz_+DxiDx6_VG*dwdz_xyz_
  dwdz_ = DxiDx7_VG*dwdx_xyz_+DxiDx8_VG*dwdy_xyz_


  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine VelgradsLocalIndivEval


subroutine VelgradsLocalIndivEval_VelGrid(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_,dvdx_,dwdx_,dudy_,dvdy_,dwdy_,dudz_,dvdz_,dwdz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_,vel_y_in_,vel_z_in_
  real(8), dimension(1:local_length_Vel), intent(out) :: dudx_,dvdx_,dwdx_
  real(8), dimension(1:local_length_Vel), intent(out) :: dudy_,dvdy_,dwdy_
  real(8), dimension(1:local_length_Vel), intent(out) :: dudz_,dvdz_,dwdz_

  real(8), dimension(1:local_length_Vel) :: dudx_xyz_,dvdx_xyz_,dwdx_xyz_
  real(8), dimension(1:local_length_Vel) :: dudy_xyz_,dvdy_xyz_,dwdy_xyz_
  real(8), dimension(1:local_length_Vel) :: dudz_xyz_,dvdz_xyz_,dwdz_xyz_

  call VelGradonVelGrid(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_xyz_,dvdx_xyz_,dwdx_xyz_,&
  dudy_xyz_,dvdy_xyz_,dwdy_xyz_,&
  dudz_xyz_,dvdz_xyz_,dwdz_xyz_)

  dudx_ = DxiDx1_VG_VelGrid*dudx_xyz_+DxiDx2_VG_VelGrid*dudy_xyz_+DxiDx3_VG_VelGrid*dudz_xyz_
  dudy_ = DxiDx4_VG_VelGrid*dudx_xyz_+DxiDx5_VG_VelGrid*dudy_xyz_+DxiDx6_VG_VelGrid*dudz_xyz_
  dudz_ = DxiDx7_VG_VelGrid*dudx_xyz_+DxiDx8_VG_VelGrid*dudy_xyz_

  dvdx_ = DxiDx1_VG_VelGrid*dvdx_xyz_+DxiDx2_VG_VelGrid*dvdy_xyz_+DxiDx3_VG_VelGrid*dvdz_xyz_
  dvdy_ = DxiDx4_VG_VelGrid*dvdx_xyz_+DxiDx5_VG_VelGrid*dvdy_xyz_+DxiDx6_VG_VelGrid*dvdz_xyz_
  dvdz_ = DxiDx7_VG_VelGrid*dvdx_xyz_+DxiDx8_VG_VelGrid*dvdy_xyz_

  dwdx_ = DxiDx1_VG_VelGrid*dwdx_xyz_+DxiDx2_VG_VelGrid*dwdy_xyz_+DxiDx3_VG_VelGrid*dwdz_xyz_
  dwdy_ = DxiDx4_VG_VelGrid*dwdx_xyz_+DxiDx5_VG_VelGrid*dwdy_xyz_+DxiDx6_VG_VelGrid*dwdz_xyz_
  dwdz_ = DxiDx7_VG_VelGrid*dwdx_xyz_+DxiDx8_VG_VelGrid*dwdy_xyz_

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine VelgradsLocalIndivEval_VelGrid


subroutine VelgradsLocal_pres2pres_Eval(vel_x_in_,dudx_,dudy_,dudz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Pres), intent(in) :: vel_x_in_
  real(8), dimension(1:local_length_Pres), intent(out) :: dudx_,dudy_,dudz_

  real(8), dimension(1:local_length_Pres) :: dudx_xyz_,dudy_xyz_,dudz_xyz_

  call VelGradonPressureEval(vel_x_in_,dudx_xyz_,dudy_xyz_,dudz_xyz_)

  dudx_ = DxiDx1_VG*dudx_xyz_+DxiDx2_VG*dudy_xyz_+DxiDx3_VG*dudz_xyz_
  dudy_ = DxiDx4_VG*dudx_xyz_+DxiDx5_VG*dudy_xyz_+DxiDx6_VG*dudz_xyz_
  dudz_ = DxiDx7_VG*dudx_xyz_+DxiDx8_VG*dudy_xyz_

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine VelgradsLocal_pres2pres_Eval

subroutine VelGradonPressureEval(vel_x_in_,dudx_,dudy_,dudz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Pres), intent(in) :: vel_x_in_
  real(8), dimension(1:local_length_Pres), intent(out)  :: dudx_,dudy_,dudz_

  real(8), dimension(1:local_length_pres+NylocPres*NzlocPres*LagOrderv2PX)::&
  local_U_For_Div_inX_

  real(8), dimension(1:local_length_pres+Block2Elem_dveldy+Block3Elem_dveldy)::&
  local_U_For_Div_inY_

  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local

  ! Step 1 : get the data from other PUs
  call CollectBlock67(vel_x_in_,local_U_For_Div_inX_,local_length_pres,Nylocpres*Nzlocpres*LagOrderv2PX)
  dudx_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*Nylocpres*Nzlocpres
        do w=1,LagOrderv2PX+1
          bbchose=i2_local+(i3_local-1)*Nylocpres+(add_dveldx(i1_local,w)-1)*Nylocpres*Nzlocpres
          dudx_(bb)=dudx_(bb)+local_U_For_Div_inX_(bbchose)*lag_dveldx(i1_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock23(vel_x_in_,local_U_For_Div_inY_,local_length_pres,Block2Elem_dveldy,Block3Elem_dveldy,&
  Nx_Pres_local_block,Ny_Pres_local_block,Nz_Pres_local_block)

  dudy_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*Nzlocpres
        do w=1,LagOrderv2PY+1
          dudy_(bb)=dudy_(bb)+local_U_For_Div_inY_(AddressMat_dveldy(bb,w))*lag_dveldy(i2_local,w)
        enddo
      enddo;
    enddo;
  enddo

  dudz_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*NzlocPres
        do w=1,LagOrderv2PZ+1
          AddressZ=add_dveldz(i3_local,w)-min_index_Nz_pres+1
          bbchose=i2_local+(AddressZ-1)*NylocPres+(i1_local-1)*NylocPres*NzlocPres
          if  (i2.gt.1.and.i2.lt.Ny+1) then
            dudz_(bb)=dudz_(bb)+vel_x_in_(bbchose)*lag_dveldz(i3_local,w)
          else
            dudz_(bb)=dudz_(bb)+dudy_(bbchose)*lag_dveldz(i3_local,w)
          endif
        enddo
      enddo;
    enddo;
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine VelGradonPressureEval

subroutine VelGradwithelasticcoordLocalIndivEval(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_xyz_,dvdx_xyz_,dwdx_xyz_,&
  dudy_xyz_,dvdy_xyz_,dwdy_xyz_,&
  dudz_xyz_,dvdz_xyz_,dwdz_xyz_,&
  u_xyz_,v_xyz_,w_xyz_,veleval)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_,vel_y_in_,vel_z_in_
  integer, intent(in) :: veleval
  real(8), dimension(1:local_length_Pres), intent(out)  :: dudx_xyz_,dvdx_xyz_,dwdx_xyz_
  real(8), dimension(1:local_length_Pres), intent(out)  :: dudy_xyz_,dvdy_xyz_,dwdy_xyz_
  real(8), dimension(1:local_length_Pres), intent(out)  :: dudz_xyz_,dvdz_xyz_,dwdz_xyz_
  real(8), dimension(1:local_length_Pres), intent(out)  :: u_xyz_,v_xyz_,w_xyz_

  real(8), dimension(1:local_length_Vel+Nyloc*Nzloc*LagOrderv2PX)::&
  local_U_For_Div_inX_,local_V_For_Div_inX_,local_W_For_Div_inX_
  real(8), dimension(1:NxlocPres*Nyloc*Nzloc) :: &
  dudx_xyhzh_,dvdx_xyhzh_,dwdx_xyhzh_,u_xyhzh_,v_xyhzh_,w_xyhzh_

  real(8), dimension(1:NxlocPres*Nyloc*Nzloc+Block2Elemyhtoy+Block3Elemyhtoy)::&
  dudx_xyhzh_inY_,dvdx_xyhzh_inY_,dwdx_xyhzh_inY_,u_xyhzh_inY_,v_xyhzh_inY_,w_xyhzh_inY_
  real(8), dimension(1:NxlocPres*NylocPres*Nzloc) :: &
  dudx_xyzh_,dvdx_xyzh_,dwdx_xyzh_,dudy_xyzh_,dvdy_xyzh_,dwdy_xyzh_,u_xyzh_,v_xyzh_,w_xyzh_

  real(8), dimension(1:NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+Block5Elemzhtoz) :: &
  dudx_xyzh_inZ_,dvdx_xyzh_inZ_,dwdx_xyzh_inZ_,dudy_xyzh_inZ_,dvdy_xyzh_inZ_,dwdy_xyzh_inZ_,&
  u_xyzh_inZ_,v_xyzh_inZ_,w_xyzh_inZ_

  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local

  ! Step 1 : get the data from other PUs
  !call VelForPresBlock67indiv(vel_x_in_,local_U_For_Div_inX_)
  !call VelForPresBlock67indiv(vel_y_in_,local_V_For_Div_inX_)
  !call VelForPresBlock67indiv(vel_z_in_,local_W_For_Div_inX_)
  call CollectBlock67(vel_x_in_,local_U_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  call CollectBlock67(vel_y_in_,local_V_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  call CollectBlock67(vel_z_in_,local_W_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  dudx_xyhzh_=0.d0;u_xyhzh_=0.d0;
  dvdx_xyhzh_=0.d0;v_xyhzh_=0.d0;
  dwdx_xyhzh_=0.d0;w_xyhzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
        do w=1,LagOrderv2PX
          bbchose=i2_local+(i3_local-1)*Nyloc+(addxhtox(i1_local,w)-1)*Nyloc*Nzloc
          u_xyhzh_(bb)=   u_xyhzh_(bb)+local_U_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
          v_xyhzh_(bb)=   v_xyhzh_(bb)+local_V_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
          w_xyhzh_(bb)=   w_xyhzh_(bb)+local_W_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
          dudx_xyhzh_(bb)=dudx_xyhzh_(bb)+local_U_For_Div_inX_(bbchose)*lagdvldxonx(i1_local,w)
          dvdx_xyhzh_(bb)=dvdx_xyhzh_(bb)+local_V_For_Div_inX_(bbchose)*lagdvldxonx(i1_local,w)
          dwdx_xyhzh_(bb)=dwdx_xyhzh_(bb)+local_W_For_Div_inX_(bbchose)*lagdvldxonx(i1_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock23(u_xyhzh_,u_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(v_xyhzh_,v_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(w_xyhzh_,w_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(dudx_xyhzh_,dudx_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(dvdx_xyhzh_,dvdx_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(dwdx_xyhzh_,dwdx_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)

  dudx_xyzh_=0.d0;u_xyzh_=0.d0;dudy_xyzh_=0.d0;
  dvdx_xyzh_=0.d0;v_xyzh_=0.d0;dvdy_xyzh_=0.d0;
  dwdx_xyzh_=0.d0;w_xyzh_=0.d0;dwdy_xyzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*Nzloc
        do w=1,LagOrderv2PY
          dudy_xyzh_(bb)=dudy_xyzh_(bb)+u_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagdvldyony(i2_local,w)
          dvdy_xyzh_(bb)=dvdy_xyzh_(bb)+v_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagdvldyony(i2_local,w)
          dwdy_xyzh_(bb)=dwdy_xyzh_(bb)+w_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagdvldyony(i2_local,w)

          dudx_xyzh_(bb)=dudx_xyzh_(bb)+dudx_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          dvdx_xyzh_(bb)=dvdx_xyzh_(bb)+dvdx_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          dwdx_xyzh_(bb)=dwdx_xyzh_(bb)+dwdx_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)

          u_xyzh_(bb)=u_xyzh_(bb)+u_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          v_xyzh_(bb)=v_xyzh_(bb)+v_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          w_xyzh_(bb)=w_xyzh_(bb)+w_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock45(dudy_xyzh_,dudy_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dvdy_xyzh_,dvdy_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dwdy_xyzh_,dwdy_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dudx_xyzh_,dudx_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dvdx_xyzh_,dvdx_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dwdx_xyzh_,dwdx_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(u_xyzh_   ,u_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(v_xyzh_   ,v_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(w_xyzh_   ,w_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)

  dudx_xyz_=0.d0;dudy_xyz_=0.d0;dudz_xyz_=0.d0;
  dvdx_xyz_=0.d0;dvdy_xyz_=0.d0;dvdz_xyz_=0.d0;
  dwdx_xyz_=0.d0;dwdy_xyz_=0.d0;dwdz_xyz_=0.d0;
  u_xyz_   =0.d0;   v_xyz_=0.d0;   w_xyz_=0.d0;

  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*NzlocPres
        do w=1,LagOrderv2PZ
          AddressZ=addzhtoz(i3_local,w)-min_index_Nz_vel+1
          if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then
            if(AddressZ.lt.1.or.AddressZ.gt.Nzloc) &
            STOP 'This should not have happened in VelGradwithelasticcoordLocalIndivEval'
          endif
          bbchose=i2_local+(AddressZ-1)*NylocPres+(i1_local-1)*NylocPres*Nzloc! Box 1
          if (AddressZ.gt.Nzloc)&
          bbchose=NxlocPres*NylocPres*Nzloc+&
          i2_local+(AddressZ-Nzloc-1)*Ny4_Pres_local+(i1_local-1)*Ny4_Pres_local*Nz4_local! Box 4
          if (AddressZ.le.0)&
          bbchose=NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+&
          i2_local+(AddressZ+Nz5_local-1)*Ny5_Pres_local+(i1_local-1)*Ny5_Pres_local*Nz5_local! Box 5

          if (veleval.eq.1) then
            u_xyz_(bb)=u_xyz_(bb)+u_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
            v_xyz_(bb)=v_xyz_(bb)+v_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
            w_xyz_(bb)=w_xyz_(bb)+w_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
          endif
          dudx_xyz_(bb)=dudx_xyz_(bb)+dudx_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
          dvdx_xyz_(bb)=dvdx_xyz_(bb)+dvdx_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
          dwdx_xyz_(bb)=dwdx_xyz_(bb)+dwdx_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)

          dudy_xyz_(bb)=dudy_xyz_(bb)+dudy_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
          dvdy_xyz_(bb)=dvdy_xyz_(bb)+dvdy_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
          dwdy_xyz_(bb)=dwdy_xyz_(bb)+dwdy_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)

          if  (i2.gt.1.and.i2.lt.Ny+1) then
            dudz_xyz_(bb)=dudz_xyz_(bb)+u_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
            dvdz_xyz_(bb)=dvdz_xyz_(bb)+v_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
            dwdz_xyz_(bb)=dwdz_xyz_(bb)+w_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
          else
            dudz_xyz_(bb)=dudz_xyz_(bb)+dudy_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
            dvdz_xyz_(bb)=dvdz_xyz_(bb)+dvdy_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
            dwdz_xyz_(bb)=dwdz_xyz_(bb)+dwdy_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
          endif
        enddo
      enddo;
    enddo;
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine VelGradwithelasticcoordLocalIndivEval

subroutine VelGradwithelasticcoordLocalIndivEval_Newt(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_xyz_,dvdx_xyz_,dwdx_xyz_,&
  dudy_xyz_,dvdy_xyz_,dwdy_xyz_,&
  dudz_xyz_,dvdz_xyz_,dwdz_xyz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_,vel_y_in_,vel_z_in_
  real(8), dimension(1:local_length_Pres), intent(out)  :: dudx_xyz_,dvdx_xyz_,dwdx_xyz_
  real(8), dimension(1:local_length_Pres), intent(out)  :: dudy_xyz_,dvdy_xyz_,dwdy_xyz_
  real(8), dimension(1:local_length_Pres), intent(out)  :: dudz_xyz_,dvdz_xyz_,dwdz_xyz_

  real(8), dimension(1:local_length_Vel+Nyloc*Nzloc*LagOrderv2PX)::&
  local_U_For_Div_inX_,local_V_For_Div_inX_,local_W_For_Div_inX_
  real(8), dimension(1:NxlocPres*Nyloc*Nzloc) :: &
  dudx_xyhzh_,dvdx_xyhzh_,dwdx_xyhzh_,u_xyhzh_,v_xyhzh_,w_xyhzh_

  real(8), dimension(1:NxlocPres*Nyloc*Nzloc+Block2Elemyhtoy+Block3Elemyhtoy)::&
  dudx_xyhzh_inY_,dvdx_xyhzh_inY_,dwdx_xyhzh_inY_,u_xyhzh_inY_,v_xyhzh_inY_,w_xyhzh_inY_
  real(8), dimension(1:NxlocPres*NylocPres*Nzloc) :: &
  dudx_xyzh_,dvdx_xyzh_,dwdx_xyzh_,dudy_xyzh_,dvdy_xyzh_,dwdy_xyzh_,u_xyzh_,v_xyzh_,w_xyzh_

  real(8), dimension(1:NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+Block5Elemzhtoz) :: &
  dudx_xyzh_inZ_,dvdx_xyzh_inZ_,dwdx_xyzh_inZ_,dudy_xyzh_inZ_,dvdy_xyzh_inZ_,dwdy_xyzh_inZ_,&
  u_xyzh_inZ_,v_xyzh_inZ_,w_xyzh_inZ_

  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local

  ! Step 1 : get the data from other PUs
  !call VelForPresBlock67indiv(vel_x_in_,local_U_For_Div_inX_)
  !call VelForPresBlock67indiv(vel_y_in_,local_V_For_Div_inX_)
  !call VelForPresBlock67indiv(vel_z_in_,local_W_For_Div_inX_)
  call CollectBlock67(vel_x_in_,local_U_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  call CollectBlock67(vel_y_in_,local_V_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  call CollectBlock67(vel_z_in_,local_W_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  dudx_xyhzh_=0.d0;u_xyhzh_=0.d0;
  dvdx_xyhzh_=0.d0;v_xyhzh_=0.d0;
  dwdx_xyhzh_=0.d0;w_xyhzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
        do w=1,LagOrderv2PX
          bbchose=i2_local+(i3_local-1)*Nyloc+(addxhtox(i1_local,w)-1)*Nyloc*Nzloc
          u_xyhzh_(bb)=   u_xyhzh_(bb)+local_U_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
          v_xyhzh_(bb)=   v_xyhzh_(bb)+local_V_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
          w_xyhzh_(bb)=   w_xyhzh_(bb)+local_W_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
          dudx_xyhzh_(bb)=dudx_xyhzh_(bb)+local_U_For_Div_inX_(bbchose)*lagdvldxonx(i1_local,w)
          dvdx_xyhzh_(bb)=dvdx_xyhzh_(bb)+local_V_For_Div_inX_(bbchose)*lagdvldxonx(i1_local,w)
          dwdx_xyhzh_(bb)=dwdx_xyhzh_(bb)+local_W_For_Div_inX_(bbchose)*lagdvldxonx(i1_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock23(u_xyhzh_,u_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(v_xyhzh_,v_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(w_xyhzh_,w_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(dudx_xyhzh_,dudx_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(dvdx_xyhzh_,dvdx_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(dwdx_xyhzh_,dwdx_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)

  dudx_xyzh_=0.d0;u_xyzh_=0.d0;dudy_xyzh_=0.d0;
  dvdx_xyzh_=0.d0;v_xyzh_=0.d0;dvdy_xyzh_=0.d0;
  dwdx_xyzh_=0.d0;w_xyzh_=0.d0;dwdy_xyzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*Nzloc
        do w=1,LagOrderv2PY
          dudy_xyzh_(bb)=dudy_xyzh_(bb)+u_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagdvldyony(i2_local,w)
          dvdy_xyzh_(bb)=dvdy_xyzh_(bb)+v_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagdvldyony(i2_local,w)
          dwdy_xyzh_(bb)=dwdy_xyzh_(bb)+w_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagdvldyony(i2_local,w)

          dudx_xyzh_(bb)=dudx_xyzh_(bb)+dudx_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          dvdx_xyzh_(bb)=dvdx_xyzh_(bb)+dvdx_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          dwdx_xyzh_(bb)=dwdx_xyzh_(bb)+dwdx_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)

          u_xyzh_(bb)=u_xyzh_(bb)+u_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          v_xyzh_(bb)=v_xyzh_(bb)+v_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          w_xyzh_(bb)=w_xyzh_(bb)+w_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock45(dudy_xyzh_,dudy_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dvdy_xyzh_,dvdy_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dwdy_xyzh_,dwdy_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dudx_xyzh_,dudx_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dvdx_xyzh_,dvdx_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(dwdx_xyzh_,dwdx_xyzh_inZ_,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(u_xyzh_   ,u_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(v_xyzh_   ,v_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(w_xyzh_   ,w_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)

  dudx_xyz_=0.d0;dudy_xyz_=0.d0;dudz_xyz_=0.d0;
  dvdx_xyz_=0.d0;dvdy_xyz_=0.d0;dvdz_xyz_=0.d0;
  dwdx_xyz_=0.d0;dwdy_xyz_=0.d0;dwdz_xyz_=0.d0;

  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*NzlocPres
        do w=1,LagOrderv2PZ
          AddressZ=addzhtoz(i3_local,w)-min_index_Nz_vel+1
          if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then
            if(AddressZ.lt.1.or.AddressZ.gt.Nzloc) &
            STOP 'This should not have happened in VelGradwithelasticcoordLocalIndivEval'
          endif
          bbchose=i2_local+(AddressZ-1)*NylocPres+(i1_local-1)*NylocPres*Nzloc! Box 1
          if (AddressZ.gt.Nzloc)&
          bbchose=NxlocPres*NylocPres*Nzloc+&
          i2_local+(AddressZ-Nzloc-1)*Ny4_Pres_local+(i1_local-1)*Ny4_Pres_local*Nz4_local! Box 4
          if (AddressZ.le.0)&
          bbchose=NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+&
          i2_local+(AddressZ+Nz5_local-1)*Ny5_Pres_local+(i1_local-1)*Ny5_Pres_local*Nz5_local! Box 5

          dudx_xyz_(bb)=dudx_xyz_(bb)+dudx_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
          dvdx_xyz_(bb)=dvdx_xyz_(bb)+dvdx_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
          dwdx_xyz_(bb)=dwdx_xyz_(bb)+dwdx_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)

          dudy_xyz_(bb)=dudy_xyz_(bb)+dudy_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
          dvdy_xyz_(bb)=dvdy_xyz_(bb)+dvdy_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
          dwdy_xyz_(bb)=dwdy_xyz_(bb)+dwdy_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)

          if  (i2.gt.1.and.i2.lt.Ny+1) then
            dudz_xyz_(bb)=dudz_xyz_(bb)+u_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
            dvdz_xyz_(bb)=dvdz_xyz_(bb)+v_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
            dwdz_xyz_(bb)=dwdz_xyz_(bb)+w_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
          else
            dudz_xyz_(bb)=dudz_xyz_(bb)+dudy_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
            dvdz_xyz_(bb)=dvdz_xyz_(bb)+dvdy_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
            dwdz_xyz_(bb)=dwdz_xyz_(bb)+dwdy_xyzh_inZ_(bbchose)*lagdvldzonz(i3_local,w)
          endif
        enddo
      enddo;
    enddo;
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine VelGradwithelasticcoordLocalIndivEval_Newt

subroutine VelGradonVelGrid(vel_x_in_,vel_y_in_,vel_z_in_,&
  dudx_,dvdx_,dwdx_,&
  dudy_,dvdy_,dwdy_,&
  dudz_,dvdz_,dwdz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_,vel_y_in_,vel_z_in_
  real(8), dimension(1:local_length_Vel), intent(out)  :: dudx_,dvdx_,dwdx_
  real(8), dimension(1:local_length_Vel), intent(out)  :: dudy_,dvdy_,dwdy_
  real(8), dimension(1:local_length_Vel), intent(out)  :: dudz_,dvdz_,dwdz_

  real(8), dimension(1:local_length_Vel+Nyloc*Nzloc*(LagOrderv2PX+1))::&
                    velx_x_,vely_x_,velz_x_
  real(8), dimension(1:local_length_Vel+Block2Elemyhtoyh+Block3Elemyhtoyh)::&
                    velx_y_,vely_y_,velz_y_
  real(8), dimension(1:local_length_Vel+Block4Elemzhtozh+Block5Elemzhtozh)::&
                    velx_z_,vely_z_,velz_z_
  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local

  ! Step 1 : get the data from other PUs
  call CollectBlock67(vel_x_in_,velx_x_,local_length_Vel,Nyloc*Nzloc*(LagOrderv2PX+1))
  call CollectBlock67(vel_y_in_,vely_x_,local_length_Vel,Nyloc*Nzloc*(LagOrderv2PX+1))
  call CollectBlock67(vel_z_in_,velz_x_,local_length_Vel,Nyloc*Nzloc*(LagOrderv2PX+1))

  call CollectBlock23(vel_x_in_,velx_y_,local_length_Vel,Block2Elemyhtoyh,Block3Elemyhtoyh,&
  Nx_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(vel_y_in_,vely_y_,local_length_Vel,Block2Elemyhtoyh,Block3Elemyhtoyh,&
  Nx_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(vel_z_in_,velz_y_,local_length_Vel,Block2Elemyhtoyh,Block3Elemyhtoyh,&
  Nx_local_block,Ny_local_block,Nz_local_block)

  call CollectBlock45(vel_x_in_,velx_z_,local_length_Vel,Block4Elemzhtozh,Block5Elemzhtozh)
  call CollectBlock45(vel_y_in_,vely_z_,local_length_Vel,Block4Elemzhtozh,Block5Elemzhtozh)
  call CollectBlock45(vel_z_in_,velz_z_,local_length_Vel,Block4Elemzhtozh,Block5Elemzhtozh)

  dudx_=0.d0; dvdx_=0.d0; dwdx_=0.d0;
  dudy_=0.d0; dvdy_=0.d0; dwdy_=0.d0;
  dudz_=0.d0; dvdz_=0.d0; dwdz_=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel;
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc

        do w=1,LagOrderv2PX+1
          bbchose=i2_local+(i3_local-1)*Nyloc+(addxhtoxh(i1_local,w)-1)*Nyloc*Nzloc
          dudx_(bb)=dudx_(bb)+velx_x_(bbchose)*lagdvldxonxh(i1_local,w)
          dvdx_(bb)=dvdx_(bb)+vely_x_(bbchose)*lagdvldxonxh(i1_local,w)
          dwdx_(bb)=dwdx_(bb)+velz_x_(bbchose)*lagdvldxonxh(i1_local,w)
        enddo

        do w=1,LagOrderv2PY+1
          dudy_(bb)=dudy_(bb)+velx_y_(AddressMatyVel2Vel(bb,w))*lagdvldyonyh(i2_local,w)
          dvdy_(bb)=dvdy_(bb)+vely_y_(AddressMatyVel2Vel(bb,w))*lagdvldyonyh(i2_local,w)
          dwdy_(bb)=dwdy_(bb)+velz_y_(AddressMatyVel2Vel(bb,w))*lagdvldyonyh(i2_local,w)
        enddo

        do w=1,LagOrderv2PZ+1
          AddressZ=addzhtozh(i3_local,w)-min_index_Nz_vel+1
          bbchose=i2_local+(AddressZ-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
          dudz_(bb)=dudz_(bb)+velx_z_(bbchose)*lagdvldzonzh(i3_local,w)
          dvdz_(bb)=dvdz_(bb)+vely_z_(bbchose)*lagdvldzonzh(i3_local,w)
          dwdz_(bb)=dwdz_(bb)+velz_z_(bbchose)*lagdvldzonzh(i3_local,w)
        enddo

      enddo;
    enddo;
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine VelGradonVelGrid


subroutine GradientLocalIndivEvalonPres(var_in_,local_gradient_X_,local_gradient_Y_,local_gradient_Z_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Pres), intent(in) :: var_in_
  real(8), dimension(1:local_length_Vel):: grad_x_,grad_y_,grad_z_
  real(8), dimension(1:local_length_Pres), intent(out) :: local_gradient_X_,local_gradient_Y_,local_gradient_Z_

  call GradientLocalIndivEval(var_in_,grad_x_,grad_y_,grad_z_)
  call Interpolatevel2pres(grad_x_,local_gradient_X_)
  call Interpolatevel2pres(grad_y_,local_gradient_Y_)
  call Interpolatevel2pres(grad_z_,local_gradient_Z_)

end subroutine GradientLocalIndivEvalonPres

subroutine GradientLocalIndivEval(var_in_,local_gradient_X_,local_gradient_Y_,local_gradient_Z_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Pres), intent(in) :: var_in_
  real(8), dimension(1:local_length_Vel), intent(out) :: local_gradient_X_,local_gradient_Y_,local_gradient_Z_

  real(8), dimension(1:local_length_Pres+NylocPres*NzlocPres*LagOrderP2VX):: local_P_For_Grad_
  real(8), dimension(1:Nxloc*NylocPres*NzlocPres) :: dpdx_xhyz_,p_xhyz_
  real(8), dimension(1:Nxloc*NylocPres*NzlocPres+Block2Elemytoyh+Block3Elemytoyh) :: dpdx_xhyz_inY_,p_xhyz_inY_
  real(8), dimension(1:Nxloc*Nyloc*NzlocPres) :: p_xhyhz_,dpdx_xhyhz_,dpdy_xhyhz_
  real(8), dimension(1:Nxloc*Nyloc*NzlocPres+Block4Elemztozh+Block5Elemztozh) :: p_xhyhz_inZ_,dpdx_xhyhz_inZ_,dpdy_xhyhz_inZ_
  real(8), dimension(1:local_length_Vel) :: dpdx_xhyhzh_,dpdy_xhyhzh_,dpdz_xhyhzh_
  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local

  call CollectBlock67(var_in_,local_P_For_Grad_,local_length_Pres,Nylocpres*Nzlocpres*LagOrderP2VX)
  dpdx_xhyz_=0.d0;p_xhyz_=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel;
    i1_local=i1-min_index_Nx_vel+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*NylocPres+(i1_local-1)*NylocPres*NzlocPres
        do w=1,LagOrderP2VX
          bbchose=i2_local+(i3_local-1)*NylocPres+(addxtoxh(i1_local,w)-1)*NylocPres*NzlocPres
          p_xhyz_(bb)=   p_xhyz_(bb)+local_P_For_Grad_(bbchose)*   lagxtoxh(i1_local,w)
          dpdx_xhyz_(bb)=dpdx_xhyz_(bb)+local_P_For_Grad_(bbchose)*lagdpdxonxh(i1_local,w)
        enddo
      enddo;
    enddo;
  enddo
  !print*,irank,'p_xhyz_',maxval(p_xhyz_),maxval(dpdx_xhyz_)

  call CollectBlock23(p_xhyz_   ,p_xhyz_inY_,Nxloc*NylocPres*NzlocPres,Block2Elemytoyh,Block3Elemytoyh,&
  Nx_local_block,Ny_Pres_local_block,Nz_Pres_local_block)
  call CollectBlock23(dpdx_xhyz_,dpdx_xhyz_inY_,Nxloc*NylocPres*NzlocPres,Block2Elemytoyh,Block3Elemytoyh,&
  Nx_local_block,Ny_Pres_local_block,Nz_Pres_local_block)
  dpdx_xhyhz_=0.d0;p_xhyhz_=0.d0;dpdy_xhyhz_=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel;
    i1_local=i1-min_index_Nx_vel+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*NzlocPres
        do w=1,LagOrderP2VY
          p_xhyhz_(bb)=   p_xhyhz_(bb)+   p_xhyz_inY_(AddressMatyPres2Vel(bb,w))*   lagytoyh(i2_local,w)
          dpdx_xhyhz_(bb)=dpdx_xhyhz_(bb)+dpdx_xhyz_inY_(AddressMatyPres2Vel(bb,w))*   lagytoyh(i2_local,w)
          dpdy_xhyhz_(bb)=dpdy_xhyhz_(bb)+   p_xhyz_inY_(AddressMatyPres2Vel(bb,w))*lagdpdyonyh(i2_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock45(p_xhyhz_   ,p_xhyhz_inZ_,Nxloc*Nyloc*NzlocPres,Block4Elemztozh,Block5Elemztozh)
  call CollectBlock45(dpdx_xhyhz_,dpdx_xhyhz_inZ_,Nxloc*Nyloc*NzlocPres,Block4Elemztozh,Block5Elemztozh)
  call CollectBlock45(dpdy_xhyhz_,dpdy_xhyhz_inZ_,Nxloc*Nyloc*NzlocPres,Block4Elemztozh,Block5Elemztozh)
  dpdx_xhyhzh_=0.d0;dpdy_xhyhzh_=0.d0;dpdz_xhyhzh_=0.d0;
  do i1=max(2,min_index_Nx_vel),min(max_index_Nx_vel,Nx-1);
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
        do w=1,LagOrderP2VZ
          AddressZ=addztozh(i3_local,w)-min_index_Nz_pres+1
          if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then
            if(AddressZ.lt.1.or.AddressZ.gt.NzlocPres) &
            STOP 'This should not have happened in GradientLocalIndivEval'
          endif
          bbchose=i2_local+(AddressZ-1)*Nyloc+(i1_local-1)*Nyloc*NzlocPres! Box 1

          if (AddressZ.gt.NzlocPres.or. AddressZ.le.0) STOP 'Periodicity not yet thought completely'
          if (AddressZ.gt.NzlocPres)&
          bbchose=Nxloc*Nyloc*NzlocPres+&
          i2_local+(AddressZ-NzlocPres-1)*Ny4_local+(i1_local-1)*Ny4_local*Nz4_Pres_local! Box 4
          if (AddressZ.le.0)&
          bbchose=Nxloc*Nyloc*NzlocPres+Block4Elemztozh+&
          i2_local+(AddressZ+Nz5_Pres_local-1)*Ny5_local+(i1_local-1)*Ny5_local*Nz5_Pres_local! Box 5

          dpdx_xhyhzh_(bb)=dpdx_xhyhzh_(bb)+dpdx_xhyhz_inZ_(bbchose)*lagztozh(i3_local,w)
          dpdy_xhyhzh_(bb)=dpdy_xhyhzh_(bb)+dpdy_xhyhz_inZ_(bbchose)*lagztozh(i3_local,w)
          dpdz_xhyhzh_(bb)=dpdz_xhyhzh_(bb)+p_xhyhz_inZ_(bbchose)*lagdpdzonzh(i3_local,w)
        enddo
      enddo;
    enddo;
  enddo

  local_gradient_X_ = DxiDx1_pgrad*dpdx_xhyhzh_+DxiDx2_pgrad*dpdy_xhyhzh_+DxiDx3_pgrad*dpdz_xhyhzh_
  local_gradient_Y_ = DxiDx4_pgrad*dpdx_xhyhzh_+DxiDx5_pgrad*dpdy_xhyhzh_+DxiDx6_pgrad*dpdz_xhyhzh_
  local_gradient_Z_ = DxiDx7_pgrad*dpdx_xhyhzh_+DxiDx8_pgrad*dpdy_xhyhzh_
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)

end subroutine GradientLocalIndivEval


subroutine ElasticGradientLocalIndivEval(var_in_,E_xhyhzh_,dEdx_xhyhzh_,dEdy_xhyhzh_,dEdz_xhyhzh_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Pres), intent(in) :: var_in_
  real(8), dimension(1:local_length_Vel), intent(out) :: E_xhyhzh_,dEdx_xhyhzh_,dEdy_xhyhzh_,dEdz_xhyhzh_

  real(8), dimension(1:local_length_Pres+NylocPres*NzlocPres*LagOrderE2VX):: local_E_For_Grad_
  real(8), dimension(1:Nxloc*NylocPres*NzlocPres) :: dEdx_xhyz_,E_xhyz_
  real(8), dimension(1:Nxloc*NylocPres*NzlocPres+Block2Elemytoyh+Block3Elemytoyh) :: dEdx_xhyz_inY_,E_xhyz_inY_
  real(8), dimension(1:Nxloc*Nyloc*NzlocPres) :: E_xhyhz_,dEdx_xhyhz_,dEdy_xhyhz_
  real(8), dimension(1:Nxloc*Nyloc*NzlocPres+Block4Elemztozh+Block5Elemztozh) :: E_xhyhz_inZ_,dEdx_xhyhz_inZ_,dEdy_xhyhz_inZ_

  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local

  call CollectBlock67(var_in_,local_E_For_Grad_,local_length_Pres,Nylocpres*Nzlocpres*LagOrderE2VX)
  dEdx_xhyz_=0.d0;E_xhyz_=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel;
    i1_local=i1-min_index_Nx_vel+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*NylocPres+(i1_local-1)*NylocPres*NzlocPres
        do w=1,LagOrderE2VX
          bbchose=i2_local+(i3_local-1)*NylocPres+(addxtoxh_elas(i1_local,w)-1)*NylocPres*NzlocPres
          E_xhyz_(bb)=   E_xhyz_(bb)+local_E_For_Grad_(bbchose)*   lagxtoxh_elas(i1_local,w)
          dEdx_xhyz_(bb)=dEdx_xhyz_(bb)+local_E_For_Grad_(bbchose)*lagdEdxonxh_elas(i1_local,w)
        enddo
      enddo;
    enddo;
  enddo
  !print*,irank,'p_xhyz_',maxval(p_xhyz_),maxval(dpdx_xhyz_)

  call CollectBlock23(E_xhyz_   ,E_xhyz_inY_,Nxloc*NylocPres*NzlocPres,Block2Elemytoyh,Block3Elemytoyh,&
  Nx_local_block,Ny_Pres_local_block,Nz_Pres_local_block)
  call CollectBlock23(dEdx_xhyz_,dEdx_xhyz_inY_,Nxloc*NylocPres*NzlocPres,Block2Elemytoyh,Block3Elemytoyh,&
  Nx_local_block,Ny_Pres_local_block,Nz_Pres_local_block)
  dEdx_xhyhz_=0.d0;E_xhyhz_=0.d0;dEdy_xhyhz_=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel;
    i1_local=i1-min_index_Nx_vel+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*NzlocPres
        do w=1,LagOrderE2VY
          E_xhyhz_(bb)=   E_xhyhz_(bb)+   E_xhyz_inY_(AddressMatyElast2Vel(bb,w))*   lagytoyh_elas(i2_local,w)
          dEdx_xhyhz_(bb)=dEdx_xhyhz_(bb)+dEdx_xhyz_inY_(AddressMatyElast2Vel(bb,w))*   lagytoyh_elas(i2_local,w)
          dEdy_xhyhz_(bb)=dEdy_xhyhz_(bb)+   E_xhyz_inY_(AddressMatyElast2Vel(bb,w))*lagdEdyonyh_elas(i2_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock45(E_xhyhz_   ,E_xhyhz_inZ_   ,Nxloc*Nyloc*NzlocPres,Block4Elemztozh,Block5Elemztozh)
  call CollectBlock45(dEdx_xhyhz_,dEdx_xhyhz_inZ_,Nxloc*Nyloc*NzlocPres,Block4Elemztozh,Block5Elemztozh)
  call CollectBlock45(dEdy_xhyhz_,dEdy_xhyhz_inZ_,Nxloc*Nyloc*NzlocPres,Block4Elemztozh,Block5Elemztozh)
  E_xhyhzh_=0.d0;dEdx_xhyhzh_=0.d0;dEdy_xhyhzh_=0.d0;dEdz_xhyhzh_=0.d0;
  do i1=max(2,min_index_Nx_vel),min(max_index_Nx_vel,Nx-1);
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
        do w=1,LagOrderE2VZ
          AddressZ=addztozh_elas(i3_local,w)-min_index_Nz_pres+1
          if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then
            if(AddressZ.lt.1.or.AddressZ.gt.NzlocPres) &
            STOP 'This should not have happened in ElasticGradientLocalIndivEval'
          endif
          bbchose=i2_local+(AddressZ-1)*Nyloc+(i1_local-1)*Nyloc*NzlocPres! Box 1

          if (AddressZ.gt.NzlocPres.or. AddressZ.le.0) STOP 'Periodicity not yet thought/ implemented completely'
          if (AddressZ.gt.NzlocPres)&
          bbchose=Nxloc*Nyloc*NzlocPres+&
          i2_local+(AddressZ-NzlocPres-1)*Ny4_local+(i1_local-1)*Ny4_local*Nz4_Pres_local! Box 4
          if (AddressZ.le.0)&
          bbchose=Nxloc*Nyloc*NzlocPres+Block4Elemztozh+&
          i2_local+(AddressZ+Nz5_Pres_local-1)*Ny5_local+(i1_local-1)*Ny5_local*Nz5_Pres_local! Box 5

          E_xhyhzh_(bb)=E_xhyhzh_(bb)+E_xhyhz_inZ_(bbchose)*lagztozh_elas(i3_local,w)
          dEdx_xhyhzh_(bb)=dEdx_xhyhzh_(bb)+dEdx_xhyhz_inZ_(bbchose)*lagztozh_elas(i3_local,w)
          dEdy_xhyhzh_(bb)=dEdy_xhyhzh_(bb)+dEdy_xhyhz_inZ_(bbchose)*lagztozh_elas(i3_local,w)
          dEdz_xhyhzh_(bb)=dEdz_xhyhzh_(bb)+E_xhyhz_inZ_(bbchose)*lagdEdzonzh_elas(i3_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)

end subroutine ElasticGradientLocalIndivEval


subroutine ConvectionLocalIndivEval(var_in_,local_Conv_)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  integer::kk,jj
  real(8), dimension(1:local_length_Pres), intent(in) :: var_in_

  real(8), dimension(1:local_length_Pres+NylocPres*NzlocPres*LagOrderE2VX) :: var_collected_in_X_
  real(8), dimension(1:local_length_Pres+Block2ElemElasConv+Block3ElemElasConv) :: var_collected_in_Y_
  real(8), dimension(1:local_length_Pres+Block4ElemElasConv+Block5ElemElasConv) :: var_collected_in_Z_

  real(8), dimension(1:local_length_Pres), intent(out) :: local_Conv_

  !call ConfigurationCollectionindiv(var_in_,var_collected_in_)
  call CollectBlock67(var_in_,var_collected_in_X_,local_length_Pres,Nylocpres*Nzlocpres*LagOrderElastX1)
  call CollectBlock23(var_in_,var_collected_in_Y_,local_length_Pres,Block2ElemElasConv,Block3ElemElasConv,&
  Nx_Pres_local_block,Ny_Pres_local_block,Nz_Pres_local_block)
  call CollectBlock45(var_in_,var_collected_in_Z_,local_length_Pres,Block4ElemElasConv,Block5ElemElasConv)
  local_Conv_=0.d0
  do kk=1,local_length_Pres
    do jj=CSRPsiConvIA_X(kk),CSRPsiConvIA_X(kk+1)-1
      local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_X(jj)*var_collected_in_X_(CSRPsiConvJA_X(jj))
    end do
    do jj=CSRPsiConvIA_Y(kk),CSRPsiConvIA_Y(kk+1)-1
      local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_Y(jj)*var_collected_in_Y_(CSRPsiConvJA_Y(jj))
    end do
    do jj=CSRPsiConvIA_Z(kk),CSRPsiConvIA_Z(kk+1)-1
      local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_Z(jj)*var_collected_in_Z_(CSRPsiConvJA_Z(jj))
    end do
  enddo

  ! do kk=1,local_length_Pres
  !   do jj=CSRPsiConvIA_X_NN(kk),CSRPsiConvIA_X_NN(kk+1)-1
  !     local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_X_NN(jj)*var_collected_in_X_(CSRPsiConvJA_X_NN(jj))
  !   end do
  !   do jj=CSRPsiConvIA_Y_NN(kk),CSRPsiConvIA_Y_NN(kk+1)-1
  !     local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_Y_NN(jj)*var_collected_in_Y_(CSRPsiConvJA_Y_NN(jj))
  !   end do
  !   do jj=CSRPsiConvIA_Z_NN(kk),CSRPsiConvIA_Z_NN(kk+1)-1
  !     local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_Z_NN(jj)*var_collected_in_Z_(CSRPsiConvJA_Z_NN(jj))
  !   end do
  ! enddo

  call MakeAxisUnique(local_Conv_)
  ! local_Conv_=0.d0
end subroutine ConvectionLocalIndivEval

subroutine ConvectionLocal_conc(var_in_,local_Conv_)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  integer::kk,jj
  real(8), dimension(1:local_length_vel), intent(in) :: var_in_
  
  real(8), dimension(1:local_length_vel+Nyloc*Nzloc*LagOrderE2VX) :: var_collected_in_X_
  real(8), dimension(1:local_length_vel+Block2ElemconcConv+Block3ElemconcConv) :: var_collected_in_Y_
  real(8), dimension(1:local_length_vel+Block4ElemconcConv+Block5ElemconcConv) :: var_collected_in_Z_
  
  real(8), dimension(1:local_length_vel), intent(out) :: local_Conv_
  
  !call ConfigurationCollectionindiv(var_in_,var_collected_in_)
  call CollectBlock67(var_in_,var_collected_in_X_,local_length_vel,Nyloc*Nzloc*LagOrderElastX1)
  call CollectBlock23(var_in_,var_collected_in_Y_,local_length_vel,Block2ElemconcConv,Block3ElemconcConv,&
  Nx_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock45(var_in_,var_collected_in_Z_,local_length_vel,Block4ElemconcConv,Block5ElemconcConv)
  local_Conv_=0.d0
  do kk=1,local_length_vel
    do jj=CSRPsiConvIA_conc_X(kk),CSRPsiConvIA_conc_X(kk+1)-1
      local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_conc_X(jj)*var_collected_in_X_(CSRPsiConvJA_conc_X(jj))  
    end do 
    do jj=CSRPsiConvIA_conc_Y(kk),CSRPsiConvIA_conc_Y(kk+1)-1
      local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_conc_Y(jj)*var_collected_in_Y_(CSRPsiConvJA_conc_Y(jj))  
    end do 
    do jj=CSRPsiConvIA_conc_Z(kk),CSRPsiConvIA_conc_Z(kk+1)-1
      local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_conc_Z(jj)*var_collected_in_Z_(CSRPsiConvJA_conc_Z(jj))  
    end do 
  enddo 
  
end subroutine ConvectionLocal_conc

subroutine ConvectionLocalEvalIndivLin(var_in_,local_Conv_)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  integer::kk,jj
  real(8), dimension(1:local_length_Elast_lin), intent(in) :: var_in_

  real(8), dimension(1:local_length_Elast_lin+NylocPres*NzlocPres*LagOrderE2VX) :: var_collected_in_X_
  real(8), dimension(1:local_length_Elast_lin+Block2ElemElasConvLin+Block3ElemElasConvLin) :: var_collected_in_Y_
  real(8), dimension(1:local_length_Elast_lin+Block4ElemElasConvLin+Block5ElemElasConvLin) :: var_collected_in_Z_

  real(8), dimension(1:local_length_Elast_lin), intent(out) :: local_Conv_

  !call ConfigurationCollectionindiv(var_in_,var_collected_in_)
  call CollectBlock67(var_in_,var_collected_in_X_,local_length_Elast_lin,Nylocpres*Nzlocpres*LagOrderElastX1)
  call CollectBlock23(var_in_,var_collected_in_Y_,local_length_Elast_lin,Block2ElemElasConvLin,Block3ElemElasConvLin,&
  Nx_Elast_local_block,Ny_Elast_local_block,Nz_Elast_local_block)
  call CollectBlock45(var_in_,var_collected_in_Z_,local_length_Elast_lin,Block4ElemElasConvLin,Block5ElemElasConvLin)
  local_Conv_=0.d0
  do kk=1,local_length_Elast_lin
    do jj=CSRPsiConvIA_Linear_X(kk),CSRPsiConvIA_Linear_X(kk+1)-1
      local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_Linear_X(jj)*var_collected_in_X_(CSRPsiConvJA_Linear_X(jj))
    end do
    do jj=CSRPsiConvIA_Linear_Y(kk),CSRPsiConvIA_Linear_Y(kk+1)-1
      local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_Linear_Y(jj)*var_collected_in_Y_(CSRPsiConvJA_Linear_Y(jj))
    end do
    do jj=CSRPsiConvIA_Linear_Z(kk),CSRPsiConvIA_Linear_Z(kk+1)-1
      local_Conv_(kk)=local_Conv_(kk)+CSRPsiConvA_Linear_Z(jj)*var_collected_in_Z_(CSRPsiConvJA_Linear_Z(jj))
    end do
  enddo
  call MakeAxisUniqueLinear(local_Conv_)

end subroutine ConvectionLocalEvalIndivLin

subroutine PadValues(var_in_,var_out_pad_,NyLocPresPAD,NxLocPresPAD)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  integer::kk,jj
  integer, intent(in):: NyLocPresPAD,NxLocPresPAD
  real(8), dimension(1:NyLocPres*NzLocPres*NxLocPres), intent(in) :: var_in_
  real(8), dimension(1:NyLocPresPAD*(NzLocPres-1)*NxLocPresPAD), intent(out) :: var_out_pad_

  real(8), allocatable,dimension(:) :: var_out_pad_adjust_,var_collected_Block2_,var_collected_Block6_,var_collected_Block26_

  integer :: status(MPI_STATUS_SIZE),BlockyArraySt,BlockyArrayElem

  allocate(var_out_pad_adjust_(1:NyLocPresPAD*NzLocPres*NxLocPresPAD))
  call PadValuesPADMain(var_in_,var_out_pad_adjust_,NyLocPresPAD,NxLocPresPAD)

  if (inx.lt.NProcX) allocate(var_collected_Block6_(1:NyLocPres*NzLocPres) )
  if (iny.lt.NProcY.and.iny.gt.1) allocate(var_collected_Block2_(1:Ny2_Pres_local*NzLocPres*Nx2_Pres_local) )
  if (iny.lt.NProcY.and.iny.eq.1) allocate(var_collected_Block2_(1:Ny_Pres_local_block(1)*NzLocPres*Nx_Pres_local_block(1)) )
  if (inx.lt.NProcX.and.iny.lt.NProcY) allocate(var_collected_Block26_(1:Ny26_Pres_local*NzLocPres) )

  if (NProcX.gt.1) then
  if (Block7.ne.-10)  &
  call mpi_send (var_in_(1) ,NyLocPres*NzLocPres,MPI_DOUBLE,Block7,21,MPI_COMM_WORLD,mpierr)
  if(Block6.ne.-10)  &
  call mpi_recv (var_collected_Block6_(1),NyLocPres*NzLocPres,MPI_DOUBLE,Block6,21,MPI_COMM_WORLD,status,mpierr)
  endif
  if (NProcX.gt.1.and.NProcY.gt.1) then
    if(Block37.ne.-10)  &
    call mpi_send (var_in_(1) ,NyLocPres*NzLocPres,MPI_DOUBLE,Block37,22,MPI_COMM_WORLD,mpierr)
    if(Block26.ne.-10)  &
    call mpi_recv (var_collected_Block26_(1),Ny26_Pres_local*NzLocPres,MPI_DOUBLE,Block26,22,MPI_COMM_WORLD,status,mpierr)
  endif
  if (NProcY.gt.1)then
    if (iny.lt.NProcY.and.iny.gt.1) &
    call mpi_send(var_in_(1),local_length_Pres,MPI_DOUBLE,Block3,2071,MPI_COMM_WORLD,mpierr)
    do jj=1,NProcZ
      if (iny.eq.NProcY) &
      call mpi_send(var_in_(1),local_length_Pres,MPI_DOUBLE,BlockyArray(jj),2071,MPI_COMM_WORLD,mpierr)
    enddo
    BlockyArraySt=1
    do jj=1,NProcZ
      BlockyArrayElem=Nx_Pres_local_block(jj)*Ny_Pres_local_block(jj)*Nz_Pres_local_block(jj)
      if (iny.eq.1) &
      call mpi_recv(var_collected_Block2_(BlockyArraySt),BlockyArrayElem,MPI_DOUBLE,BlockyArray(jj),2071,&
      MPI_COMM_WORLD,status,mpierr)
      BlockyArraySt=BlockyArraySt+BlockyArrayElem
    enddo
    if (iny.lt.NProcY.and.iny.gt.1) &
    call mpi_recv(var_collected_Block2_(1),Ny2_Pres_local*NzLocPres*Nx2_Pres_local,MPI_DOUBLE,Block2,2071,&
    MPI_COMM_WORLD,status,mpierr)
  endif

  if (inx.lt.NProcX)&
   call PadValuesPAD6(var_out_pad_adjust_,var_collected_Block6_,NyLocPresPAD,NxLocPresPAD)
  if (inx.lt.NProcX.and.iny.lt.NProcY) &
  call PadValuesPAD26(var_out_pad_adjust_,var_collected_Block26_,NyLocPresPAD,NxLocPresPAD)
  if (iny.lt.NProcY.and.iny.gt.1) &
  call PadValuesPAD2(var_out_pad_adjust_,var_collected_Block2_,NyLocPresPAD,NxLocPresPAD,Ny2_Pres_local,Nx2_Pres_local)
  if (iny.lt.NProcY.and.iny.eq.1) &
  call PadValuesPAD2(var_out_pad_adjust_,var_collected_Block2_,NyLocPresPAD,&
  NxLocPresPAD,Ny_Pres_local_block(1),Nx_Pres_local_block(1))

  call PadValuesPADPeriodicity(var_out_pad_,var_out_pad_adjust_,NyLocPresPAD,NxLocPresPAD)


  if (iny.lt.NProcY) deallocate(var_collected_Block2_ )
  if (inx.lt.NProcX) deallocate(var_collected_Block6_ )
  if (inx.lt.NProcX.and.iny.lt.NProcY) deallocate(var_collected_Block26_ )


  deallocate(var_out_pad_adjust_)

end subroutine PadValues


subroutine PadValuesPADMain(var_in_,var_out_pad_adjust_,NyLocPresPAD,NxLocPresPAD)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  integer, intent(in):: NyLocPresPAD,NxLocPresPAD
  real(8), dimension(1:NyLocPres,1:NzLocPres,1:NxLocPres), intent(in) :: var_in_
  real(8), dimension(1:NyLocPresPAD,1:NzLocPres,1:NxLocPresPAD), intent(out) :: var_out_pad_adjust_
  var_out_pad_adjust_(1:NyLocPres,1:NzLocPres,1:NxLocPres)=var_in_
end subroutine PadValuesPADMain

subroutine PadValuesPAD6(var_out_pad_adjust_,var_collected_Block6_,NyLocPresPAD,NxLocPresPAD)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  integer, intent(in):: NyLocPresPAD,NxLocPresPAD
  real(8), dimension(1:NyLocPresPAD,1:NzLocPres,1:NxLocPresPAD), intent(inout) :: var_out_pad_adjust_
  real(8), dimension(1:NyLocPres,1:NzLocPres), intent(in) :: var_collected_Block6_
  var_out_pad_adjust_(1:NyLocPres,1:NzLocPres,NxLocPres+1)=var_collected_Block6_!(1:NyLocPres,1:NzLocPres)
end subroutine PadValuesPAD6

subroutine PadValuesPAD26(var_out_pad_adjust_,var_collected_Block26_,NyLocPresPAD,NxLocPresPAD)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  integer, intent(in):: NyLocPresPAD,NxLocPresPAD
  real(8), dimension(1:NyLocPresPAD,1:NzLocPres,1:NxLocPresPAD), intent(inout) :: var_out_pad_adjust_
  real(8), dimension(1:Ny26_Pres_local,1:NzLocPres), intent(in) :: var_collected_Block26_
  var_out_pad_adjust_(NyLocPres+1,1:NzLocPres,NxLocPres+1)=var_collected_Block26_(1,1:NzLocPres)
end subroutine PadValuesPAD26

subroutine PadValuesPAD2(var_out_pad_adjust_,var_collected_Block2_,NyLocPresPAD,NxLocPresPAD,Ny2_Pres_local_,Nx2_Pres_local_)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  integer, intent(in):: NyLocPresPAD,NxLocPresPAD,Ny2_Pres_local_,Nx2_Pres_local_
  real(8), dimension(1:NyLocPresPAD,1:NzLocPres,1:NxLocPresPAD), intent(inout) :: var_out_pad_adjust_
  real(8), dimension(1:Ny2_Pres_local_,1:NzLocPres,1:Nx2_Pres_local_), intent(in) :: var_collected_Block2_
  var_out_pad_adjust_(NyLocPres+1,1:NzLocPres,1:NxLocPres)=var_collected_Block2_(1,1:NzLocPres,1:Nx2_Pres_local_)
end subroutine PadValuesPAD2

subroutine PadValuesPADPeriodicity(var_out_pad_,var_out_pad_adjust_,NyLocPresPAD,NxLocPresPAD)
  use module_MPI
  use module_grid
  implicit none
  include 'mpif.h'
  integer, intent(in):: NyLocPresPAD,NxLocPresPAD
  real(8), dimension(1:NyLocPresPAD,NzLocPres-1,1:NxLocPresPAD), intent(out) :: var_out_pad_
  real(8), dimension(1:NyLocPresPAD,1:NzLocPres,1:NxLocPresPAD), intent(in) :: var_out_pad_adjust_
  var_out_pad_(1:NyLocPresPAD,1:NzLocPres-2,1:NxLocPresPAD)=var_out_pad_adjust_(1:NyLocPresPAD,2:NzLocPres-1,1:NxLocPresPAD)
  var_out_pad_(1:NyLocPresPAD,NzLocPres-1,1:NxLocPresPAD)=var_out_pad_adjust_(1:NyLocPresPAD,2,1:NxLocPresPAD)
end subroutine PadValuesPADPeriodicity

subroutine FluidVolumeIntegralIndivEval(var_in_,Fluid_vol_int_,innerR,outerR)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Pres), intent(in) :: var_in_
  real(8), intent(out) :: Fluid_vol_int_
  real(8), intent(in) :: innerR,outerR

  real(8) :: Fluid_vol_int_local_
  real(8), dimension(1:local_length_Pres+NylocPres*NzlocPres*LagOrderE2VX) :: local_E_For_Integ_
  real(8), dimension(1:Nxloc*NylocPres*NzlocPres) :: E_xhyz_
  real(8), dimension(1:Nxloc*NylocPres*NzlocPres+Block2Elemytoyh+Block3Elemytoyh) :: E_xhyz_inY_
  real(8), dimension(1:Nxloc*Nyloc*NzlocPres) :: E_xhyhz_
  real(8), dimension(1:Nxloc*Nyloc*NzlocPres+Block4Elemztozh+Block5Elemztozh) :: E_xhyhz_inZ_
  real(8), dimension(1:local_length_Vel) :: E_xhyhzh_
  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local
  real(8):: zcheck
  call CollectBlock67(var_in_,local_E_For_Integ_,local_length_Pres,Nylocpres*Nzlocpres*LagOrderE2VX)
  E_xhyz_=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel;
    zcheck=focus*dcosh(xh(i1))
    if (zcheck.gt.innerR .and. zcheck.le.outerR ) then
      i1_local=i1-min_index_Nx_vel+1
      do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
        i3_local=i3-min_index_Nz_pres+1
        do i2=min_index_Ny_pres,max_index_Ny_pres;
          i2_local=i2-min_index_Ny_pres+1
          bb=i2_local+(i3_local-1)*NylocPres+(i1_local-1)*NylocPres*NzlocPres
          do w=1,LagOrderE2VX
            bbchose=i2_local+(i3_local-1)*NylocPres+(lj_gauss_x_address(i1_local,w)-1)*NylocPres*NzlocPres
            E_xhyz_(bb)=E_xhyz_(bb)+local_E_For_Integ_(bbchose)*lj_gauss_x(i1_local,w)
          enddo
        enddo;
      enddo;
    endif
  enddo

  call CollectBlock23(E_xhyz_,E_xhyz_inY_,Nxloc*NylocPres*NzlocPres,Block2Elemytoyh,Block3Elemytoyh,&
  Nx_local_block,Ny_Pres_local_block,Nz_Pres_local_block)

  E_xhyhz_=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel;
    zcheck=focus*dcosh(xh(i1))
    if (zcheck.gt.innerR .and. zcheck.le.outerR ) then
      i1_local=i1-min_index_Nx_vel+1
      do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
        i3_local=i3-min_index_Nz_pres+1
        do i2=min_index_Ny_vel,max_index_Ny_vel;
          i2_local=i2-min_index_Ny_vel+1
          bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*NzlocPres
          do w=1,LagOrderE2VY
            E_xhyhz_(bb)=   E_xhyhz_(bb)+   E_xhyz_inY_(AddressMatylj_gauss_y(bb,w))*lj_gauss_y(i2_local,w)
          enddo
        enddo;
      enddo;
    endif
  enddo

  call CollectBlock45(E_xhyhz_,E_xhyhz_inZ_,Nxloc*Nyloc*NzlocPres,Block4Elemztozh,Block5Elemztozh)
  E_xhyhzh_=0.d0
  do i1=min_index_Nx_vel,max_index_Nx_vel
    zcheck=focus*dcosh(xh(i1))
    if (zcheck.gt.innerR .and. zcheck.le.outerR ) then
      i1_local=i1-min_index_Nx_vel+1
      do i3=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel)
        i3_local=i3-min_index_Nz_vel+1
        do i2=min_index_Ny_vel,max_index_Ny_vel;
          i2_local=i2-min_index_Ny_vel+1
          bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
          do w=1,LagOrderE2VZ
            AddressZ=lj_gauss_z_address(i3_local,w)-min_index_Nz_pres+1
            if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then
              if(AddressZ.lt.1.or.AddressZ.gt.NzlocPres) &
              STOP 'This should not have happened in FluidVolumeIntegralIndivEval'
            endif
            bbchose=i2_local+(AddressZ-1)*Nyloc+(i1_local-1)*Nyloc*NzlocPres! Box 1

            if (AddressZ.gt.NzlocPres.or. AddressZ.le.0) STOP 'Periodicity not yet thought/ implemented completely'
            if (AddressZ.gt.NzlocPres)&
            bbchose=Nxloc*Nyloc*NzlocPres+&
            i2_local+(AddressZ-NzlocPres-1)*Ny4_local+(i1_local-1)*Ny4_local*Nz4_Pres_local! Box 4
            if (AddressZ.le.0)&
            bbchose=Nxloc*Nyloc*NzlocPres+Block4Elemztozh+&
            i2_local+(AddressZ+Nz5_Pres_local-1)*Ny5_local+(i1_local-1)*Ny5_local*Nz5_Pres_local! Box 5

            E_xhyhzh_(bb)=E_xhyhzh_(bb)+E_xhyhz_inZ_(bbchose)*lj_gauss_z(i3_local,w)
          enddo
          E_xhyhzh_(bb)=E_xhyhzh_(bb)*VolumeElement(bb)
        enddo;
      enddo;
    endif
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)

  Fluid_vol_int_local_=0.d0;
  do bb=1,local_length_Vel
    Fluid_vol_int_local_=Fluid_vol_int_local_+E_xhyhzh_(bb)
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call MPI_AllReduce(Fluid_vol_int_local_,Fluid_vol_int_, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD,mpierr)


end subroutine FluidVolumeIntegralIndivEval



subroutine SurfaceIntegralIndivEval(var_in_,surf_int_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:NylocPres*NzlocPres), intent(in) :: var_in_
  real(8), intent(out) :: surf_int_

  real(8), dimension(1:NylocPres*NzlocPres&
  +Block2Elemytoyh_onlysurf+Block3Elemytoyh_onlysurf) :: &
  Collect_var_in_y_
  real(8), dimension(1:Nyloc*NzlocPres) :: Integ_y_
  real(8), dimension(1:Nyloc*Nzloc) :: Integ_z_
  integer :: bb,bbchose,i2,i3,w,AddressZ,i2_local,i3_local

  Integ_y_=0.d0;Integ_z_=0.d0
  if (inx.eq.1) then
     call CollectBlock23(var_in_,Collect_var_in_y_,NylocPres*NzlocPres,&
     Block2Elemytoyh_onlysurf,Block3Elemytoyh_onlysurf,&
     Nx_local_block*0+1,Ny_Pres_local_block,Nz_Pres_local_block)
     print*,'Collect_var_in_y_',irank,maxval(abs(Collect_var_in_y_)),minval(abs(Collect_var_in_y_))
     do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);do i2=min_index_Ny_vel,max_index_Ny_vel;
     i3_local=i3-min_index_Nz_pres+1;i2_local=i2-min_index_Ny_vel+1;bb=i2_local+(i3_local-1)*Nyloc
     do w=1,LagOrderE2VY
       Integ_y_(bb)=   Integ_y_(bb)+ Collect_var_in_y_(AddressMatylj_gauss_y_surf(bb,w))*lj_gauss_y(i2_local,w)
     enddo
     enddo; enddo;
     print*,'Integ_y_',irank,maxval(abs(Integ_y_)),minval(abs(Integ_y_))
     do i3=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel);do i2=min_index_Ny_vel,max_index_Ny_vel;
     i3_local=i3-min_index_Nz_vel+1;i2_local=i2-min_index_Ny_vel+1;bb=i2_local+(i3_local-1)*Nyloc
     do w=1,LagOrderE2VZ
      AddressZ=lj_gauss_z_address(i3_local,w)-min_index_Nz_pres+1
      bbchose=i2_local+(AddressZ-1)*Nyloc
      Integ_z_(bb)=Integ_z_(bb)+Integ_y_(bbchose)*lj_gauss_z(i3_local,w)
     enddo
     enddo;enddo;
     print*,'Integ_z_',irank,maxval(abs(Integ_z_)),minval(abs(Integ_z_))
  endif
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  ! Divide by 4 because sum of gauss weights is 2.d0
  call addSurfaceIntegrands(Nyloc*Nzloc,Integ_z_*SurfaceElementForVelocity/4.d0,surf_int_)

end subroutine SurfaceIntegralIndivEval



subroutine ParticleVolumeIntegralIndivEval(var_particle_in_,Part_vol_int_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'

  real(8), dimension(1:(Nxinternal+1)*NylocPres*NzlocPres), intent(in):: var_particle_in_
  real(8), intent(out) :: Part_vol_int_

  real(8) :: Part_vol_int_local

  real(8), dimension(1:Nxinternal*NylocPres*NzlocPres) :: E_xhyz_
  real(8), dimension(1:Nxinternal*NylocPres*NzlocPres+Block2ElemytoyhParticle+Block3ElemytoyhParticle) :: E_xhyz_inY_
  real(8), dimension(1:Nxinternal*Nyloc*NzlocPres) :: E_xhyhz_
  real(8), dimension(1:Nxinternal*Nyloc*NzlocPres+Block4ElemztozhParticle+Block5ElemztozhParticle) :: E_xhyhz_inZ_
  real(8), dimension(1:Nxinternal*Nyloc*Nzloc) :: E_xhyhzh_
  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i2_local,i3_local
  Part_vol_int_local=0.d0;
  if (inx.eq.1) then
    E_xhyz_=0.d0;
    do i1=1,Nxinternal;
      do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
        i3_local=i3-min_index_Nz_pres+1
        do i2=min_index_Ny_pres,max_index_Ny_pres;
          i2_local=i2-min_index_Ny_pres+1
          bb=i2_local+(i3_local-1)*NylocPres+(i1-1)*NylocPres*NzlocPres
          do w=1,LagOrderE2VX
            bbchose=i2_local+(i3_local-1)*NylocPres+(lj_gauss_x_part_address(i1,w)-1)*NylocPres*NzlocPres
            E_xhyz_(bb)=E_xhyz_(bb)+var_particle_in_(bbchose)*lj_gauss_x_part(i1,w)
          enddo
        enddo;
      enddo;
    enddo
  !endif

  call CollectBlock23(E_xhyz_,E_xhyz_inY_,Nxinternal*NylocPres*NzlocPres,Block2ElemytoyhParticle,Block3ElemytoyhParticle,&
  Nx_local_blockParticle,Ny_Pres_local_block,Nz_Pres_local_block)
  E_xhyhz_=0.d0;
  !if (inx.eq.1) then
    do i1=1,Nxinternal;
      do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
        i3_local=i3-min_index_Nz_pres+1
        do i2=min_index_Ny_vel,max_index_Ny_vel;
          i2_local=i2-min_index_Ny_vel+1
          bb=i2_local+(i3_local-1)*Nyloc+(i1-1)*Nyloc*NzlocPres
          do w=1,LagOrderE2VY
            E_xhyhz_(bb)=   E_xhyhz_(bb)+   E_xhyz_inY_(AddressMatylj_gauss_yParticle(bb,w))*lj_gauss_y(i2_local,w)
          enddo
        enddo;
      enddo;
    enddo
  !endif
  call CollectBlock45(E_xhyhz_,E_xhyhz_inZ_,Nxinternal*Nyloc*NzlocPres,Block4ElemztozhParticle,Block5ElemztozhParticle)
  E_xhyhzh_=0.d0
  !if (inx.eq.1) then
    do i1=1,Nxinternal;
      do i3=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel)
        i3_local=i3-min_index_Nz_vel+1
        do i2=min_index_Ny_vel,max_index_Ny_vel;
          i2_local=i2-min_index_Ny_vel+1
          bb=i2_local+(i3_local-1)*Nyloc+(i1-1)*Nyloc*Nzloc
          do w=1,LagOrderE2VZ
            AddressZ=lj_gauss_z_address(i3_local,w)-min_index_Nz_pres+1
            if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then
              if(AddressZ.lt.1.or.AddressZ.gt.NzlocPres) &
              STOP 'This should not have happened in ParticleVolumeIntegralIndivEval'
            endif
            bbchose=i2_local+(AddressZ-1)*Nyloc+(i1-1)*Nyloc*NzlocPres! Box 1

            if (AddressZ.gt.NzlocPres.or. AddressZ.le.0) STOP 'Periodicity not yet thought/ implemented completely'
            if (AddressZ.gt.NzlocPres)&
            bbchose=Nxinternal*Nyloc*NzlocPres+&
            i2_local+(AddressZ-NzlocPres-1)*Ny4_local+(i1-1)*Ny4_local*Nz4_Pres_local! Box 4
            if (AddressZ.le.0)&
            bbchose=Nxinternal*Nyloc*NzlocPres+Block4Elemztozh+&
            i2_local+(AddressZ+Nz5_Pres_local-1)*Ny5_local+(i1-1)*Ny5_local*Nz5_Pres_local! Box 5

            E_xhyhzh_(bb)=E_xhyhzh_(bb)+E_xhyhz_inZ_(bbchose)*lj_gauss_z(i3_local,w)
          enddo
          E_xhyhzh_(bb)=E_xhyhzh_(bb)*VolumeElementInternal(bb)
        enddo;
      enddo;
    enddo


    do bb=1,Nxinternal*Nyloc*Nzloc
      Part_vol_int_local=Part_vol_int_local+E_xhyhzh_(bb)
    enddo
  endif

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call MPI_AllReduce(Part_vol_int_local,Part_vol_int_, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD,mpierr)

end subroutine ParticleVolumeIntegralIndivEval

subroutine FromVel2Pres(vel_x_in_,vel_y_in_,vel_z_in_,&
  u_xyz_,v_xyz_,w_xyz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_,vel_y_in_,vel_z_in_
  real(8), dimension(1:local_length_Pres), intent(out)  :: u_xyz_,v_xyz_,w_xyz_

  real(8), dimension(1:local_length_Vel+Nyloc*Nzloc*LagOrderv2PX)::&
  local_U_For_Div_inX_,local_V_For_Div_inX_,local_W_For_Div_inX_
  real(8), dimension(1:NxlocPres*Nyloc*Nzloc) :: u_xyhzh_,v_xyhzh_,w_xyhzh_
  real(8), dimension(1:NxlocPres*Nyloc*Nzloc+Block2Elemyhtoy+Block3Elemyhtoy)::&
  u_xyhzh_inY_,v_xyhzh_inY_,w_xyhzh_inY_
  real(8), dimension(1:NxlocPres*NylocPres*Nzloc) :: u_xyzh_,v_xyzh_,w_xyzh_
  real(8), dimension(1:NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+Block5Elemzhtoz) :: &
  u_xyzh_inZ_,v_xyzh_inZ_,w_xyzh_inZ_

  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local

  call CollectBlock67(vel_x_in_,local_U_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  call CollectBlock67(vel_y_in_,local_V_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  call CollectBlock67(vel_z_in_,local_W_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  u_xyhzh_=0.d0;v_xyhzh_=0.d0;w_xyhzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
        do w=1,LagOrderv2PX
          bbchose=i2_local+(i3_local-1)*Nyloc+(addxhtox(i1_local,w)-1)*Nyloc*Nzloc
          u_xyhzh_(bb)=   u_xyhzh_(bb)+local_U_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
          v_xyhzh_(bb)=   v_xyhzh_(bb)+local_V_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
          w_xyhzh_(bb)=   w_xyhzh_(bb)+local_W_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
        enddo
      enddo;
    enddo;
  enddo
  call CollectBlock23(u_xyhzh_,u_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(v_xyhzh_,v_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  call CollectBlock23(w_xyhzh_,w_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)

  u_xyzh_=0.d0;v_xyzh_=0.d0;w_xyzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*Nzloc
        do w=1,LagOrderv2PY
          u_xyzh_(bb)=u_xyzh_(bb)+u_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          v_xyzh_(bb)=v_xyzh_(bb)+v_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
          w_xyzh_(bb)=w_xyzh_(bb)+w_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
        enddo
      enddo;
    enddo;
  enddo
  call CollectBlock45(u_xyzh_   ,u_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(v_xyzh_   ,v_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  call CollectBlock45(w_xyzh_   ,w_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  u_xyz_   =0.d0;   v_xyz_=0.d0;   w_xyz_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*NzlocPres
        do w=1,LagOrderv2PZ
          AddressZ=addzhtoz(i3_local,w)-min_index_Nz_vel+1
          if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then
            if(AddressZ.lt.1.or.AddressZ.gt.Nzloc) &
            STOP 'This should not have happened in FromVel2Pres'
          endif
          bbchose=i2_local+(AddressZ-1)*NylocPres+(i1_local-1)*NylocPres*Nzloc! Box 1
          if (AddressZ.gt.Nzloc)&
          bbchose=NxlocPres*NylocPres*Nzloc+&
          i2_local+(AddressZ-Nzloc-1)*Ny4_Pres_local+(i1_local-1)*Ny4_Pres_local*Nz4_local! Box 4
          if (AddressZ.le.0)&
          bbchose=NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+&
          i2_local+(AddressZ+Nz5_local-1)*Ny5_Pres_local+(i1_local-1)*Ny5_Pres_local*Nz5_local! Box 5

            u_xyz_(bb)=u_xyz_(bb)+u_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
            v_xyz_(bb)=v_xyz_(bb)+v_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
            w_xyz_(bb)=w_xyz_(bb)+w_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine FromVel2Pres


subroutine FluidVolumeIntegral_Fix_xi1_xi2(var_in_,Fluid_vol_int_,xi1_in,xi1_out,xi2_in,xi2_out)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Pres), intent(in) :: var_in_
  real(8), intent(out) :: Fluid_vol_int_
  integer, intent(in) :: xi1_in,xi1_out,xi2_in,xi2_out

  real(8) :: Fluid_vol_int_local_
  real(8), dimension(1:local_length_Pres+NylocPres*NzlocPres*LagOrderE2VX) :: local_E_For_Integ_
  real(8), dimension(1:Nxloc*NylocPres*NzlocPres) :: E_xhyz_
  real(8), dimension(1:Nxloc*NylocPres*NzlocPres+Block2Elemytoyh+Block3Elemytoyh) :: E_xhyz_inY_
  real(8), dimension(1:Nxloc*Nyloc*NzlocPres) :: E_xhyhz_
  real(8), dimension(1:Nxloc*Nyloc*NzlocPres+Block4Elemztozh+Block5Elemztozh) :: E_xhyhz_inZ_
  real(8), dimension(1:local_length_Vel) :: E_xhyhzh_
  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local
  call CollectBlock67(var_in_,local_E_For_Integ_,local_length_Pres,Nylocpres*Nzlocpres*LagOrderE2VX)
  E_xhyz_=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel;
    i1_local=i1-min_index_Nx_vel+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*NylocPres+(i1_local-1)*NylocPres*NzlocPres
        do w=1,LagOrderE2VX
          bbchose=i2_local+(i3_local-1)*NylocPres+(lj_gauss_x_address(i1_local,w)-1)*NylocPres*NzlocPres
          E_xhyz_(bb)=E_xhyz_(bb)+local_E_For_Integ_(bbchose)*lj_gauss_x(i1_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock23(E_xhyz_,E_xhyz_inY_,Nxloc*NylocPres*NzlocPres,Block2Elemytoyh,Block3Elemytoyh,&
  Nx_local_block,Ny_Pres_local_block,Nz_Pres_local_block)

  E_xhyhz_=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel;
    i1_local=i1-min_index_Nx_vel+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*NzlocPres
        do w=1,LagOrderE2VY
          E_xhyhz_(bb)=   E_xhyhz_(bb)+   E_xhyz_inY_(AddressMatylj_gauss_y(bb,w))*lj_gauss_y(i2_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock45(E_xhyhz_,E_xhyhz_inZ_,Nxloc*Nyloc*NzlocPres,Block4Elemztozh,Block5Elemztozh)
  E_xhyhzh_=0.d0
  do i1=min_index_Nx_vel,max_index_Nx_vel
    if (i1.gt.xi1_in .and. i1.le.xi1_out ) then
      i1_local=i1-min_index_Nx_vel+1
      do i3=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel)
        i3_local=i3-min_index_Nz_vel+1
        do i2=min_index_Ny_vel,max_index_Ny_vel;
          if (i2.gt.xi2_in .and. i2.le.xi2_out ) then
            i2_local=i2-min_index_Ny_vel+1
            bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
            do w=1,LagOrderE2VZ
              AddressZ=lj_gauss_z_address(i3_local,w)-min_index_Nz_pres+1
              if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then
                if(AddressZ.lt.1.or.AddressZ.gt.NzlocPres) &
                STOP 'This should not have happened in FluidVolumeIntegral_Fix_xi1_xi2'
              endif
              bbchose=i2_local+(AddressZ-1)*Nyloc+(i1_local-1)*Nyloc*NzlocPres! Box 1
              if (AddressZ.gt.NzlocPres.or. AddressZ.le.0) STOP 'Periodicity not yet thought/ implemented completely'
              if (AddressZ.gt.NzlocPres)&
              bbchose=Nxloc*Nyloc*NzlocPres+&
              i2_local+(AddressZ-NzlocPres-1)*Ny4_local+(i1_local-1)*Ny4_local*Nz4_Pres_local! Box 4
              if (AddressZ.le.0)&
              bbchose=Nxloc*Nyloc*NzlocPres+Block4Elemztozh+&
              i2_local+(AddressZ+Nz5_Pres_local-1)*Ny5_local+(i1_local-1)*Ny5_local*Nz5_Pres_local! Box 5

              E_xhyhzh_(bb)=E_xhyhzh_(bb)+E_xhyhz_inZ_(bbchose)*lj_gauss_z(i3_local,w)
            enddo
            E_xhyhzh_(bb)=E_xhyhzh_(bb)*VolumeElement(bb)
          endif
        enddo;
      enddo;
    endif
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)

  Fluid_vol_int_local_=0.d0;
  do bb=1,local_length_Vel
    Fluid_vol_int_local_=Fluid_vol_int_local_+E_xhyhzh_(bb)
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  call MPI_AllReduce(Fluid_vol_int_local_,Fluid_vol_int_, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD,mpierr)


end subroutine FluidVolumeIntegral_Fix_xi1_xi2

subroutine Polyconpres(vel_x_in_,u_xyz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel), intent(in) :: vel_x_in_
  real(8), dimension(1:local_length_Pres), intent(out)  :: u_xyz_
  
  real(8), dimension(1:local_length_Vel+Nyloc*Nzloc*LagOrderv2PX)::local_U_For_Div_inX_
  real(8), dimension(1:NxlocPres*Nyloc*Nzloc) :: u_xyhzh_
  
  real(8), dimension(1:NxlocPres*Nyloc*Nzloc+Block2Elemyhtoy+Block3Elemyhtoy)::u_xyhzh_inY_
  real(8), dimension(1:NxlocPres*NylocPres*Nzloc) :: u_xyzh_
  
  real(8), dimension(1:NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+Block5Elemzhtoz) :: u_xyzh_inZ_
  
  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local
  
  ! Step 1 : get the data from other PUs
  call CollectBlock67(vel_x_in_,local_U_For_Div_inX_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  u_xyhzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel; 
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
        do w=1,LagOrderv2PX
          bbchose=i2_local+(i3_local-1)*Nyloc+(addxhtox(i1_local,w)-1)*Nyloc*Nzloc
          u_xyhzh_(bb)=   u_xyhzh_(bb)+local_U_For_Div_inX_(bbchose)*   lagxhtox(i1_local,w)
        enddo
      enddo;
    enddo;
  enddo
  
  call CollectBlock23(u_xyhzh_,u_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)
  
  u_xyzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_pres,max_index_Ny_pres; 
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*Nzloc
        do w=1,LagOrderv2PY
          u_xyzh_(bb)=u_xyzh_(bb)+u_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
        enddo
      enddo;
    enddo;
  enddo
  
  call CollectBlock45(u_xyzh_   ,u_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)
  
  u_xyz_   =0.d0;
  
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres; 
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*NzlocPres
        do w=1,LagOrderv2PZ
          AddressZ=addzhtoz(i3_local,w)-min_index_Nz_vel+1
          if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then 
            if(AddressZ.lt.1.or.AddressZ.gt.Nzloc) &
            STOP 'This should not have happened in VelGradwithelasticcoordLocalIndivEval'
          endif
          bbchose=i2_local+(AddressZ-1)*NylocPres+(i1_local-1)*NylocPres*Nzloc! Box 1
          if (AddressZ.gt.Nzloc)&
          bbchose=NxlocPres*NylocPres*Nzloc+&
          i2_local+(AddressZ-Nzloc-1)*Ny4_Pres_local+(i1_local-1)*Ny4_Pres_local*Nz4_local! Box 4
          if (AddressZ.le.0)&
          bbchose=NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+&
          i2_local+(AddressZ+Nz5_local-1)*Ny5_Pres_local+(i1_local-1)*Ny5_Pres_local*Nz5_local! Box 5

          u_xyz_(bb)=u_xyz_(bb)+u_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)

        enddo
      enddo;
    enddo;
  enddo
  
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine Polyconpres

subroutine Interpolatevel2pres(vel_x_in_,u_xyz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel ), intent(in ) :: vel_x_in_
  real(8), dimension(1:local_length_Pres), intent(out)  :: u_xyz_

  real(8), dimension(1:local_length_Vel+Nyloc*Nzloc*LagOrderv2PX)::&
  local_variable_for_interp_
  real(8), dimension(1:NxlocPres*Nyloc*Nzloc) ::u_xyhzh_
  real(8), dimension(1:NxlocPres*Nyloc*Nzloc+Block2Elemyhtoy+Block3Elemyhtoy)::  u_xyhzh_inY_
  real(8), dimension(1:NxlocPres*NylocPres*Nzloc) :: u_xyzh_

  real(8), dimension(1:NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+Block5Elemzhtoz) :: &
  u_xyzh_inZ_,v_xyzh_inZ_,w_xyzh_inZ_

  integer :: bb,bbchose,i1,i2,i3,w,AddressZ,i1_local,i2_local,i3_local

  call CollectBlock67(vel_x_in_,local_variable_for_interp_,local_length_Vel,Nyloc*Nzloc*LagOrderv2PX)
  u_xyhzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Nyloc+(i1_local-1)*Nyloc*Nzloc
        do w=1,LagOrderv2PX
          bbchose=i2_local+(i3_local-1)*Nyloc+(addxhtox(i1_local,w)-1)*Nyloc*Nzloc
          u_xyhzh_(bb)=   u_xyhzh_(bb)+local_variable_for_interp_(bbchose)*   lagxhtox(i1_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock23(u_xyhzh_,u_xyhzh_inY_,NxlocPres*Nyloc*Nzloc,Block2Elemyhtoy,Block3Elemyhtoy,&
  Nx_Pres_local_block,Ny_local_block,Nz_local_block)

  u_xyzh_=0.d0;
  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*Nzloc
        do w=1,LagOrderv2PY
          u_xyzh_(bb)=u_xyzh_(bb)+u_xyhzh_inY_(AddressMatyVel2Pres(bb,w))*lagyhtoy(i2_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call CollectBlock45(u_xyzh_   ,u_xyzh_inZ_   ,NxlocPres*NylocPres*Nzloc,Block4Elemzhtoz,Block5Elemzhtoz)

  u_xyz_=0.d0;

  do i1=min_index_Nx_pres,max_index_Nx_pres;
    i1_local=i1-min_index_Nx_pres+1
    do i3=max(2,min_index_Nz_pres),min(max_index_Nz_pres,Nz);
      i3_local=i3-min_index_Nz_pres+1
      do i2=min_index_Ny_pres,max_index_Ny_pres;
        i2_local=i2-min_index_Ny_pres+1
        bb=i2_local+(i3_local-1)*Nylocpres+(i1_local-1)*NylocPres*NzlocPres
        do w=1,LagOrderv2PZ
          AddressZ=addzhtoz(i3_local,w)-min_index_Nz_vel+1
          if(min_index_Ny_vel.eq.1.or.max_index_Ny_vel.eq.Ny)then
            if(AddressZ.lt.1.or.AddressZ.gt.Nzloc) &
            STOP 'This should not have happened in Interpolatevel2pres'
          endif
          bbchose=i2_local+(AddressZ-1)*NylocPres+(i1_local-1)*NylocPres*Nzloc! Box 1
          if (AddressZ.gt.Nzloc)&
          bbchose=NxlocPres*NylocPres*Nzloc+&
          i2_local+(AddressZ-Nzloc-1)*Ny4_Pres_local+(i1_local-1)*Ny4_Pres_local*Nz4_local! Box 4
          if (AddressZ.le.0)&
          bbchose=NxlocPres*NylocPres*Nzloc+Block4Elemzhtoz+&
          i2_local+(AddressZ+Nz5_local-1)*Ny5_Pres_local+(i1_local-1)*Ny5_Pres_local*Nz5_local! Box 5
          u_xyz_(bb)=u_xyz_(bb)+u_xyzh_inZ_(bbchose)*lagzhtoz(i3_local,w)
        enddo
      enddo;
    enddo;
  enddo

  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
end subroutine Interpolatevel2pres
