subroutine ProcessorTopology
  ! We have to define the topology of processor in-house i.e. we cannot use MPI_Cart facility
  ! We have a cartesian type topology in 3 Dimensions in the central part i.e. avoiding the singular axes
  ! However, we do not split the region near both singular axes in z to allow for 'other side of' axes treatment
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: jj,kk
  ! Block 1 is not explicitly defined: It is the main sub-domain of the current PU
  ! Block 2 and 3 are the next and previous in y
  ! Block 4 and 5 are the next and previous in z
  ! Block 6 and 7 are the next and previous in x
  iny=-11
  inz=-10
  inx=-10
  Block2=-10
  Block3=-10
  Block4=-10
  Block5=-10
  Block6=-10
  Block7=-10
  Block26=-10
  Block37=-10
  NProcCentral=NprocX*(max(2,NprocY)-2)*NProcZ
  allocate(BlockyArray(1:NProcZ))
  allocate(ProcFarAry(1:NProcY))
  ProcFarAry=0
  if (NProcY.gt.2)then
    if (IRANK+1.le.NProcCentral) then ! Central sub-domains that do not include the singular axis
      iny=mod(IRANK,(NprocY-2))+1
      inz=mod((IRANK+1-iny)/(NprocY-2),NprocZ)+1
      inx=((IRANK+1-iny)/(NprocY-2)+1-inZ)/NprocZ+1
      if (iny.gt.1.and.iny.lt.NprocY-2)then
        Block2=iny+1+(inz-1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1! Next in Y
        Block3=iny-1+(inz-1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1 ! Prev in Y
      if (inx.lt.NProcX)  Block26=iny+1+(inz-1)*(NProcY-2)+(inx-1+1)*(NProcY-2)*NProcZ-1
      if (inx.gt.1)       Block37=iny-1+(inz-1)*(NProcY-2)+(inx-1-1)*(NProcY-2)*NProcZ-1
      endif
      if (iny.eq.1.and.iny.ne.NprocY-2) Block2=iny+1+(inz-1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1 ! Next in Y
      if (iny.eq.1) Block3=NProcCentral+inx-1 ! Prev in Y, domain at sing axis 0
      if (iny.eq.NprocY-2) Block2=NPROC-NprocX+inx-1 ! Next in Y, domain at sing axis pi
      if (iny.ne.1.and.iny.eq.NprocY-2) Block3=iny-1+(inz-1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1 ! Prev in Y

      if (inz.lt.NProcZ) Block4=iny+(inz-1+1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1 ! Next in Z
      if (inz.eq.NProcZ) Block4=iny+(1-1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1 ! Next in Z
      if (inz.gt.1) Block5=iny+(inz-1-1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1 ! Prev in Z
      if (inz.eq.1) Block5=iny+(NProcZ-1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1 ! Prev in Z

      if (inx.lt.NProcX) Block6=iny+(inz-1)*(NProcY-2)+(inx-1+1)*(NProcY-2)*NProcZ-1 ! Next in X
      if (inx.gt.1) Block7=iny+(inz-1)*(NProcY-2)+(inx-1-1)*(NProcY-2)*NProcZ-1 ! Prev in X

      if (inx.lt.NProcX.and.iny.eq.1.and.iny.ne.NprocY-2) Block26= iny+1+(inz-1)*(NProcY-2)+(inx-1+1)*(NProcY-2)*NProcZ-1
      if (inx.lt.NProcX.and.iny.eq.NprocY-2) Block26= NPROC-NprocX+inx-1+1

      if (inx.gt.1.and.iny.eq.1) Block37= NProcCentral+inx-1-1
      if (inx.gt.1.and.iny.ne.1.and.iny.eq.NprocY-2) Block37= iny-1+(inz-1)*(NProcY-2)+(inx-1-1)*(NProcY-2)*NProcZ-1

      iny=iny+1
    else
      inz=1
      if (IRANK+1.gt.NProcCentral.and.IRANK+1.le.NPROC-NprocX) then ! At xi2=0 axis
        inx=IRANK+1-NProcCentral
        iny=1
        if (inx.lt.NProcX) Block26= 1+(inx-1+1)*(NProcY-2)-1
        do jj=1,NprocZ
          BlockyArray(jj)=1+(jj-1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1! Next in y
        end do
      elseif (IRANK+1 .gt. NPROC-NprocX)  then ! At xi2=pi axis
        inx=IRANK+1-(NPROC-NprocX)
        iny=NProcY
        if (inx.gt.1) Block37= (NprocY-2)+(inx-1-1)*(NProcY-2)-1
        do jj=1,NprocZ
          BlockyArray(jj)=(NprocY-2)+(jj-1)*(NProcY-2)+(inx-1)*(NProcY-2)*NProcZ-1! Prev in y
        end do
      endif
      if (inx.lt.NProcX) Block6=IRANK+1 ! Next in x
      if (inx.gt.1) Block7=IRANK-1 ! Prev in x
    endif
  endif

  if (NProcY.le.2)then
    inz=1
    inx=mod(IRANK,NProcX)+1
    if (inx.lt.NProcX) Block6=IRANK+1 ! Next in x
    if (inx.gt.1)      Block7=IRANK-1 ! Prev in x
    iny=1
    if (NProcY.eq.2) then
      if (IRANK+1.gt.NProcX) iny=NProcY
      if (IRANK+1.le.NProcX) BlockyArray=IRANK+NProcX
      if (IRANK+1.gt.NProcX) BlockyArray=IRANK-NProcX
      if (IRANK+1.le.NProcX) Block2=IRANK+NProcX
      if (IRANK+1.gt.NProcX) Block3=IRANK-NProcX

      if (inx.lt.NProcX.and.IRANK+1.le.NProcX) Block26= IRANK+1+NProcX
      if (inx.gt.1.and.IRANK+1.gt.NProcX) Block37= IRANK-NProcX-1

    endif
  endif
  ProcFarAry(NprocY)=NPROC-1
    if (NProcY.gt.1) ProcFarAry(1)=NPROC-NprocX-1
    do kk=1,NprocY-2
      ProcFarAry(kk+1)=kk-1+(NprocX-1)*(NProcY-2)
    enddo
  ! ------------END: SET THE TOPOLOGY OF DOMAIN W.R.T. RANKS OF PROCESSOR ------------

end subroutine ProcessorTopology

subroutine DimensionLengthsStartEnd
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer:: status(MPI_STATUS_SIZE)
  integer:: minXorder,minYorder,minZorder
  ! ------------ START: SET THE Length of different dimensions in each PROCESSOR ------------
  Nxloc=Nx/NprocX
  min_index_Nx_vel=Nxloc*(inx-1)+1;
  max_index_Nx_vel=Nxloc*inx;
  if (inx.eq.NprocX) max_index_Nx_vel=Nx

  EndYpoints=Ny/(2+NProcZ*(NProcY-2)) ! For Load Balancing

  minYorder=maxval((/LagOrderLapY+1,LagOrderv2PY,LagOrderP2VY,LagOrderE2VY,LagOrderElastY1/))
  minZorder=maxval((/LagOrderLapZ+1,LagOrderv2PZ,LagOrderP2VZ,LagOrderE2VZ,LagOrderElastZ1/))
  minXorder=maxval((/LagOrderLapX+1,LagOrderv2PX,LagOrderP2VX,LagOrderE2VX,LagOrderElastX1/))

  if (NProcY.gt.2.and.EndYpoints.lt.minYorder.and.EndYpoints.ge.minYorder-2) then
    print*,'Load Balancing slightly compromised by increasing EndYpoints from', EndYpoints, 'to', minYorder,&
    'to fit the stencil in one PU'
    EndYpoints=minYorder
  endif
  ! Central sub-domains that do not include the singular axis
  if (IRANK+1.le.NProcCentral.and.NProcY.gt.2) then
    Nyloc=(Ny-2*EndYpoints)/(NprocY-2)
    min_index_Ny_vel=EndYpoints+Nyloc*(iny-2)+1;
    max_index_Ny_vel=EndYpoints+Nyloc*(iny-1);
    if (iny.eq.NprocY-1) max_index_Ny_vel=(Ny-EndYpoints)
    Nzloc=Nz/NprocZ
    min_index_Nz_vel=Nzloc*(inz-1)+1;
    max_index_Nz_vel=Nzloc*inz;
    if (inz.eq.NprocZ) max_index_Nz_vel=Nz
  endif

  if (iny.eq.1) then
    min_index_Ny_vel=1
    max_index_Ny_vel=EndYpoints
    min_index_Nz_vel=1;max_index_Nz_vel=Nz;inz=1
  elseif(iny.eq.NProcY) then
    if (NProcY.eq.2) EndYpoints=Ny-EndYpoints
    min_index_Ny_vel=Ny-EndYpoints+1
    max_index_Ny_vel=Ny
    min_index_Nz_vel=1;max_index_Nz_vel=Nz;inz=1
  endif

  Nxloc=max_index_Nx_vel-min_index_Nx_vel+1
  Nyloc=max_index_Ny_vel-min_index_Ny_vel+1
  Nzloc=max_index_Nz_vel-min_index_Nz_vel+1

  if (Nxloc.lt.minXorder) STOP 'Too few points in X for higher order schemes'
  if (Nyloc.lt.minYorder) STOP 'Too few points in Y for higher order schemes'
  if (Nzloc.lt.minZorder) STOP 'Too few points in Z for higher order schemes'

  max_index_Nx_pres=max_index_Nx_vel+1
  min_index_Nx_pres=min_index_Nx_vel+1
  if (inx.eq.1) min_index_Nx_pres=1

  max_index_Ny_pres=max_index_Ny_vel+1
  min_index_Ny_pres=min_index_Ny_vel+1
  if (iny.eq.1) min_index_Ny_pres=1

  max_index_Nz_pres=max_index_Nz_vel+1
  min_index_Nz_pres=min_index_Nz_vel+1
  if (inz.eq.1) min_index_Nz_pres=1

  NxlocPres=max_index_Nx_pres-min_index_Nx_pres+1
  NylocPres=max_index_Ny_pres-min_index_Ny_pres+1
  NzlocPres=max_index_Nz_pres-min_index_Nz_pres+1

  local_length_Vel=Nxloc*Nyloc*Nzloc
  local_length_Pres=NxlocPres*NylocPres*NzlocPres

  if (IRANK.eq.0) Nxinternal=max(min(max_index_Nx_pres,Nxinternalmax),Nxinternalmin)
  if (IRANK.eq.0) Nxinternal=Nxinternalmin
  call MPI_Bcast(Nxinternal, 1, MPI_INT, 0, MPI_COMM_WORLD,mpierr);
  min_index_Nx_elast=min_index_Nx_pres+Nxinternal
  max_index_Nx_elast=max_index_Nx_pres+Nxinternal
  local_length_Elast_lin_internal=0
  if (inx.eq.1) then
    min_index_Nx_elast=1
    local_length_Elast_lin_internal=Nxinternal*NyLocPres*NzLocPres
  endif
  NxLocElast=max_index_Nx_elast-min_index_Nx_elast+1
  local_length_Elast_lin=NxLocElast*NyLocPres*NzLocPres

  ! ------------ END: SET THE Length of different dimensions in each PROCESSOR ------------

  ! ------------ START: Communicate neighboring element size ------------
  allocate(min_index_Ny_vel_block(1:NprocZ),min_index_Nz_vel_block(1:NprocZ),min_index_Nx_vel_block(1:NprocZ))
  allocate(max_index_Ny_vel_block(1:NprocZ),max_index_Nz_vel_block(1:NprocZ),max_index_Nx_vel_block(1:NprocZ))
  allocate(Ny_local_block(1:NprocZ),Nz_local_block(1:NprocZ),Nx_local_block(1:NprocZ))
  allocate(Nx_local_blockParticle(1:NprocZ))
  Nx_local_blockParticle=NxInternal
  allocate(Nz_others_vel(1:NprocZ),Nz_others_Pres(1:NprocZ),Nz_others_Elast(1:NprocZ))
  allocate(Ny_others_vel(1:NprocY),Ny_others_Pres(1:NprocY),Ny_others_Elast(1:NprocY))
  call CommunicateDimensions(&
  Nyloc,Nzloc,Nxloc,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel,&
  Ny2_local,Nz2_local,Nx2_local,&
  Ny3_local,Nz3_local,Nx3_local,&
  Ny4_local,Nz4_local,Nx4_local,&
  Ny5_local,Nz5_local,Nx5_local,&
  Ny6_local,Nz6_local,Nx6_local,&
  Ny7_local,Nz7_local,Nx7_local,&
  min_index_Nx2_vel,max_index_Nx2_vel,min_index_Ny2_vel,max_index_Ny2_vel,min_index_Nz2_vel,max_index_Nz2_vel,&
  min_index_Nx3_vel,max_index_Nx3_vel,min_index_Ny3_vel,max_index_Ny3_vel,min_index_Nz3_vel,max_index_Nz3_vel,&
  Ny_local_block,Nz_local_block,Nx_local_block,&
  min_index_Ny_vel_block,min_index_Nz_vel_block,min_index_Nx_vel_block,&
  max_index_Ny_vel_block,max_index_Nz_vel_block,max_index_Nx_vel_block,&
  Ny_others_vel,Nz_others_vel,10000)

  allocate(min_index_Ny_Pres_block(1:NprocZ),min_index_Nz_Pres_block(1:NprocZ),min_index_Nx_Pres_block(1:NprocZ))
  allocate(max_index_Ny_Pres_block(1:NprocZ),max_index_Nz_Pres_block(1:NprocZ),max_index_Nx_Pres_block(1:NprocZ))
  allocate(Ny_Pres_local_block(1:NprocZ),Nz_Pres_local_block(1:NprocZ),Nx_Pres_local_block(1:NprocZ))

  allocate(min_index_Ny_Elast_block(1:NprocZ),min_index_Nz_Elast_block(1:NprocZ),min_index_Nx_Elast_block(1:NprocZ))
  allocate(max_index_Ny_Elast_block(1:NprocZ),max_index_Nz_Elast_block(1:NprocZ),max_index_Nx_Elast_block(1:NprocZ))
  allocate(Ny_Elast_local_block(1:NprocZ),Nz_Elast_local_block(1:NprocZ),Nx_Elast_local_block(1:NprocZ))

  call CommunicateDimensions(&
  NylocPres,NzlocPres,NxLocElast,&
  min_index_Nx_elast,max_index_Nx_elast,min_index_Ny_Pres,max_index_Ny_Pres,min_index_Nz_Pres,max_index_Nz_Pres,&
  Ny2_Elast_local,Nz2_Elast_local,Nx2_Elast_local,&
  Ny3_Elast_local,Nz3_Elast_local,Nx3_Elast_local,&
  Ny4_Elast_local,Nz4_Elast_local,Nx4_Elast_local,&
  Ny5_Elast_local,Nz5_Elast_local,Nx5_Elast_local,&
  Ny6_Elast_local,Nz6_Elast_local,Nx6_Elast_local,&
  Ny7_Elast_local,Nz7_Elast_local,Nx7_Elast_local,&
  min_index_Nx2_Elast,max_index_Nx2_Elast,min_index_Ny2_Elast,max_index_Ny2_Elast,min_index_Nz2_Elast,max_index_Nz2_Elast,&
  min_index_Nx3_Elast,max_index_Nx3_Elast,min_index_Ny3_Elast,max_index_Ny3_Elast,min_index_Nz3_Elast,max_index_Nz3_Elast,&
  Ny_Elast_local_block,Nz_Elast_local_block,Nx_Elast_local_block,&
  min_index_Ny_Elast_block,min_index_Nz_Elast_block,min_index_Nx_Elast_block,&
  max_index_Ny_Elast_block,max_index_Nz_Elast_block,max_index_Nx_Elast_block,&
  Ny_others_Elast,Nz_others_Elast,20000)


  call CommunicateDimensions(&
  NylocPres,NzlocPres,NxlocPres,&
  min_index_Nx_Pres,max_index_Nx_Pres,min_index_Ny_Pres,max_index_Ny_Pres,min_index_Nz_Pres,max_index_Nz_Pres,&
  Ny2_Pres_local,Nz2_Pres_local,Nx2_Pres_local,&
  Ny3_Pres_local,Nz3_Pres_local,Nx3_Pres_local,&
  Ny4_Pres_local,Nz4_Pres_local,Nx4_Pres_local,&
  Ny5_Pres_local,Nz5_Pres_local,Nx5_Pres_local,&
  Ny6_Pres_local,Nz6_Pres_local,Nx6_Pres_local,&
  Ny7_Pres_local,Nz7_Pres_local,Nx7_Pres_local,&
  min_index_Nx2_Pres,max_index_Nx2_Pres,min_index_Ny2_Pres,max_index_Ny2_Pres,min_index_Nz2_Pres,max_index_Nz2_Pres,&
  min_index_Nx3_Pres,max_index_Nx3_Pres,min_index_Ny3_Pres,max_index_Ny3_Pres,min_index_Nz3_Pres,max_index_Nz3_Pres,&
  Ny_Pres_local_block,Nz_Pres_local_block,Nx_Pres_local_block,&
  min_index_Ny_Pres_block,min_index_Nz_Pres_block,min_index_Nx_Pres_block,&
  max_index_Ny_Pres_block,max_index_Nz_Pres_block,max_index_Nx_Pres_block,&
  Ny_others_Pres,Nz_others_Pres,30000)

  Block2ElemVel=0;Block3ElemVel=0;
  Block2Elem_dveldy=0;Block3Elem_dveldy=0;
  Block2Elemyhtoy=0;Block3Elemyhtoy=0;Block4Elemzhtoz=0;Block5Elemzhtoz=0
  Block2Elemytoyh=0;Block3Elemytoyh=0;Block4Elemztozh=0;Block5Elemztozh=0
  Block2Elemyhtoyh=0;Block3Elemyhtoyh=0;Block4Elemzhtozh=0;Block5Elemzhtozh=0
  Block2ElemconcConv=0;Block3ElemconcConv=0;Block4ElemconcConv=0;Block5ElemconcConv=0
  Block2ElemElasConv=0;Block3ElemElasConv=0;Block4ElemElasConv=0;Block5ElemElasConv=0
  Block2ElemElasConvLin=0;Block3ElemElasConvLin=0;Block4ElemElasConvLin=0;Block5ElemElasConvLin=0
  Block2ElemytoyhParticle=0;Block3ElemytoyhParticle=0;Block4ElemztozhParticle=0;Block5ElemztozhParticle=0

  Block2Elemytoyh_onlysurf=0;Block3Elemytoyh_onlysurf=0;

  if (iny.gt.1.and.iny.lt.NProcY) Block2ElemVel=Ny2_local*Nz2_local*Nx2_local
  if (iny.eq.1) Block2ElemVel=Ny_local_block(1)*sum(Nz_local_block)*Nx_local_block(1)
  if (iny.lt.NProcY.and.iny.gt.1) Block3ElemVel=Ny3_local*Nz3_local*Nx3_local
  if (iny.eq.NProcY  ) Block3ElemVel=Ny_local_block(1)*sum(Nz_local_block)*Nx_local_block(1)

  if (iny.gt.1.and.iny.lt.NProcY) Block2Elem_dveldy=Ny2_Pres_local*Nz2_Pres_local*Nx2_Pres_local
  if (iny.eq.1) Block2Elem_dveldy=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)*Nx_Pres_local_block(1)
  if (iny.lt.NProcY.and.iny.gt.1) Block3Elem_dveldy=Ny3_Pres_local*Nz3_Pres_local*Nx3_Pres_local
  if (iny.eq.NProcY  ) Block3Elem_dveldy=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)*Nx_Pres_local_block(1)

  if (iny.gt.1.and.iny.lt.NProcY) Block2Elemyhtoy=Ny2_local*Nz2_local*Nx2_Pres_local
  if (iny.eq.1) Block2Elemyhtoy=Ny_local_block(1)*sum(Nz_local_block)*Nx_Pres_local_block(1)
  if (iny.lt.NProcY.and.iny.gt.1) Block3Elemyhtoy=Ny3_local*Nz3_local*Nx3_Pres_local
  if (iny.eq.NProcY  ) Block3Elemyhtoy=Ny_local_block(1)*sum(Nz_local_block)*Nx_Pres_local_block(1)

  if (iny.gt.1.and.iny.lt.NProcY) Block2Elemyhtoyh=Ny2_local*Nz2_local*Nx2_local
  if (iny.eq.1) Block2Elemyhtoyh=Ny_local_block(1)*sum(Nz_local_block)*Nx_local_block(1)
  if (iny.lt.NProcY.and.iny.gt.1) Block3Elemyhtoyh=Ny3_local*Nz3_local*Nx3_local
  if (iny.eq.NProcY  ) Block3Elemyhtoyh=Ny_local_block(1)*sum(Nz_local_block)*Nx_local_block(1)

  if (iny.gt.1.and.iny.lt.NProcY) Block2Elemytoyh=Ny2_Pres_local*Nz2_Pres_local*Nx2_local
  if (iny.eq.1) Block2Elemytoyh=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)*Nx_local_block(1)
  if (iny.lt.NProcY.and.iny.gt.1) Block3Elemytoyh=Ny3_Pres_local*Nz3_Pres_local*Nx3_local
  if (iny.eq.NProcY  ) Block3Elemytoyh=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)*Nx_local_block(1)

  if (iny.gt.1.and.iny.lt.NProcY) Block2Elemytoyh_onlysurf=Ny2_Pres_local*Nz2_Pres_local
  if (iny.eq.1) Block2Elemytoyh_onlysurf=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)
  if (iny.lt.NProcY.and.iny.gt.1) Block3Elemytoyh_onlysurf=Ny3_Pres_local*Nz3_Pres_local
  if (iny.eq.NProcY  ) Block3Elemytoyh_onlysurf=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)

  if (iny.gt.1.and.iny.lt.NProcY) Block2ElemElasConv=Ny2_Pres_local*Nz2_Pres_local*Nx2_Pres_local
  if (iny.eq.1) Block2ElemElasConv=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)*Nx_Pres_local_block(1)
  if (iny.lt.NProcY.and.iny.gt.1) Block3ElemElasConv=Ny3_Pres_local*Nz3_Pres_local*Nx3_Pres_local
  if (iny.eq.NProcY  ) Block3ElemElasConv=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)*Nx_Pres_local_block(1)

  if (iny.gt.1.and.iny.lt.NProcY) Block2ElemconcConv=Ny2_local*Nz2_local*Nx2_local
  if (iny.eq.1) Block2ElemconcConv=Ny_local_block(1)*sum(Nz_local_block)*Nx_local_block(1)
  if (iny.lt.NProcY.and.iny.gt.1) Block3ElemconcConv=Ny3_local*Nz3_local*Nx3_local
  if (iny.eq.NProcY  ) Block3ElemconcConv=Ny_local_block(1)*sum(Nz_local_block)*Nx_local_block(1)

  if (iny.gt.1.and.iny.lt.NProcY) Block2ElemElasConvLin=Ny2_Elast_local*Nz2_Elast_local*Nx2_Elast_local
  if (iny.eq.1) Block2ElemElasConvLin=Ny_Elast_local_block(1)*sum(Nz_Elast_local_block)*Nx_Elast_local_block(1)
  if (iny.lt.NProcY.and.iny.gt.1) Block3ElemElasConvLin=Ny3_Elast_local*Nz3_Elast_local*Nx3_Elast_local
  if (iny.eq.NProcY  ) Block3ElemElasConvLin=Ny_Elast_local_block(1)*sum(Nz_Elast_local_block)*Nx_Elast_local_block(1)

  if (iny.gt.1.and.iny.lt.NProcY) Block2ElemytoyhParticle=Ny2_Pres_local*Nz2_Pres_local*NxInternal
  if (iny.eq.1) Block2ElemytoyhParticle=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)*NxInternal
  if (iny.lt.NProcY.and.iny.gt.1) Block3ElemytoyhParticle=Ny3_Pres_local*Nz3_Pres_local*NxInternal
  if (iny.eq.NProcY  ) Block3ElemytoyhParticle=Ny_Pres_local_block(1)*sum(Nz_Pres_local_block)*NxInternal

  Block4Elemzhtoz=Ny4_Pres_local*Nz4_local*Nx4_Pres_local
  Block5Elemzhtoz=Ny5_Pres_local*Nz5_local*Nx5_Pres_local
  Block4Elemztozh=Ny4_local*Nz4_Pres_local*Nx4_local
  Block5Elemztozh=Ny5_local*Nz5_Pres_local*Nx5_local
  Block4Elemzhtozh=Ny4_local*Nz4_local*Nx4_local
  Block5Elemzhtozh=Ny5_local*Nz5_local*Nx5_local
  Block4ElemElasConv=Ny4_Pres_local*Nz4_Pres_local*Nx4_Pres_local
  Block5ElemElasConv=Ny5_Pres_local*Nz5_Pres_local*Nx5_Pres_local
  Block4ElemElasConvLin=Ny4_Elast_local*Nz4_Elast_local*Nx4_Elast_local
  Block5ElemElasConvLin=Ny5_Elast_local*Nz5_Elast_local*Nx5_Elast_local
  Block4ElemztozhParticle=Ny4_local*Nz4_Pres_local*NxInternal
  Block5ElemztozhParticle=Ny5_local*Nz5_Pres_local*NxInternal

  if (NProcY.gt.1.and.NProcX.gt.1)then
  !  if (Block26.ne.-10) call mpi_send(NxLocPres      ,1 ,MPI_INT,Block26,100100,MPI_COMM_WORLD,mpierr)
  !  if (Block37.ne.-10) call mpi_recv(Nx37_Pres_local,1 ,MPI_INT,Block37,100100,MPI_COMM_WORLD,status,mpierr)
  !  if (Block26.ne.-10) call mpi_send(NyLocPres      ,1 ,MPI_INT,Block26,100101,MPI_COMM_WORLD,mpierr)
  !  if (Block37.ne.-10) call mpi_recv(Ny37_Pres_local,1 ,MPI_INT,Block37,100101,MPI_COMM_WORLD,status,mpierr)
  Nx26_Pres_local=0;Ny26_Pres_local=0
    if (Block37.ne.-10) call mpi_send(NxLocPres      ,1 ,MPI_INT,Block37,100100,MPI_COMM_WORLD,mpierr)
    if (Block26.ne.-10) call mpi_recv(Nx26_Pres_local,1 ,MPI_INT,Block26,100100,MPI_COMM_WORLD,status,mpierr)
    if (Block37.ne.-10) call mpi_send(NyLocPres      ,1 ,MPI_INT,Block37,100101,MPI_COMM_WORLD,mpierr)
    if (Block26.ne.-10) call mpi_recv(Ny26_Pres_local,1 ,MPI_INT,Block26,100101,MPI_COMM_WORLD,status,mpierr)
  endif
  ! ------------ END: Communicate neighboring element size ------------
end subroutine DimensionLengthsStartEnd

subroutine CommunicateDimensions(&
  Nyloc_,Nzloc_,Nxloc_,&
  min_index_Nx_vel_,max_index_Nx_vel_,min_index_Ny_vel_,max_index_Ny_vel_,min_index_Nz_vel_,max_index_Nz_vel_,&
  Ny2_local_,Nz2_local_,Nx2_local_,&
  Ny3_local_,Nz3_local_,Nx3_local_,&
  Ny4_local_,Nz4_local_,Nx4_local_,&
  Ny5_local_,Nz5_local_,Nx5_local_,&
  Ny6_local_,Nz6_local_,Nx6_local_,&
  Ny7_local_,Nz7_local_,Nx7_local_,&
  min_index_Nx2_vel_,max_index_Nx2_vel_,min_index_Ny2_vel_,max_index_Ny2_vel_,min_index_Nz2_vel_,max_index_Nz2_vel_,&
  min_index_Nx3_vel_,max_index_Nx3_vel_,min_index_Ny3_vel_,max_index_Ny3_vel_,min_index_Nz3_vel_,max_index_Nz3_vel_,&
  Ny_local_block_,Nz_local_block_,Nx_local_block_,&
  min_index_Ny_vel_block_,min_index_Nz_vel_block_,min_index_Nx_vel_block_,&
  max_index_Ny_vel_block_,max_index_Nz_vel_block_,max_index_Nx_vel_block_,&
  Ny_others_,Nz_others_,a)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer:: status(MPI_STATUS_SIZE)

  integer, intent(in) :: Nyloc_,Nzloc_,Nxloc_,a
  integer, intent(in) :: min_index_Nx_vel_,max_index_Nx_vel_,min_index_Ny_vel_
  integer, intent(in) :: max_index_Ny_vel_,min_index_Nz_vel_,max_index_Nz_vel_
  integer, intent(out) :: Ny2_local_,Nz2_local_,Nx2_local_
  integer, intent(out) :: Ny3_local_,Nz3_local_,Nx3_local_
  integer, intent(out) :: Ny4_local_,Nz4_local_,Nx4_local_
  integer, intent(out) :: Ny5_local_,Nz5_local_,Nx5_local_
  integer, intent(out) :: Ny6_local_,Nz6_local_,Nx6_local_
  integer, intent(out) :: Ny7_local_,Nz7_local_,Nx7_local_
  integer, intent(out) :: min_index_Nx2_vel_,max_index_Nx2_vel_
  integer, intent(out) :: min_index_Ny2_vel_,max_index_Ny2_vel_
  integer, intent(out) :: min_index_Nz2_vel_,max_index_Nz2_vel_
  integer, intent(out) :: min_index_Nx3_vel_,max_index_Nx3_vel_
  integer, intent(out) :: min_index_Ny3_vel_,max_index_Ny3_vel_
  integer, intent(out) :: min_index_Nz3_vel_,max_index_Nz3_vel_
  integer, dimension(1:NProcZ),intent(out) :: Ny_local_block_,Nz_local_block_,Nx_local_block_
  integer, dimension(1:NProcZ),intent(out) :: min_index_Ny_vel_block_,min_index_Nz_vel_block_,min_index_Nx_vel_block_
  integer, dimension(1:NProcZ),intent(out) :: max_index_Ny_vel_block_,max_index_Nz_vel_block_,max_index_Nx_vel_block_

  integer, dimension(1:NProcY),intent(out) :: Ny_others_
  integer, dimension(1:NProcZ),intent(out) :: Nz_others_

  integer :: jj
  Ny_local_block_=0;Nz_local_block_=0;Nx_local_block_=0;
  Ny2_local_=0;Nz2_local_=0;Nx2_local_=0
  if (NProcY.gt.1)then
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(Nyloc_,1 ,MPI_INT,Block3,1+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(Nzloc_,1 ,MPI_INT,Block3,2+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(Nxloc_,1 ,MPI_INT,Block3,3+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(min_index_Ny_vel_,1 ,MPI_INT,Block3,4+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(min_index_Nz_vel_,1 ,MPI_INT,Block3,5+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(min_index_Nx_vel_,1 ,MPI_INT,Block3,6+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(max_index_Ny_vel_,1 ,MPI_INT,Block3,7+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(max_index_Nz_vel_,1 ,MPI_INT,Block3,8+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(max_index_Nx_vel_,1 ,MPI_INT,Block3,9+a,MPI_COMM_WORLD,mpierr)
    do jj=1,NProcZ
      if (iny.eq.NProcY) call mpi_send(Nyloc_ ,1 ,MPI_INT,BlockyArray(jj),1+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.NProcY) call mpi_send(Nzloc_ ,1 ,MPI_INT,BlockyArray(jj),2+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.NProcY) call mpi_send(Nxloc_ ,1 ,MPI_INT,BlockyArray(jj),3+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.NProcY) call mpi_send(min_index_Ny_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,4+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.NProcY) call mpi_send(min_index_Nz_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,5+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.NProcY) call mpi_send(min_index_Ny_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,6+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.NProcY) call mpi_send(max_index_Ny_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,7+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.NProcY) call mpi_send(max_index_Nz_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,8+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.NProcY) call mpi_send(max_index_Nx_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,9+a,MPI_COMM_WORLD,mpierr)

      if (iny.eq.1) call mpi_recv(Ny_local_block_(jj),1 ,MPI_INT,BlockyArray(jj),1+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.1) call mpi_recv(Nz_local_block_(jj),1 ,MPI_INT,BlockyArray(jj),2+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.1) call mpi_recv(Nx_local_block_(jj),1 ,MPI_INT,BlockyArray(jj),3+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.1) call mpi_recv(min_index_Ny_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),4+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.1) call mpi_recv(min_index_Nz_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),5+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.1) call mpi_recv(min_index_Nx_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),6+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.1) call mpi_recv(max_index_Ny_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),7+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.1) call mpi_recv(max_index_Nz_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),8+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.1) call mpi_recv(max_index_Nx_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),9+a,MPI_COMM_WORLD,status,mpierr)
    enddo
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(Ny2_local_ ,1 ,MPI_INT,Block2,1+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(Nz2_local_ ,1 ,MPI_INT,Block2,2+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(Nx2_local_ ,1 ,MPI_INT,Block2,3+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(min_index_Ny2_vel_ ,1 ,MPI_INT,Block2,4+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(min_index_Nz2_vel_ ,1 ,MPI_INT,Block2,5+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(min_index_Nx2_vel_ ,1 ,MPI_INT,Block2,6+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(max_index_Ny2_vel_ ,1 ,MPI_INT,Block2,7+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(max_index_Nz2_vel_ ,1 ,MPI_INT,Block2,8+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(max_index_Nx2_vel_ ,1 ,MPI_INT,Block2,9+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.eq.1.and.NProcY.eq.2)then
      Ny2_local_=Ny_local_block_(1);Nz2_local_=sum(Nz_local_block_);Nx2_local_=Nx_local_block_(1);
    endif
  endif
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  Ny3_local_=0;Nz3_local_=0;Nx3_local_=0
  if (NProcY.gt.1)then
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(Nyloc_,1 ,MPI_INT,Block2,11+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(Nzloc_,1 ,MPI_INT,Block2,12+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(Nxloc_,1 ,MPI_INT,Block2,13+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(min_index_Ny_vel_,1 ,MPI_INT,Block2,14+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(min_index_Nz_vel_,1 ,MPI_INT,Block2,15+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(min_index_Nx_vel_,1 ,MPI_INT,Block2,16+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(max_index_Ny_vel_,1 ,MPI_INT,Block2,17+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(max_index_Nz_vel_,1 ,MPI_INT,Block2,18+a,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) call mpi_send(max_index_Nx_vel_,1 ,MPI_INT,Block2,19+a,MPI_COMM_WORLD,mpierr)
    do jj=1,NProcZ
      if (iny.eq.1) call mpi_send(Nyloc_ ,1 ,MPI_INT,BlockyArray(jj),11+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.1) call mpi_send(Nzloc_ ,1 ,MPI_INT,BlockyArray(jj),12+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.1) call mpi_send(Nxloc_ ,1 ,MPI_INT,BlockyArray(jj),13+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.1) call mpi_send(min_index_Ny_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,14+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.1) call mpi_send(min_index_Nz_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,15+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.1) call mpi_send(min_index_Nx_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,16+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.1) call mpi_send(max_index_Ny_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,17+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.1) call mpi_send(max_index_Nz_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,18+a,MPI_COMM_WORLD,mpierr)
      if (iny.eq.1) call mpi_send(max_index_Nx_vel_ ,1 ,MPI_INT,BlockyArray(jj) ,19+a,MPI_COMM_WORLD,mpierr)

      if (iny.eq.NProcY) call mpi_recv(Ny_local_block_(jj),1 ,MPI_INT,BlockyArray(jj),11+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.NProcY) call mpi_recv(Nz_local_block_(jj),1 ,MPI_INT,BlockyArray(jj),12+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.NProcY) call mpi_recv(Nx_local_block_(jj),1 ,MPI_INT,BlockyArray(jj),13+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.NProcY) call mpi_recv(min_index_Ny_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),14+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.NProcY) call mpi_recv(min_index_Nz_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),15+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.NProcY) call mpi_recv(min_index_Nx_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),16+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.NProcY) call mpi_recv(max_index_Ny_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),17+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.NProcY) call mpi_recv(max_index_Nz_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),18+a,MPI_COMM_WORLD,status,mpierr)
      if (iny.eq.NProcY) call mpi_recv(max_index_Nx_vel_block_(jj) ,1 ,MPI_INT,BlockyArray(jj),19+a,MPI_COMM_WORLD,status,mpierr)
    enddo
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(Ny3_local_ ,1 ,MPI_INT,Block3,11+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(Nz3_local_ ,1 ,MPI_INT,Block3,12+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(Nx3_local_ ,1 ,MPI_INT,Block3,13+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(min_index_Ny3_vel_ ,1 ,MPI_INT,Block3,14+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(min_index_Nz3_vel_ ,1 ,MPI_INT,Block3,15+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(min_index_Nx3_vel_ ,1 ,MPI_INT,Block3,16+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(max_index_Ny3_vel_ ,1 ,MPI_INT,Block3,17+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(max_index_Nz3_vel_ ,1 ,MPI_INT,Block3,18+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.gt.1.and.iny.lt.NProcY) call mpi_recv(max_index_Nx3_vel_ ,1 ,MPI_INT,Block3,19+a,MPI_COMM_WORLD,status,mpierr)
    if(iny.eq.NProcY.and.NProcY.eq.2)then
      Ny3_local_=Ny_local_block_(1);Nz3_local_=sum(Nz_local_block_);Nx3_local_=Nx_local_block_(1);
    endif
  endif
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)

  Ny4_local_=0;Nz4_local_=0;Nx4_local_=0
  Ny5_local_=0;Nz5_local_=0;Nx5_local_=0

  if(Block5.ne.-10) call mpi_send(Nyloc_     ,1 ,MPI_INT,Block5,1115+a,MPI_COMM_WORLD,mpierr)
  if(Block4.ne.-10) call mpi_recv(Ny4_local_ ,1 ,MPI_INT,Block4,1115+a,MPI_COMM_WORLD,status,mpierr)
  if(Block5.ne.-10) call mpi_send(Nzloc_     ,1 ,MPI_INT,Block5,1116+a,MPI_COMM_WORLD,mpierr)
  if(Block4.ne.-10) call mpi_recv(Nz4_local_ ,1 ,MPI_INT,Block4,1116+a,MPI_COMM_WORLD,status,mpierr)
  if(Block5.ne.-10) call mpi_send(Nxloc_     ,1 ,MPI_INT,Block5,1117+a,MPI_COMM_WORLD,mpierr)
  if(Block4.ne.-10) call mpi_recv(Nx4_local_ ,1 ,MPI_INT,Block4,1117+a,MPI_COMM_WORLD,status,mpierr)

  if(Block4.ne.-10) call mpi_send(Nyloc_     ,1 ,MPI_INT,Block4,1118+a,MPI_COMM_WORLD,mpierr)
  if(Block5.ne.-10) call mpi_recv(Ny5_local_ ,1 ,MPI_INT,Block5,1118+a,MPI_COMM_WORLD,status,mpierr)
  if(Block4.ne.-10) call mpi_send(Nzloc_     ,1 ,MPI_INT,Block4,1119+a,MPI_COMM_WORLD,mpierr)
  if(Block5.ne.-10) call mpi_recv(Nz5_local_ ,1 ,MPI_INT,Block5,1119+a,MPI_COMM_WORLD,status,mpierr)
  if(Block4.ne.-10) call mpi_send(Nxloc_     ,1 ,MPI_INT,Block4,1120+a,MPI_COMM_WORLD,mpierr)
  if(Block5.ne.-10) call mpi_recv(Nx5_local_ ,1 ,MPI_INT,Block5,1120+a,MPI_COMM_WORLD,status,mpierr)

  Ny6_local_=0;Nz6_local_=0;Nx6_local_=0
  Ny7_local_=0;Nz7_local_=0;Nx7_local_=0

  if(Block7.ne.-10) call mpi_send(Nyloc_     ,1 ,MPI_INT,Block7,1121+a,MPI_COMM_WORLD,mpierr)
  if(Block6.ne.-10) call mpi_recv(Ny6_local_ ,1 ,MPI_INT,Block6,1121+a,MPI_COMM_WORLD,status,mpierr)
  if(Block7.ne.-10) call mpi_send(Nzloc_     ,1 ,MPI_INT,Block7,1122+a,MPI_COMM_WORLD,mpierr)
  if(Block6.ne.-10) call mpi_recv(Nz6_local_ ,1 ,MPI_INT,Block6,1122+a,MPI_COMM_WORLD,status,mpierr)
  if(Block7.ne.-10) call mpi_send(Nxloc_     ,1 ,MPI_INT,Block7,1123+a,MPI_COMM_WORLD,mpierr)
  if(Block6.ne.-10) call mpi_recv(Nx6_local_ ,1 ,MPI_INT,Block6,1123+a,MPI_COMM_WORLD,status,mpierr)

  if(Block6.ne.-10) call mpi_send(Nyloc_     ,1 ,MPI_INT,Block6,1124+a,MPI_COMM_WORLD,mpierr)
  if(Block7.ne.-10) call mpi_recv(Ny7_local_ ,1 ,MPI_INT,Block7,1124+a,MPI_COMM_WORLD,status,mpierr)
  if(Block6.ne.-10) call mpi_send(Nzloc_     ,1 ,MPI_INT,Block6,1125+a,MPI_COMM_WORLD,mpierr)
  if(Block7.ne.-10) call mpi_recv(Nz7_local_ ,1 ,MPI_INT,Block7,1125+a,MPI_COMM_WORLD,status,mpierr)
  if(Block6.ne.-10) call mpi_send(Nxloc_     ,1 ,MPI_INT,Block6,1126+a,MPI_COMM_WORLD,mpierr)
  if(Block7.ne.-10) call mpi_recv(Nx7_local_ ,1 ,MPI_INT,Block7,1126+a,MPI_COMM_WORLD,status,mpierr)
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)

  !if (inz.eq.1.and.inx.eq.1.and.irank.ne.0) &
  if (irank.eq.NProcCentral) Ny_others_(1)=Nyloc_
  if (NProcY.gt.1) then
    if(iny.gt.1.and.iny.lt.NProcY.and.inz.eq.1.and.inx.eq.1)&
    call mpi_send(Nyloc_       ,1,MPI_INT,NProcCentral,19919919,MPI_COMM_WORLD,mpierr)
    if(iny.eq.NProcY.and.inx.eq.1) &
    call mpi_send(Nyloc_       ,1,MPI_INT,NProcCentral,19919919,MPI_COMM_WORLD,mpierr)
    do jj=1,NProcY-2
      if (irank.eq.NProcCentral) &
      call mpi_recv(Ny_others_(jj+1),1,MPI_INT,jj-1,19919919,MPI_COMM_WORLD,status,mpierr)
    enddo

    if(irank.eq.NProcCentral)&
    call mpi_recv(Ny_others_(NProcY),1,MPI_INT,NProcCentral+NprocX,19919919,MPI_COMM_WORLD,status,mpierr)
    call MPI_Bcast(Ny_others_, NProcY, MPI_INT, NProcCentral, MPI_COMM_WORLD,mpierr);
  endif
  Nz_others_=Nz_local_block_
  call MPI_Bcast(Nz_others_, NProcZ, MPI_INT, NProcCentral, MPI_COMM_WORLD,mpierr);

end subroutine CommunicateDimensions

subroutine AllocStuff
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: jj,NzLocPresUse,i1,i2,i3,bblocal,i1_local,i2_local,i3_local
  ! ------------ START: Allocate Grid related variables ------------
  allocate(x(Nx+1), xh(Nx), y(Ny+1), yh(Ny), z(Nz+1), zh(Nz) )
  allocate(xinner(Nxinternal),xall(Nxinternal+Nx+1))
  ! ------------ END: Allocate Grid related variables ------------
  ! ------------ START: Laplacian ------------
  ifirstlistrank=local_length_Vel+1
  ElemLapCSRAlocal=Nxloc*Nyloc*Nzloc*(LagOrderLapx+LagOrderLapY+LagOrderLapZ+1)
  if (inx.eq.1)      ElemLapCSRAlocal=ElemLapCSRAlocal-Nyloc*Nzloc*(LagOrderLapx+LagOrderLapY+LagOrderLapZ)
  if (inx.eq.NProcX) ElemLapCSRAlocal=ElemLapCSRAlocal-Nyloc*Nzloc*(LagOrderLapx+LagOrderLapY+LagOrderLapZ)
  allocate(CSRLapALoc(1:ElemLapCSRAlocal))
  allocate(CSRLapJALoc(1:ElemLapCSRAlocal))
  allocate(CSRLapIALoc(1:local_length_Vel+1))
  allocate(WeightLapLoc(1:local_length_Vel))
  
  ElemLapCSRAlocal_conc=ElemLapCSRAlocal
  if (inx.eq.1)      ElemLapCSRAlocal_conc= ElemLapCSRAlocal_conc+Nyloc*Nzloc*LagOrderLapx
  allocate(CSRLapALoc_conc(1:ElemLapCSRAlocal_conc))
  allocate(CSRLapJALoc_conc(1:ElemLapCSRAlocal_conc))
  allocate(CSRLapIALoc_conc(1:local_length_Vel+1))
  allocate(WeightLapLoc_conc(1:local_length_Vel))

  Ny2=0;Ny3=0;Nz4=0;Nz5=0;Nx6=0;Nx7=0
  ! Next subdomian in y only exist if NProcY>2 and if we are not in last Y subdomain
  if (iny.lt.NProcY.and.NProcY.gt.1) Ny2=LagOrderLapY/2
  ! Previous subdomian in y only exist if NProcY>2 and if we are not in first Y subdomain
  if (iny.gt.1.and.NProcY.gt.1)      Ny3=LagOrderLapY/2
  ! Next or previous subdomian in z only exist if NProcY>2 and if we are not in first or last Y subdomain
  if (iny.gt.1.and.iny.lt.NProcY.and.NProcY.gt.2) Nz4=LagOrderLapZ/2 ! Next if  we are not last z subdomain
  if (iny.gt.1.and.iny.lt.NProcY.and.NProcY.gt.2) Nz5=LagOrderLapZ/2 ! Previous if  we are not first z subdomain
  ! Subdomains shifted in X are most straightforward- like cartesian everywhere
  if (inx.lt.NProcX) Nx6=LagOrderLapX/2
  if (inx.gt.1)      Nx7=LagOrderLapX/2
  ! Central domains, everything is usual
  ! Domains with singular axes, Need to import y data from all z and no z blocks i.e block 4 and 5.
  ! All the cases are encompassed i.e. when there are 1 or 2 NProcY  as Nz4 and Nz5 will be zero and Nzloc = Ny
  L2=0;L3=0;L4=0;L5=0;L6=0;L7=0
  if (NProcY.gt.2) then
    if(iny.gt.1.and.iny.lt.NProcY.and.Ny2.ne.0) L2=Nx2_local*Ny2_local*Nz2_local
    if(iny.gt.1.and.iny.lt.NProcY.and.Ny3.ne.0) L3=Nx3_local*Ny3_local*Nz3_local
    if (iny.eq.1) then
      do jj=1,NProcZ
        L2=L2+Nx_local_block(jj)*Ny_local_block(jj)*Nz_local_block(jj)
      enddo
    endif
    if (iny.eq.NProcY) then
      do jj=1,NProcZ
        L3=L3+Nx_local_block(jj)*Ny_local_block(jj)*Nz_local_block(jj)
      enddo
    endif
    if(Nz4.ne.0) L4=Nx4_local*Ny4_local*Nz4_local
    if(Nz5.ne.0) L5=Nx5_local*Ny5_local*Nz5_local
  elseif(NProcY.eq.2) then
    if(Ny2.ne.0) L2=Nx2_local*Ny2_local*Nz2_local
    if(Ny3.ne.0) L3=Nx3_local*Ny3_local*Nz3_local
  endif
  L6=Nx6*Ny6_local*Nz6_local
  L7=Nx7*Ny7_local*Nz7_local
  allocate(listrank_lap(1:L2+L3+L4+L5+L6+L7))
  listrank_lap=-1
  allocate(listrank_lap_conc(1:L2+L3+L4+L5+L6+L7))
  listrank_lap_conc=-1
  allocate(RHSsetup(1:local_length_Vel));   RHSsetup=0.d0
  allocate(Guesssetup(1:local_length_Vel)); Guesssetup=0.d0
  ! ------------ END: Laplacian operators------------
  allocate(lag_dveldx   (1:NxlocPres,1:LagOrderv2PX+1))
  allocate(add_dveldx   (1:NxlocPres,1:LagOrderv2PX+1))
  allocate(lag_dveldy   (1:NylocPres,1:LagOrderv2PY+1))
  allocate(AddressMat_dveldy(1:local_length_Pres,1:LagOrderv2PY+1))
  allocate(lag_dveldz   (1:NzlocPres,1:LagOrderv2PZ+1))
  allocate(add_dveldz   (1:NzlocPres,1:LagOrderv2PZ+1))

  ! ------------ START: Divergence operators------------
  allocate(lagxhtox     (1:NxlocPres,1:LagOrderv2PX))
  allocate(lagdvldxonx  (1:NxlocPres,1:LagOrderv2PX))
  allocate(addxhtox     (1:NxlocPres,1:LagOrderv2PX))
  allocate(lagyhtoy     (1:NylocPres,1:LagOrderv2PY))
  allocate(lagdvldyony  (1:NylocPres,1:LagOrderv2PY))
  allocate(addyhtoy     (1:NylocPres,1:LagOrderv2PY))
  allocate(indz_addyhtoy(1:NylocPres,1:LagOrderv2PY))
  allocate(lagzhtoz     (1:NzlocPres,1:LagOrderv2PZ))
  allocate(lagdvldzonz  (1:NzlocPres,1:LagOrderv2PZ))
  allocate(addzhtoz     (1:NzlocPres,1:LagOrderv2PZ))
  allocate(AddressMatyVel2Pres(1:NxlocPres*NylocPres*Nzloc,1:LagOrderv2PY))

  allocate(lagdvldxonxh  (1:Nxloc,1:LagOrderv2PX+1))
  allocate(addxhtoxh     (1:Nxloc,1:LagOrderv2PX+1))
  allocate(lagdvldyonyh  (1:Nyloc,1:LagOrderv2PY+1))
  allocate(lagdvldzonzh  (1:Nzloc,1:LagOrderv2PZ+1))
  allocate(addzhtozh     (1:Nzloc,1:LagOrderv2PZ+1))
  allocate(AddressMatyVel2Vel(1:local_length_Vel,1:LagOrderv2PY+1))

  allocate(DxiDx1_div   (1:local_length_Pres))
  allocate(DxiDx2_div   (1:local_length_Pres))
  allocate(DxiDx3_div   (1:local_length_Pres))
  allocate(DxiDx4_div   (1:local_length_Pres))
  allocate(DxiDx5_div   (1:local_length_Pres))
  allocate(DxiDx6_div   (1:local_length_Pres))
  allocate(DxiDx7_div   (1:local_length_Pres))
  allocate(DxiDx8_div   (1:local_length_Pres))
  allocate(DxiDx1_VG    (1:local_length_Pres))
  allocate(DxiDx2_VG    (1:local_length_Pres))
  allocate(DxiDx3_VG    (1:local_length_Pres))
  allocate(DxiDx4_VG    (1:local_length_Pres))
  allocate(DxiDx5_VG    (1:local_length_Pres))
  allocate(DxiDx6_VG    (1:local_length_Pres))
  allocate(DxiDx7_VG    (1:local_length_Pres))
  allocate(DxiDx8_VG    (1:local_length_Pres))


  allocate(DxiDx1_VG_VelGrid    (1:local_length_Vel))
  allocate(DxiDx2_VG_VelGrid    (1:local_length_Vel))
  allocate(DxiDx3_VG_VelGrid    (1:local_length_Vel))
  allocate(DxiDx4_VG_VelGrid    (1:local_length_Vel))
  allocate(DxiDx5_VG_VelGrid    (1:local_length_Vel))
  allocate(DxiDx6_VG_VelGrid    (1:local_length_Vel))
  allocate(DxiDx7_VG_VelGrid    (1:local_length_Vel))
  allocate(DxiDx8_VG_VelGrid    (1:local_length_Vel))
  ! ------------ END: Divergence operators------------

  ! ------------ START: Pressure and Elastic Gradient operators------------
  allocate(lagxtoxh     (1:Nxloc,1:LagOrderP2VX))
  allocate(lagdpdxonxh  (1:Nxloc,1:LagOrderP2VX))
  allocate(addxtoxh     (1:Nxloc,1:LagOrderP2VX))
  allocate(lagytoyh     (1:Nyloc,1:LagOrderP2VY))
  allocate(lagdpdyonyh  (1:Nyloc,1:LagOrderP2VY))
  allocate(lagztozh     (1:Nzloc,1:LagOrderP2VZ))
  allocate(lagdpdzonzh  (1:Nzloc,1:LagOrderP2VZ))
  allocate(addztozh     (1:Nzloc,1:LagOrderP2VZ))
  allocate(AddressMatyPres2Vel(1:Nxloc*Nyloc*NzlocPres,1:LagOrderv2PY))

  allocate(lagxtoxh_elas     (1:Nxloc,1:LagOrderE2VX))
  allocate(lagdEdxonxh_elas  (1:Nxloc,1:LagOrderE2VX))
  allocate(addxtoxh_elas     (1:Nxloc,1:LagOrderE2VX))
  allocate(lagytoyh_elas     (1:Nyloc,1:LagOrderE2VY))
  allocate(lagdEdyonyh_elas  (1:Nyloc,1:LagOrderE2VY))
  allocate(lagztozh_elas     (1:Nzloc,1:LagOrderE2VZ))
  allocate(lagdEdzonzh_elas  (1:Nzloc,1:LagOrderE2VZ))
  allocate(addztozh_elas     (1:Nzloc,1:LagOrderE2VZ))
  allocate(AddressMatyElast2Vel(1:Nxloc*Nyloc*NzlocPres,1:LagOrderv2PY))

  allocate(DxiDx1_pgrad(1:local_length_Vel))
  allocate(DxiDx2_pgrad(1:local_length_Vel))
  allocate(DxiDx3_pgrad(1:local_length_Vel))
  allocate(DxiDx4_pgrad(1:local_length_Vel))
  allocate(DxiDx5_pgrad(1:local_length_Vel))
  allocate(DxiDx6_pgrad(1:local_length_Vel))
  allocate(DxiDx7_pgrad(1:local_length_Vel))
  allocate(DxiDx8_pgrad(1:local_length_Vel))
  ! ------------ END: Pressure and Elastic Gradient operators------------
  if(viscsolve.eq.1)then
  ! ------------ START: Polymer convection operators------------
  NzLocPresUse=NzLocPres
  if(inz.eq.1)NzLocPresUse=NzLocPresUse-1
  if(inz.eq.NProcZ)NzLocPresUse=NzLocPresUse-1

  ElemCSRPsiConv_X=(max_index_Nx_pres-max(min_index_Nx_pres,2)+1)*NzLocPresUse*NyLocPres*LagOrderElastX1
  ElemCSRPsiConv_Y=(max_index_Nx_pres-max(min_index_Nx_pres,2)+1)*NzLocPresUse*NyLocPres*LagOrderElastY1
  if (NProcY.gt.1)then
    if (iny.ne.1.and.iny.ne.NProcY)&
    ElemCSRPsiConv_Z=(max_index_Nx_pres-max(min_index_Nx_pres,2)+1)*NzLocPresUse*NyLocPres*LagOrderElastZ1
    if (iny.eq.1.or.iny.eq.NProcY)&
    ElemCSRPsiConv_Z=(max_index_Nx_pres-max(min_index_Nx_pres,2)+1)*NzLocPresUse*((NyLocPres-1)&
    +LagOrderElastY1+1)*LagOrderElastZ1
  else
    ElemCSRPsiConv_Z=(max_index_Nx_pres-max(min_index_Nx_pres,2)+1)*NzLocPresUse*((NyLocPres-2)&
    +2*(LagOrderElastY1+1))*LagOrderElastZ1
  endif
  allocate(CSRPsiConvA_X(1:ElemCSRPsiConv_X),CSRPsiConvJA_X(1:ElemCSRPsiConv_X))
  allocate(CSRPsiConvA_Y(1:ElemCSRPsiConv_Y),CSRPsiConvJA_Y(1:ElemCSRPsiConv_Y))
  allocate(CSRPsiConvA_Z(1:ElemCSRPsiConv_Z),CSRPsiConvJA_Z(1:ElemCSRPsiConv_Z))
  allocate(CSRPsiConvIA_X(1:local_length_Pres+1),CSRPsiConvIA_Y(1:local_length_Pres+1),&
  CSRPsiConvIA_Z(1:local_length_Pres+1))

  allocate(CSRPsiConvA_X_NN(1:ElemCSRPsiConv_X),CSRPsiConvJA_X_NN(1:ElemCSRPsiConv_X))
  allocate(CSRPsiConvA_Y_NN(1:ElemCSRPsiConv_Y),CSRPsiConvJA_Y_NN(1:ElemCSRPsiConv_Y))
  allocate(CSRPsiConvA_Z_NN(1:ElemCSRPsiConv_Z),CSRPsiConvJA_Z_NN(1:ElemCSRPsiConv_Z))
  allocate(CSRPsiConvIA_X_NN(1:local_length_Pres+1),CSRPsiConvIA_Y_NN(1:local_length_Pres+1),&
  CSRPsiConvIA_Z_NN(1:local_length_Pres+1))

  allocate(dljdxPve_HOUC1(1:NxLocPres,1:LagOrderElastX1))
  allocate(dljdxNve_HOUC1(1:NxLocPres,1:LagOrderElastX1))
  allocate(add_dljdxPve_HOUC1(1:NxLocPres,1:LagOrderElastX1))
  allocate(add_dljdxNve_HOUC1(1:NxLocPres,1:LagOrderElastX1))

  allocate(dljdxInternalPve_HOUC1(1:NxLocElast,1:LagOrderElastX1))
  allocate(dljdxInternalNve_HOUC1(1:NxLocElast,1:LagOrderElastX1))
  allocate(add_dljdxInternalPve_HOUC1(1:NxLocElast,1:LagOrderElastX1))
  allocate(add_dljdxInternalNve_HOUC1(1:NxLocElast,1:LagOrderElastX1))

  allocate(dljdyPve_HOUC1(1:NyLocPres,1:LagOrderElastY1))
  allocate(dljdyNve_HOUC1(1:NyLocPres,1:LagOrderElastY1))
  allocate(dljdyElastConvEven_HOUC1(1:2,1:(LagOrderElastY1+1)))
  allocate(add_ljdyElastConvEven_HOUC1(1:2,1:(LagOrderElastY1+1)))
  allocate(indz_ljdyElastConvEven_HOUC1(1:2,1:(LagOrderElastY1+1)))
  allocate(AddressElasConvdljdyPve_HOUC1(1:local_length_Pres,1:LagOrderElastY1))
  allocate(AddressElasConvdljdyNve_HOUC1(1:local_length_Pres,1:LagOrderElastY1))

  allocate(AddressElasLinearConvdljdyPve_HOUC1(1:local_length_Elast_lin,1:LagOrderElastY1))
  allocate(AddressElasLinearConvdljdyNve_HOUC1(1:local_length_Elast_lin,1:LagOrderElastY1))

  allocate(dljdzPve_HOUC1(1:NzLocPres,1:LagOrderElastZ1))
  allocate(dljdzNve_HOUC1(1:NzLocPres,1:LagOrderElastZ1))
  allocate(add_dljdzPve_HOUC1(1:NzLocPres,1:LagOrderElastZ1))
  allocate(add_dljdzNve_HOUC1(1:NzLocPres,1:LagOrderElastZ1))

  ElemCSRPsiConv_Linear_X=NxLocElast*NzLocPresUse*NyLocPres*LagOrderElastX1
  ElemCSRPsiConv_Linear_Y=NxLocElast*NzLocPresUse*NyLocPres*LagOrderElastY1
  if (NProcY.gt.1)then
    if (iny.ne.1.and.iny.ne.NProcY)&
    ElemCSRPsiConv_Linear_Z=NxLocElast*NzLocPresUse*NyLocPres*LagOrderElastZ1
    if (iny.eq.1.or.iny.eq.NProcY)&
    ElemCSRPsiConv_Linear_Z=NxLocElast*NzLocPresUse*((NyLocPres-1)&
    +LagOrderElastY1+1)*LagOrderElastZ1
  else
    ElemCSRPsiConv_Linear_Z=NxLocElast*NzLocPresUse*((NyLocPres-2)&
    +2*(LagOrderElastY1+1))*LagOrderElastZ1
  endif

  allocate(CSRPsiConvA_Linear_X(1:ElemCSRPsiConv_Linear_X),CSRPsiConvJA_Linear_X(1:ElemCSRPsiConv_Linear_X))
  allocate(CSRPsiConvA_Linear_Y(1:ElemCSRPsiConv_Linear_Y),CSRPsiConvJA_Linear_Y(1:ElemCSRPsiConv_Linear_Y))
  allocate(CSRPsiConvA_Linear_Z(1:ElemCSRPsiConv_Linear_Z),CSRPsiConvJA_Linear_Z(1:ElemCSRPsiConv_Linear_Z))
  allocate(CSRPsiConvIA_Linear_X(1:local_length_Elast_lin+1),CSRPsiConvIA_Linear_Y(1:local_length_Elast_lin+1),&
  CSRPsiConvIA_Linear_Z(1:local_length_Elast_lin+1))
  ! ------------ END: Polymer convection operators------------
endif
  ! ------------ START: Gauss quadrature operators ------------

  call GaussWeights
  allocate(weight_gauss(1:Ng),x_gauss(1:Ng) )
  allocate(weight_gauss2(1:Ng2),x_gauss2(1:Ng2) )
  if (Ng.eq.1) then
    weight_gauss=oneDGauss1_weight; x_gauss=oneDGauss1_abisca
  elseif (Ng.eq.2) then
    weight_gauss=oneDGauss2_weight; x_gauss=oneDGauss2_abisca
  elseif (Ng.eq.3) then
    weight_gauss=oneDGauss3_weight; x_gauss=oneDGauss3_abisca
  elseif (Ng.eq.4) then
    weight_gauss=oneDGauss4_weight; x_gauss=oneDGauss4_abisca
  elseif (Ng.eq.5) then
    weight_gauss=oneDGauss5_weight; x_gauss=oneDGauss5_abisca
  else
    STOP 'Gauss weights are not defined for selected Order'
  endif
  if (Ng2.eq.1) then
    weight_gauss2=oneDGauss1_weight; x_gauss2=oneDGauss1_abisca
  elseif (Ng2.eq.2) then
    weight_gauss2=oneDGauss2_weight; x_gauss2=oneDGauss2_abisca
  elseif (Ng2.eq.3) then
    weight_gauss2=oneDGauss3_weight; x_gauss2=oneDGauss3_abisca
  elseif (Ng2.eq.4) then
    weight_gauss2=oneDGauss4_weight; x_gauss2=oneDGauss4_abisca
  elseif (Ng2.eq.5) then
    weight_gauss2=oneDGauss5_weight; x_gauss2=oneDGauss5_abisca
  else
    STOP 'Gauss weights are not defined for selected Order'
  endif

  allocate(lj_gauss_x(1:Nxloc,1:LagOrderE2VX))
  allocate(lj_gauss_x2(1:Nxloc,1:LagOrderE2VX))
  allocate(lj_gauss_x_address(1:Nxloc,1:LagOrderE2VX))
  allocate(lj_gauss_x_part(1:Nxinternal,1:LagOrderE2VX))
  allocate(lj_gauss_x_part2(1:Nxinternal,1:LagOrderE2VX))
  allocate(lj_gauss_x_part_address(1:Nxinternal,1:LagOrderE2VX))
  allocate(lj_gauss_y2(1:Nyloc,1:LagOrderE2VY))
  allocate(lj_gauss_y(1:Nyloc,1:LagOrderE2VY))
  allocate(AddressMatylj_gauss_y(1:Nxloc*Nyloc*NzlocPres,1:LagOrderE2VY))
  allocate(AddressMatylj_gauss_y_surf(1:Nyloc*NzlocPres,1:LagOrderE2VY))
  allocate(AddressMatylj_gauss_yParticle(1:NxInternal*Nyloc*NzlocPres,1:LagOrderE2VY))

  allocate(lj_gauss_z(1:Nzloc,1:LagOrderE2VZ))
  allocate(lj_gauss_z2(1:Nzloc,1:LagOrderE2VZ))
  allocate(lj_gauss_z_address(1:Nzloc,1:LagOrderE2VZ))
  allocate(VolumeElement(1:local_length_Vel))
  allocate(VolumeElementInternal(1:NxInternal*Nyloc*Nzloc))
  allocate(lineElement(1:Nxloc))
  allocate(SurfaceElementForPressure(1:NylocPres*NzlocPres))
  allocate(pdotn_integ_x(1:NylocPres*NzlocPres))
  allocate(pdotn_integ_y(1:NylocPres*NzlocPres))
  allocate(pdotn_integ_z(1:NylocPres*NzlocPres))
  allocate(SurfaceElementForVelocity(1:Nyloc*Nzloc))


  ! ------------ END: Gauss quadrature operators ------------
  ! ------------ START: Terms related to calculating polymer phase surface force/ torque ------------
  allocate( dljdy_velgrid(1:NyLoc,1:LagOrderLapY+1) )
  allocate( Addr_dljdy_velgrid(1:Nxloc*Nyloc*Nzloc,1:LagOrderLapY+1) )
  allocate( dljdz_velgrid(1:NzLoc,1:LagOrderLapZ+1) )
  allocate( add_dljdz_velgrid(1:NzLoc,1:LagOrderLapZ+1) )
  ! ------------ END: Terms related to calculating polymer phase surface force/ torque ------------

  ! ------------ START: Mesh related terms ------------
  allocate( r_cart(1:local_length_Pres))
  allocate( z_cart(1:local_length_Pres))
  allocate( xcartbodysurf1(1:Nyloc*Nzloc),ycartbodysurf1(1:Nyloc*Nzloc),zcartbodysurf1(1:Nyloc*Nzloc))
  allocate( xcartbodysurf1_pres(1:NylocPres*NzlocPres),ycartbodysurf1_pres(1:NylocPres*NzlocPres))
  allocate( zcartbodysurf1_pres(1:NylocPres*NzlocPres))
  allocate( xcartbody1(1:local_length_Vel), ycartbody1(1:local_length_Vel))
  allocate( zcartbody1(1:local_length_Vel))
  allocate( xh_3d(1:local_length_Vel), yh_3d(1:local_length_Vel))
  allocate( zh_3d(1:local_length_Vel))
  allocate( x_3d(1:local_length_Pres), y_3d(1:local_length_Pres))
  allocate( z_3d(1:local_length_Pres))
  allocate( xcartbody1_Pgrid(1:local_length_Pres), ycartbody1_Pgrid(1:local_length_Pres))
  allocate( zcartbody1_Pgrid(1:local_length_Pres))
  if (inx.eq.1) then
    allocate( xcartbody1_internal(1:(Nxinternal+1)*(NyLocPres*NzLocPres)))
    allocate( ycartbody1_internal(1:(Nxinternal+1)*(NyLocPres*NzLocPres)))
    allocate( zcartbody1_internal(1:(Nxinternal+1)*(NyLocPres*NzLocPres)))
  endif
  ! ------------ END: Mesh related terms ------------

  ! ------------ START: motion induced problem and undisturbed vels------------
  allocate( u_local_Newt (1:local_length_Vel  ) )
  allocate( u_local_Undist (1:local_length_Vel  ) )
  allocate( v_local_Newt (1:local_length_Vel  ) )
  allocate( v_local_Undist (1:local_length_Vel  ) )
  allocate( w_local_Newt (1:local_length_Vel  ) )
  allocate( p_local_Newt (1:local_length_Pres  ) )
  allocate( p_local_Newt_prev (1:local_length_Pres  ) )
  allocate( w_local_Undist (1:local_length_Vel  ) )
  allocate( u_local_Undist_Pgrid (1:local_length_Pres  ) )
  allocate( v_local_Undist_Pgrid (1:local_length_Pres  ) )
  allocate( w_local_Undist_Pgrid (1:local_length_Pres  ) )
  if (inx.eq.1) then
    allocate( u_local_Undist_Pgrid_internal (1:(Nxinternal+1)*(NyLocPres*NzLocPres)  ) )
    allocate( v_local_Undist_Pgrid_internal (1:(Nxinternal+1)*(NyLocPres*NzLocPres)  ) )
    allocate( w_local_Undist_Pgrid_internal (1:(Nxinternal+1)*(NyLocPres*NzLocPres)  ) )
  endif
  ! ------------ END: motion induced problem and undisturbed vels ------------
  ! if (viscsolve.eq.1) then
  ! ------------ START: polymer induced problem ------------
  allocate( u_local_NonNewt (1:local_length_Vel  ) )
  allocate( v_local_NonNewt (1:local_length_Vel  ) )
  allocate( w_local_NonNewt (1:local_length_Vel  ) )
  allocate( dx_pressure_corrotational (1:local_length_Vel  ) )
  allocate( dy_pressure_corrotational (1:local_length_Vel  ) )
  allocate( dz_pressure_corrotational (1:local_length_Vel  ) )
  allocate( p_local_NonNewt (1:local_length_Pres  ) )
  allocate( pressure_corrotational (1:local_length_Pres  ) )
  ! ------------ END: polymer induced problem ------------
  ! endif
  if (PISTRegionsCalculations.eq.1)then
  ! ------------ START: PIST volume integrals ------------
  allocate( B_Tor_Vol_11 (1:local_length_Vel  ) )
  allocate( B_Tor_Vol_12 (1:local_length_Vel  ) )
  allocate( B_Tor_Vol_13 (1:local_length_Vel  ) )
  allocate( B_Tor_Vol_21 (1:local_length_Vel  ) )
  allocate( B_Tor_Vol_22 (1:local_length_Vel  ) )
  allocate( B_Tor_Vol_23 (1:local_length_Vel  ) )
  allocate( B_Tor_Vol_31 (1:local_length_Vel  ) )
  allocate( B_Tor_Vol_32 (1:local_length_Vel  ) )
  allocate( B_Tor_Vol_33 (1:local_length_Vel  ) )
  allocate( Pist_intVol_X (1:local_length_Vel  ) )
  allocate( Pist_intVol_Y (1:local_length_Vel  ) )
  allocate( Pist_intVol_Z (1:local_length_Vel  ) )
  allocate( Total_intVol_X (1:local_length_Pres  ) )
  allocate( Total_intVol_Y (1:local_length_Pres  ) )
  allocate( Total_intVol_Z (1:local_length_Pres  ) )

  allocate( GradB_111 (1:local_length_Pres  ) )
  allocate( GradB_121 (1:local_length_Pres  ) )
  allocate( GradB_131 (1:local_length_Pres  ) )
  allocate( GradB_211 (1:local_length_Pres  ) )
  allocate( GradB_221 (1:local_length_Pres  ) )
  allocate( GradB_231 (1:local_length_Pres  ) )
  allocate( GradB_311 (1:local_length_Pres  ) )
  allocate( GradB_321 (1:local_length_Pres  ) )
  allocate( GradB_331 (1:local_length_Pres  ) )

  allocate( GradB_112 (1:local_length_Pres  ) )
  allocate( GradB_122 (1:local_length_Pres  ) )
  allocate( GradB_132 (1:local_length_Pres  ) )
  allocate( GradB_212 (1:local_length_Pres  ) )
  allocate( GradB_222 (1:local_length_Pres  ) )
  allocate( GradB_232 (1:local_length_Pres  ) )
  allocate( GradB_312 (1:local_length_Pres  ) )
  allocate( GradB_322 (1:local_length_Pres  ) )
  allocate( GradB_332 (1:local_length_Pres  ) )

  allocate( GradB_113 (1:local_length_Pres  ) )
  allocate( GradB_123 (1:local_length_Pres  ) )
  allocate( GradB_133 (1:local_length_Pres  ) )
  allocate( GradB_213 (1:local_length_Pres  ) )
  allocate( GradB_223 (1:local_length_Pres  ) )
  allocate( GradB_233 (1:local_length_Pres  ) )
  allocate( GradB_313 (1:local_length_Pres  ) )
  allocate( GradB_323 (1:local_length_Pres  ) )
  allocate( GradB_333 (1:local_length_Pres  ) )
  endif
  ! ------------ END: PIST volume integrals ------------
  ! ------------ START: polymer configuration and stress ------------
  ! if (viscsolve.eq.1) then
  allocate( Poly_1_local (1:local_length_Pres  ) )
  allocate( Poly_2_local (1:local_length_Pres  ) )
  allocate( Poly_3_local (1:local_length_Pres  ) )
  allocate( Poly_4_local (1:local_length_Pres  ) )
  allocate( Poly_5_local (1:local_length_Pres  ) )
  allocate( Poly_6_local (1:local_length_Pres  ) )
  allocate( Poly_1_local_nm1 (1:local_length_Pres  ) )
  allocate( Poly_2_local_nm1 (1:local_length_Pres  ) )
  allocate( Poly_3_local_nm1 (1:local_length_Pres  ) )
  allocate( Poly_4_local_nm1 (1:local_length_Pres  ) )
  allocate( Poly_5_local_nm1 (1:local_length_Pres  ) )
  allocate( Poly_6_local_nm1 (1:local_length_Pres  ) )
  allocate( DivElastULocal(1:local_length_Vel  ) )
  allocate( DivElastVLocal(1:local_length_Vel  ) )
  allocate( DivElastWLocal(1:local_length_Vel  ) )
  allocate( ffeneP_local (1:local_length_Pres  ) )
  allocate( onebyffenepStar (1:local_length_Pres  ) )
  ! endif
  ! ------------ END: polymer configuration and stress ------------
  ! ------------ START: Velocity gradients ------------
  allocate( dudx_local_Newt (1:local_length_Pres  ) )
  allocate( dvdx_local_Newt (1:local_length_Pres  ) )
  allocate( dwdx_local_Newt (1:local_length_Pres  ) )
  allocate( dudy_local_Newt (1:local_length_Pres  ) )
  allocate( dvdy_local_Newt (1:local_length_Pres  ) )
  allocate( dwdy_local_Newt (1:local_length_Pres  ) )
  allocate( dudz_local_Newt (1:local_length_Pres  ) )
  allocate( dvdz_local_Newt (1:local_length_Pres  ) )
  allocate( dwdz_local_Newt (1:local_length_Pres  ) )
  allocate( uonp_local_Newt (1:local_length_Pres  ) )
  allocate( vonp_local_Newt (1:local_length_Pres  ) )
  allocate( wonp_local_Newt (1:local_length_Pres  ) )

  allocate( u_undist_local_elastic_grid  (1:local_length_Elast_lin  ) )
  allocate( v_undist_local_elastic_grid  (1:local_length_Elast_lin  ) )
  allocate( w_undist_local_elastic_grid  (1:local_length_Elast_lin  ) )

  allocate( dudx_pert_local_Newt (1:local_length_Elast_lin  ) )
  allocate( dvdx_pert_local_Newt (1:local_length_Elast_lin  ) )
  allocate( dwdx_pert_local_Newt (1:local_length_Elast_lin  ) )
  allocate( dudy_pert_local_Newt (1:local_length_Elast_lin  ) )
  allocate( dvdy_pert_local_Newt (1:local_length_Elast_lin  ) )
  allocate( dwdy_pert_local_Newt (1:local_length_Elast_lin  ) )
  allocate( dudz_pert_local_Newt (1:local_length_Elast_lin  ) )
  allocate( dvdz_pert_local_Newt (1:local_length_Elast_lin  ) )
  allocate( dwdz_pert_local_Newt (1:local_length_Elast_lin  ) )

  allocate( dudx_pert_local_NonNewt (1:local_length_Elast_lin  ) )
  allocate( dvdx_pert_local_NonNewt (1:local_length_Elast_lin  ) )
  allocate( dwdx_pert_local_NonNewt (1:local_length_Elast_lin  ) )
  allocate( dudy_pert_local_NonNewt (1:local_length_Elast_lin  ) )
  allocate( dvdy_pert_local_NonNewt (1:local_length_Elast_lin  ) )
  allocate( dwdy_pert_local_NonNewt (1:local_length_Elast_lin  ) )
  allocate( dudz_pert_local_NonNewt (1:local_length_Elast_lin  ) )
  allocate( dvdz_pert_local_NonNewt (1:local_length_Elast_lin  ) )
  allocate( dwdz_pert_local_NonNewt (1:local_length_Elast_lin  ) )

  ! if (viscsolve.eq.1) then
  allocate( uonp_local (1:local_length_Pres  ) )
  allocate( vonp_local (1:local_length_Pres  ) )
  allocate( wonp_local (1:local_length_Pres  ) )
  allocate( uonp_local_NonNewt (1:local_length_Pres  ) )
  allocate( vonp_local_NonNewt (1:local_length_Pres  ) )
  allocate( wonp_local_NonNewt (1:local_length_Pres  ) )
  allocate( dudx_local_NonNewt (1:local_length_Pres  ) )
  allocate( dvdx_local_NonNewt (1:local_length_Pres  ) )
  allocate( dwdx_local_NonNewt (1:local_length_Pres  ) )
  allocate( dudy_local_NonNewt (1:local_length_Pres  ) )
  allocate( dvdy_local_NonNewt (1:local_length_Pres  ) )
  allocate( dwdy_local_NonNewt (1:local_length_Pres  ) )
  allocate( dudz_local_NonNewt (1:local_length_Pres  ) )
  allocate( dvdz_local_NonNewt (1:local_length_Pres  ) )
  allocate( dwdz_local_NonNewt (1:local_length_Pres  ) )
  allocate( dudx_local (1:local_length_Pres  ) )
  allocate( dvdx_local (1:local_length_Pres  ) )
  allocate( dwdx_local (1:local_length_Pres  ) )
  allocate( dudy_local (1:local_length_Pres  ) )
  allocate( dvdy_local (1:local_length_Pres  ) )
  allocate( dwdy_local (1:local_length_Pres  ) )
  allocate( dudz_local (1:local_length_Pres  ) )
  allocate( dvdz_local (1:local_length_Pres  ) )
  allocate( dwdz_local (1:local_length_Pres  ) )

  allocate( dudx_local_VelGrid (1:local_length_Vel  ) )
  allocate( dvdx_local_VelGrid (1:local_length_Vel  ) )
  allocate( dwdx_local_VelGrid (1:local_length_Vel  ) )
  allocate( dudy_local_VelGrid (1:local_length_Vel  ) )
  allocate( dvdy_local_VelGrid (1:local_length_Vel  ) )
  allocate( dwdy_local_VelGrid (1:local_length_Vel  ) )
  allocate( dudz_local_VelGrid (1:local_length_Vel  ) )
  allocate( dvdz_local_VelGrid (1:local_length_Vel  ) )
  allocate( dwdz_local_VelGrid (1:local_length_Vel  ) )


  if (rheology.eq.1) then
  allocate( dudx_pert_local (1:local_length_Elast_lin  ) )
  allocate( dvdx_pert_local (1:local_length_Elast_lin  ) )
  allocate( dwdx_pert_local (1:local_length_Elast_lin  ) )
  allocate( dudy_pert_local (1:local_length_Elast_lin  ) )
  allocate( dvdy_pert_local (1:local_length_Elast_lin  ) )
  allocate( dwdy_pert_local (1:local_length_Elast_lin  ) )
  allocate( dudz_pert_local (1:local_length_Elast_lin  ) )
  allocate( dvdz_pert_local (1:local_length_Elast_lin  ) )
  allocate( dwdz_pert_local (1:local_length_Elast_lin  ) )
  endif
  ! ------------ END: Velocity gradients ------------
  ! ------------ START: polymer convection, stretch and relaxation ------------
  allocate( Stretch_Relax_local_1 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_2 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_3 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_4 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_5 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_6 (1:local_length_Pres  ) )
  allocate( Poly_1_Conv (1:local_length_Pres  ) )
  allocate( Poly_2_Conv (1:local_length_Pres  ) )
  allocate( Poly_3_Conv (1:local_length_Pres  ) )
  allocate( Poly_4_Conv (1:local_length_Pres  ) )
  allocate( Poly_5_Conv (1:local_length_Pres  ) )
  allocate( Poly_6_Conv (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_1_nm1 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_2_nm1 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_3_nm1 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_4_nm1 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_5_nm1 (1:local_length_Pres  ) )
  allocate( Stretch_Relax_local_6_nm1 (1:local_length_Pres  ) )
  allocate( Poly_1_Conv_nm1 (1:local_length_Pres  ) )
  allocate( Poly_2_Conv_nm1 (1:local_length_Pres  ) )
  allocate( Poly_3_Conv_nm1 (1:local_length_Pres  ) )
  allocate( Poly_4_Conv_nm1 (1:local_length_Pres  ) )
  allocate( Poly_5_Conv_nm1 (1:local_length_Pres  ) )
  allocate( Poly_6_Conv_nm1 (1:local_length_Pres  ) )
  allocate( ElastStress11 (1:local_length_Pres  ) )
  allocate( ElastStress22 (1:local_length_Pres  ) )
  allocate( ElastStress33 (1:local_length_Pres  ) )
  allocate( ElastStress12 (1:local_length_Pres  ) )
  allocate( ElastStress13 (1:local_length_Pres  ) )
  allocate( ElastStress23 (1:local_length_Pres  ) )
  allocate( ElastStressTrace (1:local_length_Pres  ) )

  ! allocate( Poly_1_local_first (1:local_length_Pres  ) )
  ! allocate( Poly_2_local_first (1:local_length_Pres  ) )
  ! allocate( Poly_3_local_first (1:local_length_Pres  ) )
  ! allocate( Poly_4_local_first (1:local_length_Pres  ) )
  ! allocate( Poly_5_local_first (1:local_length_Pres  ) )
  ! allocate( Poly_6_local_first (1:local_length_Pres  ) )
  ! allocate( Poly_1_local_first_nm1 (1:local_length_Pres  ) )
  ! allocate( Poly_2_local_first_nm1 (1:local_length_Pres  ) )
  ! allocate( Poly_3_local_first_nm1 (1:local_length_Pres  ) )
  ! allocate( Poly_4_local_first_nm1 (1:local_length_Pres  ) )
  ! allocate( Poly_5_local_first_nm1 (1:local_length_Pres  ) )
  ! allocate( Poly_6_local_first_nm1 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_1 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_2 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_3 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_4 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_5 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_6 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_1_nm1 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_2_nm1 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_3_nm1 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_4_nm1 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_5_nm1 (1:local_length_Pres  ) )
  ! allocate( Stretch_Relax_local_first_6_nm1 (1:local_length_Pres  ) )
  ! allocate( ElastStress11_first (1:local_length_Pres  ) )
  ! allocate( ElastStress22_first (1:local_length_Pres  ) )
  ! allocate( ElastStress33_first (1:local_length_Pres  ) )
  ! allocate( ElastStress12_first (1:local_length_Pres  ) )
  ! allocate( ElastStress13_first (1:local_length_Pres  ) )
  ! allocate( ElastStress23_first (1:local_length_Pres  ) )

  allocate( Polystretchdiff (1:local_length_Pres  ) )

  allocate(dljdxPve_HOUC_conc(1:NxLoc,1:LagOrderElastX1))
  allocate(dljdxNve_HOUC_conc(1:NxLoc,1:LagOrderElastX1))
  allocate(add_dljdxPve_HOUC_conc(1:NxLoc,1:LagOrderElastX1))
  allocate(add_dljdxNve_HOUC_conc(1:NxLoc,1:LagOrderElastX1))
  
  
  allocate(dljdyPve_HOUC_conc(1:NyLoc,1:LagOrderElastY1))
  allocate(dljdyNve_HOUC_conc(1:NyLoc,1:LagOrderElastY1))
  allocate(AddressElasConvdljdyPve_HOUC_conc(1:local_length_vel,1:LagOrderElastY1))
  allocate(AddressElasConvdljdyNve_HOUC_conc(1:local_length_vel,1:LagOrderElastY1))
  
  allocate(dljdzPve_HOUC_conc(1:NzLoc,1:LagOrderElastZ1))
  allocate(dljdzNve_HOUC_conc(1:NzLoc,1:LagOrderElastZ1))
  allocate(add_dljdzPve_HOUC_conc(1:NzLoc,1:LagOrderElastZ1))
  allocate(add_dljdzNve_HOUC_conc(1:NzLoc,1:LagOrderElastZ1))  

  allocate(poly_conc          (1:local_length_Vel )  )
  allocate(poly_conc_Lapl     (1:local_length_Vel )  )
  allocate(poly_conc_pres     (1:local_length_pres)  )
  numpolycint=15
  allocate(polyconc_vol_int   (1:numpolycint  ) )
  allocate(majorradout   (1:numpolycint  ) )
  majorradout=(/1.5d0,2.d0,2.5d0,3.d0,4.d0,5.d0,10.d0,15.d0,20.d0,25.d0,30.d0,35.d0,40.d0,45.d0,50.d0/)
  allocate(poly_conc_in       (1:Nyloc*NzLoc      )  )
  allocate(poly_conc_out      (1:Nyloc*NzLoc      )  )
  ElemCSRPsiConv_conc_X=(min(Nx-1,max_index_Nx_vel)-max(min_index_Nx_vel,2)+1)*NzLoc*NyLoc*LagOrderElastX1
  ElemCSRPsiConv_conc_Y=(min(Nx-1,max_index_Nx_vel)-max(min_index_Nx_vel,2)+1)*NzLoc*NyLoc*LagOrderElastY1
  ElemCSRPsiConv_conc_Z=(min(Nx-1,max_index_Nx_vel)-max(min_index_Nx_vel,2)+1)*NzLoc*NyLoc*LagOrderElastZ1
  allocate(CSRPsiConvA_conc_X(1:ElemCSRPsiConv_conc_X),CSRPsiConvJA_conc_X(1:ElemCSRPsiConv_conc_X))
  allocate(CSRPsiConvA_conc_Y(1:ElemCSRPsiConv_conc_Y),CSRPsiConvJA_conc_Y(1:ElemCSRPsiConv_conc_Y))
  allocate(CSRPsiConvA_conc_Z(1:ElemCSRPsiConv_conc_Z),CSRPsiConvJA_conc_Z(1:ElemCSRPsiConv_conc_Z))
  allocate(CSRPsiConvIA_conc_X(1:local_length_vel+1))
  allocate(CSRPsiConvIA_conc_Y(1:local_length_vel+1))
  allocate(CSRPsiConvIA_conc_Z(1:local_length_vel+1))

  if (rheology.eq.1) then
  allocate( c_Poly_1_lin_local (1:local_length_Elast_lin  ) )
  allocate( c_Poly_2_lin_local (1:local_length_Elast_lin  ) )
  allocate( c_Poly_3_lin_local (1:local_length_Elast_lin  ) )
  allocate( c_Poly_4_lin_local (1:local_length_Elast_lin  ) )
  allocate( c_Poly_5_lin_local (1:local_length_Elast_lin  ) )
  allocate( c_Poly_6_lin_local (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_1 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_2 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_3 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_4 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_5 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_6 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_1_Conv (1:local_length_Elast_lin  ) )
  allocate( c_Poly_2_Conv (1:local_length_Elast_lin  ) )
  allocate( c_Poly_3_Conv (1:local_length_Elast_lin  ) )
  allocate( c_Poly_4_Conv (1:local_length_Elast_lin  ) )
  allocate( c_Poly_5_Conv (1:local_length_Elast_lin  ) )
  allocate( c_Poly_6_Conv (1:local_length_Elast_lin  ) )
  allocate( c_Poly_1_lin_local_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_2_lin_local_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_3_lin_local_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_4_lin_local_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_5_lin_local_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_6_lin_local_nm1 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_1_nm1 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_2_nm1 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_3_nm1 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_4_nm1 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_5_nm1 (1:local_length_Elast_lin  ) )
  allocate( Stretch_Relax_local_lin_6_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_1_Conv_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_2_Conv_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_3_Conv_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_4_Conv_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_5_Conv_nm1 (1:local_length_Elast_lin  ) )
  allocate( c_Poly_6_Conv_nm1 (1:local_length_Elast_lin  ) )
  allocate( Linear_ElastStress11 (1:local_length_Elast_lin  ) )
  allocate( Linear_ElastStress22 (1:local_length_Elast_lin  ) )
  allocate( Linear_ElastStress33 (1:local_length_Elast_lin  ) )
  allocate( Linear_ElastStress12 (1:local_length_Elast_lin  ) )
  allocate( Linear_ElastStress13 (1:local_length_Elast_lin  ) )
  allocate( Linear_ElastStress23 (1:local_length_Elast_lin  ) )
  endif
  ! ------------ END: polymer convection, stretch and relaxation ------------
  ! endif

end subroutine AllocStuff

subroutine GaussWeights
  use module_grid
  implicit none

  oneDGauss1_weight=2.d0
  oneDGauss1_abisca=0.d0

  oneDGauss2_weight(1:2)=1.0d0
  oneDGauss2_abisca(1)=-1.d0/dsqrt(3.d0)
  oneDGauss2_abisca(2)= 1.d0/dsqrt(3.d0)

  oneDGauss3_weight(1)=5.d0/9.d0
  oneDGauss3_weight(2)=8.d0/9.d0
  oneDGauss3_weight(3)=5.d0/9.d0
  oneDGauss3_abisca(1)=-dsqrt(0.6d0)
  oneDGauss3_abisca(2)= 0.d0
  oneDGauss3_abisca(3)= dsqrt(0.6d0)

  oneDGauss4_weight(1)=0.5d0-dsqrt(30.d0)/36.d0
  oneDGauss4_weight(2)=0.5d0+dsqrt(30.d0)/36.d0
  oneDGauss4_weight(3)=0.5d0+dsqrt(30.d0)/36.d0
  oneDGauss4_weight(4)=0.5d0-dsqrt(30.d0)/36.d0
  oneDGauss4_abisca(1)=-dsqrt(3.d0/7.d0+2.d0/7.d0*dsqrt(6.d0/5.d0))
  oneDGauss4_abisca(2)=-dsqrt(3.d0/7.d0-2.d0/7.d0*dsqrt(6.d0/5.d0))
  oneDGauss4_abisca(3)= dsqrt(3.d0/7.d0-2.d0/7.d0*dsqrt(6.d0/5.d0))
  oneDGauss4_abisca(4)= dsqrt(3.d0/7.d0+2.d0/7.d0*dsqrt(6.d0/5.d0))

  oneDGauss5_weight(1)=(322.d0-13.d0*dsqrt(70.d0))/900.d0
  oneDGauss5_weight(2)=(322.d0+13.d0*dsqrt(70.d0))/900.d0
  oneDGauss5_weight(3)= 128.d0/225.d0
  oneDGauss5_weight(4)=(322.d0+13.d0*dsqrt(70.d0))/900.d0
  oneDGauss5_weight(5)=(322.d0-13.d0*dsqrt(70.d0))/900.d0
  oneDGauss5_abisca(1)=-dsqrt(5.d0+2.d0*dsqrt(10.d0/7.d0))/3.d0
  oneDGauss5_abisca(2)=-dsqrt(5.d0-2.d0*dsqrt(10.d0/7.d0))/3.d0
  oneDGauss5_abisca(3)= 0.d0
  oneDGauss5_abisca(4)= dsqrt(5.d0-2.d0*dsqrt(10.d0/7.d0))/3.d0
  oneDGauss5_abisca(5)= dsqrt(5.d0+2.d0*dsqrt(10.d0/7.d0))/3.d0

endsubroutine GaussWeights

!=================================================================================================
! Fixed Lagrange polynomial related coefficients
!=================================================================================================
subroutine CreateGrid(Nx,Ny,Nz,Nxinternal,NyLocPres,NzLocPres,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Nz_pres,max_index_Nz_pres,local_length_Pres,&
  xform,yform,Asratio,RadOuter,&
  focus,x,y,z,xh,yh,zh,&
  xinner,xall,rcart,zcart,lineelemmin_all)
  !use module_grid
  implicit none
  integer, intent(in) :: Nx,Ny,Nz,Nxinternal,NyLocPres,NzLocPres
  integer, intent(in) :: min_index_Nx_pres,max_index_Nx_pres
  integer, intent(in) :: min_index_Ny_pres,max_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres,local_length_Pres
  real(8), intent(in):: Asratio,RadOuter,xform,yform

  real(8), intent(out):: focus
  real(8), dimension(1:Nx+1), intent(out) :: x
  real(8), dimension(1:Ny+1), intent(out) :: y
  real(8), dimension(1:Nz+1), intent(out) :: z
  real(8), dimension(1:Nx), intent(out) :: xh
  real(8), dimension(1:Ny), intent(out) :: yh
  real(8), dimension(1:Nz), intent(out) :: zh
  real(8), dimension(1:Nxinternal), intent(out)::xinner
  real(8), dimension(1:Nx+1+Nxinternal), intent(out)::xall
  real(8), dimension(1:local_length_Pres), intent(out) :: rcart,zcart
  real(8), intent(out) :: lineelemmin_all

  real(8), dimension(1:Nxinternal)::rinner

  integer :: j,k,i,bb,constpartin
  real(8) :: pi,sg,rin,rout,xout,drinner,drsurf
  real(8), dimension(1:3)::lineelem
  real(8), dimension(1:local_length_Pres)::lineelemmin_local
  real(8) :: hx,hz,dx,dy,dz

  pi=datan(1.d0)*4.d0
  ! Get grid and shape factors
  x=0.0;y=0.0;z=0.0
  xh=0.0;yh=0.0;zh=0.0
  ! Set base grid
  xh(1)=0.5d0*dlog((Asratio+1.d0)/(Asratio-1.d0))
  focus=1.d0/dsinh(xh(1))
  do i=1,Nx;
    sg=dfloat(i-1)/dfloat(Nx-1);! xh(i)=(dasinh(RadOuter/focus)-xh(1))*(xform*sg*(0.5d0-sg)*(1.d0-sg)+sg)+xh(1);
    xh(i)=(dasinh(RadOuter/focus)-xh(1))*( (dexp(-1.d0*sg*xform)-1.d0)/(dexp(-1.d0*xform)-1.d0))+xh(1)
  enddo
  do k=1,Nz; sg=dfloat(k-1)/dfloat(Nz-1); zh(k)=2.d0*pi*sg;
  enddo
  do i=2,Nx; x(i)=0.5d0*(xh(i)+xh(i-1));
  enddo;
  x(1)=xh(1); x(Nx+1)=xh(Nx)
  do k=2,Nz; z(k)=0.5d0*(zh(k)+zh(k-1));
  enddo;
  do j=1,Ny+1;
    sg=dfloat(j-1)/dfloat(Ny); y(j)=pi*(yform*sg*(0.5d0-sg)*(1.d0-sg)+sg);
  enddo
  do j=1,Ny;
    yh(j)=0.5d0*(y(j)+y(j+1));
  enddo;
  constpartin=Nxinternal/2
  drsurf=x(2)-x(1)!focus*(dsinh(x(2))-dsinh(x(1)))

  xout=x(1)-(dfloat(constpartin)+1.d0)*drsurf!1.d0-(dfloat(constpartin)+1.d0)*drsurf
    !print*,constpartin,drsurf,focus*dsinh(x(2)),focus*dsinh(x(1)),rout
  do i=Nxinternal-constpartin,Nxinternal
    rinner(i)=focus*dsinh(xout+dfloat(i-(Nxinternal-constpartin))*drsurf)
  enddo

  rin=0.01d0
  rout=focus*dsinh(xout)
  drinner=(rout-rin)/dfloat(Nxinternal-constpartin-1)
  !rout=2.d0-focus*dsinh(x(2))
  !drinner=(rout-rin)/dfloat(Nxinternal-1)
  rinner(1)=rin
  do i=1,Nxinternal-constpartin-1
    rinner(i)=rin+dfloat(i-1)*drinner
  enddo
  xinner=dasinh(rinner/focus)
  ! print*,focus*dsinh(xinner)
  xall(1:Nxinternal)=xinner
  xall(1+Nxinternal:Nx+1+Nxinternal)=x
  lineelemmin_local=10000.d0
  do i=max(2,min_index_Nx_pres),min(Nx,max_index_Nx_pres)
    do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
      do j=min_index_Ny_pres,max_index_Ny_pres
        bb=(j-min_index_Ny_pres+1)+(k-min_index_Nz_pres)*NyLocPres+(i-min_index_Nx_pres)*NyLocPres*NzLocPres
        rcart(bb)=abs(focus*dsinh(x(i)) *dsin(y(j)))
        zcart(bb)=    focus*dcosh(x(i)) *dcos(y(j))
        ! Minimum line element for CFL calculation
        hx=dsqrt(dsinh(x(i))**2+dsin(y(j))**2)*focus;
        hz=dsinh(x(i))*dsin(y(j))*focus
        dx=0.d0;dz=0.d0;dy=0.d0
        if (i.gt.1.and.i.lt.Nx+1) dx=xh(i)-xh(i-1)
        if (j.gt.1.and.j.lt.Ny+1) dy=yh(j)-yh(j-1)
        if (j.eq.1)    dy=2.d0*(yh(2))
        if (j.eq.Ny+1) dy=2.d0*(y(Ny+1)-yh(Ny))
        if (k.gt.1.and.k.le.Nz) dz=zh(k)-zh(k-1)
        if (j.eq.1.or.j.eq.Ny+1) hz=10000.d0
        lineelem(1)=hx*dx
        lineelem(2)=hx*dy
        lineelem(3)=hz*dz
        lineelemmin_local(bb)=minval(lineelem)
      end do;
    end do;
  end do
  lineelemmin_all=minval(lineelemmin_local)
end subroutine CreateGrid

subroutine LocalLaplacianOperator( Nx,Ny,Nz,Nx_local,Ny_local,Nz_local,&
  iny,inz,NProcY,NProcZ,&
  LagOrderLapX,LagOrderLapY,LagOrderLapZ,ElemLapCSRAlocal,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,local_length_Vel,&
  Nx7,L2,L3,L4,L5,L6,L7,&
  Block2,Block3,Block4,Block5,Block6,Block7,&
  Ny2_local,Nz2_local,Ny3_local,Nz3_local,&
  Ny4_local,Nz4_local,Ny5_local,Nz5_local,&
  Ny6_local,Nz6_local,Ny7_local,Nz7_local,&
  BlockyArray,min_index_Nz_vel_block,max_index_Nz_vel_block,&
  Ny_local_block,Nz_local_block,Nx_local_block,&
  xh,yh,zh,focus,mu2,&
  CSRLapA,CSRLapJA,CSRLapIA,WeightLap,listrank_lap)

  implicit none

  integer, intent(in) :: Nx,Ny,Nz,Nx_local,Ny_local,Nz_local
  integer, intent(in) :: iny,inz,NProcY,NProcZ
  integer, intent(in) :: LagOrderLapX,LagOrderLapY,LagOrderLapZ,ElemLapCSRAlocal
  integer, intent(in) :: min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel
  integer, intent(in) :: min_index_Nz_vel,max_index_Nz_vel,local_length_Vel
  integer, intent(in) :: Nx7,L2,L3,L4,L5,L6,L7
  integer, intent(in) :: Block2,Block3,Block4,Block5,Block6,Block7
  integer, intent(in) :: Ny2_local,Nz2_local,Ny3_local,Nz3_local
  integer, intent(in) :: Ny4_local,Nz4_local,Ny5_local,Nz5_local
  integer, intent(in) :: Ny6_local,Nz6_local,Ny7_local,Nz7_local
  integer, dimension(1:NProcZ), intent(in) ::BlockyArray,min_index_Nz_vel_block,max_index_Nz_vel_block
  integer, dimension(1:NProcZ), intent(in) ::Ny_local_block,Nz_local_block,Nx_local_block
  real(8), dimension(1:Nx), intent(in) :: xh
  real(8), dimension(1:Ny), intent(in) :: yh
  real(8), dimension(1:Nz), intent(in) :: zh
  real(8), intent(in):: focus,mu2

  real(8), dimension(1:ElemLapCSRAlocal  ), intent(out) :: CSRLapA
  integer, dimension(1:ElemLapCSRAlocal  ), intent(out) :: CSRLapJA
  integer, dimension(1:local_length_Vel+1), intent(out) :: CSRLapIA
  real(8), dimension(1:local_length_Vel  ), intent(out) :: WeightLap
  integer, dimension(1:L2+L3+L4+L5+L6+L7 ), intent(inout) :: listrank_lap

  real(8), dimension(:), allocatable :: hx,hz
  real(8), dimension(:,:), allocatable :: LapCoeffXX,LapCoeffYY,LapCoeffZZ
  real(8), dimension(:,:), allocatable :: LapMatx,LapMaty,LapMatz
  integer, dimension(:,:), allocatable :: AddressMatx,AddressMaty,AddressMatz
  integer :: Add2,Add3,Add4,Add5,Add6,Add7,startlocalvelNx,endlocalvelNx
  integer :: bbLocal,i1,i2,i3,i1_local,i2_local,i3_local,ct,NLapy,NLapz,listrank_lap_len
  real(8) :: pi
  listrank_lap_len=L2+L3+L4+L5+L6+L7
  pi=datan(1.d0)*4.d0
  allocate( hx(1:local_length_Vel),hz(1:local_length_Vel))
  hx=0.d0;hz=0.d0;
  do i1=min_index_Nx_vel,max_index_Nx_vel!2,Nx-1
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bbLocal=i2_local+(i3_local-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local
        hx(bbLocal)=dsqrt(dsinh(xh(i1))**2+dsin(yh(i2))**2)*focus;
        hz(bbLocal)=dsinh(xh(i1))*dsin(yh(i2))*focus
      end do;
    end do;
  end do

  allocate( LapCoeffXX(1:Nx_local,1:LagOrderLapX+1) )
  allocate( LapCoeffYY(1:Ny_local,1:LagOrderLapY+1) )
  allocate( LapCoeffZZ(1:Nz_local,1:LagOrderLapZ+1) )
  call Lagranged2dx2local(xh,Nx,LagOrderLapX,min_index_Nx_vel,max_index_Nx_vel,LapCoeffXX)
  call Lagranged2dy2local(yh,Ny,LagOrderLapY,min_index_Ny_vel,max_index_Ny_vel,LapCoeffYY)
  call Lagranged2dz2local(zh,Nz,LagOrderLapZ,min_index_Nz_vel,max_index_Nz_vel,LapCoeffZZ)

  allocate( AddressMatx(1:local_length_Vel,1:LagOrderLapX+1),LapMatx(1:local_length_Vel,1:LagOrderLapX+1))
  allocate( AddressMaty(1:local_length_Vel,1:LagOrderLapY+1),LapMaty(1:local_length_Vel,1:LagOrderLapY+1))
  allocate( AddressMatz(1:local_length_Vel,1:LagOrderLapZ+1),LapMatz(1:local_length_Vel,1:LagOrderLapZ+1))

  Add2=local_length_Vel
  Add3=local_length_Vel+L2
  Add4=local_length_Vel+L2+L3
  Add5=local_length_Vel+L2+L3+L4
  Add6=local_length_Vel+L2+L3+L4+L5
  Add7=local_length_Vel+L2+L3+L4+L5+L6
  listrank_lap=-1
  call LaplacianYLocal(LagOrderLapY,Ny_local,Nz_local,Ny,Nz,local_length_Vel,&
  min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  Ny2_local,Nz2_local,Ny3_local,Nz3_local,Add2,Add3,iny,NProcY,NProcZ,&
  Block2,Block3,listrank_lap_len,&
  BlockyArray,min_index_Nz_vel_block,max_index_Nz_vel_block,&
  Ny_local_block,Nz_local_block,Nx_local_block,&
  LapCoeffYY,hx,LapMaty,AddressMaty,listrank_lap)
  call LaplacianZLocal(LagOrderLapZ,Ny_local,Nz_local,Nz,local_length_Vel,&
  min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  Block4,Block5,listrank_lap_len,&
  Ny4_local,Nz4_local,Ny5_local,Nz5_local,Add4,Add5,&
  iny,inz,NProcY,&
  LapCoeffZZ,hz,LapMatz,AddressMatz,listrank_lap)
  listrank_lap(L2+L3+L4+L5   +1:L2+L3+L4+L5+L6   )=Block6
  listrank_lap(L2+L3+L4+L5+L6+1:L2+L3+L4+L5+L6+L7)=Block7
  call LaplacianXLocal(LagOrderLapX,Nx_local,Ny_local,Nz_local,Nx,local_length_Vel,&
  min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  Ny6_local,Nz6_local,Ny7_local,Nz7_local,Add6,Add7,Nx7,&
  LapCoeffXX,LapCoeffXX,0.d0,1.d0,hx,LapMatx,AddressMatx)

  deallocate( hx,hz,LapCoeffXX,LapCoeffYY,LapCoeffZZ)
  WeightLap=1.d0
  startlocalvelNx = min_index_Nx_vel
  endlocalvelNx   = max_index_Nx_vel
  ct=0
  CSRLapIA(1)               =  1
  if (min_index_Nx_vel.eq.1)then
    CSRLapA (1:Ny_local*Nz_local)   =  1.d0
    CSRLapJA(1:Ny_local*Nz_local)   =  (/ (I1, I1 = 1, Ny_local*Nz_local) /)
    CSRLapIA(1:Ny_local*Nz_local+1) =  (/ (I1, I1 = 1, Ny_local*Nz_local+1) /)
    startlocalvelNx = 2
    ct=ct+Ny_local*Nz_local
  endif
  if (max_index_Nx_vel.eq.Nx)then
    endlocalvelNx   = Nx-1
  endif
  NLapy=LagOrderLapY/2
  NLapz=LagOrderLapZ/2
  do i1=max(2,min_index_Nx_vel),min(Nx-1,max_index_Nx_vel)
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bbLocal=i2_local+(i3_local-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local
        WeightLap(bbLocal)     = -1.d0*mu2*(LapMatx(bbLocal,LagOrderLapX+1)+LapMaty(bbLocal,NLapy+1)+LapMatz(bbLocal,NLapz+1))
        CSRLapA(ct+1:ct+NLapy) = -1.d0*mu2* LapMaty(bbLocal,1:NLapy)/WeightLap(bbLocal)
        CSRLapA(ct+NLapy+1)    =  1.d0
        CSRLapA(ct+NLapy+2:ct+LagOrderLapy+1) = &
        -1.d0*mu2*LapMaty(bbLocal,NLapy+2:LagOrderLapy+1)/WeightLap(bbLocal)
        CSRLapA(ct+LagOrderLapy+2:ct+LagOrderLapy+1+NLapz) = &
        -1.d0*mu2*LapMatz(bbLocal,1:NLapz)/WeightLap(bbLocal)
        CSRLapA(ct+LagOrderLapy+2+NLapz:ct+LagOrderLapy+LagOrderLapz+1)  = &
        -1.d0*mu2*LapMatz(bbLocal,NLapz+2:LagOrderLapz+1)/WeightLap(bbLocal)
        CSRLapA(ct+LagOrderLapy+LagOrderLapz+2:ct+LagOrderLapx+LagOrderLapy+LagOrderLapz+1)  = &
        -1.d0*mu2*LapMatx(bbLocal,1:LagOrderLapx)/WeightLap(bbLocal)

        CSRLapJA(ct+1:ct+LagOrderLapy+1)                      =  AddressMaty(bbLocal,1:LagOrderLapy+1)
        CSRLapJA(ct+LagOrderLapy+2:ct+LagOrderLapy+1+NLapz)   =  AddressMatz(bbLocal,1:NLapz)
        CSRLapJA(ct+LagOrderLapy+2+NLapz:ct+LagOrderLapy+LagOrderLapz+1) =  &
        AddressMatz(bbLocal,NLapz+2:LagOrderLapz+1)
        CSRLapJA(ct+LagOrderLapy+LagOrderLapz+2:ct+LagOrderLapx+LagOrderLapy+LagOrderLapz+1)  = &
        AddressMatx(bbLocal,1:LagOrderLapx)
        ct=ct+LagOrderLapx+LagOrderLapy+LagOrderLapz+1
        CSRLapIA(bbLocal+1) = ct+1
      end do;
    end do;
  end do

  if (max_index_Nx_vel.eq.Nx)then
    i1_local=Nx-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bbLocal=i2_local+(i3_local-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local
        CSRLapA (ct+1)   =  1.d0
        CSRLapJA(ct+1)   =  bbLocal
        ct=ct+1
        CSRLapIA(bbLocal+1) =  ct+1
      end do;
    end do
  endif
  if (minval(CSRLapJA).lt.1) STOP 'CSRLapJA should not have non-positive elements LocalLaplacianOperator'
  if (minval(CSRLapJA).ne.1) STOP 'CSRLapJA should have 1 as smallest elements LocalLaplacianOperator'
  deallocate( AddressMatx,AddressMaty,AddressMatz)
  deallocate( LapMatx,LapMaty,LapMatz)

end subroutine LocalLaplacianOperator

subroutine LocalLaplacianOperator_conc( Nx,Ny,Nz,Nx_local,Ny_local,Nz_local,&
  iny,inz,NProcY,NProcZ,&
  LagOrderLapX,LagOrderLapY,LagOrderLapZ,ElemLapCSRAlocal,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,local_length_Vel,&
  Nx7,L2,L3,L4,L5,L6,L7,&
  Block2,Block3,Block4,Block5,Block6,Block7,&
  Ny2_local,Nz2_local,Ny3_local,Nz3_local,&
  Ny4_local,Nz4_local,Ny5_local,Nz5_local,&
  Ny6_local,Nz6_local,Ny7_local,Nz7_local,&
  BlockyArray,min_index_Nz_vel_block,max_index_Nz_vel_block,&
  Ny_local_block,Nz_local_block,Nx_local_block,&
  xh,yh,zh,focus,Pe,dt,polyConcDricWt,polyConcNeumWt,&
  CSRLapA,CSRLapJA,CSRLapIA,WeightLap,listrank_lap)
  
  implicit none
  
  integer, intent(in) :: Nx,Ny,Nz,Nx_local,Ny_local,Nz_local
  integer, intent(in) :: iny,inz,NProcY,NProcZ
  integer, intent(in) :: LagOrderLapX,LagOrderLapY,LagOrderLapZ,ElemLapCSRAlocal
  integer, intent(in) :: min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel
  integer, intent(in) :: min_index_Nz_vel,max_index_Nz_vel,local_length_Vel
  integer, intent(in) :: Nx7,L2,L3,L4,L5,L6,L7
  integer, intent(in) :: Block2,Block3,Block4,Block5,Block6,Block7
  integer, intent(in) :: Ny2_local,Nz2_local,Ny3_local,Nz3_local
  integer, intent(in) :: Ny4_local,Nz4_local,Ny5_local,Nz5_local
  integer, intent(in) :: Ny6_local,Nz6_local,Ny7_local,Nz7_local
  integer, dimension(1:NProcZ), intent(in) ::BlockyArray,min_index_Nz_vel_block,max_index_Nz_vel_block
  integer, dimension(1:NProcZ), intent(in) ::Ny_local_block,Nz_local_block,Nx_local_block
  real(8), dimension(1:Nx), intent(in) :: xh
  real(8), dimension(1:Ny), intent(in) :: yh
  real(8), dimension(1:Nz), intent(in) :: zh
  real(8), intent(in):: focus,Pe,dt,polyConcDricWt,polyConcNeumWt
  
  real(8), dimension(1:ElemLapCSRAlocal  ), intent(out) :: CSRLapA
  integer, dimension(1:ElemLapCSRAlocal  ), intent(out) :: CSRLapJA
  integer, dimension(1:local_length_Vel+1), intent(out) :: CSRLapIA
  real(8), dimension(1:local_length_Vel  ), intent(out) :: WeightLap
  integer, dimension(1:L2+L3+L4+L5+L6+L7 ), intent(inout) :: listrank_lap
  
  real(8), dimension(:), allocatable :: hx,hz
  real(8), dimension(:,:), allocatable :: LapCoeffX,LapCoeffXX,LapCoeffYY,LapCoeffZZ
  real(8), dimension(:,:), allocatable :: LapMatx,LapMaty,LapMatz
  integer, dimension(:,:), allocatable :: AddressMatx,AddressMaty,AddressMatz
  integer :: Add2,Add3,Add4,Add5,Add6,Add7
  integer :: bbLocal,i1,i2,i3,i1_local,i2_local,i3_local,ct,NLapy,NLapz,listrank_lap_len
  real(8) :: pi
  listrank_lap_len=L2+L3+L4+L5+L6+L7
  pi=datan(1.d0)*4.d0  
  allocate( hx(1:local_length_Vel),hz(1:local_length_Vel))
  hx=0.d0;hz=0.d0;  
  do i1=min_index_Nx_vel,max_index_Nx_vel!2,Nx-1
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bbLocal=i2_local+(i3_local-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local
        hx(bbLocal)=dsqrt(dsinh(xh(i1))**2+dsin(yh(i2))**2)*focus;
        hz(bbLocal)=dsinh(xh(i1))*dsin(yh(i2))*focus
      end do;
    end do;
  end do 
  
  allocate( LapCoeffX (1:Nx_local,1:LagOrderLapX+1) )
  allocate( LapCoeffXX(1:Nx_local,1:LagOrderLapX+1) )
  allocate( LapCoeffYY(1:Ny_local,1:LagOrderLapY+1) )
  allocate( LapCoeffZZ(1:Nz_local,1:LagOrderLapZ+1) )
  call Lagranged2dx2local(xh,Nx,LagOrderLapX,min_index_Nx_vel,max_index_Nx_vel,LapCoeffXX)
  call Lagranged2dy2local(yh,Ny,LagOrderLapY,min_index_Ny_vel,max_index_Ny_vel,LapCoeffYY)
  call Lagranged2dz2local(zh,Nz,LagOrderLapZ,min_index_Nz_vel,max_index_Nz_vel,LapCoeffZZ)
  
  call Lagrangeddxlocal  (xh,Nx,LagOrderLapX,min_index_Nx_vel,max_index_Nx_vel,LapCoeffX)

  allocate( AddressMatx(1:local_length_Vel,1:LagOrderLapX+1),LapMatx(1:local_length_Vel,1:LagOrderLapX+1))
  allocate( AddressMaty(1:local_length_Vel,1:LagOrderLapY+1),LapMaty(1:local_length_Vel,1:LagOrderLapY+1))
  allocate( AddressMatz(1:local_length_Vel,1:LagOrderLapZ+1),LapMatz(1:local_length_Vel,1:LagOrderLapZ+1))
  
  Add2=local_length_Vel
  Add3=local_length_Vel+L2
  Add4=local_length_Vel+L2+L3
  Add5=local_length_Vel+L2+L3+L4
  Add6=local_length_Vel+L2+L3+L4+L5
  Add7=local_length_Vel+L2+L3+L4+L5+L6
  listrank_lap=-1
  call LaplacianYLocal(LagOrderLapY,Ny_local,Nz_local,Ny,Nz,local_length_Vel,&
  min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  Ny2_local,Nz2_local,Ny3_local,Nz3_local,Add2,Add3,iny,NProcY,NProcZ,&
  Block2,Block3,listrank_lap_len,&
  BlockyArray,min_index_Nz_vel_block,max_index_Nz_vel_block,&
  Ny_local_block,Nz_local_block,Nx_local_block,&
  LapCoeffYY,hx,LapMaty,AddressMaty,listrank_lap)
  call LaplacianZLocal(LagOrderLapZ,Ny_local,Nz_local,Nz,local_length_Vel,&
  min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  Block4,Block5,listrank_lap_len,&
  Ny4_local,Nz4_local,Ny5_local,Nz5_local,Add4,Add5,&
  iny,inz,NProcY,&
  LapCoeffZZ,hz,LapMatz,AddressMatz,listrank_lap)
  listrank_lap(L2+L3+L4+L5   +1:L2+L3+L4+L5+L6   )=Block6
  listrank_lap(L2+L3+L4+L5+L6+1:L2+L3+L4+L5+L6+L7)=Block7
  call LaplacianXLocal(LagOrderLapX,Nx_local,Ny_local,Nz_local,Nx,local_length_Vel,&
  min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  Ny6_local,Nz6_local,Ny7_local,Nz7_local,Add6,Add7,Nx7,&
  LapCoeffXX,LapCoeffX,polyConcDricWt,polyConcNeumWt,hx,LapMatx,AddressMatx)
  
  deallocate( hx,hz,LapCoeffX,LapCoeffXX,LapCoeffYY,LapCoeffZZ)      
  WeightLap=1.d0
  ct=0
  CSRLapJA=0
  CSRLapIA(1)               =  1

  NLapy=LagOrderLapY/2
  NLapz=LagOrderLapZ/2
  do i1=min_index_Nx_vel,min(Nx-1,max_index_Nx_vel)
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bbLocal=i2_local+(i3_local-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local
        if (i1>1) then 
        if (Pe>1e-2) then 
        WeightLap(bbLocal)     = 1.d0-dt/Pe*(LapMatx(bbLocal,LagOrderLapX+1)+LapMaty(bbLocal,NLapy+1)+LapMatz(bbLocal,NLapz+1))
        CSRLapA(ct+1:ct+NLapy) =  -dt/Pe*LapMaty(bbLocal,1:NLapy)/WeightLap(bbLocal)
        CSRLapA(ct+NLapy+1)    =  1.d0
        CSRLapA(ct+NLapy+2:ct+LagOrderLapy+1) = &
        -dt/Pe*LapMaty(bbLocal,NLapy+2:LagOrderLapy+1)/WeightLap(bbLocal)
        CSRLapA(ct+LagOrderLapy+2:ct+LagOrderLapy+1+NLapz) = &
        -dt/Pe*LapMatz(bbLocal,1:NLapz)/WeightLap(bbLocal)
        CSRLapA(ct+LagOrderLapy+2+NLapz:ct+LagOrderLapy+LagOrderLapz+1)  = &
        -dt/Pe*LapMatz(bbLocal,NLapz+2:LagOrderLapz+1)/WeightLap(bbLocal)
        CSRLapA(ct+LagOrderLapy+LagOrderLapz+2:ct+LagOrderLapx+LagOrderLapy+LagOrderLapz+1)  = &
        -dt/Pe*LapMatx(bbLocal,1:LagOrderLapx)/WeightLap(bbLocal)

        else 
        WeightLap(bbLocal)     = (LapMatx(bbLocal,LagOrderLapX+1)+LapMaty(bbLocal,NLapy+1)+LapMatz(bbLocal,NLapz+1))
        CSRLapA(ct+1:ct+NLapy) =  LapMaty(bbLocal,1:NLapy)/WeightLap(bbLocal)
        CSRLapA(ct+NLapy+1)    =  1.d0
        CSRLapA(ct+NLapy+2:ct+LagOrderLapy+1) = &
        LapMaty(bbLocal,NLapy+2:LagOrderLapy+1)/WeightLap(bbLocal)
        CSRLapA(ct+LagOrderLapy+2:ct+LagOrderLapy+1+NLapz) = &
        LapMatz(bbLocal,1:NLapz)/WeightLap(bbLocal)
        CSRLapA(ct+LagOrderLapy+2+NLapz:ct+LagOrderLapy+LagOrderLapz+1)  = &
        LapMatz(bbLocal,NLapz+2:LagOrderLapz+1)/WeightLap(bbLocal)
        CSRLapA(ct+LagOrderLapy+LagOrderLapz+2:ct+LagOrderLapx+LagOrderLapy+LagOrderLapz+1)  = &
        LapMatx(bbLocal,1:LagOrderLapx)/WeightLap(bbLocal)

        endif
        
        CSRLapJA(ct+1:ct+LagOrderLapy+1)                      =  AddressMaty(bbLocal,1:LagOrderLapy+1)
        CSRLapJA(ct+LagOrderLapy+2:ct+LagOrderLapy+1+NLapz)   =  AddressMatz(bbLocal,1:NLapz)
        CSRLapJA(ct+LagOrderLapy+2+NLapz:ct+LagOrderLapy+LagOrderLapz+1) =  &
        AddressMatz(bbLocal,NLapz+2:LagOrderLapz+1)
        CSRLapJA(ct+LagOrderLapy+LagOrderLapz+2:ct+LagOrderLapx+LagOrderLapy+LagOrderLapz+1)  = &
        AddressMatx(bbLocal,1:LagOrderLapx)
        ct=ct+LagOrderLapx+LagOrderLapy+LagOrderLapz+1
        else 
        WeightLap(bbLocal)     = LapMatx(bbLocal,LagOrderLapX+1)
        CSRLapA (ct+1:ct+LagOrderLapx+1)  = LapMatx(bbLocal,1:LagOrderLapx+1)/WeightLap(bbLocal)
        CSRLapJA(ct+1:ct+LagOrderLapx+1)  = AddressMatx(bbLocal,1:LagOrderLapx+1)
        ct=ct+LagOrderLapx+1
        endif
        CSRLapIA(bbLocal+1) = ct+1
      end do; 
    end do; 
  end do 
  
  if (max_index_Nx_vel.eq.Nx)then 
    i1_local=Nx-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bbLocal=i2_local+(i3_local-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local
        CSRLapA (ct+1)   =  1.d0
        CSRLapJA(ct+1)   =  bbLocal
        ct=ct+1
        CSRLapIA(bbLocal+1) =  ct+1
      end do; 
    end do 
  endif  
  if (minval(CSRLapJA).lt.1) STOP 'CSRLapJA should not have non-positive elements LocalLaplacianOperator_conc'
  if (minval(CSRLapJA).ne.1) STOP 'CSRLapJA should have 1 as smallest elements LocalLaplacianOperator_conc'
  deallocate( AddressMatx,AddressMaty,AddressMatz )
  deallocate( LapMatx,LapMaty,LapMatz )
  
end subroutine LocalLaplacianOperator_conc

subroutine LocalDivergenceOperatorIndividual(&
  Nx,Ny,Nz,Nx_localPres,Ny_localPres,Nz_localPres,Nx_localVel,Ny_localVel,Nz_localVel,&
  LagOrderv2PX,LagOrderv2PY,LagOrderv2PZ,&
  min_index_Nx_vel,min_index_Ny_vel,max_index_Nx_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Nz_pres,max_index_Nz_pres,local_length_vel,local_length_Pres,&
  focus,xh,yh,zh,x,y,z,&
  Nx2_localVel,Nx2_localPres,Ny2_localVel,Ny3_localVel,Nz2_localVel,Nz3_localVel,NProcY,NProcZ,iny,&
  max_index_Nz_vel_block,min_index_Nz_vel_block,&
  Nx_local_block_vel,Ny_local_block_vel,Nz_local_block_vel,Nx_local_block_pres,&
  lagxhtox,lagdvldxonx,addxhtox,&
  lagyhtoy,lagdvldyony,addyhtoy,indz_addyhtoy,&
  lagzhtoz,lagdvldzonz,addzhtoz,AddressMatyVel2Pres,&
  lagdvldxonxh,addxhtoxh,lagdvldyonyh,lagdvldzonzh,addzhtozh,AddressMatyVel2Vel,&
  DxiDx1,DxiDx2,DxiDx3,DxiDx4,DxiDx5,DxiDx6,DxiDx7,DxiDx8,&
  DxiDx1_VG,DxiDx2_VG,DxiDx3_VG,DxiDx4_VG,DxiDx5_VG,DxiDx6_VG,DxiDx7_VG,DxiDx8_VG,&
  DxiDx1_VG_VelG,DxiDx2_VG_VelG,DxiDx3_VG_VelG,DxiDx4_VG_VelG,DxiDx5_VG_VelG,&
  DxiDx6_VG_VelG,DxiDx7_VG_VelG,DxiDx8_VG_VelG)
  implicit none

  integer, intent(in) :: Nx,Ny,Nz,Nx_localPres,Ny_localPres,Nz_localPres,Nx_localVel,Ny_localVel,Nz_localVel
  integer, intent(in) :: LagOrderv2PX,LagOrderv2PY,LagOrderv2PZ
  integer, intent(in) :: min_index_Nx_vel,min_index_Ny_vel,max_index_Nx_vel,max_index_Ny_vel
  integer, intent(in) :: min_index_Nz_vel,max_index_Nz_vel
  integer, intent(in) :: min_index_Nx_pres,max_index_Nx_pres,min_index_Ny_pres,max_index_Ny_pres
  integer, intent(in) :: min_index_Nz_pres,max_index_Nz_pres,local_length_vel,local_length_Pres
  real(8), intent(in) :: focus
  real(8), dimension(1:Nx  ), intent(in) :: xh
  real(8), dimension(1:Ny  ), intent(in) :: yh
  real(8), dimension(1:Nz  ), intent(in) :: zh
  real(8), dimension(1:Nx+1), intent(in) :: x
  real(8), dimension(1:Ny+1), intent(in) :: y
  real(8), dimension(1:Nz+1), intent(in) :: z

  integer, intent(in) ::  Nx2_localVel,Nx2_localPres,Ny2_localVel,Ny3_localVel,Nz2_localVel,Nz3_localVel,NProcY,NProcZ,iny
  integer, dimension(1:NProcZ), intent(in) :: max_index_Nz_vel_block,min_index_Nz_vel_block
  integer, dimension(1:NProcZ), intent(in) :: Nx_local_block_vel,Ny_local_block_vel,Nz_local_block_vel,Nx_local_block_pres

  real(8), dimension(1:Nx_localPres,1:LagOrderv2PX), intent(out) :: lagxhtox,lagdvldxonx
  integer, dimension(1:Nx_localPres,1:LagOrderv2PX), intent(out) :: addxhtox
  real(8), dimension(1:Ny_localPres,1:LagOrderv2PY), intent(out) :: lagyhtoy,lagdvldyony
  integer, dimension(1:Ny_localPres,1:LagOrderv2PY), intent(out) :: addyhtoy,indz_addyhtoy
  real(8), dimension(1:Nz_localPres,1:LagOrderv2PZ), intent(out) :: lagzhtoz,lagdvldzonz
  integer, dimension(1:Nz_localPres,1:LagOrderv2PZ), intent(out) :: addzhtoz
  integer, dimension(1:Nx_localPres*Ny_localPres*Nz_localVel,1:LagOrderv2PY), intent(out) :: AddressMatyVel2Pres

  real(8), dimension(1:Nx_localVel,1:LagOrderv2PX+1), intent(out) :: lagdvldxonxh
  integer, dimension(1:Nx_localVel,1:LagOrderv2PX+1), intent(out) :: addxhtoxh

  integer, dimension(1:Ny_localVel,1:LagOrderv2PY+1) :: addyhtoyh,indz_addyhtoyh
  real(8), dimension(1:Ny_localVel,1:LagOrderv2PY+1), intent(out) :: lagdvldyonyh
  integer, dimension(1:Nx_localVel*Ny_localVel*Nz_localVel,1:LagOrderv2PY+1), intent(out) :: AddressMatyVel2Vel

  real(8), dimension(1:Nz_localVel,1:LagOrderv2PZ+1), intent(out) :: lagdvldzonzh
  integer, dimension(1:Nz_localVel,1:LagOrderv2PZ+1), intent(out) :: addzhtozh


  real(8), dimension(1:local_length_Pres), intent(out) :: &
  DxiDx1,DxiDx2,DxiDx3,DxiDx4,DxiDx5,DxiDx6,DxiDx7,DxiDx8
  real(8), dimension(1:local_length_Pres), intent(out) :: &
  DxiDx1_VG,DxiDx2_VG,DxiDx3_VG,DxiDx4_VG,DxiDx5_VG,DxiDx6_VG,DxiDx7_VG,DxiDx8_VG

  real(8), dimension(1:local_length_vel), intent(out) :: &
  DxiDx1_VG_VelG,DxiDx2_VG_VelG,DxiDx3_VG_VelG,DxiDx4_VG_VelG,DxiDx5_VG_VelG,&
  DxiDx6_VG_VelG,DxiDx7_VG_VelG,DxiDx8_VG_VelG

  real(8) :: FFa
  integer :: i,j,k,bb,shift,ilocal,jlocal,klocal,Nelems_Old,Nelems_New,Nelems_Old_Block2

  call LagrangeVel2PresYLocalwithadd(y,yh,Ny,Ny_localPres,LagOrderv2PY,&
  min_index_Ny_pres,max_index_Ny_pres,lagyhtoy,lagdvldyony,addyhtoy,indz_addyhtoy)
  call LagrangeVel2VelYLocalwithadd(yh,Ny,Ny_localVel,LagOrderv2PY,&
  min_index_Ny_vel,max_index_Ny_vel,lagdvldyonyh,addyhtoyh,indz_addyhtoyh)

  Nelems_Old=Nx_localPres*Ny_localVel *Nz_localVel
  Nelems_New=Nx_localPres*Ny_localPres*Nz_localVel
  Nelems_Old_Block2=Nx2_localPres*Ny2_localVel*Nz2_localVel
  call GettingAddressForYInterpDiff(LagOrderv2PY,Ny_localVel,Ny_localPres,Nz_localVel,&
  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Nz_vel,max_index_Nz_vel,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Ny_vel,Nelems_Old_Block2,Ny2_localVel,Ny3_localVel,Nz2_localVel,Nz3_localVel,&
  max_index_Nz_vel_block,min_index_Nz_vel_block,Ny_local_block_vel,Nz_local_block_vel,Nx_local_block_pres,&
  addyhtoy,indz_addyhtoy,AddressMatyVel2Pres)

  Nelems_Old=Nx_localVel*Ny_localVel *Nz_localVel
  Nelems_New=Nx_localVel*Ny_localVel *Nz_localVel
  Nelems_Old_Block2=Nx2_localVel*Ny2_localVel*Nz2_localVel
  call GettingAddressForYInterpDiff(LagOrderv2PY+1,Ny_localVel,Ny_localVel,Nz_localVel,&
  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Nz_vel,max_index_Nz_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Ny_vel,Nelems_Old_Block2,Ny2_localVel,Ny3_localVel,Nz2_localVel,Nz3_localVel,&
  max_index_Nz_vel_block,min_index_Nz_vel_block,Ny_local_block_vel,Nz_local_block_vel,Nx_local_block_vel,&
  addyhtoyh,indz_addyhtoyh,AddressMatyVel2Vel)

  
  call LagrangeVel2PresZLocalwithadd(z,zh,Nz,Nz_localPres,LagOrderv2PZ,&
  min_index_Nz_pres,max_index_Nz_pres,lagzhtoz,lagdvldzonz,addzhtoz)
  call LagrangeVel2VelZLocalwithadd(zh,Nz,LagOrderv2PZ,Nz_localVel,&
  min_index_Nz_vel,max_index_Nz_vel,lagdvldzonzh,addzhtozh)

  if (max_index_Nx_pres.eq.Nx+1) shift=LagOrderv2PX/2
  if (max_index_Nx_pres.ne.Nx+1) shift=LagOrderv2PX
  call LagrangeVel2PresXLocalwithadd(x,xh,Nx,Nx_localPres,Nx_localVel,LagOrderv2PX,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Nx_vel,shift,&
  lagxhtox,lagdvldxonx,addxhtox)
  call LagrangeVel2VelXLocalwithadd(xh,Nx,Nx_localVel,LagOrderv2PX,&
  min_index_Nx_vel,max_index_Nx_vel,shift,lagdvldxonxh,addxhtoxh)


  DxiDx1=0.d0;DxiDx2=0.d0;DxiDx3=0.d0;DxiDx4=0.d0;
  DxiDx5=0.d0;DxiDx6=0.d0;DxiDx7=0.d0;DxiDx8=0.d0;
  DxiDx1_VG=0.d0;DxiDx2_VG=0.d0;DxiDx3_VG=0.d0;DxiDx4_VG=0.d0;
  DxiDx5_VG=0.d0;DxiDx6_VG=0.d0;DxiDx7_VG=0.d0;DxiDx8_VG=0.d0;
  do k=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
    klocal=k-min_index_Nz_pres+1
    do j=min_index_Ny_pres,max_index_Ny_pres;
      jlocal=j-min_index_Ny_pres+1
      do i=min_index_Nx_pres,max_index_Nx_pres
        ilocal=i-min_index_Nx_pres+1
        bb=jlocal+(klocal-1)*Ny_localPres+(ilocal-1)*Ny_localPres*Nz_localPres
        if (j.gt.1.and.j.lt.Ny+1) then
          FFa=(dsinh(x(i))**2+dsin(y(j))**2)*focus
          DxiDx1_VG(bb)=  dcosh(x(i))*dsin(y(j))*dcos(z(k))/FFa
          DxiDx2_VG(bb)=  dsinh(x(i))*dcos(y(j))*dcos(z(k))/FFa
          DxiDx3_VG(bb)=  -1.d0*dsin(z(k))/(focus*dsin(y(j))*dsinh(x(i)))
          DxiDx4_VG(bb)=  dcosh(x(i))*dsin(y(j))*dsin(z(k))/FFa
          DxiDx5_VG(bb)=  dsinh(x(i))*dcos(y(j))*dsin(z(k))/FFa
          DxiDx6_VG(bb)=        dcos(z(k))/(focus*dsin(y(j))*dsinh(x(i)))
          DxiDx7_VG(bb)=       dsinh(x(i))*dcos(y(j))/FFa
          DxiDx8_VG(bb)= -1.d0*dcosh(x(i))*dsin(y(j))/FFa
        else
          DxiDx2_VG(bb)=         dcos(y(j))*dcos(z(k))/(focus*dsinh(x(i)))
          DxiDx3_VG(bb)=  -1.d0*dsin(z(k))/(focus*dcos(y(j))*dsinh(x(i)))
          DxiDx5_VG(bb)=         dcos(y(j))*dsin(z(k))/(focus*dsinh(x(i)))
          DxiDx6_VG(bb)=         dcos(z(k))/(focus*dcos(y(j))*dsinh(x(i)))
          DxiDx7_VG(bb)=       dcos(y(j))/(focus*dsinh(x(i)))
        endif
        if (i.gt.1.and.i.lt.Nx+1)then
          DxiDx1(bb)= DxiDx1_VG(bb)
          DxiDx2(bb)= DxiDx2_VG(bb)
          DxiDx3(bb)= DxiDx3_VG(bb)
          DxiDx4(bb)= DxiDx4_VG(bb)
          DxiDx5(bb)= DxiDx5_VG(bb)
          DxiDx6(bb)= DxiDx6_VG(bb)
          DxiDx7(bb)= DxiDx7_VG(bb)
          DxiDx8(bb)= DxiDx8_VG(bb)
        endif
      enddo;
    enddo;
  enddo


  do k=min_index_Nz_vel,max_index_Nz_vel
    klocal=k-min_index_Nz_vel+1
    do j=min_index_Ny_vel,max_index_Ny_vel;
      jlocal=j-min_index_Ny_vel+1
      do i=min_index_Nx_vel,max_index_Nx_vel
        ilocal=i-min_index_Nx_vel+1
        bb=jlocal+(klocal-1)*Ny_localVel+(ilocal-1)*Ny_localVel*Nz_localVel
          FFa=(dsinh(xh(i))**2+dsin(yh(j))**2)*focus
          DxiDx1_VG_VelG(bb)=  dcosh(xh(i))*dsin(yh(j))*dcos(zh(k))/FFa
          DxiDx2_VG_VelG(bb)=  dsinh(xh(i))*dcos(yh(j))*dcos(zh(k))/FFa
          DxiDx3_VG_VelG(bb)=  -1.d0*dsin(zh(k))/(focus*dsin(yh(j))*dsinh(xh(i)))
          DxiDx4_VG_VelG(bb)=  dcosh(xh(i))*dsin(yh(j))*dsin(zh(k))/FFa
          DxiDx5_VG_VelG(bb)=  dsinh(xh(i))*dcos(yh(j))*dsin(zh(k))/FFa
          DxiDx6_VG_VelG(bb)=        dcos(zh(k))/(focus*dsin(yh(j))*dsinh(xh(i)))
          DxiDx7_VG_VelG(bb)=       dsinh(xh(i))*dcos(yh(j))/FFa
          DxiDx8_VG_VelG(bb)= -1.d0*dcosh(xh(i))*dsin(yh(j))/FFa
      enddo;
    enddo;
  enddo

end subroutine LocalDivergenceOperatorIndividual

subroutine LocalVelGradOperatoronPressure(&
  Nx,Ny,Nz,Nx_localPres,Ny_localPres,Nz_localPres,&
  LagOrderv2PX,LagOrderv2PY,LagOrderv2PZ,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Nz_pres,max_index_Nz_pres,local_length_Pres,&
  focus,x,y,z,&
  Nx2_localPres,Ny2_localpres,Ny3_localpres,Nz2_localpres,Nz3_localpres,NProcY,NProcZ,iny,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,&
  Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_pres,&
  lag_dveldx,add_dveldx,lag_dveldy,AddressMat_dveldy,lag_dveldz,add_dveldz)
  implicit none

  integer, intent(in) :: Nx,Ny,Nz,Nx_localPres,Ny_localPres,Nz_localPres
  integer, intent(in) :: LagOrderv2PX,LagOrderv2PY,LagOrderv2PZ
  integer, intent(in) :: min_index_Nx_pres,max_index_Nx_pres,min_index_Ny_pres,max_index_Ny_pres
  integer, intent(in) :: min_index_Nz_pres,max_index_Nz_pres,local_length_Pres
  real(8), intent(in) :: focus
  real(8), dimension(1:Nx+1), intent(in) :: x
  real(8), dimension(1:Ny+1), intent(in) :: y
  real(8), dimension(1:Nz+1), intent(in) :: z

  integer, intent(in) ::  Nx2_localPres,Ny2_localpres,Ny3_localpres,Nz2_localpres,Nz3_localpres,NProcY,NProcZ,iny
  integer, dimension(1:NProcZ), intent(in) :: max_index_Nz_pres_block,min_index_Nz_pres_block
  integer, dimension(1:NProcZ), intent(in) :: Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_pres

  real(8), dimension(1:Nx_localPres,1:LagOrderv2PX+1), intent(out) :: lag_dveldx
  integer, dimension(1:Nx_localPres,1:LagOrderv2PX+1), intent(out) :: add_dveldx
  real(8), dimension(1:Ny_localPres,1:LagOrderv2PY+1), intent(out) :: lag_dveldy
  integer, dimension(1:local_length_Pres,1:LagOrderv2PY+1), intent(out) :: AddressMat_dveldy
  real(8), dimension(1:Nz_localPres,1:LagOrderv2PZ+1), intent(out) :: lag_dveldz
  integer, dimension(1:Nz_localPres,1:LagOrderv2PZ+1), intent(out) :: add_dveldz

  integer, dimension(1:Ny_localPres,1:LagOrderv2PY+1) :: add_dveldy,indz_addyhtoy

  integer :: shift,Nelems_Old,Nelems_New,Nelems_Old_Block2

  call LagrangeVelgradonPresYLocalwithadd(y,Ny,Ny_localPres,LagOrderv2PY,&
  min_index_Ny_pres,max_index_Ny_pres,lag_dveldy,add_dveldy,indz_addyhtoy)
  Nelems_Old=Nx_localPres*Ny_localPres*Nz_localPres
  Nelems_New=Nx_localPres*Ny_localPres*Nz_localPres
  Nelems_Old_Block2=Nx2_localPres*Ny2_localPres*Nz2_localPres
  call GettingAddressForYInterpDiff(LagOrderv2PY+1,Ny_localpres,Ny_localPres,Nz_localpres,&
  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Ny_pres,Nelems_Old_Block2,Ny2_localpres,Ny3_localpres,Nz2_localpres,Nz3_localpres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_pres,&
  add_dveldy,indz_addyhtoy,AddressMat_dveldy)
  call LagrangeVelgradonPresZLocalwithadd(z,Nz,Nz_localPres,LagOrderv2PZ,&
  min_index_Nz_pres,max_index_Nz_pres,lag_dveldz,add_dveldz)
  if (max_index_Nx_pres.eq.Nx+1) shift=LagOrderv2PX/2
  if (max_index_Nx_pres.ne.Nx+1) shift=LagOrderv2PX
  call LagrangeVelgradonPresXLocalwithadd(x,Nx,Nx_localPres,LagOrderv2PX,&
  min_index_Nx_pres,max_index_Nx_pres,shift,lag_dveldx,add_dveldx)


end subroutine LocalVelGradOperatoronPressure

! ************************** Grad Operator on Velocity Grid**************************
subroutine LocalPressureElasticGradientOperatorIndividual(&
  Nx,Ny,Nz,Nx_localPres,Ny_localPres,Nz_localPres,Nx_localVel,Ny_localVel,Nz_localVel,&
  LagOrderP2VX,LagOrderP2VY,LagOrderP2VZ,&
  LagOrderE2VX,LagOrderE2VY,LagOrderE2VZ,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,local_length_Vel,&
  min_index_Nx_pres,min_index_Ny_pres,&
  min_index_Nz_pres,max_index_Nz_pres,&
  focus,xh,yh,zh,x,y,z,&
  Nx2_localVel,Ny2_localPres,Ny3_localPres,Nz2_localPres,Nz3_localPres,NProcY,NProcZ,iny,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,&
  Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_vel,&
  lagxtoxh,lagdpdxonxh,addxtoxh,&
  lagytoyh,lagdpdyonyh,&
  lagztozh,lagdpdzonzh,addztozh,AddressMatyPres2Vel,&
  lagxtoxh_elas,lagdEdxonxh_elas,addxtoxh_elas,&
  lagytoyh_elas,lagdEdyonyh_elas,&
  lagztozh_elas,lagdEdzonzh_elas,addztozh_elas,AddressMatyElast2Vel,&
  DxiDx1,DxiDx2,DxiDx3,DxiDx4,DxiDx5,DxiDx6,DxiDx7,DxiDx8)
  implicit none

  integer, intent(in) :: Nx,Ny,Nz,Nx_localPres,Ny_localPres,Nz_localPres,Nx_localVel,Ny_localVel,Nz_localVel
  integer, intent(in) :: LagOrderP2VX,LagOrderP2VY,LagOrderP2VZ
  integer, intent(in) :: LagOrderE2VX,LagOrderE2VY,LagOrderE2VZ
  integer, intent(in) :: min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel
  integer, intent(in) :: min_index_Nz_vel,max_index_Nz_vel,local_length_Vel
  integer, intent(in) :: min_index_Nx_pres,min_index_Ny_pres
  integer, intent(in) :: min_index_Nz_pres,max_index_Nz_pres
  real(8), intent(in) :: focus
  real(8), dimension(1:Nx), intent(in) :: xh
  real(8), dimension(1:Ny), intent(in) :: yh
  real(8), dimension(1:Nz), intent(in) :: zh
  real(8), dimension(1:Nx+1), intent(in) :: x
  real(8), dimension(1:Ny+1), intent(in) :: y
  real(8), dimension(1:Nz+1), intent(in) :: z

  integer, intent(in) ::  Nx2_localVel,Ny2_localPres,Ny3_localPres,Nz2_localPres,Nz3_localPres,NProcY,NProcZ,iny
  integer, dimension(1:NProcZ), intent(in) :: max_index_Nz_pres_block,min_index_Nz_pres_block
  integer, dimension(1:NProcZ), intent(in) :: Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_vel

  real(8), dimension(1:Nx_localVel  ,1:LagOrderP2VX), intent(out) :: lagxtoxh,lagdpdxonxh
  integer, dimension(1:Nx_localVel  ,1:LagOrderP2VX), intent(out) :: addxtoxh
  real(8), dimension(1:Ny_localVel  ,1:LagOrderP2VY), intent(out) :: lagytoyh,lagdpdyonyh
  real(8), dimension(1:Nz_localVel  ,1:LagOrderP2VZ), intent(out) :: lagztozh,lagdpdzonzh
  integer, dimension(1:Nz_localVel  ,1:LagOrderP2VZ), intent(out) :: addztozh
  integer, dimension(1:Nx_localVel*Ny_localVel*Nz_localPres,1:LagOrderP2VY), intent(out) :: AddressMatyPres2Vel

  real(8), dimension(1:Nx_localVel  ,1:LagOrderE2VX), intent(out) :: lagxtoxh_elas,lagdEdxonxh_elas
  integer, dimension(1:Nx_localVel  ,1:LagOrderE2VX), intent(out) :: addxtoxh_elas
  real(8), dimension(1:Ny_localVel  ,1:LagOrderE2VY), intent(out) :: lagytoyh_elas,lagdEdyonyh_elas
  real(8), dimension(1:Nz_localVel  ,1:LagOrderE2VZ), intent(out) :: lagztozh_elas,lagdEdzonzh_elas
  integer, dimension(1:Nz_localVel  ,1:LagOrderE2VZ), intent(out) :: addztozh_elas
  integer, dimension(1:Nx_localVel*Ny_localVel*Nz_localPres,1:LagOrderP2VY), intent(out) :: AddressMatyElast2Vel

  integer, dimension(:,:), allocatable :: addytoyh,indz_addytoyh
  integer, dimension(:,:), allocatable :: addytoyh_elas,indz_addytoyh_elas

  real(8), dimension(1:local_length_Vel), intent(out) :: &
  DxiDx1,DxiDx2,DxiDx3,DxiDx4,DxiDx5,DxiDx6,DxiDx7,DxiDx8

  real(8) :: FFa
  integer :: i,j,k,bb,shift,ilocal,jlocal,klocal,Nelems_Old,Nelems_New,Nelems_Old_Block2

  allocate(addytoyh(1:Ny_localVel  ,1:LagOrderP2VY),indz_addytoyh(1:Ny_localVel  ,1:LagOrderP2VY))
  allocate(addytoyh_elas(1:Ny_localVel  ,1:LagOrderE2VY),indz_addytoyh_elas(1:Ny_localVel  ,1:LagOrderE2VY))
  call LagrangePres2VelYLocalwithadd(y,yh,Ny,Ny_localVel,LagOrderP2VY,&
  min_index_Ny_vel,max_index_Ny_vel,lagytoyh,lagdpdyonyh,addytoyh,indz_addytoyh)
  call LagrangePres2VelYLocalwithadd(y,yh,Ny,Ny_localVel,LagOrderE2VY,&
  min_index_Ny_vel,max_index_Ny_vel,lagytoyh_elas,lagdEdyonyh_elas,addytoyh_elas,indz_addytoyh_elas)

  Nelems_Old=Nx_localVel*Ny_localPres*Nz_localPres
  Nelems_New=Nx_localVel*Ny_localVel *Nz_localPres
  Nelems_Old_Block2=Nx2_localVel*Ny2_localPres*Nz2_localPres

  call GettingAddressForYInterpDiff(LagOrderP2VY,Ny_localPres,Ny_localVel,Nz_localPres,&
  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Ny_pres,Nelems_Old_Block2,Ny2_localpres,Ny3_localpres,Nz2_localpres,Nz3_localpres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_vel,&
  addytoyh,indz_addytoyh,AddressMatyPres2Vel)
  call GettingAddressForYInterpDiff(LagOrderE2VY,Ny_localPres,Ny_localVel,Nz_localPres,&
  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Ny_pres,Nelems_Old_Block2,Ny2_localpres,Ny3_localpres,Nz2_localpres,Nz3_localpres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_vel,&
  addytoyh_elas,indz_addytoyh_elas,AddressMatyElast2Vel)

  deallocate(addytoyh,indz_addytoyh,addytoyh_elas,indz_addytoyh_elas)
  call LagrangePres2VelZLocalwithadd(z,zh,Nz,Nz_localVel,LagOrderP2VZ,&
  min_index_Nz_vel,max_index_Nz_vel,lagztozh,lagdpdzonzh,addztozh)
  call LagrangePres2VelZLocalwithadd(z,zh,Nz,Nz_localVel,LagOrderE2VZ,&
  min_index_Nz_vel,max_index_Nz_vel,lagztozh_elas,lagdEdzonzh_elas,addztozh_elas)

  if (max_index_Nx_vel.eq.Nx) shift=LagOrderP2VX/2
  if (max_index_Nx_vel.ne.Nx) shift=LagOrderP2VX
  call LagrangePres2VelXLocalwithadd(x,xh,Nx,Nx_localVel,Nx_localPres,LagOrderP2VX,&
  min_index_Nx_pres,min_index_Nx_vel,max_index_Nx_vel,shift,&
  lagxtoxh,lagdpdxonxh,addxtoxh)
  if (max_index_Nx_vel.eq.Nx) shift=LagOrderE2VX/2
  if (max_index_Nx_vel.ne.Nx) shift=LagOrderE2VX
  call LagrangeElast2VelXLocalwithadd(x,xh,Nx,Nx_localVel,Nx_localPres,LagOrderE2VX,&
  min_index_Nx_pres,min_index_Nx_vel,max_index_Nx_vel,shift,&
  lagxtoxh_elas,lagdEdxonxh_elas,addxtoxh_elas)

  do i=min_index_Nx_vel,max_index_Nx_vel
    ilocal=i-min_index_Nx_vel+1
    do k=min_index_Nz_vel,max_index_Nz_vel
      klocal=k-min_index_Nz_vel+1
      do j=min_index_Ny_vel,max_index_Ny_vel
        jlocal=j-min_index_Ny_vel+1
        bb=jlocal+(klocal-1)*Ny_localVel+(ilocal-1)*Ny_localVel*Nz_localVel
        FFa=(dsinh(xh(i))**2+dsin(yh(j))**2)*focus
        DxiDx1(bb)=  dcosh(xh(i))*dsin(yh(j))*dcos(zh(k))/FFa
        DxiDx2(bb)=  dsinh(xh(i))*dcos(yh(j))*dcos(zh(k))/FFa
        DxiDx3(bb)=  -1.d0*dsin(zh(k))/(focus*dsin(yh(j))*dsinh(xh(i)))
        DxiDx4(bb)=  dcosh(xh(i))*dsin(yh(j))*dsin(zh(k))/FFa
        DxiDx5(bb)=  dsinh(xh(i))*dcos(yh(j))*dsin(zh(k))/FFa
        DxiDx6(bb)=       dcos(zh(k))/(focus*dsin(yh(j))*dsinh(xh(i)))
        DxiDx7(bb)=       dsinh(xh(i))*dcos(yh(j))/FFa
        DxiDx8(bb)= -1.d0*dcosh(xh(i))*dsin(yh(j))/FFa
      enddo;
    enddo;
  enddo

end subroutine LocalPressureElasticGradientOperatorIndividual


subroutine LocalElastConvOperatorIndividual(Nx_localPres,Nx_localElast,Ny_localPres,Nz_localPres,Nx,Nxinternal,&
  Ny,Nz,NProcY,NProcZ,iny,&
  LagOrderElastX,LagOrderElastY,LagOrderElastZ,&
  local_length_Pres,local_length_Elast_lin,min_index_Nx_pres,max_index_Nx_pres,&
  min_index_Nx_elast,max_index_Nx_elast,&
  min_index_Ny_pres,max_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres,&
  Nx2_localPres,Nx2_localElast,Ny2_localPres,Nz2_localPres,Ny3_localPres,Nz3_localPres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,&
  Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_pres,Nx_local_block_elast,&
  x,xall,y,z,&
  dljdxPve,dljdxNve,add_dljdxPve,add_dljdxNve,dljdyPve,dljdyNve,&
  AddressElasConvdljdyPve,AddressElasConvdljdyNve,&
  AddressElasLinearConvdljdyPve,AddressElasLinearConvdljdyNve,&
  dljdyElastConvEven,add_ljdyElastConvEven,indz_ljdyElastConvEven,&
  dljdzPve,dljdzNve,add_dljdzPve,add_dljdzNve,&
  dljdxInternalPve,dljdxInternalNve,add_dljdxInternalPve,add_dljdxInternalNve)

  implicit none
  integer, intent(in) :: Nx_localPres,Nx_localElast,Ny_localPres,Nz_localPres,Nx,Nxinternal,&
  Ny,Nz,NProcY,NProcZ,iny
  integer, intent(in) :: LagOrderElastX,LagOrderElastY,LagOrderElastZ
  integer, intent(in) :: local_length_Pres,local_length_Elast_lin,min_index_Nx_pres,max_index_Nx_pres
  integer, intent(in) :: min_index_Nx_elast,max_index_Nx_elast
  integer, intent(in) :: min_index_Ny_pres,max_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres!
  integer, intent(in) :: Nx2_localPres,Nx2_localElast,Ny2_localPres,Nz2_localPres,Ny3_localPres,Nz3_localPres
  integer, dimension(1:NProcZ), intent(in) :: max_index_Nz_pres_block,min_index_Nz_pres_block,&
  Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_pres,Nx_local_block_elast

  real(8), dimension(1:Nx+1), intent(in) :: x
  real(8), dimension(1:Nx+1+Nxinternal), intent(in) :: xall
  real(8), dimension(1:Ny+1), intent(in) :: y
  real(8), dimension(1:Nz+1), intent(in) :: z

  real(8), dimension(1:Nx_localPres,1:LagOrderElastX), intent(out) :: dljdxPve,dljdxNve
  integer, dimension(1:Nx_localPres,1:LagOrderElastX), intent(out) :: add_dljdxPve,add_dljdxNve
  real(8), dimension(1:Nx_localElast,1:LagOrderElastX), intent(out) :: dljdxInternalPve,dljdxInternalNve
  integer, dimension(1:Nx_localElast,1:LagOrderElastX), intent(out) :: add_dljdxInternalPve,add_dljdxInternalNve

  real(8), dimension(1:Ny_localPres,1:LagOrderElastY), intent(out) :: dljdyPve,dljdyNve
  integer, dimension(1:local_length_Pres,1:LagOrderElastY), intent(out) :: AddressElasConvdljdyPve,AddressElasConvdljdyNve
  integer, dimension(1:local_length_Elast_lin,1:LagOrderElastY), intent(out) :: AddressElasLinearConvdljdyPve
  integer, dimension(1:local_length_Elast_lin,1:LagOrderElastY), intent(out) :: AddressElasLinearConvdljdyNve

  real(8), dimension(1:2,1:LagOrderElastY+1), intent(out) :: dljdyElastConvEven
  integer, dimension(1:2,1:LagOrderElastY+1), intent(out) :: add_ljdyElastConvEven,indz_ljdyElastConvEven

  real(8), dimension(1:Nz_localPres,1:LagOrderElastZ), intent(out) :: dljdzPve,dljdzNve
  integer, dimension(1:Nz_localPres,1:LagOrderElastZ), intent(out) :: add_dljdzPve,add_dljdzNve

  integer, dimension(1:Ny_localPres,1:LagOrderElastY) :: add_dljdyPve,add_dljdyNve
  integer, dimension(1:Ny_localPres,1:LagOrderElastY):: indz_dljdyPve,indz_dljdyNve

  real(8), dimension(:,:),allocatable :: dljdyElastConvEventemp
  integer, dimension(:,:),allocatable :: add_ljdyElastConvEventemp,indz_ljdyElastConvEventemp

  integer :: PUshift,leftshift,rightshift


  leftshift=1;rightshift=1

  call LagrangeHOUCddylocal_indiv(y,Ny,Ny_localPres,LagOrderElastY,&
  min_index_Ny_pres,max_index_Ny_pres,leftshift ,0,0,dljdyPve,add_dljdyPve,indz_dljdyPve)
  call LagrangeHOUCddylocal_indiv(y,Ny,Ny_localPres,LagOrderElastY,&
  min_index_Ny_pres,max_index_Ny_pres,0,rightshift,0,dljdyNve,add_dljdyNve,indz_dljdyNve)
  call GettingAddressForYInterpDiff(LagOrderElastY,Ny_localPres,Ny_localPres,Nz_localPres,&
  local_length_Pres,Nz,local_length_Pres,NProcY,NProcZ,iny,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Ny_pres,Nx2_localPres*Ny2_localPres*Nz2_localPres,Ny2_localPres,Ny3_localPres,Nz2_localPres,Nz3_localPres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_pres,&
  add_dljdyPve,indz_dljdyPve,AddressElasConvdljdyPve)
  call GettingAddressForYInterpDiff(LagOrderElastY,Ny_localPres,Ny_localPres,Nz_localPres,&
  local_length_Pres,Nz,local_length_Pres,NProcY,NProcZ,iny,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Ny_pres,Nx2_localPres*Ny2_localPres*Nz2_localPres,Ny2_localPres,Ny3_localPres,Nz2_localPres,Nz3_localPres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_pres,&
  add_dljdyNve,indz_dljdyNve,AddressElasConvdljdyNve)

  call GettingAddressForYInterpDiff(LagOrderElastY,Ny_localPres,Ny_localPres,Nz_localPres,&
  local_length_Elast_lin,Nz,local_length_Elast_lin,NProcY,NProcZ,iny,&
  min_index_Nx_elast,max_index_Nx_elast,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Ny_pres,Nx2_localElast*Ny2_localPres*Nz2_localPres,Ny2_localPres,Ny3_localPres,Nz2_localPres,Nz3_localPres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_elast,&
  add_dljdyPve,indz_dljdyPve,AddressElasLinearConvdljdyPve)
  call GettingAddressForYInterpDiff(LagOrderElastY,Ny_localPres,Ny_localPres,Nz_localPres,&
  local_length_Elast_lin,Nz,local_length_Elast_lin,NProcY,NProcZ,iny,&
  min_index_Nx_elast,max_index_Nx_elast,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Ny_pres,Nx2_localElast*Ny2_localPres*Nz2_localPres,Ny2_localPres,Ny3_localPres,Nz2_localPres,Nz3_localPres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_elast,&
  add_dljdyNve,indz_dljdyNve,AddressElasLinearConvdljdyNve)

  call LagrangeHOUCddzlocal_indiv(z,Nz,Nz_localPres,LagOrderElastZ,&
  min_index_Nz_pres,max_index_Nz_pres,leftshift ,0,dljdzPve,add_dljdzPve)
  call LagrangeHOUCddzlocal_indiv(z,Nz,Nz_localPres,LagOrderElastZ,&
  min_index_Nz_pres,max_index_Nz_pres,0,rightshift,dljdzNve,add_dljdzNve)

  if (max_index_Nx_pres.eq.Nx+1) PUshift=LagOrderElastX/2
  if (max_index_Nx_pres.ne.Nx+1) PUshift=LagOrderElastX
  call LagrangeHOUCddxlocal_indiv(x,Nx,Nx_localPres,LagOrderElastX,leftshift ,0,PUshift,&
  min_index_Nx_pres,max_index_Nx_pres,dljdxPve,add_dljdxPve)
  call LagrangeHOUCddxlocal_indiv(x,Nx,Nx_localPres,LagOrderElastX,0,rightshift,PUshift,&
  min_index_Nx_pres,max_index_Nx_pres,dljdxNve,add_dljdxNve)
  call LagrangeHOUCddxlocal_indiv_internal(xall,Nx+Nxinternal,Nx_localElast,LagOrderElastX,leftshift ,0,PUshift,&
    min_index_Nx_elast,max_index_Nx_elast,dljdxInternalPve,add_dljdxInternalPve)
  call LagrangeHOUCddxlocal_indiv_internal(xall,Nx+Nxinternal,Nx_localElast,LagOrderElastX,0,rightshift,PUshift,&
    min_index_Nx_elast,max_index_Nx_elast,dljdxInternalNve,add_dljdxInternalNve)

  ! This won't require any shifting etc. because this will be invoked on
  ! singular axis with all the required points within the subdomain
  if (iny.eq.1.or.iny.eq.NProcY) then
    allocate(dljdyElastConvEventemp(1:Ny+1,1:LagOrderElastY+1))
    allocate(add_ljdyElastConvEventemp(1:Ny+1,1:LagOrderElastY+1))
    allocate(indz_ljdyElastConvEventemp(1:Ny+1,1:LagOrderElastY+1))

    call LagrangeHOUCddylocal_indiv(y,Ny,Ny+1,LagOrderElastY,&
    1,Ny+1,1,1,1,dljdyElastConvEventemp,&
    add_ljdyElastConvEventemp,indz_ljdyElastConvEventemp)

    dljdyElastConvEven(1,1:LagOrderElastY+1)=dljdyElastConvEventemp(1,1:LagOrderElastY+1)
    dljdyElastConvEven(2,1:LagOrderElastY+1)=dljdyElastConvEventemp(Ny+1,1:LagOrderElastY+1)
    add_ljdyElastConvEven(1,1:LagOrderElastY+1)=add_ljdyElastConvEventemp(1,1:LagOrderElastY+1)
    add_ljdyElastConvEven(2,1:LagOrderElastY+1)=add_ljdyElastConvEventemp(Ny+1,1:LagOrderElastY+1)
    add_ljdyElastConvEven=add_ljdyElastConvEven-min_index_Ny_pres+1
    indz_ljdyElastConvEven(1,1:LagOrderElastY+1)=indz_ljdyElastConvEventemp(1,1:LagOrderElastY+1)
    indz_ljdyElastConvEven(2,1:LagOrderElastY+1)=indz_ljdyElastConvEventemp(Ny+1,1:LagOrderElastY+1)

    deallocate(dljdyElastConvEventemp,add_ljdyElastConvEventemp,indz_ljdyElastConvEventemp)
  endif
end subroutine LocalElastConvOperatorIndividual

subroutine LocalconcOperatorIndividual(Nxloc,Nyloc,Nzloc,Nx,Ny,Nz,NProcY,NProcZ,iny,&
  LagOrderElastX,LagOrderElastY,LagOrderElastZ,&
  local_length_vel,min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel,&
  Nx2_localVel,Ny2_localVel,Nz2_localVel,Ny3_localVel,Nz3_localVel,&
  max_index_Nz_vel_block,min_index_Nz_vel_block,&
  Ny_local_block_vel,Nz_local_block_vel,Nx_local_block_vel,&
  xh,yh,zh,&
  dljdxPve,dljdxNve,add_dljdxPve,add_dljdxNve,dljdyPve,dljdyNve,&
  AddressElasConvdljdyPve,AddressElasConvdljdyNve,&
  dljdzPve,dljdzNve,add_dljdzPve,add_dljdzNve)
  
  implicit none
  integer, intent(in) :: Nxloc,Nyloc,Nzloc,Nx,Ny,Nz,NProcY,NProcZ,iny
  integer, intent(in) :: LagOrderElastX,LagOrderElastY,LagOrderElastZ
  integer, intent(in) :: local_length_vel,min_index_Nx_vel,max_index_Nx_vel
  integer, intent(in) :: min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel
  integer, intent(in) :: Nx2_localVel,Ny2_localVel,Nz2_localVel,Ny3_localVel,Nz3_localVel
  integer, dimension(1:NProcZ), intent(in) :: max_index_Nz_vel_block,min_index_Nz_vel_block,&
  Ny_local_block_vel,Nz_local_block_vel,Nx_local_block_vel
  
  real(8), dimension(1:Nx), intent(in) :: xh
  real(8), dimension(1:Ny), intent(in) :: yh
  real(8), dimension(1:Nz), intent(in) :: zh
  
  real(8), dimension(1:Nxloc,1:LagOrderElastX), intent(out) :: dljdxPve,dljdxNve
  integer, dimension(1:Nxloc,1:LagOrderElastX), intent(out) :: add_dljdxPve,add_dljdxNve
  
  real(8), dimension(1:Nyloc,1:LagOrderElastY), intent(out) :: dljdyPve,dljdyNve
  integer, dimension(1:local_length_vel,1:LagOrderElastY), intent(out) :: AddressElasConvdljdyPve,AddressElasConvdljdyNve
  
  real(8), dimension(1:Nzloc,1:LagOrderElastZ), intent(out) :: dljdzPve,dljdzNve
  integer, dimension(1:Nzloc,1:LagOrderElastZ), intent(out) :: add_dljdzPve,add_dljdzNve
  
  integer, dimension(1:Nyloc,1:LagOrderElastY) :: add_dljdyPve,add_dljdyNve
  integer, dimension(1:Nyloc,1:LagOrderElastY):: indz_dljdyPve,indz_dljdyNve

  integer :: PUshift,leftshift,rightshift
  leftshift=1;rightshift=1
  
  call LagrangeHOUCddylocal_conc(yh,Ny,Nyloc,LagOrderElastY,&
  min_index_Ny_vel,max_index_Ny_vel,leftshift ,0,0,dljdyPve,add_dljdyPve,indz_dljdyPve)
  call LagrangeHOUCddylocal_conc(yh,Ny,Nyloc,LagOrderElastY,&
  min_index_Ny_vel,max_index_Ny_vel,0,rightshift,0,dljdyNve,add_dljdyNve,indz_dljdyNve)
  call GettingAddressForYInterpDiff(LagOrderElastY,Nyloc,Nyloc,Nzloc,&
  local_length_vel,Nz,local_length_vel,NProcY,NProcZ,iny,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Nz_vel,max_index_Nz_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Ny_vel,Nx2_localVel*Ny2_localVel*Nz2_localVel,Ny2_localVel,Ny3_localVel,Nz2_localVel,Nz3_localVel,&
  max_index_Nz_vel_block,min_index_Nz_vel_block,Ny_local_block_vel,Nz_local_block_vel,Nx_local_block_vel,&
  add_dljdyPve,indz_dljdyPve,AddressElasConvdljdyPve)
  call GettingAddressForYInterpDiff(LagOrderElastY,Nyloc,Nyloc,Nzloc,&
  local_length_vel,Nz,local_length_vel,NProcY,NProcZ,iny,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Nz_vel,max_index_Nz_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Ny_vel,Nx2_localVel*Ny2_localVel*Nz2_localVel,Ny2_localVel,Ny3_localVel,Nz2_localVel,Nz3_localVel,&
  max_index_Nz_vel_block,min_index_Nz_vel_block,Ny_local_block_vel,Nz_local_block_vel,Nx_local_block_vel,&
  add_dljdyNve,indz_dljdyNve,AddressElasConvdljdyNve)  
  
  call LagrangeHOUCddzlocal_conc(zh,Nz,Nzloc,LagOrderElastZ,&
  min_index_Nz_vel,max_index_Nz_vel,leftshift ,0,dljdzPve,add_dljdzPve)
  call LagrangeHOUCddzlocal_conc(zh,Nz,Nzloc,LagOrderElastZ,&
  min_index_Nz_vel,max_index_Nz_vel,0,rightshift,dljdzNve,add_dljdzNve)
  
  if (max_index_Nx_vel.eq.Nx) PUshift=LagOrderElastX/2
  if (max_index_Nx_vel.ne.Nx) PUshift=LagOrderElastX
  call LagrangeHOUCddxlocal_conc(xh,Nx,Nxloc,LagOrderElastX,leftshift ,0,PUshift,&
  min_index_Nx_Vel,max_index_Nx_Vel,dljdxPve,add_dljdxPve)  
  call LagrangeHOUCddxlocal_conc(xh,Nx,Nxloc,LagOrderElastX,0,rightshift,PUshift,&
  min_index_Nx_Vel,max_index_Nx_Vel,dljdxNve,add_dljdxNve)
  
end subroutine LocalconcOperatorIndividual

subroutine DiscreteElements(Ny,Nz,Nyloc,Nzloc,NyLocPres,NzLocPres,&
  min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel,&
  min_index_Ny_pres,max_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres,&
  Asratio,yh,zh,y,z,SurfaceElementForPressure,SurfaceElementForVelocity,&
  pdotn_integ_x,pdotn_integ_y,pdotn_integ_z)
  implicit none
  integer, intent(in) :: Ny,Nz,Nyloc,Nzloc,NyLocPres,NzLocPres,&
    min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel,&
    min_index_Ny_pres,max_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres
  real(8), intent(in) :: Asratio
  real(8), dimension(1:Ny),intent(in) :: yh
  real(8), dimension(1:Nz),intent(in) :: zh
  real(8), dimension(1:Ny+1),intent(in) :: y
  real(8), dimension(1:Nz+1),intent(in) :: z
  real(8), dimension(1:NylocPres*NzlocPres), intent(out) ::  SurfaceElementForPressure,&
  pdotn_integ_x,pdotn_integ_y,pdotn_integ_z
  real(8), dimension(1:Nyloc*Nzloc), intent(out) ::  SurfaceElementForVelocity

  integer :: i2,i3,jlocal,klocal,bb
  real(8) :: g,ychos,zchos,tanarg,Term1,Term2,dz
  real(8) :: Term1_x,Term1_y,Term1_z,Term2_x,Term2_y,Term2_z

  SurfaceElementForVelocity=0.d0
  do i3=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel) ! 1 and Nz are same points, so dont want to repeat the addition
    klocal=i3-min_index_Nz_vel+1
    do i2=min_index_Ny_vel,max_index_Ny_vel
    jlocal=i2-min_index_Ny_vel+1
    bb=jlocal+(klocal-1)*Nyloc
    dz=z(i3+1)-z(i3)
    if(i3.eq.1) dz=z(2)*2.d0 ! Takes care of periodicity
    ychos=y(i2)
    g=dsqrt(1.d0+Asratio**2+(1.d0-Asratio**2)*dcos(2.d0*ychos))
    tanarg=dcos(ychos)*dsqrt(2.d0*(Asratio**2-1.d0))/g
    Term1=-0.5d0*Asratio**2/dsqrt(Asratio**2-1)*datan( tanarg )-1.d0*dcos(ychos)*g/dsqrt(8.d0)
    ychos=y(i2+1)
    g=dsqrt(1.d0+Asratio**2+(1.d0-Asratio**2)*dcos(2.d0*ychos))
    tanarg=dcos(ychos)*dsqrt(2.d0*(Asratio**2-1.d0))/g
    Term2=-0.5d0*Asratio**2/dsqrt(Asratio**2-1)*datan( tanarg )-1.d0*dcos(ychos)*g/dsqrt(8.d0)
    SurfaceElementForVelocity(bb)=dz*(Term2-Term1)
    enddo;
  enddo;

  SurfaceElementForPressure=0.d0;pdotn_integ_x=0.d0;pdotn_integ_y=0.d0;pdotn_integ_z=0.d0
  do i3=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres);do i2=min_index_Ny_pres,max_index_Ny_pres
    klocal=i3-min_index_Nz_pres+1;
    jlocal=i2-min_index_Ny_pres+1
    bb=jlocal+(klocal-1)*NyLocPres
    dz=zh(i3)-zh(i3-1)
    if (i2.gt.1)  then
    ychos=yh(i2-1)
    else ! if we are at the singular axis, the element would have to be a curvilinear triangle instead of quadrilateral.
         ! The point on singular axis is a pressure point (y), not velocity point (yh).
    ychos=y(1)
    endif
    g=dsqrt(1.d0+Asratio**2+(1.d0-Asratio**2)*dcos(2.d0*ychos))
    tanarg=dcos(ychos)*dsqrt(2.d0*(Asratio**2-1.d0))/g
    Term1=-0.5d0*Asratio**2/dsqrt(Asratio**2-1)*datan( tanarg )-1.d0*dcos(ychos)*g/dsqrt(8.d0)
    zchos=zh(i3-1)
    Term1_x= 0.5d0*Asratio*dsin(zchos)*(ychos-dsin(ychos)*dcos(ychos))
    Term1_y= 0.25d0*Asratio*dcos(zchos)*(-2.d0*ychos+dsin(2.d0*ychos))
    Term1_z=-0.5d0*Asratio*zchos*dcos(ychos)**2

    if (i2.lt.Ny+1) then
    ychos=yh(i2)
    else ! if we are at the singular axis, the element would have to be a curvilinear triangle instead of quadrilateral.
         ! The point on singular axis is a pressure point (y), not velocity point (yh).
    ychos=y(Ny+1)
    endif
    g=dsqrt(1.d0+Asratio**2+(1.d0-Asratio**2)*dcos(2.d0*ychos))
    tanarg=dcos(ychos)*dsqrt(2.d0*(Asratio**2-1.d0))/g
    Term2=-0.5d0*Asratio**2/dsqrt(Asratio**2-1)*datan( tanarg )-1.d0*dcos(ychos)*g/dsqrt(8.d0)
    SurfaceElementForPressure(bb)=dz*(Term2-Term1)

    zchos=zh(i3)
    Term2_x= 0.5d0*Asratio*dsin(zchos)*(ychos-dsin(ychos)*dcos(ychos))
    Term2_y= 0.25d0*Asratio*dcos(zchos)*(-2.d0*ychos+dsin(2.d0*ychos))
    Term2_z=-0.5d0*Asratio*zchos*dcos(ychos)**2

    pdotn_integ_x(bb)=Term2_x-Term1_x
    pdotn_integ_y(bb)=Term2_y-Term1_y
    pdotn_integ_z(bb)=Term2_z-Term1_z
  enddo;enddo;

end subroutine DiscreteElements

subroutine GaussIntegratorWeightsIndividual(&
  Nx,Nxinternal,Ny,Nz,Ng,Ng2,LagOrderE2VX,LagOrderE2VY,LagOrderE2VZ,&
  Nx_localPres,Ny_localPres,Nz_localPres,Nx_localVel,Ny_localVel,Nz_localVel,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,local_length_Vel,&
  min_index_Nx_pres,min_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres,&
  x_gauss,weight_gauss,&
  x_gauss2,weight_gauss2,&
  focus,x,xall,y,z,&
  Nx2_localVel,Ny2_localPres,Ny3_localPres,Nz2_localPres,Nz3_localPres,NProcY,NProcZ,iny,inx,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,&
  Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_vel,&
  lj_gauss_x,lj_gauss_x2,lj_gauss_x_address,lj_gauss_x_part,lj_gauss_x_part2,lj_gauss_x_part_address,&
  lj_gauss_y,lj_gauss_y2,AddressMatylj_gauss_y,AddressMatylj_gauss_y_surf,AddressMatylj_gauss_yParticle,&
  lj_gauss_z,lj_gauss_z2,lj_gauss_z_address,&
  VolumeElement,VolumeElementInternal,lineElement)
  implicit none
  integer, intent(in) :: Nx,Nxinternal,Ny,Nz,Ng,Ng2,LagOrderE2VX,LagOrderE2VY,LagOrderE2VZ
  integer, intent(in) :: Nx_localPres,Ny_localPres,Nz_localPres,Nx_localVel,Ny_localVel,Nz_localVel
  integer, intent(in) :: min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel
  integer, intent(in) :: min_index_Nz_vel,max_index_Nz_vel,local_length_Vel
  integer, intent(in) :: min_index_Nx_pres,min_index_Ny_pres
  integer, intent(in) :: min_index_Nz_pres,max_index_Nz_pres
  real(8), intent(in) :: focus
  real(8), dimension(1:Ng),intent(in) :: x_gauss,weight_gauss
  real(8), dimension(1:Ng2),intent(in) :: x_gauss2,weight_gauss2
  real(8), dimension(1:Nx+1), intent(in) :: x
  real(8), dimension(1:Nx+Nxinternal+1), intent(in) :: xall
  real(8), dimension(1:Ny+1), intent(in) :: y
  real(8), dimension(1:Nz+1), intent(in) :: z
  integer, intent(in) ::  Nx2_localVel,Ny2_localPres,Ny3_localPres,Nz2_localPres,Nz3_localPres,NProcY,NProcZ,iny,inx
  integer, dimension(1:NProcZ), intent(in) :: max_index_Nz_pres_block,min_index_Nz_pres_block
  integer, dimension(1:NProcZ), intent(in) :: Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_vel

  integer, dimension(1:NProcZ) :: Nx_local_block_Internal

  real(8), dimension(1:Nx_localVel,1:LagOrderE2VX), intent(out) ::  lj_gauss_x,lj_gauss_x2
  integer, dimension(1:Nx_localVel,1:LagOrderE2VX), intent(out) ::  lj_gauss_x_address
  real(8), dimension(1:Nxinternal,1:LagOrderE2VX), intent(out) ::  lj_gauss_x_part,lj_gauss_x_part2
  integer, dimension(1:Nxinternal,1:LagOrderE2VX), intent(out) ::  lj_gauss_x_part_address
  real(8), dimension(1:Ny_localVel,1:LagOrderE2VY), intent(out) ::  lj_gauss_y,lj_gauss_y2
  integer, dimension(1:Nx_localVel*Ny_localVel*Nz_localPres,1:LagOrderE2VY), intent(out) :: AddressMatylj_gauss_y
  integer, dimension(1:Ny_localVel*Nz_localPres,1:LagOrderE2VY), intent(out) :: AddressMatylj_gauss_y_surf
  integer, dimension(1:NxInternal*Ny_localVel*Nz_localPres,1:LagOrderE2VY), intent(out) :: &
  AddressMatylj_gauss_yParticle

  real(8), dimension(1:Nz_localVel,1:LagOrderE2VZ), intent(out) ::  lj_gauss_z,lj_gauss_z2
  integer, dimension(1:Nz_localVel,1:LagOrderE2VZ), intent(out) ::  lj_gauss_z_address
  real(8), dimension(1:local_length_Vel), intent(out) :: VolumeElement
  real(8), dimension(1:NxInternal*Ny_localVel*Nz_localVel), intent(out) :: VolumeElementInternal
  real(8), dimension(1:Nx_localVel), intent(out) :: lineElement

  integer, dimension(1:Ny_localVel,1:LagOrderE2VY) ::  lj_gauss_y_address,lj_gauss_y_indz_address

  integer :: i1,i2,i3,bb,PUshift,ilocal,jlocal,klocal,Nelems_Old,Nelems_New,Nelems_Old_Block2
  real(8) :: dxdy,dz,pi,Volumeinternal

  pi=datan(1.d0)*4.d0

  call LagrangeQuadyLocalwithadd(y,Ny,Ny_localVel,Ng,Ng2,LagOrderE2VY,&
  min_index_Ny_vel,max_index_Ny_vel,&
  x_gauss,weight_gauss,x_gauss2,weight_gauss2,&
  lj_gauss_y,lj_gauss_y2,lj_gauss_y_address,lj_gauss_y_indz_address)

  Nelems_Old=Nx_localVel*Ny_localPres*Nz_localPres
  Nelems_New=Nx_localVel*Ny_localVel *Nz_localPres
  Nelems_Old_Block2=Nx2_localVel*Ny2_localPres*Nz2_localPres
  call GettingAddressForYInterpDiff(LagOrderE2VY,Ny_localPres,Ny_localVel,Nz_localPres,&
  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Ny_pres,Nelems_Old_Block2,Ny2_localpres,Ny3_localpres,Nz2_localpres,Nz3_localpres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_vel,&
  lj_gauss_y_address,lj_gauss_y_indz_address,AddressMatylj_gauss_y)

  Nelems_Old=1*Ny_localPres*Nz_localPres
  Nelems_New=1*Ny_localVel *Nz_localPres
  Nelems_Old_Block2=1*Ny2_localPres*Nz2_localPres
  call GettingAddressForYInterpDiff(LagOrderE2VY,Ny_localPres,Ny_localVel,Nz_localPres,&
  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny,&
  1,1,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Ny_pres,Nelems_Old_Block2,Ny2_localpres,Ny3_localpres,Nz2_localpres,Nz3_localpres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_vel*0+1,&
  lj_gauss_y_address,lj_gauss_y_indz_address,AddressMatylj_gauss_y_surf)

  Nelems_Old=NxInternal*Ny_localPres*Nz_localPres
  Nelems_New=NxInternal*Ny_localVel *Nz_localPres
  Nelems_Old_Block2=NxInternal*Ny2_localPres*Nz2_localPres
  Nx_local_block_Internal=NxInternal
  call GettingAddressForYInterpDiff(LagOrderE2VY,Ny_localPres,Ny_localVel,Nz_localPres,&
  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny,&
  1,NxInternal,min_index_Nz_pres,max_index_Nz_pres,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Ny_pres,Nelems_Old_Block2,Ny2_localpres,Ny3_localpres,Nz2_localpres,Nz3_localpres,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,Ny_local_block_pres,Nz_local_block_pres,Nx_local_block_Internal,&
  lj_gauss_y_address,lj_gauss_y_indz_address,AddressMatylj_gauss_yParticle)

  call LagrangeQuadzLocalwithadd(z,Nz,Nz_localVel,Ng,Ng2,LagOrderE2VZ,&
  min_index_Nz_vel,max_index_Nz_vel,&
  x_gauss,weight_gauss,x_gauss2,weight_gauss2,&
  lj_gauss_z,lj_gauss_z2,lj_gauss_z_address)

  if (max_index_Nx_vel.eq.Nx) PUshift=LagOrderE2VX/2
  if (max_index_Nx_vel.ne.Nx) PUshift=LagOrderE2VX
 call LagrangeQuadxLocalwithadd(x,Nx,Nx_localVel,Nx_localPres,Ng,Ng2,LagOrderE2VX,&
 min_index_Nx_pres,min_index_Nx_vel,max_index_Nx_vel,&
 PUshift,x_gauss,weight_gauss,x_gauss2,weight_gauss2,lj_gauss_x,lj_gauss_x2,lj_gauss_x_address)
 if (inx.eq.1) call LagrangeQuadxParticleLocalwithadd(xall,Nx,Nxinternal,Ng,Ng2,LagOrderE2VX,&
 x_gauss,weight_gauss,x_gauss2,weight_gauss2,lj_gauss_x_part,lj_gauss_x_part2,lj_gauss_x_part_address)


! ===========================================================================
 ! ============ Fluid:  Direct Volume integral: region wise ==================
 ! ===========================================================================
 VolumeElement=0.d0
 do i1=min_index_Nx_vel,max_index_Nx_vel;
   ilocal=i1-min_index_Nx_vel+1
   do i3=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel);
     klocal=i3-min_index_Nz_vel+1
     do i2=min_index_Ny_vel,max_index_Ny_vel
       jlocal=i2-min_index_Ny_vel+1
       bb=jlocal+(klocal-1)*Ny_localVel+(ilocal-1)*Ny_localVel*Nz_localVel
       dz=0.d0
       if (i3.gt.1.and.i3.lt.Nz) then
         dz=z(i3+1)-z(i3)
       elseif (i3.eq.1) then
         dz=2.d0*z(2)
       endif
       ! y(1) is defined to be 0 and y(Ny+1) is pi
       dxdy=( (dcos(3.d0*y(i2+1))-dcos(3.d0*y(i2)))*(dcosh(x(i1+1))-dcosh(x(i1))) - &
       (dcos(y(i2+1))-dcos(y(i2)))*(dcosh(3.d0*x(i1+1))-dcosh(3.d0*x(i1))) )/12.d0
       VolumeElement(bb)=0.125d0*focus**3*dz*dxdy
     enddo;
   enddo;
 enddo

! ===========================================================================
! ============ Fluid:  Line integral, ext axis: region wise ==================
! ===========================================================================
!! The Order of loops is important here
do i1=min_index_Nx_vel,max_index_Nx_vel
  ! y(1) is defined to be 0 and y(Ny+1) is pi
  lineElement(i1-min_index_Nx_vel+1)=0.5d0*dlog(dcosh(x(i1+1))/dcosh(x(i1)))!*focus*(dcosh(x(i1+1))-dcosh(x(i1)))
enddo;

! ===========================================================================
! ============ Particle:  Direct Volume integral==================
! ===========================================================================
if (inx.eq.1) then
  Volumeinternal=4.d0*pi/3.d0*focus**3*dcosh(xall(1))*dsinh(xall(1))**2
  do i1=1,Nxinternal;
    do i3=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel);
      klocal=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel
        jlocal=i2-min_index_Ny_vel+1
        bb=jlocal+(klocal-1)*Ny_localVel+(i1-1)*Ny_localVel*Nz_localVel
        dz=0.d0 ! This will ensure cell Nz is not counted again, as due to periodicity it is also cell 1
        if (i3.gt.1.and.i3.lt.Nz) then
          dz=z(i3+1)-z(i3)
        elseif (i3.eq.1) then
          dz=2.d0*z(2)
        endif
        ! y(1) is defined to be 0 and y(Ny+1) is pi
        dxdy=(  (dcos(3.d0*y(i2+1))-dcos(3.d0*y(i2)))*(dcosh(xall(i1+1))-dcosh(xall(i1))) - &
        (dcos(y(i2+1))-dcos(y(i2)))*(dcosh(3.d0*xall(i1+1))-dcosh(3.d0*xall(i1))) )/12.d0
        VolumeElementInternal(bb)=0.125d0*focus**3*dz*dxdy
        if (i1.eq.1) then ! This will take the average of the inner cell. To take more cells to average modify eq.1 and /dfloat()
          VolumeElementInternal(bb)=VolumeElementInternal(bb)+0.125d0*Volumeinternal/dfloat(Ny*(Nz-1))
        endif
      enddo;
    enddo;
  enddo
endif

end subroutine GaussIntegratorWeightsIndividual



subroutine Innervelparams(Nx,Ny,Nz,Ny_local,Nz_local,focus,xh,yh,zh,&
  min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel,&
  xcartbodysurf1,ycartbodysurf1,zcartbodysurf1)
  implicit none

  integer, intent(in) :: Nx,Ny,Nz,Ny_local,Nz_local
  real(8), intent(in):: focus
  real(8), dimension(1:Nx), intent(in) :: xh
  real(8), dimension(1:Ny), intent(in) :: yh
  real(8), dimension(1:Nz), intent(in) :: zh
  integer, intent(in) ::  min_index_Ny_vel,max_index_Ny_vel
  integer, intent(in) ::  min_index_Nz_vel,max_index_Nz_vel

  real(8), dimension(1:Ny_local*Nz_local), intent(out) :: xcartbodysurf1,ycartbodysurf1,zcartbodysurf1

  integer :: i2,i3,i2_local,i3_local,bb

  do i3=min_index_Nz_vel,max_index_Nz_vel;
    i3_local=i3-min_index_Nz_vel+1
    do i2=min_index_Ny_vel,max_index_Ny_vel;
      i2_local=i2-min_index_Ny_vel+1
      bb=i2_local+(i3_local-1)*Ny_local
      xcartbodysurf1(bb)=focus*dsinh(xh(1)) *dsin(yh(i2))*dcos(zh(i3))
      ycartbodysurf1(bb)=focus*dsinh(xh(1)) *dsin(yh(i2))*dsin(zh(i3))
      zcartbodysurf1(bb)=focus*dcosh(xh(1)) *dcos(yh(i2))
    enddo
  enddo

end subroutine Innervelparams

subroutine GettingAddressForYInterpDiff(Length_Stencil,Ny_local_Old,Ny_local_new,Nz_local,&
  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny,&
  min_index_Nx,max_index_Nx,min_index_Nz,max_index_Nz,min_index_Ny_new,max_index_Ny_new,&
  min_index_Ny_old,Nelems_Old_Block2,Ny2_local_old,Ny3_local_old,Nz2_local,Nz3_local,&
  max_index_Nz_block,min_index_Nz_block,Ny_local_block_Old,Nz_local_block_Old,Nx_local_block_Old,&
  addy_old_to_y_new,indexZaddy_old_to_y_new,AddressMaty)
  ! For interpolating/ differentiating in y
  implicit none
  integer, intent(in) ::  Length_Stencil,Ny_local_Old,Ny_local_new,Nz_local
  integer, intent(in) ::  Nelems_Old,Nz,Nelems_New,NProcY,NProcZ,iny
  integer, intent(in) ::  min_index_Nx,max_index_Nx,min_index_Nz,max_index_Nz,min_index_Ny_new,max_index_Ny_new
  integer, intent(in) ::  min_index_Ny_old,Nelems_Old_Block2,Ny2_local_old,Ny3_local_old,Nz2_local,Nz3_local
  integer, dimension(1:NProcZ), intent(in) :: max_index_Nz_block,min_index_Nz_block,Ny_local_block_Old
  integer, dimension(1:NProcZ), intent(in) :: Nz_local_block_Old,Nx_local_block_Old
  integer, dimension(1:Ny_local_new,1:Length_Stencil), intent(in) :: addy_old_to_y_new,indexZaddy_old_to_y_new
  integer, dimension(1:Nelems_New,1:Length_Stencil),intent(out) :: AddressMaty

  integer :: i1,i2,i3,i1_local,i2_local,i3_local,i3kstar,bb,ww,AddressY,AddressZ,Addrs,jchose,jj,NelPrev

  do i1=min_index_Nx,max_index_Nx
    i1_local=i1-min_index_Nx+1
    do i3=min_index_Nz,max_index_Nz;
      i3_local=i3-min_index_Nz+1
      if (i3.le.(Nz-1)/2+1) then ! Other side of the axis
        i3kstar       = (Nz-1)/2+i3
      else
        i3kstar       = i3-(Nz-1)/2
      endif
      do i2=min_index_Ny_new,max_index_Ny_new;
        i2_local=i2-min_index_Ny_new+1
        bb=i2_local+(i3_local-1)*Ny_local_new+(i1_local-1)*Ny_local_new*Nz_local
        do ww=1,Length_Stencil
          AddressZ=i3kstar
          if(indexZaddy_old_to_y_new(i2_local,ww).eq.1) AddressZ=i3
          AddressY=addy_old_to_y_new(i2_local,ww)
          AddressY=AddressY-min_index_Ny_old+1 ! Adjusting relative to the local indices
          Addrs=AddressY+(AddressZ-min_index_Nz)*Ny_local_old+(i1_local-1)*Ny_local_old*Nz_local ! Box 1
          if (AddressY.le.0.or.AddressY.gt.Ny_local_old) then
            if(AddressZ.ne.i3) STOP 'AddressZ should be i3 if we are looking for y in neighbouring subdomain '
            if (NProcY.gt.2)then
              if (iny.gt.1.and.iny.lt.NProcY)then
                if (AddressY.gt.Ny_local_old) then
                  Addrs=Nelems_Old+(AddressY-Ny_local_old)+(i3_local-1)*Ny2_local_old+(i1_local-1)*Ny2_local_old*Nz2_local ! Box 2
                endif
                if (AddressY.le.0) then
                  Addrs=Nelems_Old+Nelems_Old_Block2+(AddressY+Ny3_local_old)+(i3_local-1)*Ny3_local_old&
                  +(i1_local-1)*Ny3_local_old*Nz3_local ! Box 3
                endif
              else
                if (AddressY.le.0.and.iny.eq.1) STOP &
                '1st Ny processor: Should not be using points from previous processor as there is none'
                if (AddressY.gt.Ny_local_Old.and.iny.eq.NProcY) STOP &
                'Last Ny processor: Should not be using points from next processor as there is none'
                ! ---- Find the right neightbouring processor of z neighbors ----
                jchose=1
                do jj=2,NProcZ
                  if (i3.gt.max_index_Nz_block(jj-1)) jchose=jj
                enddo
                NelPrev=0
                do jj=2,jchose
                  NelPrev=NelPrev+Ny_local_block_Old(jj-1)*Nz_local_block_Old(jj-1)*Nx_local_block_Old(jj-1)
                enddo
                if (AddressY.gt.Ny_local_old) then
                  Addrs=Nelems_Old+NelPrev+(AddressY-Ny_local_old)&
                  +(i3-min_index_Nz_block(jchose))*Ny_local_block_Old(jchose)&
                  +(i1_local-1)*Ny_local_block_Old(jchose)*Nz_local_block_Old(jchose) ! Box 2
                endif
                if (AddressY.le.0) then
                  Addrs=Nelems_Old+Nelems_Old_Block2+NelPrev+(AddressY+Ny_local_block_Old(jchose))&
                  +(i3-min_index_Nz_block(jchose))*Ny_local_block_old(jchose)&
                  +(i1_local-1)*Ny_local_block_Old(jchose)*Nz_local_block_Old(jchose) ! Box 3
                endif
              endif
            endif
            if (NProcY.eq.2)then
              if (AddressY.gt.Ny_local_old) then
                if  (iny.ne.1) STOP 'Check Here in GettingAddressForYInterpDiff-- 1'
                Addrs=Nelems_Old+(AddressY-Ny_local_old)+(i3_local-1)*Ny2_local_old+(i1_local-1)*Ny2_local_old*Nz2_local ! Box 2
              endif
              if (AddressY.le.0) then
                if  (iny.ne.2.or.Nelems_Old_Block2.ne.0) STOP 'Check Here in GettingAddressForYInterpDiff-- 2'
                Addrs=Nelems_Old+(AddressY+Ny3_local_old)+(i3_local-1)*Ny3_local_old+(i1_local-1)*Ny3_local_old*Nz3_local ! Box 3
              endif
            endif
          endif
          AddressMaty(bb,ww)=Addrs
        enddo
      enddo;
    enddo;
  enddo

end subroutine GettingAddressForYInterpDiff


subroutine CollectBlock67(var_local_,var_Collect_,Elemin,Block67Elem)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer,intent(in) :: Elemin,Block67Elem
  real(8),dimension(1:Elemin),intent(in ):: var_local_
  real(8),dimension(1:Block67Elem/2):: var_ForPrevProc_,var_FromNextProc_
  real(8),dimension(1:Block67Elem/2):: var_ForNextProc_,var_FromPrevProc_
  real(8),dimension(1:Elemin+Block67Elem),intent(out):: var_Collect_
  integer :: status(MPI_STATUS_SIZE),addcount
  var_Collect_=0.d0;
  var_Collect_(1:Elemin)=var_local_
  if (NProcX.gt.1) then
    var_ForPrevProc_=var_local_(1:Block67Elem/2)
    var_ForNextProc_=var_local_(Elemin-Block67Elem/2+1:Elemin)
    !call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    if(Block6.ne.-10) &
    call mpi_send (var_ForNextProc_(1) ,Block67Elem/2,MPI_DOUBLE,Block6,11,MPI_COMM_WORLD,mpierr)
    if(Block7.ne.-10)  &
    call mpi_recv (var_FromPrevProc_(1),Block67Elem/2,MPI_DOUBLE,Block7,11,MPI_COMM_WORLD,status,mpierr)
    if(Block7.ne.-10)  &
    call mpi_send (var_ForPrevProc_(1) ,Block67Elem/2,MPI_DOUBLE,Block7,21,MPI_COMM_WORLD,mpierr)
    if(Block6.ne.-10)  &
    call mpi_recv (var_FromNextProc_(1),Block67Elem/2,MPI_DOUBLE,Block6,21,MPI_COMM_WORLD,status,mpierr)
    !call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    addcount=0
    if (Block6.ne.-10) then
      addcount=Block67Elem/2
      var_Collect_(Elemin+1:Elemin+addcount)=var_FromNextProc_
    endif
    if (Block7.ne.-10)  &
    var_Collect_(Elemin+addcount+1:Elemin+addcount+Block67Elem/2)=var_FromPrevProc_
  endif
end subroutine CollectBlock67


subroutine CollectBlock23(var_local_,var_Collect_,Elemin,Block2Elem,Block3Elem,&
  Nx_local_block_,Ny_local_block_,Nz_local_block_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer, dimension(1:NProcZ), intent(in) :: Nx_local_block_,Ny_local_block_,Nz_local_block_
  integer, intent(in) :: Elemin,Block2Elem,Block3Elem
  real(8), dimension(1:Elemin),intent(in ) ::var_local_
  real(8),dimension(1:Block2Elem):: var_FromNextProc_
  real(8),dimension(1:Block3Elem):: var_FromPrevProc_
  real(8), dimension(1:Elemin+Block2Elem+Block3Elem),intent(out ):: var_Collect_
  integer :: status(MPI_STATUS_SIZE),jj,BlockyArraySt,BlockyArrayElem
  var_Collect_=0.d0;
  var_Collect_(1:Elemin)=var_local_
  if (NProcY.gt.1)then
    if (iny.lt.NProcY.and.iny.gt.1) &
    call mpi_send(var_local_(1),Elemin,MPI_DOUBLE,Block3,2071,MPI_COMM_WORLD,mpierr)
    do jj=1,NProcZ
      if (iny.eq.NProcY) &
      call mpi_send(var_local_(1),Elemin,MPI_DOUBLE,BlockyArray(jj),2071,MPI_COMM_WORLD,mpierr)
    enddo
    BlockyArraySt=1
    do jj=1,NProcZ
      BlockyArrayElem=Nx_local_block_(jj)*Ny_local_block_(jj)*Nz_local_block_(jj)
      if (iny.eq.1) &
      call mpi_recv(var_FromNextProc_(BlockyArraySt),BlockyArrayElem,MPI_DOUBLE,BlockyArray(jj),2071,MPI_COMM_WORLD,status,mpierr)
      BlockyArraySt=BlockyArraySt+BlockyArrayElem
    enddo
    !if (iny.eq.1.and.BlockyArraySt-1.ne.Block2Elem.and.NprocY.gt.2) STOP 'Sum across Z should properly add up in sing 0'
    if (iny.lt.NProcY.and.iny.gt.1) &
    call mpi_recv(var_FromNextProc_(1),Block2Elem,MPI_DOUBLE,Block2,2071,MPI_COMM_WORLD,status,mpierr)
    !call MPI_Barrier(MPI_COMM_WORLD,mpierr)

    do jj=1,NProcZ
      if (iny.eq.1) &
      call mpi_send(var_local_(1),Elemin,MPI_DOUBLE,BlockyArray(jj),3071,MPI_COMM_WORLD,mpierr)
    enddo
    if (iny.gt.1.and.iny.lt.NProcY)&
    call mpi_send(var_local_(1),Elemin,MPI_DOUBLE,Block2,3071,MPI_COMM_WORLD,mpierr)
    if (iny.gt.1.and.iny.lt.NProcY) &
    call mpi_recv(var_FromPrevProc_(1),Block3Elem,MPI_DOUBLE,Block3,3071,MPI_COMM_WORLD,status,mpierr)
    BlockyArraySt=1
    do jj=1,NProcZ
      BlockyArrayElem=Nx_local_block_(jj)*Ny_local_block_(jj)*Nz_local_block_(jj)
      if (iny.eq.NProcY) &
      call mpi_recv(var_FromPrevProc_(BlockyArraySt),BlockyArrayElem,MPI_DOUBLE,BlockyArray(jj),3071,MPI_COMM_WORLD,status,mpierr)
      BlockyArraySt=BlockyArraySt+BlockyArrayElem
    enddo
    !if (iny.eq.NProcY.and.BlockyArraySt-1.ne.Block3Elem.and.NprocY.gt.2) STOP 'Sum across Z should properly add up in sing pi'
    !call MPI_Barrier(MPI_COMM_WORLD,mpierr)

    if (iny.eq.1)&
    var_Collect_(Elemin+1:Elemin+Block2Elem)=var_FromNextProc_
    if (iny.eq.NProcY)&
    var_Collect_(Elemin+1:Elemin+Block3Elem)=var_FromPrevProc_
    if (iny.gt.1.and.iny.lt.NProcY)then
      var_Collect_(Elemin+1:Elemin+Block2Elem)=var_FromNextProc_
      var_Collect_(Elemin+&
      Block2Elem+1:Elemin+Block2Elem+Block3Elem)=var_FromPrevProc_
    endif
  endif
end subroutine CollectBlock23

subroutine CollectBlock45(var_local_,var_Collect_,Elemin,Block4Elem,Block5Elem)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer, intent(in) :: Elemin,Block4Elem,Block5Elem
  real(8),dimension(1:Elemin),intent(in ) ::var_local_
  real(8),dimension(1:Block4Elem):: var_FromNextProc_
  real(8),dimension(1:Block5Elem):: var_FromPrevProc_
  real(8),dimension(1:Elemin+Block4Elem+Block5Elem),intent(out ):: var_Collect_
  integer :: status(MPI_STATUS_SIZE),addcount
  var_Collect_=0.d0;
  var_Collect_(1:Elemin)=var_local_
  if (NProcZ.gt.1) then
    !call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    if(Block4.ne.-10) call mpi_send (var_local_(1)       ,Elemin,MPI_DOUBLE,Block2,501,MPI_COMM_WORLD,mpierr)
    if(Block5.ne.-10) call mpi_recv (var_FromPrevProc_(1),Block5Elem      ,MPI_DOUBLE,Block3,501,MPI_COMM_WORLD,status,mpierr)
    if(Block5.ne.-10) call mpi_send (var_local_(1)       ,Elemin,MPI_DOUBLE,Block3,601,MPI_COMM_WORLD,mpierr)
    if(Block4.ne.-10) call mpi_recv (var_FromNextProc_(1),Block4Elem      ,MPI_DOUBLE,Block2,601,MPI_COMM_WORLD,status,mpierr)
    addcount=0
    if (Block4.ne.-10) then
      addcount=Block4Elem
      var_Collect_(Elemin+1:Elemin+addcount)=var_FromNextProc_
    endif
    if (Block5.ne.-10) &
    var_Collect_(Elemin+addcount+1:Elemin+addcount+Block5Elem)=var_FromPrevProc_
  endif
end subroutine CollectBlock45


subroutine InitialSetupandOperators
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: iterdagmguse,ifirstlistrankuse,bb,Nelems_,Nelems_Block2_
  integer, dimension(:,:), allocatable :: indz_dljdy_velgrid_,add_dljdy_velgrid_
  call MPI_COMM_SIZE(MPI_COMM_WORLD,NPROC,mpierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD,IRANK,mpierr)
  call ReadParameters
  if (NProcZ.ne.1) STOP 'Periodicity is not yet accounted for properly in processors'
  if (NprocY.le.2) NProcZ=1
  if (NprocX*(max(0,(NprocY-2))*NProcZ+min(2,NProcY)).ne.NPROC) stop 'Check distribution of processors among dimensions'
  if (viscsolve.eq.1)then
    if( feneP+feneCR+Geisekus+EVP+Oldroyd.ne.1) stop '***** Look at the constitutive model specification *****'
    if (IRANK.eq.0) then
      if (Oldroyd.ne.0)     print*, 'Oldroyd    model for viscoelasticity'
      if (Geisekus.ne.0)    print*, 'Geisekus   model for viscoelasticity'
      if (feneP.ne.0)       print*, 'feneP      model for viscoelasticity'
      if (feneCR.ne.0)      print*, 'feneCR     model for viscoelasticity'
      if (EVP.ne.0)         print*, 'EVP        model for Non-Newtonian'
    endif
  endif
  call ProcessorTopology
  call DimensionLengthsStartEnd
  call AllocStuff
  call CreateGrid(Nx,Ny,Nz,Nxinternal,NyLocPres,NzLocPres,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Nz_pres,max_index_Nz_pres,local_length_Pres,&
  xform,yform,Asratio,RadOuter,&
  focus,x,y,z,xh,yh,zh,&
  xinner,xall,r_cart,z_cart,lineelem_min_local)
  !if (inx.eq.1.and.iny.eq.1.and.inz.eq.1) print*,xall
  call MPI_AllReduce(lineelem_min_local, lineelem_min, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD,mpierr)

  call LocalLaplacianOperator( Nx,Ny,Nz,Nxloc,Nyloc,Nzloc,&
  iny,inz,NProcY,NProcZ,&
  LagOrderLapX,LagOrderLapY,LagOrderLapZ,ElemLapCSRAlocal,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,local_length_Vel,&
  Nx7,L2,L3,L4,L5,L6,L7,&
  Block2,Block3,Block4,Block5,Block6,Block7,&
  Ny2_local,Nz2_local,Ny3_local,Nz3_local,&
  Ny4_local,Nz4_local,Ny5_local,Nz5_local,&
  Ny6_local,Nz6_local,Ny7_local,Nz7_local,&
  BlockyArray,min_index_Nz_vel_block,max_index_Nz_vel_block,&
  Ny_local_block,Nz_local_block,Nx_local_block,&
  xh,yh,zh,focus,mu2,&
  CSRLapALoc,CSRLapJALoc,CSRLapIALoc,WeightLapLoc,listrank_lap)

  call LocalDivergenceOperatorIndividual(&
  Nx,Ny,Nz,NxlocPres,NylocPres,NzlocPres,Nxloc,Nyloc,Nzloc,&
  LagOrderv2PX,LagOrderv2PY,LagOrderv2PZ,&
  min_index_Nx_vel,min_index_Ny_vel,max_index_Nx_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Ny_pres,max_index_Ny_pres,&
  min_index_Nz_pres,max_index_Nz_pres,local_length_vel,local_length_Pres,&
  focus,xh,yh,zh,x,y,z,&
  Nx2_local,Nx2_Pres_local,Ny2_local,Ny3_local,Nz2_local,Nz3_local,NProcY,NProcZ,iny,&
  max_index_Nz_vel_block,min_index_Nz_vel_block,&
  Nx_local_block,Ny_local_block,Nz_local_block,Nx_Pres_local_block,&
  lagxhtox,lagdvldxonx,addxhtox,&
  lagyhtoy,lagdvldyony,addyhtoy,indz_addyhtoy,&
  lagzhtoz,lagdvldzonz,addzhtoz,AddressMatyVel2Pres,&
  lagdvldxonxh,addxhtoxh,lagdvldyonyh,lagdvldzonzh,addzhtozh,AddressMatyVel2Vel,&
  DxiDx1_div,DxiDx2_div,DxiDx3_div,DxiDx4_div,DxiDx5_div,DxiDx6_div,DxiDx7_div,DxiDx8_div,&
  DxiDx1_VG,DxiDx2_VG,DxiDx3_VG,DxiDx4_VG,DxiDx5_VG,DxiDx6_VG,DxiDx7_VG,DxiDx8_VG,&
  DxiDx1_VG_VelGrid,DxiDx2_VG_VelGrid,DxiDx3_VG_VelGrid,DxiDx4_VG_VelGrid,DxiDx5_VG_VelGrid,&
  DxiDx6_VG_VelGrid,DxiDx7_VG_VelGrid,DxiDx8_VG_VelGrid)

  call LocalVelGradOperatoronPressure(&
    Nx,Ny,Nz,NxlocPres,NylocPres,NzlocPres,&
    LagOrderv2PX,LagOrderv2PY,LagOrderv2PZ,&
    min_index_Nx_pres,max_index_Nx_pres,min_index_Ny_pres,max_index_Ny_pres,&
    min_index_Nz_pres,max_index_Nz_pres,local_length_Pres,&
    focus,x,y,z,&
    Nx2_Pres_local,Ny2_Pres_local,Ny3_Pres_local,Nz2_Pres_local,Nz3_Pres_local,NProcY,NProcZ,iny,&
    max_index_Nz_pres_block,min_index_Nz_pres_block,&
    Ny_Pres_local_block,Nz_Pres_local_block,Nx_Pres_local_block,&
    lag_dveldx,add_dveldx,lag_dveldy,AddressMat_dveldy,lag_dveldz,add_dveldz)

  call LocalPressureElasticGradientOperatorIndividual(&
  Nx,Ny,Nz,NxlocPres,NylocPres,NzlocPres,Nxloc,Nyloc,Nzloc,&
  LagOrderP2VX,LagOrderP2VY,LagOrderP2VZ,&
  LagOrderE2VX,LagOrderE2VY,LagOrderE2VZ,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,local_length_Vel,&
  min_index_Nx_pres,min_index_Ny_pres,&
  min_index_Nz_pres,max_index_Nz_pres,&
  focus,xh,yh,zh,x,y,z,&
  Nx2_local,Ny2_Pres_local,Ny3_Pres_local,Nz2_Pres_local,Nz3_Pres_local,NProcY,NProcZ,iny,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,&
  Ny_Pres_local_block,Nz_pres_local_block,Nx_local_block,&
  lagxtoxh,lagdpdxonxh,addxtoxh,&
  lagytoyh,lagdpdyonyh,&
  lagztozh,lagdpdzonzh,addztozh,AddressMatyPres2Vel,&
  lagxtoxh_elas,lagdEdxonxh_elas,addxtoxh_elas,&
  lagytoyh_elas,lagdEdyonyh_elas,&
  lagztozh_elas,lagdEdzonzh_elas,addztozh_elas,AddressMatyElast2Vel,&
  DxiDx1_pgrad,DxiDx2_pgrad,DxiDx3_pgrad,DxiDx4_pgrad,DxiDx5_pgrad,DxiDx6_pgrad,DxiDx7_pgrad,DxiDx8_pgrad)

  if (viscsolve.eq.1)call LocalElastConvOperatorIndividual(NxlocPres,NxLocElast,NylocPres,NzlocPres,Nx,Nxinternal,&
  Ny,Nz,NProcY,NProcZ,iny,&
  LagOrderElastX1,LagOrderElastY1,LagOrderElastZ1,&
  local_length_Pres,local_length_Elast_lin,min_index_Nx_pres,max_index_Nx_pres,&
  min_index_Nx_elast,max_index_Nx_elast,&
  min_index_Ny_pres,max_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres,&
  Nx2_Pres_local,Nx2_Elast_local,Ny2_Pres_local,Nz2_Pres_local,Ny3_Pres_local,Nz3_Pres_local,&
  max_index_Nz_pres_block,min_index_Nz_pres_block,&
  Ny_Pres_local_block,Nz_pres_local_block,Nx_pres_local_block,Nx_elast_local_block,&
  x,xall,y,z,&
  dljdxPve_HOUC1,dljdxNve_HOUC1,add_dljdxPve_HOUC1,add_dljdxNve_HOUC1,dljdyPve_HOUC1,dljdyNve_HOUC1,&
  AddressElasConvdljdyPve_HOUC1,AddressElasConvdljdyNve_HOUC1,&
  AddressElasLinearConvdljdyPve_HOUC1,AddressElasLinearConvdljdyNve_HOUC1,&
  dljdyElastConvEven_HOUC1,add_ljdyElastConvEven_HOUC1,indz_ljdyElastConvEven_HOUC1,&
  dljdzPve_HOUC1,dljdzNve_HOUC1,add_dljdzPve_HOUC1,add_dljdzNve_HOUC1,&
  dljdxInternalPve_HOUC1,dljdxInternalNve_HOUC1,add_dljdxInternalPve_HOUC1,add_dljdxInternalNve_HOUC1)

  call LocalconcOperatorIndividual(Nxloc,Nyloc,Nzloc,Nx,Ny,Nz,NProcY,NProcZ,iny,&
    LagOrderElastX1,LagOrderElastY1,LagOrderElastZ1,&
    local_length_vel,min_index_Nx_vel,max_index_Nx_vel,&
    min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel,&
    Nx2_local,Ny2_local,Nz2_local,Ny3_local,Nz3_local,&
    max_index_Nz_vel_block,min_index_Nz_vel_block,&
    Ny_local_block,Nz_local_block,Nx_local_block,&
    xh,yh,zh,&
    dljdxPve_HOUC_conc,dljdxNve_HOUC_conc,add_dljdxPve_HOUC_conc,add_dljdxNve_HOUC_conc,&
    dljdyPve_HOUC_conc,dljdyNve_HOUC_conc,&
    AddressElasConvdljdyPve_HOUC_conc,AddressElasConvdljdyNve_HOUC_conc,&
    dljdzPve_HOUC_conc,dljdzNve_HOUC_conc,add_dljdzPve_HOUC_conc,add_dljdzNve_HOUC_conc)

  call GaussIntegratorWeightsIndividual(&
    Nx,Nxinternal,Ny,Nz,Ng,Ng2,LagOrderE2VX,LagOrderE2VY,LagOrderE2VZ,&
    NxlocPres,NylocPres,NzlocPres,Nxloc,Nyloc,Nzloc,&
    min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,&
    min_index_Nz_vel,max_index_Nz_vel,local_length_Vel,&
    min_index_Nx_pres,min_index_Ny_pres,&
    min_index_Nz_pres,max_index_Nz_pres,&
    x_gauss,weight_gauss,&
    x_gauss2,weight_gauss2,&
    focus,x,xall,y,z,&
    Nx2_local,Ny2_Pres_local,Ny3_Pres_local,Nz2_Pres_local,Nz3_Pres_local,NProcY,NProcZ,iny,inx,&
    max_index_Nz_pres_block,min_index_Nz_pres_block,&
    Ny_Pres_local_block,Nz_pres_local_block,Nx_local_block,&
    lj_gauss_x,lj_gauss_x2,lj_gauss_x_address,lj_gauss_x_part,lj_gauss_x_part2,lj_gauss_x_part_address,&
    lj_gauss_y,lj_gauss_y2,AddressMatylj_gauss_y,AddressMatylj_gauss_y_surf,AddressMatylj_gauss_yParticle,&
    lj_gauss_z,lj_gauss_z2,lj_gauss_z_address,&
    VolumeElement,VolumeElementInternal,lineElement)

    SurfaceElementForPressure=0.d0;SurfaceElementForVelocity=0.d0;
    if (inx.eq.1) then
    call DiscreteElements(Ny,Nz,Nyloc,Nzloc,NyLocPres,NzLocPres,&
      min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel,&
      min_index_Ny_pres,max_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres,&
      Asratio,yh,zh,y,z,SurfaceElementForPressure,SurfaceElementForVelocity,&
      pdotn_integ_x,pdotn_integ_y,pdotn_integ_z)
    endif

    allocate( add_dljdy_velgrid_(1:NyLoc,1:LagOrderLapY+1))
    allocate( indz_dljdy_velgrid_(1:NyLoc,1:LagOrderLapY+1) )
    call Lagrangeddylocal(yh,Ny,LagOrderLapY,min_index_Ny_vel,max_index_Ny_vel,&
    dljdy_velgrid,add_dljdy_velgrid_,indz_dljdy_velgrid_)
    Nelems_=Nxloc*Nyloc *Nzloc
    Nelems_Block2_=Nx2_local*Ny2_local*Nz2_local
    call GettingAddressForYInterpDiff(LagOrderLapY+1,Nyloc,Nyloc,Nzloc,&
    Nelems_,Nz,Nelems_,NProcY,NProcZ,iny,&
    min_index_Nx_vel,max_index_Nx_vel,&
    min_index_Nz_vel,max_index_Nz_vel,&
    min_index_Ny_vel,max_index_Ny_vel,&
    min_index_Ny_vel,&
    Nelems_Block2_,Ny2_local,Ny3_local,Nz2_local,Nz3_local,&
    max_index_Nz_vel_block,min_index_Nz_vel_block,&
    Ny_local_block,Nz_local_block,Nx_local_block,&
    add_dljdy_velgrid_,indz_dljdy_velgrid_,Addr_dljdy_velgrid)
    deallocate( add_dljdy_velgrid_,indz_dljdy_velgrid_ )
    call Lagrangeddzlocal(zh,Nz,LagOrderLapZ,min_index_Nz_vel,max_index_Nz_vel,&
    dljdz_velgrid,add_dljdz_velgrid)
  ! ------------ START: Checking is listrank is defined appropriately ------------
  do bb=1,ElemLapCSRAlocal
    if (CSRLapJALoc(bb).gt.local_length_Vel)then
      if (listrank_lap(CSRLapJALoc(bb)-local_length_Vel).lt.0) STOP 'Something is wrong in listrank_lap'
    endif
  enddo


  ! ------------ END: Checking is listrank is defined appropriately ------------
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)
  if (irank.eq.0) print*,'--------------------- Operators created ---------------------'

  call Innervelparams(Nx,Ny,Nz,Nyloc,Nzloc,focus,xh,yh,zh,&
  min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel,&
  xcartbodysurf1,ycartbodysurf1,zcartbodysurf1)
  call Innervelparams(Nx+1,Ny+1,Nz+1,NylocPres,NzLocPres,focus,x,y,z,&
  min_index_Ny_pres,max_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres,&
  xcartbodysurf1_pres,ycartbodysurf1_pres,zcartbodysurf1_pres)


  call InitialParticleOrientation
  call CreateVolumeGrid
  call InitializeElasticity
  ! ------------------ START:Setup the solver parameters ------------------
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  call dagmgpar (local_length_Vel,CSRLapALoc,CSRLapJALoc,CSRLapIALoc,RHSsetup,Guesssetup,&
  ijobSetup,1,nrestDAGMG,iterdagmguse,tolDAGMG,MPI_COMM_WORLD,listrank_lap,ifirstlistrankuse )
  ! ------------------ END:Setup the solver parameters ------------------


end subroutine InitialSetupandOperators

subroutine SetupFor_Momentum
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: iterdagmguse,ifirstlistrankuse
  ! ------------------ START:Setup the solver parameters ------------------
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  RHSsetup=0.d0;Guesssetup=0.d0
  call dagmgpar (local_length_Vel,CSRLapALoc,CSRLapJALoc,CSRLapIALoc,RHSsetup,Guesssetup,&
  ijobSetup,1,nrestDAGMG,iterdagmguse,tolDAGMG,MPI_COMM_WORLD,listrank_lap,ifirstlistrankuse )
  ! ------------------ END:Setup the solver parameters ------------------
  if (irank.eq.0) print*,'--------------------- SetupFor_Momentum Done ---------------------'

end  subroutine SetupFor_Momentum

subroutine SetupFor_PolyConc
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: iterdagmguse,ifirstlistrankuse
  ! ------------------ START:Setup the solver parameters ------------------
  call LocalLaplacianOperator_conc( Nx,Ny,Nz,Nxloc,Nyloc,Nzloc,&
  iny,inz,NProcY,NProcZ,&
  LagOrderLapX,LagOrderLapY,LagOrderLapZ,ElemLapCSRAlocal_conc,&
  min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,local_length_Vel,&
  Nx7,L2,L3,L4,L5,L6,L7,&
  Block2,Block3,Block4,Block5,Block6,Block7,&
  Ny2_local,Nz2_local,Ny3_local,Nz3_local,&
  Ny4_local,Nz4_local,Ny5_local,Nz5_local,&
  Ny6_local,Nz6_local,Ny7_local,Nz7_local,&
  BlockyArray,min_index_Nz_vel_block,max_index_Nz_vel_block,&
  Ny_local_block,Nz_local_block,Nx_local_block,&        
  xh,yh,zh,focus,Peclet_polymer_c,deltat,polyConcDricWt,polyConcNeumWt,& ! 2.d0*Peclet_polymer_c if cranck nicholson on diffusion term. But for that Loc_Lap_eval needs to be fixed
  CSRLapALoc_conc,CSRLapJALoc_conc,CSRLapIALoc_conc,WeightLapLoc_conc,listrank_lap_conc)
  
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  RHSsetup=0.d0;Guesssetup=0.d0
  call dagmgpar (local_length_Vel,CSRLapALoc_conc,CSRLapJALoc_conc,CSRLapIALoc_conc,RHSsetup,Guesssetup,&
  ijobSetup,1,nrestDAGMG,iterdagmguse,tolDAGMG,MPI_COMM_WORLD,listrank_lap_conc,ifirstlistrankuse )
  ! ------------------ END:Setup the solver parameters ------------------
  if (irank.eq.0) print*,'--------------------- SetupFor_PolyConc Done ---------------------'

end  subroutine SetupFor_PolyConc

subroutine matinv3(A,B)
  !! Performs a direct calculation of the inverse of a 3×3 matrix.
  real(8), dimension(1:3,1:3), intent(in ) :: A  !! Matrix
  real(8), dimension(1:3,1:3), intent(out) :: B  !! Inverse matrix
  real(8)             :: detinv

  ! Calculate the inverse determinant of the matrix
  detinv = 1.d0/(A(1,1)*A(2,2)*A(3,3) - A(1,1)*A(2,3)*A(3,2)&
            - A(1,2)*A(2,1)*A(3,3) + A(1,2)*A(2,3)*A(3,1)&
            + A(1,3)*A(2,1)*A(3,2) - A(1,3)*A(2,2)*A(3,1))

  ! Calculate the inverse of the matrix
  B(1,1) = +detinv * (A(2,2)*A(3,3) - A(2,3)*A(3,2))
  B(2,1) = -detinv * (A(2,1)*A(3,3) - A(2,3)*A(3,1))
  B(3,1) = +detinv * (A(2,1)*A(3,2) - A(2,2)*A(3,1))
  B(1,2) = -detinv * (A(1,2)*A(3,3) - A(1,3)*A(3,2))
  B(2,2) = +detinv * (A(1,1)*A(3,3) - A(1,3)*A(3,1))
  B(3,2) = -detinv * (A(1,1)*A(3,2) - A(1,2)*A(3,1))
  B(1,3) = +detinv * (A(1,2)*A(2,3) - A(1,3)*A(2,2))
  B(2,3) = -detinv * (A(1,1)*A(2,3) - A(1,3)*A(2,1))
  B(3,3) = +detinv * (A(1,1)*A(2,2) - A(1,2)*A(2,1))
end subroutine matinv3


subroutine AdjustTimeStep
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  ! ++++++++++++++ ADJUST TIME STEP ++++++++++++++
  deltatprev=deltat
  if (deltatChanged.eq.0) then
    if (itimestep.lt.InitialTransientstart) deltat=deltatfirst
    if (itimestep.ge.InitialTransientstart.and.itimestep.le.InitialTransientend) &
    deltat=(deltatread-deltatfirst)/dfloat(InitialTransientend-InitialTransientstart)&
    *dfloat(itimestep-InitialTransientstart)+deltatfirst
    if (itimestep.ge.InitialTransientend) deltat=deltatread
  endif
  if (itimestep.gt.InitialTransientend+5) mindeltat=mindeltatread
  if (IRANK.eq.0.and.adaptivetimestep.eq.1) then
    print*,'CFLeffective',CFLeffective,deltatprev,deltat
    if (itimestep.gt.InitialTransientend.and.deltat.gt.mindeltat) then
      do while (CFLeffective.gt.CFL)  ! reduce it to 90% each time
        deltatChanged=1
        print*,'Time step changed from', deltat, 'to', deltat*0.9d0
        print*,'effective CFL changed from', CFLeffective, 'to', CFLeffective*0.9d0
        deltat=deltat*0.9d0!CFL/CFLeffective
        CFLeffective=CFLeffective*0.9d0
      enddo
    endif
  endif
  call MPI_Bcast(deltat, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
  call MPI_Bcast(CFLeffective, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);

  if (deltat.lt.mindeltat) deltat=mindeltat
end subroutine AdjustTimeStep


subroutine RotateParticle
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
! ++++++++++++++++++++++++++++++++ Rotate particle +++++++++++++++++++++++++
!if (particlefix.eq.1) then
  if (iTimeStep.eq.1) then
    call QuaternionEvolve
  elseif(adaptivetimestep.eq.1.or.itimestep.lt.InitialTransientend+5) then
    call QuaternionEvolveAdamsBash
  else
    call QuaternionEvolveAdamsBashThirdOrder
  endif
  RotMat11_prev=RotMat11; RotMat12_prev=RotMat12; RotMat13_prev=RotMat13
  RotMat21_prev=RotMat21; RotMat22_prev=RotMat22; RotMat23_prev=RotMat23
  RotMat31_prev=RotMat31; RotMat32_prev=RotMat32; RotMat33_prev=RotMat33
  call RotationMatrix
!endif
! ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

end subroutine RotateParticle

subroutine CopyPrevTimeElasticity
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'

    if (iTimeStep.gt.1) then
      if (fenep.eq.1.or.feneCR.eq.1) call GetfFunctionFENERichter(ffeneP_local,&
      dudx_local,dvdx_local,dwdx_local,&
      dudy_local,dvdy_local,dwdy_local,&
      dudz_local,dvdz_local,dwdz_local,&
      Poly_1_local,Poly_2_local,Poly_3_local,&
      Poly_4_local,Poly_5_local,Poly_6_local,&
      PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,&
      PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU)
    endif
    PsiPoly_1_OU_nm1=PsiPoly_1_OU;PsiPoly_2_OU_nm1=PsiPoly_2_OU;PsiPoly_3_OU_nm1=PsiPoly_3_OU
    PsiPoly_4_OU_nm1=PsiPoly_4_OU;PsiPoly_5_OU_nm1=PsiPoly_5_OU;PsiPoly_6_OU_nm1=PsiPoly_6_OU
    Stretch_and_Relax_1_OU_nm1=Stretch_and_Relax_1_OU
    Stretch_and_Relax_2_OU_nm1=Stretch_and_Relax_2_OU
    Stretch_and_Relax_3_OU_nm1=Stretch_and_Relax_3_OU
    Stretch_and_Relax_4_OU_nm1=Stretch_and_Relax_4_OU
    Stretch_and_Relax_5_OU_nm1=Stretch_and_Relax_5_OU
    Stretch_and_Relax_6_OU_nm1=Stretch_and_Relax_6_OU

    PsiPoly_1_OU_Space_nm1=PsiPoly_1_OU_Space;PsiPoly_2_OU_Space_nm1=PsiPoly_2_OU_Space;
    PsiPoly_3_OU_Space_nm1=PsiPoly_3_OU_Space;PsiPoly_4_OU_Space_nm1=PsiPoly_4_OU_Space;
    PsiPoly_5_OU_Space_nm1=PsiPoly_5_OU_Space;PsiPoly_6_OU_Space_nm1=PsiPoly_6_OU_Space
    Stretch_and_Relax_1_OU_Space_nm1=Stretch_and_Relax_1_OU_Space
    Stretch_and_Relax_2_OU_Space_nm1=Stretch_and_Relax_2_OU_Space
    Stretch_and_Relax_3_OU_Space_nm1=Stretch_and_Relax_3_OU_Space
    Stretch_and_Relax_4_OU_Space_nm1=Stretch_and_Relax_4_OU_Space
    Stretch_and_Relax_5_OU_Space_nm1=Stretch_and_Relax_5_OU_Space
    Stretch_and_Relax_6_OU_Space_nm1=Stretch_and_Relax_6_OU_Space

    Poly_1_local_nm1=Poly_1_local;Poly_2_local_nm1=Poly_2_local;Poly_3_local_nm1=Poly_3_local;
    Poly_4_local_nm1=Poly_4_local;Poly_5_local_nm1=Poly_5_local;Poly_6_local_nm1=Poly_6_local;
    Stretch_Relax_local_1_nm1=Stretch_Relax_local_1;Stretch_Relax_local_2_nm1=Stretch_Relax_local_2;
    Stretch_Relax_local_3_nm1=Stretch_Relax_local_3;Stretch_Relax_local_4_nm1=Stretch_Relax_local_4;
    Stretch_Relax_local_5_nm1=Stretch_Relax_local_5;Stretch_Relax_local_6_nm1=Stretch_Relax_local_6;
    Poly_1_Conv_nm1=Poly_1_Conv;Poly_2_Conv_nm1=Poly_2_Conv;Poly_3_Conv_nm1=Poly_3_Conv;
    Poly_4_Conv_nm1=Poly_4_Conv;Poly_5_Conv_nm1=Poly_5_Conv;Poly_6_Conv_nm1=Poly_6_Conv;

    ! Poly_1_local_first_nm1=Poly_1_local_first;
    ! Poly_2_local_first_nm1=Poly_2_local_first;
    ! Poly_3_local_first_nm1=Poly_3_local_first;
    ! Poly_4_local_first_nm1=Poly_4_local_first;
    ! Poly_5_local_first_nm1=Poly_5_local_first;
    ! Poly_6_local_first_nm1=Poly_6_local_first;
    ! Stretch_Relax_local_first_1_nm1=Stretch_Relax_local_first_1;
    ! Stretch_Relax_local_first_2_nm1=Stretch_Relax_local_first_2;
    ! Stretch_Relax_local_first_3_nm1=Stretch_Relax_local_first_3;
    ! Stretch_Relax_local_first_4_nm1=Stretch_Relax_local_first_4;
    ! Stretch_Relax_local_first_5_nm1=Stretch_Relax_local_first_5;
    ! Stretch_Relax_local_first_6_nm1=Stretch_Relax_local_first_6;

    if (rheology.eq.1)then
      c_Poly_1_lin_local_nm1=c_Poly_1_lin_local;c_Poly_2_lin_local_nm1=c_Poly_2_lin_local;
      c_Poly_3_lin_local_nm1=c_Poly_3_lin_local;c_Poly_4_lin_local_nm1=c_Poly_4_lin_local;
      c_Poly_5_lin_local_nm1=c_Poly_5_lin_local;c_Poly_6_lin_local_nm1=c_Poly_6_lin_local;
      c_Poly_1_Conv_nm1=c_Poly_1_Conv;c_Poly_2_Conv_nm1=c_Poly_2_Conv;c_Poly_3_Conv_nm1=c_Poly_3_Conv;
      c_Poly_4_Conv_nm1=c_Poly_4_Conv;c_Poly_5_Conv_nm1=c_Poly_5_Conv;c_Poly_6_Conv_nm1=c_Poly_6_Conv;
      Stretch_Relax_local_lin_1_nm1=Stretch_Relax_local_lin_1;Stretch_Relax_local_lin_2_nm1=Stretch_Relax_local_lin_2
      Stretch_Relax_local_lin_3_nm1=Stretch_Relax_local_lin_3;Stretch_Relax_local_lin_4_nm1=Stretch_Relax_local_lin_4
      Stretch_Relax_local_lin_5_nm1=Stretch_Relax_local_lin_5;Stretch_Relax_local_lin_6_nm1=Stretch_Relax_local_lin_6
    endif
end subroutine CopyPrevTimeElasticity

subroutine CheckLinearVels
  use module_grid
  use module_MPI
  use module_rheology
  implicit none
  include 'mpif.h'

  real(8), dimension(1:3,1:3):: VelGrad,A
  real(8), dimension(1:3) :: vel_FreeStream
  real(8),dimension(1:local_length_Vel) :: u_Basis_,v_Basis_,w_Basis_
  real(8),dimension(1:local_length_Vel) :: U_velx_ ,U_vely_ ,U_velz_
  real(8),dimension(1:local_length_Pres) :: p_Basis_
  real(8),dimension(1:local_length_Pres) :: U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz
  real(8),dimension(1:local_length_Pres) :: dudx_,dvdx_,dwdx_,dudy_,dvdy_,dwdy_,dudz_,dvdz_,dwdz_
  real(8),dimension(1:local_length_Pres) :: uonp_,vonp_,wonp_

  real(8) :: StrainTorqX_,StrainTorqY_,StrainTorqZ_
  real(8) :: PresTorqx_,PresTorqy_,PresTorqz_
  real(8) :: StrainForcX_,StrainForcY_,StrainForcZ_
  real(8) :: PresForcx_,PresForcy_,PresForcz_

  if (irank.eq.0) print*, '=========== Solving U vel Basis ==========='
  VelGrad=0.d0;vel_FreeStream=0.d0
  vel_FreeStream(1)=1.d0
  call LinearBasisVelocity(VelGrad,vel_FreeStream,u_Basis_,v_Basis_,w_Basis_,p_Basis_,&
    StrainTorqX_,StrainTorqY_,StrainTorqZ_,PresTorqx_,PresTorqy_,PresTorqz_,&
    StrainForcX_,StrainForcY_,StrainForcZ_,PresForcx_,PresForcy_,PresForcz_)

  call translation_U_vel(xh(1),local_length_Vel,xh_3D,yh_3D,zh_3D,focus,U_velx_,U_vely_,U_velz_)
  call translation_U_vel_grads(xh(1),local_length_pres,x_3D,y_3D,z_3D,focus,&
         U_ux,U_uy,U_uz,U_vx,U_vy,U_vz,U_wx,U_wy,U_wz)
  call VelgradsLocalIndivEval(u_Basis_,v_Basis_,w_Basis_,&
         dudx_,dvdx_,dwdx_,dudy_,dvdy_,dwdy_,dudz_,dvdz_,dwdz_,uonp_,vonp_,wonp_)

  U_velx_=U_velx_+1.d0

  ! if (inx.eq.1.and.iny.eq.1) print*,U_vely_(1+Nyloc*Nzloc:2*Nyloc*Nzloc),v_Basis_(1+Nyloc*Nzloc:2*Nyloc*Nzloc)
  if (inx.eq.1.and.iny.eq.1) print*,'Grads',&
  x_3D(1:NyLocPres*NzLocPres),&
  y_3D(1:NyLocPres*NzLocPres),&
  z_3D(1:NyLocPres*NzLocPres),&
  U_ux(1:NyLocPres*NzLocPres),&
  dudx_(1:NyLocPres*NzLocPres)
! if (inx.eq.NProcX.and.iny.eq.2) print*,'2',U_velx_ (local_length_Vel-Nyloc*Nzloc+1:local_length_Vel),&
! u_Basis_ (local_length_Vel-Nyloc*Nzloc+1:local_length_Vel)
! print*,'Error in u vel',&
! irank,maxval(abs(U_velx_-u_Basis_)),maxval(abs(U_vely_-v_Basis_)),maxval(abs(U_velz_-w_Basis_))!,&
! ! minval(abs(U_velx_-u_Basis_)),minval(abs(U_vely_-v_Basis_)),minval(abs(U_velz_-w_Basis_))
! print*,'Error in u vel grads',irank,inx,iny,&
!       maxval(abs(U_ux-dudx_)),maxval(abs(U_uy-dudy_)),maxval(abs(U_uz-dudz_)),&
!       maxval(abs(U_vx-dvdx_)),maxval(abs(U_vy-dvdy_)),maxval(abs(U_vz-dvdz_)),&
!       maxval(abs(U_wx-dwdx_)),maxval(abs(U_wy-dwdy_)),maxval(abs(U_wz-dwdz_))
call MPI_Barrier(MPI_COMM_WORLD,mpierr)

end subroutine CheckLinearVels

subroutine LinearBasisVelocity(VelGrad,vel_FreeStream,u_Basis_,v_Basis_,w_Basis_,p_Basis_,&
  StrainTorqX_,StrainTorqY_,StrainTorqZ_,PresTorqx_,PresTorqy_,PresTorqz_,&
  StrainForcX_,StrainForcY_,StrainForcZ_,PresForcx_,PresForcy_,PresForcz_)
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),dimension(1:3,1:3),intent(in):: VelGrad
  real(8),dimension(1:3),intent(in):: vel_FreeStream
  real(8),dimension(1:local_length_Vel),intent(out):: u_Basis_,v_Basis_,w_Basis_
  real(8),dimension(1:local_length_Pres),intent(out):: p_Basis_
  real(8),intent(out) :: StrainTorqX_,StrainTorqY_,StrainTorqZ_
  real(8),intent(out) :: PresTorqx_,PresTorqy_,PresTorqz_
  real(8),intent(out) :: StrainForcX_,StrainForcY_,StrainForcZ_
  real(8),intent(out) :: PresForcx_,PresForcy_,PresForcz_

  real(8),dimension(1:local_length_Vel):: uBC_,vBC_,wBC_
  real(8),dimension(1:local_length_Vel):: u_Undist_,v_Undist_,w_Undist_
  real(8),dimension(1:Nyloc*Nzloc) :: UcartLinout1, VcartLinout1, WcartLinout1

  u_Undist_=VelGrad(1,1)*xcartbody1+VelGrad(2,1)*ycartbody1+VelGrad(3,1)*zcartbody1+vel_FreeStream(1)
  v_Undist_=VelGrad(1,2)*xcartbody1+VelGrad(2,2)*ycartbody1+VelGrad(3,2)*zcartbody1+vel_FreeStream(2)
  w_Undist_=VelGrad(1,3)*xcartbody1+VelGrad(2,3)*ycartbody1+VelGrad(3,3)*zcartbody1+vel_FreeStream(3)

  u_Basis_=0.d0;v_Basis_=0.d0;w_Basis_=0.d0;p_Basis_=0.d0

  uBC_=0.d0;  vBC_=0.d0;  wBC_=0.d0

  UcartLinout1=VelGrad(1,1)*xcartbodysurf1+VelGrad(2,1)*ycartbodysurf1+VelGrad(3,1)*zcartbodysurf1+vel_FreeStream(1)
  VcartLinout1=VelGrad(1,2)*xcartbodysurf1+VelGrad(2,2)*ycartbodysurf1+VelGrad(3,2)*zcartbodysurf1+vel_FreeStream(2)
  WcartLinout1=VelGrad(1,3)*xcartbodysurf1+VelGrad(2,3)*ycartbodysurf1+VelGrad(3,3)*zcartbodysurf1+vel_FreeStream(3)

  if (inx.eq.1) then
    !do k=1,Nz;do j=1,Ny;
    u_Basis_(1:Nyloc*Nzloc)=-1.d0*UcartLinout1
    v_Basis_(1:Nyloc*Nzloc)=-1.d0*VcartLinout1
    w_Basis_(1:Nyloc*Nzloc)=-1.d0*WcartLinout1
    uBC_(1:Nyloc*Nzloc)=-1.d0*UcartLinout1
    vBC_(1:Nyloc*Nzloc)=-1.d0*VcartLinout1
    wBC_(1:Nyloc*Nzloc)=-1.d0*WcartLinout1
  endif
  if (inx.eq.NProcX) then
    u_Basis_(local_length_Vel-Nyloc*Nzloc+1:local_length_Vel)=0.d0
    v_Basis_(local_length_Vel-Nyloc*Nzloc+1:local_length_Vel)=0.d0
    w_Basis_(local_length_Vel-Nyloc*Nzloc+1:local_length_Vel)=0.d0
  endif

  call StokesSolverMPI(uBC_,vBC_,wBC_,u_Basis_,v_Basis_,w_Basis_,p_Basis_,&
  tolDAGMG/100.d0,tolGMRES/100.d0)

  call StokesSolverMPI(uBC_,vBC_,wBC_,u_Basis_,v_Basis_,w_Basis_,p_Basis_,&
  tolDAGMG/100.d0,tolGMRES/100.d0)

  u_Basis_=u_Basis_+u_Undist_;
  v_Basis_=v_Basis_+v_Undist_;
  w_Basis_=w_Basis_+w_Undist_;

  PresTorqz_=0.d0

  call CalcSolventForceTorque_Sphd(p_Basis_,u_Basis_,v_Basis_,w_Basis_,LagOrderLapX,&
      StrainForcX_,StrainForcY_,StrainForcZ_,&
      PresForcx_,PresForcy_,PresForcz_,&
      StrainTorqX_,StrainTorqY_,StrainTorqZ_,PresTorqx_,PresTorqy_)
      if (irank.eq.0) print*,'Net Torque:',&
      StrainTorqX_+PresTorqx_,StrainTorqY_+PresTorqy_,StrainTorqZ_+PresTorqz_
      if (irank.eq.0) print*,'Net Force:',&
      StrainForcX_+PresForcx_,StrainForcY_+PresForcy_,StrainForcZ_+PresForcz_
end subroutine LinearBasisVelocity


subroutine NewtonianFieldsforPolymer
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'

  call VelGradLocalEvalAnalytical(&
    dudx_local_Newt,dvdx_local_Newt,dwdx_local_Newt,&
    dudy_local_Newt,dvdy_local_Newt,dwdy_local_Newt,&
    dudz_local_Newt,dvdz_local_Newt,dwdz_local_Newt,&
    uonp_local_Newt,vonp_local_Newt,wonp_local_Newt,&
    dudx_pert_local_Newt,dvdx_pert_local_Newt,dwdx_pert_local_Newt,&
    dudy_pert_local_Newt,dvdy_pert_local_Newt,dwdy_pert_local_Newt,&
    dudz_pert_local_Newt,dvdz_pert_local_Newt,dwdz_pert_local_Newt,&
    u_undist_local_elastic_grid,v_undist_local_elastic_grid,w_undist_local_elastic_grid)

end subroutine NewtonianFieldsforPolymer


subroutine VelGradandElastConvectionOperator
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8),dimension(1:local_length_Vel) :: U_velx,U_vely,U_velz,V_velx,V_vely,V_velz,W_velx,W_vely,W_velz

    call VelGradLocalEvalNonNewt(u_local_NonNewt,v_local_NonNewt,w_local_NonNewt,&
    dudx_local_NonNewt,dvdx_local_NonNewt,dwdx_local_NonNewt,&
    dudy_local_NonNewt,dvdy_local_NonNewt,dwdy_local_NonNewt,&
    dudz_local_NonNewt,dvdz_local_NonNewt,dwdz_local_NonNewt,&
    uonp_local_NonNewt,vonp_local_NonNewt,wonp_local_NonNewt,&
    dudx_pert_local_NonNewt,dvdx_pert_local_NonNewt,dwdx_pert_local_NonNewt,&
    dudy_pert_local_NonNewt,dvdy_pert_local_NonNewt,dwdy_pert_local_NonNewt,&
    dudz_pert_local_NonNewt,dvdz_pert_local_NonNewt,dwdz_pert_local_NonNewt)




    call MakeAxisUnique(uonp_local_NonNewt)
    call MakeAxisUnique(vonp_local_NonNewt)
    call MakeAxisUnique(wonp_local_NonNewt)
    call MakeAxisUnique(dudx_local_NonNewt)
    call MakeAxisUnique(dudy_local_NonNewt)
    call MakeAxisUnique(dudz_local_NonNewt)
    call MakeAxisUnique(dvdx_local_NonNewt)
    call MakeAxisUnique(dvdy_local_NonNewt)
    call MakeAxisUnique(dvdz_local_NonNewt)
    call MakeAxisUnique(dwdx_local_NonNewt)
    call MakeAxisUnique(dwdy_local_NonNewt)
    call MakeAxisUnique(dwdz_local_NonNewt)

    dudx_local=dudx_local_Newt+dudx_local_NonNewt
    dudy_local=dudy_local_Newt+dudy_local_NonNewt
    dudz_local=dudz_local_Newt+dudz_local_NonNewt
    dvdx_local=dvdx_local_Newt+dvdx_local_NonNewt
    dvdy_local=dvdy_local_Newt+dvdy_local_NonNewt
    dvdz_local=dvdz_local_Newt+dvdz_local_NonNewt
    dwdx_local=dwdx_local_Newt+dwdx_local_NonNewt
    dwdy_local=dwdy_local_Newt+dwdy_local_NonNewt
    dwdz_local=dwdz_local_Newt+dwdz_local_NonNewt

    uonp_local=uonp_local_Newt+uonp_local_NonNewt
    vonp_local=vonp_local_Newt+vonp_local_NonNewt
    wonp_local=wonp_local_Newt+wonp_local_NonNewt

    call Elastic_Convection_Operator_NonConsv_Indiv(&
    uonp_local,vonp_local,wonp_local,&
    CSRPsiConvA_X,CSRPsiConvJA_X,CSRPsiConvIA_X,&
    CSRPsiConvA_Y,CSRPsiConvJA_Y,CSRPsiConvIA_Y,&
    CSRPsiConvA_Z,CSRPsiConvJA_Z,CSRPsiConvIA_Z)


    ! print*, maxval(abs(CSRPsiConvA_X)), maxval(abs(CSRPsiConvA_Y)), maxval(abs(CSRPsiConvA_Z))
    if (rheology.eq.1) then
    dudx_pert_local=dudx_pert_local_Newt+dudx_pert_local_NonNewt
    dudy_pert_local=dudy_pert_local_Newt+dudy_pert_local_NonNewt
    dudz_pert_local=dudz_pert_local_Newt+dudz_pert_local_NonNewt
    dvdx_pert_local=dvdx_pert_local_Newt+dvdx_pert_local_NonNewt
    dvdy_pert_local=dvdy_pert_local_Newt+dvdy_pert_local_NonNewt
    dvdz_pert_local=dvdz_pert_local_Newt+dvdz_pert_local_NonNewt
    dwdx_pert_local=dwdx_pert_local_Newt+dwdx_pert_local_NonNewt
    dwdy_pert_local=dwdy_pert_local_Newt+dwdy_pert_local_NonNewt
    dwdz_pert_local=dwdz_pert_local_Newt+dwdz_pert_local_NonNewt
    call Elastic_Linear_Convection_Operator_NonConsv_Indiv(&
    u_undist_local_elastic_grid,v_undist_local_elastic_grid,w_undist_local_elastic_grid,&
    CSRPsiConvA_Linear_X,CSRPsiConvJA_Linear_X,CSRPsiConvIA_Linear_X,&
    CSRPsiConvA_Linear_Y,CSRPsiConvJA_Linear_Y,CSRPsiConvIA_Linear_Y,&
    CSRPsiConvA_Linear_Z,CSRPsiConvJA_Linear_Z,CSRPsiConvIA_Linear_Z)
    endif

end subroutine VelGradandElastConvectionOperator

subroutine TranlationResistivityMatrix
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'

real(8) :: pi,Bux,Buz,xi0,acothxi0,f1,f3
pi=datan(1.d0)*4.d0
xi0=dcosh(xh(1))
acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
Bux=1.d0/(xi0 - (-3.d0 + xi0**2)*acothxi0)
Buz=1.d0/(xi0 - (1.d0 + xi0**2)*acothxi0)

f1=16.d0*Bux*pi*focus;
f3=-8.d0*Buz*pi*focus;

Resistivty_Force=0.d0;
Resistivty_Force(1,1)=f1;
Resistivty_Force(2,2)=f1;
Resistivty_Force(3,3)=f3;

Mobility_Force=0.d0
Mobility_Force(1,1)=1.d0/f1;
Mobility_Force(2,2)=1.d0/f1;
Mobility_Force(3,3)=1.d0/f3;

end subroutine TranlationResistivityMatrix


subroutine RotationResistivityMatrix
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'

real(8) :: pi,Bux,Buz,xi0,acothxi0,q1,q3
pi=datan(1.d0)*4.d0
xi0=dcosh(xh(1))
acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))

q1=16.d0*pi/3.d0*focus**3* (1.d0-2.d0*xi0**2) /(xi0 -(xi0**2+1.d0)* acothxi0)
q3=16.d0*pi/3.d0*focus**3* (xi0**2-1.d0) /(xi0 -(xi0**2-1.d0)* acothxi0)

Bretherton=1.d0/(2.d0*xi0**2-1.d0)
! Bretherton constant is the ratio of torque with straining flow with 13 and 31
! as non-zero components to the rotational flow with angular velocity along a minor axis.
! 3 is the major axis.

Resistivty_Torque=0.d0;
Resistivty_Torque(1,1)=q1;
Resistivty_Torque(2,2)=q1;
Resistivty_Torque(3,3)=q3;

Mobility_Torque=0.d0
Mobility_Torque(1,1)=1.d0/q1;
Mobility_Torque(2,2)=1.d0/q1;
Mobility_Torque(3,3)=1.d0/q3;

end subroutine RotationResistivityMatrix

subroutine SolveResistivityAnalytical
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8):: traceS
if(viscsolve.eq.1) then
  call CalcSolventForceTorque_Sphd(&
    p_local_NonNewt,u_local_NonNewt,v_local_NonNewt,w_local_NonNewt,LagOrderLapX,&
    Non_Newt_StrainForcX_body,Non_Newt_StrainForcY_body,Non_Newt_StrainForcZ_body,&
    Non_Newt_PresForcx_body,Non_Newt_PresForcy_body,Non_Newt_PresForcz_body,&
    Non_Newt_StrainTorqX_body,Non_Newt_StrainTorqY_body,Non_Newt_StrainTorqZ_body,&
    Non_Newt_PresTorqx_body,Non_Newt_PresTorqy_body);Non_Newt_PresTorqZ_body=0.d0
  call CalcSolventForceTorque_Strain_Sphd(u_local_NonNewt,v_local_NonNewt,w_local_NonNewt,LagOrderLapX)
  call CalcSolventForceTorque_Strain_Sphd(u_local_Newt,v_local_Newt,w_local_Newt,LagOrderLapX)
  call CalcSolventForceTorque_Strain_Sphd(u_local_Newt+u_local_NonNewt,&
                                          v_local_Newt+v_local_NonNewt,&
                                          w_local_Newt+w_local_NonNewt,LagOrderLapX)
  call CalcElasticForceTorque_sphd( Poly_1_local,Poly_2_local,Poly_3_local,&
    Poly_4_local,Poly_5_local,Poly_6_local,ffeneP_local,&
    Elast_For_X_body,Elast_For_Y_body,Elast_For_Z_body,&
    Elast_Tor_X_body,Elast_Tor_Y_body,Elast_Tor_Z_body)

  NetNNForX_body = Non_Newt_StrainForcX_body + Non_Newt_PresForcX_body + Elast_For_X_body
  NetNNForY_body = Non_Newt_StrainForcY_body + Non_Newt_PresForcY_body + Elast_For_Y_body
  NetNNForZ_body = Non_Newt_StrainForcZ_body + Non_Newt_PresForcZ_body + Elast_For_Z_body
  NetNNTorX_body = Non_Newt_StrainTorqX_body + Non_Newt_PresTorqX_body + Elast_Tor_X_body
  NetNNTorY_body = Non_Newt_StrainTorqY_body + Non_Newt_PresTorqY_body + Elast_Tor_Y_body
  NetNNTorZ_body = Non_Newt_StrainTorqZ_body + Non_Newt_PresTorqZ_body + Elast_Tor_Z_body
  NetNNForX=NetNNForX_body;NetNNForY=NetNNForY_body;NetNNForZ=NetNNForZ_body
  call RotateVectorSpace(NetNNForX,NetNNForY,NetNNForZ)
  NetNNTorX=NetNNTorX_body;NetNNTorY=NetNNTorY_body;NetNNTorZ=NetNNTorZ_body
  call RotateVectorSpace(NetNNTorX,NetNNTorY,NetNNTorZ)
else
  NetNNForX_body = 0.d0;   NetNNForY_body = 0.d0;   NetNNForZ_body = 0.d0
  NetNNTorX_body = 0.d0;   NetNNTorY_body = 0.d0;   NetNNTorZ_body = 0.d0
endif
if (forcefree.eq.1) then
  Uniform_1=U_far_Imposed;Uniform_2=V_far_Imposed;Uniform_3=W_far_Imposed
  call RotateVectorBody(Uniform_1,Uniform_2,Uniform_3)
  Ext_force_body_X=Ext_force_space_X;
  Ext_force_body_Y=Ext_force_space_Y;
  Ext_force_body_Z=Ext_force_space_Z
  call RotateVectorBody(Ext_force_body_X, Ext_force_body_Y, Ext_force_body_Z)
  grav_body_X=grav_space_X;
  grav_body_Y=grav_space_Y;
  grav_body_Z=grav_space_Z
  call RotateVectorBody(grav_body_X,grav_body_Y,grav_body_Z)
  U_particle_body=Uniform_1+ Mobility_Force(1,1)*(grav_body_X+Ext_force_body_X+NetNNForX_body)
  V_particle_body=Uniform_2+ Mobility_Force(2,2)*(grav_body_Y+Ext_force_body_Y+NetNNForY_body)
  W_particle_body=Uniform_3+ Mobility_Force(3,3)*(grav_body_Z+Ext_force_body_Z+NetNNForZ_body)
endif
if (torqueFree.eq.1) then
  call ImposedVelGradInBody
  traceS=(FardudxBody+FardvdyBody+FardwdzBody)/3.d0
  FardudxBody=FardudxBody-traceS
  FardvdyBody=FardvdyBody-traceS
  FardwdzBody=FardwdzBody-traceS
  ! Straining1=Strain_Flow1*[-0.5,0,0; 0,-0.5,0; 0,0,1]
  ! Straining2=Strain_Flow2*[  1,0,0;    0,-1,0; 0,0,0]
  ! Straining1+Straining2=[Strain_Flow2-0.5*Strain_Flow1,0,0;
  !                        0,-Strain_Flow2-0.5*Strain_Flow1,0; 0,0,Strain_Flow1]
  ! Therefore: Strain_Flow1=FardwdzBody
  ! and        Strain_Flow2=(FardudxBody-FardvdyBody)/2

  Strain_Flow4=(FardudzBody+FardwdxBody)/2.d0;
  Strain_Flow5=(FardwdyBody+FardvdzBody)/2.d0;
  Rotation_Flow1=(FardvdxBody-FardudyBody)/2.d0;
  Rotation_Flow2=(FardudzBody-FardwdxBody)/2.d0;
  Rotation_Flow3=(FardwdyBody-FardvdzBody)/2.d0;
  ! if (irank.eq.0)print*,'Bretherton',&
  ! Rotation_Flow3,Rotation_Flow2,Rotation_Flow1,Strain_Flow5,Strain_Flow4,Bretherton
  Ext_torque_body_X=Ext_torque_space_X;
  Ext_torque_body_Y=Ext_torque_space_Y;
  Ext_torque_body_Z=Ext_torque_space_Z
  call RotateVectorBody(Ext_torque_body_X, Ext_torque_body_Y, Ext_torque_body_Z)

  omegabodyX=Rotation_Flow3-1.d0*Strain_Flow5*Bretherton&
  +Mobility_Torque(1,1)*(Ext_torque_body_X+NetNNTorX_body)
  omegabodyY=Rotation_Flow2+Strain_Flow4*Bretherton&
  +Mobility_Torque(2,2)*(Ext_torque_body_Y+NetNNTorY_body)
  omegabodyZ=Rotation_Flow1                        &
  +Mobility_Torque(3,3)*(Ext_torque_body_Z+NetNNTorZ_body)
  if (IRANK.eq.0) print*, 'Angular Velocity from Stokes (body frame):',&
    omegabodyX,omegabodyY,omegabodyZ
endif

! Uniform_1, Uniform_2, Uniform_3, Strain_Flow1, Strain_Flow2, Strain_Flow3,
! Strain_Flow4, Strain_Flow5 are redefined in terms of flow at infinity relative
! to the particle
call VelAndVelGradBodyGrid

end subroutine SolveResistivityAnalytical

subroutine NewtonianStressletBasis

  use module_grid
  use module_MPI
  use module_rheology
  implicit none
  include 'mpif.h'

  real(8) :: pi,xi0,acothxi0,acoshxi0
  pi=datan(1.d0)*4.d0
  xi0=dcosh(xh(1))
  acothxi0=0.5d0*dlog((xi0+1.d0)/(xi0-1.d0))
  acoshxi0=asin(1.d0/xi0)
  !Stresslet_Rotation_Flow1_23=Stresslet_Rotation_Flow1_32
  ! =-1*Stresslet_Rotation_Flow2_13=-1*Stresslet_Rotation_Flow2_31
  ! All components of Stresslet_Rotation_Flow3 and other ones of
  ! Stresslet_Rotation_Flow1 and Stresslet_Rotation_Flow2 are zero
  Stresslet_Rotation_Flow1_23=(2*focus**2*Pi*xi0*(3*(-1 + xi0**2) &
  + (2 - 3*xi0**2)*dsqrt(-1 + xi0**2)*acoshxi0))/(-xi0 + (1 + xi0**2)*acothxi0)

  ! Stresslet_Strain_Flow1_33=-2*Stresslet_Strain_Flow1_11=-2*Stresslet_Strain_Flow1_22
  ! and other components of Strain_Flow1 stresslet are zero
 Stresslet_Strain_Flow1_33=(4.d0*focus**2*Pi*dsqrt(-1.d0 + xi0**2)*(-3.d0*xi0*dsqrt(-1.d0 + xi0**2) &
 + xi0*(-2.d0 + 3.d0*xi0**2)*acoshxi0 + acothxi0*(dsqrt(-1.d0 + xi0**2)*(-2.d0 + 3.d0*xi0**2) &
 + xi0**2*(4.d0 - 3.d0*xi0**2)*acoshxi0)))/&
 (-9.d0*xi0 + (-3.d0 + 9.d0*xi0**2)*acothxi0)

 Stresslet_Strain_Flow2_11=(8.d0*focus**2*Pi*xi0*(-1.d0 + xi0**2 &
 - (-2.d0 + xi0**2)*dsqrt(-1.d0 + xi0**2)*acoshxi0))&
 /(5.d0*xi0 - 3.d0*xi0**3 + 3.d0*(-1.d0 + xi0**2)**2*acothxi0)
 ! Stresslet_Strain_Flow2_11=-1*Stresslet_Strain_Flow2_22=Stresslet_Strain_Flow3_12=Stresslet_Strain_Flow3_21
 ! and other components of Strain_Flow2 and Strain_Flow3 are zero
 Stresslet_Strain_Flow4_13= (4.d0*focus**2*Pi*dsqrt(-1.d0 + xi0**2)*(2.d0*xi0*(dsqrt(-1.d0 + xi0**2) &
 + acoshxi0 - xi0**2.d0*acoshxi0) + acothxi0*((1.d0 - 2.d0*xi0**2)*dsqrt(-1.d0 + xi0**2) &
 + xi0**2*(-3.d0 + 2.d0*xi0**2)*acoshxi0)))/ &
((2.d0 - 3.d0*xi0**2 + 3.d0*xi0*(-1.d0 + xi0**2)*acothxi0)*(-xi0 + (1.d0 + xi0**2)*acothxi0))
 ! Stresslet_Strain_Flow4_13=Stresslet_Strain_Flow4_31=Stresslet_Strain_Flow5_23=Stresslet_Strain_Flow5_32

end subroutine NewtonianStressletBasis

subroutine CheckRestart ! Check if restarted
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: kkk
  if (Start_for_first_time.eq.1)then ! if we start the simulation for the first time
    time = 0.d0
    itimestep = 0;prevprintVTS=0;
    if (slowlystart.eq.1.or.adaptivetimestep.eq.1) then
    deltatfirst=deltat/10.d0;deltatread=deltat;
    deltat=deltatfirst;deltatChanged=0;
  else
  InitialTransientstart=0
  InitialTransientend=4
    endif
    call NewtonianFieldsforPolymer
    if (rheology.eq.1) call CalculateandPrintRheology ! Output rheology related parameters
    if (outputvtsfile.eq.1.and.mod(itimestep,outputVTSfrequency).eq.0) then
      call OutputVTSRotate(out_path_ParaView) ! Output files to view in paraview
      counterVTSOUT=counterVTSOUT+1
    endif
  else
    do kkk=0,NPROC-1
      if (IRANK.eq.kkk) call Read_Checkpoint(out_path_checkpoint)
      call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    enddo
    call VelAndVelGradBodyGrid
    if (viscsolve.eq.1) call VelGradandElastConvectionOperator

    call Poly_Stretch_Relax(dudx_local,dvdx_local,dwdx_local,&
    dudy_local,dvdy_local,dwdy_local,&
    dudz_local,dvdz_local,dwdz_local,&
    Poly_1_local,Poly_2_local,Poly_3_local,Poly_4_local,Poly_5_local,Poly_6_local,&
    ffeneP_local,&
    Stretch_Relax_local_1,Stretch_Relax_local_2,Stretch_Relax_local_3,&
    Stretch_Relax_local_4,Stretch_Relax_local_5,Stretch_Relax_local_6)

    call ConvectionLocalIndivEval(Poly_1_local-PsiPoly_1_OU,Poly_1_Conv)
    call ConvectionLocalIndivEval(Poly_2_local-PsiPoly_2_OU,Poly_2_Conv)
    call ConvectionLocalIndivEval(Poly_3_local-PsiPoly_3_OU,Poly_3_Conv)
    call ConvectionLocalIndivEval(Poly_4_local-PsiPoly_4_OU,Poly_4_Conv)
    call ConvectionLocalIndivEval(Poly_5_local-PsiPoly_5_OU,Poly_5_Conv)
    call ConvectionLocalIndivEval(Poly_6_local-PsiPoly_6_OU,Poly_6_Conv)

    if (rheology.eq.1) then
    call Poly_Stretch_Relax_linear(dudx_pert_local,dvdx_pert_local,dwdx_pert_local,&
    dudy_pert_local,dvdy_pert_local,dwdy_pert_local,&
    dudz_pert_local,dvdz_pert_local,dwdz_pert_local,&
    c_Poly_1_lin_local,c_Poly_2_lin_local,c_Poly_3_lin_local,c_Poly_4_lin_local,c_Poly_5_lin_local,c_Poly_6_lin_local,&
    PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU,&
    Stretch_Relax_local_lin_1,Stretch_Relax_local_lin_2,Stretch_Relax_local_lin_3,&
    Stretch_Relax_local_lin_4,Stretch_Relax_local_lin_5,Stretch_Relax_local_lin_6)
    call ConvectionLocalEvalIndivLin(c_Poly_1_lin_local,c_Poly_1_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_2_lin_local,c_Poly_2_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_3_lin_local,c_Poly_3_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_4_lin_local,c_Poly_4_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_5_lin_local,c_Poly_5_Conv)
    call ConvectionLocalEvalIndivLin(c_Poly_6_lin_local,c_Poly_6_Conv)
    endif
  endif
end subroutine CheckRestart

subroutine EvolvePolymerConfiguration
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  if (iTimeStep.eq.1) then
    if (infgrad.eq.1) then
     call PolySolverEuler_0U(PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU)
    endif
    if(irank.eq.0) print*,' ---- Undisturbed Configurations ---- ',&
            PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU
    call PolySolverEuler(Poly_1_local,Poly_2_local,Poly_3_local,&
    Poly_4_local,Poly_5_local,Poly_6_local)
  else
    if (infgrad.eq.1) then
     call PolySolverCrankNich_0U(PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU)
    endif
    if(irank.eq.0) print*,' ---- Undisturbed Configurations ---- ',&
            PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU
    call PolySolverCrankNich(Poly_1_local,Poly_2_local,Poly_3_local,&
    Poly_4_local,Poly_5_local,Poly_6_local)
  endif
  CFLeffective=maxallPoly*deltat/lineelem_min
end subroutine EvolvePolymerConfiguration

subroutine kiterationResidual
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  integer :: bb
    Local_Residual_ElasticStress=0.d0
    do bb=1,local_length_Vel
      Local_Residual_ElasticStress=Local_Residual_ElasticStress+(DivElastULocal(bb)-DivElastULocalkm1(bb))**2&
      +(DivElastVLocal(bb)-DivElastVLocalkm1(bb))**2+(DivElastWLocal(bb)-DivElastWLocalkm1(bb))**2
    end do
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    call MPI_Reduce(Local_Residual_ElasticStress, Residual_ElasticStress, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD,mpierr)
    IF (IRANK.eq.0) Residual_ElasticStress=dsqrt(Residual_ElasticStress)/(6.d0*float((Nx+1)*(Ny+1)*(Nz+1)))
    call MPI_Bcast(Residual_ElasticStress, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD,mpierr);
    !keepiteratingK=1
    !IF (IRANK.eq.0) print*,'Residual_ElasticStress is', Residual_ElasticStress,&
    !' and maxErrorElastic is', maxErrorElastic
    !if (Residual_ElasticStress.lt.maxErrorElastic) keepiteratingK=0
end subroutine kiterationResidual

subroutine ConcEvolution
  use module_grid
  use module_MPI
  implicit none
  include 'mpif.h'
  real(8), dimension(1:local_length_Vel) :: crhs_,poly_conc_conv
  integer :: iterdagmguse,ifirstlistrankuse,kkk

  call AnalyticalVelGrid(u_local_Newt,v_local_Newt,w_local_Newt)
  call Elastic_Convection_Operator_conc(&
  u_local_Newt+u_local_NonNewt,&
  v_local_Newt+v_local_NonNewt,&
  w_local_Newt+w_local_NonNewt,&
  CSRPsiConvA_conc_X,CSRPsiConvJA_conc_X,CSRPsiConvIA_conc_X,&
  CSRPsiConvA_conc_Y,CSRPsiConvJA_conc_Y,CSRPsiConvIA_conc_Y,&
  CSRPsiConvA_conc_Z,CSRPsiConvJA_conc_Z,CSRPsiConvIA_conc_Z)

  call ConvectionLocal_conc(poly_conc,poly_conc_conv)
  call SetupFor_PolyConc ! DAGMG Requires re-setup for concentration solver
  crhs_ = (poly_conc-poly_conc_conv*deltat)/WeightLapLoc_conc
  if (Peclet_polymer_c.lt.1e-2) crhs_ = 0.d0
  if (inx.eq.1)  crhs_(1:NyLoc*NzLoc) = poly_conc_in/WeightLapLoc_conc(1:NyLoc*NzLoc)
  if (inx.eq.NProcX) crhs_(local_length_Vel-NyLoc*NzLoc+1:local_length_Vel) = poly_conc_out
  if (inx.eq.1) poly_conc(1:NyLoc*NzLoc) = poly_conc_in/WeightLapLoc_conc(1:NyLoc*NzLoc)
  if (inx.eq.NProcX) poly_conc(local_length_Vel-NyLoc*NzLoc+1:local_length_Vel) = poly_conc_out
    
  iterdagmguse=iterdagmg
  ifirstlistrankuse=ifirstlistrank
  call dagmgpar (local_length_Vel , CSRLapALoc_conc,CSRLapJALoc_conc,CSRLapIALoc_conc , crhs_ , poly_conc ,&
  ijobSolve , iprintDAGMG , nrestDAGMG , iterdagmguse , tolDAGMG/100.d0, &
  MPI_COMM_WORLD, listrank_lap_conc ,ifirstlistrankuse )
if (inx.eq.1.and.iny.eq.1) print*,'poly_conc',poly_conc(Nyloc*Nzloc+10)
  ! if (mod(itimestep,outputVTSfrequency).eq.0)then 
  ! do kkk=0,NPROC-1            
  !   if (IRANK.eq.kkk) then 
  !     call OutputDat_conc(itimestep,'polyconc',len('polyconc'),poly_conc)
  !   endif
  ! call MPI_Barrier(MPI_COMM_WORLD,mpierr)  
  ! enddo   
  ! endif 
  call Polyconpres(poly_conc,poly_conc_pres)
  if (irank.eq.0) print*,'--------------------- ConcEvolution Done ---------------------'
  call SetupFor_Momentum ! DAGMG Requires re-setup for momentum solver
end subroutine ConcEvolution