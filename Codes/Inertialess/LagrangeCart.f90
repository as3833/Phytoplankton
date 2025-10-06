!===============================================================================
!Lagrange Second Derivative weights: For d2Ux2 for U grid
!===============================================================================
subroutine Lagranged2dx2local(xh,Nx,Order,min_index_Nx_vel,max_index_Nx_vel,LapCoeff)
  implicit none
  integer, intent(in) :: Nx, Order,min_index_Nx_vel,max_index_Nx_vel
  real(8), dimension(1:Nx), intent(in) :: xh
  integer :: N, i,jmin,jmax,pp,m,Length,w,p,l,i_local
  real(8), dimension(1:max_index_Nx_vel-min_index_Nx_vel+1,1:Order+1) :: dljdx,d2ljdx2
  real(8), dimension(1:max_index_Nx_vel-min_index_Nx_vel+1,1:Order+1),intent(out) :: LapCoeff
  real(8), dimension(1:Order+1):: xhuse
  real(8) :: xhchose, ljpre, ljpre2
  N=Order/2
  d2ljdx2=0.d0;dljdx=0.d0

  Length=Order+1
  do i=min_index_Nx_vel,max_index_Nx_vel
    i_local=i-min_index_Nx_vel+1
    xhchose=xh(i)
    jmin=i-N;jmax=i+N
    jmin=max(jmin,1);jmax=min(jmax,Nx)
    if (jmin.eq.1)  jmax=1+Order
    if (jmax.eq.Nx) jmin=Nx-Order
    xhuse=0.d0
    do w=1,Length;
      xhuse(w)=xh(jmin+w-1);
    enddo
    do pp=1,Length

      do p=1,length
        if (p.ne.pp) then
          ljpre=1.d0/(xhuse(pp)-xhuse(p))
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xhchose-xhuse(m))/(xhuse(pp)-xhuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
      dljdx(i_local,pp)=dljdx(i_local,pp)/dtanh(xh(i))

      do p=1,length
        if (p.ne.pp) then

          ljpre2=0.d0
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=1.d0/(xhuse(pp)-xhuse(m))
              do l=1,Length
                if (l.ne.pp .and. l.ne.p) then
                  if (l.ne.m) ljpre=ljpre*(xhchose-xhuse(l))/(xhuse(pp)-xhuse(l))
                endif
              enddo
              ljpre2=ljpre2+ljpre
            endif
          enddo

          d2ljdx2(i_local,pp)=d2ljdx2(i_local,pp)+ljpre2/(xhuse(pp)-xhuse(p))
        endif
      enddo
    enddo
  enddo
  LapCoeff=dljdx+d2ljdx2

end subroutine Lagranged2dx2local

!===============================================================================
!Lagrange Second Derivative weights: For d2dy2
!===============================================================================
subroutine Lagranged2dy2local(yh,Ny,Order,min_index_Ny_vel,max_index_Ny_vel,LapCoeff)
  implicit none
  integer, intent(in) :: Ny, Order,min_index_Ny_vel,max_index_Ny_vel
  real(8), dimension(1:Ny), intent(in) :: yh
  integer :: N, i,jmin,jmax,pp,m,Length,w,p,l,i_local
  real(8), dimension(1:max_index_Ny_vel-min_index_Ny_vel+1,1:Order+1) :: dljdy,d2ljdy2
  real(8), dimension(1:max_index_Ny_vel-min_index_Ny_vel+1,1:Order+1),intent(out) :: LapCoeff
  real(8), dimension(1:Order+1):: yuse
  real(8) :: ychose, ljpre,ljpre2, pi
  pi=datan(1.d0)*4.d0
  N=Order/2
  d2ljdy2=0.d0;dljdy=0.d0
  Length=Order+1
  do i=min_index_Ny_vel,max_index_Ny_vel
    i_local=i-min_index_Ny_vel+1
    ychose=yh(i)
    jmin=i-N;jmax=i+N
    yuse=0.d0
    do w=1,Length
      if (jmin+w-1 .lt. 1) then ! Other side of the axis
        yuse(w)=-1.d0*yh(-(jmin+w-1)+1)
      elseif (jmin+w-1 .gt. Ny) then
        yuse(w)=2.d0*pi-yh(2*Ny-(jmin+w-1)+1)! Other side of the axis
      else
        yuse(w)=yh(jmin+w-1)
      endif
    enddo
    do pp=1,Length

      do p=1,length
        if (p.ne.pp) then
          ljpre=1.d0/(yuse(pp)-yuse(p))
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(ychose-yuse(m))/(yuse(pp)-yuse(m))
            endif
          enddo
          dljdy(i_local,pp)=dljdy(i_local,pp)+ljpre
        endif
      enddo
      dljdy(i_local,pp)=dljdy(i_local,pp)/dtan(yh(i))

      do p=1,length
        if (p.ne.pp) then

          ljpre2=0.d0
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=1.d0/(yuse(pp)-yuse(m))
              do l=1,Length
                if (l.ne.pp .and. l.ne.p) then
                  if (l.ne.m) ljpre=ljpre*(ychose-yuse(l))/(yuse(pp)-yuse(l))
                endif
              enddo
              ljpre2=ljpre2+ljpre
            endif
          enddo
          d2ljdy2(i_local,pp)=d2ljdy2(i_local,pp)+ljpre2/(yuse(pp)-yuse(p))
        endif
      enddo

    enddo
  enddo
  LapCoeff=dljdy+d2ljdy2
end subroutine Lagranged2dy2local

!===============================================================================
!Lagrange Second Derivative weights: For d2dz2
!===============================================================================
subroutine Lagranged2dz2local(zh,Nz,Order,min_index_Nz_vel,max_index_Nz_vel,lj)
  implicit none

  integer, intent(in) :: Nz, Order,min_index_Nz_vel,max_index_Nz_vel
  real(8), dimension(1:Nz), intent(in) :: zh
  integer :: N, i,jmin,jmax,pp,m,Length,w,p,l,i_local
  real(8), dimension(1:max_index_Nz_vel-min_index_Nz_vel+1,1:Order+1),intent(out) :: lj
  real(8), dimension(1:Order+1):: zuse
  real(8) :: zchose, ljpre,ljpre2
  N=Order/2
  lj=0.d0
  Length=Order+1
  do i=min_index_Nz_vel,max_index_Nz_vel
    i_local=i-min_index_Nz_vel+1
    zchose=zh(i)
    jmin=i-N;jmax=i+N
    zuse=0.d0
    do w=1,Length
      if (jmin+w-1 .lt. 1) then ! Periodicity
        zuse(w)=zh((jmin+w-1)+Nz-1)-zh(Nz)
      elseif (jmin+w-1 .gt. Nz) then
        zuse(w)=zh(Nz)+zh((jmin+w-1)-Nz+1)! Periodicity
      else
        zuse(w)=zh(jmin+w-1)
      endif
    enddo
    do pp=1,Length

      do p=1,length
        if (p.ne.pp) then

          ljpre2=0.d0
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=1.d0/(zuse(pp)-zuse(m))
              do l=1,Length
                if (l.ne.pp .and. l.ne.p) then
                  if (l.ne.m) ljpre=ljpre*(zchose-zuse(l))/(zuse(pp)-zuse(l))
                endif
              enddo
              ljpre2=ljpre2+ljpre
            endif
          enddo


          lj(i_local,pp)=lj(i_local,pp)+ljpre2/(zuse(pp)-zuse(p))
        endif
      enddo

    enddo
  enddo
end subroutine Lagranged2dz2local

!===============================================================================
! Sum of the matrices multiplied with U in dUdx and d2Udx2 in U equation along with coordinate related factors
!===============================================================================
subroutine LaplacianXLocal(Order,Nx_local,Ny_local,Nz_local,Nx,local_length_Vel,&
  min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  Ny6_local,Nz6_local,Ny7_local,Nz7_local,Add6,Add7,Nx7,&
  LapCoeffXX,LapCoeffX,polyConcDricWt,polyConcNeumWt,hx,&
  Matx,AddressMatx)
  implicit none
  integer, intent(in) ::  Order,Nx_local,Ny_local,Nz_local,Nx,local_length_Vel
  integer, intent(in) ::  min_index_Nx_vel,max_index_Nx_vel
  integer, intent(in) ::  min_index_Ny_vel,max_index_Ny_vel
  integer, intent(in) ::  min_index_Nz_vel,max_index_Nz_vel
  integer, intent(in) ::  Ny6_local,Nz6_local,Ny7_local,Nz7_local,Add6,Add7,Nx7
  real(8),dimension(1:Nx_local,1:Order+1),intent(in):: LapCoeffXX,LapCoeffX
  real(8),dimension(1:local_length_Vel),intent(in):: hx
  real(8), intent(in) :: polyConcDricWt,polyConcNeumWt
  integer :: N,jmin,jmax,i1,i2,i3,Length,ww,jcheck,jmintemp,jmaxtemp,i1_local,i2_local,i3_local,bb,AddressX,Addrs

  real(8),dimension(1:local_length_Vel,1:Order+1),intent(out):: Matx
  integer,dimension(1:local_length_Vel,1:Order+1),intent(out):: AddressMatx

  N=Order/2;AddressMatx=0;Matx=0.d0;Length=Order+1;
  do i1=min_index_Nx_vel,max_index_Nx_vel
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local
        jmin=i1-N;jmax=i1+N
        jmintemp=max(jmin,1);jmaxtemp=min(jmax,Nx)
        jcheck= N +1+jmax-jmaxtemp+jmin-jmintemp
        jmin=jmintemp;jmax=jmaxtemp
        if (jmin.eq.1)  jmax=1+Order
        if (jmax.eq.Nx) jmin=Nx-Order
        do ww=1,Length
          AddressX=(jmin+ww-1)-min_index_Nx_vel+1
          Addrs=i2_local+(i3_local-1)*Ny_local+(AddressX-1)*Ny_local*Nz_local ! Box 1
          if (AddressX.gt.Nx_local)&
          Addrs=Add6+i2_local+(i3_local-1)*Ny6_local+(AddressX-Nx_local-1)*Ny6_local*Nz6_local ! Box 6
          if (AddressX.le.0) &
          Addrs=Add7+i2_local+(i3_local-1)*Ny7_local+(AddressX+Nx7-1)*Ny7_local*Nz7_local ! Box 7
          if (ww.lt.jcheck) then
            AddressMatx(bb,ww)=Addrs
            if (i1 .gt. 1) then 
            Matx(bb,ww)=LapCoeffXX(i1_local,ww)/hx(bb)**2
            else
            Matx(bb,ww)=LapCoeffX(i1_local,ww)/hx(bb)*polyConcNeumWt
            endif 
          elseif (ww.gt.jcheck) then
            AddressMatx(bb,ww-1)=Addrs
            if (i1 .gt. 1) then 
            Matx(bb,ww-1)=LapCoeffXX(i1_local,ww)/hx(bb)**2
            else
            Matx(bb,ww-1)=LapCoeffX(i1_local,ww)/hx(bb)*polyConcNeumWt
            endif 
          else
            AddressMatx(bb,Length)=Addrs
            if (i1 .gt. 1) then 
            Matx(bb,Length)=LapCoeffXX(i1_local,ww)/hx(bb)**2
            else
            Matx(bb,Length)=LapCoeffX(i1_local,ww)/hx(bb)*polyConcNeumWt+polyConcDricWt
            endif 
          endif
          if (Addrs.lt.1) STOP 'Error in LaplacianXLocal'
        enddo
      enddo;
    enddo;
  enddo
end subroutine LaplacianXLocal

!===============================================================================
! Sum of the matrices multiplied with U in dUdy and d2Udy2 in U equation along with coordinate related factors
!===============================================================================
subroutine LaplacianYLocal(Order,Ny_local,Nz_local,Ny,Nz,local_length_Vel,&
  min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  Ny2_local,Nz2_local,Ny3_local,Nz3_local,Add2,Add3,iny,NProcY,NProcZ,&
  Block2,Block3,listrank_lap_len,&
  BlockyArray,min_index_Nz_vel_block,max_index_Nz_vel_block,&
  Ny_local_block,Nz_local_block,Nx_local_block,&
  LapCoeffYY,hx,Maty,AddressMaty,listrank_lap)
  implicit none
  integer, intent(in) ::  Order,Ny_local,Nz_local,Ny,Nz,local_length_Vel
  integer, intent(in) ::  min_index_Nx_vel,max_index_Nx_vel
  integer, intent(in) ::  min_index_Ny_vel,max_index_Ny_vel
  integer, intent(in) ::  min_index_Nz_vel,max_index_Nz_vel
  integer, intent(in) ::  Ny2_local,Nz2_local,Ny3_local,Nz3_local,Add2,Add3,iny,NProcY,NProcZ
  integer, intent(in) ::  Block2,Block3,listrank_lap_len
  integer, dimension(1:NProcZ),intent(in) :: BlockyArray
  integer, dimension(1:NProcZ),intent(in) :: min_index_Nz_vel_block,max_index_Nz_vel_block
  integer, dimension(1:NProcZ),intent(in) :: Ny_local_block,Nz_local_block,Nx_local_block
  real(8), dimension(1:Ny_local,1:Order+1),intent(in):: LapCoeffYY
  real(8), dimension(1:local_length_Vel),intent(in):: hx
  integer, dimension(1:listrank_lap_len ), intent(inout) :: listrank_lap

  integer :: N,jmin,jmax,i1,i2,i3,Length,ww,i3kstar,bb,AddressY,AddressZ
  integer :: i1_local,i2_local,i3_local,Addrs,jj,jchose,NelPrev

  real(8),dimension(1:local_length_Vel,1:Order+1),intent(out):: Maty
  integer,dimension(1:local_length_Vel,1:Order+1),intent(out):: AddressMaty

  N=Order/2;Length=Order+1;Maty=0.d0;AddressMaty=0
  do i1=min_index_Nx_vel,max_index_Nx_vel!2,Nx-1
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      if (i3.le.(Nz-1)/2+1) then ! Other side of the axis
        i3kstar       = (Nz-1)/2+i3
      else
        i3kstar       = i3-(Nz-1)/2
      endif
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local
        jmin=i2-N;jmax=i2+N
        do ww=1,Length
          AddressZ=i3kstar
          if (jmin+ww-1 .lt. 1) then ! Box 1
            AddressY=-(jmin+ww-1)+1;! Other side of the axis
            if (min_index_Ny_vel.ne.1) STOP 'Something is wrong here: 1'
          elseif (jmin+ww-1 .gt. Ny) then ! Box 1
            AddressY=2*Ny-(jmin+ww-1)+1;! Other side of the axis
            if (max_index_Ny_vel.ne.Ny) STOP 'Something is wrong here: Ny'
          else
            AddressY=jmin+ww-1;AddressZ=i3
          endif
          AddressY=AddressY-min_index_Ny_vel+1 ! Adjusting relative to the local indices
          Addrs=AddressY+(AddressZ-min_index_Nz_vel)*Ny_local+(i1_local-1)*Ny_local*Nz_local ! Box 1

          if (AddressY.le.0.or.AddressY.gt.Ny_local) then
            if(AddressZ.ne.i3) STOP 'AddressZ should be i3 if we are looking for y in neighbouring subdomain '
            if (NProcY.gt.2)then
              if (iny.gt.1.and.iny.lt.NProcY)then
                if (AddressY.gt.Ny_local) then
                  Addrs=Add2+(AddressY-Ny_local)+(i3_local-1)*Ny2_local+(i1_local-1)*Ny2_local*Nz2_local ! Box 2
                  listrank_lap(Addrs-local_length_Vel)=Block2
                endif
                if (AddressY.le.0) then
                  Addrs=Add3+(AddressY+Ny3_local)+(i3_local-1)*Ny3_local+(i1_local-1)*Ny3_local*Nz3_local ! Box 3
                  listrank_lap(Addrs-local_length_Vel)=Block3
                endif
              else
                if (AddressY.le.0.and.iny.eq.1) STOP &
                '1st Ny processor: Should not be using points from previous processor as there is none'
                if (AddressY.gt.Ny_local.and.iny.eq.NProcY) STOP &
                'Last Ny processor: Should not be using points from next processor as there is none'
                ! ---- Find the right neightbouring processor of z neighbors ----
                jchose=1
                do jj=2,NProcZ
                  if (i3.gt.max_index_Nz_vel_block(jj-1)) jchose=jj
                enddo
                NelPrev=0
                do jj=2,jchose
                  NelPrev=NelPrev+Ny_local_block(jj-1)*Nz_local_block(jj-1)*Nx_local_block(jj-1)
                enddo
                if (AddressY.gt.Ny_local) then
                  Addrs=Add2+NelPrev+(AddressY-Ny_local)&
                  +(i3-min_index_Nz_vel_block(jchose))*Ny_local_block(jchose)&
                  +(i1_local-1)*Ny_local_block(jchose)*Nz_local_block(jchose) ! Box 2
                  listrank_lap(Addrs-local_length_Vel)=BlockyArray(jchose)
                endif
                if (AddressY.le.0) then
                  Addrs=Add3+NelPrev+(AddressY+Ny_local_block(jchose))&
                  +(i3-min_index_Nz_vel_block(jchose))*Ny_local_block(jchose)&
                  +(i1_local-1)*Ny_local_block(jchose)*Nz_local_block(jchose) ! Box 3
                  listrank_lap(Addrs-local_length_Vel)=BlockyArray(jchose)
                endif
              endif
            endif
            if (NProcY.eq.2)then
              if (AddressY.gt.Ny_local) then
                Addrs=Add2+(AddressY-Ny_local)+(i3-1)*Ny2_local+(i1_local-1)*Ny2_local*Nz2_local ! Box 2
                listrank_lap(Addrs-local_length_Vel)=Block2
              endif
              if (AddressY.le.0) then
                Addrs=Add3+(AddressY+Ny3_local)+(i3-1)*Ny3_local+(i1_local-1)*Ny3_local*Nz3_local ! Box 3
                listrank_lap(Addrs-local_length_Vel)=Block3
              endif
            endif
          endif
          Maty(bb,ww)=LapCoeffYY(i2_local,ww)/hx(bb)**2
          AddressMaty(bb,ww)=Addrs
          if (Addrs.lt.1) STOP 'Error in LaplacianYLocal'
        enddo
      enddo;
    enddo;
  enddo
end subroutine LaplacianYLocal

!===============================================================================
! Sum of the matrices multiplied with U in d2Udz2 in U equation along with coordinate related factors
!===============================================================================
subroutine LaplacianZLocal(Order,Ny_local,Nz_local,Nz,local_length_Vel,&
  min_index_Nx_vel,max_index_Nx_vel,&
  min_index_Ny_vel,max_index_Ny_vel,&
  min_index_Nz_vel,max_index_Nz_vel,&
  Block4,Block5,listrank_lap_len,&
  Ny4_local,Nz4_local,Ny5_local,Nz5_local,Add4,Add5,&
  iny,inz,NProcY,&
  LapCoeffZZ,hz,&
  Matz,AddressMatz,listrank_lap)
  implicit none
  integer, intent(in) ::  Order,Ny_local,Nz_local,Nz,local_length_Vel
  integer, intent(in) ::  min_index_Nx_vel,max_index_Nx_vel
  integer, intent(in) ::  min_index_Ny_vel,max_index_Ny_vel
  integer, intent(in) ::  min_index_Nz_vel,max_index_Nz_vel
  integer, intent(in) ::  Block4,Block5,listrank_lap_len
  integer, intent(in) ::  Ny4_local,Nz4_local,Ny5_local,Nz5_local,Add4,Add5
  integer, intent(in) ::  iny,inz,NProcY
  real(8),dimension(1:Nz,1:Order+1),intent(in):: LapCoeffZZ
  real(8),dimension(1:local_length_Vel),intent(in):: hz
  integer, dimension(1:listrank_lap_len ), intent(inout) :: listrank_lap

  integer :: N,jmin,jmax,i1,i2,i3,Length,ww,AddressZ,i1_local,i2_local,i3_local,bb,Addrs

  real(8),dimension(1:local_length_Vel,1:Order+1),intent(out):: Matz
  integer,dimension(1:local_length_Vel,1:Order+1),intent(out):: AddressMatz

  N=Order/2;Length=Order+1;Matz=0.d0;AddressMatz=0;
  do i1=min_index_Nx_vel,max_index_Nx_vel!2,Nx-1
    i1_local=i1-min_index_Nx_vel+1
    do i3=min_index_Nz_vel,max_index_Nz_vel;
      i3_local=i3-min_index_Nz_vel+1
      do i2=min_index_Ny_vel,max_index_Ny_vel;
        i2_local=i2-min_index_Ny_vel+1
        bb=i2_local+(i3_local-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local
        jmin=i3-N;jmax=i3+N
        do ww=1,Length
          if (inz.eq.1.or.iny.eq.1.or.iny.eq.NProcY) then
            if (jmin+ww-1 .lt. 1) then ! Periodicity
              AddressZ=(jmin+ww-1)+Nz-1
            elseif (jmin+ww-1 .gt. Nz) then ! Periodicity
              AddressZ=(jmin+ww-1)-Nz+1
            else
              AddressZ=(jmin+ww-1)
            endif
            AddressZ=AddressZ-min_index_Nz_vel+1 ! Adjusting relative to the local indices
            Addrs=i2_local+(AddressZ-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local ! Box 1
          else
            AddressZ=(jmin+ww-1)
            AddressZ=AddressZ-min_index_Nz_vel+1
            Addrs=i2_local+(AddressZ-1)*Ny_local+(i1_local-1)*Ny_local*Nz_local ! Box 1
            if (AddressZ.gt.Nz_local) then
              if(iny.lt.NProcY) then
                Addrs= Add4+i2_local+(AddressZ-Nz_local-1)*Ny4_local+(i1_local-1)*Ny4_local*Nz4_local ! Box 4
                listrank_lap(Addrs-local_length_Vel)=Block4
              else! Periodicity, so shift z point at Nz+1, Nz+2, .. to 2, 3, ..
                Addrs= Add4+i2_local+(AddressZ-Nz_local)*Ny4_local+(i1_local-1)*Ny4_local*Nz4_local ! Box 4
                listrank_lap(Addrs-local_length_Vel)=Block4
              endif
            elseif (AddressZ.le.0)then
              if(iny.gt.1) then
                Addrs= Add5+i2_local+(AddressZ+Nz5_local-1)*Ny5_local+(i1_local-1)*Ny5_local*Nz5_local !Box 5
                listrank_lap(Addrs-local_length_Vel)=Block5
              else ! Periodicity, so shift z point at 0, -1, .. to Nz-1, Nz-2, ..
                Addrs= Add5+i2_local+(AddressZ+Nz5_local-2)*Ny5_local+(i1_local-1)*Ny5_local*Nz5_local !Box 5
                listrank_lap(Addrs-local_length_Vel)=Block5
              endif
            endif
          endif

          Matz(bb,ww)=LapCoeffZZ(i3,ww)/hz(bb)**2
          AddressMatz(bb,ww)=Addrs
          if (Addrs.lt.1) STOP 'Error in LaplacianZLocal'
        enddo
      enddo;
    enddo;
  enddo
end subroutine LaplacianZLocal

!===============================================================================
!Lagrange Interpolation weights: X Interpolating from Pressure to velocity grid
!===============================================================================
subroutine LagrangeVel2PresXLocalwithadd(x,xh,Nx,Nx_localPres,Nx_localVel,Order,&
  min_index_Nx_pres,max_index_Nx_pres,min_index_Nx_vel,&
  shift,lj,dljdx,address)
  implicit none
  integer, intent(in) :: Nx,Nx_localPres,Nx_localVel, Order,min_index_Nx_pres,max_index_Nx_pres
  integer, intent(in) :: min_index_Nx_vel,shift
  real(8), dimension(1:Nx), intent(in) :: xh
  real(8), dimension(1:Nx+1), intent(in) :: x
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Nx_localPres,1:Order),intent(out) :: lj,dljdx
  integer, dimension(1:Nx_localPres,1:Order),intent(out) :: address
  real(8), dimension(1:Order):: xuse
  real(8) :: xchose, ljpre
  N=Order/2
  lj=0.d0;dljdx=0.d0

  do i=min_index_Nx_pres,max_index_Nx_pres
    i_local=i-min_index_Nx_pres+1
    xchose=x(i)
    jmin=i-N;jmax=i+N-1
    jmin=max(jmin,1);jmax=min(jmax,Nx)
    if (jmin.eq.1) jmax=jmin+order-1
    if (jmax.eq.Nx) jmin=jmax-order+1
    xuse=0.d0
    do w=1,Order
      xuse(w)=xh(jmin+w-1)
      address(i_local,w)=jmin+w-min_index_Nx_vel
      if (address(i_local,w).le.0) address(i_local,w)=Nx_localVel+address(i_local,w)+shift
    enddo
    do j=1,Order
      lj(i_local,j)=1.d0
      do m=1,Order
        if (m.ne.j) then
          lj(i_local,j)=lj(i_local,j)*(xchose-xuse(m))/(xuse(j)-xuse(m))
        endif
      enddo
    enddo
    do pp=1,Order
      do p=1,Order
        if (p.ne.pp) then
          ljpre=1.d0/(xuse(pp)-xuse(p))
          do m=1,Order
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xchose-xuse(m))/(xuse(pp)-xuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo

end subroutine LagrangeVel2PresXLocalwithadd


!===============================================================================
!Lagrange Interpolation weights: Y Interpolating from velocity to pressure grid
!===============================================================================
subroutine LagrangeVel2PresYLocalwithadd(y,yh,Ny,Ny_localPres,Order,&
  min_index_Ny_pres,max_index_Ny_pres,lj,dljdy,address,indz_address)
  implicit none
  integer, intent(in) :: Ny,Ny_localPres, Order,min_index_Ny_pres,max_index_Ny_pres
  real(8), dimension(1:Ny), intent(in) :: yh
  real(8), dimension(1:Ny+1), intent(in) :: y
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Ny_localPres,1:Order),intent(out) :: lj,dljdy
  integer, dimension(1:Ny_localPres,1:Order),intent(out) :: address,indz_address
  real(8), dimension(1:Order):: yuse
  real(8) :: ychose, ljpre
  N=Order/2;indz_address=-1
  lj=0.d0;dljdy=0.d0
  do i=min_index_Ny_pres,max_index_Ny_pres
    i_local=i-min_index_Ny_pres+1
    ychose=y(i)
    jmin=i-N;jmax=i+N-1
    yuse=0.d0
    do w=1,Order
      if (jmin+w-1 .lt.1) then
        yuse(w)=-1.d0*yh(-(jmin+w-1)+1)
        address(i_local,w)=-(jmin+w-1)+1
      elseif (jmin+w-1 .gt.Ny) then
        yuse(w)=2.d0*y(Ny+1)-yh(2*Ny+1-(jmin+w-1))
        address(i_local,w)=2*Ny+1-(jmin+w-1)
      else
        yuse(w)=yh(jmin+w-1)
        address(i_local,w)=jmin+w-1;indz_address(i_local,w)=1
      endif

    enddo
    do j=1,Order
      lj(i_local,j)=1.d0
      do m=1,Order
        if (m.ne.j) then
          lj(i_local,j)=lj(i_local,j)*(ychose-yuse(m))/(yuse(j)-yuse(m))
        endif
      enddo
    enddo;

    do pp=1,Order
      do p=1,Order
        if (p.ne.pp) then
          ljpre=1.d0/(yuse(pp)-yuse(p))
          do m=1,Order
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(ychose-yuse(m))/(yuse(pp)-yuse(m))
            endif
          enddo
          dljdy(i_local,pp)=dljdy(i_local,pp)+ljpre
        endif
      enddo
    enddo

  enddo
end subroutine LagrangeVel2PresYLocalwithadd

!===============================================================================
!Lagrange Interpolation weights: Z Interpolating from velocity to pressure grid
!===============================================================================
subroutine LagrangeVel2PresZLocalwithadd(z,zh,Nz,Nz_localPres,Order,&
  min_index_Nz_pres,max_index_Nz_pres,lj,dljdz,addzhtoz)
  implicit none
  integer, intent(in) :: Nz,Nz_localPres,Order,min_index_Nz_pres,max_index_Nz_pres
  real(8), dimension(1:Nz), intent(in) :: zh
  real(8), dimension(1:Nz+1), intent(in) :: z
  real(8), dimension(1:Nz_localPres,1:Order),intent(out) :: lj,dljdz
  integer, dimension(1:Nz_localPres,1:Order),intent(out) :: addzhtoz

  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Order):: zuse
  real(8) :: zchose, ljpre
  N=Order/2
  lj=0.d0;dljdz=0.d0
  MainLoop:do i=min_index_Nz_pres,max_index_Nz_pres
    i_local=i-min_index_Nz_pres+1
    zchose=z(i)
    jmin=i-N;jmax=i+N-1
    zuse=0.d0
    do w=1,Order
      if (jmin+w-1 .lt.1) then
        zuse(w)=zh(Nz+(jmin+w-1)-1)-zh(Nz)
        addzhtoz(i_local,w)=Nz+(jmin+w-1)-1
      elseif (jmin+w-1 .gt.Nz) then
        zuse(w)=zh(Nz)+zh((jmin+w-1)-Nz+1)
        addzhtoz(i_local,w)=(jmin+w-1)-Nz+1
      else
        zuse(w)=zh(jmin+w-1)
        addzhtoz(i_local,w)=jmin+w-1
      endif

      !addzhtoz(i_local,w)=addzhtoz(i_local,w)-min_index_Nz_vel+1
      !if(addzhtoz(i_local,w).gt.Nz_localVel) addzhtoz(i_local,w)=addzhtoz(i_local,w)-Nz_localVel
      !if(addzhtoz(i_local,w).le.0) addzhtoz(i_local,w)=addzhtoz(i_local,w)+Nz5_local_vel
    enddo
    do j=1,Order
      lj(i_local,j)=1.d0
      do m=1,Order
        if (m.ne.j) then
          lj(i_local,j)=lj(i_local,j)*(zchose-zuse(m))/(zuse(j)-zuse(m))
        endif
      enddo
    enddo;
    do pp=1,Order
      do p=1,Order
        if (p.ne.pp) then
          ljpre=1.d0/(zuse(pp)-zuse(p))
          do m=1,Order
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(zchose-zuse(m))/(zuse(pp)-zuse(m))
            endif
          enddo
          dljdz(i_local,pp)=dljdz(i_local,pp)+ljpre
        endif
      enddo
    enddo

  enddo MainLoop
end subroutine LagrangeVel2PresZLocalwithadd


subroutine LagrangeVel2VelXLocalwithadd(xh,Nx,Nx_localVel,Order,&
  min_index_Nx_vel,max_index_Nx_vel,shift,dljdx,address)
  implicit none
  integer, intent(in) :: Nx,Nx_localVel,Order,min_index_Nx_vel,max_index_Nx_vel,shift
  real(8), dimension(1:Nx), intent(in) :: xh
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local,Length
  real(8), dimension(1:Nx_localVel,1:Order+1),intent(out) :: dljdx
  integer, dimension(1:Nx_localVel,1:Order+1),intent(out) :: address
  real(8), dimension(1:Order+1):: xhuse
  real(8) :: xhchose, ljpre
  N=Order/2
  dljdx=0.d0
  Length=Order+1

  do i=min_index_Nx_vel,max_index_Nx_vel
    i_local=i-min_index_Nx_vel+1
    xhchose=xh(i)
    jmin=i-N;jmax=i+N
    jmin=max(jmin,1);jmax=min(jmax,Nx)
    if (jmin.eq.1)  jmax=1+Order
    if (jmax.eq.Nx) jmin=Nx-Order
    xhuse=0.d0
    do w=1,Length;
      xhuse(w)=xh(jmin+w-1);
      address(i_local,w)=jmin+w-min_index_Nx_vel
      if (address(i_local,w).le.0) address(i_local,w)=Nx_localVel+address(i_local,w)+shift
    enddo
    do pp=1,Length

      do p=1,length
        if (p.ne.pp) then
          ljpre=1.d0/(xhuse(pp)-xhuse(p))
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xhchose-xhuse(m))/(xhuse(pp)-xhuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo
end subroutine LagrangeVel2VelXLocalwithadd

subroutine LagrangeVel2VelYLocalwithadd(yh,Ny,Ny_localVel,Order,&
  min_index_Ny_vel,max_index_Ny_vel,dljdy,address,indz_address)
  implicit none
  integer, intent(in) :: Ny, Order,min_index_Ny_vel,max_index_Ny_vel,Ny_localVel
  real(8), dimension(1:Ny), intent(in) :: yh
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local,Length
  real(8), dimension(1:Ny_localVel,1:Order+1),intent(out) :: dljdy
  integer, dimension(1:Ny_localVel,1:Order+1),intent(out) :: address,indz_address
  real(8), dimension(1:Order+1):: yuse
  real(8) :: ychose, ljpre, pi
  pi=datan(1.d0)*4.d0
  Length=Order+1
  N=Order/2;indz_address=-1
  dljdy=0.d0
  do i=min_index_Ny_vel,max_index_Ny_vel
    i_local=i-min_index_Ny_vel+1
    ychose=yh(i)
    jmin=i-N;jmax=i+N
    yuse=0.d0
    do w=1,Length
      if (jmin+w-1 .lt.1) then
        yuse(w)=-1.d0*yh(-(jmin+w-1)+1)
        address(i_local,w)=-(jmin+w-1)+1
      elseif (jmin+w-1 .gt.Ny) then
        yuse(w)=2.d0*pi-yh(2*Ny-(jmin+w-1)+1)! Other side of the axis
        address(i_local,w)=2*Ny-(jmin+w-1)+1
      else
        yuse(w)=yh(jmin+w-1)
        address(i_local,w)=jmin+w-1;
        indz_address(i_local,w)=1
      endif

    enddo
    do pp=1,Length
      do p=1,length
        if (p.ne.pp) then
          ljpre=1.d0/(yuse(pp)-yuse(p))
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(ychose-yuse(m))/(yuse(pp)-yuse(m))
            endif
          enddo
          dljdy(i_local,pp)=dljdy(i_local,pp)+ljpre
        endif
      enddo
    enddo

  enddo
end subroutine LagrangeVel2VelYLocalwithadd

subroutine LagrangeVel2VelZLocalwithadd(zh,Nz,Order,Nz_localVel,&
  min_index_Nz_vel,max_index_Nz_vel,dljdz,addzhtoz)
  implicit none
  integer, intent(in) :: Nz,Order,Nz_localVel,min_index_Nz_vel,max_index_Nz_vel
  real(8), dimension(1:Nz), intent(in) :: zh
  real(8), dimension(1:Nz_localVel,1:Order+1),intent(out) :: dljdz
  integer, dimension(1:Nz_localVel,1:Order+1),intent(out) :: addzhtoz

  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local,Length
  real(8), dimension(1:Order+1):: zuse
  real(8) :: zchose, ljpre
  Length=Order+1
  N=Order/2
  dljdz=0.d0
  do i=min_index_Nz_vel,max_index_Nz_vel
    i_local=i-min_index_Nz_vel+1
    zchose=zh(i)
    jmin=i-N;jmax=i+N
    zuse=0.d0
    do w=1,Length
      if (jmin+w-1 .lt.1) then
        zuse(w)=zh((jmin+w-1)+Nz-1)-zh(Nz)
        addzhtoz(i_local,w)=Nz+(jmin+w-1)-1
      elseif (jmin+w-1 .gt. Nz) then
        zuse(w)=zh(Nz)+zh((jmin+w-1)-Nz+1)
        addzhtoz(i_local,w)=(jmin+w-1)-Nz+1
      else
        zuse(w)=zh(jmin+w-1)
        addzhtoz(i_local,w)=jmin+w-1
      endif

    enddo
    do pp=1,Length
      do p=1,Length
        if (p.ne.pp) then
          ljpre=1.d0/(zuse(pp)-zuse(p))
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(zchose-zuse(m))/(zuse(pp)-zuse(m))
            endif
          enddo
          dljdz(i_local,pp)=dljdz(i_local,pp)+ljpre
        endif
      enddo
    enddo

  enddo
end subroutine LagrangeVel2VelZLocalwithadd


subroutine LagrangeHOUCddxlocal_indiv(x,Nx,Nx_localPres,Order,leftshift,rightshift,PUshift,&
  min_index_Nx_pres,max_index_Nx_pres,dljdx,address)
  implicit none
  integer, intent(in) :: Nx,Nx_localPres,Order,leftshift,rightshift,PUshift,min_index_Nx_pres,max_index_Nx_pres
  real(8), dimension(1:Nx+1), intent(in) :: x
  real(8), dimension(1:Nx_localPres,1:Order), intent(out) :: dljdx
  integer, dimension(1:Nx_localPres,1:Order), intent(out) :: address

  integer :: i,jmin,jmax,pp,m,w,p,i_local,st,en
  real(8), dimension(1:Order):: xuse
  real(8) :: xhchose, ljpre

  dljdx=0.d0
  do i=min_index_Nx_pres,max_index_Nx_pres
    i_local=i-min_index_Nx_pres+1
    xhchose=x(i)
    jmin=i-(Order)/2-leftshift+1;jmax=i+Order/2+rightshift-1
    if (jmax-jmin.ne.Order-1) STOP 'choose HOUCddx shifts carefully'
    st=1;en=Order
    if (jmin.lt.1) then
      st=1;en=jmax-1+jmin ! Comment these to maintain stencil length. This reduces the stencil near boundaries
      jmin=1;jmax=jmin+Order-1
    elseif (jmax.gt.Nx+1) then
      en=Order;st=2*(jmax-(Nx+1))+1 ! Comment these to maintain stencil length. This reduces the stencil near boundaries
      jmax=Nx+1;jmin=jmax-Order+1
    endif
    xuse=0.d0
    do w=1,Order;
      xuse(w)=x(jmin+w-1);
      address(i_local,w)=jmin+w-1-min_index_Nx_pres+1
      if (address(i_local,w).le.0) address(i_local,w)=address(i_local,w)+&
      Nx_localPres+PUshift
    enddo
    do pp=st,en
      do p=st,en
        if (p.ne.pp) then
          ljpre=1.d0/(xuse(pp)-xuse(p))
          do m=st,en
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xhchose-xuse(m))/(xuse(pp)-xuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo

end subroutine LagrangeHOUCddxlocal_indiv


!===============================================================================
subroutine LagrangeHOUCddylocal_indiv(y,Ny,Ny_localPres,Order,&
  min_index_Ny_pres,max_index_Ny_pres,leftshift,rightshift,adjust,dljdy,add_dljdy,indz_dljdy)
  implicit none
  integer, intent(in) :: Ny,Ny_localPres,Order,min_index_Ny_pres,max_index_Ny_pres,leftshift,rightshift,adjust
  real(8), dimension(1:Ny+1), intent(in) :: y
  real(8), dimension(1:Ny_localPres,1:Order+adjust),intent(out) :: dljdy
  integer, dimension(1:Ny_localPres,1:Order+adjust),intent(out) :: add_dljdy,indz_dljdy

  integer :: i,jmin,jmax,pp,m,w,p,i_local
  real(8), dimension(1:Order+adjust):: yuse
  real(8) :: yhchose, ljpre
  dljdy=0.d0;indz_dljdy=-1
  do i=min_index_Ny_pres,max_index_Ny_pres
    i_local=i-min_index_Ny_pres+1
    yhchose=y(i)
    jmin=i-(Order)/2-leftshift+1;jmax=i+Order/2+rightshift-1
    if (jmax-jmin.ne.Order+adjust-1) STOP 'choose HOUCddy shifts carefully'
    yuse=0.d0
    do w=1,Order+adjust
      if (jmin+w-1 .lt. 1) then ! Other side of the axis
        yuse(w)=-1.d0*y(-(jmin+w-1)+2)
        add_dljdy(i_local,w)=-(jmin+w-1)+2
      elseif (jmin+w-1 .gt. Ny+1) then
        yuse(w)=2.d0*y(Ny+1)-y(2*Ny-(jmin+w-1)+2)! Other side of the axis
        add_dljdy(i_local,w)=2*Ny-(jmin+w-1)+2
      else
        yuse(w)=y(jmin+w-1)
        add_dljdy(i_local,w)=jmin+w-1;indz_dljdy(i_local,w)=1
      endif
    enddo
    do pp=1,Order+adjust
      do p=1,Order+adjust
        if (p.ne.pp) then
          ljpre=1.d0/(yuse(pp)-yuse(p))
          do m=1,Order+adjust
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(yhchose-yuse(m))/(yuse(pp)-yuse(m))
            endif
          enddo
          dljdy(i_local,pp)=dljdy(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo

end subroutine LagrangeHOUCddylocal_indiv

subroutine LagrangeHOUCddzlocal_indiv(z,Nz,Nz_localPres,Order,&
  min_index_Nz_pres,max_index_Nz_pres,leftshift,rightshift,dljdz,add_dljdz)
  implicit none
  integer, intent(in) :: Nz,Nz_localPres,Order,min_index_Nz_pres,max_index_Nz_pres,leftshift,rightshift
  real(8), dimension(1:Nz+1), intent(in) :: z
  real(8), dimension(1:Nz_localPres,1:Order),intent(out) :: dljdz
  integer, dimension(1:Nz_localPres,1:Order),intent(out) :: add_dljdz

  integer :: i,jmin,jmax,pp,m,w,p,i_local
  real(8), dimension(1:Order):: zuse
  real(8) :: zhchose, ljpre, pi
  pi=datan(1.d0)*4.d0
  dljdz=0.d0
  do i=min_index_Nz_pres,max_index_Nz_pres
    i_local=i-min_index_Nz_pres+1
    zhchose=z(i)
    jmin=i-Order/2-leftshift+1;jmax=i+Order/2+rightshift-1
    if (jmax-jmin.ne.Order-1) STOP 'choose HOUCddz shifts carefully'
    zuse=0.d0
    do w=1,Order
      if (jmin+w-1 .le. 1) then
        zuse(w)=z(Nz+(jmin+w-1)-1)-2.d0*pi
        add_dljdz(i_local,w)=Nz+(jmin+w-1)-1
      elseif (jmin+w-1 .gt. Nz) then
        zuse(w)=2.d0*pi+z((jmin+w-1)-Nz+1)
        add_dljdz(i_local,w)=(jmin+w-1)-Nz+1
      else
        zuse(w)=z(jmin+w-1)
        add_dljdz(i_local,w)=jmin+w-1
      endif
    enddo
    do pp=1,Order
      do p=1,Order
        if (p.ne.pp) then
          ljpre=1.d0/(zuse(pp)-zuse(p))
          do m=1,Order
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(zhchose-zuse(m))/(zuse(pp)-zuse(m))
            endif
          enddo
          dljdz(i_local,pp)=dljdz(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo
end subroutine LagrangeHOUCddzlocal_indiv



!===============================================================================
!Lagrange Interpolation weights: X Interpolating from Pressure to velocity grid
!===============================================================================
subroutine LagrangePres2VelXLocalwithadd(x,xh,Nx,Nx_localVel,Nx_localPres,Order,&
  min_index_Nx_pres,min_index_Nx_vel,max_index_Nx_vel,shift,&
  lj,dljdx,address)
  implicit none
  integer, intent(in) :: Nx,Nx_localVel,Nx_localPres, Order,min_index_Nx_pres
  integer, intent(in) :: min_index_Nx_vel,max_index_Nx_vel,shift
  real(8), dimension(1:Nx), intent(in) :: xh
  real(8), dimension(1:Nx+1), intent(in) :: x
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Nx_localVel,1:Order),intent(out) :: lj,dljdx
  integer, dimension(1:Nx_localVel,1:Order),intent(out) :: address
  real(8), dimension(1:Order):: xuse
  real(8) :: xhchose, ljpre
  N=Order/2
  lj=0.d0;dljdx=0.d0

  do i=min_index_Nx_vel,max_index_Nx_vel
    i_local=i-min_index_Nx_vel+1
    xhchose=xh(i)
    jmin=i-N+1;jmax=i+N
    jmin=max(jmin,2);jmax=min(jmax,Nx)
    if (jmin.eq.2) jmax=jmin+order-1
    if (jmax.eq.Nx) jmin=jmax-order+1
    xuse=0.d0
    do w=1,Order
      xuse(w)=x(jmin+w-1)
      address(i_local,w)=jmin+w-min_index_Nx_pres
      if (address(i_local,w).le.0) address(i_local,w)=address(i_local,w)+Nx_localPres+shift
    enddo

    do j=1,Order
      lj(i_local,j)=1.d0
      do m=1,Order
        if (m.ne.j) then
          lj(i_local,j)=lj(i_local,j)*(xhchose-xuse(m))/(xuse(j)-xuse(m))
        endif
      enddo
    enddo


    do pp=1,Order
      do p=1,Order
        if (p.ne.pp) then
          ljpre=1.d0/(xuse(pp)-xuse(p))
          do m=1,Order
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xhchose-xuse(m))/(xuse(pp)-xuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
    enddo

  enddo

end subroutine LagrangePres2VelXLocalwithadd


!===============================================================================
!Lagrange Interpolation weights: X Interpolating from Pressure to velocity grid
!===============================================================================
subroutine LagrangeElast2VelXLocalwithadd(x,xh,Nx,Nx_localVel,Nx_localPres,Order,&
  min_index_Nx_pres,min_index_Nx_vel,max_index_Nx_vel,shift,&
  lj,dljdx,address)
  implicit none
  integer, intent(in) :: Nx, Nx_localVel,Nx_localPres,Order,min_index_Nx_pres
  integer, intent(in) :: min_index_Nx_vel,max_index_Nx_vel,shift
  real(8), dimension(1:Nx), intent(in) :: xh
  real(8), dimension(1:Nx+1), intent(in) :: x
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Nx_localVel,1:Order),intent(out) :: lj,dljdx
  integer, dimension(1:Nx_localVel,1:Order),intent(out) :: address
  real(8), dimension(1:Order):: xuse
  real(8) :: xhchose, ljpre
  N=Order/2
  lj=0.d0;dljdx=0.d0

  do i=min_index_Nx_vel,max_index_Nx_vel
    i_local=i-min_index_Nx_vel+1
    xhchose=xh(i)
    jmin=i-N+1;jmax=i+N
    jmin=max(jmin,1);jmax=min(jmax,Nx+1)
    if (jmin.eq.1) jmax=jmin+order-1
    if (jmax.eq.Nx+1) jmin=jmax-order+1
    xuse=0.d0
    do w=1,Order
      xuse(w)=x(jmin+w-1)
      address(i_local,w)=jmin+w-1-min_index_Nx_pres+1
      if (address(i_local,w).le.0) address(i_local,w)=address(i_local,w)+Nx_localPres+shift
    enddo

    do j=1,Order
      lj(i_local,j)=1.d0
      do m=1,Order
        if (m.ne.j) then
          lj(i_local,j)=lj(i_local,j)*(xhchose-xuse(m))/(xuse(j)-xuse(m))
        endif
      enddo
    enddo


    do pp=1,Order
      do p=1,Order
        if (p.ne.pp) then
          ljpre=1.d0/(xuse(pp)-xuse(p))
          do m=1,Order
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xhchose-xuse(m))/(xuse(pp)-xuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
    enddo

  enddo

end subroutine LagrangeElast2VelXLocalwithadd
!===============================================================================
!Lagrange Interpolation weights: Y Interpolating from Pressure to velocity grid
!===============================================================================
subroutine LagrangePres2VelYLocalwithadd(y,yh,Ny,Ny_localVel,Order,&
  min_index_Ny_vel,max_index_Ny_vel,lj,dljdy,address,indz_address)
  implicit none
  integer, intent(in) :: Ny,Ny_localVel, Order,min_index_Ny_vel,max_index_Ny_vel
  real(8), dimension(1:Ny), intent(in) :: yh
  real(8), dimension(1:Ny+1), intent(in) :: y
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Ny_localVel,1:Order),intent(out) :: lj,dljdy
  integer, dimension(1:Ny_localVel,1:Order),intent(out) :: address,indz_address
  real(8), dimension(1:Order):: yuse
  real(8) :: yhchose, ljpre
  N=Order/2;indz_address=-1
  lj=0.d0;dljdy=0.d0
  do i=min_index_Ny_vel,max_index_Ny_vel
    i_local=i-min_index_Ny_vel+1
    yhchose=yh(i)
    jmin=i-N+1;jmax=i+N
    yuse=0.d0
    do w=1,Order
      if (jmin+w-1 .lt.1) then
        yuse(w)=-1.d0*y(-(jmin+w-1)+2)
        address(i_local,w)=-(jmin+w-1)+2
      elseif (jmin+w-1 .gt.Ny+1) then
        yuse(w)=2.d0*y(Ny+1)-y(2*Ny-(jmin+w-1)+2)
        address(i_local,w)=2*Ny-(jmin+w-1)+2
      else
        yuse(w)=y(jmin+w-1)
        address(i_local,w)=jmin+w-1;indz_address(i_local,w)=1
      endif
    enddo
    do j=1,Order
      lj(i_local,j)=1.d0
      do m=1,Order
        if (m.ne.j) then
          lj(i_local,j)=lj(i_local,j)*(yhchose-yuse(m))/(yuse(j)-yuse(m))
        endif
      enddo
    enddo;

    do pp=1,Order
      do p=1,Order
        if (p.ne.pp) then
          ljpre=1.d0/(yuse(pp)-yuse(p))
          do m=1,Order
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(yhchose-yuse(m))/(yuse(pp)-yuse(m))
            endif
          enddo
          dljdy(i_local,pp)=dljdy(i_local,pp)+ljpre
        endif
      enddo
    enddo

  enddo
end subroutine LagrangePres2VelYLocalwithadd

!===============================================================================
!Lagrange Interpolation weights: Z Interpolating from Pressure to velocity grid
!===============================================================================
subroutine LagrangePres2VelZLocalwithadd(z,zh,Nz,Nz_localVel,Order,&
  min_index_Nz_vel,max_index_Nz_vel,&
  lj,dljdz,addztozh)
  implicit none

  integer, intent(in) :: Nz,Nz_localVel,Order,min_index_Nz_vel,max_index_Nz_vel
  real(8), dimension(1:Nz+1), intent(in) :: z
  real(8), dimension(1:Nz), intent(in) :: zh
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Nz_localVel,1:Order),intent(out) :: lj,dljdz
  integer, dimension(1:Nz_localVel,1:Order),intent(out) :: addztozh
  real(8), dimension(1:Order):: zuse
  real(8) :: zhchose, ljpre
  N=Order/2
  lj=0.d0;dljdz=0.d0
  do i=min_index_Nz_vel,max_index_Nz_vel
    i_local=i-min_index_Nz_vel+1
    zhchose=zh(i)
    jmin=i-N+1;jmax=i+N
    zuse=0.d0
    do w=1,Order
      if (jmin+w-1 .le. 1) then ! Other side of the axis
        zuse(w)=z(Nz+(jmin+w-1)-1)-zh(Nz)!-1.d0*y(-(jmin+w-1)+3)
        addztozh(i_local,w)=Nz+(jmin+w-1)-1
      elseif (jmin+w-1 .gt. Nz) then
        zuse(w)=zh(Nz)+z((jmin+w-1)-Nz+1)! Periodicity
        addztozh(i_local,w)=(jmin+w-1)-Nz+1
      else
        zuse(w)=z(jmin+w-1)
        addztozh(i_local,w)=jmin+w-1
      endif
    enddo
    do j=1,Order
      lj(i_local,j)=1.d0
      do m=1,Order
        if (m.ne.j) then
          lj(i_local,j)=lj(i_local,j)*(zhchose-zuse(m))/(zuse(j)-zuse(m))
        endif
      enddo
    enddo;

    do pp=1,Order
      do p=1,Order
        if (p.ne.pp) then
          ljpre=1.d0/(zuse(pp)-zuse(p))
          do m=1,Order
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(zhchose-zuse(m))/(zuse(pp)-zuse(m))
            endif
          enddo
          dljdz(i_local,pp)=dljdz(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo

end subroutine LagrangePres2VelZLocalwithadd

!===============================================================================
!Lagrange Interpolation weights times the gauss quadrature weights in Z: For Elastic grid
!===============================================================================
subroutine LagrangeQuadxLocalwithadd(x,Nx,Nx_localVel,Nx_localPres,Ng,Ng2,Order,&
  min_index_Nx_pres,min_index_Nx_vel,max_index_Nx_vel,&
  shift,x_gauss,weight_gauss,x_gauss2,weight_gauss2,lj_gauss,lj_gauss2,address)
  implicit none
  integer, intent(in) :: Nx,Nx_localVel,Nx_localPres,Ng,Ng2, Order,min_index_Nx_pres
  integer, intent(in) :: min_index_Nx_vel,max_index_Nx_vel,shift
  real(8), dimension(1:Nx+1), intent(in) :: x
  real(8), dimension(1:Ng), intent(in) :: x_gauss,weight_gauss
  real(8), dimension(1:Ng2), intent(in) :: x_gauss2,weight_gauss2
  integer :: N, i,jmin,jmax,j,m,w,i_local,g
  real(8), dimension(1:Nx_localVel,1:Order),intent(out) :: lj_gauss,lj_gauss2
  integer, dimension(1:Nx_localVel,1:Order),intent(out) :: address
  real(8), dimension(1:Order):: xuse
  real(8) :: xhchose, lj
  N=Order/2;lj_gauss=0.d0;lj_gauss2=0.d0
  do i=min_index_Nx_vel,max_index_Nx_vel
    i_local=i-min_index_Nx_vel+1
    jmin=i-N+1;jmax=i+N
    jmin=max(jmin,1);jmax=min(jmax,Nx+1)
    if (jmin.eq.1) jmax=jmin+order-1
    if (jmax.eq.Nx+1) jmin=jmax-order+1
    xuse=0.d0
    do w=1,Order
      xuse(w)=x(jmin+w-1)
      address(i_local,w)=jmin+w-1-min_index_Nx_pres+1
      if (address(i_local,w).le.0) address(i_local,w)=address(i_local,w)+&
      Nx_localPres+shift
    enddo
    do j=1,Order
      lj_gauss(i_local,j)=0.d0
      do g=1,Ng
        xhchose=(1.d0+x_gauss(g))/2.d0*(x(i+1)-x(i))+x(i)
        lj=1.d0
        do m=1,Order
          if (m.ne.j) lj=lj*(xhchose-xuse(m))/(xuse(j)-xuse(m))
        enddo
        lj_gauss(i_local,j)=lj_gauss(i_local,j)+weight_gauss(g)*lj
      enddo;
      lj_gauss2(i_local,j)=0.d0
      do g=1,Ng2
        xhchose=(1.d0+x_gauss2(g))/2.d0*(x(i+1)-x(i))+x(i)
        lj=1.d0
        do m=1,Order
          if (m.ne.j) lj=lj*(xhchose-xuse(m))/(xuse(j)-xuse(m))
        enddo
        lj_gauss2(i_local,j)=lj_gauss2(i_local,j)+weight_gauss2(g)*lj
      enddo;


    enddo;
  enddo
end subroutine LagrangeQuadxLocalwithadd

subroutine LagrangeQuadxParticleLocalwithadd(xall,Nx,Nxinternal,Ng,Ng2,Order,&
  x_gauss,weight_gauss,x_gauss2,weight_gauss2,lj_gauss,lj_gauss2,address)
  implicit none
  integer, intent(in) :: Nx,Nxinternal,Ng,Ng2, Order
  real(8), dimension(1:Nx+Nxinternal+1), intent(in) :: xall
  real(8), dimension(1:Ng), intent(in) :: x_gauss,weight_gauss
  real(8), dimension(1:Ng2), intent(in) :: x_gauss2,weight_gauss2
  integer :: N, i,jmin,jmax,j,m,w,g
  real(8), dimension(1:Nxinternal,1:Order),intent(out) :: lj_gauss,lj_gauss2
  integer, dimension(1:Nxinternal,1:Order),intent(out) :: address
  real(8), dimension(1:Order):: xuse
  real(8) :: xhchose, lj
  N=Order/2
  lj_gauss=0.d0;lj_gauss2=0.d0
  if (Nxinternal+1.lt.Order) STOP 'Not enough internal points, &
  & either increase points or reduce gauss interpolation order for internal points'
  do i=1,Nxinternal
    jmin=i-N+1;jmax=i+N
    jmin=max(jmin,1);jmax=min(jmax,Nxinternal+1)
    if (jmin.eq.1) jmax=jmin+order-1
    if (jmax.eq.Nxinternal+1) jmin=jmax-order+1
    xuse=0.d0
    do w=1,Order
      xuse(w)=xall(jmin+w-1)
      address(i,w)=jmin+w-1
    enddo
    do j=1,Order
      lj_gauss(i,j)=0.d0
      do g=1,Ng
        xhchose=(1.d0+x_gauss(g))/2.d0*(xall(i+1)-xall(i))+xall(i)
        lj=1.d0
        do m=1,Order
          if (m.ne.j) lj=lj*(xhchose-xuse(m))/(xuse(j)-xuse(m))
        enddo
        lj_gauss(i,j)=lj_gauss(i,j)+weight_gauss(g)*lj
      enddo;
      lj_gauss2(i,j)=0.d0
      do g=1,Ng2
        xhchose=(1.d0+x_gauss2(g))/2.d0*(xall(i+1)-xall(i))+xall(i)
        lj=1.d0
        do m=1,Order
          if (m.ne.j) lj=lj*(xhchose-xuse(m))/(xuse(j)-xuse(m))
        enddo
        lj_gauss2(i,j)=lj_gauss2(i,j)+weight_gauss2(g)*lj
      enddo;

    enddo;
  enddo
end subroutine LagrangeQuadxParticleLocalwithadd


subroutine LagrangeQuadyLocalwithadd(y,Ny,Ny_localVel,Ng,Ng2,Order,&
  min_index_Ny_vel,max_index_Ny_vel,&
  x_gauss,weight_gauss,x_gauss2,weight_gauss2,&
  lj_gauss,lj_gauss2,address,indz_address)
  implicit none
  integer, intent(in) :: Ny,Ny_localVel,Ng,Ng2, Order,min_index_Ny_vel,max_index_Ny_vel
  real(8), dimension(1:Ny+1), intent(in) :: y
  real(8), dimension(1:Ng), intent(in) :: x_gauss,weight_gauss
  real(8), dimension(1:Ng2), intent(in) :: x_gauss2,weight_gauss2
  integer :: N, i,jmin,jmax,j,m,w,g,i_local
  real(8), dimension(1:Ny_localVel,1:Order),intent(out) :: lj_gauss,lj_gauss2
  integer, dimension(1:Ny_localVel,1:Order),intent(out) :: address,indz_address
  real(8), dimension(1:Order):: yuse
  real(8) :: yhchose,  lj
  N=Order/2;indz_address=-1
  lj_gauss=0.d0;lj_gauss2=0.d0
  do i=min_index_Ny_vel,max_index_Ny_vel
    i_local=i-min_index_Ny_vel+1
    jmin=i-N+1;jmax=i+N
    yuse=0.d0
    do w=1,Order
      if (jmin+w-1 .lt.1) then
        yuse(w)=-1.d0*y(-(jmin+w-1)+2)
        address(i_local,w)=-(jmin+w-1)+2
      elseif (jmin+w-1 .gt.Ny+1) then
        yuse(w)=2.d0*y(Ny+1)-y(2*Ny-(jmin+w-1)+2)
        address(i_local,w)=2*Ny-(jmin+w-1)+2
      else
        yuse(w)=y(jmin+w-1)
        address(i_local,w)=jmin+w-1;indz_address(i_local,w)=1
      endif
    enddo
    do j=1,Order
      lj_gauss(i_local,j)=0.d0
      do g=1,Ng
        ! y(1) is defined to be 0 and y(Ny+1) is pi
        yhchose=(1.d0+x_gauss(g))/2.d0*(y(i+1)-y(i))+y(i)
        lj=1.d0
        do m=1,Order
          if (m.ne.j) lj=lj*(yhchose-yuse(m))/(yuse(j)-yuse(m))
        enddo
        lj_gauss(i_local,j)=lj_gauss(i_local,j)+weight_gauss(g)*lj
      enddo;
      lj_gauss2(i_local,j)=0.d0
      do g=1,Ng2
        ! y(1) is defined to be 0 and y(Ny+1) is pi
        yhchose=(1.d0+x_gauss2(g))/2.d0*(y(i+1)-y(i))+y(i)
        lj=1.d0
        do m=1,Order
          if (m.ne.j) lj=lj*(yhchose-yuse(m))/(yuse(j)-yuse(m))
        enddo
        lj_gauss2(i_local,j)=lj_gauss2(i_local,j)+weight_gauss2(g)*lj
      enddo;

    enddo;
  enddo
end subroutine LagrangeQuadyLocalwithadd


!===============================================================================
!Lagrange Interpolation weights times the gauss quadrature weights in Z: For Elastic grid
!===============================================================================
subroutine LagrangeQuadzLocalwithadd(z,Nz,Nz_localVel,Ng,Ng2,Order,&
  min_index_Nz_vel,max_index_Nz_vel,&
  x_gauss,weight_gauss,x_gauss2,weight_gauss2,&
  lj_gauss,lj_gauss2,addztozh_gauss)
  implicit none
  integer, intent(in) :: Nz,Nz_localVel,Ng,Ng2, Order,min_index_Nz_vel,max_index_Nz_vel
  real(8), dimension(1:Nz+1), intent(in) :: z
  real(8), dimension(1:Ng), intent(in) :: x_gauss,weight_gauss
  real(8), dimension(1:Ng2), intent(in) :: x_gauss2,weight_gauss2
  integer :: N, i,jmin,jmax,j,m,w,g,i_local
  real(8), dimension(1:Nz_localVel,1:Order),intent(out) :: lj_gauss,lj_gauss2
  integer, dimension(1:Nz_localVel,1:Order),intent(out) :: addztozh_gauss
  real(8), dimension(1:Order):: zuse
  real(8) :: zhchose,  pi,lj
  pi=datan(1.d0)*4.d0
  N=Order/2
  lj_gauss=0.d0;lj_gauss2=0.d0;
  do i=min_index_Nz_vel,min(Nz-1,max_index_Nz_vel)! Keeping this Nz-1 will make the weights of Nz point 0
  ! Thus we could use same address matrix as that for elastic grid
  ! to velocity grid
    i_local=i-min_index_Nz_vel+1

    jmin=i-N+1;jmax=i+N
    zuse=0.d0
    do w=1,Order
      if (jmin+w-1 .le. 1) then ! Other side of the axis
        zuse(w)=z(Nz+(jmin+w-1)-1)-2.d0*pi!-1.d0*y(-(jmin+w-1)+3)
        addztozh_gauss(i_local,w)=Nz+(jmin+w-1)-1
      elseif (jmin+w-1 .gt. Nz) then
        zuse(w)=2.d0*pi+z((jmin+w-1)-Nz+1)! Periodicity
        addztozh_gauss(i_local,w)=(jmin+w-1)-Nz+1
      else
        zuse(w)=z(jmin+w-1)
        addztozh_gauss(i_local,w)=jmin+w-1
      endif
    enddo
    do j=1,Order
      lj_gauss(i_local,j)=0.d0
      do g=1,Ng
        zhchose=(1.d0+x_gauss(g))/2.d0*(z(i+1)-z(i))+z(i)
        if (i.eq.1) zhchose=(1.d0+x_gauss(g))/2.d0*(2.d0*z(2))-z(2)
        lj=1.d0
        do m=1,Order
          if (m.ne.j) lj=lj*(zhchose-zuse(m))/(zuse(j)-zuse(m))
        enddo
        lj_gauss(i_local,j)=lj_gauss(i_local,j)+weight_gauss(g)*lj
      enddo;
      lj_gauss2(i,j)=0.d0
      do g=1,Ng2
        zhchose=(1.d0+x_gauss2(g))/2.d0*(z(i+1)-z(i))+z(i)
        if (i.eq.1) zhchose=(1.d0+x_gauss2(g))/2.d0*(2.d0*z(2))-z(2)
        lj=1.d0
        do m=1,Order
          if (m.ne.j) lj=lj*(zhchose-zuse(m))/(zuse(j)-zuse(m))
        enddo
        lj_gauss2(i_local,j)=lj_gauss2(i_local,j)+weight_gauss2(g)*lj
      enddo;

    enddo;
  enddo
end subroutine LagrangeQuadzLocalwithadd


subroutine Lagrangeddxlocal(xh,Nx,Order,min_index_Nx_vel,max_index_Nx_vel,dljdx)
  implicit none
  integer, intent(in) :: Nx, Order,min_index_Nx_vel,max_index_Nx_vel
  real(8), dimension(1:Nx), intent(in) :: xh
  integer :: N, i,jmin,jmax,pp,m,Length,w,p,l,i_local
  real(8), dimension(1:max_index_Nx_vel-min_index_Nx_vel+1,1:Order+1),intent(out) :: dljdx
  real(8), dimension(1:Order+1):: xhuse
  real(8) :: xhchose, ljpre, ljpre2
  N=Order/2
  dljdx=0.d0
  Length=Order+1
  do i=min_index_Nx_vel,max_index_Nx_vel
    i_local=i-min_index_Nx_vel+1
    xhchose=xh(i)
    jmin=i-N;jmax=i+N
    jmin=max(jmin,1);jmax=min(jmax,Nx)
    if (jmin.eq.1)  jmax=1+Order
    if (jmax.eq.Nx) jmin=Nx-Order
    xhuse=0.d0
    do w=1,Length;
      xhuse(w)=xh(jmin+w-1);
    enddo
    do pp=1,Length
      do p=1,length
        if (p.ne.pp) then
          ljpre=1.d0/(xhuse(pp)-xhuse(p))
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xhchose-xhuse(m))/(xhuse(pp)-xhuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
      dljdx(i_local,pp)=dljdx(i_local,pp)
    enddo
  enddo

end subroutine Lagrangeddxlocal

!===============================================================================
!Lagrange Second Derivative weights: For d2dy2
!===============================================================================
subroutine Lagrangeddylocal(yh,Ny,Order,min_index_Ny_vel,max_index_Ny_vel,dljdy,add_,indz_)
  implicit none
  integer, intent(in) :: Ny, Order,min_index_Ny_vel,max_index_Ny_vel
  real(8), dimension(1:Ny), intent(in) :: yh
  integer :: N, i,jmin,jmax,pp,m,Length,w,p,i_local
  real(8), dimension(1:max_index_Ny_vel-min_index_Ny_vel+1,1:Order+1),intent(out) :: dljdy
  integer, dimension(1:max_index_Ny_vel-min_index_Ny_vel+1,1:Order+1),intent(out) :: add_,indz_
  real(8), dimension(1:Order+1):: yuse
  real(8) :: ychose, ljpre, pi
  pi=datan(1.d0)*4.d0
  N=Order/2;indz_=-1
  dljdy=0.d0
  Length=Order+1
  do i=min_index_Ny_vel,max_index_Ny_vel
    i_local=i-min_index_Ny_vel+1
    ychose=yh(i)
    jmin=i-N;jmax=i+N
    yuse=0.d0
    do w=1,Length
      if (jmin+w-1 .lt. 1) then ! Other side of the axis
        yuse(w)=-1.d0*yh(-(jmin+w-1)+1)
        add_(i_local,w)=-(jmin+w-1)+1
      elseif (jmin+w-1 .gt. Ny) then
        yuse(w)=2.d0*pi-yh(2*Ny-(jmin+w-1)+1)! Other side of the axis
        add_(i_local,w)=2*Ny-(jmin+w-1)+1
      else
        yuse(w)=yh(jmin+w-1)
        add_(i_local,w)=jmin+w-1;indz_(i_local,w)=1;
      endif
    enddo
    do pp=1,Length
      do p=1,length
        if (p.ne.pp) then
          ljpre=1.d0/(yuse(pp)-yuse(p))
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(ychose-yuse(m))/(yuse(pp)-yuse(m))
            endif
          enddo
          dljdy(i_local,pp)=dljdy(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo
end subroutine Lagrangeddylocal

!===============================================================================
!Lagrange Second Derivative weights: For d2dz2
!===============================================================================
subroutine Lagrangeddzlocal(zh,Nz,Order,min_index_Nz_vel,max_index_Nz_vel,dljdz,add_)
  implicit none
  integer, intent(in) :: Nz, Order,min_index_Nz_vel,max_index_Nz_vel
  real(8), dimension(1:Nz), intent(in) :: zh
  integer :: N, i,jmin,jmax,pp,m,Length,w,p,i_local
  real(8), dimension(1:max_index_Nz_vel-min_index_Nz_vel+1,1:Order+1),intent(out) :: dljdz
  integer, dimension(1:max_index_Nz_vel-min_index_Nz_vel+1,1:Order+1),intent(out) :: add_
  real(8), dimension(1:Order+1):: zuse
  real(8) :: zchose, ljpre
  N=Order/2
  dljdz=0.d0
  Length=Order+1
  do i=min_index_Nz_vel,max_index_Nz_vel
    i_local=i-min_index_Nz_vel+1
    zchose=zh(i)
    jmin=i-N;jmax=i+N
    zuse=0.d0
    do w=1,Length
      if (jmin+w-1 .lt. 1) then ! Periodicity
        zuse(w)=zh((jmin+w-1)+Nz-1)-zh(Nz)
        add_(i_local,w)=(jmin+w-1)+Nz-1
      elseif (jmin+w-1 .gt. Nz) then
        zuse(w)=zh(Nz)+zh((jmin+w-1)-Nz+1)! Periodicity
        add_(i_local,w)=(jmin+w-1)-Nz+1
      else
        zuse(w)=zh(jmin+w-1)
        add_(i_local,w)=(jmin+w-1)
      endif
    enddo
    do pp=1,Length
      do p=1,length
        if (p.ne.pp) then
          ljpre=1.d0/(zuse(pp)-zuse(p))
          do m=1,Length
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(zchose-zuse(m))/(zuse(pp)-zuse(m))
            endif
          enddo
          dljdz(i_local,pp)=dljdz(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo
end subroutine Lagrangeddzlocal

!===============================================================================
subroutine LagrangeHOUCddylocal_conc(yh,Ny,Nyloc,Order,&
  min_index_Ny_vel,max_index_Ny_vel,leftshift,rightshift,adjust,dljdy,add_dljdy,indz_dljdy)
  implicit none
  integer, intent(in) :: Ny,Nyloc,Order,min_index_Ny_vel,max_index_Ny_vel,leftshift,rightshift,adjust
  real(8), dimension(1:Ny), intent(in) :: yh
  real(8), dimension(1:Nyloc,1:Order+adjust),intent(out) :: dljdy
  integer, dimension(1:Nyloc,1:Order+adjust),intent(out) :: add_dljdy,indz_dljdy
  
  integer :: i,jmin,jmax,pp,m,w,p,i_local
  real(8), dimension(1:Order+adjust):: yuse
  real(8) :: yhchose, ljpre, pi
  pi=datan(1.d0)*4.d0 
  dljdy=0.d0;indz_dljdy=-1
  do i=min_index_Ny_vel,max_index_Ny_vel
    i_local=i-min_index_Ny_vel+1
    yhchose=yh(i)
    jmin=i-(Order)/2-leftshift+1;jmax=i+Order/2+rightshift-1
    if (jmax-jmin.ne.Order+adjust-1) STOP 'choose HOUCddy shifts carefully'
    yuse=0.d0
    do w=1,Order+adjust
      if (jmin+w-1 .lt. 1) then ! Other side of the axis
        yuse(w)=-1.d0*yh(-(jmin+w-1)+1)
        add_dljdy(i_local,w)=-(jmin+w-1)+1
      elseif (jmin+w-1 .gt. Ny) then
        yuse(w)=2.d0*pi-yh(2*Ny-(jmin+w-1)+1)! Other side of the axis
        add_dljdy(i_local,w)=2*Ny-(jmin+w-1)+1
      else
        yuse(w)=yh(jmin+w-1)
        add_dljdy(i_local,w)=jmin+w-1;indz_dljdy(i_local,w)=1
      endif
    enddo
    do pp=1,Order+adjust
      do p=1,Order+adjust
        if (p.ne.pp) then
          ljpre=1.d0/(yuse(pp)-yuse(p))
          do m=1,Order+adjust
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(yhchose-yuse(m))/(yuse(pp)-yuse(m))
            endif
          enddo
          dljdy(i_local,pp)=dljdy(i_local,pp)+ljpre
        endif
      enddo
    enddo      
  enddo
  
end subroutine LagrangeHOUCddylocal_conc


subroutine LagrangeHOUCddzlocal_conc(zh,Nz,Nzloc,Order,&
  min_index_Nz_vel,max_index_Nz_vel,leftshift,rightshift,dljdz,add_dljdz)
  implicit none
  integer, intent(in) :: Nz,Nzloc,Order,min_index_Nz_vel,max_index_Nz_vel,leftshift,rightshift
  real(8), dimension(1:Nz), intent(in) :: zh
  real(8), dimension(1:Nzloc,1:Order),intent(out) :: dljdz
  integer, dimension(1:Nzloc,1:Order),intent(out) :: add_dljdz
  
  integer :: i,jmin,jmax,pp,m,w,p,i_local
  real(8), dimension(1:Order):: zuse
  real(8) :: zhchose, ljpre
  
  dljdz=0.d0
  do i=min_index_Nz_vel,max_index_Nz_vel
    i_local=i-min_index_Nz_vel+1
    zhchose=zh(i)
    jmin=i-Order/2-leftshift+1;jmax=i+Order/2+rightshift-1
    if (jmax-jmin.ne.Order-1) STOP 'choose HOUCddz shifts carefully'
    zuse=0.d0
    do w=1,Order
      if (jmin+w-1 .lt. 1) then ! Periodicity
        zuse(w)=zh((jmin+w-1)+Nz-1)-zh(Nz)
        add_dljdz(i_local,w)=(jmin+w-1)+Nz-1
      elseif (jmin+w-1 .gt. Nz) then
        zuse(w)=zh(Nz)+zh((jmin+w-1)-Nz+1)! Periodicity
        add_dljdz(i_local,w)=(jmin+w-1)-Nz+1
      else
        zuse(w)=zh(jmin+w-1)
        add_dljdz(i_local,w)=jmin+w-1
      endif
    enddo
    do pp=1,Order
      do p=1,Order
        if (p.ne.pp) then
          ljpre=1.d0/(zuse(pp)-zuse(p))
          do m=1,Order
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(zhchose-zuse(m))/(zuse(pp)-zuse(m))
            endif
          enddo
          dljdz(i_local,pp)=dljdz(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo
end subroutine LagrangeHOUCddzlocal_conc

subroutine LagrangeHOUCddxlocal_conc(xh,Nx,Nxloc,Order,leftshift,rightshift,PUshift,&
  min_index_Nx_vel,max_index_Nx_vel,dljdx,address)
  implicit none
  integer, intent(in) :: Nx,Nxloc,Order,leftshift,rightshift,PUshift,min_index_Nx_vel,max_index_Nx_vel
  real(8), dimension(1:Nx), intent(in) :: xh
  real(8), dimension(1:Nxloc,1:Order), intent(out) :: dljdx
  integer, dimension(1:Nxloc,1:Order), intent(out) :: address
  
  integer :: i,jmin,jmax,pp,m,w,p,i_local,st,en
  real(8), dimension(1:Order):: xuse
  real(8) :: xhchose, ljpre
  
  dljdx=0.d0
  do i=min_index_Nx_vel,max_index_Nx_vel
    i_local=i-min_index_Nx_vel+1
    xhchose=xh(i)
    jmin=i-(Order)/2-leftshift+1;jmax=i+Order/2+rightshift-1
    if (jmax-jmin.ne.Order-1) STOP 'choose HOUCddx shifts carefully'
    st=1;en=Order
    if (jmin.lt.1) then 
      st=1;en=jmax-1+jmin ! Comment these to maintain stencil length. This reduces the stencil near boundaries
      jmin=1;jmax=jmin+Order-1
    elseif (jmax.gt.Nx) then 
      en=Order;st=2*(jmax-(Nx))+1 ! Comment these to maintain stencil length. This reduces the stencil near boundaries
      jmax=Nx;jmin=jmax-Order+1  
    endif       
    xuse=0.d0
    do w=1,Order;    
      xuse(w)=xh(jmin+w-1);   
      address(i_local,w)=jmin+w-1-min_index_Nx_vel+1
      if (address(i_local,w).le.0) address(i_local,w)=address(i_local,w)+&
      Nxloc+PUshift
    enddo
    do pp=st,en
      do p=st,en
        if (p.ne.pp) then
          ljpre=1.d0/(xuse(pp)-xuse(p))
          do m=st,en
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xhchose-xuse(m))/(xuse(pp)-xuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo
  
end subroutine LagrangeHOUCddxlocal_conc

subroutine LagrangeHOUCddxlocal_indiv_internal(x,Nx,Nx_localPres,Order,leftshift,rightshift,PUshift,&
  min_index_Nx_pres,max_index_Nx_pres,dljdx,address)
  implicit none
  integer, intent(in) :: Nx,Nx_localPres,Order,leftshift,rightshift,PUshift,min_index_Nx_pres,max_index_Nx_pres
  real(8), dimension(1:Nx+1), intent(in) :: x
  real(8), dimension(1:Nx_localPres,1:Order), intent(out) :: dljdx
  integer, dimension(1:Nx_localPres,1:Order), intent(out) :: address

  integer :: i,jmin,jmax,pp,m,w,p,i_local,st,en
  real(8), dimension(1:Order):: xuse
  real(8) :: xhchose, ljpre

  dljdx=0.d0
  do i=min_index_Nx_pres,max_index_Nx_pres
    i_local=i-min_index_Nx_pres+1
    xhchose=x(i)
    jmin=i-(Order)/2-leftshift+1;jmax=i+Order/2+rightshift-1
    if (jmax-jmin.ne.Order-1) STOP 'choose HOUCddx shifts carefully'
    st=1;en=Order
    ! if (jmin.lt.1) then
    !   st=1;en=jmax-1+jmin ! Comment these to maintain stencil length. This reduces the stencil near boundaries
    !   jmin=1;jmax=jmin+Order-1
    ! else
    if (jmax.gt.Nx+1) then
      en=Order;st=2*(jmax-(Nx+1))+1 ! Comment these to maintain stencil length. This reduces the stencil near boundaries
      jmax=Nx+1;jmin=jmax-Order+1
    endif
    xuse=0.d0
    do w=1,Order;
      if (jmin+w-1.lt.1.and.min_index_Nx_pres.eq.1) then
        xuse(w)=-1.d0*x(1-(jmin+w-1))
        address(i_local,w)=1-(jmin+w-1)
      else
      xuse(w)=x(jmin+w-1);
      address(i_local,w)=jmin+w-1-min_index_Nx_pres+1
    endif
      if (address(i_local,w).le.0) address(i_local,w)=address(i_local,w)+&
      Nx_localPres+PUshift
    enddo
    do pp=st,en
      do p=st,en
        if (p.ne.pp) then
          ljpre=1.d0/(xuse(pp)-xuse(p))
          do m=st,en
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xhchose-xuse(m))/(xuse(pp)-xuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo

end subroutine LagrangeHOUCddxlocal_indiv_internal

subroutine LagrangeVelgradonPresXLocalwithadd(x,Nx,Nx_localPres,Order,&
  min_index_Nx_pres,max_index_Nx_pres,shift,dljdx,address)
  implicit none
  integer, intent(in) :: Nx,Nx_localPres, Order,min_index_Nx_pres,max_index_Nx_pres
  integer, intent(in) :: shift
  real(8), dimension(1:Nx+1), intent(in) :: x
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Nx_localPres,1:Order+1),intent(out) :: dljdx
  integer, dimension(1:Nx_localPres,1:Order+1),intent(out) :: address
  real(8), dimension(1:Order+1):: xuse
  real(8) :: xchose, ljpre
  N=Order/2
  dljdx=0.d0

  do i=min_index_Nx_pres,max_index_Nx_pres
    i_local=i-min_index_Nx_pres+1
    xchose=x(i)
    jmin=i-N;jmax=i+N
    jmin=max(jmin,1);jmax=min(jmax,Nx+1)
    if (jmin.eq.1) jmax=jmin+order
    if (jmax.eq.Nx+1) jmin=jmax-order+2
    xuse=0.d0
    do w=1,Order+1
      xuse(w)=x(jmin+w-1)
      address(i_local,w)=jmin+w-min_index_Nx_pres
      if (address(i_local,w).le.0) address(i_local,w)=Nx_localPres+address(i_local,w)+shift
    enddo
    do pp=1,Order+1
      do p=1,Order+1
        if (p.ne.pp) then
          ljpre=1.d0/(xuse(pp)-xuse(p))
          do m=1,Order+1
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(xchose-xuse(m))/(xuse(pp)-xuse(m))
            endif
          enddo
          dljdx(i_local,pp)=dljdx(i_local,pp)+ljpre
        endif
      enddo
    enddo
  enddo

end subroutine LagrangeVelgradonPresXLocalwithadd


subroutine LagrangeVelgradonPresZLocalwithadd(z,Nz,Nz_localPres,Order,&
  min_index_Nz_pres,max_index_Nz_pres,dljdz,addzhtoz)
  implicit none
  integer, intent(in) :: Nz,Nz_localPres,Order,min_index_Nz_pres,max_index_Nz_pres
  real(8), dimension(1:Nz+1), intent(in) :: z
  real(8), dimension(1:Nz_localPres,1:Order+1),intent(out) :: dljdz
  integer, dimension(1:Nz_localPres,1:Order+1),intent(out) :: addzhtoz

  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Order+1):: zuse
  real(8) :: zchose, ljpre,pi
  pi=datan(1.d0)*4.d0
  N=Order/2
  dljdz=0.d0;addzhtoz=0
  MainLoop:do i=max(2,min_index_Nz_pres),min(Nz,max_index_Nz_pres)
    i_local=i-min_index_Nz_pres+1
    zchose=z(i)
    jmin=i-N;jmax=i+N
    zuse=0.d0
    do w=1,Order+1
      if (jmin+w-1 .le.1) then
        zuse(w)=z(Nz+(jmin+w-1)-1)-2.d0*pi
        addzhtoz(i_local,w)=Nz+(jmin+w-1)-1
      elseif (jmin+w-1 .gt.Nz) then
        zuse(w)=2.d0*pi+z((jmin+w-1)-Nz+1)
        addzhtoz(i_local,w)=(jmin+w-1)-Nz+1
      else
        zuse(w)=z(jmin+w-1)
        addzhtoz(i_local,w)=jmin+w-1
      endif
    enddo
    do pp=1,Order+1
      do p=1,Order+1
        if (p.ne.pp) then
          ljpre=1.d0/(zuse(pp)-zuse(p))
          do m=1,Order+1
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(zchose-zuse(m))/(zuse(pp)-zuse(m))
            endif
          enddo
          dljdz(i_local,pp)=dljdz(i_local,pp)+ljpre
        endif
      enddo
    enddo

  enddo MainLoop
end subroutine LagrangeVelgradonPresZLocalwithadd


subroutine LagrangeVelgradonPresYLocalwithadd(y,Ny,Ny_localPres,Order,&
  min_index_Ny_pres,max_index_Ny_pres,dljdy,address,indz_address)
  implicit none
  integer, intent(in) :: Ny,Ny_localPres, Order,min_index_Ny_pres,max_index_Ny_pres
  real(8), dimension(1:Ny+1), intent(in) :: y
  integer :: N, i,jmin,jmax,j,m,w,pp,p,i_local
  real(8), dimension(1:Ny_localPres,1:Order+1),intent(out) :: dljdy
  integer, dimension(1:Ny_localPres,1:Order+1),intent(out) :: address,indz_address
  real(8), dimension(1:Order+1):: yuse
  real(8) :: ychose, ljpre
  N=Order/2;indz_address=-1
  dljdy=0.d0
  do i=min_index_Ny_pres,max_index_Ny_pres
    i_local=i-min_index_Ny_pres+1
    ychose=y(i)
    jmin=i-N;jmax=i+N-1
    yuse=0.d0
    do w=1,Order+1
      if (jmin+w-1 .lt.1) then
        yuse(w)=-1.d0*y(-(jmin+w-1)+2)
        address(i_local,w)=-(jmin+w-1)+2
      elseif (jmin+w-1 .gt.Ny+1) then
        yuse(w)=2.d0*y(Ny+1)-y(2*Ny-(jmin+w-1)+2)
        address(i_local,w)=2*Ny-(jmin+w-1)+2
      else
        yuse(w)=y(jmin+w-1)
        address(i_local,w)=jmin+w-1;indz_address(i_local,w)=1
      endif
    enddo

    do pp=1,Order+1
      do p=1,Order+1
        if (p.ne.pp) then
          ljpre=1.d0/(yuse(pp)-yuse(p))
          do m=1,Order+1
            if (m.ne.pp .and. m.ne.p) then
              ljpre=ljpre*(ychose-yuse(m))/(yuse(pp)-yuse(m))
            endif
          enddo
          dljdy(i_local,pp)=dljdy(i_local,pp)+ljpre
        endif
      enddo
    enddo

  enddo
end subroutine LagrangeVelgradonPresYLocalwithadd
