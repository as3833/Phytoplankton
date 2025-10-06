!=================================================================================================
! module_grid: Contains definition of the grid.
!-------------------------------------------------------------------------------------------------
module module_grid
  implicit none
  ! ---------------------- START: Input Variables -----------------
  integer :: Start_for_first_time ! Is it a restart or a new run
  integer :: NprocX,NprocY,NprocZ ! Distribution of processors
  real(8) :: Asratio,RadOuter     ! Extent of computational domain
  integer :: Nx, Ny, Nz, Ng,Ng2, Nxinternal,Nxinternalmax,Nxinternalmin !Number of mesh points on fluid and helix
  real(8) :: xform,yform ! Fluid Grid stretching amount and helix geomegry
  real(8) :: deltat,EndTime,CFL,mindeltat ! Time discretization 1/2
  integer :: slowlystart,InitialTransientstart,InitialTransientend,adaptivetimestep,MaxStep ! Time discretization 2/2
  real(8) :: densityfluid, densityparticle,mu2 ! Newtonian solvent viscosity, and, fluid & particle density
  real(8) :: De,Bi,PolymerL,bPoly,polyConcDricWt,polyConcNeumWt,polyConcSurfDric,polyConcSurfGrad,alphaGeisekus ! Viscoelastic properties 1/2
  integer :: Oldroyd,fenep,feneCR,Geisekus,EVP ! Viscoelastic properties 2/2
  integer :: viscsolve,rheology,partdynamics,extensionalRheology,generalRheology,bacteria,PISTRegionsCalculations=1 ! What would the simulation do
  integer :: finitedifferenceForSing,Startflowdirection ! Wanna start particle near flow direction
  real(8) :: EULthtdeg,EULphideg,EULpsideg ! Starting orientation
  integer :: tamesmallomega,fixrotation,fixtranslation,forceFree,torqueFree ! Constraints on particle motion 1/2
  integer :: rotateatprescribed,moveatprescribed ! Constraints on particle motion 2/2
  real(8) :: OmegaX_Imposed,OmegaY_Imposed,OmegaZ_Imposed ! Imposed particle angular velocity
  real(8) :: Uparticle_Imposed,Vparticle_Imposed,Wparticle_Imposed ! Imposed particle translational velocity
  real(8) :: U_far_Imposed,V_far_Imposed,W_far_Imposed ! Imposed far field uniform velocity
  real(8) :: Fardudx,Fardudy,Fardudz, Fardvdx,Fardvdy,Fardvdz,Fardwdx,Fardwdy,Fardwdz ! Imposed far field velocity gradients
  integer :: LagOrderLapX,LagOrderLapY,LagOrderLapZ ! Laplacian operator: spatial discretization order
  integer :: LagOrderv2PX,LagOrderv2PY,LagOrderv2PZ ! vel to pressure grid differential or interpolation: spatial discretization order
  integer :: LagOrderP2VX,LagOrderP2VY,LagOrderP2VZ ! pressure to vel grid differential or interpolation: spatial discretization order
  integer :: LagOrderE2VX,LagOrderE2VY,LagOrderE2VZ ! elastic to vel grid differential or interpolation: spatial discretization order
  integer :: LagOrderElastX1,LagOrderElastY1,LagOrderElastZ1 ! elastic convection terms: spatial discretization order
  real(8) :: gravity_Imposed,gx,gy,gz ! Imposed gravity vector
  real(8) :: Ext_force_Imposed,Ext_force_x,Ext_force_y,Ext_force_z ! Imposed external force vector, other than gravity
  real(8) :: Ext_Torque_Imposed,Ext_Torque_x,Ext_Torque_y,Ext_Torque_z ! Imposed external torque vector
  real(8) :: tolDAGMG,tolGMRES,tolDAGMGElastic,maxErrorElastic, maxErrorElasticAbs ! Tolerance related to different iterative algorithms
  integer :: iterdagmg,iprintDAGMG,kiterationMax ! AGMG parameters and no of inner iterations
  real(8) :: beta_CrankNich_0U,beta_CrankNich,beta_CrankNich_L ! Learning rate of weighted Jacobi algorithm for solving polymer constitutive equations
  character(len=200) :: out_path ! Where to store the data
  integer :: checkpointFreq,outputVTSfrequency ! How much to checkpoint and output vts files
  integer :: outputvtsfile,outputpressurevts,outputvelocityvts,outputlocalDevts ! What to output 1/2
  integer :: outputpolystretchvts,outputviscousstressvts,outputpolymerstressvts ! What to output 2/2
  ! ---------------------- END: Input Variables -----------------

  ! ---------------------- START: Variables Immediately defined from input variables -----------------
  real(8), dimension(:), allocatable :: x, xh, y, yh, z, zh,xinner,xall
  real(8) :: Time
  real(8) :: beta_Euler_0U,beta_Euler,beta_Euler_L
  real(8) :: quaternion1,quaternion2,quaternion3,quaternion4
  real(8) :: RotMat11,RotMat12,RotMat13
  real(8) :: RotMat21,RotMat22,RotMat23
  real(8) :: RotMat31,RotMat32,RotMat33
  real(8) :: utransbody,vtransbody,wtransbody
  real(8) :: OmegabodyX,OmegabodyY,OmegabodyZ
  real(8) :: FardudxBody,FardudyBody,FardudzBody
  real(8) :: FardvdxBody,FardvdyBody,FardvdzBody
  real(8) :: FardwdxBody,FardwdyBody,FardwdzBody
  real(8) :: U_far_Imposed_body,V_far_Imposed_body,W_far_Imposed_body
  real(8) :: U_particle_body,V_particle_body,W_particle_body
  integer :: infgrad
  character(len=200) :: out_path_ParaView,out_path_checkpoint
  ! ---------------------- END: Variables Immediately defined from input variables -----------------

  ! ---------------------- START: Some Globally used variables -----------------
  real(8) :: focus,lineelem_min_local,lineelem_min,maxallPoly,maxallPolyLin,CFLeffective,mindeltatread
  integer :: prevprintVTS,kiteration,deltatChanged,bb_undist
  integer :: itimestep=0,PreviousCheckpoint=0,counterVTSOUT=0,counterExtOUT=0
  real(8) :: quaternion_rhs1_nm1,quaternion_rhs2_nm1,quaternion_rhs3_nm1,quaternion_rhs4_nm1
  real(8) :: quaternion_rhs1_nm2,quaternion_rhs2_nm2,quaternion_rhs3_nm2,quaternion_rhs4_nm2
  real(8) :: RotMat11_prev,RotMat12_prev,RotMat13_prev
  real(8) :: RotMat21_prev,RotMat22_prev,RotMat23_prev
  real(8) :: RotMat31_prev,RotMat32_prev,RotMat33_prev
  real(8) :: deltatprev,deltatfirst,deltatread
  integer:: nrestDAGMG=10,ijobSolve=212,ijobSetup=1
  real(8) :: oneDGauss1_weight,oneDGauss1_abisca
  real(8),dimension(1:2) :: oneDGauss2_weight,oneDGauss2_abisca
  real(8),dimension(1:3) :: oneDGauss3_weight,oneDGauss3_abisca
  real(8),dimension(1:4) :: oneDGauss4_weight,oneDGauss4_abisca
  real(8),dimension(1:5) :: oneDGauss5_weight,oneDGauss5_abisca
  integer :: iterprev_CrankNich_0U,iterprev_CrankNich,iterprev_CrankNich_L

end module module_grid
!=================================================================================================

module module_MPI ! MPI params and domain decomposed variables
  implicit none
  ! --------------------------START: processor topology --------------------------
  integer :: IRANK,NPROC,NProcCentral,mpierr,SizeProc,ProcFar
  integer :: inx,iny,inz,EndYpoints,Nxloc,Nyloc,Nzloc,NxlocPres,NylocPres,NzlocPres
  integer :: Block2, Block3, Block4, Block5, Block6, Block7, Block26, Block37
  integer, dimension(:),allocatable :: BlockyArray,ProcFarAry
  ! --------------------------END: processor topology --------------------------
  ! --------------------------START: length across different dimensions --------------------------
  integer :: min_index_Nx_vel,max_index_Nx_vel,min_index_Ny_vel,max_index_Ny_vel,min_index_Nz_vel,max_index_Nz_vel
  integer :: min_index_Nx_pres,max_index_Nx_pres,min_index_Ny_pres,max_index_Ny_pres,min_index_Nz_pres,max_index_Nz_pres
  integer :: local_length_Vel,local_length_Pres
  integer :: min_index_Nx2_vel,max_index_Nx2_vel,min_index_Ny2_vel,max_index_Ny2_vel,min_index_Nz2_vel,max_index_Nz2_vel
  integer :: min_index_Nx3_vel,max_index_Nx3_vel,min_index_Ny3_vel,max_index_Ny3_vel,min_index_Nz3_vel,max_index_Nz3_vel
  integer :: Ny2_local,Nz2_local,Nx2_local,Ny3_local,Nz3_local,Nx3_local
  integer :: Ny4_local,Nz4_local,Nx4_local,Ny5_local,Nz5_local,Nx5_local
  integer :: Ny6_local,Nz6_local,Nx6_local,Ny7_local,Nz7_local,Nx7_local
  integer, dimension(:),allocatable :: min_index_Ny_vel_block,min_index_Nz_vel_block,min_index_Nx_vel_block
  integer, dimension(:),allocatable :: max_index_Ny_vel_block,max_index_Nz_vel_block,max_index_Nx_vel_block
  integer, dimension(:),allocatable :: Ny_local_block,Nz_local_block,Nx_local_block,Nx_local_blockParticle
  integer, dimension(:),allocatable :: Ny_others_vel,Nz_others_vel,Ny_others_Pres,Nz_others_Pres,Ny_others_Elast,Nz_others_Elast
  integer :: min_index_Nx2_pres,max_index_Nx2_pres,min_index_Ny2_pres,max_index_Ny2_pres,min_index_Nz2_pres,max_index_Nz2_pres
  integer :: min_index_Nx3_pres,max_index_Nx3_pres,min_index_Ny3_pres,max_index_Ny3_pres,min_index_Nz3_pres,max_index_Nz3_pres
  integer :: Ny2_Pres_local,Nz2_Pres_local,Nx2_Pres_local,Ny3_Pres_local,Nz3_Pres_local,Nx3_Pres_local
  integer :: Ny4_Pres_local,Nz4_Pres_local,Nx4_Pres_local,Ny5_Pres_local,Nz5_Pres_local,Nx5_Pres_local
  integer :: Ny6_Pres_local,Nz6_Pres_local,Nx6_Pres_local,Ny7_Pres_local,Nz7_Pres_local,Nx7_Pres_local
  integer, dimension(:),allocatable :: min_index_Ny_Pres_block,min_index_Nz_Pres_block,min_index_Nx_Pres_block
  integer, dimension(:),allocatable :: max_index_Ny_Pres_block,max_index_Nz_Pres_block,max_index_Nx_Pres_block
  integer, dimension(:),allocatable :: Ny_Pres_local_block,Nz_Pres_local_block,Nx_Pres_local_block
  integer :: Nx26_Pres_local,Ny26_Pres_local
  integer :: min_index_Nx2_Elast,max_index_Nx2_Elast,min_index_Ny2_Elast,max_index_Ny2_Elast,min_index_Nz2_Elast,max_index_Nz2_Elast
  integer :: min_index_Nx3_Elast,max_index_Nx3_Elast,min_index_Ny3_Elast,max_index_Ny3_Elast,min_index_Nz3_Elast,max_index_Nz3_Elast
  integer :: Ny2_Elast_local,Nz2_Elast_local,Nx2_Elast_local,Ny3_Elast_local,Nz3_Elast_local,Nx3_Elast_local
  integer :: Ny4_Elast_local,Nz4_Elast_local,Nx4_Elast_local,Ny5_Elast_local,Nz5_Elast_local,Nx5_Elast_local
  integer :: Ny6_Elast_local,Nz6_Elast_local,Nx6_Elast_local,Ny7_Elast_local,Nz7_Elast_local,Nx7_Elast_local
  integer, dimension(:),allocatable :: min_index_Ny_Elast_block,min_index_Nz_Elast_block,min_index_Nx_Elast_block
  integer, dimension(:),allocatable :: max_index_Ny_Elast_block,max_index_Nz_Elast_block,max_index_Nx_Elast_block
  integer, dimension(:),allocatable :: Ny_Elast_local_block,Nz_Elast_local_block,Nx_Elast_local_block
  integer :: Block2ElemVel,Block3ElemVel
  integer :: Block2Elemyhtoy,Block3Elemyhtoy,Block4Elemzhtoz,Block5Elemzhtoz
  integer :: Block2Elemyhtoyh,Block3Elemyhtoyh,Block4Elemzhtozh,Block5Elemzhtozh
  integer :: Block2Elemytoyh,Block3Elemytoyh,Block4Elemztozh,Block5Elemztozh
  integer :: Block2Elemytoyh_onlysurf,Block3Elemytoyh_onlysurf
  integer :: Block2ElemytoyhParticle,Block3ElemytoyhParticle,Block4ElemztozhParticle,Block5ElemztozhParticle
  integer :: Block2ElemElasConv,Block3ElemElasConv,Block4ElemElasConv,Block5ElemElasConv
  integer :: Block2ElemElasConvLin,Block3ElemElasConvLin,Block4ElemElasConvLin,Block5ElemElasConvLin
  integer :: min_index_Nx_elast,max_index_Nx_elast
  integer :: NxLocElast,local_length_Elast_lin,local_length_Elast_lin_internal
! --------------------------END: length across different dimensions --------------------------
  ! --------------------------START: Laplacian operators--------------------------
  integer :: Ny2,Ny3,Nz4,Nz5,Nx6,Nx7,L2,L3,L4,L5,L6,L7,Nx6_pres,Nx7_pres
  integer :: ElemLapCSRAlocal,ElemLapCSRAlocal_conc
  real(8), dimension(:),allocatable :: CSRLapALoc,WeightLapLoc
  integer, dimension(:),allocatable :: CSRLapJALoc,CSRLapIALoc
  integer, dimension(:),allocatable :: listrank_lap
  real(8), dimension(:),allocatable :: RHSsetup,Guesssetup
  integer :: ifirstlistrank
  ! --------------------------END: Laplacian operators--------------------------
  ! --------------------------START: Divergence operators------------------------
  real (8), dimension(:,:), allocatable :: lagxhtox,lagdvldxonx,lagyhtoy,lagdvldyony,lagzhtoz,lagdvldzonz
  integer , dimension(:,:), allocatable :: addxhtox,addyhtoy,indz_addyhtoy,addzhtoz,AddressMatyVel2Pres

  real (8), dimension(:,:), allocatable :: lagdvldxonxh,lagdvldyonyh,lagdvldzonzh
  integer , dimension(:,:), allocatable :: addxhtoxh,addzhtozh,AddressMatyVel2Vel

  real (8), dimension(:)  , allocatable :: DxiDx1_div,DxiDx2_div,DxiDx3_div,DxiDx4_div
  real (8), dimension(:)  , allocatable :: DxiDx5_div,DxiDx6_div,DxiDx7_div,DxiDx8_div
  real (8), dimension(:)  , allocatable :: DxiDx1_VG,DxiDx2_VG,DxiDx3_VG,DxiDx4_VG
  real (8), dimension(:)  , allocatable :: DxiDx5_VG,DxiDx6_VG,DxiDx7_VG,DxiDx8_VG
  real (8), dimension(:)  , allocatable :: DxiDx1_VG_VelGrid,DxiDx2_VG_VelGrid,DxiDx3_VG_VelGrid,DxiDx4_VG_VelGrid
  real (8), dimension(:)  , allocatable :: DxiDx5_VG_VelGrid,DxiDx6_VG_VelGrid,DxiDx7_VG_VelGrid,DxiDx8_VG_VelGrid
  ! --------------------------END: Divergence operators--------------------------
  real (8), dimension(:,:), allocatable :: lag_dveldx,lag_dveldy,lag_dveldz
  integer , dimension(:,:), allocatable :: add_dveldx,AddressMat_dveldy,add_dveldz
  integer :: Block2Elem_dveldy,Block3Elem_dveldy

  ! --------------------------START: Pressure and Elastic Gradient operators--------------------------
  real (8), dimension(:,:), allocatable :: lagxtoxh,lagdpdxonxh,lagytoyh,lagdpdyonyh,lagztozh,lagdpdzonzh
  integer , dimension(:,:), allocatable :: addxtoxh,addztozh,AddressMatyPres2Vel
  real (8), dimension(:,:), allocatable :: lagxtoxh_elas,lagdEdxonxh_elas,lagytoyh_elas
  real (8), dimension(:,:), allocatable :: lagdEdyonyh_elas,lagztozh_elas,lagdEdzonzh_elas
  integer , dimension(:,:), allocatable :: addxtoxh_elas,addztozh_elas,AddressMatyElast2Vel
  real (8), dimension(:)  , allocatable :: DxiDx1_pgrad,DxiDx2_pgrad,DxiDx3_pgrad,DxiDx4_pgrad
  real (8), dimension(:)  , allocatable :: DxiDx5_pgrad,DxiDx6_pgrad,DxiDx7_pgrad,DxiDx8_pgrad
  ! --------------------------END: Pressure and Elastic Gradient operators--------------------------

  ! ------------ START: Polymer convection operators ------------
  real (8), dimension(:,:), allocatable :: dljdxPve_HOUC1,dljdxNve_HOUC1,dljdxInternalPve_HOUC1,dljdxInternalNve_HOUC1
  real (8), dimension(:,:), allocatable :: dljdyPve_HOUC1,dljdyNve_HOUC1,dljdzPve_HOUC1,dljdzNve_HOUC1
  real (8), dimension(:,:), allocatable :: dljdyElastConvEven_HOUC1
  integer , dimension(:,:), allocatable :: add_dljdxPve_HOUC1,add_dljdxNve_HOUC1
  integer , dimension(:,:), allocatable :: add_dljdxInternalPve_HOUC1,add_dljdxInternalNve_HOUC1
  integer , dimension(:,:), allocatable :: AddressElasConvdljdyPve_HOUC1,AddressElasConvdljdyNve_HOUC1
  integer , dimension(:,:), allocatable :: AddressElasLinearConvdljdyPve_HOUC1,AddressElasLinearConvdljdyNve_HOUC1
  integer , dimension(:,:), allocatable :: add_dljdzPve_HOUC1,add_dljdzNve_HOUC1
  integer , dimension(:,:), allocatable :: add_ljdyElastConvEven_HOUC1,indz_ljdyElastConvEven_HOUC1

  integer :: ElemCSRPsiConv_X,ElemCSRPsiConv_Y,ElemCSRPsiConv_Z
  integer :: ElemCSRPsiConv_Linear_X,ElemCSRPsiConv_Linear_Y,ElemCSRPsiConv_Linear_Z
  real (8), dimension(:), allocatable :: CSRPsiConvA_X,CSRPsiConvA_X_NN,CSRPsiConvA_Linear_X
  real (8), dimension(:), allocatable :: CSRPsiConvA_Y,CSRPsiConvA_Y_NN,CSRPsiConvA_Linear_Y
  real (8), dimension(:), allocatable :: CSRPsiConvA_Z,CSRPsiConvA_Z_NN,CSRPsiConvA_Linear_Z
  integer , dimension(:), allocatable :: CSRPsiConvJA_X,CSRPsiConvIA_X
  integer , dimension(:), allocatable :: CSRPsiConvJA_Y,CSRPsiConvIA_Y
  integer , dimension(:), allocatable :: CSRPsiConvJA_Z,CSRPsiConvIA_Z
  integer , dimension(:), allocatable :: CSRPsiConvJA_X_NN,CSRPsiConvIA_X_NN
  integer , dimension(:), allocatable :: CSRPsiConvJA_Y_NN,CSRPsiConvIA_Y_NN
  integer , dimension(:), allocatable :: CSRPsiConvJA_Z_NN,CSRPsiConvIA_Z_NN
  integer , dimension(:), allocatable :: CSRPsiConvJA_Linear_X,CSRPsiConvIA_Linear_X
  integer , dimension(:), allocatable :: CSRPsiConvJA_Linear_Y,CSRPsiConvIA_Linear_Y
  integer , dimension(:), allocatable :: CSRPsiConvJA_Linear_Z,CSRPsiConvIA_Linear_Z
  ! ------------ END: Polymer convection operators ------------

  ! ------------ START: Gauss quadrature operators ------------
  real (8), dimension(:), allocatable :: weight_gauss,x_gauss,weight_gauss2,x_gauss2
  real (8), dimension(:,:), allocatable :: lj_gauss_x,lj_gauss_x_part,lj_gauss_y,lj_gauss_z
  real (8), dimension(:,:), allocatable :: lj_gauss_x2,lj_gauss_x_part2,lj_gauss_y2,lj_gauss_z2
  real (8), dimension(:), allocatable :: VolumeElement,VolumeElementInternal,lineElement
  real (8), dimension(:), allocatable :: SurfaceElementForPressure,SurfaceElementForVelocity
  real (8), dimension(:), allocatable :: pdotn_integ_x,pdotn_integ_y,pdotn_integ_z
  integer , dimension(:,:), allocatable :: lj_gauss_x_address,lj_gauss_x_part_address
  integer , dimension(:,:), allocatable :: lj_gauss_z_address,AddressMatylj_gauss_y
  integer , dimension(:,:), allocatable :: AddressMatylj_gauss_y_surf,AddressMatylj_gauss_yParticle
  ! ------------ END: Gauss quadrature operators ------------

  ! ------------ START: Terms related to calculating polymer phase surface force/ torque ------------
  real(8), dimension(:,:), allocatable :: dljdy_velgrid,dljdz_velgrid
  integer, dimension(:,:), allocatable :: add_dljdz_velgrid,Addr_dljdy_velgrid
  ! ------------ END: Terms related to calculating polymer phase surface force/ torque ------------

  ! ------------ START: Mesh related terms ------------
  real(8), dimension(:),allocatable :: r_cart,z_cart
  real(8), dimension(:),allocatable :: xcartbodysurf1,ycartbodysurf1,zcartbodysurf1
  real(8), dimension(:),allocatable :: xcartbodysurf1_pres,ycartbodysurf1_pres,zcartbodysurf1_pres
  real(8), dimension(:),allocatable :: xcartbody1,ycartbody1,zcartbody1,xh_3d,yh_3d,zh_3d,x_3d,y_3d,z_3d
  real(8), dimension(:),allocatable :: xcartbody1_Pgrid,ycartbody1_Pgrid,zcartbody1_Pgrid
  real(8), dimension(:),allocatable :: xcartbody1_internal,ycartbody1_internal,zcartbody1_internal
  ! ------------ END: Mesh related terms ------------


  real(8):: Uniform_1,Uniform_2,Uniform_3
  real(8):: Uniform_1_nm1,Uniform_2_nm1,Uniform_3_nm1
  ! real(8):: beta_Uniform_1,beta_Uniform_2,beta_Uniform_3
  ! real(8):: beta_Uniform_1_nm1,beta_Uniform_2_nm1,beta_Uniform_3_nm1
  real(8):: Strain_Flow1,Strain_Flow2,Strain_Flow3,Strain_Flow4,Strain_Flow5
  real(8):: Rotation_Flow1,Rotation_Flow2,Rotation_Flow3

  real(8), dimension (1:3,1:3) :: Mobility_Torque,Mobility_Force,Resistivty_Torque,Resistivty_Force
  real(8) :: Bretherton

  ! ------------ START: resistivity/ mobility calculations ------------
  real(8) :: NetNNForX, NetNNForY, NetNNForZ
  real(8) :: NetNNForX_body,NetNNForY_body,NetNNForZ_body
  real(8) :: NetNNTorX, NetNNTorY, NetNNTorZ
  real(8) :: NetNNTorX_body, NetNNTorY_body, NetNNTorZ_body
  real(8):: Non_Newt_StrainForcX_body,Non_Newt_StrainForcY_body,Non_Newt_StrainForcZ_body
  real(8):: Non_Newt_PresForcx_body,Non_Newt_PresForcy_body,Non_Newt_PresForcz_body
  real(8):: Non_Newt_StrainTorqX_body,Non_Newt_StrainTorqY_body,Non_Newt_StrainTorqZ_body
  real(8):: Non_Newt_PresTorqx_body,Non_Newt_PresTorqy_body,Non_Newt_PresTorqz_body
  real(8):: Elast_Tor_x_body,Elast_Tor_y_body,Elast_Tor_z_body
  real(8):: Elast_For_x_body,Elast_For_y_body,Elast_For_z_body
  real(8) :: grav_space_X,grav_space_Y,grav_space_Z
  real(8) :: grav_body_X, grav_body_Y, grav_body_Z
  real(8) :: Ext_force_space_X,Ext_force_space_Y,Ext_force_space_Z
  real(8) :: Ext_force_body_X, Ext_force_body_Y, Ext_force_body_Z
  real(8) :: Ext_torque_space_X,Ext_torque_space_Y,Ext_torque_space_Z
  real(8) :: Ext_torque_body_X, Ext_torque_body_Y, Ext_torque_body_Z
  ! ------------ END: resistivity/ mobility calculations ------------
  ! ------------ START: motion induced problem and undisturbed vels ------------
  real(8), dimension(:),allocatable :: u_local_Newt,v_local_Newt,w_local_Newt,p_local_Newt,p_local_Newt_prev
  real(8), dimension(:),allocatable :: dx_pressure_corrotational,dy_pressure_corrotational,dz_pressure_corrotational
  real(8), dimension(:),allocatable :: u_local_Undist,v_local_Undist,w_local_Undist
  real(8), dimension(:),allocatable :: u_local_Undist_Pgrid,v_local_Undist_Pgrid,w_local_Undist_Pgrid
  real(8), dimension(:),allocatable :: u_local_Undist_Pgrid_internal,v_local_Undist_Pgrid_internal
  real(8), dimension(:),allocatable :: w_local_Undist_Pgrid_internal
  ! ------------ END: motion induced problem and undisturbed vels ------------
  ! ------------ START: polymer induced problem ------------
  real(8), dimension(:),allocatable :: u_local_NonNewt,v_local_NonNewt,w_local_NonNewt
  real(8), dimension(:),allocatable :: p_local_NonNewt,pressure_corrotational
  ! ------------ END: polymer induced problem ------------
  ! ------------ START: PIST volume integrals ------------
  real(8), dimension(:),allocatable :: B_Tor_Vol_11,B_Tor_Vol_12,B_Tor_Vol_13
  real(8), dimension(:),allocatable :: B_Tor_Vol_21,B_Tor_Vol_22,B_Tor_Vol_23
  real(8), dimension(:),allocatable :: B_Tor_Vol_31,B_Tor_Vol_32,B_Tor_Vol_33
  real(8), dimension(:),allocatable :: Pist_intVol_X,Pist_intVol_Y,Pist_intVol_Z
  real(8), dimension(:),allocatable :: Total_intVol_X,Total_intVol_Y,Total_intVol_Z

  real(8), dimension(:),allocatable :: GradB_111,GradB_121,GradB_131
  real(8), dimension(:),allocatable :: GradB_211,GradB_221,GradB_231
  real(8), dimension(:),allocatable :: GradB_311,GradB_321,GradB_331
  real(8), dimension(:),allocatable :: GradB_112,GradB_122,GradB_132
  real(8), dimension(:),allocatable :: GradB_212,GradB_222,GradB_232
  real(8), dimension(:),allocatable :: GradB_312,GradB_322,GradB_332
  real(8), dimension(:),allocatable :: GradB_113,GradB_123,GradB_133
  real(8), dimension(:),allocatable :: GradB_213,GradB_223,GradB_233
  real(8), dimension(:),allocatable :: GradB_313,GradB_323,GradB_333

  ! ------------ END: PIST volume integrals ------------
  ! ------------ START: polymer configuration and stress  ------------
  real(8) :: PsiPoly_1_OU,PsiPoly_2_OU,PsiPoly_3_OU,PsiPoly_4_OU,PsiPoly_5_OU,PsiPoly_6_OU,&
             PsiPoly_1_OU_nm1,PsiPoly_2_OU_nm1,PsiPoly_3_OU_nm1,PsiPoly_4_OU_nm1,PsiPoly_5_OU_nm1,PsiPoly_6_OU_nm1,&
             PsiPoly_1_OU_Space,PsiPoly_2_OU_Space,PsiPoly_3_OU_Space,&
             PsiPoly_4_OU_Space,PsiPoly_5_OU_Space,PsiPoly_6_OU_Space,&
             PsiPoly_1_OU_Space_nm1,PsiPoly_2_OU_Space_nm1,PsiPoly_3_OU_Space_nm1,&
             PsiPoly_4_OU_Space_nm1,PsiPoly_5_OU_Space_nm1,PsiPoly_6_OU_Space_nm1
  real(8), dimension(:),allocatable :: Poly_1_local,Poly_2_local,Poly_3_local
  real(8), dimension(:),allocatable :: Poly_4_local,Poly_5_local,Poly_6_local
  real(8), dimension(:),allocatable :: Poly_1_local_nm1,Poly_2_local_nm1,Poly_3_local_nm1
  real(8), dimension(:),allocatable :: Poly_4_local_nm1,Poly_5_local_nm1,Poly_6_local_nm1
  real(8), dimension(:),allocatable :: c_Poly_1_lin_local,c_Poly_2_lin_local,c_Poly_3_lin_local
  real(8), dimension(:),allocatable :: c_Poly_4_lin_local,c_Poly_5_lin_local,c_Poly_6_lin_local
  real(8), dimension(:),allocatable :: DivElastULocal , DivElastVLocal , DivElastWLocal
  real(8), dimension(:),allocatable :: ffeneP_local,onebyffenepStar
  real(8),dimension(:),allocatable :: ElastStress11,ElastStress22,ElastStress33
  real(8),dimension(:),allocatable :: ElastStress12,ElastStress13,ElastStress23,Polystretchdiff
  real(8),dimension(:),allocatable :: ElastStressTrace
  real(8),dimension(:),allocatable :: Linear_ElastStress11,Linear_ElastStress22,Linear_ElastStress33
  real(8),dimension(:),allocatable :: Linear_ElastStress12,Linear_ElastStress13,Linear_ElastStress23
  real(8) :: ElastStress11_U0,ElastStress22_U0,ElastStress33_U0,&
  ElastStress12_U0,ElastStress13_U0,ElastStress23_U0
  real(8) :: ElastStress11_U0_Space,ElastStress22_U0_Space,ElastStress33_U0_Space,&
  ElastStress12_U0_Space,ElastStress13_U0_Space,ElastStress23_U0_Space
  ! real(8),dimension(:),allocatable :: ElastStress11_first,ElastStress22_first,ElastStress33_first
  ! real(8),dimension(:),allocatable :: ElastStress12_first,ElastStress13_first,ElastStress23_first
  ! real(8), dimension(:),allocatable :: Poly_1_local_first,Poly_2_local_first,Poly_3_local_first
  ! real(8), dimension(:),allocatable :: Poly_4_local_first,Poly_5_local_first,Poly_6_local_first
  ! real(8), dimension(:),allocatable :: Poly_1_local_first_nm1,Poly_2_local_first_nm1,Poly_3_local_first_nm1
  ! real(8), dimension(:),allocatable :: Poly_4_local_first_nm1,Poly_5_local_first_nm1,Poly_6_local_first_nm1
  ! real(8), dimension(:),allocatable :: Stretch_Relax_local_first_1,Stretch_Relax_local_first_2
  ! real(8), dimension(:),allocatable :: Stretch_Relax_local_first_3,Stretch_Relax_local_first_4
  ! real(8), dimension(:),allocatable :: Stretch_Relax_local_first_5,Stretch_Relax_local_first_6
  ! real(8), dimension(:),allocatable :: Stretch_Relax_local_first_1_nm1,Stretch_Relax_local_first_2_nm1
  ! real(8), dimension(:),allocatable :: Stretch_Relax_local_first_3_nm1,Stretch_Relax_local_first_4_nm1
  ! real(8), dimension(:),allocatable :: Stretch_Relax_local_first_5_nm1,Stretch_Relax_local_first_6_nm1
  ! ------------ END: polymer configuration and stress ------------
  ! ------------ START: Velocity gradients ------------
  real(8), dimension(:),allocatable :: dudx_local_Newt,dvdx_local_Newt,dwdx_local_Newt,&
                                       dudy_local_Newt,dvdy_local_Newt,dwdy_local_Newt,&
                                       dudz_local_Newt,dvdz_local_Newt,dwdz_local_Newt,&
                                       dudx_local_NonNewt,dvdx_local_NonNewt,dwdx_local_NonNewt,&
                                       dudy_local_NonNewt,dvdy_local_NonNewt,dwdy_local_NonNewt,&
                                       dudz_local_NonNewt,dvdz_local_NonNewt,dwdz_local_NonNewt

   real(8), dimension(:),allocatable :: &
                                       u_undist_local_elastic_grid,v_undist_local_elastic_grid,w_undist_local_elastic_grid,&
                                       dudx_pert_local_Newt,dvdx_pert_local_Newt,dwdx_pert_local_Newt,&
                                       dudy_pert_local_Newt,dvdy_pert_local_Newt,dwdy_pert_local_Newt,&
                                       dudz_pert_local_Newt,dvdz_pert_local_Newt,dwdz_pert_local_Newt,&
                                       dudx_pert_local_NonNewt,dvdx_pert_local_NonNewt,dwdx_pert_local_NonNewt,&
                                       dudy_pert_local_NonNewt,dvdy_pert_local_NonNewt,dwdy_pert_local_NonNewt,&
                                       dudz_pert_local_NonNewt,dvdz_pert_local_NonNewt,dwdz_pert_local_NonNewt

  real(8), dimension(:),allocatable :: uonp_local,vonp_local,wonp_local,&
                                       uonp_local_Newt,vonp_local_Newt,wonp_local_Newt,&
                                       uonp_local_NonNewt,vonp_local_NonNewt,wonp_local_NonNewt,&
                                       dudx_local,dvdx_local,dwdx_local,&
                                       dudy_local,dvdy_local,dwdy_local,&
                                       dudz_local,dvdz_local,dwdz_local,&
                                       dudx_local_VelGrid,dvdx_local_VelGrid,dwdx_local_VelGrid,&
                                       dudy_local_VelGrid,dvdy_local_VelGrid,dwdy_local_VelGrid,&
                                       dudz_local_VelGrid,dvdz_local_VelGrid,dwdz_local_VelGrid,&
                                       dudx_pert_local,dvdx_pert_local,dwdx_pert_local,&
                                       dudy_pert_local,dvdy_pert_local,dwdy_pert_local,&
                                       dudz_pert_local,dvdz_pert_local,dwdz_pert_local
  ! ------------ END: Velocity gradients ------------
  ! ------------ START: polymer convection, stretch and relaxation ------------
  !real(8), dimension(:), allocatable :: TraceDiff,localDe_local
  real(8) :: &
Stretch_and_Relax_1_OU_Space,Stretch_and_Relax_2_OU_Space,Stretch_and_Relax_3_OU_Space,&
Stretch_and_Relax_4_OU_Space,Stretch_and_Relax_5_OU_Space,Stretch_and_Relax_6_OU_Space,&
Stretch_and_Relax_1_OU_Space_nm1,Stretch_and_Relax_2_OU_Space_nm1,Stretch_and_Relax_3_OU_Space_nm1,&
Stretch_and_Relax_4_OU_Space_nm1,Stretch_and_Relax_5_OU_Space_nm1,Stretch_and_Relax_6_OU_Space_nm1,&
Stretch_and_Relax_1_OU,Stretch_and_Relax_2_OU,Stretch_and_Relax_3_OU,&
Stretch_and_Relax_4_OU,Stretch_and_Relax_5_OU,Stretch_and_Relax_6_OU,&
Stretch_and_Relax_1_OU_nm1,Stretch_and_Relax_2_OU_nm1,Stretch_and_Relax_3_OU_nm1,&
Stretch_and_Relax_4_OU_nm1,Stretch_and_Relax_5_OU_nm1,Stretch_and_Relax_6_OU_nm1

  real (8), dimension(:), allocatable :: Stretch_Relax_local_1,Stretch_Relax_local_2,Stretch_Relax_local_3
  real (8), dimension(:), allocatable :: Stretch_Relax_local_4,Stretch_Relax_local_5,Stretch_Relax_local_6
  real (8), dimension(:), allocatable :: Poly_1_Conv,Poly_2_Conv,Poly_3_Conv
  real (8), dimension(:), allocatable :: Poly_4_Conv,Poly_5_Conv,Poly_6_Conv

  real (8), dimension(:), allocatable :: Stretch_Relax_local_1_nm1,Stretch_Relax_local_2_nm1,Stretch_Relax_local_3_nm1
  real (8), dimension(:), allocatable :: Stretch_Relax_local_4_nm1,Stretch_Relax_local_5_nm1,Stretch_Relax_local_6_nm1
  real (8), dimension(:), allocatable :: Poly_1_Conv_nm1,Poly_2_Conv_nm1,Poly_3_Conv_nm1
  real (8), dimension(:), allocatable :: Poly_4_Conv_nm1,Poly_5_Conv_nm1,Poly_6_Conv_nm1

  real(8), dimension(:), allocatable :: Stretch_Relax_local_lin_1,Stretch_Relax_local_lin_2
  real(8), dimension(:), allocatable :: Stretch_Relax_local_lin_3,Stretch_Relax_local_lin_4
  real(8), dimension(:), allocatable :: Stretch_Relax_local_lin_5,Stretch_Relax_local_lin_6
  real(8), dimension(:), allocatable :: c_Poly_1_Conv,c_Poly_2_Conv,c_Poly_3_Conv
  real(8), dimension(:), allocatable :: c_Poly_4_Conv,c_Poly_5_Conv,c_Poly_6_Conv

  real(8), dimension(:), allocatable :: c_Poly_1_lin_local_nm1,c_Poly_2_lin_local_nm1,c_Poly_3_lin_local_nm1
  real(8), dimension(:), allocatable :: c_Poly_4_lin_local_nm1,c_Poly_5_lin_local_nm1,c_Poly_6_lin_local_nm1
  real(8), dimension(:), allocatable :: Stretch_Relax_local_lin_1_nm1,Stretch_Relax_local_lin_2_nm1
  real(8), dimension(:), allocatable :: Stretch_Relax_local_lin_3_nm1,Stretch_Relax_local_lin_4_nm1
  real(8), dimension(:), allocatable :: Stretch_Relax_local_lin_5_nm1,Stretch_Relax_local_lin_6_nm1
  real(8), dimension(:), allocatable :: c_Poly_1_Conv_nm1,c_Poly_2_Conv_nm1,c_Poly_3_Conv_nm1
  real(8), dimension(:), allocatable :: c_Poly_4_Conv_nm1,c_Poly_5_Conv_nm1,c_Poly_6_Conv_nm1
  ! ------------ END: polymer convection, stretch and relaxation ------------

  ! ------------ START: Related to k iterations ------------
  real(8), dimension(:),allocatable :: DivElastULocalkm1,DivElastVLocalkm1,DivElastWLocalkm1
  real(8), dimension(:), allocatable :: Local_Residual_ElasticStress
  real(8) :: Residual_ElasticStress
  ! ------------ END: polymer convection, stretch and relaxation ------------
  
  ! --------------------------START: Laplacian operators for concentration --------------------------
  ! integer :: L2Pres,L3Pres,L4Pres,L5Pres,L6Pres,L7Pres
  ! integer :: ElemLapCSRAlocalPres_X,ElemLapCSRAlocalPres_Y,ElemLapCSRAlocalPres_Z
  ! real(8), dimension(:),allocatable :: CSRLapALocPres_X,CSRLapALocPres_Y,CSRLapALocPres_Z
  ! integer, dimension(:),allocatable :: CSRLapJALocPres_X,CSRLapJALocPres_Y,CSRLapJALocPres_Z
  ! integer, dimension(:),allocatable :: CSRLapIALocPres_X,CSRLapIALocPres_Y,CSRLapIALocPres_Z
  ! --------------------------END: Laplacian operators for concentration --------------------------

  ! real(8), dimension(:),allocatable :: polyConcfield,Polyconc_Conv,polyConcfield_Inner,polyConcfield_Outer,polyConcfield_diff
  real(8) ::  Peclet_polymer_c 
  real(8), dimension(:),allocatable :: CSRLapALoc_conc,WeightLapLoc_conc
  real(8), dimension(:),allocatable :: poly_conc,poly_conc_Lapl,poly_conc_in,poly_conc_out
  real(8), dimension(:),allocatable :: poly_conc_pres,polyconc_vol_int,majorradout
  integer :: numpolycint
  integer, dimension(:),allocatable :: CSRLapJALoc_conc,CSRLapIALoc_conc
  integer, dimension(:),allocatable :: listrank_lap_conc

  integer :: ElemCSRPsiConv_conc_X,ElemCSRPsiConv_conc_Y,ElemCSRPsiConv_conc_Z
  real (8), dimension(:,:), allocatable :: dljdxPve_HOUC_conc,dljdxNve_HOUC_conc
  real (8), dimension(:,:), allocatable :: dljdyPve_HOUC_conc,dljdyNve_HOUC_conc
  real (8), dimension(:,:), allocatable :: dljdzPve_HOUC_conc,dljdzNve_HOUC_conc
  integer , dimension(:,:), allocatable :: add_dljdxPve_HOUC_conc,add_dljdxNve_HOUC_conc  
  integer , dimension(:,:), allocatable :: AddressElasConvdljdyPve_HOUC_conc,AddressElasConvdljdyNve_HOUC_conc
  integer , dimension(:,:), allocatable :: add_dljdzPve_HOUC_conc,add_dljdzNve_HOUC_conc

  real (8), dimension(:), allocatable :: CSRPsiConvA_conc_X,CSRPsiConvA_conc_Y,CSRPsiConvA_conc_Z
  integer , dimension(:), allocatable :: CSRPsiConvJA_conc_X,CSRPsiConvIA_conc_X
  integer , dimension(:), allocatable :: CSRPsiConvJA_conc_Y,CSRPsiConvIA_conc_Y
  integer , dimension(:), allocatable :: CSRPsiConvJA_conc_Z,CSRPsiConvIA_conc_Z
  integer :: Block2ElemconcConv,Block3ElemconcConv,Block4ElemconcConv,Block5ElemconcConv

end module module_MPI

module module_rheology
  implicit none
  real(8) :: Elastic_Stresslet_11,Elastic_Stresslet_22,Elastic_Stresslet_33
  real(8) :: Elastic_Stresslet_12,Elastic_Stresslet_13,Elastic_Stresslet_23
  real(8) :: Stresslet_Rotation_Flow1_23,Stresslet_Strain_Flow1_33
  real(8) :: Stresslet_Strain_Flow2_11,Stresslet_Strain_Flow4_13
  real(8) :: Stresslet_11_Newt,Stresslet_22_Newt,Stresslet_33_Newt
  real(8) :: Stresslet_12_Newt,Stresslet_13_Newt,Stresslet_23_Newt

  real(8) :: Visc_Stresslet_11_NonNewt,Visc_Stresslet_22_NonNewt,Visc_Stresslet_33_NonNewt
  real(8) :: Visc_Stresslet_12_NonNewt,Visc_Stresslet_13_NonNewt,Visc_Stresslet_23_NonNewt
  real(8) :: Pres_Stresslet_11_NonNewt,Pres_Stresslet_22_NonNewt,Pres_Stresslet_33_NonNewt
  real(8) :: Pres_Stresslet_12_NonNewt,Pres_Stresslet_13_NonNewt,Pres_Stresslet_23_NonNewt
  real(8) :: ElastStress11_U0_Stresslet,ElastStress22_U0_Stresslet,ElastStress33_U0_Stresslet
  real(8) :: ElastStress12_U0_Stresslet,ElastStress13_U0_Stresslet,ElastStress23_U0_Stresslet

  real(8) :: PIPSDeviat_Fluid_Only_StreamlineThresh,PIPSDeviat_Fluid_Only_StreamlineThresh_2
  real(8) :: PIPSDeviat_Fluid2_Only_StreamlineThresh_1,PIPSDeviat_Fluid2_Only_StreamlineThresh_2
  real(8) :: PIPSDeviat_Fluid2_Only_StreamlineThresh_3,PIPSDeviat_Fluid2_Only_StreamlineThresh_4
  real(8) :: PIPSDeviat_Fluid2_Only_StreamlineThresh_5,PIPSDeviat_Fluid2_Only_StreamlineThresh_6
  real(8) :: PIPSDeviat_Fluid2_Only_StreamlineThresh_7

  real(8) :: PIPSDeviat_Fluid_noThresh,PIPSDeviat_Fluid_noThresh_2
  real(8) :: PIPSDeviat_Fluid2_noThresh,PIPSDeviat_Fluid2_noThresh_2

  real(8) :: PIPSDeviat_Fluid_StreamlineThresh,PIPSDeviat_Fluid_StreamlineThresh_b,&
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
  PIPSDeviat_regions_7b,PIPSDeviat_Fluid_near_7b,PIPSDeviat_Fluid_mid_7b,PIPSDeviat_Fluid_far_7b

  real(8) :: PIPSDeviat_Partl,PIPSDeviat_Partl2

  real(8) :: PIPS11_Fluid_near_1,PIPS11_Fluid_mid_1,PIPS11_Fluid_far_1,&
  PIPS11_Fluid_near_2,PIPS11_Fluid_mid_2,PIPS11_Fluid_far_2,&
  PIPS11_Fluid_near_3,PIPS11_Fluid_mid_3,PIPS11_Fluid_far_3,&
  PIPS11_Fluid_near_4,PIPS11_Fluid_mid_4,PIPS11_Fluid_far_4,&
  PIPS11_Fluid_near_5,PIPS11_Fluid_mid_5,PIPS11_Fluid_far_5,&
  PIPS11_Fluid_near_6,PIPS11_Fluid_mid_6,PIPS11_Fluid_far_6,&
  PIPS11_Fluid_near_7,PIPS11_Fluid_mid_7,PIPS11_Fluid_far_7,PIPS11_Partl

  real(8) :: PIPS22_Fluid_near_1,PIPS22_Fluid_mid_1,PIPS22_Fluid_far_1,&
  PIPS22_Fluid_near_2,PIPS22_Fluid_mid_2,PIPS22_Fluid_far_2,&
  PIPS22_Fluid_near_3,PIPS22_Fluid_mid_3,PIPS22_Fluid_far_3,&
  PIPS22_Fluid_near_4,PIPS22_Fluid_mid_4,PIPS22_Fluid_far_4,&
  PIPS22_Fluid_near_5,PIPS22_Fluid_mid_5,PIPS22_Fluid_far_5,&
  PIPS22_Fluid_near_6,PIPS22_Fluid_mid_6,PIPS22_Fluid_far_6,&
  PIPS22_Fluid_near_7,PIPS22_Fluid_mid_7,PIPS22_Fluid_far_7,PIPS22_Partl

  real(8) :: PIPS33_Fluid_near_1,PIPS33_Fluid_mid_1,PIPS33_Fluid_far_1,&
  PIPS33_Fluid_near_2,PIPS33_Fluid_mid_2,PIPS33_Fluid_far_2,&
  PIPS33_Fluid_near_3,PIPS33_Fluid_mid_3,PIPS33_Fluid_far_3,&
  PIPS33_Fluid_near_4,PIPS33_Fluid_mid_4,PIPS33_Fluid_far_4,&
  PIPS33_Fluid_near_5,PIPS33_Fluid_mid_5,PIPS33_Fluid_far_5,&
  PIPS33_Fluid_near_6,PIPS33_Fluid_mid_6,PIPS33_Fluid_far_6,&
  PIPS33_Fluid_near_7,PIPS33_Fluid_mid_7,PIPS33_Fluid_far_7,PIPS33_Partl

  real(8) :: PIPS12_Fluid_near_1,PIPS12_Fluid_mid_1,PIPS12_Fluid_far_1,&
  PIPS12_Fluid_near_2,PIPS12_Fluid_mid_2,PIPS12_Fluid_far_2,&
  PIPS12_Fluid_near_3,PIPS12_Fluid_mid_3,PIPS12_Fluid_far_3,&
  PIPS12_Fluid_near_4,PIPS12_Fluid_mid_4,PIPS12_Fluid_far_4,&
  PIPS12_Fluid_near_5,PIPS12_Fluid_mid_5,PIPS12_Fluid_far_5,&
  PIPS12_Fluid_near_6,PIPS12_Fluid_mid_6,PIPS12_Fluid_far_6,&
  PIPS12_Fluid_near_7,PIPS12_Fluid_mid_7,PIPS12_Fluid_far_7,PIPS12_Partl

  real(8) :: PIPS13_Fluid_near_1,PIPS13_Fluid_mid_1,PIPS13_Fluid_far_1,&
  PIPS13_Fluid_near_2,PIPS13_Fluid_mid_2,PIPS13_Fluid_far_2,&
  PIPS13_Fluid_near_3,PIPS13_Fluid_mid_3,PIPS13_Fluid_far_3,&
  PIPS13_Fluid_near_4,PIPS13_Fluid_mid_4,PIPS13_Fluid_far_4,&
  PIPS13_Fluid_near_5,PIPS13_Fluid_mid_5,PIPS13_Fluid_far_5,&
  PIPS13_Fluid_near_6,PIPS13_Fluid_mid_6,PIPS13_Fluid_far_6,&
  PIPS13_Fluid_near_7,PIPS13_Fluid_mid_7,PIPS13_Fluid_far_7,PIPS13_Partl

  real(8) :: PIPS23_Fluid_near_1,PIPS23_Fluid_mid_1,PIPS23_Fluid_far_1,&
  PIPS23_Fluid_near_2,PIPS23_Fluid_mid_2,PIPS23_Fluid_far_2,&
  PIPS23_Fluid_near_3,PIPS23_Fluid_mid_3,PIPS23_Fluid_far_3,&
  PIPS23_Fluid_near_4,PIPS23_Fluid_mid_4,PIPS23_Fluid_far_4,&
  PIPS23_Fluid_near_5,PIPS23_Fluid_mid_5,PIPS23_Fluid_far_5,&
  PIPS23_Fluid_near_6,PIPS23_Fluid_mid_6,PIPS23_Fluid_far_6,&
  PIPS23_Fluid_near_7,PIPS23_Fluid_mid_7,PIPS23_Fluid_far_7,PIPS23_Partl

  real(8) :: PIPS11_Fluid_2_near_1,PIPS11_Fluid_2_mid_1,PIPS11_Fluid_2_far_1,&
  PIPS11_Fluid_2_near_2,PIPS11_Fluid_2_mid_2,PIPS11_Fluid_2_far_2,&
  PIPS11_Fluid_2_near_3,PIPS11_Fluid_2_mid_3,PIPS11_Fluid_2_far_3,&
  PIPS11_Fluid_2_near_4,PIPS11_Fluid_2_mid_4,PIPS11_Fluid_2_far_4,&
  PIPS11_Fluid_2_near_5,PIPS11_Fluid_2_mid_5,PIPS11_Fluid_2_far_5,&
  PIPS11_Fluid_2_near_6,PIPS11_Fluid_2_mid_6,PIPS11_Fluid_2_far_6,&
  PIPS11_Fluid_2_near_7,PIPS11_Fluid_2_mid_7,PIPS11_Fluid_2_far_7,PIPS11_Partl_2

  real(8) :: PIPS22_Fluid_2_near_1,PIPS22_Fluid_2_mid_1,PIPS22_Fluid_2_far_1,&
  PIPS22_Fluid_2_near_2,PIPS22_Fluid_2_mid_2,PIPS22_Fluid_2_far_2,&
  PIPS22_Fluid_2_near_3,PIPS22_Fluid_2_mid_3,PIPS22_Fluid_2_far_3,&
  PIPS22_Fluid_2_near_4,PIPS22_Fluid_2_mid_4,PIPS22_Fluid_2_far_4,&
  PIPS22_Fluid_2_near_5,PIPS22_Fluid_2_mid_5,PIPS22_Fluid_2_far_5,&
  PIPS22_Fluid_2_near_6,PIPS22_Fluid_2_mid_6,PIPS22_Fluid_2_far_6,&
  PIPS22_Fluid_2_near_7,PIPS22_Fluid_2_mid_7,PIPS22_Fluid_2_far_7,PIPS22_Partl_2

  real(8) :: PIPS33_Fluid_2_near_1,PIPS33_Fluid_2_mid_1,PIPS33_Fluid_2_far_1,&
  PIPS33_Fluid_2_near_2,PIPS33_Fluid_2_mid_2,PIPS33_Fluid_2_far_2,&
  PIPS33_Fluid_2_near_3,PIPS33_Fluid_2_mid_3,PIPS33_Fluid_2_far_3,&
  PIPS33_Fluid_2_near_4,PIPS33_Fluid_2_mid_4,PIPS33_Fluid_2_far_4,&
  PIPS33_Fluid_2_near_5,PIPS33_Fluid_2_mid_5,PIPS33_Fluid_2_far_5,&
  PIPS33_Fluid_2_near_6,PIPS33_Fluid_2_mid_6,PIPS33_Fluid_2_far_6,&
  PIPS33_Fluid_2_near_7,PIPS33_Fluid_2_mid_7,PIPS33_Fluid_2_far_7,PIPS33_Partl_2

  real(8) :: PIPS12_Fluid_2_near_1,PIPS12_Fluid_2_mid_1,PIPS12_Fluid_2_far_1,&
  PIPS12_Fluid_2_near_2,PIPS12_Fluid_2_mid_2,PIPS12_Fluid_2_far_2,&
  PIPS12_Fluid_2_near_3,PIPS12_Fluid_2_mid_3,PIPS12_Fluid_2_far_3,&
  PIPS12_Fluid_2_near_4,PIPS12_Fluid_2_mid_4,PIPS12_Fluid_2_far_4,&
  PIPS12_Fluid_2_near_5,PIPS12_Fluid_2_mid_5,PIPS12_Fluid_2_far_5,&
  PIPS12_Fluid_2_near_6,PIPS12_Fluid_2_mid_6,PIPS12_Fluid_2_far_6,&
  PIPS12_Fluid_2_near_7,PIPS12_Fluid_2_mid_7,PIPS12_Fluid_2_far_7,PIPS12_Partl_2

  real(8) :: PIPS13_Fluid_2_near_1,PIPS13_Fluid_2_mid_1,PIPS13_Fluid_2_far_1,&
  PIPS13_Fluid_2_near_2,PIPS13_Fluid_2_mid_2,PIPS13_Fluid_2_far_2,&
  PIPS13_Fluid_2_near_3,PIPS13_Fluid_2_mid_3,PIPS13_Fluid_2_far_3,&
  PIPS13_Fluid_2_near_4,PIPS13_Fluid_2_mid_4,PIPS13_Fluid_2_far_4,&
  PIPS13_Fluid_2_near_5,PIPS13_Fluid_2_mid_5,PIPS13_Fluid_2_far_5,&
  PIPS13_Fluid_2_near_6,PIPS13_Fluid_2_mid_6,PIPS13_Fluid_2_far_6,&
  PIPS13_Fluid_2_near_7,PIPS13_Fluid_2_mid_7,PIPS13_Fluid_2_far_7,PIPS13_Partl_2

  real(8) :: PIPS23_Fluid_2_near_1,PIPS23_Fluid_2_mid_1,PIPS23_Fluid_2_far_1,&
  PIPS23_Fluid_2_near_2,PIPS23_Fluid_2_mid_2,PIPS23_Fluid_2_far_2,&
  PIPS23_Fluid_2_near_3,PIPS23_Fluid_2_mid_3,PIPS23_Fluid_2_far_3,&
  PIPS23_Fluid_2_near_4,PIPS23_Fluid_2_mid_4,PIPS23_Fluid_2_far_4,&
  PIPS23_Fluid_2_near_5,PIPS23_Fluid_2_mid_5,PIPS23_Fluid_2_far_5,&
  PIPS23_Fluid_2_near_6,PIPS23_Fluid_2_mid_6,PIPS23_Fluid_2_far_6,&
  PIPS23_Fluid_2_near_7,PIPS23_Fluid_2_mid_7,PIPS23_Fluid_2_far_7,PIPS23_Partl_2


end module module_rheology
