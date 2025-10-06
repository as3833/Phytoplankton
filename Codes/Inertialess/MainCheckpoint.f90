Program Main
  use module_grid
  use module_MPI
  use module_rheology
  implicit none
  include 'mpif.h'
  integer :: kkk
  call MPI_INIT(mpierr)
  call InitialSetupandOperators ! Initial Setup
  call SetupFor_Momentum
  call TranlationResistivityMatrix ! Get the resistivity matrix for the translation problem
  call RotationResistivityMatrix   ! Get the resistivity matrix for the rotation problem
  call NewtonianStressletBasis

  if (irank.eq.0) then
    print*, '=================== Current Time:',time,'Time Step : ', itimestep,' delta t',deltat,'==================='
    print*,'Current quaternions:',quaternion1,quaternion2,quaternion3,quaternion4!,deltat
    print*, '=================== ORIENTATION : ', RotMat31,RotMat32,RotMat33,'======================================='
    print*,'========================================================================================================='
  endif

  call SolveResistivityAnalytical ! Solve Resistivity problem to determine forces/ torques and particle motion
  call Output_Kinetics ! Output forces and velocities of particle
  call CheckRestart ! Check if restarted and read files if necessary, otherwise initialize time

  call AnalyticalVelGrid(u_local_Newt,v_local_Newt,w_local_Newt)

  call writeVelGonVel
  do kkk=0,NPROC-1            
    if (IRANK.eq.kkk) then 
      call OutputDat_conc(itimestep,'polyconc',len('polyconc'),poly_conc,&
          u_local_Newt+u_local_NonNewt,v_local_Newt+v_local_NonNewt,w_local_Newt+w_local_NonNewt)
    endif
  call MPI_Barrier(MPI_COMM_WORLD,mpierr)  
  enddo 

  MainTimeLoop:do while(itimestep < MaxStep .and. time < EndTime)
    call outputOrientationAngularVel(itimestep,out_path) ! Output Orientation
    itimestep=itimestep+1 ! Update iteration number
    call MPI_Barrier(MPI_COMM_WORLD,mpierr)
    if (slowlystart.eq.1.or.adaptivetimestep.eq.1) call AdjustTimeStep ! Adjust time step if necessary
    time=time+deltat
    call RotateParticle ! Rotate particle using Quaternion equations
    if (irank.eq.0) then
      print*, '=================== Current Time:',time,'Time Step : ', itimestep,' delta t',deltat,'==================='
      print*,'Current quaternions:',quaternion1,quaternion2,quaternion3,quaternion4!,deltat
      print*, '=================== ORIENTATION : ', RotMat31,RotMat32,RotMat33,'======================================='
      print*,'========================================================================================================='
    endif
    if (viscsolve.eq.1) then
    call CopyPrevTimeElasticity ! Copy previous fields for polymer evolution
    if (itimestep.lt.2 .or. Peclet_polymer_c .gt. 1e-2) call ConcEvolution 
    ! If Peclet is small, convection and time change is switched off so we don't need to calculate it again
    
    call Calcconcintegral(poly_conc_pres,polyconc_vol_int)
    call outputPolyConcIntegral(itimestep,out_path) ! Output Orientation
    KIterations: do kiteration=1,kiterationMax
    call NewtonianFieldsforPolymer
    call VelGradandElastConvectionOperator
    call EvolvePolymerConfiguration ! Time march log conformal polymer constitutive equations
    call ElasticStressesandGradientsIndivLocalDirectGrad ! Evaluate gradients of polymer stresses
    call StokesSolverMPI(DivElastULocal,DivElastVLocal,DivElastWLocal,&
            u_local_NonNewt,v_local_NonNewt,w_local_NonNewt,p_local_NonNewt,&
            tolDAGMGElastic,tolGMRES*tolDAGMGElastic/tolDAGMG)! Solve Polymer induced momentum problem
    call SolveResistivityAnalytical ! Solve Resistivity problem to determine particle motion
    enddo KIterations
    else
      call SolveResistivityAnalytical ! Solve Resistivity problem to determine particle motion
    endif
    call Output_Kinetics ! Output torques and rotation rates
    if (rheology.eq.1) call CalculateandPrintRheology ! Output rheology related parameters
    if (outputvtsfile.eq.1.and.mod(itimestep,outputVTSfrequency).eq.0) then
      call OutputVTSRotate(out_path_ParaView) ! Output files to view in paraview
      call writeVelGonVel
      do kkk=0,NPROC-1            
        if (IRANK.eq.kkk) then 
          call OutputDat_conc(itimestep,'polyconc',len('polyconc'),poly_conc,&
          u_local_Newt+u_local_NonNewt,v_local_Newt+v_local_NonNewt,w_local_Newt+w_local_NonNewt)
        endif
        call MPI_Barrier(MPI_COMM_WORLD,mpierr)  
      enddo   

      counterVTSOUT=counterVTSOUT+1
    endif
    call WriteCheckpointFiles ! Check if checkpoint files need to be written and write them
  END DO MainTimeLoop
  call MPI_FINALIZE(mpierr)
end program Main
