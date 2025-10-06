#----------------------------------------------------------------------------------------------------------------------------------------------
#----------------------------------------------------------------------------------------------------------------------------------------------

objects	= Modules.o Forces.o Rotations.o EigSysAlgs.o FENEPRHS.o Initial.o LagrangeCart.o Grid.o AnalyticalNewtonianFields.o Output.o LinearSolvers.o dagmg_mpi.o SetupEquations.o VTS.o MainCheckpoint.o

f90comp = mpif90#gfortran

BLASLAPACK=-L/usr/lib -llapack -lblas
MUMPSlib = -L/home/fs01/as3833/MUMPS_5.3.5/lib -ldmumps -L/home/fs01/as3833/MUMPS_5.3.5/lib -lmumps_common -L/home/fs01/as3833/MUMPS_5.3.5/PORD/lib -lpord 
MUMPSDIR = /home/fs01/as3833/MUMPS_5.3.5/include
MUMPSDIR2 = /home/fs01/as3833/MUMPS_5.3.5/src
SCALAP  = -L/home/fs01/as3833/scalapack-2.1.0 -lscalapack
#
switch = -g3 -Ofast -O3 #-fimplicit-none -mcmodel=medium -O3
 
#switch = -g -fcheck=bounds 
#switch = -g3 -fcheck=all -Wall -fimplicit-none -mcmodel=medium -O3 -ftest-forall-temp

LIBS =  -I. -I$(MUMPSDIR) -I$(MUMPSDIR2) $(MUMPSlib) $(SCALAP) $(BLASLAPACK) #-fopenmp

#----------------------------------------------------------------------------------------------------------------------------------------------
#----------------------------------------------------------------------------------------------------------------------------------------------
#----------------------------------------------------------------------------------------------------------------------------------------------
# Makefile
SphPartProg: $(objects)
	$(f90comp) -o SphPartProg $(switch) $(objects) $(LIBS)

module_grid.mod: Modules.o Modules.f90
	$(f90comp) -c $(switch) Modules.f90 $(LIBS)

module_rheology.mod: Modules.o Modules.f90
	$(f90comp) -c $(switch) Modules.f90 $(LIBS)

module_MPI.mod: Modules.o Modules.f90
	$(f90comp) -c $(switch) Modules.f90 $(LIBS)

Modules.o: Modules.f90 
	$(f90comp) -c $(switch) Modules.f90 $(LIBS)

Forces.o: module_grid.mod module_MPI.mod module_rheology.mod Forces.f90
	$(f90comp) -c $(switch) Forces.f90 $(LIBS)

Rotations.o: module_grid.mod module_MPI.mod Rotations.f90
	$(f90comp) -c $(switch) Rotations.f90 $(LIBS)

EigSysAlgs.o: EigSysAlgs.f
	$(f90comp) -c $(switch) EigSysAlgs.f $(LIBS)

AnalyticalNewtonianFields.o: module_grid.mod module_MPI.mod 
	$(f90comp) -c $(switch) AnalyticalNewtonianFields.f90 $(LIBS)

FENEPRHS.o: module_grid.mod module_MPI.mod EigSysAlgs.o AnalyticalNewtonianFields.o FENEPRHS.f90
	$(f90comp) -c $(switch) FENEPRHS.f90 $(LIBS)

Initial.o: module_grid.mod module_MPI.mod Rotations.o Initial.f90
	$(f90comp) -c $(switch) Initial.f90 $(LIBS)

LagrangeCart.o: LagrangeCart.f90
	$(f90comp) -c $(switch) LagrangeCart.f90 $(LIBS)

Grid.o: module_grid.mod module_MPI.mod LagrangeCart.o AnalyticalNewtonianFields.o Grid.f90 
	$(f90comp) -c $(switch) Grid.f90 $(LIBS)

VTS.o: VTS.f90
	$(f90comp) -c $(switch) VTS.f90 $(LIBS)

Output.o: module_grid.mod module_MPI.mod module_rheology.mod VTS.o Output.f90
	$(f90comp) -c $(switch) Output.f90 $(LIBS)

LinearSolvers.o: module_grid.mod module_MPI.mod FENEPRHS.o LinearSolvers.f90
	$(f90comp) -c $(switch) LinearSolvers.f90 $(LIBS)

SetupEquations.o: module_grid.mod module_MPI.mod dagmg_mpi.o SetupEquations.f90
	$(f90comp) -c $(switch) SetupEquations.f90 $(LIBS)

dagmg_mpi.o: dagmg_mpi.f90
	$(f90comp) -c $(switch) dagmg_mpi.f90 $(LIBS)

MainCheckpoint.o: module_grid.mod module_rheology.mod module_MPI.mod Initial.o Grid.o AnalyticalNewtonianFields.o Initial.o VTS.o Output.o LinearSolvers.o SetupEquations.o Rotations.o MainCheckpoint.f90
	$(f90comp) -c $(switch) MainCheckpoint.f90 $(LIBS)


clean:
	rm -f *.o *.mod SphPartProg
	rm -rf SphPartProg.dSYM
