### NVIDIA HPC SDK
# F90 = nvfortran -cuda -O2 -cudalib=nvshmem
# F90 = mpif90 -cuda -O2 -cudalib=nvshmem
F90 = mpif90 -cuda -O2 -mcmodel=medium -cudalib=nvshmem
### CfCA/GPU node
# F90 = mpif90 -cuda -O2 -mcmodel=medium -gpu=cc80 -tp=zen2 -cudalib=nvshmem
# F90 = mpif90 -cuda -O2 -mcmodel=medium -gpu=cc120 -tp=zen2 -cudalib=nvshmem # RTX 6000 Blackwell


OBJ   = fileio.o u2v.o bc.o rk.o flux_solver.o limiter.o glm_ss2.o \
	fastest_speed.o flux_resistive.o
OBJ_S = main.o model.o
OBJ_P = parallel.o mainp.o modelp.o mpiio.o mpibc.o

all : run runp

# serial version
run : $(OBJ) $(OBJ_S) param.h
	$(F90) -o a.out $(OBJ) $(OBJ_S)

model.o: model.f90 param.h
	$(F90) $(FFLAGS) -c $<

set_eta.o: set_eta.f90 param.h
	$(F90) $(FFLAGS) -c $<

fileio.o: fileio.f90 param.h
	$(F90) $(FFLAGS) -c $<

# parallel version
runp : $(OBJ) $(OBJ_P) param.h
	$(F90) -o ap.out $(OBJ) $(OBJ_P)

modelp.o: modelp.f90 param.h
	$(F90) $(FFLAGS) -c $<

mpiio.o: mpiio.f90 param.h
	$(F90) $(FFLAGS) -c $<

%.o: %.cuf param.h
	$(F90) $(FFLAGS) -c $<

mainp.o modelp.o mpibc.o mpiio.o: parallel.o


# clean
clean :
	rm -f *.out *.o *.mod data/*.dat
	rm -rf __pycache__/
