### gfortran
# F90 = gfortran -O2 -Wall
F90 = mpif90 -Wall -O2
### Intel fortran ("-heap-arrays" option is useful, but use 'ulimit -s unlimited' for OpenMP)
# F90 = ifx -ipo -heap-arrays
# F90 = mpiifx -debug all -heap-arrays
# F90 = mpiifx -g
# F90 = mpiifx -ipo -heap-arrays
# F90 = mpiifx -ipo -qopenmp
### AMD AOCC fortran
# F90 = flang -O2
### CfCA/XD, KDK-A system
# F90 = ftn -hnoomp   # OpenMP OFF (Cray compiler)
# F90 = ftn -homp     # OpenMP ON  (Cray compiler)
# F90 = ftn -ipo          # OpenMP OFF (Intel compiler)
# F90 = ftn -ipo -qopenmp # OpenMP ON  (Intel compiler)
### Nagoya U/FX100
# F90 = mpifrtpx

OBJ   = set_dt.o u2v.o bc.o fileio.o rk.o \
	flux_solver.o limiter.o flux_resistive.o glm_ss2.o
OBJ_S = main.o model.o
OBJ_P = parallel.o mainp.o modelp.o mpibc.o mpiio.o

all: run runp

# serial version
run : $(OBJ) $(OBJ_S) param.h
	$(F90) -o a.out $(OBJ) $(OBJ_S)

# parallel version
runp : $(OBJ) $(OBJ_P) param.h
	$(F90) -o ap.out $(OBJ) $(OBJ_P)

%.o: %.f90 param.h
	$(F90) $(FFLAGS) -c $<

mainp.o modelp.o mpibc.o mpiio.o: parallel.o


# clean
clean :
	rm -f *.out *.o *.mod data/*.dat data/*.dat.restart
	rm -rf __pycache__/
