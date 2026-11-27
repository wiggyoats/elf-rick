# Environment for building the Fortran reference (sourced by build_reference.sh)
export R=/home/christopher-bennett/game-opt/lfric-kokkos/reference
export PATH=$R/venv/bin:$PATH
export FC=gfortran
export LDMPI=mpif90
export FPP="cpp -traditional-cpp"
export CXX=g++
MPI_INC="$(mpif90 --showme:compile)"
export FFLAGS="$MPI_INC -I$R/src/xios/inc -I$R/install/yaxt/include -I/usr/include"
export LDFLAGS="-L$R/src/xios/lib -L$R/install/yaxt/lib -L/usr/lib/x86_64-linux-gnu/hdf5/serial"
export LD_LIBRARY_PATH=$R/install/yaxt/lib:$LD_LIBRARY_PATH
