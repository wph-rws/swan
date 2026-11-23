@echo off
rem Builds of main at d596a10 (source in m1123\src) for the round of
rem 23 November 2026: serial, OpenMP and MPI, Release, default options.
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
set R=C:\temp\swan-speed-1117\m1123
cmake -S %R%\src -B %R%\build-ser -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF > %R%\cfg-ser.log 2>&1
cmake --build %R%\build-ser -j 8 --target swan.exe > %R%\build-ser.log 2>&1
echo serial exit %ERRORLEVEL%
cmake -S %R%\src -B %R%\build-omp -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF > %R%\cfg-omp.log 2>&1
cmake --build %R%\build-omp -j 8 --target swan.exe > %R%\build-omp.log 2>&1
echo openmp exit %ERRORLEVEL%
cmake -S %R%\src -B %R%\build-mpi -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DMPI=ON -DBUILD_TESTING=OFF > %R%\cfg-mpi.log 2>&1
cmake --build %R%\build-mpi -j 8 --target swan.exe > %R%\build-mpi.log 2>&1
echo mpi exit %ERRORLEVEL%
