@echo off
rem Builds for the full round of 21 November 2026 (full_round_2026_11_21.ps1)
rem that the earlier series did not have: the fork with MPI, and upstream
rem 43e9bbb as it builds itself (-O) and with MPI.
rem The fork lies in p3\src (source of eac0131) and c4\src (source of
rem 51fa9a9). Its serial and OpenMP builds, build-ser and build-omp, are made
rem with the two cmake lines below without -DMPI=ON and with -DOPENMP=ON.
rem Upstream lies in C:\temp\swanuvgl (serial and OpenMP) and, with
rem "perl ../switch.pl -dos -cvis -mpi *.ftn *.ftn90" run in its src
rem directory, in C:\temp\swanuvglmpi: upstream's own CMake does not apply
rem the MPI switch. Its builds at -O3 without MPI, build_O3_ser and
rem build_O3_omp, are those of 17 November: -DCMAKE_Fortran_FLAGS_NONE=-O3,
rem and for OpenMP "-O3 -fno-ivopts -fno-ipa-cp-clone".
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
set R=C:\temp\swan-speed-1117
set U=C:\temp\swanuvgl
set M=C:\temp\swanuvglmpi
cmake -S %R%\p3\src -B %R%\p3\build-mpi -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DMPI=ON -DBUILD_TESTING=OFF > %R%\p3\cfg-mpi.log 2>&1
cmake --build %R%\p3\build-mpi -j 8 --target swan.exe > %R%\p3\build-mpi.log 2>&1
echo fork mpi exit %ERRORLEVEL%
cmake -S %R%\c4\src -B %R%\c4\build-mpi -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DMPI=ON -DBUILD_TESTING=OFF > %R%\c4\cfg-mpi.log 2>&1
cmake --build %R%\c4\build-mpi -j 8 --target swan.exe > %R%\c4\build-mpi.log 2>&1
echo fork 51fa9a9 mpi exit %ERRORLEVEL%
cmake -S %U% -B %U%\build_default_ser -G Ninja -DCMAKE_Fortran_COMPILER=%FC% > %U%\cfg-default-ser.log 2>&1
cmake --build %U%\build_default_ser -j 8 > %U%\build-default-ser.log 2>&1
echo upstream default serial exit %ERRORLEVEL%
cmake -S %U% -B %U%\build_default_omp -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DOPENMP=ON -DCMAKE_Fortran_FLAGS_NONE=-fno-ivopts > %U%\cfg-default-omp.log 2>&1
cmake --build %U%\build_default_omp -j 8 > %U%\build-default-omp.log 2>&1
echo upstream default openmp exit %ERRORLEVEL%
cmake -S %M% -B %M%\build_mpi_default -G Ninja -DCMAKE_Fortran_COMPILER=C:/msys64/ucrt64/bin/mpif90.exe -DMPI=ON > %M%\cfg-mpi-default.log 2>&1
cmake --build %M%\build_mpi_default -j 8 > %M%\build-mpi-default.log 2>&1
echo upstream mpi default exit %ERRORLEVEL%
cmake -S %M% -B %M%\build_mpi_o3 -G Ninja -DCMAKE_Fortran_COMPILER=C:/msys64/ucrt64/bin/mpif90.exe -DMPI=ON -DCMAKE_Fortran_FLAGS_NONE=-O3 > %M%\cfg-mpi-o3.log 2>&1
cmake --build %M%\build_mpi_o3 -j 8 > %M%\build-mpi-o3.log 2>&1
echo upstream mpi O3 exit %ERRORLEVEL%
