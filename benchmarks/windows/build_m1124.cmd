@echo off
rem Fork at main 70e397a for the timing of 24 November 2026: OpenMP, Release, default options.
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
set R=C:\temp\swan-speed-1117\m1124
cmake -S %R%\src -B %R%\build-omp -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF > %R%\cfg-omp.log 2>&1
cmake --build %R%\build-omp -j 6 --target swan.exe > %R%\build-omp.log 2>&1
echo openmp exit %ERRORLEVEL%
