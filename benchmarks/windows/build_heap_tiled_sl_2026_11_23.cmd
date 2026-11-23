@echo off
rem Build of main at d596a10 with the S&L scheme in the tiled wavefront, the work arrays of SWSIP once per thread and the product of SINTGRL as a loop
rem (m1123ts\src), round of 23 November 2026: OpenMP, Release, default options.
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set R=C:\temp\swan-speed-1117\m1123ts
cmake -S %R%\src -B %R%\build-omp -G Ninja -DCMAKE_Fortran_COMPILER=C:/msys64/ucrt64/bin/gfortran.exe -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF > %R%\cfg-omp.log 2>&1
cmake --build %R%\build-omp -j 8 --target swan.exe > %R%\build-omp.log 2>&1
echo tiled-sl and swsip openmp exit %ERRORLEVEL%
