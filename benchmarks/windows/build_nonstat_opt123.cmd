@echo off
rem Fork at 22fedc8 (nonstationary speedups: dispersion cache, SWSIP Line-Thomas,
rem and SIMD propagation) built with MSYS2 ucrt64 gfortran 16.2, OpenMP Release.
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
set R=C:\temp\swan-speed-1117\nonstat_opt123
cmake -S %R%\src -B %R%\build-omp -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF > %R%\cfg-omp.log 2>&1
if errorlevel 1 (
  echo configure exit %ERRORLEVEL%
  exit /b %ERRORLEVEL%
)
cmake --build %R%\build-omp -j 6 --target swan.exe > %R%\build-omp.log 2>&1
echo openmp exit %ERRORLEVEL%
