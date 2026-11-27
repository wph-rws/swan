@echo off
rem Main 2e31f61 and the branch perf-bsbt-iteratie for the timing of
rem 25 November 2026: OpenMP, Release, default options, MSYS2 gfortran 16.2.
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
for %%B in (m2e31f61 bsbt1125) do (
  cmake -S C:\temp\swan-speed-1117\%%B\src -B C:\temp\swan-speed-1117\%%B\build-omp -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF > C:\temp\swan-speed-1117\%%B\cfg-omp.log 2>&1
  cmake --build C:\temp\swan-speed-1117\%%B\build-omp -j 6 --target swan.exe > C:\temp\swan-speed-1117\%%B\build-omp.log 2>&1
  echo %%B exit %ERRORLEVEL%
)
