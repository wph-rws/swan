@echo off
rem Builds of main at d596a10 with the SIMD trial of src/swancom4.f90
rem (SWSNL2 and SWLTA), round of 23 November 2026: simd_both, simd_dia_select
rem and simd_lta_split, each OpenMP, Release, default options.
setlocal enabledelayedexpansion
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
for %%V in (both dia_select lta_split) do (
  cmake -S C:\temp\swan-speed-1117\simd_%%V\src -B C:\temp\swan-speed-1117\simd_%%V\build-omp -G Ninja -DCMAKE_Fortran_COMPILER=C:/msys64/ucrt64/bin/gfortran.exe -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF > C:\temp\swan-speed-1117\simd_%%V\cfg-omp.log 2>&1
  cmake --build C:\temp\swan-speed-1117\simd_%%V\build-omp -j 8 --target swan.exe > C:\temp\swan-speed-1117\simd_%%V\build-omp.log 2>&1
  echo simd %%V exit !ERRORLEVEL!
)
