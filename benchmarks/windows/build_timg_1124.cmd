@echo off
rem Timer builds of 24 November 2026 for the time in the spectral solve:
rem upstream 43e9bbb (-O3 OpenMP, switch.pl -timg) and the fork at 14c4d25
rem and 22fedc8 (OpenMP Release, -DTIMG=ON), MSYS2 ucrt64 gfortran 16.2.
rem The sources are exported first, under WSL:
rem   git archive 14c4d25 | tar -x -C /mnt/c/temp/swan-timg-1124/before/src
rem   git archive 22fedc8 | tar -x -C /mnt/c/temp/swan-timg-1124/after/src
rem   git -C .upstream/src archive 43e9bbb | tar -x -C /mnt/c/temp/swan-timg-1124/upstream/src
rem Upstream's CMake passes src/*.ftn to switch.pl unexpanded under Windows,
rem so switch.pl is run here first with relative paths and -timg.
setlocal EnableDelayedExpansion
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
set R=C:\temp\swan-timg-1124
pushd %R%\upstream\src
perl switch.pl -dos -cvis -timg src/*.ftn src/*.ftn90
popd
cmake -S %R%\upstream\src -B %R%\upstream\build -G Ninja -DCMAKE_Fortran_COMPILER=%FC% "-DCMAKE_Fortran_FLAGS_NONE=-O3 -fno-ivopts -fno-ipa-cp-clone" -DOPENMP=ON > %R%\upstream\cfg.log 2>&1
cmake --build %R%\upstream\build -j 6 > %R%\upstream\build.log 2>&1
echo upstream exit %ERRORLEVEL%
for %%B in (before after) do (
  cmake -S %R%\%%B\src -B %R%\%%B\build -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DTIMG=ON -DBUILD_TESTING=OFF > %R%\%%B\cfg.log 2>&1
  cmake --build %R%\%%B\build -j 6 --target swan.exe > %R%\%%B\build.log 2>&1
  echo %%B exit !ERRORLEVEL!
)
