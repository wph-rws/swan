@echo off
rem SWSIP on one packed block, and SOLPRE, SPROSD and STRSSI with a current
rem (24 November 2026): the fork at 5e8ab66 (base) and with the change (new),
rem both built with MSYS2 ucrt64 gfortran 16.2, OpenMP Release.
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
set R=C:\temp\swan-speed-1117\b2_1124
for %%B in (base new) do (
  cmake -S %R%\%%B\src -B %R%\%%B\build-omp -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF > %R%\%%B\cfg-omp.log 2>&1
  if errorlevel 1 (
    echo %%B configure failed
    exit /b 1
  )
  cmake --build %R%\%%B\build-omp -j 6 --target swan.exe > %R%\%%B\build-omp.log 2>&1
  if errorlevel 1 (
    echo %%B build failed
    exit /b 1
  )
  echo %%B built
)
