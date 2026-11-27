@echo off
rem The branch perf-bsbt-iteratie as committed on 27 November 2026 (bsbt1127),
rem for the one-worker timing of that day: OpenMP, Release, default options,
rem MSYS2 gfortran 16.2. Main 2e31f61 (m2e31f61) is built by build_bsbt1125.cmd.
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
cmake -S C:\temp\swan-speed-1117\bsbt1127\src -B C:\temp\swan-speed-1117\bsbt1127\build-omp -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF > C:\temp\swan-speed-1117\bsbt1127\cfg-omp.log 2>&1
cmake --build C:\temp\swan-speed-1117\bsbt1127\build-omp -j 6 --target swan.exe > C:\temp\swan-speed-1117\bsbt1127\build-omp.log 2>&1
echo bsbt1127 exit %ERRORLEVEL%
