@echo off
rem Builds one commit for the speed suite: OpenMP, Release, default options
rem (with LTO), MSYS2 gfortran 16.2, as the rounds of 27 and 28 November 2026.
rem   build_suite.cmd ROOT NAME
rem expects the source of the commit in ROOT\NAME\src (git archive) and
rem writes ROOT\NAME\build-omp\bin\swan.exe.
setlocal
set ROOT=%1
set NAME=%2
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
cmake -S %ROOT%\%NAME%\src -B %ROOT%\%NAME%\build-omp -G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF > %ROOT%\%NAME%\cfg-omp.log 2>&1
cmake --build %ROOT%\%NAME%\build-omp -j 6 --target swan.exe > %ROOT%\%NAME%\build-omp.log 2>&1
echo %NAME% exit %ERRORLEVEL%
