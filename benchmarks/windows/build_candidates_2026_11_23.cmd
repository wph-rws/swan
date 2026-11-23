@echo off
rem Candidate OpenMP builds of main at d596a10 (m1123\src) for the round of
rem 23 November 2026: a fixed instruction set (x86-64-v3, native), each with
rem and without contraction to FMA. The default build is build-omp
rem (build_2026_11_23.cmd).
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set FC=C:/msys64/ucrt64/bin/gfortran.exe
set R=C:\temp\swan-speed-1117\m1123
set COMMON=-G Ninja -DCMAKE_Fortran_COMPILER=%FC% -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF
cmake -S %R%\src -B %R%\build-v3 %COMMON% -DSWAN_ARCH=x86-64-v3 > %R%\cfg-v3.log 2>&1
cmake --build %R%\build-v3 -j 8 --target swan.exe > %R%\build-v3.log 2>&1
echo v3 exit %ERRORLEVEL%
cmake -S %R%\src -B %R%\build-native %COMMON% -DSWAN_NATIVE=ON > %R%\cfg-native.log 2>&1
cmake --build %R%\build-native -j 8 --target swan.exe > %R%\build-native.log 2>&1
echo native exit %ERRORLEVEL%
cmake -S %R%\src -B %R%\build-v3fma %COMMON% "-DCMAKE_Fortran_FLAGS=-march=x86-64-v3 -ffp-contract=fast" > %R%\cfg-v3fma.log 2>&1
cmake --build %R%\build-v3fma -j 8 --target swan.exe > %R%\build-v3fma.log 2>&1
echo v3fma exit %ERRORLEVEL%
cmake -S %R%\src -B %R%\build-nativefma %COMMON% "-DCMAKE_Fortran_FLAGS=-march=native -ffp-contract=fast" > %R%\cfg-nativefma.log 2>&1
cmake --build %R%\build-nativefma -j 8 --target swan.exe > %R%\build-nativefma.log 2>&1
echo nativefma exit %ERRORLEVEL%
