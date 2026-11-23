@echo off
rem Trial build of main at d596a10, round of 23 November 2026: the default
rem OpenMP Release build with -fstack-arrays, which puts automatic arrays on
rem the stack instead of the heap. A trial only: a large array then
rem overflows the stack without a message.
setlocal
set PATH=C:\msys64\ucrt64\bin;%PATH%;C:\msys64\usr\bin
set R=C:\temp\swan-speed-1117\m1123
cmake -S %R%\src -B %R%\build-stack -G Ninja -DCMAKE_Fortran_COMPILER=C:/msys64/ucrt64/bin/gfortran.exe -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON -DBUILD_TESTING=OFF "-DCMAKE_Fortran_FLAGS=-fstack-arrays" > %R%\cfg-stack.log 2>&1
cmake --build %R%\build-stack -j 8 --target swan.exe > %R%\build-stack.log 2>&1
echo stack exit %ERRORLEVEL%
