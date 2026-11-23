# Profile-guided OpenMP build of main at d596a10 (m1123\src), round of
# 23 November 2026: a build with SWAN_PGO=GENERATE, training runs on
# Voordelta and on the operational so-rp deck (six workers, the whole run),
# and a build with SWAN_PGO=USE in the same directory.
#
# The training runs use six logical CPUs (-TrainCpus); they are not timed.
#
#   build_pgo_2026_11_23.ps1 -Name pgounsafe -CmakeArgs '-DCMAKE_Fortran_FLAGS=-funsafe-math-optimizations'
param([Parameter(Mandatory = $true)] [string] $Name, [string[]] $CmakeArgs = @(),
      [int[]] $TrainCpus = @(12, 14, 16, 18, 10, 0))
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$m = Join-Path $root 'm1123'
$b = "$m\build-$Name"
$env:PATH = "C:\msys64\ucrt64\bin;$env:PATH;C:\msys64\usr\bin"
$common = @('-G', 'Ninja', '-DCMAKE_Fortran_COMPILER=C:/msys64/ucrt64/bin/gfortran.exe', '-DCMAKE_BUILD_TYPE=Release',
            '-DOPENMP=ON', '-DBUILD_TESTING=OFF') + $CmakeArgs
if (Test-Path $b) { Remove-Item -Recurse -Force $b }
& cmake -S "$m\src" -B $b @common '-DSWAN_PGO=GENERATE' *> "$m\cfg-$Name-gen.log"
& cmake --build $b -j 8 --target swan.exe *> "$m\build-$Name-gen.log"
Write-Output "generate build exit $LASTEXITCODE"
$keep = Join-Path $root 'keep_run.ps1'
$cpus = $TrainCpus
& $keep -Exe "$b\bin\swan.exe" -DeckDir "$root\decks\voordelta-full" -DeckFile 'voordelta.swn' -Cpus $cpus -OutDir "$m\train-$Name\vd"
& $keep -Exe "$b\bin\swan.exe" -DeckDir "$root\decks-full\sorp_operational" -DeckFile 'INPUT' -Cpus $cpus -OutDir "$m\train-$Name\sorp"
Write-Output ("profile files: " + @(Get-ChildItem -Recurse "$b\pgo-data" -Filter *.gcda).Count)
& cmake -S "$m\src" -B $b @common '-DSWAN_PGO=USE' *> "$m\cfg-$Name-use.log"
& cmake --build $b -j 8 --target swan.exe *> "$m\build-$Name-use.log"
Write-Output "use build exit $LASTEXITCODE"
