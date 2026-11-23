# One run of a SWAN build in a fresh copy of a deck directory, pinned to the
# given logical CPUs, and the run directory kept, so that its output can be
# compared with that of another build (round of 23 November 2026).
#
#   keep_run.ps1 -Exe ...\swan.exe -DeckDir ... -DeckFile INPUT -Cpus 12,14 -OutDir ... [-Kind mpi]
param(
    [Parameter(Mandatory = $true)] [string] $Exe,
    [Parameter(Mandatory = $true)] [string] $DeckDir,
    [string] $DeckFile = 'INPUT',
    [int[]] $Cpus = @(12),
    [Parameter(Mandatory = $true)] [string] $OutDir,
    [ValidateSet('openmp', 'mpi')] [string] $Kind = 'openmp',
    [string] $MpiExec = 'C:\Program Files\Microsoft MPI\Bin\mpiexec.exe'
)
$ErrorActionPreference = 'Stop'
$env:PATH = "C:\msys64\ucrt64\bin;$env:PATH"
if (Test-Path $OutDir) { Remove-Item -Recurse -Force $OutDir }
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
Copy-Item -Recurse -Path (Join-Path $DeckDir '*') -Destination $OutDir
Copy-Item -Force (Join-Path $DeckDir $DeckFile) (Join-Path $OutDir 'INPUT')
$mask = [int64]0
foreach ($c in $Cpus) { $mask = $mask -bor ([int64]1 -shl $c) }
$hex = '{0:X}' -f $mask
$clock = [Diagnostics.Stopwatch]::StartNew()
if ($Kind -eq 'openmp') {
    $env:OMP_NUM_THREADS = "$($Cpus.Count)"
    cmd /c "cd /d `"$OutDir`" && start `"`" /wait /b /affinity $hex `"$Exe`" > swan-stdout.txt 2>&1"
} else {
    $env:OMP_NUM_THREADS = '1'
    cmd /c "cd /d `"$OutDir`" && start `"`" /wait /b /affinity $hex `"$MpiExec`" -n $($Cpus.Count) `"$Exe`" > swan-stdout.txt 2>&1"
}
$clock.Stop()
Write-Output ("{0}  {1} workers  {2:N2} s  exit {3}  errfile {4}" -f $OutDir, $Cpus.Count, $clock.Elapsed.TotalSeconds,
    $LASTEXITCODE, (Test-Path (Join-Path $OutDir 'Errfile')))
