<#
.SYNOPSIS
Runs VTune on SWAN for jobs that vtune_profile.py has queued.

.DESCRIPTION
vtune_profile.py (run from WSL) writes each job to a folder of its own under
C:\temp\swan-win\vtune-jobs: the deck in run\, and job.json with the program,
the analysis, the number of threads and the knobs. This script runs VTune on
the job and writes, in the same folder, the result (result\), the log
(vtune.log), a summary (summary.txt), the time per routine (functions.csv),
for analyses on hardware counters the counts per routine (events.csv), and
finally done.txt with the exit code.

Started with -JobDir, it runs that one job with the rights of the caller;
that is enough for hotspots and threading. Started without arguments, it
runs every job that has not started yet. That is how the scheduled task
\SWAN\VTune starts it, with administrator rights and without asking, for the
analyses on hardware counters. Because of that the script accepts only what
these profiles need: a swan.exe in a build folder under C:\temp\swan-win,
one of a few VTune analyses, 1 to 6 threads, and knobs of the form
name=value. The task runs the copy in C:\ProgramData\swan-vtune, which only
administrators can change; vtune_task_install.ps1 puts it there.

The threads are pinned to performance cores, one logical CPU per core, in
the order that speed_suite.ps1 uses, unless the job says "pin": false.
#>
param([string] $JobDir)

$ErrorActionPreference = 'Stop'
$Root = 'C:\temp\swan-win\vtune-jobs'
$VTune = 'C:\Program Files (x86)\Intel\oneAPI\vtune\latest\bin64\vtune.exe'
$Allowed = @('hotspots', 'threading', 'uarch-exploration', 'memory-access', 'performance-snapshot')
$Hardware = @('uarch-exploration', 'memory-access', 'performance-snapshot')
$PCores = @(12, 14, 16, 18, 10, 0)

function Invoke-Job([string] $dir) {
    $j = Get-Content -Raw (Join-Path $dir 'job.json') | ConvertFrom-Json
    $exe = [IO.Path]::GetFullPath([string]$j.exe)
    if ($exe -notmatch '^C:\\temp\\swan-win\\[^\\]+\\build-[^\\]+\\bin\\swan\.exe$' -or
        -not (Test-Path -LiteralPath $exe)) {
        throw "program not allowed: $exe"
    }
    $collect = [string]$j.collect
    if ($Allowed -notcontains $collect) { throw "analysis not allowed: $collect" }
    $threads = [int]$j.threads
    if ($threads -lt 1 -or $threads -gt 6) { throw 'threads must be 1 to 6' }
    $knobs = ''
    foreach ($k in @($j.knobs)) {
        if (-not $k) { continue }
        if ([string]$k -notmatch '^[a-z0-9-]+=[A-Za-z0-9.-]+$') { throw "knob not allowed: $k" }
        $knobs += " -knob $k"
    }
    $run = Join-Path $dir 'run'
    $result = Join-Path $dir 'result'
    if (-not (Test-Path -LiteralPath (Join-Path $run 'INPUT'))) { throw 'run\INPUT is missing' }

    $collector = "`"$VTune`" -collect $collect$knobs -r `"$result`" -- `"$exe`""
    if ($j.pin) {
        $mask = [long]0
        foreach ($c in $PCores[0..($threads - 1)]) { $mask = $mask -bor ([long]1 -shl $c) }
        # start /affinity sets the mask of VTune, and swan.exe inherits it
        $collector = ('start "" /b /wait /affinity {0:X} ' -f $mask) + $collector
    }
    # A .cmd file keeps the quoting of cmd.exe out of PowerShell, and the
    # messages VTune writes to stderr out of the error handling of PowerShell.
    $vt = "`"$VTune`" "
    $reports = @(
        "if exist `"$result`" (",
        "  $vt-report summary -r `"$result`" -report-knob show-issues=false > `"$dir\summary.txt`" 2>&1",
        "  $vt-report hotspots -r `"$result`" -format csv -csv-delimiter comma > `"$dir\functions.csv`" 2>nul")
    if ($Hardware -contains $collect) {
        $reports += "  $vt-report hw-events -r `"$result`" -group-by function -format csv -csv-delimiter comma > `"$dir\events.csv`" 2>nul"
    }
    $reports += ')'
    $cmd = Join-Path $dir 'collect.cmd'
    Set-Content -LiteralPath $cmd -Encoding Ascii -Value (@(
        '@echo off',
        "cd /d `"$run`"",
        'set PATH=C:\msys64\ucrt64\bin;%PATH%',
        "set OMP_NUM_THREADS=$threads",
        "$collector > `"$dir\vtune.log`" 2>&1",
        'set CODE=%ERRORLEVEL%') + $reports + @('exit /b %CODE%'))
    & cmd.exe /c "`"$cmd`"" | Out-Null
    $code = $LASTEXITCODE
    return $code
}

function Invoke-Queued([string] $dir) {
    $dir = [IO.Path]::GetFullPath($dir)
    if (-not $dir.StartsWith($Root + '\', [StringComparison]::OrdinalIgnoreCase)) {
        throw "job folder is not under $Root"
    }
    Set-Content -LiteralPath (Join-Path $dir 'started.txt') -Value (Get-Date -Format o)
    try { $outcome = Invoke-Job $dir } catch { $outcome = 'error: ' + $_.Exception.Message }
    Set-Content -LiteralPath (Join-Path $dir 'done.txt') -Value $outcome
}

if ($JobDir) {
    Invoke-Queued $JobDir
} else {
    # Jobs that arrive while one runs are picked up as well.
    while ($true) {
        $next = Get-ChildItem -LiteralPath $Root -Directory -ErrorAction SilentlyContinue | Sort-Object Name |
            Where-Object { (Test-Path (Join-Path $_.FullName 'job.json')) -and
                           -not (Test-Path (Join-Path $_.FullName 'started.txt')) } |
            Select-Object -First 1
        if (-not $next) { break }
        Invoke-Queued $next.FullName
    }
}
