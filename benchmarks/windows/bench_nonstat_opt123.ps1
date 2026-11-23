# Nonstationary P-core timing of 23 November 2026 for commit 22fedc8 against
# upstream 43e9bbb (-O3 OpenMP) and the earlier fork build pr1123 (14c4d25).
# Runs on the six performance cores (logical CPUs 12, 14, 16, 18, 10, 0) on
# Puerto Rico 12h (plus crowded 6-thread/3-core determinism check),
# voordelta_nonstat_current and voordelta_nonstat.

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-nonstat-opt123'
if (Test-Path $out) { Remove-Item -Recurse -Force $out }
New-Item -ItemType Directory -Force -Path $out | Out-Null

Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')

$forkNew  = Join-Path $root 'nonstat_opt123\build-omp\bin\swan.exe'
$forkOld  = Join-Path $root 'pr1123\build-omp\bin\swan.exe'
$upstream = 'C:\temp\swanuvgl\build_O3_omp\bin\swan.exe'

$pricoDir = Join-Path $root 'decks-pr\prico12h'
$vdCurDir = Join-Path $root 'decks-full\voordelta_nonstat_current'
$vdNsDir  = Join-Path $root 'decks-full\voordelta_nonstat'

Write-Output '=== 1A. PUERTO RICO 12h: NEW FORK vs UPSTREAM (6 P-CORES, 3 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'prico.swn' -DeckDir $pricoDir `
    -BlockFiles @('hs.blk') -TableFile 'p.tbl' -Repetitions 3 -Workers @(6) `
    -UpstreamWorkers @(6) -Kind 'openmp' -ForkExe $forkNew -UpstreamExe $upstream `
    -Label 'prico-omp6' -OutDir (Join-Path $out 'prico-omp6')

Write-Output '=== 1B. PUERTO RICO 12h: NEW FORK SCALING & DETERMINISM (1,2,4,6 P-CORES, 2 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'prico.swn' -DeckDir $pricoDir `
    -BlockFiles @('hs.blk') -TableFile 'p.tbl' -Repetitions 2 -Workers @(1, 2, 4, 6) `
    -UpstreamWorkers @() -Kind 'openmp' -ForkExe $forkNew -UpstreamExe $upstream `
    -Label 'prico-scale' -OutDir (Join-Path $out 'prico-scale')

function Invoke-Crowded([string] $Exe, [string] $Name) {
    $work = Join-Path $out "crowded\$Name"
    if (Test-Path $work) { Remove-Item -Recurse -Force $work }
    New-Item -ItemType Directory -Force -Path $work | Out-Null
    Copy-Item -Recurse -Path (Join-Path $pricoDir '*') -Destination $work
    Copy-Item (Join-Path $pricoDir 'prico.swn') (Join-Path $work 'INPUT')
    $env:OMP_NUM_THREADS = '6'
    $env:PATH = "C:\msys64\ucrt64\bin;$env:PATH"
    $mask = '{0:X}' -f ((1 -shl 12) -bor (1 -shl 14) -bor (1 -shl 16))
    cmd /c "cd /d `"$work`" && start `"`" /wait /b /affinity $mask `"$Exe`" > swan-stdout.txt 2>&1"
    $exit = $LASTEXITCODE
    $blk = Join-Path $work 'hs.blk'
    $ok = ($exit -eq 0) -and -not (Test-Path (Join-Path $work 'Errfile')) -and (Test-Path $blk) -and (Test-Path (Join-Path $work 'p.tbl'))
    $sum = $(if (Test-Path $blk) { (Get-FileHash -Algorithm SHA256 $blk).Hash.Substring(0, 16) } else { 'missing' })
    Write-Output "$Name : exit $exit, ok $ok, Hs field $sum"
    return [pscustomobject]@{ ok = $ok; sum = $sum }
}

$runs = Import-Csv (Join-Path $out 'prico-scale\runs-prico-scale.csv')
$mine = @($runs | Where-Object { $_.build -eq 'fork' })
$crowded = @(1..3 | ForEach-Object { Invoke-Crowded $forkNew "newfork-6t-3c-$_" } | Where-Object { $_ -isnot [string] })
$sums = @(@($mine | ForEach-Object { ($_.output_checksum -split '/')[0] }) + @($crowded | ForEach-Object { $_.sum }) | Sort-Object -Unique)
Write-Output ("PRICO DETERMINISM: $($mine.Count) runs (1,2,4,6w) + $($crowded.Count) crowded (6t/3c); distinct Hs checksums=$($sums.Count): $($sums -join ', ')")

Write-Output '=== 2A. VOORDELTA_NONSTAT_CURRENT: NEW FORK vs UPSTREAM (1,2,4,6 P-CORES, 3 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' -DeckDir $vdCurDir `
    -BlockFiles @('voordelta_hs.blk') -TableFile 'voordelta_sites.tbl' -Repetitions 3 -Workers @(1, 2, 4, 6) `
    -UpstreamWorkers @(1, 2, 4, 6) -Kind 'openmp' -ForkExe $forkNew -UpstreamExe $upstream `
    -Label 'vdcur-vs-up' -OutDir (Join-Path $out 'vdcur-vs-up')

Write-Output '=== 2B. VOORDELTA_NONSTAT_CURRENT: NEW FORK vs OLD FORK pr1123 (1,6 P-CORES, 3 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' -DeckDir $vdCurDir `
    -BlockFiles @('voordelta_hs.blk') -TableFile 'voordelta_sites.tbl' -Repetitions 3 -Workers @(1, 6) `
    -UpstreamWorkers @(1, 6) -Kind 'openmp' -ForkExe $forkNew -UpstreamExe $forkOld `
    -Label 'vdcur-vs-old' -OutDir (Join-Path $out 'vdcur-vs-old')

Write-Output '=== 3A. VOORDELTA_NONSTAT: NEW FORK vs UPSTREAM (1,2,4,6 P-CORES, 3 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' -DeckDir $vdNsDir `
    -BlockFiles @('voordelta_hs.blk') -TableFile 'voordelta_sites.tbl' -Repetitions 3 -Workers @(1, 2, 4, 6) `
    -UpstreamWorkers @(1, 2, 4, 6) -Kind 'openmp' -ForkExe $forkNew -UpstreamExe $upstream `
    -Label 'vdns-vs-up' -OutDir (Join-Path $out 'vdns-vs-up')

Write-Output '=== 3B. VOORDELTA_NONSTAT: NEW FORK vs OLD FORK pr1123 (1,6 P-CORES, 3 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' -DeckDir $vdNsDir `
    -BlockFiles @('voordelta_hs.blk') -TableFile 'voordelta_sites.tbl' -Repetitions 3 -Workers @(1, 6) `
    -UpstreamWorkers @(1, 6) -Kind 'openmp' -ForkExe $forkNew -UpstreamExe $forkOld `
    -Label 'vdns-vs-old' -OutDir (Join-Path $out 'vdns-vs-old')

[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
