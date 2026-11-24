# P-core timing of 24 November 2026: SWSIP on one packed block, and SOLPRE,
# SPROSD and STRSSI with a current (new) against the fork at 5e8ab66 (base),
# both built by build_b2_1124.cmd. Runs in turn on the six performance cores
# (logical CPUs 12, 14, 16, 18, 10, 0). Decks with a current:
# voordelta_nonstat_current, sphys_cur (doc/measurements/current_decks.py)
# and current_strong; voordelta_nonstat (no current) as a control. -From 2
# starts at the second series and keeps the results of the first.

param([int] $From = 1)
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-b2-1124'
if ($From -le 1 -and (Test-Path $out)) { Remove-Item -Recurse -Force $out }
New-Item -ItemType Directory -Force -Path $out | Out-Null

Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')

$new  = Join-Path $root 'b2_1124\new\build-omp\bin\swan.exe'
$base = Join-Path $root 'b2_1124\base\build-omp\bin\swan.exe'

if ($From -le 1) {
Write-Output '=== 1. VOORDELTA_NONSTAT_CURRENT (1,2,4,6 P-CORES, 3 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' -DeckDir (Join-Path $root 'decks-full\voordelta_nonstat_current') `
    -BlockFiles @('voordelta_hs.blk') -TableFile 'voordelta_sites.tbl' -Repetitions 3 -Workers @(1, 2, 4, 6) `
    -UpstreamWorkers @(1, 2, 4, 6) -Kind 'openmp' -ForkExe $new -UpstreamExe $base `
    -Label 'vdcur' -OutDir (Join-Path $out 'vdcur')
}

Write-Output '=== 2. SPHYS_CUR (1,6 P-CORES, 5 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' -DeckDir (Join-Path $root 'b2_1124\decks\sphys_cur') `
    -BlockFiles @('hs.blk', 'p.sp2') -TableFile 'tm.blk' -Repetitions 5 -Workers @(1, 6) `
    -UpstreamWorkers @(1, 6) -Kind 'openmp' -ForkExe $new -UpstreamExe $base `
    -Label 'sphyscur' -OutDir (Join-Path $out 'sphyscur')

Write-Output '=== 3. CURRENT_STRONG (1,6 P-CORES, 5 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' -DeckDir (Join-Path $root 'decks-full\current_strong') `
    -BlockFiles @('p.sp2') -TableFile 'hs.blk' -Repetitions 5 -Workers @(1, 6) `
    -UpstreamWorkers @(1, 6) -Kind 'openmp' -ForkExe $new -UpstreamExe $base `
    -Label 'strong' -OutDir (Join-Path $out 'strong')

Write-Output '=== 4. VOORDELTA_NONSTAT, NO CURRENT (1,6 P-CORES, 3 REPS) ==='
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' -DeckDir (Join-Path $root 'decks-full\voordelta_nonstat') `
    -BlockFiles @('voordelta_hs.blk') -TableFile 'voordelta_sites.tbl' -Repetitions 3 -Workers @(1, 6) `
    -UpstreamWorkers @(1, 6) -Kind 'openmp' -ForkExe $new -UpstreamExe $base `
    -Label 'vdns' -OutDir (Join-Path $out 'vdns')

[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
