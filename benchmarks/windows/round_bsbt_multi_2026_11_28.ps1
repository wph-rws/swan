# Round of 28 November 2026: the committed source of 5e6a049 (bsbt1127,
# build_bsbt1127.cmd: OpenMP, Release, default options) against 2e31f61
# (m2e31f61, build_bsbt1125.cmd; its source equals 22bc76d, the parent of
# 5e6a049), the two in turn, under Windows on the performance cores, on
# 1, 2, 4 and 6 workers. The times on several workers in the commit message
# of 5e6a049 were of the source of 25 November; this round repeats them with
# the committed source. In the tables of speed_vs_upstream.ps1 the column
# "upstream" is 2e31f61 here.
#
# Series:
#   1. so-rp, storm of 20 November 2024, one hour nonstationary with BSBT
#      from a hotfile (decks-bsbt1125\bsbt): 3 runs.
#   2. The same hour with S&L (decks-bsbt1125\sandl): 3 runs.
#   3. Voordelta nonstationary with S&L, a changing water level and three
#      obstacles (decks-full\voordelta_nonstat_wlev): 10 runs.
#   4. Voordelta stationary (decks\voordelta-full): 10 runs.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\round_bsbt_multi_2026_11_28.ps1'"

param([int] $From = 1)
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-bsbt1128'
New-Item -ItemType Directory -Force -Path $out | Out-Null

Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

$new = Join-Path $root 'bsbt1127\build-omp\bin\swan.exe'
$old = Join-Path $root 'm2e31f61\build-omp\bin\swan.exe'

function Series($n, $label, $deckDir, $deckFile, $blocks, $table, $workers, $reps) {
    if ($n -lt $From) { return }
    Write-Output "=== $n. $label ==="
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -UpstreamWorkers $workers -Kind 'openmp' -ForkExe $new -UpstreamExe $old `
            -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}

$b = Join-Path $root 'decks-bsbt1125'
$d = Join-Path $root 'decks-full'
Series 1 'sorp-bsbt' "$b\bsbt" 'INPUT' @('hs.blk') 'none.tbl' @(1, 2, 4, 6) 3
Series 2 'sorp-sandl' "$b\sandl" 'INPUT' @('hs.blk') 'none.tbl' @(1, 2, 4, 6) 3
Series 3 'vd-wlev' "$d\voordelta_nonstat_wlev" 'INPUT' @('hs.blk') 'none.tbl' @(1, 2, 4, 6) 10
Series 4 'vd-stat' (Join-Path $root 'decks\voordelta-full') 'voordelta.swn' @('voordelta_hs.blk', 'voordelta_depth.blk') 'voordelta_sites.tbl' @(1, 2, 4, 6) 10

[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
