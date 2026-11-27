# Round of 27 November 2026: one worker only. The round of 25 November
# (round_bsbt_2026_11_25.ps1) ran on a busy machine for its one-worker
# series; this repeats them on a quiet one, with the source as committed
# (bsbt1127, build_bsbt1127.cmd) against main 2e31f61 (m2e31f61), the two
# in turn, on performance core 12. In the tables of speed_vs_upstream.ps1
# the column "upstream" is main 2e31f61 here.
#
# Series, each on 1 worker, 3 runs:
#   1. so-rp, storm of 20 November 2024, one hour nonstationary with BSBT
#      from a hotfile (decks-bsbt1125\bsbt).
#   2. The same hour with S&L (decks-bsbt1125\sandl).
#   3. Voordelta nonstationary with S&L, a changing water level and three
#      obstacles (decks-full\voordelta_nonstat_wlev).
#   4. Voordelta stationary (decks\voordelta-full).
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\round_bsbt_1w_2026_11_27.ps1'"
#
# The two short Voordelta series were run a second time with ten runs each:
#   ... round_bsbt_1w_2026_11_27.ps1 -From 3 -Reps 10 -OutName results-bsbt1127-1w-vd10

param([int] $From = 1, [int] $Reps = 3, [string] $OutName = 'results-bsbt1127-1w')
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root $OutName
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
Series 1 'sorp-bsbt' "$b\bsbt" 'INPUT' @('hs.blk') 'none.tbl' @(1) $Reps
Series 2 'sorp-sandl' "$b\sandl" 'INPUT' @('hs.blk') 'none.tbl' @(1) $Reps
Series 3 'vd-wlev' "$d\voordelta_nonstat_wlev" 'INPUT' @('hs.blk') 'none.tbl' @(1) $Reps
Series 4 'vd-stat' (Join-Path $root 'decks\voordelta-full') 'voordelta.swn' @('voordelta_hs.blk', 'voordelta_depth.blk') 'voordelta_sites.tbl' @(1) $Reps

[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
