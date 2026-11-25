# Round of 25 November 2026: main 471f379 (m1125, build_m1125.cmd: OpenMP,
# Release, default options), with the nonstationary work of 22bc76d, against
# main 70e397a (m1124, build_m1124.cmd), the two in turn, under Windows on
# the performance cores. In the tables of speed_vs_upstream.ps1 the column
# "upstream" is 70e397a here. Upstream 43e9bbb is not timed again: its times
# on Voordelta (21 November), the operational so-rp deck (23 November) and
# Puerto Rico (23 and 24 November) are in benchmarks/speed-vs-upstream.md,
# and 70e397a, which was timed against upstream on 24 November, serves as
# the anchor that shows whether the machine runs as fast as it did then.
#
# Series:
#   1. Voordelta nonstationary with S&L, a changing water level and three
#      obstacles (decks/voordelta_nonstat_wlev, with voordelta.dep from
#      examples/voordelta): 1, 2, 4 and 6 workers, 3 runs.
#   2. Voordelta nonstationary with a current (decks/voordelta_nonstat_current):
#      1, 2, 4 and 6 workers, 3 runs.
#   3. Puerto Rico, 12 hours (decks-pr\prico12h, see prico_2026_11_23.ps1):
#      1, 2, 4 and 6 workers, 3 runs.
#   4. Voordelta stationary (decks\voordelta-full): 1 and 6 workers, 3 runs.
#   5. The operational so-rp deck: 6 workers, 1 run.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\round_2026_11_25.ps1'"

param([int] $From = 1)
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-1125'
New-Item -ItemType Directory -Force -Path $out | Out-Null

Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

$new = Join-Path $root 'm1125\build-omp\bin\swan.exe'
$old = Join-Path $root 'm1124\build-omp\bin\swan.exe'
$all = @(1, 2, 4, 6)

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

$d = Join-Path $root 'decks-full'
Series 1 'vd-wlev' "$d\voordelta_nonstat_wlev" 'INPUT' @('hs.blk') 'none.tbl' $all 3
Series 2 'vd-cur' "$d\voordelta_nonstat_current" 'INPUT' @('voordelta_hs.blk') 'voordelta_sites.tbl' $all 3
Series 3 'prico' (Join-Path $root 'decks-pr\prico12h') 'prico.swn' @('hs.blk') 'p.tbl' $all 3
Series 4 'vd-stat' (Join-Path $root 'decks\voordelta-full') 'voordelta.swn' @('voordelta_hs.blk', 'voordelta_depth.blk') 'voordelta_sites.tbl' @(1, 6) 3
Series 5 'sorp-6' "$d\sorp_operational" 'INPUT' @('dat\hs.blk', 'dat\uitvoerpunten.sp1') 'dat\uitvoerpunten.tab' @(6) 1

[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
