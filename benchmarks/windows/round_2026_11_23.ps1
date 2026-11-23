# Round of 23 November 2026 (benchmarks/speed-vs-upstream.md, "The fork at
# d596a10 against upstream, 23 November 2026"): the default Release build of
# main at d596a10 (m1123: build-ser, build-omp, build-mpi; build_2026_11_23.cmd)
# on the series of the round of 21 November 2026 (full_round_2026_11_21.ps1),
# under Windows on the performance cores. Upstream 43e9bbb is not timed again
# on those series: its times are those of 21 November. Three anchor runs of
# upstream at -O3 (serial, OpenMP on 4 workers, MPI on 4 workers) check that
# the machine runs as fast as it did then. The operational so-rp deck, which
# upstream had not been timed on under Windows, runs once on 6 workers for
# each program (sorp_2026_11_23.ps1). The directories of upstream and
# the decks are those of full_round_2026_11_21.ps1. The laptop is kept awake
# while the round runs.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\round_2026_11_23.ps1'"

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-1123'
$U = 'C:\temp\swanuvgl'
$M = 'C:\temp\swanuvglmpi'

Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

function Series($label, $before, $after, $deckDir, $deckFile, $blocks, $table, $workers, $reps, $kind) {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -UpstreamWorkers $workers -Kind $kind -ForkExe $after -UpstreamExe $before `
            -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
function Alone($label, $exe, $deckDir, $deckFile, $blocks, $table, $workers, $reps, $kind) {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -Kind $kind -ForkExe $exe -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
function Fork($kind) { return (Join-Path $root "m1123\build-$kind\bin\swan.exe") }

$vd = Join-Path $root 'decks\voordelta-full'
$vb = @('voordelta_hs.blk', 'voordelta_depth.blk')
$vt = 'voordelta_sites.tbl'
$all = @(1, 2, 4, 6)

# 1. anchors: upstream at -O3 once per kind of build, in turn with the fork
Series 'anchor-o3-ser'  "$U\build_O3_ser\bin\swan.exe" (Fork ser) $vd 'voordelta.swn' $vb $vt @(1) 1 'openmp'
Series 'anchor-o3-omp4' "$U\build_O3_omp\bin\swan.exe" (Fork omp) $vd 'voordelta.swn' $vb $vt @(4) 1 'openmp'
Series 'anchor-o3-mpi4' "$M\build_mpi_o3\bin\swan.exe" (Fork mpi) $vd 'voordelta.swn' $vb $vt @(4) 1 'mpi'

# 2. the fork, the whole Voordelta run
Alone 'fork-vd-ser' (Fork ser) $vd 'voordelta.swn' $vb $vt @(1) 5 'openmp'
Alone 'fork-vd-omp' (Fork omp) $vd 'voordelta.swn' $vb $vt $all 5 'openmp'
Alone 'fork-vd-mpi' (Fork mpi) $vd 'voordelta.swn' $vb $vt $all 5 'mpi'

# 3. other routes, OpenMP on one and four threads, repetitions as on 21 November
$d = Join-Path $root 'decks-full'
$w14 = @(1, 4)
Alone 'route-sorp_physics'    (Fork omp) "$d\sorp_physics"    'INPUT' @('hs.blk') 'p.tbl' $w14 5 'openmp'
Alone 'route-nonstat_regular' (Fork omp) "$d\nonstat_regular" 'nonstationary_regular.swn' @('nonstationary_regular_hs.blk') 'nonstationary_regular_center.tbl' $w14 3 'openmp'
Alone 'route-nonstat_sandl'   (Fork omp) "$d\nonstat_sandl"   'INPUT' @('nonstationary_regular_hs.blk') 'nonstationary_regular_center.tbl' $w14 3 'openmp'
Alone 'route-current_strong'  (Fork omp) "$d\current_strong"  'INPUT' @('hs.blk', 'p.sp2') 'none.tbl' $w14 5 'openmp'
Alone 'route-obstacle'        (Fork omp) "$d\obstacle"        'INPUT' @('hs.blk') 'none.tbl' $w14 5 'openmp'
Alone 'route-sphys'           (Fork omp) "$d\sphys"           'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' $w14 3 'openmp'
Alone 'route-slope'           (Fork omp) "$d\slope"           'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' $w14 3 'openmp'
Alone 'route-unstructured'    (Fork omp) "$d\unstructured"    'INPUT' $vb $vt $w14 2 'openmp'

[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
