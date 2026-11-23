# Third pass of the full round of 21 November 2026, on 22 November
# (benchmarks/speed-vs-upstream.md): the OpenMP series on several threads
# once more, now with the processor time of other programs recorded for
# every run. The directories, builds and decks are those of
# full_round_2026_11_21.ps1. About 35 minutes.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\full_round_2026_11_22_third_pass.ps1'"

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-full3'
$U = 'C:\temp\swanuvgl'
$M = 'C:\temp\swanuvglmpi'

function Series($label, $before, $after, $deckDir, $deckFile, $blocks, $table, $workers, $reps, $kind) {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -UpstreamWorkers $workers -Kind $kind -ForkExe $after -UpstreamExe $before `
            -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
function Fork($state, $kind) { return (Join-Path $root "$state\build-$kind\bin\swan.exe") }

$vd = Join-Path $root 'decks\voordelta-full'
$vb = @('voordelta_hs.blk', 'voordelta_depth.blk')
$vt = 'voordelta_sites.tbl'
$d = Join-Path $root 'decks-full'
$w246 = @(2, 4, 6)

Series 'up-o3-omp'      "$U\build_O3_omp\bin\swan.exe"      (Fork p3 omp) $vd 'voordelta.swn' $vb $vt $w246 9 'openmp'
Series 'up-default-omp' "$U\build_default_omp\bin\swan.exe" (Fork p3 omp) $vd 'voordelta.swn' $vb $vt $w246 5 'openmp'
Series 'c4-p3-full-omp' (Fork c4 omp) (Fork p3 omp) $vd 'voordelta.swn' $vb $vt $w246 9 'openmp'

$w4 = @(4)
Series 'route-sorp_physics'    (Fork c4 omp) (Fork p3 omp) "$d\sorp_physics"    'INPUT' @('hs.blk') 'p.tbl' $w4 15 'openmp'
Series 'route-nonstat_regular' (Fork c4 omp) (Fork p3 omp) "$d\nonstat_regular" 'nonstationary_regular.swn' @('nonstationary_regular_hs.blk') 'nonstationary_regular_center.tbl' $w4 15 'openmp'
Series 'route-nonstat_sandl'   (Fork c4 omp) (Fork p3 omp) "$d\nonstat_sandl"   'INPUT' @('nonstationary_regular_hs.blk') 'nonstationary_regular_center.tbl' $w4 15 'openmp'
Series 'route-current_strong'  (Fork c4 omp) (Fork p3 omp) "$d\current_strong"  'INPUT' @('hs.blk', 'p.sp2') 'none.tbl' $w4 15 'openmp'
Series 'route-obstacle'        (Fork c4 omp) (Fork p3 omp) "$d\obstacle"        'INPUT' @('hs.blk') 'none.tbl' $w4 15 'openmp'
Series 'route-sphys'           (Fork c4 omp) (Fork p3 omp) "$d\sphys"           'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' $w4 9 'openmp'
Series 'route-slope'           (Fork c4 omp) (Fork p3 omp) "$d\slope"           'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' $w4 5 'openmp'

$so = "$d\sorp_operational"
$sb = @('dat\hs.blk', 'dat\uitvoerpunten.sp1')
$st = 'dat\uitvoerpunten.tab'
Series 'sorp-operational-4'  (Fork c4 omp) (Fork p3 omp) $so 'INPUT' $sb $st @(4) 3 'openmp'
Series 'sorp-operational-6'  (Fork c4 omp) (Fork p3 omp) $so 'INPUT' $sb $st @(6) 3 'openmp'
Write-Output 'ALL DONE'
