# The full round of 21 November 2026 (benchmarks/speed-vs-upstream.md, "The
# whole round again on 21 November 2026"): the fork at eac0131 (p3) against
# upstream 43e9bbb and against 51fa9a9 (c4), under Windows on the performance
# cores. About an hour and twenty minutes.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\full_round_2026_11_21.ps1'"
#
# It lies beside speed_vs_upstream.ps1 in the directory of the round, here
# C:\temp\swan-speed-1117, and expects there:
# Builds (build_full_round.cmd): p3 (source of eac0131) and c4
# (source of 51fa9a9) with build-ser, build-omp and build-mpi; upstream in
# C:\temp\swanuvgl (build_default_ser, build_default_omp with -fno-ivopts,
# build_O3_ser, build_O3_omp with -fno-ivopts -fno-ipa-cp-clone) and, with
# the MPI switch applied, in C:\temp\swanuvglmpi (build_mpi_default,
# build_mpi_o3).
# Decks: decks\voordelta-full is examples\voordelta as it is. decks-full has
# the four decks of benchmarks\windows\decks, examples\nonstationary\regular
# (nonstat_regular), examples\testmodels\sphys and slope, the unstructured
# Voordelta example with the mesh that generate_mesh.py makes by default
# (114,426 vertices) and the operational so-rp deck (sorp_operational: the
# corrected template at u20_d310_lp300_open, staged with
# so-rp_swan\matrix\deck.py, with its grid and bottom).

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-full'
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
$all = @(1, 2, 4, 6)

# 1. the fork against upstream, the whole Voordelta run
Series 'up-o3-ser'      "$U\build_O3_ser\bin\swan.exe"      (Fork p3 ser) $vd 'voordelta.swn' $vb $vt @(1) 5 'openmp'
Series 'up-default-ser' "$U\build_default_ser\bin\swan.exe" (Fork p3 ser) $vd 'voordelta.swn' $vb $vt @(1) 3 'openmp'
Series 'up-o3-omp'      "$U\build_O3_omp\bin\swan.exe"      (Fork p3 omp) $vd 'voordelta.swn' $vb $vt $all 5 'openmp'
Series 'up-default-omp' "$U\build_default_omp\bin\swan.exe" (Fork p3 omp) $vd 'voordelta.swn' $vb $vt $all 3 'openmp'
Series 'up-o3-mpi'      "$M\build_mpi_o3\bin\swan.exe"      (Fork p3 mpi) $vd 'voordelta.swn' $vb $vt $all 5 'mpi'
Series 'up-default-mpi' "$M\build_mpi_default\bin\swan.exe" (Fork p3 mpi) $vd 'voordelta.swn' $vb $vt $all 3 'mpi'

# 2. the fork before and after the commits of 21 November, the whole run
Series 'c4-p3-full-ser' (Fork c4 ser) (Fork p3 ser) $vd 'voordelta.swn' $vb $vt @(1) 5 'openmp'
Series 'c4-p3-full-omp' (Fork c4 omp) (Fork p3 omp) $vd 'voordelta.swn' $vb $vt $all 5 'openmp'
Series 'c4-p3-full-mpi' (Fork c4 mpi) (Fork p3 mpi) $vd 'voordelta.swn' $vb $vt $all 5 'mpi'

# 3. other routes, 51fa9a9 against eac0131, OpenMP on one and four threads
$d = Join-Path $root 'decks-full'
$w14 = @(1, 4)
Series 'route-sorp_physics'    (Fork c4 omp) (Fork p3 omp) "$d\sorp_physics"    'INPUT' @('hs.blk') 'p.tbl' $w14 5 'openmp'
Series 'route-nonstat_regular' (Fork c4 omp) (Fork p3 omp) "$d\nonstat_regular" 'nonstationary_regular.swn' @('nonstationary_regular_hs.blk') 'nonstationary_regular_center.tbl' $w14 3 'openmp'
Series 'route-nonstat_sandl'   (Fork c4 omp) (Fork p3 omp) "$d\nonstat_sandl"   'INPUT' @('nonstationary_regular_hs.blk') 'nonstationary_regular_center.tbl' $w14 3 'openmp'
Series 'route-current_strong'  (Fork c4 omp) (Fork p3 omp) "$d\current_strong"  'INPUT' @('hs.blk', 'p.sp2') 'none.tbl' $w14 5 'openmp'
Series 'route-obstacle'        (Fork c4 omp) (Fork p3 omp) "$d\obstacle"        'INPUT' @('hs.blk') 'none.tbl' $w14 5 'openmp'
Series 'route-sphys'           (Fork c4 omp) (Fork p3 omp) "$d\sphys"           'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' $w14 3 'openmp'
Series 'route-slope'           (Fork c4 omp) (Fork p3 omp) "$d\slope"           'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' $w14 3 'openmp'
Series 'route-unstructured'    (Fork c4 omp) (Fork p3 omp) "$d\unstructured"    'INPUT' $vb $vt $w14 2 'openmp'

# 4. the operational so-rp deck
$so = "$d\sorp_operational"
$sb = @('dat\hs.blk', 'dat\uitvoerpunten.sp1')
$st = 'dat\uitvoerpunten.tab'
Series 'sorp-operational-4'  (Fork c4 omp) (Fork p3 omp) $so 'INPUT' $sb $st @(4) 3 'openmp'
Series 'sorp-operational-6'  (Fork c4 omp) (Fork p3 omp) $so 'INPUT' $sb $st @(6) 2 'openmp'
Series 'sorp-operational-12' (Fork c4 omp) (Fork p3 omp) $so 'INPUT' $sb $st @(1, 2) 1 'openmp'
Write-Output 'ALL DONE'
