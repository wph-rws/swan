# Round of 22 November 2026 (benchmarks/speed-vs-upstream.md, "The array that
# was made at every visit"): the fork with URMSTOP made once per thread (p4)
# against the source of eac0131 (p3) and against upstream 43e9bbb, under
# Windows on the performance cores. The directories, builds and decks are
# those of full_round_2026_11_21.ps1; p4 has build-ser, build-omp and
# build-mpi like p3. About an hour.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\round_2026_11_22.ps1'"

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-final'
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
$d = Join-Path $root 'decks-full'
$so = "$d\sorp_operational"
$sb = @('dat\hs.blk', 'dat\uitvoerpunten.sp1')
$st = 'dat\uitvoerpunten.tab'

# 1. before and after: the operational so-rp deck and the whole Voordelta run
Series 'p3-p4-sorp-46'  (Fork p3 omp) (Fork p4 omp) $so 'INPUT' $sb $st @(4, 6) 3 'openmp'
Series 'p3-p4-omp'      (Fork p3 omp) (Fork p4 omp) $vd 'voordelta.swn' $vb $vt $all 7 'openmp'
Series 'p3-p4-ser'      (Fork p3 ser) (Fork p4 ser) $vd 'voordelta.swn' $vb $vt @(1) 5 'openmp'
Series 'p3-p4-mpi'      (Fork p3 mpi) (Fork p4 mpi) $vd 'voordelta.swn' $vb $vt $all 5 'mpi'

# 2. the fork against upstream, the whole Voordelta run
Series 'up-o3-omp'      "$U\build_O3_omp\bin\swan.exe"      (Fork p4 omp) $vd 'voordelta.swn' $vb $vt $all 5 'openmp'
Series 'up-default-omp' "$U\build_default_omp\bin\swan.exe" (Fork p4 omp) $vd 'voordelta.swn' $vb $vt $all 3 'openmp'
Series 'up-o3-ser'      "$U\build_O3_ser\bin\swan.exe"      (Fork p4 ser) $vd 'voordelta.swn' $vb $vt @(1) 3 'openmp'
Series 'up-default-ser' "$U\build_default_ser\bin\swan.exe" (Fork p4 ser) $vd 'voordelta.swn' $vb $vt @(1) 3 'openmp'
Series 'up-o3-mpi'      "$M\build_mpi_o3\bin\swan.exe"      (Fork p4 mpi) $vd 'voordelta.swn' $vb $vt $all 3 'mpi'
Series 'up-default-mpi' "$M\build_mpi_default\bin\swan.exe" (Fork p4 mpi) $vd 'voordelta.swn' $vb $vt $all 3 'mpi'

# 3. other routes, before and after, OpenMP on one and four threads
$w14 = @(1, 4)
Series 'route-sorp_physics'    (Fork p3 omp) (Fork p4 omp) "$d\sorp_physics"    'INPUT' @('hs.blk') 'p.tbl' $w14 9 'openmp'
Series 'route-nonstat_regular' (Fork p3 omp) (Fork p4 omp) "$d\nonstat_regular" 'nonstationary_regular.swn' @('nonstationary_regular_hs.blk') 'nonstationary_regular_center.tbl' $w14 9 'openmp'
Series 'route-sphys'           (Fork p3 omp) (Fork p4 omp) "$d\sphys"           'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' $w14 5 'openmp'
Series 'route-slope'           (Fork p3 omp) (Fork p4 omp) "$d\slope"           'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' $w14 5 'openmp'
Series 'route-unstructured'    (Fork p3 omp) (Fork p4 omp) "$d\unstructured"    'INPUT' $vb $vt @(4) 1 'openmp'

# 4. the operational so-rp deck on one and two threads
Series 'p3-p4-sorp-12'  (Fork p3 omp) (Fork p4 omp) $so 'INPUT' $sb $st @(1, 2) 1 'openmp'
Write-Output 'ALL DONE'
