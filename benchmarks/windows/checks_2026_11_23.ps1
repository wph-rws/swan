# Checks of the round of 23 November 2026 (benchmarks/speed-vs-upstream.md,
# "The fork at d596a10 against upstream, 23 November 2026", "Checks"), under
# Windows on the performance cores. Each part is one question:
#
#   sandl     the S&L deck on 1, 2, 4 and 6 threads with the fork at eac0131
#             (p3), eac0131 with URMSTOP once per thread (p4), ceb9d7a (m22),
#             the evening of 22 November (f22) and d596a10 (m1123), and
#             d596a10 built with -fstack-arrays (m1123\build-stack, a trial)
#   small     four other small decks, eac0131 / d596a10 in turn, 1-6 threads
#   vd20      Voordelta on 6 threads, 20 runs of the default build
#   native    Voordelta on 6 threads, default / SWAN_NATIVE in turn, 10 runs
#   pgo       the profile-guided build on decks it was not trained on
#   combo     profile-guided with -funsafe-math-optimizations and with FMA
#   upstream  upstream -O3 OpenMP on 4 threads five times, and upstream as it
#             builds itself once serially, on 4 threads and on 4 processes
#   mpi       MPI of eac0131 / d596a10 in turn on 1, 4 and 6 processes
#   active    the small decks and Voordelta again with OMP_WAIT_POLICY=ACTIVE
#   tiledsl   d596a10 / the S&L scheme in the tiled wavefront (m1123t), 1-6 threads
#   heap      d596a10 / SWSIP work arrays once per thread and SINTGRL loop (m1123s)
#   tilesonheap  m1123s / m1123s with the S&L scheme in tiles as well (m1123ts)
#   simd      d596a10 / the SIMD trial of swancom4.f90 (simd_both); simdsplit
#             each of its two loops alone on so-rp
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\checks_2026_11_23.ps1' -Parts sandl,small"
param([string[]] $Parts, [string] $Out = 'results-1123b')

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root $Out
$U = 'C:\temp\swanuvgl'
$M = 'C:\temp\swanuvglmpi'

Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

function Pair($label, $before, $after, $deckDir, $deckFile, $blocks, $table, $workers, $reps, $kind = 'openmp') {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -UpstreamWorkers $workers -Kind $kind -ForkExe $after -UpstreamExe $before `
            -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
function Alone($label, $exe, $deckDir, $deckFile, $blocks, $table, $workers, $reps, $kind = 'openmp') {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -Kind $kind -ForkExe $exe -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
function Build($state, $kind) { return (Join-Path $root "$state\build-$kind\bin\swan.exe") }
$new = 'm1123'

$vd = Join-Path $root 'decks\voordelta-full'
$vb = @('voordelta_hs.blk', 'voordelta_depth.blk')
$vt = 'voordelta_sites.tbl'
$d = Join-Path $root 'decks-full'
$so = "$d\sorp_operational"
$sb = @('dat\hs.blk', 'dat\uitvoerpunten.sp1')
$st = 'dat\uitvoerpunten.tab'
$all = @(1, 2, 4, 6)
$nb = @('nonstationary_regular_hs.blk')
$nt = 'nonstationary_regular_center.tbl'

if ($Parts -contains 'sandl') {
    foreach ($s in @('p3', 'p4', 'm22', 'f22', $new)) {
        Alone "sandl-$s" (Build $s omp) "$d\nonstat_sandl" 'INPUT' $nb $nt $all 5
    }
    Alone 'sandl-stack' (Build $new stack) "$d\nonstat_sandl" 'INPUT' $nb $nt $all 5
}
if ($Parts -contains 'small') {
    Pair 'small-nonstat_regular' (Build p3 omp) (Build $new omp) "$d\nonstat_regular" 'nonstationary_regular.swn' $nb $nt $all 5
    Pair 'small-current_strong'  (Build p3 omp) (Build $new omp) "$d\current_strong"  'INPUT' @('hs.blk', 'p.sp2') 'none.tbl' $all 5
    Pair 'small-obstacle'        (Build p3 omp) (Build $new omp) "$d\obstacle"        'INPUT' @('hs.blk') 'none.tbl' $all 5
    Pair 'small-sorp_physics'    (Build p3 omp) (Build $new omp) "$d\sorp_physics"    'INPUT' @('hs.blk') 'p.tbl' $all 5
}
if ($Parts -contains 'vd20') {
    Alone 'vd20-default' (Build $new omp) $vd 'voordelta.swn' $vb $vt @(6) 20
}
if ($Parts -contains 'native') {
    Pair 'native-vd-6x10' (Build $new omp) (Build $new native) $vd 'voordelta.swn' $vb $vt @(6) 10
}
if ($Parts -contains 'pgo') {
    Pair 'pgo-sphys'        (Build $new omp) (Build $new pgo) "$d\sphys"        'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' @(1, 6) 3
    Pair 'pgo-slope'        (Build $new omp) (Build $new pgo) "$d\slope"        'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' @(1, 6) 3
    Pair 'pgo-sorp_physics' (Build $new omp) (Build $new pgo) "$d\sorp_physics" 'INPUT' @('hs.blk') 'p.tbl' @(1, 6) 5
    Pair 'pgo-unstructured' (Build $new omp) (Build $new pgo) "$d\unstructured" 'INPUT' $vb $vt @(1, 6) 2
}
if ($Parts -contains 'combo') {
    foreach ($n in @('pgounsafe', 'pgofma')) {
        & (Join-Path $root 'keep_run.ps1') -Exe (Build $new $n) -DeckDir $vd -DeckFile 'voordelta.swn' -Cpus $cpus -OutDir "$out\keep\$n-vd-6"
        & (Join-Path $root 'keep_run.ps1') -Exe (Build $new $n) -DeckDir $so -DeckFile 'INPUT' -Cpus $cpus -OutDir "$out\keep\$n-sorp-6"
        Pair "$n-vd-6"   (Build $new omp) (Build $new $n) $vd 'voordelta.swn' $vb $vt @(6) 5
        Pair "$n-sorp-6" (Build $new omp) (Build $new $n) $so 'INPUT' $sb $st @(6) 3
    }
}
if ($Parts -contains 'upstream') {
    Alone 'up-o3-omp4x5'     "$U\build_O3_omp\bin\swan.exe"       $vd 'voordelta.swn' $vb $vt @(4) 5
    Alone 'up-default-ser1'  "$U\build_default_ser\bin\swan.exe"  $vd 'voordelta.swn' $vb $vt @(1) 1
    Alone 'up-default-omp4'  "$U\build_default_omp\bin\swan.exe"  $vd 'voordelta.swn' $vb $vt @(4) 1
    Alone 'up-default-mpi4'  "$M\build_mpi_default\bin\swan.exe"  $vd 'voordelta.swn' $vb $vt @(4) 1 'mpi'
}
if ($Parts -contains 'mpi') {
    Pair 'mpi-p3-new' (Build p3 mpi) (Build $new mpi) $vd 'voordelta.swn' $vb $vt @(1, 4, 6) 3 'mpi'
}
if ($Parts -contains 'active') {
    # The same runs with threads that keep spinning between parallel regions
    # instead of going to sleep (OMP_WAIT_POLICY=ACTIVE).
    $env:OMP_WAIT_POLICY = 'ACTIVE'
    Alone 'active-sandl'           (Build $new omp)   "$d\nonstat_sandl"   'INPUT' $nb $nt $all 5
    Alone 'active-sandl-stack'     (Build $new stack) "$d\nonstat_sandl"   'INPUT' $nb $nt $all 5
    Alone 'active-nonstat_regular' (Build $new omp)   "$d\nonstat_regular" 'nonstationary_regular.swn' $nb $nt $all 5
    Alone 'active-current_strong'  (Build $new omp)   "$d\current_strong"  'INPUT' @('hs.blk', 'p.sp2') 'none.tbl' $all 5
    Alone 'active-vd20'            (Build $new omp)   $vd 'voordelta.swn' $vb $vt @(6) 20
    Remove-Item Env:OMP_WAIT_POLICY
}
if ($Parts -contains 'tiledsl') {
    # d596a10 against the same source with the S&L scheme in the tiled
    # wavefront (m1123t), in turn
    $t = Join-Path $root 'm1123t\build-omp\bin\swan.exe'
    $vnb = @('voordelta_hs.blk')
    Pair 'tiledsl-vd_nonstat'         (Build $new omp) $t "$d\voordelta_nonstat"         'INPUT' $vnb $vt $all 5
    Pair 'tiledsl-vd_nonstat_current' (Build $new omp) $t "$d\voordelta_nonstat_current" 'INPUT' $vnb $vt $all 5
    Pair 'tiledsl-sandl'              (Build $new omp) $t "$d\nonstat_sandl"   'INPUT' $nb $nt $all 5
    Pair 'tiledsl-nonstat_regular'    (Build $new omp) $t "$d\nonstat_regular" 'nonstationary_regular.swn' $nb $nt $all 5
    Pair 'tiledsl-sorp_physics'       (Build $new omp) $t "$d\sorp_physics"    'INPUT' @('hs.blk') 'p.tbl' $all 5
}
$hp = Join-Path $root 'm1123s\build-omp\bin\swan.exe'
$ht = Join-Path $root 'm1123ts\build-omp\bin\swan.exe'
if ($Parts -contains 'heap') {
    # d596a10 against the same source with the work arrays of SWSIP once per
    # thread and the product in SINTGRL as a loop (m1123s), in turn
    Pair 'heap-sandl'      (Build $new omp) $hp "$d\nonstat_sandl" 'INPUT' $nb $nt $all 5
    Pair 'heap-vd_nonstat_current' (Build $new omp) $hp "$d\voordelta_nonstat_current" 'INPUT' @('voordelta_hs.blk') $vt $all 3
    Pair 'heap-voordelta'  (Build $new omp) $hp $vd 'voordelta.swn' $vb $vt $all 5
    Pair 'heap-sorp_physics' (Build $new omp) $hp "$d\sorp_physics" 'INPUT' @('hs.blk') 'p.tbl' $all 5
}
if ($Parts -contains 'tilesonheap') {
    # the heap trial (m1123s) against the same with the S&L scheme in the
    # tiled wavefront as well (m1123ts), in turn
    Pair 'tilesonheap-vd_nonstat'         $hp $ht "$d\voordelta_nonstat"         'INPUT' @('voordelta_hs.blk') $vt $all 3
    Pair 'tilesonheap-vd_nonstat_current' $hp $ht "$d\voordelta_nonstat_current" 'INPUT' @('voordelta_hs.blk') $vt $all 3
    Pair 'tilesonheap-sandl'              $hp $ht "$d\nonstat_sandl"   'INPUT' $nb $nt $all 5
    Pair 'tilesonheap-nonstat_regular'    $hp $ht "$d\nonstat_regular" 'nonstationary_regular.swn' $nb $nt $all 5
}
function Simd($v) { return (Join-Path $root "simd_$v\build-omp\bin\swan.exe") }
if ($Parts -contains 'simd') {
    # d596a10 against the same source with the SIMD trial of swancom4.f90
    # (SWSNL2 and SWLTA), in turn. so-rp on one worker is about 105 s a run:
    # that pair of series takes some 11 minutes.
    $k = Join-Path $root 'keep_run.ps1'
    foreach ($n in @(1, 2, 4, 6)) {
        & $k -Exe (Simd both) -DeckDir $vd -DeckFile 'voordelta.swn' -Cpus $cpus[0..($n - 1)] -OutDir "$out\keep\simd-vd-$n"
    }
    & $k -Exe (Simd both) -DeckDir $so -DeckFile 'INPUT' -Cpus $cpus -OutDir "$out\keep\simd-sorp-6"
    Pair 'simd-sorp-1'         (Build $new omp) (Simd both) $so 'INPUT' $sb $st @(1) 3
    Pair 'simd-sorp-6'         (Build $new omp) (Simd both) $so 'INPUT' $sb $st @(6) 3
    Pair 'simd-voordelta'      (Build $new omp) (Simd both) $vd 'voordelta.swn' $vb $vt @(1, 6) 5
    Pair 'simd-sorp_physics'   (Build $new omp) (Simd both) "$d\sorp_physics" 'INPUT' @('hs.blk') 'p.tbl' @(1) 5
    Pair 'simd-sphys'          (Build $new omp) (Simd both) "$d\sphys" 'INPUT' @('hs.blk', 'tm.blk') 'none.tbl' @(1) 5
}
if ($Parts -contains 'simdsplit') {
    # which of the two loops: each alone against d596a10 on so-rp, one worker
    Pair 'simd-dia-sorp-1' (Build $new omp) (Simd dia_select) $so 'INPUT' $sb $st @(1) 2
    Pair 'simd-lta-sorp-1' (Build $new omp) (Simd lta_split)  $so 'INPUT' $sb $st @(1) 2
}
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
