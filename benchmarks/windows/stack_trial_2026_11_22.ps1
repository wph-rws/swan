# Trial of 22 November 2026 (benchmarks/speed-vs-upstream.md, "The array that
# was made at every visit"): the OpenMP build of the source of eac0131 (p3)
# against the same source built with -fstack-arrays, which puts every
# automatic array and array temporary on the stack instead of asking the
# heap for it at every call; and, in the last two series, the fork with
# URMSTOP made once per thread (p4) against that stack build. The stack build
# is a trial, not a build to use: a large array then overflows the stack
# without a message. It is made with
#
#   cmake -S p3\src -B p3\build-omp-stack -G Ninja -DCMAKE_BUILD_TYPE=Release -DOPENMP=ON
#         -DCMAKE_Fortran_FLAGS=-fstack-arrays -DCMAKE_EXE_LINKER_FLAGS=-Wl,--stack,268435456
#
# and runs with OMP_STACKSIZE=256M. The directories, builds and decks are
# those of full_round_2026_11_21.ps1.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\stack_trial_2026_11_22.ps1'"

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-stack'
$env:OMP_STACKSIZE = '256M'

function Series($label, $before, $after, $deckDir, $deckFile, $blocks, $table, $workers, $reps) {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -UpstreamWorkers $workers -Kind 'openmp' -ForkExe $after -UpstreamExe $before `
            -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
$p3 = Join-Path $root 'p3\build-omp\bin\swan.exe'
$p4 = Join-Path $root 'p4\build-omp\bin\swan.exe'
$stack = Join-Path $root 'p3\build-omp-stack\bin\swan.exe'
$vd = Join-Path $root 'decks\voordelta-full'
$vb = @('voordelta_hs.blk', 'voordelta_depth.blk')
$vt = 'voordelta_sites.tbl'
$so = Join-Path $root 'decks-full\sorp_operational'
$sb = @('dat\hs.blk', 'dat\uitvoerpunten.sp1')
$st = 'dat\uitvoerpunten.tab'

Series 'stack-voordelta'    $p3 $stack $vd 'voordelta.swn' $vb $vt @(1, 2, 4, 6) 7
Series 'stack-sorp'         $p3 $stack $so 'INPUT' $sb $st @(4, 6) 2
Series 'p4-stack-voordelta' $p4 $stack $vd 'voordelta.swn' $vb $vt @(1, 4, 6) 5
Series 'p4-stack-sorp'      $p4 $stack $so 'INPUT' $sb $st @(6) 1
Write-Output 'ALL DONE'
