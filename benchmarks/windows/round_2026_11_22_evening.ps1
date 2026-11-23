# Round of the evening of 22 November 2026 (benchmarks/speed-vs-upstream.md,
# "The work of 22 November 2026"): main at ceb9d7a (m22) against the work of
# that evening (f22), under Windows on the performance cores. The directories,
# builds and decks are those of full_round_2026_11_21.ps1; m22 and f22 each
# have build-ser and build-omp (build.cmd). decks-full\sorp_nofreeze and
# sorp_coarse4 are the operational so-rp deck with FREEZE 0 and COARSE 4
# added to its NUMERIC line. About an hour.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\round_2026_11_22_evening.ps1'"

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-evening'

function Series($label, $before, $after, $deckDir, $deckFile, $blocks, $table, $workers, $reps) {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -UpstreamWorkers $workers -Kind 'openmp' -ForkExe $after -UpstreamExe $before `
            -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
function Alone($label, $exe, $deckDir, $deckFile, $blocks, $table, $workers, $reps) {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -Kind 'openmp' -ForkExe $exe -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
function Fork($state, $kind) { return (Join-Path $root "$state\build-$kind\bin\swan.exe") }

$vd = Join-Path $root 'decks\voordelta-full'
$vb = @('voordelta_hs.blk', 'voordelta_depth.blk')
$vt = 'voordelta_sites.tbl'
$d = Join-Path $root 'decks-full'
$sb = @('dat\hs.blk', 'dat\uitvoerpunten.sp1')
$st = 'dat\uitvoerpunten.tab'

# 1. the operational so-rp deck, main against this evening
Series 'eve-sorp-46' (Fork m22 omp) (Fork f22 omp) "$d\sorp_operational" 'INPUT' $sb $st @(4, 6) 3
Series 'eve-sorp-12' (Fork m22 omp) (Fork f22 omp) "$d\sorp_operational" 'INPUT' $sb $st @(1, 2) 1
# 2. Voordelta, OpenMP and serial
Series 'eve-vd-omp'  (Fork m22 omp) (Fork f22 omp) $vd 'voordelta.swn' $vb $vt @(1, 2, 4, 6) 5
Series 'eve-vd-ser'  (Fork m22 ser) (Fork f22 ser) $vd 'voordelta.swn' $vb $vt @(1) 5
# 3. this evening's build on so-rp without FREEZE, and with NUMERIC COARSE 4;
#    against the f22 times of series 1
Alone 'eve-sorp-nofreeze' (Fork f22 omp) "$d\sorp_nofreeze" 'INPUT' $sb $st @(4, 6) 3
Alone 'eve-sorp-coarse4'  (Fork f22 omp) "$d\sorp_coarse4"  'INPUT' $sb $st @(4, 6) 3
Write-Output 'ALL DONE'
