# NUMERIC FREEZE under Windows on the performance cores, 22 November 2026
# (benchmarks/speed-vs-upstream.md, "The work of 22 November 2026"): the
# same source built twice, w22off as it is (FREEZE off by default) and
# w22on with the default tolerance set to 1E-4 in SWINIT, timed in turn on
# the operational so-rp deck and on Voordelta. The directories, builds and
# decks are those of round_2026_11_22_evening.ps1. About 40 minutes.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\freeze_2026_11_22.ps1'"

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-freeze'

function Series($label, $before, $after, $deckDir, $deckFile, $blocks, $table, $workers, $reps) {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -UpstreamWorkers $workers -Kind 'openmp' -ForkExe $after -UpstreamExe $before `
            -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
function Fork($state, $kind) { return (Join-Path $root "$state\build-$kind\bin\swan.exe") }

$vd = Join-Path $root 'decks\voordelta-full'
$vb = @('voordelta_hs.blk', 'voordelta_depth.blk')
$vt = 'voordelta_sites.tbl'
$d = Join-Path $root 'decks-full'
$sb = @('dat\hs.blk', 'dat\uitvoerpunten.sp1')
$st = 'dat\uitvoerpunten.tab'

Series 'frz-sorp-12' (Fork w22off omp) (Fork w22on omp) "$d\sorp_operational" 'INPUT' $sb $st @(1, 2) 2
Series 'frz-sorp-46' (Fork w22off omp) (Fork w22on omp) "$d\sorp_operational" 'INPUT' $sb $st @(4, 6) 3
Series 'frz-vd-omp'  (Fork w22off omp) (Fork w22on omp) $vd 'voordelta.swn' $vb $vt @(1, 2, 4, 6) 7
Series 'frz-vd-ser'  (Fork w22off ser) (Fork w22on ser) $vd 'voordelta.swn' $vb $vt @(1) 7
Write-Output 'ALL DONE'
