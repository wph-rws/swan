# Step A of the round of 23 November 2026: which build of main at d596a10 is
# the fastest. Each candidate OpenMP build (m1123\build-<name>) is timed in
# turn with the default Release build (m1123\build-omp), in the pair mode of
# speed_vs_upstream.ps1 (the default build in the place of "upstream"), on
# six workers only: Voordelta 5 repetitions and the operational so-rp deck 3.
# One run of each candidate on Voordelta and on so-rp is kept for the
# comparison of the answers (keep_run.ps1, compare_hs.py). The laptop is kept
# awake while it runs.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\build_candidates_2026_11_23.ps1' -Names v3,native"
param([string[]] $Names, [switch] $KeepDefault)

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$keep = Join-Path $root 'keep_run.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-1123a'
$m = Join-Path $root 'm1123'
$default = "$m\build-omp\bin\swan.exe"

Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

function Pair($label, $exe, $deckDir, $deckFile, $blocks, $table, $workers, $reps) {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions $reps -Workers $workers `
            -UpstreamWorkers $workers -Kind 'openmp' -ForkExe $exe -UpstreamExe $default `
            -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}

$vd = Join-Path $root 'decks\voordelta-full'
$vb = @('voordelta_hs.blk', 'voordelta_depth.blk')
$vt = 'voordelta_sites.tbl'
$so = Join-Path $root 'decks-full\sorp_operational'
$sb = @('dat\hs.blk', 'dat\uitvoerpunten.sp1')
$st = 'dat\uitvoerpunten.tab'

if ($KeepDefault) {
    & $keep -Exe $default -DeckDir $vd -DeckFile 'voordelta.swn' -Cpus $cpus -OutDir "$out\keep\default-vd-6"
    & $keep -Exe $default -DeckDir $so -DeckFile 'INPUT' -Cpus $cpus -OutDir "$out\keep\default-sorp-6"
}
foreach ($n in $Names) {
    $exe = "$m\build-$n\bin\swan.exe"
    & $keep -Exe $exe -DeckDir $vd -DeckFile 'voordelta.swn' -Cpus $cpus -OutDir "$out\keep\$n-vd-6"
    & $keep -Exe $exe -DeckDir $so -DeckFile 'INPUT' -Cpus $cpus -OutDir "$out\keep\$n-sorp-6"
    Pair "$n-vd-6"   $exe $vd 'voordelta.swn' $vb $vt @(6) 5
    Pair "$n-sorp-6" $exe $so 'INPUT' $sb $st @(6) 3
}
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
