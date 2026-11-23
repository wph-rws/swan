# Does it matter whether OpenMP threads sleep or spin while they wait
# (benchmarks/speed-vs-upstream.md, "The wait policy makes no difference",
# 23 November 2026)? This script times the default OpenMP build of
# d596a10 under Windows, in blocks of five runs in turn without the
# variable and with OMP_WAIT_POLICY=ACTIVE:
#
#   six    six threads, each on a performance core of its own
#   all    as many threads as the machine has logical CPUs, on all of them:
#          what a user gets who sets no number of threads
#   sandl  the small non-stationary deck with the S&L scheme and a current,
#          on two and on four threads
#
#   powershell -NoProfile -ExecutionPolicy Bypass -File wait_policy_2026_11_23.ps1 -Parts six,all
param([string[]] $Parts = @('six', 'all', 'sandl'), [string] $Out = 'results-1123c', [int] $Blocks = 2)

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$out = Join-Path $root $Out
$exe = Join-Path $root 'm1123\build-omp\bin\swan.exe'
$vd = Join-Path $root 'decks\voordelta-full'
$vb = @('voordelta_hs.blk', 'voordelta_depth.blk')
$vt = 'voordelta_sites.tbl'
$six = @(12, 14, 16, 18, 10, 0)
$all = @(0..([Environment]::ProcessorCount - 1))

Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

function Series($label, $cpus, $deckDir, $deckFile, $blocks, $table, $workers) {
    try {
        & $script -CpuList $cpus -ResidualRounds 0 -DeckFile $deckFile -DeckDir $deckDir `
            -BlockFiles $blocks -TableFile $table -Repetitions 5 -Workers @($workers) `
            -Kind openmp -ForkExe $exe -Label $label -OutDir (Join-Path $out $label)
    } catch { Write-Output "SERIES FAILED $label : $_" }
}
$sandl = Join-Path $root 'decks-full\nonstat_sandl'
$sets = @()
if ($Parts -contains 'six')   { $sets += ,@('six', $six, $vd, 'voordelta.swn', $vb, $vt, 6) }
if ($Parts -contains 'all')   { $sets += ,@('all', $all, $vd, 'voordelta.swn', $vb, $vt, $all.Count) }
if ($Parts -contains 'sandl') {
    foreach ($n in @(2, 4)) {
        $sets += ,@("sandl$n", $six, $sandl, 'INPUT', @('nonstationary_regular_hs.blk'), 'nonstationary_regular_center.tbl', $n)
    }
}
foreach ($set in $sets) {
    for ($b = 1; $b -le $Blocks; $b++) {
        if (Test-Path Env:OMP_WAIT_POLICY) { Remove-Item Env:OMP_WAIT_POLICY }
        Series "wait-$($set[0])-default-$b" $set[1] $set[2] $set[3] $set[4] $set[5] $set[6]
        $env:OMP_WAIT_POLICY = 'ACTIVE'
        Series "wait-$($set[0])-active-$b" $set[1] $set[2] $set[3] $set[4] $set[5] $set[6]
        Remove-Item Env:OMP_WAIT_POLICY
    }
}
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
