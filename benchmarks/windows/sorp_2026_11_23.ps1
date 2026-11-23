# The operational so-rp deck (corrected template, u20_d310_lp300_open), round
# of 23 November 2026: upstream 43e9bbb at -O3 with OpenMP against the default
# Release build of main at d596a10, one run each on 6 workers, in turn on the
# performance cores. Upstream had not been timed on this deck under Windows
# before. The laptop is kept awake while it runs.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\sorp_2026_11_23.ps1'"

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-1123'
Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
$so = Join-Path $root 'decks-full\sorp_operational'
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' -DeckDir $so `
    -BlockFiles @('dat\hs.blk', 'dat\uitvoerpunten.sp1') -TableFile 'dat\uitvoerpunten.tab' -Repetitions 1 -Workers @(6) `
    -UpstreamWorkers @(6) -Kind 'openmp' -ForkExe (Join-Path $root 'm1123\build-omp\bin\swan.exe') `
    -UpstreamExe 'C:\temp\swanuvgl\build_O3_omp\bin\swan.exe' -Label 'sorp-operational-6' `
    -OutDir (Join-Path $out 'sorp-operational-6')
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
