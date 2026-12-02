# The first round of the speed suite (benchmarks/speed-test-plan.md), night of
# 1 to 2 December 2026, under Windows on the performance cores. Builds by
# build_suite.cmd in C:\temp\swan-suite-1201\<commit>; the decks written there
# by benchmarks/speed_decks.py; upstream 43e9bbb at -O3 and the fork before the
# speed work (e68e9be) from the rounds of November.
#
#   A. The branch of 30 November and 1 December: 6cfde02 against e399889, every
#      deck, on 1, 2, 4 and 6 workers.
#   B. Each commit of that branch against its parent, on the decks of its own
#      routes, on 1, 2, 4 and 6 workers.
#   C. 6cfde02 against upstream, on 6 workers, and on 1 worker for ten decks.
#   D. 6cfde02 against e68e9be, on 1 and 6 workers.
#   E. The option decks again, on a stop the run reaches (decks-e).
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-suite-1201\round_suite_2026_12_01.ps1'"
#   (-From B skips series A, and so on)

param([string] $From = 'A')
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$suite = Join-Path $root 'speed_suite.ps1'
$decks = Join-Path $root 'decks'
$results = Join-Path $root 'results'
function Exe($name) { Join-Path $root "$name\build-omp\bin\swan.exe" }
$upstream = 'C:\temp\swanuvgl\build_O3_omp\bin\swan.exe'
$e68 = 'C:\temp\swan-speed-1117\e68\build-omp\bin\swan.exe'

Add-Type -Namespace SwanRound -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][SwanRound.Power]::SetThreadExecutionState([uint32]'0x80000001')

try {
    if ('A' -ge $From) {
        Write-Output "##### A $(Get-Date -Format 'HH:mm:ss')"
        & $suite -DeckRoot $decks -ForkExe (Exe '6cfde02') -OtherExe (Exe 'e399889') -OtherIsFork `
            -OutDir (Join-Path $results 'A-branch') -Workers @(1, 2, 4, 6)
    }
    if ('B' -ge $From) {
        $pairs = @(
            @('c04cb8d', 'e399889', @('s_komen', 's_obstacles', 's_westhuysen', 'n_sl')),
            @('f83ab3a', 'c04cb8d', @('s_komen', 's_obstacles', 's_current', 's_spherical')),
            @('1d6976d', 'f83ab3a', @('s_westhuysen', 's_janssen', 's_swelldrag', 's_komen')),
            @('d1db809', '1d6976d', @('s_st6')),
            @('ea1111f', 'd1db809', @('u_500', 'u_200', 'un_500')),
            @('36d71f7', 'ea1111f', @('n_sl', 'n_sl_current', 'n_sl_wlev_obst', 'n_bsbt', 'n_bsbt_wlev', 'n_mud')),
            @('6cfde02', '36d71f7', @('s_setup'))
        )
        foreach ($p in $pairs) {
            Write-Output "##### B $($p[0]) against $($p[1]) $(Get-Date -Format 'HH:mm:ss')"
            & $suite -DeckRoot $decks -ForkExe (Exe $p[0]) -OtherExe (Exe $p[1]) -OtherIsFork `
                -OutDir (Join-Path $results "B-$($p[0])") -Decks $p[2] -Workers @(1, 2, 4, 6)
        }
    }
    if ('C' -ge $From) {
        #  Upstream takes 6 to 13 times as long as the fork; on one worker it
        #  runs only ten decks, one or two per kind of route.
        Write-Output "##### C6 $(Get-Date -Format 'HH:mm:ss')"
        & $suite -DeckRoot $decks -ForkExe (Exe '6cfde02') -OtherExe $upstream `
            -OutDir (Join-Path $results 'C-upstream-6') -Workers @(6)
        Write-Output "##### C1 $(Get-Date -Format 'HH:mm:ss')"
        & $suite -DeckRoot $decks -ForkExe (Exe '6cfde02') -OtherExe $upstream `
            -OutDir (Join-Path $results 'C-upstream-1') -Workers @(1) `
            -Decks @('s_komen', 's_westhuysen', 's_st6', 's_current', 's_setup', 'n_sl',
                     'n_sl_wlev_obst', 'n_bsbt', 'n_out_partitions', 'u_500')
    }
    if ('D' -ge $From) {
        Write-Output "##### D $(Get-Date -Format 'HH:mm:ss')"
        & $suite -DeckRoot $decks -ForkExe (Exe '6cfde02') -OtherExe $e68 `
            -OutDir (Join-Path $results 'D-e68e9be') -Workers @(1, 6)
    }
    if ('E' -ge $From) {
        #  The option decks again, on a stop that the run reaches (decks-e);
        #  in series A they used NPNTS=101 and made all 40 iterations, so an
        #  option could not save any.
        Write-Output "##### E $(Get-Date -Format 'HH:mm:ss')"
        & $suite -DeckRoot (Join-Path $root 'decks-e') -ForkExe (Exe '6cfde02') -OtherExe (Exe 'e399889') `
            -OtherIsFork -OutDir (Join-Path $results 'E-options') -Workers @(1, 2, 4, 6)
    }
}
finally {
    [void][SwanRound.Power]::SetThreadExecutionState([uint32]'0x80000000')
}
Write-Output "##### ALL DONE $(Get-Date -Format 'HH:mm:ss')"
