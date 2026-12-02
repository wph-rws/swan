<#
.SYNOPSIS
Runs decks of the speed suite for two programs, in turn, through
speed_vs_upstream.ps1, and writes one summary per deck.

.DESCRIPTION
The decks and their manifest.json are written by benchmarks/speed_decks.py;
benchmarks/speed-test-plan.md says which route each deck takes. For every
deck this script calls speed_vs_upstream.ps1 with -ForkExe as the program
under test and -OtherExe in the place of upstream: the other program may be
upstream, the fork before the speed work, or the parent of one commit. A
deck that the manifest marks as fork-only (an option of the fork) runs the
other program only when -OtherIsFork is given, and otherwise runs the fork
alone; its gain is then read against the deck it is paired with.

The results go to OutDir\<deck>\summary-<deck>.json and runs-<deck>.csv;
benchmarks/speed_suite_report.py makes one table of them. The machine is
kept awake while the script runs.

Pass arrays with -Command, not -File:

  powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\suite\speed_suite.ps1' `
      -DeckRoot C:\temp\suite\decks -ForkExe C:\temp\suite\6cfde02\build-omp\bin\swan.exe `
      -OtherExe C:\temp\suite\e399889\build-omp\bin\swan.exe -OtherIsFork `
      -OutDir C:\temp\suite\results\branch -Decks s_komen,n_sl -Workers 1,2,4,6"
#>
[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)] [string] $DeckRoot,
    [Parameter(Mandatory = $true)] [string] $ForkExe,
    [string] $OtherExe,
    # The other program is a build of the fork, so it can run fork-only decks.
    [switch] $OtherIsFork,
    [Parameter(Mandatory = $true)] [string] $OutDir,
    # Decks to run (names from the manifest); default all.
    [string[]] $Decks,
    # Routes to run; default all.
    [int[]] $Routes,
    [int[]] $Workers = @(1, 2, 4, 6),
    # Numbers of workers at which the other program runs as well (default: all).
    [int[]] $OtherWorkers,
    [int] $Repetitions = 3,
    [int[]] $CpuList = @(12, 14, 16, 18, 10, 0)
)

$ErrorActionPreference = 'Stop'
$timer = Join-Path $PSScriptRoot 'speed_vs_upstream.ps1'
$manifest = Get-Content -Raw (Join-Path $DeckRoot 'manifest.json') | ConvertFrom-Json
if (-not $OtherWorkers) { $OtherWorkers = $Workers }
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null

Add-Type -Namespace SwanSuite -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][SwanSuite.Power]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

try {
    foreach ($d in $manifest) {
        if ($Decks -and ($Decks -notcontains $d.name)) { continue }
        if ($Routes -and ($Routes -notcontains [int]$d.route)) { continue }
        #  a deck root may hold only some decks of the manifest
        if (-not (Test-Path (Join-Path $DeckRoot $d.name))) { continue }
        $useOther = $OtherExe -and ($d.upstream -or $OtherIsFork)
        Write-Output "=== $($d.name) (route $($d.route)) $(Get-Date -Format 'HH:mm:ss') ==="
        $arguments = @{
            ForkExe = $ForkExe; DeckDir = (Join-Path $DeckRoot $d.name); DeckFile = 'INPUT'
            BlockFiles = @($d.blocks); TableFile = $d.table; Workers = $Workers
            CpuList = $CpuList; Repetitions = $Repetitions; ResidualRounds = 0
            Kind = 'openmp'; Label = $d.name; OutDir = (Join-Path $OutDir $d.name)
        }
        if ($useOther) {
            $arguments.UpstreamExe = $OtherExe
            $arguments.UpstreamWorkers = $OtherWorkers
        }
        try { & $timer @arguments } catch { Write-Output "DECK FAILED $($d.name) : $_" }
    }
}
finally {
    [void][SwanSuite.Power]::SetThreadExecutionState([uint32]'0x80000000')
}
Write-Output 'ALL DONE'
