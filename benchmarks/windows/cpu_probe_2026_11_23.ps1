# Where a slow run loses its time (round of 23 November 2026). Runs a SWAN
# build N times in a fresh copy of a deck, pinned to the given logical CPUs,
# and records per run: the wall time, the processor time of the SWAN process
# itself (user and kernel), and how busy the run's own logical CPUs were
# (Windows idle counters). Own CPU busy time minus the time of the SWAN
# process is time that other programs took on the run's CPUs. A run whose
# SWAN process used about as much processor time as the fast runs, but took
# longer, stood still: waiting, or pushed aside.
#
# The process is started directly and pinned right after it starts (a few
# milliseconds unpinned), so that its processor time can be read back.
#
#   cpu_probe_2026_11_23.ps1 -Exe ...\swan.exe -DeckDir ... -DeckFile voordelta.swn -Cpus 12 -Runs 20 -Csv out.csv
param(
    [Parameter(Mandatory = $true)] [string] $Exe,
    [Parameter(Mandatory = $true)] [string] $DeckDir,
    [string] $DeckFile = 'INPUT',
    [int[]] $Cpus = @(12),
    [int] $Runs = 20,
    [Parameter(Mandatory = $true)] [string] $Csv,
    [string] $Work = 'C:\temp\swan-speed-1117\probe-work'
)
$ErrorActionPreference = 'Stop'
$env:PATH = "C:\msys64\ucrt64\bin;$env:PATH"
$env:OMP_NUM_THREADS = "$($Cpus.Count)"
Add-Type -Namespace Swan -Name Power2 -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power2]::SetThreadExecutionState([uint32]'0x80000001')
function Get-CpuIdle {
    $idle = @{}
    foreach ($c in Get-CimInstance Win32_PerfRawData_PerfOS_Processor) {
        if ($c.Name -match '^\d+$') { $idle[[int]$c.Name] = @([double]$c.PercentIdleTime, [double]$c.Timestamp_Sys100NS) }
    }
    $idle
}
$mask = [int64]0
foreach ($c in $Cpus) { $mask = $mask -bor ([int64]1 -shl $c) }
$rows = foreach ($r in 1..$Runs) {
    if (Test-Path $Work) { Remove-Item -Recurse -Force $Work }
    New-Item -ItemType Directory -Force -Path $Work | Out-Null
    Copy-Item -Recurse -Path (Join-Path $DeckDir '*') -Destination $Work
    Copy-Item -Force (Join-Path $DeckDir $DeckFile) (Join-Path $Work 'INPUT')
    $si = New-Object Diagnostics.ProcessStartInfo $Exe
    $si.WorkingDirectory = $Work; $si.UseShellExecute = $false
    $si.RedirectStandardOutput = $true
    $before = Get-CpuIdle
    $clock = [Diagnostics.Stopwatch]::StartNew()
    $p = [Diagnostics.Process]::Start($si)
    $p.ProcessorAffinity = [IntPtr]$mask
    $null = $p.StandardOutput.ReadToEnd()
    $p.WaitForExit()
    $clock.Stop()
    $after = Get-CpuIdle
    $own = 0.0; $other = 0.0
    foreach ($c in $after.Keys) {
        $span = $after[$c][1] - $before[$c][1]; if ($span -le 0) { continue }
        $busy = [math]::Max(0.0, 1.0 - ($after[$c][0] - $before[$c][0]) / $span)
        if ($Cpus -contains $c) { $own += $busy } else { $other += $busy }
    }
    $wall = $clock.Elapsed.TotalSeconds
    [pscustomobject]@{ run = $r; seconds = [math]::Round($wall, 3)
        swan_user_s = [math]::Round($p.UserProcessorTime.TotalSeconds, 3)
        swan_kernel_s = [math]::Round($p.PrivilegedProcessorTime.TotalSeconds, 3)
        own_busy_s = [math]::Round($own * $wall, 3); other_busy_cpus = [math]::Round($other, 2)
        exit_code = $p.ExitCode }
}
$rows | Export-Csv -NoTypeInformation -Encoding Ascii $Csv
$rows | Format-Table -AutoSize | Out-String | Write-Output
[void][Swan.Power2]::SetThreadExecutionState([uint32]'0x80000000')
