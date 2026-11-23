# Timing of the spectral solve on Puerto Rico 12 h, 24 November 2026: upstream
# 43e9bbb and the fork before (14c4d25) and after (22fedc8) its nonstationary
# speed-up, timer builds (build.cmd), one OpenMP thread on logical CPU 12
# (a performance core), two rounds in alternating order. The deck gets
# TEST 1,0 so that the PRINT file holds the timing table of SWPRTI.
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$deck = 'C:\temp\swan-speed-1117\decks-pr\prico12h'
$out = Join-Path $root 'results'
if (Test-Path $out) { Remove-Item -Recurse -Force $out }
New-Item -ItemType Directory -Force -Path $out | Out-Null
Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')
$env:PATH = "C:\msys64\ucrt64\bin;$env:PATH"
$env:OMP_NUM_THREADS = '1'
$builds = @{ upstream = "$root\upstream\build\bin\swan.exe"; before = "$root\before\build\bin\swan.exe"; after = "$root\after\build\bin\swan.exe" }
$orders = @(@('upstream','before','after'), @('after','before','upstream'))
$rows = @()
for ($r = 0; $r -lt $orders.Count; $r++) {
  foreach ($b in $orders[$r]) {
    $work = Join-Path $out "$b-$($r+1)"
    New-Item -ItemType Directory -Force -Path $work | Out-Null
    Copy-Item -Recurse -Path (Join-Path $deck '*') -Destination $work
    $lines = Get-Content (Join-Path $deck 'prico.swn')
    $new = foreach ($l in $lines) { if ($l -match '^\s*COMP') { 'TEST 1,0' }; $l }
    Set-Content -Path (Join-Path $work 'INPUT') -Value $new
    Remove-Item -Force -ErrorAction SilentlyContinue (Join-Path $work 'prico.swn')
    $load = (Get-CimInstance Win32_Processor | Measure-Object -Property LoadPercentage -Average).Average
    $sw = [Diagnostics.Stopwatch]::StartNew()
    cmd /c "cd /d `"$work`" && start `"`" /wait /b /affinity 1000 `"$($builds[$b])`" > swan-stdout.txt 2>&1"
    $sw.Stop()
    $print = Get-ChildItem $work -Filter 'PRINT*' | Select-Object -First 1
    $txt = Get-Content $print.FullName
    $tot = ($txt | Select-String 'total time:' | Select-Object -Last 1).Line
    $sol = ($txt | Select-String 'solving system:' | Select-Object -Last 1).Line
    $row = [pscustomobject]@{ build = $b; round = $r + 1; wall_s = [math]::Round($sw.Elapsed.TotalSeconds, 2); load_before = $load; total = $tot; solving = $sol; exit = $LASTEXITCODE }
    $rows += $row
    Write-Output ($row | Format-List | Out-String)
  }
}
$rows | Export-Csv -NoTypeInformation (Join-Path $out 'runs.csv')
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
