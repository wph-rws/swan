# Puerto Rico timing of 23 November 2026: the nonstationary validation run of
# Rivera Ramos et al. (La Parguera, Puerto Rico; Zenodo record 24170355),
# shortened to 12 hours of model time (24 steps of 30 minutes), on a
# curvilinear grid of 284 x 450 points with wind, water level, a friction
# field and TPAR boundaries, and with quadruplets off. A first look under WSL
# on one core gave the fork 16% slower than upstream on 6 hours of this run,
# where the fork is several times faster on Voordelta and so-rp.
#
# Upstream 43e9bbb at -O3 with OpenMP (C:\temp\swanuvgl\build_O3_omp, built
# with -fno-ivopts -fno-ipa-cp-clone against the THREADPRIVATE fault of MSYS2
# gfortran 16.2) and the fork at 14c4d25 (build_pr1123.cmd, OpenMP, Release,
# default options) run in turn on 6 workers, one per performance core,
# three times each. The deck directory is decks-pr\prico12h (prico.swn):
# the files of validation/ in RiveraRamos_etal_SWAN_coral_restoration.zip of
# the Zenodo record, with three changes to INPUT: the project line becomes
# PROJECT 'Parguera' 'v054' and the first title line
# 'La Parguera, Cayo El Palo: 6 m curvilinear grid, Cf = 0.54' (the archived
# lines are longer than SWAN accepts); the end time of COMPUTE becomes
# 20250514.050000; and before COMPUTE come POINTS 'SENS' at the ten sensor
# locations of the deck, TABLE 'SENS' NOHEAD 'p.tbl' TIME HSIGN TM01 DIR
# OUTPUT 20250513.170000 1 HR and BLOCK 'COMPGRID' NOHEAD 'hs.blk' LAYOUT 3
# HSIGN OUTPUT 20250513.170000 3 HR, for the checks of the output.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\prico_2026_11_23.ps1'"
#   (add -Check for the output check at 1, 2, 4 and 6 workers, -SkipSpeed to leave out the timing)

param([switch] $Check, [switch] $SkipSpeed)
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results-pr1123'

Add-Type -Namespace Swan -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

$fork = Join-Path $root 'pr1123\build-omp\bin\swan.exe'
$upstream = 'C:\temp\swanuvgl\build_O3_omp\bin\swan.exe'
$deckDir = Join-Path $root 'decks-pr\prico12h'

if (-not $SkipSpeed) {
& $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'prico.swn' -DeckDir $deckDir `
    -BlockFiles @('hs.blk') -TableFile 'p.tbl' -Repetitions 3 -Workers @(6) `
    -UpstreamWorkers @(6) -Kind 'openmp' -ForkExe $fork -UpstreamExe $upstream `
    -Label 'prico-omp6' -OutDir (Join-Path $out 'prico-omp6')
}

# Output check (run with -Check), outside the timing. AGENTS.md asks that a
# speed is reported only for builds whose output does not depend on the
# number of threads, checked more than once and also with more threads than
# cores. So each program runs twice on 1, 2, 4 and 6 workers (one per
# performance core), and three times with six threads on three cores. Every
# run must end normally (exit code 0, no Errfile, both output files written)
# and each program must give one checksum of the Hs field over all its runs;
# otherwise the script stops with an error instead of ALL DONE.
function Invoke-Crowded([string] $Exe, [string] $Name) {
    $work = Join-Path $out "crowded\$Name"
    if (Test-Path $work) { Remove-Item -Recurse -Force $work }
    New-Item -ItemType Directory -Force -Path $work | Out-Null
    Copy-Item -Recurse -Path (Join-Path $deckDir '*') -Destination $work
    Copy-Item (Join-Path $deckDir 'prico.swn') (Join-Path $work 'INPUT')
    $env:OMP_NUM_THREADS = '6'
    $env:PATH = "C:\msys64\ucrt64\bin;$env:PATH"
    $mask = '{0:X}' -f ((1 -shl 12) -bor (1 -shl 14) -bor (1 -shl 16))   # three performance cores
    cmd /c "cd /d `"$work`" && start `"`" /wait /b /affinity $mask `"$Exe`" > swan-stdout.txt 2>&1"
    $exit = $LASTEXITCODE
    $blk = Join-Path $work 'hs.blk'
    $ok = ($exit -eq 0) -and -not (Test-Path (Join-Path $work 'Errfile')) -and (Test-Path $blk) -and (Test-Path (Join-Path $work 'p.tbl'))
    $sum = $(if (Test-Path $blk) { (Get-FileHash -Algorithm SHA256 $blk).Hash.Substring(0, 16) } else { 'missing' })
    Write-Host "$Name : exit $exit, ok $ok, Hs field $sum"
    return [pscustomobject]@{ ok = $ok; sum = $sum }
}

if ($Check) {
    & $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'prico.swn' -DeckDir $deckDir `
        -BlockFiles @('hs.blk') -TableFile 'p.tbl' -Repetitions 2 -Workers @(1, 2, 4, 6) `
        -UpstreamWorkers @(1, 2, 4, 6) -Kind 'openmp' -ForkExe $fork -UpstreamExe $upstream `
        -Label 'prico-threads' -OutDir (Join-Path $out 'prico-threads')
    $runs = Import-Csv (Join-Path $out 'prico-threads\runs-prico-threads.csv')
    $failed = $false
    foreach ($build in @(@('fork', $fork), @('upstream', $upstream))) {
        $name = $build[0]
        $mine = @($runs | Where-Object { $_.build -eq $name })
        $bad = @($mine | Where-Object { $_.exit_code -ne '0' -or $_.errfile -ne 'False' -or $_.output_checksum -match 'missing' })
        $crowded = @(1..3 | ForEach-Object { Invoke-Crowded $build[1] "$name-6threads-3cores-$_" } | Where-Object { $_ -isnot [string] })
        $sums = @(@($mine | ForEach-Object { ($_.output_checksum -split '/')[0] }) + @($crowded | ForEach-Object { $_.sum }) | Sort-Object -Unique)
        $crowdedBad = @($crowded | Where-Object { -not $_.ok })
        Write-Output ("$name : $($mine.Count) runs on 1, 2, 4 and 6 workers and $($crowded.Count) with six threads on three cores; " +
                      "failed runs $($bad.Count + $crowdedBad.Count); distinct Hs-field checksums $($sums.Count): $($sums -join ', ')")
        if ($bad.Count -gt 0 -or $crowdedBad.Count -gt 0 -or $sums.Count -ne 1 -or $mine.Count -ne 8 -or $crowded.Count -ne 3) { $failed = $true }
    }
    if ($failed) {
        [void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
        throw 'OUTPUT CHECK FAILED: a run failed or the output depends on the number of threads'
    }
    Write-Output 'OUTPUT CHECK PASSED'
}

[void][Swan.Power]::SetThreadExecutionState([uint32]'0x80000000')
Write-Output 'ALL DONE'
