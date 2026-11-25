# Columbia River timing of 24 November 2026: the 21 stationary hours of the
# validation case columbia_river (validation/cases/columbia_river.json), each a
# chain of four nested decks (pnw, pnw_250, cr_80, gh_80), as the validation
# runner runs them. decks-cr holds the prepared input and, per deck, the deck
# with the spectral output at the four buoys added (prep_<deck>); chain.txt
# gives the order. doc/measurements/columbia_decks.py writes that directory.
#
# Upstream 43e9bbb at -O3 with OpenMP (C:\temp\swanuvgl\build_O3_omp) and the
# fork at main 70e397a (build_m1124.cmd: OpenMP, Release, default options)
# run the whole chain in turn, on 6 workers, one per performance core
# (logical CPUs 12, 14, 16, 18, 10, 0). Every deck must end with exit code 0
# and norm_end; its spectra and PRINT are kept per deck.
#
#   powershell -NoProfile -ExecutionPolicy Bypass -File C:\temp\swan-speed-1117\columbia_2026_11_24.ps1 -Rounds 2

param([int] $Rounds = 2)
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
Add-Type -Namespace Swan -Name Power2 -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint flags);'
[void][Swan.Power2]::SetThreadExecutionState([uint32]'0x80000001')   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

$progs = [ordered]@{
    fork     = Join-Path $root 'm1124\build-omp\bin\swan.exe'
    upstream = 'C:\temp\swanuvgl\build_O3_omp\bin\swan.exe'
}
$deckDir = Join-Path $root 'decks-cr'
$out = Join-Path $root 'results-cr1124'
New-Item -ItemType Directory -Force -Path $out | Out-Null
$chain = Get-Content (Join-Path $deckDir 'chain.txt') | Where-Object { $_ -ne '' }
$mask = '{0:X}' -f ((1 -shl 12) -bor (1 -shl 14) -bor (1 -shl 16) -bor (1 -shl 18) -bor (1 -shl 10) -bor (1 -shl 0))
$env:OMP_NUM_THREADS = '6'
$env:PATH = "C:\msys64\ucrt64\bin;$env:PATH"
$rows = @()
for ($r = 1; $r -le $Rounds; $r++) {
    foreach ($name in $progs.Keys) {
        $work = Join-Path $out "$name-r$r"
        if (Test-Path $work) { Remove-Item -Recurse -Force $work }
        New-Item -ItemType Directory -Force -Path $work | Out-Null
        Copy-Item -Recurse -Path (Join-Path $deckDir '*') -Destination $work
        $spec = Join-Path $work 'spectra'
        New-Item -ItemType Directory -Force -Path $spec | Out-Null
        $total = 0.0
        foreach ($deck in $chain) {
            foreach ($f in 'norm_end', 'PRINT', 'Errfile', 'valpt.sp1') { Remove-Item -ErrorAction SilentlyContinue (Join-Path $work $f) }
            Copy-Item (Join-Path $work "prep_$deck") (Join-Path $work 'INPUT') -Force
            $sw = [Diagnostics.Stopwatch]::StartNew()
            cmd /c "cd /d `"$work`" && start `"`" /wait /b /affinity $mask `"$($progs[$name])`" > swan-stdout.txt 2>&1"
            $exit = $LASTEXITCODE
            $sw.Stop()
            if ($exit -ne 0 -or -not (Test-Path (Join-Path $work 'norm_end')) -or -not (Test-Path (Join-Path $work 'valpt.sp1'))) {
                throw "$name round $r $deck failed (exit $exit)"
            }
            Copy-Item (Join-Path $work 'valpt.sp1') (Join-Path $spec ($deck -replace '\.swn$', '.sp1'))
            Copy-Item (Join-Path $work 'PRINT') (Join-Path $spec ($deck -replace '\.swn$', '.print'))
            $total += $sw.Elapsed.TotalSeconds
            $rows += [pscustomobject]@{ program = $name; round = $r; deck = $deck; seconds = [math]::Round($sw.Elapsed.TotalSeconds, 3) }
        }
        Write-Host ("{0} round {1}: {2:N1} s for {3} decks" -f $name, $r, $total, $chain.Count)
        $rows | Export-Csv (Join-Path $out 'runs.csv') -NoTypeInformation
    }
}
Write-Host 'ALL DONE'
