# Times one deck with several tile sizes of the OpenMP wavefront (SWAN_TILE),
# on the performance cores, in a new random order per repetition, and writes
# per run: repetition, threads, tile, seconds, hashes of the .blk output.
# Needs a build of the probe commit 23ace1f (branch probe-tile-size), which
# reads the tile size from SWAN_TILE; "def" leaves it unset. Call it with
# powershell -Command, not -File, so that the lists arrive as arrays.
param([string]$Exe, [string]$Deck, [int[]]$Threads=@(4,6), [string[]]$Tiles=@('def','3','4','5','6','8'), [int]$Reps=5, [string]$Out)
$ErrorActionPreference = 'Stop'
$env:PATH = "C:\msys64\ucrt64\bin;$env:PATH"
$pc = @(12,14,16,18,10,0)
$rows = @()
for ($r = 1; $r -le $Reps; $r++) {
  foreach ($t in $Threads) {
    $order = $Tiles | Sort-Object { Get-Random }
    foreach ($tile in $order) {
      $dir = "C:\temp\swan-win\tiles\run_${t}_$tile"
      if (Test-Path $dir) { Remove-Item -Recurse -Force $dir }
      New-Item -ItemType Directory -Path $dir | Out-Null
      Copy-Item -Recurse "$Deck\*" $dir
      $mask = [int64]0; foreach ($c in $pc[0..($t-1)]) { $mask = $mask -bor ([int64]1 -shl $c) }
      $env:OMP_NUM_THREADS = "$t"
      if ($tile -eq 'def') { Remove-Item Env:SWAN_TILE -ErrorAction SilentlyContinue } else { $env:SWAN_TILE = $tile }
      $sw = [Diagnostics.Stopwatch]::StartNew()
      cmd /c ("cd /d `"$dir`" && start `"`" /wait /b /affinity {0:X} `"$Exe`" > out.txt 2>&1" -f $mask)
      $sw.Stop()
      $h = (Get-ChildItem $dir -Recurse -Filter *.blk | Sort-Object Name | ForEach-Object { (Get-FileHash $_.FullName -Algorithm SHA256).Hash.Substring(0,12) }) -join ','
      $line = "{0} {1} {2} {3:N3} {4}" -f $r, $t, $tile, $sw.Elapsed.TotalSeconds, $h
      Write-Output $line
      Add-Content -Path $Out -Value $line
    }
  }
}
