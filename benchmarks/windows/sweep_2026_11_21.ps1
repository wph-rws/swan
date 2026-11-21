# The timing series of 21 November 2026 (benchmarks/speed-vs-upstream.md,
# "Work taken out on 21 November 2026"). Run under Windows with nothing else
# running:
#
#   powershell -NoProfile -ExecutionPolicy Bypass -Command "& 'C:\temp\swan-speed-1117\sweep_2026_11_21.ps1'"
#
# It expects, beside this script:
#
#   c4\, p3\, g\, p1\, p2\, base\, e68\
#                      one directory per source state, each with
#                      build-omp\bin\swan.exe and build-ser\bin\swan.exe
#   c3\src            a copy of the repository, for speed_vs_upstream.ps1
#   decks\voordelta, decks\sorp    the decks forced to eight iterations
#   decks\unstruc     the unstructured Voordelta example on a mesh of 500 m
#                      (generate_mesh.py --spacing 500), eight iterations
#   decks\st6         examples\source_terms_st6 as it is
#
# and upstream in C:\temp\swanuvgl (a path without a hyphen), built at -O3
# with OpenMP and -fno-ivopts -fno-ipa-cp-clone in build_O3_omp.
#
# The source states are: c4 = 0ec1db1 (the Fortran sources of 51fa9a9),
# p3 = eac0131, base = 4ea92ec, e68 = e68e9be, g = 268fcaf (a first form of
# the work, which did not go in), p1 = an earlier state of p3 and p2 = p1
# with a counter per row for the waiting in the OpenMP sweep (the patch
# is windows\row_counter.patch), which did not go in either.
# Every program was built with gfortran 16.2 of MSYS2 (ucrt64), CMake and
# Ninja: -DCMAKE_BUILD_TYPE=Release, with -DOPENMP=ON for build-omp.
#
# benchmarks\windows\collect_results.py gathers the summaries into
# results\series-2026-11-21.json.

$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$script = Join-Path $root 'c3\src\benchmarks\windows\speed_vs_upstream.ps1'
$cpus = @(12, 14, 16, 18, 10, 0)
$out = Join-Path $root 'results'

function Exe($state, $kind) {
    if ($state -eq 'uvgl') { return "C:\temp\swanuvgl\build_O3_omp\bin\swan.exe" }
    return (Join-Path $root "$state\build-$kind\bin\swan.exe")
}
# One series: two programs in turn on the same logical CPUs.
function Pair($before, $after, $deck, $blocks, $table, $workers, $reps, $kind) {
    $label = "$deck-$before-$after-$kind"
    & $script -CpuList $cpus -ResidualRounds 0 -DeckFile 'INPUT' `
        -DeckDir (Join-Path $root "decks\$deck") -BlockFiles $blocks -TableFile $table `
        -Repetitions $reps -Workers $workers `
        -ForkExe (Exe $after $kind) -UpstreamExe (Exe $before $kind) `
        -Label $label -OutDir (Join-Path $out $label)
}

$v = @('voordelta_hs.blk', 'voordelta_depth.blk'), 'voordelta_sites.tbl'
$s = @('hs.blk', 'p.sp1'), 'p.tbl'
$t = @('st6_testpoints_sources.spc', 'st6_testpoints.tbl'), 'st6_testpoints.tbl'
$all = @(1, 2, 4, 6)

# before and after
Pair c4 p3 voordelta $v[0] $v[1] $all 15 'omp'
Pair c4 p3 sorp $s[0] $s[1] $all 15 'omp'
Pair c4 p3 unstruc $v[0] $v[1] $all 15 'omp'
Pair c4 p3 voordelta $v[0] $v[1] @(1) 7 'ser'
Pair c4 p3 sorp $s[0] $s[1] @(1) 7 'ser'
Pair c4 p3 unstruc $v[0] $v[1] @(1) 7 'ser'

# against the first form of the work
Pair p3 g voordelta $v[0] $v[1] $all 15 'omp'
Pair p3 g sorp $s[0] $s[1] $all 15 'omp'
Pair p3 g unstruc $v[0] $v[1] $all 15 'omp'

# ST6 changes its output, so the check "all runs give the same answer" of
# these two series compares two different programs and says False.
Pair c4 p3 st6 $t[0] $t[1] @(1) 7 'ser'
Pair c4 p3 st6 $t[0] $t[1] @(1) 15 'omp'

# upstream and the earlier states of the fork against 51fa9a9
foreach ($b in @('base', 'e68', 'uvgl')) {
    Pair $b c4 voordelta $v[0] $v[1] $all 9 'omp'
    Pair $b c4 sorp $s[0] $s[1] $all 9 'omp'
    Pair $b c4 st6 $t[0] $t[1] @(1) 7 'omp'
    Pair $b c4 unstruc $v[0] $v[1] $all 5 'omp'
}

# the counter per row against the flag per grid point
Pair p1 p2 voordelta $v[0] $v[1] $all 15 'omp'
Pair p1 p2 sorp $s[0] $s[1] $all 15 'omp'
Write-Output 'ALL DONE'
