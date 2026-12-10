#!/bin/bash
# Speed test of two SWAN programs on four real-world models.
#
# Every run of a model is timed with each program in turn, on each thread
# count, so that a change in the load of the machine hits both programs.
# Only bash, awk and coreutils are needed.
#
#   ./run_speed.sh                       everything: fork and upstream, 1 4 8 16 threads, 1 round
#   ./run_speed.sh -t "1 16" -m sorp     a subset
#   ./run_speed.sh -r 3                  three rounds (the summary gives the median)
#   ./run_speed.sh -c 21                 Columbia River with all 21 hours (default: the first 3)
#   ./run_speed.sh -p fork               one program
#   ./run_speed.sh -b none               no thread pinning (default: OMP_PLACES=cores, OMP_PROC_BIND=close)
#
# Models: sorp (Eastern Scheldt, stationary, curvilinear), columbia (Columbia
# River, 21 hours of 4 nested stationary decks = 84 runs), prico (La Parguera,
# Puerto Rico, 12 hours nonstationary, curvilinear), voordelta (unstructured
# mesh of 114,426 vertices, stationary).
#
# Results go to results/<date-time>/: runs.csv (one line per run),
# summary.txt (medians, fork against upstream, scaling over threads, checks),
# machine.txt, and the output files of each run under output/.

set -u
ROOT=$(cd "$(dirname "$0")" && pwd)
PROGRAMS="fork upstream"
THREADS="1 4 8 16"
MODELS="sorp columbia prico voordelta"
ROUNDS=1
CR_HOURS=3
BIND=cores
KEEP=0

usage() { sed -n '2,24p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }
while getopts "p:t:m:r:c:b:kh" opt; do
    case $opt in
    p) PROGRAMS=$OPTARG ;;
    t) THREADS=$OPTARG ;;
    m) MODELS=$OPTARG ;;
    r) ROUNDS=$OPTARG ;;
    c) CR_HOURS=$OPTARG ;;
    b) BIND=$OPTARG ;;
    k) KEEP=1 ;;
    h) usage 0 ;;
    *) usage 2 ;;
    esac
done

for P in $PROGRAMS; do
    if [ ! -x "$ROOT/bin/$P/swan" ]; then
        chmod +x "$ROOT/bin/$P/swan" 2>/dev/null
        [ -x "$ROOT/bin/$P/swan" ] || { echo "no program bin/$P/swan" >&2; exit 2; }
    fi
done
for M in $MODELS; do
    [ -d "$ROOT/models/$M" ] || { echo "no model models/$M" >&2; exit 2; }
done

if [ "$BIND" = "cores" ]; then
    export OMP_PLACES=cores OMP_PROC_BIND=close
else
    unset OMP_PLACES OMP_PROC_BIND
fi

STAMP=$(date '+%Y%m%d-%H%M%S')-$$
OUT="$ROOT/results/$STAMP"
mkdir -p "$OUT"
CSV="$OUT/runs.csv"
echo "program,model,threads,round,seconds,status,load1,fingerprint,max_diff_reference,iterations" > "$CSV"

{
    echo "date: $(date '+%Y-%m-%d %H:%M:%S')"
    echo "host: $(hostname)"
    echo "kernel: $(uname -r)"
    echo "programs: $PROGRAMS"
    for P in $PROGRAMS; do echo "  $P: $(cat "$ROOT/bin/$P/VERSION" 2>/dev/null)"; done
    echo "threads: $THREADS"
    echo "models: $MODELS"
    echo "rounds: $ROUNDS"
    echo "columbia hours: $CR_HOURS"
    echo "binding: OMP_PLACES=${OMP_PLACES:-unset} OMP_PROC_BIND=${OMP_PROC_BIND:-unset}"
    echo
    lscpu 2>/dev/null
    echo
    free -g 2>/dev/null
    echo
    echo "processes using more than 5% CPU at the start:"
    ps -eo pcpu,user,comm --sort=-pcpu 2>/dev/null | awk 'NR == 1 || $1 > 5'
} > "$OUT/machine.txt"

# Output files that are compared, per model.
outputs() {
    case $1 in
    sorp) echo "dat/uitvoerpunten.tab dat/uitvoerpunten.sp1" ;;
    columbia) (cd "$2" && ls spectra/*.sp1 2>/dev/null) ;;
    prico) echo "hs.blk p.tbl" ;;
    voordelta) echo "voordelta_hs.blk voordelta_sites.tbl" ;;
    esac
}

# Largest absolute difference over all numbers in two text files, line by
# line and field by field; ROWS when the files differ in length.
maxdiff() {
    awk '
        function isnum(s) { return s ~ /^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([Ee][-+]?[0-9]+)?$/ }
        FNR == 1 { f++ }
        f == 1 { n1 = FNR; for (i = 1; i <= NF; i++) a[FNR, i] = $i; next }
        {
            n2 = FNR
            for (i = 1; i <= NF; i++) {
                if (isnum($i) && isnum(a[FNR, i])) {
                    d = $i - a[FNR, i]; if (d < 0) d = -d
                    if (d > m) m = d
                }
            }
        }
        END { if (n1 != n2) print "ROWS"; else printf "%.6g\n", m + 0 }' "$1" "$2"
}

LOGFILE="$OUT/progress.log"
log() { echo "$*" | tee -a "$LOGFILE"; }

run_one() {
    local P=$1 M=$2 T=$3 R=$4
    local EXE="$ROOT/bin/$P/swan"
    local WORK="$OUT/work/$P-$M-t$T-r$R"
    local KEEPDIR="$OUT/output/$P/$M/t$T-r$R"
    local LOAD STATUS=ok SECONDS_RUN T0 T1 CODE ITER=0
    rm -rf "$WORK"; mkdir -p "$WORK" "$KEEPDIR"
    cp -r "$ROOT/models/$M/." "$WORK/"
    LOAD=$(awk '{ print $1 }' /proc/loadavg)
    export OMP_NUM_THREADS=$T
    if [ "$M" = "columbia" ]; then
        mkdir -p "$WORK/spectra"
        SECONDS_RUN=0
        local NDECKS=$((CR_HOURS * 4)) DECK I=0
        while read -r DECK; do
            [ -n "$DECK" ] || continue
            I=$((I + 1)); [ $I -le $NDECKS ] || break
            rm -f "$WORK/norm_end" "$WORK/PRINT" "$WORK/Errfile" "$WORK/valpt.sp1"
            cp "$WORK/prep_$DECK" "$WORK/INPUT"
            T0=$(date +%s.%N)
            (cd "$WORK" && "$EXE" > screen.log 2>&1)
            CODE=$?
            T1=$(date +%s.%N)
            SECONDS_RUN=$(awk -v s="$SECONDS_RUN" -v a="$T0" -v b="$T1" 'BEGIN { printf "%.3f", s + b - a }')
            if [ $CODE -ne 0 ] || [ ! -f "$WORK/norm_end" ] || [ ! -f "$WORK/valpt.sp1" ]; then
                STATUS="failed-$DECK-exit$CODE"
                cp "$WORK/PRINT" "$KEEPDIR/${DECK%.swn}.print" 2>/dev/null
                cp "$WORK/screen.log" "$KEEPDIR/${DECK%.swn}.screen" 2>/dev/null
                break
            fi
            ITER=$((ITER + $(grep -c "accuracy OK" "$WORK/PRINT")))
            cp "$WORK/valpt.sp1" "$WORK/spectra/${DECK%.swn}.sp1"
        done < "$ROOT/models/columbia/chain.txt"
    else
        T0=$(date +%s.%N)
        (cd "$WORK" && "$EXE" > screen.log 2>&1)
        CODE=$?
        T1=$(date +%s.%N)
        SECONDS_RUN=$(awk -v a="$T0" -v b="$T1" 'BEGIN { printf "%.3f", b - a }')
        [ -f "$WORK/PRINT" ] && ITER=$(grep -c "accuracy OK" "$WORK/PRINT")
        if [ $CODE -ne 0 ] || [ ! -f "$WORK/norm_end" ]; then STATUS="failed-exit$CODE"; fi
    fi
    [ -f "$WORK/Errfile" ] && [ "$STATUS" = ok ] && STATUS=ok-errfile
    cp "$WORK/PRINT" "$KEEPDIR/PRINT" 2>/dev/null
    cp "$WORK/screen.log" "$KEEPDIR/screen.log" 2>/dev/null
    [ -f "$WORK/Errfile" ] && cp "$WORK/Errfile" "$KEEPDIR/Errfile"

    local FP=missing DIFF=none F WORST=0 D
    local FILES
    FILES=$(outputs "$M" "$WORK")
    if [ -n "$FILES" ]; then
        FP=$( (cd "$WORK" && for F in $FILES; do cat "$F" 2>/dev/null || echo "missing $F"; done) | sha256sum | cut -c1-16)
        for F in $FILES; do
            mkdir -p "$KEEPDIR/$(dirname "$F")"
            cp "$WORK/$F" "$KEEPDIR/$F" 2>/dev/null
        done
        if [ -d "$ROOT/reference/$P/$M" ]; then
            for F in $FILES; do
                [ -f "$ROOT/reference/$P/$M/$F" ] || continue
                if [ -f "$WORK/$F" ]; then
                    D=$(maxdiff "$ROOT/reference/$P/$M/$F" "$WORK/$F")
                else
                    D=MISSING
                fi
                if [ "$D" = ROWS ] || [ "$D" = MISSING ]; then WORST=$D; break; fi
                WORST=$(awk -v a="$WORST" -v b="$D" 'BEGIN { print (b > a ? b : a) }')
            done
            DIFF=$WORST
        fi
    fi
    [ $KEEP -eq 1 ] || rm -rf "$WORK"
    echo "$P,$M,$T,$R,$SECONDS_RUN,$STATUS,$LOAD,$FP,$DIFF,$ITER" >> "$CSV"
    log "$(date '+%H:%M:%S')  $P  $M  $T threads  round $R:  $SECONDS_RUN s  $STATUS  (load before $LOAD, iterations $ITER, largest difference from reference $DIFF)"
}

log "SWAN speed test, results in $OUT"
for R in $(seq 1 "$ROUNDS"); do
    for M in $MODELS; do
        for T in $THREADS; do
            # The order of the programs alternates from round to round.
            if [ $((R % 2)) -eq 1 ]; then ORDER=$PROGRAMS; else ORDER=$(echo $PROGRAMS | awk '{ for (i = NF; i > 0; i--) printf "%s ", $i }'); fi
            for P in $ORDER; do
                run_one "$P" "$M" "$T" "$R"
            done
        done
    done
done
[ $KEEP -eq 1 ] || rm -rf "$OUT/work"

# Summary: median time per program, model and thread count; fork against
# upstream; each program against itself on its fewest threads; and whether
# the output is the same at every thread count.
awk -F, -v threads="$THREADS" -v models="$MODELS" -v programs="$PROGRAMS" '
    function median(key,   n, i, j, t, v) {
        n = cnt[key]; if (n == 0) return ""
        for (i = 1; i <= n; i++) v[i] = val[key, i]
        for (i = 2; i <= n; i++) { t = v[i]; j = i - 1; while (j > 0 && v[j] > t) { v[j + 1] = v[j]; j-- } v[j + 1] = t }
        return (n % 2) ? v[(n + 1) / 2] : (v[n / 2] + v[n / 2 + 1]) / 2
    }
    NR == 1 { next }
    {
        key = $1 SUBSEP $2 SUBSEP $3
        if ($6 ~ /^ok/) { cnt[key]++; val[key, cnt[key]] = $5 } else failed++
        fps[$1 SUBSEP $2, $8] = 1
        if ($9 != "none" && $9 != "") { if ($9 == "ROWS" || $9 == "MISSING") worst[$1 SUBSEP $2] = $9
            else if (worst[$1 SUBSEP $2] !~ /ROWS|MISSING/ && $9 + 0 > worst[$1 SUBSEP $2] + 0) worst[$1 SUBSEP $2] = $9 }
        if (!($1 SUBSEP $2 SUBSEP "seenref" in worst) && $9 != "none") worst[$1 SUBSEP $2 SUBSEP "seenref"] = 1
        if ($7 + 0 > maxload) maxload = $7 + 0
    }
    END {
        nt = split(threads, T, " "); nm = split(models, M, " "); np = split(programs, P, " ")
        printf "Median wall-clock time in seconds per run (Columbia: sum of its decks).\n\n"
        printf "%-10s %7s", "model", "threads"
        for (p = 1; p <= np; p++) printf " %12s", P[p]
        if (np == 2) printf " %14s", P[2] "/" P[1]
        for (p = 1; p <= np; p++) printf " %14s", P[p] " speed-up"
        printf "\n"
        for (m = 1; m <= nm; m++) for (t = 1; t <= nt; t++) {
            printf "%-10s %7s", M[m], T[t]
            for (p = 1; p <= np; p++) { s[p] = median(P[p] SUBSEP M[m] SUBSEP T[t]); printf " %12s", (s[p] == "" ? "-" : sprintf("%.1f", s[p])) }
            if (np == 2) printf " %14s", (s[1] > 0 && s[2] > 0 ? sprintf("%.2fx", s[2] / s[1]) : "-")
            for (p = 1; p <= np; p++) { b = median(P[p] SUBSEP M[m] SUBSEP T[1]); printf " %14s", (b > 0 && s[p] > 0 ? sprintf("%.2fx", b / s[p]) : "-") }
            printf "\n"
        }
        printf "\n(\"speed-up\" is against the same program on %s thread(s).)\n\n", T[1]
        printf "Output checks per program and model:\n"
        for (p = 1; p <= np; p++) for (m = 1; m <= nm; m++) {
            n = 0; for (k in fps) { split(k, q, SUBSEP); if (q[1] == P[p] && q[2] == M[m]) n++ }
            if (n == 0) continue
            w = worst[P[p] SUBSEP M[m]]
            printf "  %-9s %-10s %d distinct output fingerprint(s) over all thread counts and rounds%s; largest difference from the stored reference: %s\n",
                P[p], M[m], n, (n == 1 ? " (same output at every thread count)" : ""), ((P[p] SUBSEP M[m] SUBSEP "seenref") in worst ? (w == "" ? "0" : w) : "no reference")
        }
        printf "\nFailed runs: %d.  Highest 1-minute load average before a run: %.2f.\n", failed, maxload
    }' "$CSV" | tee "$OUT/summary.txt"
log "Done. Results in $OUT"
