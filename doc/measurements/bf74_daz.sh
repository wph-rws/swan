#!/bin/sh
# BF-74: DIFPAR read the integer obstacle flags CROSS as REAL. A flag read as a
# real is a subnormal number; with DAZ (subnormal input read as zero) every
# obstacle looks like no obstacle.
#
# Usage: bf74_daz.sh UPSTREAM_SWAN_EXE FORK_SWAN_EXE WORKDIR
#
# 1. A small program passes the flags 3 and 0 to a REAL dummy, built with
#    gfortran-16 and, if available, with ifx (whose -O2 switches DAZ on).
# 2. Both SWAN executables run examples/diffraction with a breakwater added,
#    once as they are and once with DAZ (only DAZ, not flush-to-zero)
#    switched on by a preloaded library,
#    and also without the obstacle and without DIFFRACTION as controls.
#    The script prints the largest difference in Hs between the two runs.
set -eu
UP=$(readlink -f "$1"); FORK=$(readlink -f "$2"); WORK=$3
REPO=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$WORK"; WORK=$(cd "$WORK" && pwd); cd "$WORK"

cat > daz.c <<'EOF'
#include <xmmintrin.h>
__attribute__((constructor)) static void set_daz(void) { _mm_setcsr(_mm_getcsr() | 0x0040); }
EOF
gcc -shared -fPIC -O2 daz.c -o libdaz.so

cat > flag.f90 <<'EOF'
program flag
   implicit none
   interface
      subroutine look(c, n)
         integer, intent(in) :: n
         integer, intent(in) :: c(n)
      end subroutine
   end interface
   call look([3, 0], 2)
end program
subroutine look(c, n)
   implicit none
   integer, intent(in) :: n
   real, intent(in) :: c(n)
   print '(a,l2,a,l2)', ' flag 3 read as zero:', c(1) .eq. 0., ',  flag 0 read as zero:', c(2) .eq. 0.
end subroutine
EOF
gfortran-16 -O2 -w flag.f90 -o flag_gfortran && { echo "gfortran-16 -O2:"; ./flag_gfortran; }
if command -v ifx >/dev/null 2>&1; then
   ifx -O2 flag.f90 -o flag_ifx 2>/dev/null && { echo "ifx -O2:"; ./flag_ifx; }
fi

OBST='OBSTACLE TRANS 0.0 REFL 0.0 LINE 1000. 300. 1000. 1000.'
run() { # exe variant mode
   d="$WORK/$(basename "$(dirname "$(dirname "$1")")")-$2-$3"
   rm -rf "$d"; mkdir -p "$d"; cp "$REPO/examples/diffraction/bottom.bot" "$d/"
   case $2 in
      obst)   sed "s#^GEN3 KOMEN#$OBST\nGEN3 KOMEN#" "$REPO/examples/diffraction/diffraction.swn" ;;
      nodif)  sed -e "s#^GEN3 KOMEN#$OBST\nGEN3 KOMEN#" -e 's#^DIFFRAC .*#$ no diffraction#' \
                 "$REPO/examples/diffraction/diffraction.swn" ;;
      noobst) cat "$REPO/examples/diffraction/diffraction.swn" ;;
   esac > "$d/INPUT"
   if [ "$3" = daz ]; then (cd "$d" && LD_PRELOAD="$WORK/libdaz.so" "$1" >/dev/null 2>&1)
   else (cd "$d" && "$1" >/dev/null 2>&1); fi
   echo "$d/diffraction_hs.blk"
}
for exe in "$UP" "$FORK"; do
   for v in obst noobst nodif; do
      a=$(run "$exe" $v plain); b=$(run "$exe" $v daz)
      python3 - "$a" "$b" "$exe" $v <<'EOF'
import sys
a = [float(x) for x in open(sys.argv[1]).read().split()]
b = [float(x) for x in open(sys.argv[2]).read().split()]
if len(a) != len(b) or len(a) != 231:
    sys.exit(f"{sys.argv[3]} {sys.argv[4]}: {len(a)} and {len(b)} values, expected 231 each")
d = [abs(x - y) for x, y in zip(a, b)]
print(f"{sys.argv[3]} {sys.argv[4]:7s}: max |dHs| {max(d):.4f} m, points > 1 mm: {sum(x > 1e-3 for x in d)} of {len(d)}")
EOF
   done
done
