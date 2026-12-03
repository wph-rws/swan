/*
 * Software prefetch for the sweep of SWAN.
 *
 * A visit of a grid point first reads the spectrum of that point (AC2,
 * 3.6 kB on a grid of 36 directions and 25 frequencies) and of its upwind
 * neighbours. All spectra together are far larger than the caches, so
 * these reads come from main memory, and the processor waits for them:
 * about a seventh of the run time of the Voordelta deck on one core
 * (VTune, 3 December 2026). The point that the sweep visits next is known
 * in advance, so the sweep asks here for its data while the present point
 * is still computing.
 *
 * Fortran has no prefetch statement, so this is the one routine in C. It
 * changes no value. A compiler without __builtin_prefetch gets a routine
 * that does nothing.
 */
#include <stddef.h>
#include <stdint.h>

void swan_prefetch_range(const void *addr, size_t nbytes)
{
#if defined(__GNUC__) || defined(__clang__)
    const char *p = (const char *)((uintptr_t)addr & ~(uintptr_t)63);
    const char *end = (const char *)addr + nbytes;
    for (; p < end; p += 64) {
        __builtin_prefetch(p, 0, 2);
    }
#else
    (void)addr;
    (void)nbytes;
#endif
}
