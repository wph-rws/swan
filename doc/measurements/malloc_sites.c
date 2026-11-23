/*
 * Counts the requests for memory of a program and says which lines of the
 * program make them. Under Linux it is loaded in front of the C library, so
 * the program itself needs no change:
 *
 *   gcc -O2 -shared -fPIC -o malloc_sites.so malloc_sites.c -ldl -lpthread
 *   LD_PRELOAD=$PWD/malloc_sites.so /path/to/swan.exe
 *
 * At the end of the run it prints the totals on standard error and writes
 * malloc_sites.txt in the working directory: one line for every place in
 * the program that asked more than 1000 times, with the number of requests,
 * how many of them were of 16 KB or more, the mean size in bytes, the
 * address of the place inside its file, and the file. The busiest places
 * come from
 *
 *   sort -rn malloc_sites.txt | head
 *
 * and "addr2line -f -e swan.exe 0xADDRESS" turns an address into a routine,
 * and into a file and line when the program was built with -g (add
 * -DCMAKE_Fortran_FLAGS=-g to a Release build; the lines of an optimised
 * program are approximate).
 *
 * Why it is here: gfortran takes every automatic array and every array
 * temporary from the heap, at every call of the routine. A local array with
 * an element for every grid point, in a routine that runs once for every
 * grid point, then costs a request the size of the grid at every visit.
 * Under Windows all threads of a program share one lock for such requests.
 * See benchmarks/speed-vs-upstream.md, "The array that was made at every
 * visit".
 */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define SLOTS 65536
#define LARGE 16368

static void *(*real_malloc)(size_t);
static uintptr_t place[SLOTS];
static unsigned long requests[SLOTS], large[SLOTS], bytes[SLOTS];
static unsigned long all_requests, all_large, all_bytes;
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;

void *malloc(size_t size)
{
    if (!real_malloc) real_malloc = dlsym(RTLD_NEXT, "malloc");
    uintptr_t from = (uintptr_t)__builtin_return_address(0);

    pthread_mutex_lock(&lock);
    unsigned slot = (unsigned)((from * 2654435761u) % SLOTS);
    while (place[slot] && place[slot] != from) slot = (slot + 1) % SLOTS;
    place[slot] = from;
    requests[slot]++;
    bytes[slot] += size;
    all_requests++;
    all_bytes += size;
    if (size >= LARGE) { large[slot]++; all_large++; }
    pthread_mutex_unlock(&lock);

    return real_malloc(size);
}

__attribute__((destructor)) static void report(void)
{
    fprintf(stderr, "requests for memory: %lu, of 16 KB or more: %lu, bytes asked for: %lu\n",
            all_requests, all_large, all_bytes);
    FILE *out = fopen("malloc_sites.txt", "w");
    if (!out) return;
    for (unsigned slot = 0; slot < SLOTS; slot++) {
        Dl_info info;
        if (requests[slot] <= 1000 || !dladdr((void *)place[slot], &info)) continue;
        fprintf(out, "%lu %lu %lu 0x%lx %s\n", requests[slot], large[slot], bytes[slot] / requests[slot],
                (unsigned long)(place[slot] - (uintptr_t)info.dli_fbase), info.dli_fname);
    }
    fclose(out);
}
