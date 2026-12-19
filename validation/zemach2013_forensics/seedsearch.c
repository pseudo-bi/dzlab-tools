/* Exhaustive search for the 32-bit srand() seed of a Perl rand() stream.
 *
 * Perl on Linux (drand48 before 5.20, Perl_drand48 afterwards; same generator):
 *   srand(s):      X0 = (s << 16) | 0x330E            (only the low 32 bits of s)
 *   rand() call j: X_{j+1} = (a * X_j + c) mod 2^48,   value = X_{j+1} / 2^48
 *   int rand $n  = floor(value * n) = (X_{j+1} * n) >> 48
 * X_{j+1} = A_j * X0 + C_j (mod 2^48), so for a fixed observation
 *   X = (A_j << 16) * s + (A_j * 0x330E + C_j)   (mod 2^48)
 * which 64-bit wrap-around arithmetic computes exactly in its low 48 bits.
 *
 * Input: lines "call n observed" (0-based call index within the stream, number
 * of candidates, observed choice).  Seeds whose first-M observations contain at
 * most E mismatches are rescored on all observations and printed.
 *
 *   seedsearch OBS [M=64] [E=6] [threads]
 */
#include <inttypes.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

#define MASK ((1ULL << 48) - 1)
static const uint64_t A = 0x5DEECE66DULL, C = 0xB;

typedef struct { uint64_t mul, add; uint32_t n, k; long call; } obs_t;

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: seedsearch OBS [M] [E] [threads]\n"); return 2; }
    int M = argc > 2 ? atoi(argv[2]) : 64, E = argc > 3 ? atoi(argv[3]) : 6;
    if (argc > 4) omp_set_num_threads(atoi(argv[4]));
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 1; }
    size_t cap = 1 << 16, no = 0;
    obs_t *o = malloc(cap * sizeof *o);
    long call; unsigned n, k;
    while (fscanf(f, "%ld %u %u", &call, &n, &k) == 3) {
        if (no == cap) o = realloc(o, (cap *= 2) * sizeof *o);
        o[no].call = call; o[no].n = n; o[no].k = k; no++;
    }
    fclose(f);
    /* affine coefficients of X_{call+1} as a function of X0, by repeated squaring */
    for (size_t i = 0; i < no; i++) {
        uint64_t steps = (uint64_t)o[i].call + 1;
        uint64_t am = 1, cm = 0, ab = A, cb = C;     /* result map and base map */
        while (steps) {
            if (steps & 1) { cm = (ab * cm + cb) & MASK; am = (ab * am) & MASK; }
            cb = (ab * cb + cb) & MASK; ab = (ab * ab) & MASK;
            steps >>= 1;
        }
        o[i].mul = (am << 16) & MASK;
        o[i].add = (am * 0x330EULL + cm) & MASK;
    }
    if ((size_t)M > no) M = (int)no;
    fprintf(stderr, "%zu observations, screening on first %d with <= %d mismatches\n", no, M, E);
    long found = 0;
#pragma omp parallel for schedule(dynamic, 1 << 16) reduction(+:found)
    for (int64_t s = 0; s < (1LL << 32); s++) {
        int mis = 0;
        for (int i = 0; i < M; i++) {
            uint64_t x = (o[i].mul * (uint64_t)s + o[i].add) & MASK;
            if (((x * o[i].n) >> 48) != o[i].k && ++mis > E) break;
        }
        if (mis > E) continue;
        long tot = 0;
        for (size_t i = 0; i < no; i++) {
            uint64_t x = (o[i].mul * (uint64_t)s + o[i].add) & MASK;
            tot += ((x * o[i].n) >> 48) != o[i].k;
        }
#pragma omp critical
        printf("seed %" PRId64 " mismatches_first_%d %d mismatches_all %ld of %zu\n", s, M, mis, tot, no);
        found++;
    }
    fprintf(stderr, "%ld candidate seeds\n", found);
    return 0;
}
