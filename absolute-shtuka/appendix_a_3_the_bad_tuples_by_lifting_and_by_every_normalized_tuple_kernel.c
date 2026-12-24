/* Checks Proposition A.3.8 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
   doi:10.5281/zenodo.25584453.

    The statement. A six-tuple mu of units modulo n is bad when no signing is zero-sum-free, that is, when for every
   s in {+1, -1}^6 some non-empty set J of places has sum over j in J of s_j mu_j = 0 modulo n (Definition A.3.3).
   Bad six-tuples exist modulo every prime from 3 to 31, modulo 2, 4, 8 and 16, and modulo 9, 27 and 25, in the
   numbers of Table A.2; none exists modulo any prime from 37 to 211, nor modulo 32, 81, 125, 49, 121, 169, 289, 361,
   529, 841 or 961 (Proposition A.3.8). This kernel decides every prime from 5 to 211, the powers of 2, 3 and 5, the
   moduli 49 and 121, and the six squares from 169 to 961, these both by lifting and by visiting every normalized
   tuple.

   The method. Units modulo a power of 2 are the odd residues. Badness is invariant under permutation, sign change of
   any entry and scaling by a unit, so it does not depend on the sign convention of the letter. Normalized tuples are
   (1, a2, ..., a6), a2 <= ... <= a6 unit representatives up to sign, that is units x with x <= n - x (1 to (n-1)/2
   for n odd; odd x < n/2 for n = 2^k >= 4; 1 for n = 2); there are C(h+4, 5) of them, h the number of
   representatives. The number of all bad tuples is phi(n) times the sum, over the bad normalized tuples, of the
   product of the sign multiplicities of a2 to a6 times 5! divided by the product of the factorials of the runs.
   Integer arithmetic only, with 128-bit counters.

   Modes. direct N [OUT]: every normalized tuple modulo N, depth first; each live prefix signing (first sign +)
   carries its list of non-empty signed sub-sums, and the last entry a is bad exactly when a and -a lie in every live
   list of the five-entry prefix. lift N P IN [OUT [PART NPARTS]]: the normalized tuples modulo N whose reduction
   modulo M = N/P is one of the bad normalized tuples listed in IN (Lemma A.3.4(ii)); each lift is tested against the
   relations modulo M of its reduction only. brutenorm N [OUT]: every normalized tuple modulo N by the plain test of
   all 64 signings and all 63 sub-sums, a check of the two fast modes. brutefull N: every ordered tuple of units, by
   the plain test, a check of the number of all bad tuples. Each run prints one line: the mode, the modulus, the
   normalized tuples visited and their expected number, the bad normalized tuples, the bad tuples in all, the number
   of all tuples, the seconds and the first examples; OUT receives the bad normalized tuples, one per line. The
   kernel prints; the comparison with Table A.2 is made by reading its output.

       Compile: cc -O2 -Wall -Wextra -o appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.c
       Usage:   ./appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel direct 211 bad_mod_211.txt
                ./appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel lift 289 17 bad_mod_17.txt bad_mod_289.txt

   Runtime: direct, brutenorm and brutefull at the primes from 5 to 71 (brutefull at 5 to 13), 39 seconds; direct at
   the primes from 73 to 211, about 2.5 minutes; the prime powers, about 8 minutes; the six squares from 169 to 961
   by lifting, about 1.5 minutes, and directly, about 27 minutes.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

typedef unsigned __int128 u128;

static int gcd_i(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

static void pr128(FILE *f, u128 v) {
    char buf[64]; int i = 63; buf[i] = 0;
    if (v == 0) buf[--i] = '0';
    while (v) { buf[--i] = (char)('0' + (int)(v % 10)); v /= 10; }
    fputs(buf + i, f);
}

static u128 binom(int a, int b) {
    if (b < 0 || b > a) return 0;
    u128 r = 1;
    for (int i = 1; i <= b; i++) { r = r * (u128)(a - b + i); r /= (u128)i; }
    return r;
}

static int phi_i(int n) { int c = 0; for (int x = 1; x <= n; x++) if (gcd_i(x, n) == 1) c++; return c; }

/* ---- representatives of the units up to sign ---- */
static int *reps = NULL, *repidx = NULL, h = 0;
static void make_reps(int n) {
    reps = malloc(sizeof(int) * (size_t)n); repidx = malloc(sizeof(int) * (size_t)n); h = 0;
    for (int x = 0; x < n; x++) repidx[x] = -1;
    for (int x = 1; x < n; x++)
        if (gcd_i(x, n) == 1 && x <= n - x) { repidx[x] = h; reps[h++] = x; }
}
static int signmult(int x, int n) { return (x == n - x) ? 1 : 2; }

/* weight of a normalized tuple a[0..5] (a[0] = 1, a[1..5] sorted ascending) */
static u128 weight(const int *a, int n) {
    u128 w = 120;
    for (int i = 1; i < 6; i++) w *= (u128)signmult(a[i], n);
    int i = 1;
    while (i < 6) {
        int j = i; while (j + 1 < 6 && a[j + 1] == a[i]) j++;
        int run = j - i + 1; u128 f = 1; for (int t = 2; t <= run; t++) f *= (u128)t;
        w /= f; i = j + 1;
    }
    return w;
}

/* ---- the plain test: all 64 signings, every sub-sum recomputed from scratch ---- */
static int is_bad_plain(const int *mu, int n) {
    for (int s = 0; s < 64; s++) {
        long v[6];
        for (int j = 0; j < 6; j++) v[j] = ((s >> j) & 1) ? -(long)mu[j] : (long)mu[j];
        int zsf = 1;
        for (int J = 1; J < 64 && zsf; J++) {
            long t = 0;
            for (int j = 0; j < 6; j++) if ((J >> j) & 1) t += v[j];
            if (t % n == 0) zsf = 0;
        }
        if (zsf) return 0;            /* a zero-sum-free signing exists */
    }
    return 1;
}

/* ---- output helpers ---- */
static FILE *outf = NULL;
static void emit(const int *a) {
    if (outf) fprintf(outf, "%d %d %d %d %d %d\n", a[0], a[1], a[2], a[3], a[4], a[5]);
}
static void report(const char *mode, int n, u128 visited, u128 expected_visited, u128 nbad, u128 fullbad,
                   double secs, const int *ex, int nex) {
    printf("mode=%s n=%d h=%d phi=%d normalized_visited=", mode, n, h, phi_i(n));
    pr128(stdout, visited);
    printf(" normalized_expected="); pr128(stdout, expected_visited);
    printf(" visited_matches_expected=%s bad_normalized=", visited == expected_visited ? "yes" : "NO");
    pr128(stdout, nbad);
    printf(" bad_full="); pr128(stdout, fullbad);
    printf(" full_tuples="); { u128 f = 1; for (int i = 0; i < 6; i++) f *= (u128)phi_i(n); pr128(stdout, f); }
    printf(" seconds=%.1f", secs);
    if (nex > 0) {
        printf(" examples=");
        for (int e = 0; e < nex; e++)
            printf("%s(%d,%d,%d,%d,%d,%d)", e ? "," : "", ex[6*e], ex[6*e+1], ex[6*e+2], ex[6*e+3], ex[6*e+4], ex[6*e+5]);
    }
    printf("\n");
    fflush(stdout);
}

/* ================= direct mode: depth first over sorted tuples ================= */
static int n_mod;
static int lists[7][32][64];   /* lists[k][i]: signed non-empty sub-sums of live signing i of a k-entry prefix */
static int nlive[7];
static uint64_t *mark1, *mark2, stamp = 0;

static void extend(int k, int a) {
    int len = (1 << k) - 1, c = 0;
    for (int i = 0; i < nlive[k]; i++) {
        const int *L = lists[k][i];
        for (int sg = 0; sg < 2; sg++) {
            int v = sg ? n_mod - a : a;          /* a is a unit, so 1 <= v <= n-1 */
            int negv = n_mod - v;
            int dead = 0;
            for (int t = 0; t < len; t++) if (L[t] == negv) { dead = 1; break; }
            if (dead) continue;                  /* a sub-sum ending in v would vanish */
            int *M = lists[k + 1][c++];
            for (int t = 0; t < len; t++) {
                M[t] = L[t];
                int z = L[t] + v; if (z >= n_mod) z -= n_mod;
                M[len + t] = z;
            }
            M[2 * len] = v;
        }
    }
    nlive[k + 1] = c;
}

static int run_direct(int n, const char *outname) {
    clock_t t0 = clock();
    n_mod = n; make_reps(n);
    mark1 = calloc((size_t)n, sizeof(uint64_t)); mark2 = calloc((size_t)n, sizeof(uint64_t));
    if (outname) { outf = fopen(outname, "w"); if (!outf) { perror(outname); return 2; } }
    u128 visited = 0, nbad = 0, full = 0;
    int ex[18], nex = 0, a[6];
    a[0] = 1;
    nlive[1] = 1; lists[1][0][0] = 1 % n;
    if (n == 1) return 2;
    for (int i2 = 0; i2 < h; i2++) {
        a[1] = reps[i2]; extend(1, a[1]);
        for (int i3 = i2; i3 < h; i3++) {
            a[2] = reps[i3]; extend(2, a[2]);
            for (int i4 = i3; i4 < h; i4++) {
                a[3] = reps[i4]; extend(3, a[3]);
                for (int i5 = i4; i5 < h; i5++) {
                    a[4] = reps[i5]; extend(4, a[4]);
                    visited += (u128)(h - i5);
                    if (nlive[5] == 0) {                 /* every completion is bad */
                        for (int i6 = i5; i6 < h; i6++) {
                            a[5] = reps[i6]; nbad++; full += weight(a, n); emit(a);
                            if (nex < 3) { memcpy(ex + 6 * nex, a, sizeof a); nex++; }
                        }
                        continue;
                    }
                    /* candidates: x in L0 with -x in L0, x a representative of index >= i5 */
                    const int *L0 = lists[5][0];
                    int cand[32], nc = 0;
                    stamp++;
                    for (int t = 0; t < 31; t++) mark1[L0[t]] = stamp;
                    for (int t = 0; t < 31; t++) {
                        int x = L0[t];
                        if (mark1[n - x] == stamp && repidx[x] >= i5 && mark2[x] != stamp) { mark2[x] = stamp; cand[nc++] = x; }
                    }
                    for (int i = 1; i < nlive[5] && nc > 0; i++) {
                        const int *L = lists[5][i];
                        stamp++;
                        for (int t = 0; t < 31; t++) mark1[L[t]] = stamp;
                        int nn = 0;
                        for (int c = 0; c < nc; c++) {
                            int x = cand[c];
                            if (mark1[x] == stamp && mark1[n - x] == stamp) cand[nn++] = x;
                        }
                        nc = nn;
                    }
                    /* sort the surviving candidates (few) so that the output is in order */
                    for (int c = 1; c < nc; c++) { int x = cand[c], d = c - 1; while (d >= 0 && cand[d] > x) { cand[d + 1] = cand[d]; d--; } cand[d + 1] = x; }
                    for (int c = 0; c < nc; c++) {
                        a[5] = cand[c]; nbad++; full += weight(a, n); emit(a);
                        if (nex < 3) { memcpy(ex + 6 * nex, a, sizeof a); nex++; }
                    }
                }
            }
        }
    }
    full *= (u128)phi_i(n);
    if (outf) fclose(outf);
    report("direct", n, visited, binom(h + 4, 5), nbad, full, (double)(clock() - t0) / CLOCKS_PER_SEC, ex, nex);
    return 0;
}

/* ================= brute modes ================= */
static int run_brutenorm(int n, const char *outname) {
    clock_t t0 = clock();
    make_reps(n);
    if (outname) { outf = fopen(outname, "w"); if (!outf) { perror(outname); return 2; } }
    u128 visited = 0, nbad = 0, full = 0; int a[6], ex[18], nex = 0; a[0] = 1;
    for (int i2 = 0; i2 < h; i2++) for (int i3 = i2; i3 < h; i3++) for (int i4 = i3; i4 < h; i4++)
    for (int i5 = i4; i5 < h; i5++) for (int i6 = i5; i6 < h; i6++) {
        a[1] = reps[i2]; a[2] = reps[i3]; a[3] = reps[i4]; a[4] = reps[i5]; a[5] = reps[i6];
        visited++;
        if (is_bad_plain(a, n)) {
            nbad++; full += weight(a, n); emit(a);
            if (nex < 3) { memcpy(ex + 6 * nex, a, sizeof a); nex++; }
        }
    }
    full *= (u128)phi_i(n);
    if (outf) fclose(outf);
    report("brutenorm", n, visited, binom(h + 4, 5), nbad, full, (double)(clock() - t0) / CLOCKS_PER_SEC, ex, nex);
    return 0;
}

static int run_brutefull(int n) {
    clock_t t0 = clock();
    make_reps(n);
    int U[4096], nu = 0;
    for (int x = 1; x < n; x++) if (gcd_i(x, n) == 1) U[nu++] = x;
    if (n == 2) { nu = 1; U[0] = 1; }
    u128 total = 0, nbad = 0; int m[6];
    for (int i1 = 0; i1 < nu; i1++) for (int i2 = 0; i2 < nu; i2++) for (int i3 = 0; i3 < nu; i3++)
    for (int i4 = 0; i4 < nu; i4++) for (int i5 = 0; i5 < nu; i5++) for (int i6 = 0; i6 < nu; i6++) {
        m[0] = U[i1]; m[1] = U[i2]; m[2] = U[i3]; m[3] = U[i4]; m[4] = U[i5]; m[5] = U[i6];
        total++;
        if (is_bad_plain(m, n)) nbad++;
    }
    printf("mode=brutefull n=%d phi=%d ordered_tuples=", n, nu); pr128(stdout, total);
    printf(" bad_full="); pr128(stdout, nbad);
    printf(" seconds=%.1f\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}

/* ================= lift mode ================= */
static int cmp_int(const void *x, const void *y) { int a = *(const int *)x, b = *(const int *)y; return (a > b) - (a < b); }

static int run_lift(int N, int P, const char *inname, const char *outname, int part, int nparts) {
    clock_t t0 = clock();
    if (N % P != 0) { fprintf(stderr, "P must divide N\n"); return 2; }
    int M = N / P;
    if (M < 2) { fprintf(stderr, "need N/P >= 2\n"); return 2; }
    make_reps(N);
    /* class of each representative modulo N: its residue modulo M taken up to sign */
    int *cls = malloc(sizeof(int) * (size_t)h);
    int **clist = calloc((size_t)M, sizeof(int *)); int *clen = calloc((size_t)M, sizeof(int));
    for (int i = 0; i < h; i++) { int c = reps[i] % M; if (c > M - c) c = M - c; cls[i] = c; clen[c]++; }
    for (int c = 0; c < M; c++) if (clen[c]) { clist[c] = malloc(sizeof(int) * (size_t)clen[c]); clen[c] = 0; }
    for (int i = 0; i < h; i++) { int c = cls[i]; clist[c][clen[c]++] = reps[i]; }   /* ascending */
    FILE *in = fopen(inname, "r"); if (!in) { perror(inname); return 2; }
    if (outname) { outf = fopen(outname, "w"); if (!outf) { perror(outname); return 2; } }
    u128 nlifts = 0, nbad = 0, full = 0; long long ninput = 0, nused = 0;
    int r[6], ex[18], nex = 0;
    while (fscanf(in, "%d %d %d %d %d %d", &r[0], &r[1], &r[2], &r[3], &r[4], &r[5]) == 6) {
        long long idx = ninput++;
        /* check the input is a normalized tuple modulo M */
        if (r[0] != 1 % M) { fprintf(stderr, "input not normalized (first entry)\n"); return 3; }
        for (int i = 1; i < 6; i++) {
            if (r[i] < 1 || r[i] >= M || gcd_i(r[i], M) != 1 || r[i] > M - r[i] || r[i] < r[i - 1]) { fprintf(stderr, "input not normalized\n"); return 3; }
        }
        if (idx % nparts != part) continue;
        nused++;
        /* relations modulo M of each signing (first sign +), as coefficient vectors */
        int relc[32][63][6], nrel[32];
        for (int s = 0; s < 32; s++) {
            int sg[6]; sg[0] = 1; for (int j = 1; j < 6; j++) sg[j] = ((s >> (j - 1)) & 1) ? -1 : 1;
            nrel[s] = 0;
            for (int J = 1; J < 64; J++) {
                long t = 0; for (int j = 0; j < 6; j++) if ((J >> j) & 1) t += (long)sg[j] * r[j];
                if (t % M == 0) {
                    for (int j = 0; j < 6; j++) relc[s][nrel[s]][j] = ((J >> j) & 1) ? sg[j] : 0;
                    nrel[s]++;
                }
            }
            if (nrel[s] == 0) { fprintf(stderr, "input tuple %d %d %d %d %d %d is not bad modulo %d\n", r[0], r[1], r[2], r[3], r[4], r[5], M); return 3; }
        }
        /* try the signings with the fewest relations first */
        int order[32]; for (int s = 0; s < 32; s++) order[s] = s;
        for (int s = 1; s < 32; s++) { int x = order[s], d = s - 1; while (d >= 0 && nrel[order[d]] > nrel[x]) { order[d + 1] = order[d]; d--; } order[d + 1] = x; }
        const int *L1 = clist[r[1]], *L2 = clist[r[2]], *L3 = clist[r[3]], *L4 = clist[r[4]], *L5 = clist[r[5]];
        int n1 = clen[r[1]], n2 = clen[r[2]], n3 = clen[r[3]], n4 = clen[r[4]], n5 = clen[r[5]];
        if (!L1 || !L2 || !L3 || !L4 || !L5) { fprintf(stderr, "empty class\n"); return 3; }
        int x[6], y[6]; x[0] = 1; y[0] = 1;
        #define YOF(i, v) (((v) % M == r[i]) ? (v) : (N - (v)))
        for (int j1 = 0; j1 < n1; j1++) {
            x[1] = L1[j1]; y[1] = YOF(1, x[1]);
            for (int j2 = (r[2] == r[1]) ? j1 : 0; j2 < n2; j2++) {
                x[2] = L2[j2]; y[2] = YOF(2, x[2]);
                for (int j3 = (r[3] == r[2]) ? j2 : 0; j3 < n3; j3++) {
                    x[3] = L3[j3]; y[3] = YOF(3, x[3]);
                    for (int j4 = (r[4] == r[3]) ? j3 : 0; j4 < n4; j4++) {
                        x[4] = L4[j4]; y[4] = YOF(4, x[4]);
                        for (int j5 = (r[5] == r[4]) ? j4 : 0; j5 < n5; j5++) {
                            x[5] = L5[j5]; y[5] = YOF(5, x[5]);
                            nlifts++;
                            int bad = 1;
                            for (int oi = 0; oi < 32 && bad; oi++) {
                                int s = order[oi], dead = 0;
                                for (int q = 0; q < nrel[s]; q++) {
                                    const int *c = relc[s][q];
                                    long t = (long)c[0] * y[0] + (long)c[1] * y[1] + (long)c[2] * y[2]
                                           + (long)c[3] * y[3] + (long)c[4] * y[4] + (long)c[5] * y[5];
                                    if (t % N == 0) { dead = 1; break; }
                                }
                                if (!dead) bad = 0;   /* this signing is zero-sum-free modulo N */
                            }
                            if (bad) {
                                int a[6]; memcpy(a, x, sizeof a);
                                qsort(a + 1, 5, sizeof(int), cmp_int);
                                nbad++; full += weight(a, N); emit(a);
                                if (nex < 3) { memcpy(ex + 6 * nex, a, sizeof a); nex++; }
                            }
                        }
                    }
                }
            }
        }
        #undef YOF
    }
    fclose(in);
    full *= (u128)phi_i(N);
    if (outf) fclose(outf);
    printf("mode=lift N=%d P=%d M=%d part=%d/%d input_bad_modM=%lld used=%lld lifts=", N, P, M, part, nparts, ninput, nused);
    pr128(stdout, nlifts);
    printf(" bad_normalized="); pr128(stdout, nbad);
    printf(" bad_full_partial="); pr128(stdout, full);
    printf(" seconds=%.1f", (double)(clock() - t0) / CLOCKS_PER_SEC);
    if (nex > 0) {
        printf(" examples=");
        for (int e = 0; e < nex; e++)
            printf("%s(%d,%d,%d,%d,%d,%d)", e ? "," : "", ex[6*e], ex[6*e+1], ex[6*e+2], ex[6*e+3], ex[6*e+4], ex[6*e+5]);
    }
    printf("\n");
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: %s direct N [out] | lift N P in [out [part nparts]] | brutenorm N [out] | brutefull N\n", argv[0]);
        return 2;
    }
    int n = atoi(argv[2]);
    if (n < 2 || n > 100000) { fprintf(stderr, "N out of range\n"); return 2; }
    if (!strcmp(argv[1], "direct")) return run_direct(n, argc > 3 ? argv[3] : NULL);
    if (!strcmp(argv[1], "brutenorm")) return run_brutenorm(n, argc > 3 ? argv[3] : NULL);
    if (!strcmp(argv[1], "brutefull")) return run_brutefull(n);
    if (!strcmp(argv[1], "lift")) {
        if (argc < 5) { fprintf(stderr, "lift N P infile [outfile [part nparts]]\n"); return 2; }
        int part = 0, nparts = 1;
        if (argc >= 8) { part = atoi(argv[6]); nparts = atoi(argv[7]); }
        const char *o = (argc > 5 && strcmp(argv[5], "-")) ? argv[5] : NULL;
        return run_lift(n, atoi(argv[3]), argv[4], o, part, nparts);
    }
    fprintf(stderr, "unknown mode\n");
    return 2;
}
