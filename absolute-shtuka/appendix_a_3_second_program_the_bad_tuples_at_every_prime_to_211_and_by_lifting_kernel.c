/* Checks Proposition A.3.8 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
   doi:10.5281/zenodo.25584453.

    The statement. A six-tuple mu of units modulo n is bad when no signing is zero-sum-free, that is, when for every
   s in {+1, -1}^6 some non-empty set J of places has sum over j in J of s_j mu_j = 0 modulo n (Definition A.3.3).
   Bad six-tuples exist modulo every prime from 3 to 31, modulo 2, 4, 8 and 16, and modulo 9, 27 and 25, in the
   numbers of Table A.2; none exists modulo any prime from 37 to 211, nor modulo 32, 81, 125, 49, 121, 169, 289, 361,
   529, 841 or 961 (Proposition A.3.8). This second kernel, which shares no code with
   appendix_a_3_the_bad_tuples_by_lifting_and_by_every_normalized_tuple_kernel.c, decides every prime from 5 to 211
   and, by lifting, 529, 841 and 961.

   The method. Modes. direct n [OUT]: the normalized tuples (1, a2 <= ... <= a6), a_i units with a_i <= n - a_i,
   depth first; every prefix signing (first sign +) carries the bit set of all its signed sub-sums, the empty sum
   included; a signing ends when the new signed entry v has -v in its bit set; at the sixth entry a6 the tuple is bad
   exactly when every live five-entry signing has both a6 and -a6 in its bit set. full n: the tuples (1, x2, ...,
   x6), x_j arbitrary units, with no sorting and no sign reduction; it prints the bad count c and phi(n) c, the
   number of bad ordered tuples. lift p IN [OUT]: from the bad normalized tuples mu modulo p listed in IN, the bad
   normalized tuples modulo p^2 among the lifts nu = mu + p k, k_1 = 0. The signing s* with the fewest relations
   modulo p can fail modulo p^2 only on the union of the hyperplanes q_J + sum over J of s*_j k_j = 0 (mod p), J a
   relation of s* modulo p, q_J = (sum over J of s*_j mu_j)/p; only those points are tested, every signing against
   its relations modulo p, now modulo p^2. Bad lifts are renormalized and written to OUT; duplicates are removed by
   the caller (sort -u). Integer arithmetic only; n <= 256 in modes direct and full. Each run prints one line with
   the mode, the modulus, the counts and the number of bad tuples.

       Compile: cc -O2 -o appendix_a_3_second_program_the_bad_tuples_at_every_prime_to_211_and_by_lifting_kernel appendix_a_3_second_program_the_bad_tuples_at_every_prime_to_211_and_by_lifting_kernel.c
       Usage:   ./appendix_a_3_second_program_the_bad_tuples_at_every_prime_to_211_and_by_lifting_kernel direct 211 bad_211.txt
                ./appendix_a_3_second_program_the_bad_tuples_at_every_prime_to_211_and_by_lifting_kernel lift 23 bad_23.txt bad_529.txt

   Runtime: direct at every prime from 5 to 211, 16 seconds; lift at every prime from 3 to 31, 11 seconds.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef struct { uint64_t w[4]; } bs;

static int n;
static bs MASKN;

static int gcdi(int a, int b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { int t = a % b; a = b; b = t; } return a; }
static inline int bget(const bs *s, int x) { return (int)((s->w[x >> 6] >> (x & 63)) & 1u); }
static inline void bput(bs *s, int x) { s->w[x >> 6] |= (uint64_t)1 << (x & 63); }

static bs shl(bs a, int v) {
    bs r; int ws = v >> 6, b = v & 63;
    for (int i = 0; i < 4; i++) {
        uint64_t x = 0;
        if (i - ws >= 0) x = a.w[i - ws] << b;
        if (b && i - ws - 1 >= 0) x |= a.w[i - ws - 1] >> (64 - b);
        r.w[i] = x;
    }
    return r;
}
static bs shr(bs a, int v) {
    bs r; int ws = v >> 6, b = v & 63;
    for (int i = 0; i < 4; i++) {
        uint64_t x = 0;
        if (i + ws < 4) x = a.w[i + ws] >> b;
        if (b && i + ws + 1 < 4) x |= a.w[i + ws + 1] << (64 - b);
        r.w[i] = x;
    }
    return r;
}
/* the set {x + v mod n : x in a}, for 0 < v < n */
static bs rotn(bs a, int v) {
    bs x = shl(a, v), y = shr(a, n - v), r;
    for (int i = 0; i < 4; i++) r.w[i] = (x.w[i] | y.w[i]) & MASKN.w[i];
    return r;
}

/* depth k = number of entries placed (1..5); signings sg < 2^(k-1) */
static bs S[6][32];
static int alive[6][32];

static void place(int k, int a) {   /* from depth k to depth k+1 with entry a */
    int cnt = 1 << (k - 1);
    for (int sg = 0; sg < cnt; sg++) {
        for (int t = 0; t < 2; t++) {
            int sg2 = sg | (t << (k - 1));
            if (!alive[k][sg]) { alive[k + 1][sg2] = 0; continue; }
            int v = t ? n - a : a;
            if (bget(&S[k][sg], n - v)) { alive[k + 1][sg2] = 0; continue; }
            alive[k + 1][sg2] = 1;
            bs r = rotn(S[k][sg], v);
            for (int i = 0; i < 4; i++) S[k + 1][sg2].w[i] = S[k][sg].w[i] | r.w[i];
        }
    }
}

static int leaf_bad(int a6) {
    for (int sg = 0; sg < 16; sg++) {
        if (!alive[5][sg]) continue;
        if (!bget(&S[5][sg], a6) || !bget(&S[5][sg], n - a6)) return 0;
    }
    return 1;
}

static void setup(int nn) {
    n = nn; memset(&MASKN, 0, sizeof MASKN);
    for (int x = 0; x < n; x++) bput(&MASKN, x);
    memset(&S[1][0], 0, sizeof(bs)); bput(&S[1][0], 0); bput(&S[1][0], 1 % n);
    alive[1][0] = (1 % n) != 0;
}

static int run(int nn, int sorted_reps, const char *outname) {
    if (nn < 2 || nn > 256) { fprintf(stderr, "n out of range\n"); return 2; }
    setup(nn);
    int vals[256], h = 0, phi = 0;
    for (int x = 1; x < n; x++) if (gcdi(x, n) == 1) { phi++; if (!sorted_reps || x <= n - x) vals[h++] = x; }
    if (n == 2) { phi = 1; }
    FILE *f = outname ? fopen(outname, "w") : NULL;
    long long leaves = 0, bad = 0;
    for (int i2 = 0; i2 < h; i2++) { place(1, vals[i2]);
     for (int i3 = sorted_reps ? i2 : 0; i3 < h; i3++) { place(2, vals[i3]);
      for (int i4 = sorted_reps ? i3 : 0; i4 < h; i4++) { place(3, vals[i4]);
       for (int i5 = sorted_reps ? i4 : 0; i5 < h; i5++) { place(4, vals[i5]);
        for (int i6 = sorted_reps ? i5 : 0; i6 < h; i6++) {
            int a6 = vals[i6]; leaves++;
            if (leaf_bad(a6)) {
                bad++;
                if (f) fprintf(f, "1 %d %d %d %d %d\n", vals[i2], vals[i3], vals[i4], vals[i5], a6);
            }
        }
       }
      }
     }
    }
    if (f) fclose(f);
    /* expected leaves: C(h+4,5) if sorted, h^5 if not */
    long double e = 1; long long expect;
    if (sorted_reps) { expect = 1; for (int i = 1; i <= 5; i++) { expect = expect * (h + 5 - i) / i; } (void)e; }
    else { expect = 1; for (int i = 0; i < 5; i++) expect *= h; }
    printf("mode=%s n=%d units=%d values=%d leaves=%lld expected=%lld %s bad=%lld",
           sorted_reps ? "direct" : "full", n, phi, h, leaves, expect, leaves == expect ? "count_ok" : "COUNT_WRONG", bad);
    if (!sorted_reps) printf(" bad_ordered=phi*bad=%lld", (long long)phi * bad);
    printf("\n");
    return leaves == expect ? 0 : 5;
}

/* ---------------- lift mode ---------------- */
typedef struct { int J; int q; } rel_t;

static int run_lift(int p, const char *inname, const char *outname) {
    long P2 = (long)p * p;
    FILE *in = fopen(inname, "r"); if (!in) { perror(inname); return 2; }
    FILE *f = outname ? fopen(outname, "w") : NULL;
    int mu[6]; long long ntup = 0, npts = 0, nbad = 0;
    while (fscanf(in, "%d %d %d %d %d %d", &mu[0], &mu[1], &mu[2], &mu[3], &mu[4], &mu[5]) == 6) {
        ntup++;
        if (mu[0] != 1) { fprintf(stderr, "first entry not 1\n"); return 3; }
        rel_t rel[32][63]; int nrel[32]; int sgn[32][6];
        for (int s = 0; s < 32; s++) {
            sgn[s][0] = 1; for (int j = 1; j < 6; j++) sgn[s][j] = ((s >> (j - 1)) & 1) ? -1 : 1;
            nrel[s] = 0;
            for (int J = 1; J < 64; J++) {
                int sum = 0; for (int j = 0; j < 6; j++) if ((J >> j) & 1) sum += sgn[s][j] * mu[j];
                if (sum % p == 0) { rel[s][nrel[s]].J = J; rel[s][nrel[s]].q = sum / p; nrel[s]++; }
            }
            if (nrel[s] == 0) { fprintf(stderr, "tuple not bad modulo %d\n", p); return 3; }
        }
        int ord[32]; for (int s = 0; s < 32; s++) ord[s] = s;
        for (int a = 1; a < 32; a++) { int x = ord[a], b = a - 1; while (b >= 0 && nrel[ord[b]] > nrel[x]) { ord[b + 1] = ord[b]; b--; } ord[b + 1] = x; }
        int sst = ord[0];
        for (int r = 0; r < nrel[sst]; r++) {
            int J = rel[sst][r].J, q = rel[sst][r].q;
            int j0 = -1; for (int j = 5; j >= 1; j--) if ((J >> j) & 1) { j0 = j; break; }
            if (j0 < 1) { fprintf(stderr, "relation without an entry beyond the first\n"); return 3; }
            int fr[4], nf = 0; for (int j = 1; j < 6; j++) if (j != j0) fr[nf++] = j;
            int k[6]; k[0] = 0;
            for (int c0 = 0; c0 < p; c0++) for (int c1 = 0; c1 < p; c1++) for (int c2 = 0; c2 < p; c2++) for (int c3 = 0; c3 < p; c3++) {
                k[fr[0]] = c0; k[fr[1]] = c1; k[fr[2]] = c2; k[fr[3]] = c3;
                long t = q; for (int j = 1; j < 6; j++) if (j != j0 && ((J >> j) & 1)) t += sgn[sst][j] * k[j];
                long kj = (-(long)sgn[sst][j0] * t) % p; if (kj < 0) kj += p;
                k[j0] = (int)kj;
                npts++;
                int good = 0;
                for (int oi = 0; oi < 32 && !good; oi++) {
                    int s = ord[oi], killed = 0;
                    for (int rr = 0; rr < nrel[s] && !killed; rr++) {
                        long u = rel[s][rr].q; int JJ = rel[s][rr].J;
                        for (int j = 1; j < 6; j++) if ((JJ >> j) & 1) u += sgn[s][j] * k[j];
                        if (u % p == 0) killed = 1;
                    }
                    if (!killed) good = 1;
                }
                if (!good) {
                    nbad++;
                    if (f) {
                        long nu[6]; nu[0] = 1;
                        for (int j = 1; j < 6; j++) { long x = mu[j] + (long)p * k[j]; if (x > P2 - x) x = P2 - x; nu[j] = x; }
                        for (int a = 2; a < 6; a++) { long x = nu[a]; int b = a - 1; while (b >= 1 && nu[b] > x) { nu[b + 1] = nu[b]; b--; } nu[b + 1] = x; }
                        fprintf(f, "%ld %ld %ld %ld %ld %ld\n", nu[0], nu[1], nu[2], nu[3], nu[4], nu[5]);
                    }
                }
            }
        }
    }
    fclose(in); if (f) fclose(f);
    printf("mode=lift p=%d n=%ld input_tuples=%lld points_tested=%lld bad_points=%lld\n", p, P2, ntup, npts, nbad);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: direct n [out] | full n | lift p in [out]\n"); return 2; }
    if (!strcmp(argv[1], "direct")) return run(atoi(argv[2]), 1, argc > 3 ? argv[3] : NULL);
    if (!strcmp(argv[1], "full")) return run(atoi(argv[2]), 0, NULL);
    if (!strcmp(argv[1], "lift")) { if (argc < 4) return 2; return run_lift(atoi(argv[2]), argv[3], argc > 4 ? argv[4] : NULL); }
    return 2;
}
