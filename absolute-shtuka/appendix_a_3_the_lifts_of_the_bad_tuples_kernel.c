/* Checks Theorem A.3.19 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
   doi:10.5281/zenodo.25584453.

    The statement. For p in {23, 29, 31} and M one of the seventeen levels of Theorem 7.9, no six-tuple closes at pM
   in case (c) at p (Theorem A.3.19). By Lemma A.3.18 and Lemma A.3.4(iii) this is a finite computation over the 51
   pairs (p, M): a six-tuple m at pM corresponds to a pair of six-tuples mu modulo p and m' modulo M (Lemma
   A.3.18(iii)), and it closes in case (c) exactly when m' closes at M and every nonzero class sum A_c, the sum of
   the terms zeta_4M^(f(s)) of m' over the sign vectors s with s.mu = c (mod p), vanishes; this needs mu bad
   (Definition A.3.3).

   The method. Convention: the letter E_z(m) = diag(zeta_2N^(-m), zeta_2N^m) and the frame F0 of the text. Sign
   vectors s in {+-1}^6 are indexed by b = 0..63, s_(j+1) = -1 exactly when bit j of b is set. Input: p (an odd
   prime), M, ell (a prime, ell = 1 mod 4M, ell < 2^31), g (of order exactly 4M modulo ell), and a file of
   representatives: first the count R, then R lines of 64 integers f_b in [0, 4M), the exponents of the level-M terms
   t_s(m') = zeta_4M^(f_b), f_b = 2 s.m' + M k(s) mod 4M (Lemma A.1.1). The program enumerates every mu = (1, mu_2,
   ..., mu_6), mu_j in {1, ..., p-1}; the classes of mu are the fibres of b -> s.mu mod p, and mu is bad exactly when
   no class has exactly one element. For every bad mu and every representative r it tests whether every nonzero class
   sum of the terms of r vanishes: first at the embedding zeta_4M -> g modulo ell (classes in increasing size; the
   first nonzero image rejects, exactly, since reduction modulo a prime above ell is a ring homomorphism), then, for
   a pair that survives, at all phi(4M) embeddings zeta_4M -> g^a, a prime to 4M. Vanishing at all embeddings is
   exact vanishing in Z[zeta_4M], each conjugate of a class sum having modulus at most 64 < ell (Proposition
   A.1.3(iii)). Integer arithmetic only.

   Output (stdout): one line "A r mu_1 ... mu_6" per accepted pair, then "SUMMARY p M R units_tuples bad pairs
   survivors_embedding1 accepted". Mode badlist prints every bad mu with mu_1 = 1, one per line, then a count. The
   kernel is run by appendix_a_3_the_lifts_of_the_bad_tuples.py, which writes the representatives and checks the
   results.

       Compile: cc -O2 -o appendix_a_3_the_lifts_of_the_bad_tuples_kernel appendix_a_3_the_lifts_of_the_bad_tuples_kernel.c
       Usage:   ./appendix_a_3_the_lifts_of_the_bad_tuples_kernel p M ell g REPRESENTATIVES_FILE
                ./appendix_a_3_the_lifts_of_the_bad_tuples_kernel badlist p
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static int gcd_i(int a, int b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { int t = a % b; a = b; b = t; } return a; }

static int sgn(int b, int j) { return ((b >> j) & 1) ? -1 : 1; }

/* class labels of mu: c[b] = s_b . mu mod p, computed incrementally: flipping bit j subtracts 2 mu_j */
static void labels(int p, const int *mu, int *c) {
    int base = 0;
    for (int j = 0; j < 6; j++) base += mu[j];
    c[0] = base % p;
    for (int b = 1; b < 64; b++) {
        int j = __builtin_ctz(b);
        int v = c[b ^ (1 << j)] - 2 * mu[j];
        v %= p; if (v < 0) v += p;
        c[b] = v;
    }
}

int main(int argc, char **argv) {
    if (argc == 3 && strcmp(argv[1], "badlist") == 0) {
        int p = atoi(argv[2]);
        int mu[6], c[64], cnt[256];
        long long nbad = 0, ntup = 0;
        mu[0] = 1;
        for (mu[1] = 1; mu[1] < p; mu[1]++) for (mu[2] = 1; mu[2] < p; mu[2]++) for (mu[3] = 1; mu[3] < p; mu[3]++)
        for (mu[4] = 1; mu[4] < p; mu[4]++) for (mu[5] = 1; mu[5] < p; mu[5]++) {
            ntup++;
            labels(p, mu, c);
            memset(cnt, 0, sizeof(int) * p);
            for (int b = 0; b < 64; b++) cnt[c[b]]++;
            int bad = 1;
            for (int k = 0; k < p; k++) if (cnt[k] == 1) { bad = 0; break; }
            if (bad) { nbad++; printf("%d %d %d %d %d %d\n", mu[0], mu[1], mu[2], mu[3], mu[4], mu[5]); }
        }
        printf("COUNT p %d units_tuples %lld bad %lld\n", p, ntup, nbad);
        return 0;
    }
    if (argc != 6) { fprintf(stderr, "usage: lifts_kernel p M ell g repsfile | lifts_kernel badlist p\n"); return 2; }
    int p = atoi(argv[1]), M = atoi(argv[2]);
    int64_t ell = atoll(argv[3]), g = atoll(argv[4]);
    int n = 4 * M;
    if (p < 3 || p > 255) { fprintf(stderr, "p out of range\n"); return 2; }
    if (ell <= 64 || ell >= ((int64_t)1 << 31) || (ell - 1) % n != 0) { fprintf(stderr, "bad ell\n"); return 2; }
    FILE *fr = fopen(argv[5], "r");
    if (!fr) { fprintf(stderr, "cannot open reps\n"); return 2; }
    int R;
    if (fscanf(fr, "%d", &R) != 1 || R < 1) { fprintf(stderr, "bad reps header\n"); return 2; }
    int *F = malloc(sizeof(int) * (size_t)R * 64);
    for (int i = 0; i < R * 64; i++) {
        if (fscanf(fr, "%d", &F[i]) != 1 || F[i] < 0 || F[i] >= n) { fprintf(stderr, "bad reps entry %d\n", i); return 2; }
    }
    fclose(fr);
    /* powers of g, and the check that g has order exactly n */
    int64_t *pw = malloc(sizeof(int64_t) * n);
    pw[0] = 1;
    for (int k = 1; k < n; k++) pw[k] = pw[k - 1] * g % ell;
    if (pw[n - 1] * g % ell != 1) { fprintf(stderr, "g^n != 1\n"); return 2; }
    for (int q = 2; q <= n; q++) {
        if (n % q) continue;
        int isprime = 1; for (int d = 2; d * d <= q; d++) if (q % d == 0) { isprime = 0; break; }
        if (isprime && pw[n / q] == 1) { fprintf(stderr, "g has order below n\n"); return 2; }
    }
    int na = 0; int *A = malloc(sizeof(int) * n);
    for (int a = 1; a < n; a++) if (gcd_i(a, n) == 1) A[na++] = a;
    /* images at the first embedding */
    int64_t *V = malloc(sizeof(int64_t) * (size_t)R * 64);
    for (int i = 0; i < R * 64; i++) V[i] = pw[F[i]];

    int mu[6], c[64], cnt[256], start[257], order[64], cls[256], ncls;
    long long ntup = 0, nbad = 0, pairs = 0, surv1 = 0, acc = 0;
    mu[0] = 1;
    for (mu[1] = 1; mu[1] < p; mu[1]++) for (mu[2] = 1; mu[2] < p; mu[2]++) for (mu[3] = 1; mu[3] < p; mu[3]++)
    for (mu[4] = 1; mu[4] < p; mu[4]++) for (mu[5] = 1; mu[5] < p; mu[5]++) {
        ntup++;
        labels(p, mu, c);
        memset(cnt, 0, sizeof(int) * p);
        for (int b = 0; b < 64; b++) cnt[c[b]]++;
        int bad = 1;
        for (int k = 0; k < p; k++) if (cnt[k] == 1) { bad = 0; break; }
        if (!bad) continue;
        nbad++;
        /* nonzero classes, in increasing size */
        ncls = 0;
        for (int k = 1; k < p; k++) if (cnt[k] > 0) cls[ncls++] = k;
        for (int x = 1; x < ncls; x++) { int y = cls[x], z = x - 1; while (z >= 0 && cnt[cls[z]] > cnt[y]) { cls[z + 1] = cls[z]; z--; } cls[z + 1] = y; }
        int pos = 0;
        for (int x = 0; x < ncls; x++) { start[x] = pos; for (int b = 0; b < 64; b++) if (c[b] == cls[x]) order[pos++] = b; }
        start[ncls] = pos;
        for (int r = 0; r < R; r++) {
            pairs++;
            const int64_t *v = V + (size_t)r * 64;
            int ok = 1;
            for (int x = 0; x < ncls && ok; x++) {
                int64_t s = 0;
                for (int t = start[x]; t < start[x + 1]; t++) s += v[order[t]];
                if (s % ell) ok = 0;
            }
            if (!ok) continue;
            surv1++;
            const int *f = F + (size_t)r * 64;
            for (int ia = 0; ia < na && ok; ia++) {
                int a = A[ia];
                for (int x = 0; x < ncls && ok; x++) {
                    int64_t s = 0;
                    for (int t = start[x]; t < start[x + 1]; t++) s += pw[(int)(((int64_t)a * f[order[t]]) % n)];
                    if (s % ell) ok = 0;
                }
            }
            if (!ok) continue;
            acc++;
            printf("A %d %d %d %d %d %d %d\n", r, mu[0], mu[1], mu[2], mu[3], mu[4], mu[5]);
        }
    }
    printf("SUMMARY p %d M %d R %d units_tuples %lld bad %lld pairs %lld survivors_embedding1 %lld accepted %lld\n",
           p, M, R, ntup, nbad, pairs, surv1, acc);
    return 0;
}
