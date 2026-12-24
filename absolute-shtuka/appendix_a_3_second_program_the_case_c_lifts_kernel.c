/* Checks Theorem A.3.19 and Proposition A.4.5 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026),
   version 7, doi:10.5281/zenodo.25584453.

    The statement. For p in {23, 29, 31} and M one of the seventeen levels of Theorem 7.9, no six-tuple closes at pM
   in case (c) at p (Theorem A.3.19). For p in {17, 19} and M one of those levels with p not dividing M, M not a
   power of 2 and pM > 120, the 24 pairs (p, M), no six-tuple closes at pM in case (c) at p (Proposition A.4.5). By
   Lemmas A.3.18 and A.3.4(iii) each is the finite question whether a bad mu modulo p with mu_1 = 1 (Definition
   A.3.3, Table A.2) and a closing six-tuple m' at M (Table A.1) can have A_c = 0 for every c != 0 (mod p), A_c being
   the sum of the terms zeta_4M^(f(s)), f(s) = 2 s.m' + M k(s) mod 4M, over the sign vectors s with s.mu = c (mod p).

   The method. For mu = (1, mu_2, ..., mu_6) modulo p with no zero-sum-free signing and a closing six-tuple m' at M
   (the full list, not orbit representatives), the nonzero class sums A_c must all vanish (Lemma A.3.18(i)). A_(-c)
   is the complex conjugate of A_c (Lemma A.1.1(iii)), so one class of each pair {c, -c} is tested. Each A_c is
   mapped by two Z-linear functionals (modulo 2^64) of its coordinates on the power basis modulo Phi_4M, given as
   tables h1, h2 of the images of zeta^e. A nonzero image proves A_c != 0, since a linear map sends 0 to 0: that
   rejection is exact. A pair with every image zero is written out and decided on the full integer vector by the
   driver appendix_a_3_second_program_the_case_c_lifts.py. Threads split the loop over mu_2. It prints one line: p,
   M, the number of words, of bad mu, of pairs and of candidates.

       Compile: cc -O2 -o appendix_a_3_second_program_the_case_c_lifts_kernel appendix_a_3_second_program_the_case_c_lifts_kernel.c -lpthread
       Usage:   ./appendix_a_3_second_program_the_case_c_lifts_kernel p M WORDS_FILE HASH_FILE THREADS CANDIDATES_OUT
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>

static int P, M, NW, NT;
static int (*W)[6];
static uint64_t *H1, *H2;
static uint64_t *G1, *G2;          /* NW x 64 images */
static int SG[64][6], KS[64];
static FILE *CAND;
static pthread_mutex_t LOCK = PTHREAD_MUTEX_INITIALIZER;
static long long TOT_BAD = 0, TOT_PAIRS = 0, TOT_CAND = 0;

static void *work(void *arg) {
    long t = (long)arg;
    int mu[6]; mu[0] = 1;
    long long bad = 0, pairs = 0, cand = 0;
    int cls[64], members[64][64], nmem[64];
    for (int a2 = 1 + t; a2 < P; a2 += NT)
    for (int a3 = 1; a3 < P; a3++) for (int a4 = 1; a4 < P; a4++)
    for (int a5 = 1; a5 < P; a5++) for (int a6 = 1; a6 < P; a6++) {
        mu[1] = a2; mu[2] = a3; mu[3] = a4; mu[4] = a5; mu[5] = a6;
        int cnt[64]; memset(cnt, 0, sizeof(int) * P);
        for (int s = 0; s < 64; s++) {
            int v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * mu[j];
            v %= P; if (v < 0) v += P; cls[s] = v; cnt[v]++;
        }
        int isbad = 1;
        for (int c = 0; c < P; c++) if (cnt[c] == 1) { isbad = 0; break; }
        if (!isbad) continue;
        bad++;
        /* one class of each pair {c, P-c}, c != 0, smallest first */
        int order[64], no = 0;
        for (int c = 1; c <= (P - 1) / 2; c++) if (cnt[c] > 0) order[no++] = c;
        for (int i = 1; i < no; i++) { int x = order[i], j = i - 1;
            while (j >= 0 && cnt[order[j]] > cnt[x]) { order[j + 1] = order[j]; j--; } order[j + 1] = x; }
        for (int i = 0; i < no; i++) nmem[i] = 0;
        for (int s = 0; s < 64; s++) for (int i = 0; i < no; i++) if (cls[s] == order[i]) members[i][nmem[i]++] = s;
        for (int w = 0; w < NW; w++) {
            pairs++;
            const uint64_t *g1 = G1 + (size_t)w * 64;
            int ok = 1;
            for (int i = 0; i < no && ok; i++) { uint64_t acc = 0;
                for (int k = 0; k < nmem[i]; k++) acc += g1[members[i][k]];
                if (acc) ok = 0; }
            if (!ok) continue;
            const uint64_t *g2 = G2 + (size_t)w * 64;
            for (int i = 0; i < no && ok; i++) { uint64_t acc = 0;
                for (int k = 0; k < nmem[i]; k++) acc += g2[members[i][k]];
                if (acc) ok = 0; }
            if (!ok) continue;
            cand++;
            pthread_mutex_lock(&LOCK);
            fprintf(CAND, "%d %d %d %d %d %d %d\n", mu[0], mu[1], mu[2], mu[3], mu[4], mu[5], w);
            pthread_mutex_unlock(&LOCK);
        }
    }
    pthread_mutex_lock(&LOCK); TOT_BAD += bad; TOT_PAIRS += pairs; TOT_CAND += cand; pthread_mutex_unlock(&LOCK);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc != 7) { fprintf(stderr, "usage\n"); return 2; }
    P = atoi(argv[1]); M = atoi(argv[2]); NT = atoi(argv[5]);
    int L = 4 * M;
    FILE *f = fopen(argv[3], "r"); int cap = 1 << 16; W = malloc(sizeof(int[6]) * cap); NW = 0;
    int a[6];
    while (fscanf(f, "%d %d %d %d %d %d", &a[0], &a[1], &a[2], &a[3], &a[4], &a[5]) == 6) {
        if (NW == cap) { cap *= 2; W = realloc(W, sizeof(int[6]) * cap); }
        memcpy(W[NW++], a, sizeof a);
    }
    fclose(f);
    H1 = malloc(sizeof(uint64_t) * L); H2 = malloc(sizeof(uint64_t) * L);
    f = fopen(argv[4], "r");
    for (int e = 0; e < L; e++) if (fscanf(f, "%llu", (unsigned long long *)&H1[e]) != 1) return 3;
    for (int e = 0; e < L; e++) if (fscanf(f, "%llu", (unsigned long long *)&H2[e]) != 1) return 3;
    fclose(f);
    for (int s = 0; s < 64; s++) { int Pp = 0, C = 0;
        for (int j = 0; j < 6; j++) { SG[s][j] = ((s >> j) & 1) ? 1 : -1; Pp += SG[s][j] == 1; }
        for (int j = 0; j < 6; j++) C += (SG[s][(j + 5) % 6] == 1 && SG[s][j] == 1);
        KS[s] = ((Pp - 1 + 2 * C) % 4 + 4) % 4; }
    G1 = malloc(sizeof(uint64_t) * 64 * (size_t)NW); G2 = malloc(sizeof(uint64_t) * 64 * (size_t)NW);
    for (int w = 0; w < NW; w++) for (int s = 0; s < 64; s++) {
        long v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * W[w][j];
        long e = (2 * v + (long)M * KS[s]) % L; if (e < 0) e += L;
        G1[(size_t)w * 64 + s] = H1[e]; G2[(size_t)w * 64 + s] = H2[e]; }
    CAND = fopen(argv[6], "w");
    pthread_t th[64];
    for (long t = 0; t < NT; t++) pthread_create(&th[t], NULL, work, (void *)t);
    for (int t = 0; t < NT; t++) pthread_join(th[t], NULL);
    fclose(CAND);
    printf("p %d M %d words %d bad_mu %lld pairs %lld candidates %lld\n", P, M, NW, TOT_BAD, TOT_PAIRS, TOT_CAND);
    return 0;
}
