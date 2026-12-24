/* Checks Proposition A.5.6(i), and Proposition A.5.5(i) at 143 and 182, of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.6(i): no six-tuple of unit momenta closes at the 54 levels listed there; every six-tuple
   with m1 = 1 is decided, phi(N)^5 at each level and 824,601,789,792 in all, which suffices by Lemma A.1.5. A six-tuple
   whose image of T^2 in F_l is not the residue of a whole number from 0 to 256 does not close, by the argument of
   Proposition A.1.3(ii).

   The method. For a level N, a prime l = 1 (mod 4N) with l < 2^57 and an element g of exact order 4N modulo l, the kernel
   maps T_N(m), the sum over the 64 sign vectors s of zeta_4N^(2 s.m + N k(s)), to F_l by zeta_4N -> g, for every six-tuple
   (1, m2, ..., m6) of units modulo N, in integer arithmetic modulo l (128-bit products). A six-tuple with t^2 mod l > 256
   does not close (exact); the others are written to the output file, one per line, for the exact decision by the driver.
   The work is shared among the threads by the index of m2. It prints one line: N, units, words, survivors.
       cc -O2 -o appendix_a_5_every_word_at_a_level_kernel appendix_a_5_every_word_at_a_level_kernel.c -lpthread
       ./appendix_a_5_every_word_at_a_level_kernel N threads l g out
   The drivers are appendix_a_5_every_word_at_143_and_182.py, appendix_a_5_every_word_at_the_54_levels.py and
   appendix_a_5_every_word_at_listed_levels.py.

   The kernel prints counts and does not assert them.
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <pthread.h>
typedef unsigned __int128 u128;
static int N, NT, NU, *U, SG[64][6], KS[64];
static uint64_t L, *G;
static FILE *OUT;
static pthread_mutex_t LOCK = PTHREAD_MUTEX_INITIALIZER;
static long long TOT = 0, SURV = 0;
static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }
static void *work(void *arg) {
    long t = (long)arg; const int N4 = 4 * N; long long tot = 0, surv = 0;
    int base5[64], base4[64], base3[64], base2[64];
    for (int s = 0; s < 64; s++) base2[s] = ((2 * SG[s][0] + N * KS[s]) % N4 + N4) % N4;
    for (int i2 = t; i2 < NU; i2 += NT) { int m2 = U[i2];
        for (int s = 0; s < 64; s++) base3[s] = ((base2[s] + 2 * SG[s][1] * m2) % N4 + N4) % N4;
        for (int i3 = 0; i3 < NU; i3++) { int m3 = U[i3];
            for (int s = 0; s < 64; s++) base4[s] = ((base3[s] + 2 * SG[s][2] * m3) % N4 + N4) % N4;
            for (int i4 = 0; i4 < NU; i4++) { int m4 = U[i4];
                for (int s = 0; s < 64; s++) base5[s] = ((base4[s] + 2 * SG[s][3] * m4) % N4 + N4) % N4;
                for (int i5 = 0; i5 < NU; i5++) { int m5 = U[i5]; int b6[64];
                    for (int s = 0; s < 64; s++) b6[s] = ((base5[s] + 2 * SG[s][4] * m5) % N4 + N4) % N4;
                    for (int i6 = 0; i6 < NU; i6++) { int m6 = U[i6]; uint64_t acc = 0;
                        for (int s = 0; s < 64; s++) { int e = b6[s] + (SG[s][5] > 0 ? 2 * m6 : N4 - 2 * m6);
                            if (e >= N4) e -= N4; acc += G[e]; }
                        tot++; acc %= L;
                        if ((uint64_t)((u128)acc * acc % L) <= 256) { surv++;
                            pthread_mutex_lock(&LOCK);
                            fprintf(OUT, "1 %d %d %d %d %d\n", m2, m3, m4, m5, m6);
                            pthread_mutex_unlock(&LOCK); } } } } } }
    pthread_mutex_lock(&LOCK); TOT += tot; SURV += surv; pthread_mutex_unlock(&LOCK);
    return NULL;
}
int main(int argc, char **argv) {
    if (argc != 6) return 2;
    N = atoi(argv[1]); NT = atoi(argv[2]); L = strtoull(argv[3], NULL, 10); uint64_t g = strtoull(argv[4], NULL, 10);
    const int N4 = 4 * N;
    G = malloc(sizeof(uint64_t) * N4); G[0] = 1;
    for (int e = 1; e < N4; e++) G[e] = (uint64_t)((u128)G[e - 1] * g % L);
    if ((uint64_t)((u128)G[N4 - 1] * g % L) != 1) return 3;
    U = malloc(sizeof(int) * N); NU = 0; for (int a = 1; a < N; a++) if (gcd(a, N) == 1) U[NU++] = a;
    for (int s = 0; s < 64; s++) { int Pp = 0, C = 0;
        for (int j = 0; j < 6; j++) { SG[s][j] = ((s >> j) & 1) ? 1 : -1; Pp += SG[s][j] == 1; }
        for (int j = 0; j < 6; j++) C += (SG[s][(j + 5) % 6] == 1 && SG[s][j] == 1);
        KS[s] = ((Pp - 1 + 2 * C) % 4 + 4) % 4; }
    OUT = fopen(argv[5], "w");
    pthread_t th[64];
    for (long t = 0; t < NT; t++) pthread_create(&th[t], NULL, work, (void *)t);
    for (int t = 0; t < NT; t++) pthread_join(th[t], NULL);
    fclose(OUT);
    printf("N %d units %d words %lld survivors %lld\n", N, NU, TOT, SURV);
    return 0;
}
