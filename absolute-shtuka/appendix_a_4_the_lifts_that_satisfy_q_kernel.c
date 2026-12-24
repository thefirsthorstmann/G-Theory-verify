/* Checks Table A.3 (the column Q), used in the proof of Proposition A.4.3 of C. Horstmann, "The Absolute Shtuka on
   Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

    The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q = p^(e-1). For a lift mu~
   modulo p^e of a bad six-tuple mu modulo q (Definition A.3.3) and w(s) = s.mu~ mod p^e, condition Q of Lemma
   A.4.2(iii) asks that for every c != 0 (mod q) the p sub-classes c + qk, k modulo p, are all occupied or none holds
   exactly one sign vector. Table A.3 gives, at p^e = 9, 27, 81, 25, 125, 49, 121, 169, 289, 361, 529, 841 and 961,
   the bad normal forms modulo p^(e-1), their lifts, the lifts that satisfy Q, and the number of these admitting each
   case (a'), (b') and (c') of Lemma A.4.2(ii) by occupancy alone; the rows from 121 to 961 enter the proof of
   Proposition A.4.3.

   The method. Condition Q for mu~ modulo q = p^e (q1 = p^(e-1)): put w(s) = s.mu~ mod q. For every s with w(s) != 0
   mod q1 whose sub-class {s' : w(s') = w(s)} has exactly one element, all p sub-classes c + q1 k (c = w(s) mod q1, k
   = 0..p-1) must be occupied. Q is invariant under scaling, the sign of each entry and the order of the places, so
   mu = mu~ mod q1 runs over the normal forms (1, a2 <= ... <= a6), a_j a unit in [1, q1/2], with no zero-sum-free
   signing modulo q1 (no class of exactly one element), and mu~ over every lift with mu~_1 = 1. Integer arithmetic;
   threads split the bad normal forms. It prints up to 20 passing lifts and one line with the counts: normal forms,
   bad normal forms, lifts tested, lifts passing Q, and bad normal forms with a passing lift. The driver
   appendix_a_4_the_lifts_that_satisfy_q.py runs it.

       Compile: cc -O2 -o appendix_a_4_the_lifts_that_satisfy_q_kernel appendix_a_4_the_lifts_that_satisfy_q_kernel.c -lpthread
       Usage:   ./appendix_a_4_the_lifts_that_satisfy_q_kernel p e THREADS
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>

static int P, E, Q, Q1, NT, NB;
static int SG[64][6];
static int (*BAD)[6];
static long long PASS = 0, LIFTS = 0, MUPASS = 0;
static int SHOWN = 0;
static pthread_mutex_t LOCK = PTHREAD_MUTEX_INITIALIZER;

static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

static int is_bad(const int *mu, int mod) {
    int cnt[1024]; memset(cnt, 0, sizeof(int) * mod);
    for (int s = 0; s < 64; s++) { int v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * mu[j];
        v %= mod; if (v < 0) v += mod; cnt[v]++; }
    for (int c = 0; c < mod; c++) if (cnt[c] == 1) return 0;
    return 1;
}

static void *work(void *arg) {
    long t = (long)arg;
    int cnt[1024], w[64];
    long long pass = 0, lifts = 0, mupass = 0;
    for (int b = t; b < NB; b += NT) {
        int base[6]; memcpy(base, BAD[b], sizeof base);
        long long thismu = 0;
        int k[6] = {0, 0, 0, 0, 0, 0};
        int mt[6];
        memset(cnt, 0, sizeof(int) * Q);
        for (k[1] = 0; k[1] < P; k[1]++) for (k[2] = 0; k[2] < P; k[2]++) for (k[3] = 0; k[3] < P; k[3]++)
        for (k[4] = 0; k[4] < P; k[4]++) for (k[5] = 0; k[5] < P; k[5]++) {
            mt[0] = 1;
            for (int j = 1; j < 6; j++) mt[j] = base[j] + Q1 * k[j];
            lifts++;
            for (int s = 0; s < 64; s++) { int v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * mt[j];
                v %= Q; if (v < 0) v += Q; w[s] = v; cnt[v]++; }
            int ok = 1;
            for (int s = 0; s < 64 && ok; s++) {
                if (w[s] % Q1 == 0 || cnt[w[s]] != 1) continue;
                int c = w[s] % Q1;
                for (int kk = 0; kk < P; kk++) if (cnt[c + Q1 * kk] == 0) { ok = 0; break; }
            }
            for (int s = 0; s < 64; s++) cnt[w[s]]--;
            if (ok) { pass++; thismu++;
                pthread_mutex_lock(&LOCK);
                if (SHOWN < 20) { SHOWN++; printf("pass: %d %d %d %d %d %d\n", mt[0], mt[1], mt[2], mt[3], mt[4], mt[5]); }
                pthread_mutex_unlock(&LOCK); }
        }
        if (thismu) mupass++;
    }
    pthread_mutex_lock(&LOCK); PASS += pass; LIFTS += lifts; MUPASS += mupass; pthread_mutex_unlock(&LOCK);
    return NULL;
}

int main(int argc, char **argv) {
    P = atoi(argv[1]); E = atoi(argv[2]); NT = atoi(argv[3]);
    Q1 = 1; for (int i = 0; i < E - 1; i++) Q1 *= P; Q = Q1 * P;
    for (int s = 0; s < 64; s++) for (int j = 0; j < 6; j++) SG[s][j] = ((s >> j) & 1) ? 1 : -1;
    int units[1024], nu = 0;
    for (int a = 1; a <= Q1 / 2; a++) if (gcd(a, Q1) == 1) units[nu++] = a;
    int cap = 1024; BAD = malloc(sizeof(int[6]) * cap); NB = 0;
    long long normal = 0;
    int mu[6]; mu[0] = 1;
    for (int i2 = 0; i2 < nu; i2++) for (int i3 = i2; i3 < nu; i3++) for (int i4 = i3; i4 < nu; i4++)
    for (int i5 = i4; i5 < nu; i5++) for (int i6 = i5; i6 < nu; i6++) {
        mu[1] = units[i2]; mu[2] = units[i3]; mu[3] = units[i4]; mu[4] = units[i5]; mu[5] = units[i6];
        normal++;
        if (is_bad(mu, Q1)) { if (NB == cap) { cap *= 2; BAD = realloc(BAD, sizeof(int[6]) * cap); }
            memcpy(BAD[NB++], mu, sizeof mu); }
    }
    pthread_t th[64];
    for (long t = 0; t < NT; t++) pthread_create(&th[t], NULL, work, (void *)t);
    for (int t = 0; t < NT; t++) pthread_join(th[t], NULL);
    printf("p %d e %d modulus %d: normal forms %lld, bad modulo %d: %d, lifts tested %lld, lifts passing Q %lld, "
           "bad normal forms with a passing lift %lld\n", P, E, Q, normal, Q1, NB, LIFTS, PASS, MUPASS);
    return 0;
}
