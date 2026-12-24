/* Checks Table A.3 (the columns Q, (a'), (b') and (c')), used in the proof of Proposition A.4.3 of C. Horstmann,
   "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

    The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q = p^(e-1). For a lift mu~
   modulo p^e of a bad six-tuple mu modulo q (Definition A.3.3) and w(s) = s.mu~ mod p^e, condition Q of Lemma
   A.4.2(iii) asks that for every c != 0 (mod q) the p sub-classes c + qk, k modulo p, are all occupied or none holds
   exactly one sign vector. Table A.3 gives, at p^e = 9, 27, 81, 25, 125, 49, 121, 169, 289, 361, 529, 841 and 961,
   the bad normal forms modulo p^(e-1), their lifts, the lifts that satisfy Q, and the number of these admitting each
   case (a'), (b') and (c') of Lemma A.4.2(ii) by occupancy alone; the rows from 121 to 961 enter the proof of
   Proposition A.4.3.

   The method. The computation of appendix_a_4_the_prime_power_cases_kernel.c, with threads: the threads split the
   lifts of each bad normal form, only the residues touched are reset, and Q is checked on the occupied classes (an
   empty class passes). Lemma A.4.2(iii): with n0[k] the size of the sub-class qk of the class of 0, case (a') needs
   n0[k] >= 1 for every k != 0; case (c') needs n0[k] != 1 for every k != 0; case (b') needs that the squares and the
   non-squares modulo p do not both hold an empty sub-class, and that a coset holding an empty sub-class holds no
   sub-class of one sign vector. It writes every passing lift with its three flags (a', b', c') to OUT and prints the
   same count line. appendix_a_4_the_prime_power_cases_flags_retested_at_the_remaining_moduli.py re-tests the flags
   it writes.

       Compile: cc -O2 -o appendix_a_4_the_prime_power_cases_kernel_threaded appendix_a_4_the_prime_power_cases_kernel_threaded.c -lpthread
       Usage:   ./appendix_a_4_the_prime_power_cases_kernel_threaded p e THREADS OUT
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
static int P, E, Q1, Q, NT, SG[64][6], SQR[64], F[6];
static long NL;
static FILE *OUT;
static pthread_mutex_t LOCK = PTHREAD_MUTEX_INITIALIZER;
static long long PASS = 0, AA = 0, AB = 0, AC = 0, ANY = 0, TESTED = 0;
static void *work(void *arg) {
    long t = (long)arg; int *n = calloc(Q, sizeof(int)); int r[64], mu[6], tt[5];
    long long pass = 0, aa = 0, ab = 0, ac = 0, any = 0, tested = 0;
    for (long code = t; code < NL; code += NT) {
        long cc = code; for (int j = 0; j < 5; j++) { tt[j] = cc % P; cc /= P; }
        mu[0] = 1; for (int j = 0; j < 5; j++) mu[j + 1] = (F[j + 1] + Q1 * tt[j]) % Q;
        tested++;
        for (int s = 0; s < 64; s++) { long v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * mu[j];
            v %= Q; if (v < 0) v += Q; r[s] = (int)v; n[v]++; }
        int okq = 1;
        for (int s = 0; s < 64 && okq; s++) { int c = r[s] % Q1; if (c == 0) continue;
            int full = 1, single = 0;
            for (int k = 0; k < P; k++) { int x = n[c + Q1 * k]; if (!x) full = 0; if (x == 1) single = 1; }
            if (!full && single) okq = 0; }
        if (okq) {
            pass++;
            int a_ok = 1, c_ok = 1, empt[2] = {0, 0}, sing[2] = {0, 0};
            for (int k = 1; k < P; k++) { int x = n[Q1 * k];
                if (!x) a_ok = 0; if (x == 1) c_ok = 0; if (!x) empt[SQR[k]] = 1; if (x == 1) sing[SQR[k]] = 1; }
            int b_ok = !(empt[0] && empt[1]) && !(empt[0] && sing[0]) && !(empt[1] && sing[1]);
            aa += a_ok; ab += b_ok; ac += c_ok; any += (a_ok || b_ok || c_ok);
            pthread_mutex_lock(&LOCK);
            fprintf(OUT, "%d %d %d %d %d %d %d %d %d\n", mu[0], mu[1], mu[2], mu[3], mu[4], mu[5], a_ok, b_ok, c_ok);
            pthread_mutex_unlock(&LOCK);
        }
        for (int s = 0; s < 64; s++) n[r[s]] = 0;
    }
    pthread_mutex_lock(&LOCK); PASS += pass; AA += aa; AB += ab; AC += ac; ANY += any; TESTED += tested;
    pthread_mutex_unlock(&LOCK); free(n); return NULL;
}
int main(int argc, char **argv) {
    if (argc != 5) return 2;
    P = atoi(argv[1]); E = atoi(argv[2]); NT = atoi(argv[3]); Q1 = 1; for (int i = 1; i < E; i++) Q1 *= P; Q = Q1 * P;
    OUT = fopen(argv[4], "w");
    for (int s = 0; s < 64; s++) for (int j = 0; j < 6; j++) SG[s][j] = ((s >> j) & 1) ? 1 : -1;
    for (int k = 0; k < P; k++) SQR[k] = 0; for (int x = 1; x < P; x++) SQR[(x * x) % P] = 1;
    int half[4096], nh = 0; for (int a = 1; a <= Q1 / 2; a++) if (a % P) half[nh++] = a;
    NL = (long)P * P * P * P * P;
    long long forms = 0, bad = 0; int cnt[4096];
    for (int i2 = 0; i2 < nh; i2++) for (int i3 = i2; i3 < nh; i3++) for (int i4 = i3; i4 < nh; i4++)
    for (int i5 = i4; i5 < nh; i5++) for (int i6 = i5; i6 < nh; i6++) {
        forms++;
        int f[6] = {1, half[i2], half[i3], half[i4], half[i5], half[i6]};
        memset(cnt, 0, sizeof(int) * Q1);
        for (int s = 0; s < 64; s++) { long v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * f[j];
            v %= Q1; if (v < 0) v += Q1; cnt[v]++; }
        int isbad = 1; for (int c = 0; c < Q1; c++) if (cnt[c] == 1) { isbad = 0; break; }
        if (!isbad) continue;
        bad++; memcpy(F, f, sizeof f);
        pthread_t th[64];
        for (long t = 0; t < NT; t++) pthread_create(&th[t], NULL, work, (void *)t);
        for (int t = 0; t < NT; t++) pthread_join(th[t], NULL);
    }
    fclose(OUT);
    printf("q %d: forms %lld bad %lld lifts %lld passing %lld admissible a' %lld b' %lld c' %lld any %lld\n",
           Q, forms, bad, TESTED, PASS, AA, AB, AC, ANY);
    return 0;
}
