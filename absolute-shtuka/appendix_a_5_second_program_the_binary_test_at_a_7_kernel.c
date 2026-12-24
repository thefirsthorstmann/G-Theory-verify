/* Checks the computation of Lemma A.5.4 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Lemma A.5.4: no closing level N with 2^7 exactly dividing N has an odd prime factor. For a binary
   exponent a the classes of a six-tuple m of odd residues are r = s.m mod 2^(a-1) over the 64 sign vectors s, and the
   single binary test fails when some class r other than 0 holds exactly one sign vector. The lemma rests on the test
   failing for every tuple at a = 7.

   The method. The program is written from the statement and shares no code with
   appendix_a_5_the_binary_test_at_a_7_and_the_single_test_at_125.py. Mode 1 runs a = 3 to 7 over the tuples
   (1, m2, ..., m6) of odd residues modulo 2^(a-1) (scaling by an odd unit permutes the classes and fixes the class 0) and
   prints, for each a, the number of tuples that pass the test and, of those, the number with the class 0 occupied; the
   second count is a further necessary condition, counted apart and not used in the verdict. Mode 2 runs a = 7 over all
   2^30 tuples of odd residues modulo 64, without the normalization of the first entry, in three threads, and prints the
   same two counts. The arithmetic is in integers.
       cc -O2 -o appendix_a_5_second_program_the_binary_test_at_a_7_kernel appendix_a_5_second_program_the_binary_test_at_a_7_kernel.c -lpthread
       ./appendix_a_5_second_program_the_binary_test_at_a_7_kernel 1
       ./appendix_a_5_second_program_the_binary_test_at_a_7_kernel 2

   The program prints its counts and does not assert them: the lemma requires 0 passing tuples at a = 7 in both modes.
   Runtime: mode 1 about 10 seconds, mode 2 about 80 seconds.
*/
#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>

static int SG[64][6];

static void init(void) {
    for (int t = 0; t < 64; t++)
        for (int j = 0; j < 6; j++) SG[t][j] = ((t >> (5 - j)) & 1) ? -1 : 1;
}

/* returns 1 if m passes (no nonzero class with exactly one sign vector); *occ0 = class 0 occupied */
static int test(const int *m, int mod, int *occ0) {
    int cnt[128] = {0};
    for (int t = 0; t < 64; t++) {
        int v = 0;
        for (int j = 0; j < 6; j++) v += SG[t][j] * m[j];
        v %= mod; if (v < 0) v += mod;
        cnt[v]++;
    }
    *occ0 = cnt[0] > 0;
    for (int r = 1; r < mod; r++) if (cnt[r] == 1) return 0;
    return 1;
}

typedef struct { int lo, hi; long long pass, pass0; } job_t;

static void *full64(void *arg) {
    job_t *J = (job_t *)arg;
    int m[6];
    for (int a0 = J->lo; a0 < J->hi; a0++) {
        m[0] = 2 * a0 + 1;
        for (long long idx = 0; idx < (1LL << 25); idx++) {
            long long x = idx;
            for (int j = 5; j >= 1; j--) { m[j] = 2 * (int)(x & 31) + 1; x >>= 5; }
            int o0;
            if (test(m, 64, &o0)) { J->pass++; if (o0) J->pass0++; }
        }
    }
    return NULL;
}

int main(int argc, char **argv) {
    init();
    int mode = argc > 1 ? atoi(argv[1]) : 1;
    if (mode == 1) {
        for (int a = 3; a <= 7; a++) {
            int mod = 1 << (a - 1);
            int nodd = mod / 2;
            long long total = 1, pass = 0, pass0 = 0;
            for (int j = 0; j < 5; j++) total *= nodd;
            int m[6];
            m[0] = 1;
            for (long long idx = 0; idx < total; idx++) {
                long long x = idx;
                for (int j = 5; j >= 1; j--) { m[j] = 2 * (int)(x % nodd) + 1; x /= nodd; }
                int o0;
                if (test(m, mod, &o0)) { pass++; if (o0) pass0++; }
            }
            printf("a = %d: classes mod %d; tuples (1, m2..m6) of odd residues: %lld; passing the single binary test: %lld; "
                   "of those with class 0 occupied: %lld\n", a, mod, total, pass, pass0);
        }
    } else {
        int nth = 3;
        pthread_t th[3];
        job_t J[3] = {{0, 11, 0, 0}, {11, 22, 0, 0}, {22, 32, 0, 0}};
        for (int i = 0; i < nth; i++) pthread_create(&th[i], NULL, full64, &J[i]);
        long long pass = 0, pass0 = 0;
        for (int i = 0; i < nth; i++) { pthread_join(th[i], NULL); pass += J[i].pass; pass0 += J[i].pass0; }
        printf("a = 7, all 2^30 tuples of odd residues mod 64 (no normalization): passing the single binary test: %lld; "
               "with class 0 occupied: %lld\n", pass, pass0);
    }
    return 0;
}
