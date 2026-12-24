/* Checks Table A.3 (the columns Q, (a'), (b') and (c')), used in the proof of Proposition A.4.3 of C. Horstmann,
   "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

    The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q = p^(e-1). For a lift mu~
   modulo p^e of a bad six-tuple mu modulo q (Definition A.3.3) and w(s) = s.mu~ mod p^e, condition Q of Lemma
   A.4.2(iii) asks that for every c != 0 (mod q) the p sub-classes c + qk, k modulo p, are all occupied or none holds
   exactly one sign vector. Table A.3 gives, at p^e = 9, 27, 81, 25, 125, 49, 121, 169, 289, 361, 529, 841 and 961,
   the bad normal forms modulo p^(e-1), their lifts, the lifts that satisfy Q, and the number of these admitting each
   case (a'), (b') and (c') of Lemma A.4.2(ii) by occupancy alone; the rows from 121 to 961 enter the proof of
   Proposition A.4.3.

   The method. Normal forms modulo q1 = p^(e-1): mu_1 = 1, mu_2 <= ... <= mu_6 units in [1, q1/2]. Bad: no class of
   s.mu modulo q1 holds exactly one of the 64 sign vectors. Lifts modulo q = p^e: mu_i + q1 t_i, t in [0, p)^5. Q:
   every nonzero class c modulo q1 has all p sub-classes c + q1 k occupied, or none of size one. Class 0: n0[k] is
   the size of the sub-class q1 k. Lemma A.4.2(iii): with n0[k] the size of the sub-class qk of the class of 0, case
   (a') needs n0[k] >= 1 for every k != 0; case (c') needs n0[k] != 1 for every k != 0; case (b') needs that the
   squares and the non-squares modulo p do not both hold an empty sub-class, and that a coset holding an empty
   sub-class holds no sub-class of one sign vector. Integer arithmetic. It writes every passing lift with its three
   flags (a', b', c') to OUT, one per line, and prints one line: forms, bad forms, lifts, passing lifts, and the
   numbers admitting (a'), (b'), (c') and any of them. appendix_a_4_the_prime_power_cases_flags_retested.py re-tests
   the flags it writes.

       Compile: cc -O2 -o appendix_a_4_the_prime_power_cases_kernel appendix_a_4_the_prime_power_cases_kernel.c
       Usage:   ./appendix_a_4_the_prime_power_cases_kernel p e OUT
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int P, E, Q1, Q, SG[64][6], SQR[64];
int main(int argc, char **argv) {
    if (argc != 4) return 2;
    P = atoi(argv[1]); E = atoi(argv[2]); Q1 = 1; for (int i = 1; i < E; i++) Q1 *= P; Q = Q1 * P;
    FILE *out = fopen(argv[3], "w");
    for (int s = 0; s < 64; s++) for (int j = 0; j < 6; j++) SG[s][j] = ((s >> j) & 1) ? 1 : -1;
    for (int k = 0; k < P; k++) SQR[k] = 0; for (int x = 1; x < P; x++) SQR[(x * x) % P] = 1;
    int half[4096], nh = 0; for (int a = 1; a <= Q1 / 2; a++) if (a % P) half[nh++] = a;
    long long forms = 0, bad = 0, tested = 0, pass = 0, adm_a = 0, adm_b = 0, adm_c = 0, adm_any = 0;
    int i2, i3, i4, i5, i6, mu[6], cnt[4096]; static int n[1 << 20];
    for (i2 = 0; i2 < nh; i2++) for (i3 = i2; i3 < nh; i3++) for (i4 = i3; i4 < nh; i4++)
    for (i5 = i4; i5 < nh; i5++) for (i6 = i5; i6 < nh; i6++) {
        forms++;
        int f[6] = {1, half[i2], half[i3], half[i4], half[i5], half[i6]};
        memset(cnt, 0, sizeof(int) * Q1);
        for (int s = 0; s < 64; s++) { long v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * f[j];
            v %= Q1; if (v < 0) v += Q1; cnt[v]++; }
        int isbad = 1; for (int c = 0; c < Q1; c++) if (cnt[c] == 1) { isbad = 0; break; }
        if (!isbad) continue;
        bad++;
        int t[5];
        for (long code = 0; code < (long)P * P * P * P * P; code++) {
            long cc = code; for (int j = 0; j < 5; j++) { t[j] = cc % P; cc /= P; }
            mu[0] = 1; for (int j = 0; j < 5; j++) mu[j + 1] = (f[j + 1] + Q1 * t[j]) % Q;
            tested++;
            memset(n, 0, sizeof(int) * Q);
            for (int s = 0; s < 64; s++) { long v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * mu[j];
                v %= Q; if (v < 0) v += Q; n[v]++; }
            int okq = 1;
            for (int c = 1; c < Q1 && okq; c++) { int full = 1, single = 0;
                for (int k = 0; k < P; k++) { int x = n[c + Q1 * k]; if (!x) full = 0; if (x == 1) single = 1; }
                if (!full && single) okq = 0; }
            if (!okq) continue;
            pass++;
            int a_ok = 1, c_ok = 1, empt[2] = {0, 0}, sing[2] = {0, 0};
            for (int k = 1; k < P; k++) { int x = n[Q1 * k];
                if (!x) a_ok = 0; if (x == 1) c_ok = 0;
                if (!x) empt[SQR[k]] = 1; if (x == 1) sing[SQR[k]] = 1; }
            int b_ok = !(empt[0] && empt[1]) && !(empt[0] && sing[0]) && !(empt[1] && sing[1]);
            adm_a += a_ok; adm_b += b_ok; adm_c += c_ok; adm_any += (a_ok || b_ok || c_ok);
            fprintf(out, "%d %d %d %d %d %d %d %d %d\n", mu[0], mu[1], mu[2], mu[3], mu[4], mu[5], a_ok, b_ok, c_ok);
        }
    }
    fclose(out);
    printf("q %d: forms %lld bad %lld lifts %lld passing %lld admissible a' %lld b' %lld c' %lld any %lld\n",
           Q, forms, bad, tested, pass, adm_a, adm_b, adm_c, adm_any);
    return 0;
}
