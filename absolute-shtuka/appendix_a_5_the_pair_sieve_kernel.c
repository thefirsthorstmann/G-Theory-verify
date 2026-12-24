/* Checks Proposition A.5.5(i) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(i): no closing level N has 7 and 13, or 11 and 13, each dividing N exactly once. For
   two primes pA, pB dividing N once, the cell (r1, r2) holds the sign vectors s with s.muA = r1 (mod pA) and s.muB = r2
   (mod pB), and the joint form is A(r1, r2) = w(r1) + u(r2) + d hA(r1) hB(r2), with h(0) = 0 and h(r) = 1 (trivial
   character) or the Legendre symbol (r/p). An empty cell has A = 0 and a cell holding one sign vector has A != 0; a pair
   is rejected when d is forced to 0 (R1) or a singly occupied cell is forced to 0 (R2).

   The method. The kernel decides the forcing by a gain graph with exact integer potentials. Rows are the residues modulo
   pA, columns the residues modulo pB, and every empty cell is an edge with gain c = hA(r1) hB(r2); in each connected
   component the potential of a vertex is t + k d. A cycle with nonzero total gain forces d = 0 (code 1, R1); a singly
   occupied cell whose row and column lie in one component with k_row - k_col + c = 0 is forced to 0 (code 2, R2). With
   needBA (needBB) set, the kernel also rejects when every column (row) lies in one component with hB(r2) - k_col
   (k_row + hA(r1)) constant, which forces the value B at pA (pB) to 0 (codes 3 and 4); this requirement belongs to the
   least closing level and is not used by Proposition A.5.5(i). The kernel reads the representatives modulo pA from
   repsfile, runs over every tuple (1, m2, ..., m6) of units modulo pB, writes up to max_write survivors to survivors_out
   and prints the counts. Mode X decodes one configuration per input line and writes one code per line. The drivers are
   appendix_a_5_the_pair_sieve.py and appendix_a_5_the_pair_sieve_at_11_13_and_7_13_for_every_character.py.
       cc -O2 -o appendix_a_5_the_pair_sieve_kernel appendix_a_5_the_pair_sieve_kernel.c
       ./appendix_a_5_the_pair_sieve_kernel pA pB chiA chiB needBA needBB repsfile survivors_out max_write
       ./appendix_a_5_the_pair_sieve_kernel X infile outfile

   The kernel prints counts and does not assert them.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int pA, pB, chiA, chiB, needBA, needBB;
static int hA[16], hB[16];
static int SG[64][6];

static int legendre(int a, int p) {
    a %= p; if (a < 0) a += p; if (a == 0) return 0;
    long r = 1, b = a, e = (p - 1) / 2;
    while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; }
    return r == 1 ? 1 : -1;
}

/* returns 0 survive, 1..4 the first rejection met in the order R1, R2, R3, R4 */
static int test(const int *rA, const int *rB) {
    int occ[16][16];
    int P = pA, Q = pB, V = pA + pB;
    for (int i = 0; i < P; i++) for (int j = 0; j < Q; j++) occ[i][j] = 0;
    for (int s = 0; s < 64; s++) occ[rA[s]][rB[s]]++;
    int comp[32], k[32], stack[32];
    for (int v = 0; v < V; v++) comp[v] = -1;
    int ncomp = 0;
    for (int v0 = 0; v0 < V; v0++) {
        if (comp[v0] >= 0) continue;
        comp[v0] = ncomp; k[v0] = 0; int sp = 0; stack[sp++] = v0;
        while (sp) {
            int v = stack[--sp];
            if (v < P) {
                int r1 = v;
                for (int r2 = 0; r2 < Q; r2++) if (occ[r1][r2] == 0) {
                    int c = hA[r1] * hB[r2], u = P + r2, want = k[v] + c;
                    if (comp[u] < 0) { comp[u] = ncomp; k[u] = want; stack[sp++] = u; }
                    else if (k[u] != want) return 1;
                }
            } else {
                int r2 = v - P;
                for (int r1 = 0; r1 < P; r1++) if (occ[r1][r2] == 0) {
                    int c = hA[r1] * hB[r2], want = k[v] - c;
                    if (comp[r1] < 0) { comp[r1] = ncomp; k[r1] = want; stack[sp++] = r1; }
                    else if (k[r1] != want) return 1;
                }
            }
        }
        ncomp++;
    }
    for (int r1 = 0; r1 < P; r1++) for (int r2 = 0; r2 < Q; r2++) if (occ[r1][r2] == 1) {
        int c = hA[r1] * hB[r2];
        if (comp[r1] == comp[P + r2] && k[r1] - k[P + r2] + c == 0) return 2;
    }
    if (needBA) {
        int same = 1;
        for (int r2 = 0; r2 < Q; r2++)
            if (comp[P + r2] != comp[P] || hB[r2] - k[P + r2] != hB[0] - k[P]) { same = 0; break; }
        if (same) return 3;
    }
    if (needBB) {
        int same = 1;
        for (int r1 = 0; r1 < P; r1++)
            if (comp[r1] != comp[0] || k[r1] + hA[r1] != k[0] + hA[0]) { same = 0; break; }
        if (same) return 4;
    }
    return 0;
}

/* Mode X: explicit pairs, one per line: pA pB chiA chiB needBA needBB muA[6] muB[6]; writes one code per line. */
static int mode_x(const char *in, const char *out) {
    FILE *F = fopen(in, "r"), *O = fopen(out, "w");
    if (!F || !O) return 3;
    for (int s = 0; s < 64; s++) for (int j = 0; j < 6; j++) SG[s][j] = ((s >> j) & 1) ? 1 : -1;
    int a[6], b[6]; long n = 0;
    while (fscanf(F, "%d %d %d %d %d %d", &pA, &pB, &chiA, &chiB, &needBA, &needBB) == 6) {
        for (int j = 0; j < 6; j++) if (fscanf(F, "%d", &a[j]) != 1) return 4;
        for (int j = 0; j < 6; j++) if (fscanf(F, "%d", &b[j]) != 1) return 4;
        for (int r = 0; r < pA; r++) hA[r] = r == 0 ? 0 : (chiA ? legendre(r, pA) : 1);
        for (int r = 0; r < pB; r++) hB[r] = r == 0 ? 0 : (chiB ? legendre(r, pB) : 1);
        int rA[64], rB[64];
        for (int s = 0; s < 64; s++) {
            int t = 0, u = 0;
            for (int j = 0; j < 6; j++) { t += SG[s][j] * a[j]; u += SG[s][j] * b[j]; }
            t %= pA; if (t < 0) t += pA; u %= pB; if (u < 0) u += pB; rA[s] = t; rB[s] = u;
        }
        fprintf(O, "%d\n", test(rA, rB)); n++;
    }
    fclose(F); fclose(O);
    printf("mode X: %ld pairs\n", n);
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 4 && strcmp(argv[1], "X") == 0) return mode_x(argv[2], argv[3]);
    if (argc != 10) { fprintf(stderr, "usage\n"); return 2; }
    pA = atoi(argv[1]); pB = atoi(argv[2]); chiA = atoi(argv[3]); chiB = atoi(argv[4]);
    needBA = atoi(argv[5]); needBB = atoi(argv[6]);
    FILE *RF = fopen(argv[7], "r"); FILE *OUT = fopen(argv[8], "w"); long maxw = atol(argv[9]);
    if (!RF || !OUT) return 3;
    for (int r = 0; r < pA; r++) hA[r] = r == 0 ? 0 : (chiA ? legendre(r, pA) : 1);
    for (int r = 0; r < pB; r++) hB[r] = r == 0 ? 0 : (chiB ? legendre(r, pB) : 1);
    for (int s = 0; s < 64; s++) for (int j = 0; j < 6; j++) SG[s][j] = ((s >> j) & 1) ? 1 : -1;
    int UB[16], NUB = 0; for (int a = 1; a < pB; a++) UB[NUB++] = a;
    long long tested = 0, reason[5] = {0, 0, 0, 0, 0}, written = 0;
    int muA[6], ridx = 0;
    while (fscanf(RF, "%d %d %d %d %d %d", &muA[0], &muA[1], &muA[2], &muA[3], &muA[4], &muA[5]) == 6) {
        int rA[64];
        for (int s = 0; s < 64; s++) {
            int t = 0; for (int j = 0; j < 6; j++) t += SG[s][j] * muA[j];
            t %= pA; if (t < 0) t += pA; rA[s] = t;
        }
        int b[6]; b[0] = 1;
        for (int i2 = 0; i2 < NUB; i2++) for (int i3 = 0; i3 < NUB; i3++) for (int i4 = 0; i4 < NUB; i4++)
        for (int i5 = 0; i5 < NUB; i5++) for (int i6 = 0; i6 < NUB; i6++) {
            b[1] = UB[i2]; b[2] = UB[i3]; b[3] = UB[i4]; b[4] = UB[i5]; b[5] = UB[i6];
            int rB[64];
            for (int s = 0; s < 64; s++) {
                int t = 0; for (int j = 0; j < 6; j++) t += SG[s][j] * b[j];
                t %= pB; if (t < 0) t += pB; rB[s] = t;
            }
            int res = test(rA, rB);
            tested++; reason[res]++;
            if (res == 0 && written < maxw) {
                fprintf(OUT, "%d %d %d %d %d %d %d\n", ridx, b[0], b[1], b[2], b[3], b[4], b[5]);
                written++;
            }
        }
        ridx++;
    }
    fclose(RF); fclose(OUT);
    printf("pA %d pB %d chiA %d chiB %d needBA %d needBB %d reps %d tested %lld survive %lld R1 %lld R2 %lld R3 %lld R4 %lld\n",
           pA, pB, chiA, chiB, needBA, needBB, ridx, tested, reason[0], reason[1], reason[2], reason[3], reason[4]);
    return 0;
}
