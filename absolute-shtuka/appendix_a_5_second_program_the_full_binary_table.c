/* Checks Proposition A.5.5(iv) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(iv): no closing level N lies in one of the 37 cells (a, Y) listed there; at a = 6 the
   single binary test rejects all 32^5 = 33,554,432 tuples of odd residues modulo 64 with first entry 1, for both values of
   eps. Section A.5 states, after Table A.4, that the binary table of (iv) is reproduced in full by a second program written
   from the statement; this program is that program.

   The method. The program is written from the statement and shares no code with appendix_a_5_the_full_binary_joint_kernel.c.
   It joins the binary class of Proposition A.5.1(B) to one odd component Y = q^f in setting U (every character), with every
   orbit at Y under order, sign and scaling and every binary tuple with first entry 1. The rows are (r, cY) and the cells kY;
   r is kappa(s) = (P - 1) mod 2 for a <= 1, with special class eps, and ((s.mu + 2^(a-1) kappa) mod 2^a) / 2 for a >= 2,
   with special class eps 2^(a-2). In every row other than (r*, 0) the cell values are constant in kY (the kernel of
   k -> zeta_q^k over the base field is the constants), so an empty cell and a singly occupied cell in one row reject (R2').
   In the row (r*, 0) the values are c + delta h(kY), delta != 0: empty cells at two values of h force delta = 0 (R1), and an
   empty cell at the value h0 forces every singleton with the same value of h to 0 (R2). A candidate survives a character
   when it passes for eps = 0 or eps = 1. Modes:
       single a binmode   counts the binary tuples that pass the full single binary test (no class other than r* holds
                          exactly one sign vector, for eps = 0 or 1)
       pair a q f repsfile binmode [nofilter]   survivors per character over every (Y orbit, binary tuple)
   binmode: full (entries 2 to 6 every odd residue modulo 2^a) or reduced (odd residues below 2^(a-1), which suffices because
   both values of eps are tested). The table: single for a = 0 to 6 reduced and for a = 5 and 6 full; pair for a = 0, 3, 4 and
   5 with each of the ten components 3, 5, 7, 9, 11, 13, 25, 27, 49 and 81, reduced, with the orbits in
   data/orbits_for_the_full_binary_table/reps_<Y>.txt; and pair at a = 2 with 7, and at a = 3 with 7, 11 and 13, full (a = 1
   is the same test as a = 0, and at a = 2 the class is constant).
       cc -O2 -o appendix_a_5_second_program_the_full_binary_table appendix_a_5_second_program_the_full_binary_table.c
       ./appendix_a_5_second_program_the_full_binary_table pair 3 7 1 data/orbits_for_the_full_binary_table/reps_7.txt full

   The program prints its counts and does not assert them. Runtime of the whole table about 2 minutes.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int S[64][6], KAP[64];
static int md(long x, int m) { long r = x % m; return (int)(r < 0 ? r + m : r); }
static int ipow(int b, int e) { int r = 1; while (e-- > 0) r *= b; return r; }
static int legendre(int k, int p) { k = md(k, p); if (!k) return 0; long r = 1, b = k; int e = (p - 1) / 2;
    while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; } return r == 1 ? 1 : -1; }

static int A_;
static int nclasses(void) { return A_ <= 1 ? 2 : (1 << (A_ - 1)); }
static int rstar(int eps) { return A_ <= 1 ? eps : eps * (1 << (A_ - 2)); }
static void classes_of(const int *mb, int *cls) {
    for (int t = 0; t < 64; t++) {
        if (A_ <= 1) { cls[t] = KAP[t]; continue; }
        long sm = 0; for (int j = 0; j < 6; j++) sm += (long)S[t][j] * mb[j];
        int rho = md(sm + (long)(1 << (A_ - 1)) * KAP[t], 1 << A_);
        if (rho & 1) { fprintf(stderr, "odd rho\n"); exit(2); }
        cls[t] = rho / 2;
    }
}
static int single_pass(const int *cls) {
    int cnt[64] = {0};
    for (int t = 0; t < 64; t++) cnt[cls[t]]++;
    int ok[2];
    for (int eps = 0; eps < 2; eps++) {
        ok[eps] = 1;
        for (int r = 0; r < nclasses(); r++) if (r != rstar(eps) && cnt[r] == 1) ok[eps] = 0;
    }
    return ok[0] || ok[1];
}

int main(int argc, char **argv) {
    for (int t = 0; t < 64; t++) { int P = 0; for (int j = 0; j < 6; j++) { S[t][j] = ((t >> j) & 1) ? -1 : 1; P += S[t][j] == 1; } KAP[t] = ((P - 1) % 2 + 2) % 2; }
    if (argc < 3) return 1;
    A_ = atoi(argv[2]);
    int pairmode = strcmp(argv[1], "pair") == 0;
    const char *binmode = pairmode ? argv[6] : argv[3];
    int BO[512], nbo = 0;
    if (A_ >= 2) { int lim = strcmp(binmode, "reduced") == 0 ? (1 << (A_ - 1)) : (1 << A_); for (int u = 1; u < lim; u += 2) BO[nbo++] = u; }
    long nbin = A_ >= 2 ? (long)nbo * nbo * nbo * nbo * nbo : 1;
    long npass = 0; int mb[6], cl[64];
    for (long bi = 0; bi < nbin; bi++) {      /* first pass: count the tuples passing the single binary test */
        mb[0] = 1; long z = bi; for (int j = 1; j < 6; j++) { mb[j] = A_ >= 2 ? BO[z % nbo] : 1; if (A_ >= 2) z /= nbo; }
        classes_of(mb, cl);
        npass += single_pass(cl);
    }
    if (!pairmode) { printf("single a %d binmode %s: %ld binary tuples, %ld pass the full single test\n", A_, binmode, nbin, npass); return 0; }
    /* second pass: keep the class vectors of the passing tuples only (one byte per sign vector) */
    unsigned char (*CLS)[64] = malloc(sizeof(unsigned char[64]) * (npass ? npass : 1));
    long kept = 0;
    for (long bi = 0; bi < nbin; bi++) {
        mb[0] = 1; long z = bi; for (int j = 1; j < 6; j++) { mb[j] = A_ >= 2 ? BO[z % nbo] : 1; if (A_ >= 2) z /= nbo; }
        classes_of(mb, cl);
        if (single_pass(cl)) { for (int t = 0; t < 64; t++) CLS[kept][t] = (unsigned char)cl[t]; kept++; }
    }
    int nofilter = argc > 7 && strcmp(argv[7], "nofilter") == 0;
    int q = atoi(argv[3]), f = atoi(argv[4]); int Y = ipow(q, f), Q1 = ipow(q, f - 1);
    int h[2][64]; for (int k = 0; k < q; k++) { h[0][k] = k ? 1 : 0; h[1][k] = legendre(k, q); }
    FILE *fp = fopen(argv[5], "r"); if (!fp) { perror(argv[5]); return 1; }
    static int reps[200000][6]; int nr = 0;
    while (nr < 200000 && fscanf(fp, "%d %d %d %d %d %d", &reps[nr][0], &reps[nr][1], &reps[nr][2], &reps[nr][3], &reps[nr][4], &reps[nr][5]) == 6) nr++;
    fclose(fp);
    int NR = nclasses() * Q1;
    unsigned char *occ = malloc((size_t)NR * q);
    long surv[2] = {0, 0}, tested = 0, survreps[2] = {0, 0}, ysurv[2] = {0, 0};
    int cy[64], ky[64];
    for (int i = 0; i < nr; i++) {
        for (int t = 0; t < 64; t++) { long sm = 0; for (int j = 0; j < 6; j++) sm += (long)S[t][j] * reps[i][j]; int y = md(sm, Y); cy[t] = y % Q1; ky[t] = y / Q1; }
        int repsurv[2] = {0, 0};
        /* the single test at Y alone (setting U), per character: the joint test implies it, so an orbit failing it
           for a character is skipped for that character (a speed-up that cannot change a count) */
        int ysingle[2] = {1, 1};
        {
            unsigned char oc[4096]; memset(oc, 0, (size_t)Q1 * q);
            for (int t = 0; t < 64; t++) { unsigned char *o = &oc[cy[t] * q + ky[t]]; if (*o < 2) (*o)++; }
            int bad = 0;
            for (int c = 1; c < Q1; c++) { int e0 = 0, e1 = 0; for (int k = 0; k < q; k++) { if (!oc[c * q + k]) e0 = 1; else if (oc[c * q + k] == 1) e1 = 1; } if (e0 && e1) bad = 1; }
            for (int chi = 0; chi < 2; chi++) {
                if (bad) { ysingle[chi] = 0; continue; }
                int h0 = 99, mixed = 0, forced = 0;
                for (int k = 0; k < q; k++) if (!oc[k]) { if (h0 == 99) h0 = h[chi][k]; else if (h[chi][k] != h0) mixed = 1; }
                if (h0 != 99) for (int k = 0; k < q; k++) if (oc[k] == 1 && h[chi][k] == h0) forced = 1;
                ysingle[chi] = !(mixed || forced);
            }
        }
        ysurv[0] += ysingle[0]; ysurv[1] += ysingle[1];
        if (nofilter) { ysingle[0] = ysingle[1] = 1; }   /* the pre-filter switched off: every orbit, every character */
        if (!ysingle[0] && !ysingle[1]) continue;
        for (long bi = 0; bi < kept; bi++) {
            const unsigned char *cls = CLS[bi];
            memset(occ, 0, (size_t)NR * q);
            for (int t = 0; t < 64; t++) { unsigned char *o = &occ[(cls[t] * Q1 + cy[t]) * q + ky[t]]; if (*o < 2) (*o)++; }
            /* rows other than the special one, for each eps */
            int bad_ns[2] = {0, 0};
            for (int row = 0; row < NR; row++) {
                int e0 = 0, e1 = 0;
                for (int k = 0; k < q; k++) { if (occ[row * q + k] == 0) e0 = 1; else if (occ[row * q + k] == 1) e1 = 1; }
                if (e0 && e1) { for (int eps = 0; eps < 2; eps++) if (row != rstar(eps) * Q1) bad_ns[eps] = 1; }
            }
            tested++;
            for (int chi = 0; chi < 2; chi++) {
                int pass = 0;
                if (!ysingle[chi]) continue;
                for (int eps = 0; eps < 2 && !pass; eps++) {
                    if (bad_ns[eps]) continue;
                    const unsigned char *o = &occ[(rstar(eps) * Q1) * q];
                    int h0 = 99, mixed = 0;
                    for (int k = 0; k < q; k++) if (o[k] == 0) { if (h0 == 99) h0 = h[chi][k]; else if (h[chi][k] != h0) mixed = 1; }
                    if (mixed) continue;
                    int forced = 0;
                    if (h0 != 99) for (int k = 0; k < q; k++) if (o[k] == 1 && h[chi][k] == h0) forced = 1;
                    if (!forced) pass = 1;
                }
                if (pass) { surv[chi]++; repsurv[chi] = 1; }
            }
        }
        survreps[0] += repsurv[0]; survreps[1] += repsurv[1];
    }
    printf("pair a %d Y %d^%d binmode %s%s: orbits %d (passing the single Y test: chi 0 %ld, chi 1 %ld), binary tuples %ld (passing single %ld), pairs tested %ld | chi 0: %ld pairs survive, %ld orbits | chi 1: %ld pairs survive, %ld orbits\n",
           A_, q, f, binmode, nofilter ? " nofilter" : "", nr, ysurv[0], ysurv[1], nbin, npass, tested, surv[0], survreps[0], surv[1], survreps[1]);
    return 0;
}
