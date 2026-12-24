/* Checks Proposition A.5.5(vi) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(vi): no closing level N has both components 49 and 81; the counts of the tuples modulo
   49 that pass the test at 49 alone, 1,278,720 with h = [k != 0] and 1,255,680 with the Legendre symbol, and the absence of
   survivors with the representative modulo 81.

   The method. The program is written from the statement of the component-pair test and shares no code with
   appendix_a_5_the_pair_49_81_kernel.c. X and Y are odd prime powers of different primes. The X side runs over the orbit
   representatives in two files (one per character at X); the Y side over every tuple (1, y2, ..., y6) of units modulo Y,
   kept when it passes the single test at Y for the character at Y. Every pair with both single tests passing is tested in
   each of the four combinations of characters. Labels: x = s.m mod X, block cX = x mod X/p, cell kX = x div (X/p), and the
   same at Y. In a block (cX, cY) != (0, 0) the value is w(kX) + u(kY): an empty cell is an edge with gain 0, and a
   singleton whose row and column are joined through empty cells is forced to 0 (R2p). In the block (0, 0) the value is
   w + u + D hX(kX) hY(kY): an empty cell (i, j) is an edge with gain g = hX(i) hY(j); with potentials phi_i + psi_j + g = 0
   along a spanning forest, an edge with phi_i + psi_j + g != 0 forces D = 0 (R1), and a singleton (i, j) in one component
   with phi_i + psi_j + g = 0 is forced to 0 (R2). The single test at Y: blocks c != 0 hold a constant (an empty cell forces
   the block to 0, R2p if it holds a singleton); the block 0 holds w + D h(k), empty cells with two different values of h
   force D = 0 (R1), and one value t forces a singleton with h = t to 0 (R2). The code reported is the first of R1, R2, R2p
   that holds.
       cc -O2 -o appendix_a_5_second_program_the_pair_49_81_with_an_enumerated_side appendix_a_5_second_program_the_pair_49_81_with_an_enumerated_side.c
       ./appendix_a_5_second_program_the_pair_49_81_with_an_enumerated_side X Y repsfile_chi0 repsfile_chi1 survivors_out
   For Proposition A.5.5(vi): X = 81, Y = 49, with the representatives modulo 81 in
   data/orbits_for_the_pair_49_81/reps_81_chi0.txt and reps_81_chi1.txt.

   The program prints its counts and does not assert them. Runtime about 5 minutes for (81, 49).
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int X, Y, p, q, PX, QY;
static int hx[2][32], hy[2][32];
static int SG[64][6];

static int legendre(int k, int pr) { k %= pr; if (k < 0) k += pr; if (!k) return 0;
  long r = 1, b = k; int ex = (pr - 1) / 2; while (ex) { if (ex & 1) r = r * b % pr; b = b * b % pr; ex >>= 1; }
  return r == 1 ? 1 : -1; }
static int smallest_prime(int n) { for (int d = 2; d <= n; d++) if (n % d == 0) return d; return n; }
static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

/* single test: lab[64] labels mod Z, r = prime of Z, Rp = Z / r; returns bit flags 1 R1, 2 R2, 4 R2p */
static int occs[8192];
static int single_flags(const int *lab, int r, int Rp, const int *h) {
  int fl = 0;
  for (int s = 0; s < 64; s++) occs[lab[s]]++;
  for (int c = 1; c < Rp; c++) { int h0 = 0, h1 = 0; for (int k = 0; k < r; k++) { int n = occs[c + Rp * k]; if (!n) h0 = 1; else if (n == 1) h1 = 1; }
    if (h0 && h1) fl |= 4; }
  int hs[3] = {0, 0, 0};
  for (int k = 0; k < r; k++) if (!occs[Rp * k]) hs[h[k] + 1] = 1;
  int nh = hs[0] + hs[1] + hs[2];
  if (nh >= 2) fl |= 1;
  else if (nh == 1) { int t = hs[0] ? -1 : (hs[1] ? 0 : 1); for (int k = 0; k < r; k++) if (occs[Rp * k] == 1 && h[k] == t) fl |= 2; }
  for (int s = 0; s < 64; s++) occs[lab[s]] = 0;
  return fl;
}

/* pair test */
#define MAXB 4096
#define MAXC 400
static unsigned char bocc[MAXB][MAXC];
static int touched[80], ntouched, istouched[MAXB];
static int pair_flags(const int *xl, const int *yl, const int *hX, const int *hY) {
  int fl = 0;
  ntouched = 0;
  for (int s = 0; s < 64; s++) {
    int cx = xl[s] % PX, i = xl[s] / PX, cy = yl[s] % QY, j = yl[s] / QY;
    int b = cx * QY + cy;
    if (!istouched[b]) { istouched[b] = 1; touched[ntouched++] = b; }
    if (bocc[b][i * q + j] < 255) bocc[b][i * q + j]++;
  }
  /* the special block (0, 0) is always examined: an entirely empty special block forces D = 0 (R1).
     (An earlier version examined only blocks holding a sign vector, a weaker test;
     it found the same zero survivors at (81, 25) with fewer R1 codes.) */
  if (!istouched[0]) { istouched[0] = 1; touched[ntouched++] = 0; }
  for (int t = 0; t < ntouched; t++) {
    int b = touched[t];
    int special = (b == 0);
    int V = p + q, comp[64], pot[64], stack[64];
    for (int v = 0; v < V; v++) comp[v] = -1;
    for (int root = 0; root < V; root++) {
      if (comp[root] >= 0) continue;
      comp[root] = root; pot[root] = 0; int sp = 0; stack[sp++] = root;
      while (sp) {
        int v = stack[--sp];
        if (v < p) { int i = v; for (int j = 0; j < q; j++) if (!bocc[b][i * q + j]) {
            int g = special ? hX[i] * hY[j] : 0, u = p + j;
            if (comp[u] < 0) { comp[u] = root; pot[u] = -g - pot[v]; stack[sp++] = u; }
            else if (pot[u] + pot[v] + g != 0) fl |= 1; } }
        else { int j = v - p; for (int i = 0; i < p; i++) if (!bocc[b][i * q + j]) {
            int g = special ? hX[i] * hY[j] : 0, u = i;
            if (comp[u] < 0) { comp[u] = root; pot[u] = -g - pot[v]; stack[sp++] = u; }
            else if (pot[u] + pot[v] + g != 0) fl |= 1; } }
      }
    }
    for (int i = 0; i < p; i++) for (int j = 0; j < q; j++) if (bocc[b][i * q + j] == 1 && comp[i] == comp[p + j]) {
      int g = special ? hX[i] * hY[j] : 0;
      if (pot[i] + pot[p + j] + g == 0) fl |= special ? 2 : 4; }
  }
  for (int t = 0; t < ntouched; t++) { int b = touched[t]; memset(bocc[b], 0, MAXC); istouched[b] = 0; }
  return fl;
}

static int code_of(int fl) { return (fl & 1) ? 1 : (fl & 2) ? 2 : (fl & 4) ? 3 : 0; }

int main(int argc, char **argv) {
  if (argc < 6) { fprintf(stderr, "usage\n"); return 2; }
  X = atoi(argv[1]); Y = atoi(argv[2]);
  p = smallest_prime(X); q = smallest_prime(Y); PX = X / p; QY = Y / q;
  if (PX * QY > MAXB || p * q > MAXC) { fprintf(stderr, "too large\n"); return 2; }
  for (int k = 0; k < p; k++) { hx[0][k] = k ? 1 : 0; hx[1][k] = legendre(k, p); }
  for (int k = 0; k < q; k++) { hy[0][k] = k ? 1 : 0; hy[1][k] = legendre(k, q); }
  for (int s = 0; s < 64; s++) for (int j = 0; j < 6; j++) SG[s][j] = ((s >> j) & 1) ? -1 : 1;
  /* reps at X */
  static int reps[2][100000][6]; int nrep[2] = {0, 0};
  static int repl[2][100000][64];
  for (int c = 0; c < 2; c++) {
    FILE *fr = fopen(argv[3 + c], "r"); if (!fr) { fprintf(stderr, "no reps\n"); return 2; }
    while (nrep[c] < 100000 && fscanf(fr, "%d %d %d %d %d %d", &reps[c][nrep[c]][0], &reps[c][nrep[c]][1], &reps[c][nrep[c]][2],
                                   &reps[c][nrep[c]][3], &reps[c][nrep[c]][4], &reps[c][nrep[c]][5]) == 6) nrep[c]++;
    fclose(fr);
    for (int r = 0; r < nrep[c]; r++) for (int s = 0; s < 64; s++) { long v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * reps[c][r][j];
        v %= X; if (v < 0) v += X; repl[c][r][s] = (int)v; }
  }
  FILE *fo = fopen(argv[5], "w");
  int U[4096], nu = 0; for (int u = 1; u < Y; u++) if (gcd(u, Y) == 1) U[nu++] = u;
  long long enumerated = 0, single_pass[2] = {0, 0}, tested[2][2] = {{0}}, surv[2][2] = {{0}}, codes[2][2][4] = {{{0}}};
  long long flagcount[2][2][8] = {{{0}}};
  int part[32], lab[64];
  int y[6]; y[0] = 1;
  for (int a2 = 0; a2 < nu; a2++) for (int a3 = 0; a3 < nu; a3++) for (int a4 = 0; a4 < nu; a4++) for (int a5 = 0; a5 < nu; a5++) {
    y[1] = U[a2]; y[2] = U[a3]; y[3] = U[a4]; y[4] = U[a5];
    for (int s = 0; s < 32; s++) { long v = 0; for (int j = 0; j < 5; j++) v += SG[s][j] * y[j]; v %= Y; if (v < 0) v += Y; part[s] = (int)v; }
    for (int a6 = 0; a6 < nu; a6++) {
      y[5] = U[a6];
      for (int s = 0; s < 32; s++) { int v = part[s] + y[5]; if (v >= Y) v -= Y; lab[s] = v; v = part[s] - y[5]; if (v < 0) v += Y; lab[s + 32] = v; }
      /* s index: bit j (j < 5) of s gives the sign of entry j; bit 5 the sign of entry 6 (s >= 32 means minus) */
      enumerated++;
      for (int cy = 0; cy < 2; cy++) {
        int sf = single_flags(lab, q, QY, hy[cy]);
        if (sf) continue;
        single_pass[cy]++;
        for (int cx = 0; cx < 2; cx++) for (int r = 0; r < nrep[cx]; r++) {
          tested[cx][cy]++;
          int fl = pair_flags(repl[cx][r], lab, hx[cx], hy[cy]);
          flagcount[cx][cy][fl]++;
          codes[cx][cy][code_of(fl)]++;
          if (!fl) { surv[cx][cy]++; fprintf(fo, "%d %d %d %d %d %d %d %d %d\n", cx, cy, r, y[0], y[1], y[2], y[3], y[4], y[5]); }
        }
      }
    }
  }
  fclose(fo);
  printf("pair (X=%d reps, Y=%d enumerated): tuples enumerated %lld; passing the single test at Y: chi0 %lld chi1 %lld; reps at X: chi0 %d chi1 %d\n",
         X, Y, enumerated, single_pass[0], single_pass[1], nrep[0], nrep[1]);
  long long tot = 0;
  for (int cx = 0; cx < 2; cx++) for (int cy = 0; cy < 2; cy++) {
    printf("  chi(X %d, Y %d): tested %lld survive %lld [R1 %lld R2 %lld R2p %lld]; flag sets:", cx, cy, tested[cx][cy], surv[cx][cy],
           codes[cx][cy][1], codes[cx][cy][2], codes[cx][cy][3]);
    for (int fl = 0; fl < 8; fl++) if (flagcount[cx][cy][fl]) printf(" %d:%lld", fl, flagcount[cx][cy][fl]);
    printf("\n");
    tot += surv[cx][cy];
  }
  printf("TOTAL SURVIVING %lld\n", tot);
  return 0;
}
