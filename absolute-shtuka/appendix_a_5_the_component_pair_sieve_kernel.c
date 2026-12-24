/* Checks Proposition A.5.5(ii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(ii): no closing level N has both components of one of the 22 pairs listed there. For
   two odd prime powers X = p^e and Y = q^f, the cell coordinates of a sign vector s are x = s.muX mod X and y = s.muY mod Y,
   the block is (x mod p^(e-1), y mod q^(f-1)) and the cell inside the block is (x div p^(e-1), y div q^(f-1)). In the block
   (0, 0) the value is w(kX) + u(kY) + d hX(kX) hY(kY) with d != 0; in every other block it is w(kX) + u(kY). An empty cell
   has value 0 and a cell holding one sign vector a nonzero value.

   The method. The kernel decides the forcing by gain graphs with exact integer potentials: in the block (0, 0) the gain of
   an empty cell is d hX hY, in the other blocks it is 0. Codes, in order: 1 (R1, d forced 0), 2 (R2, a singleton of the
   block (0, 0) forced 0), 5 (R2', a singleton of another block forced 0), 3 and 4 (the value B at X or at Y forced 0, used
   only at the least closing level, not by the statement), 0 (survives). Modes:
       P p e q f chiX chiY needBX needBY repsX candY survivors_out max_write   every pair of a representative and a candidate
       X infile outfile   one configuration per line (p e q f chiX chiY needBX needBY muX[6] muY[6]); one code per line
       S p e chi infile outfile   the single-component test of Definition A.5.3 at p^e; one code per line
   The drivers are appendix_a_5_the_component_pair_sieve.py and the programs of Proposition A.5.5(iii) to (vii).
       cc -O2 -o appendix_a_5_the_component_pair_sieve_kernel appendix_a_5_the_component_pair_sieve_kernel.c

   The kernel prints counts and does not assert them.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int SG[64][6];
static int ipow(int b, int e) { int r = 1; while (e-- > 0) r *= b; return r; }
static int legendre(int a, int p) { a %= p; if (a < 0) a += p; if (!a) return 0; long r = 1, b = a; int ex = (p - 1) / 2;
  while (ex) { if (ex & 1) r = r * b % p; b = b * b % p; ex >>= 1; } return r == 1 ? 1 : -1; }
static void hfun(int p, int chi, int *h) { h[0] = 0; for (int k = 1; k < p; k++) h[k] = chi ? legendre(k, p) : 1; }
static void dots(const int *mu, int mod, int *out) { for (int s = 0; s < 64; s++) { long t = 0;
  for (int j = 0; j < 6; j++) t += (long)SG[s][j] * mu[j]; t %= mod; if (t < 0) t += mod; out[s] = (int)t; } }

#define MAXV 64
static int uf[MAXV];
static int fnd(int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; }

/* occupancy storage: blocks up to 4096, cells up to 13*13 */
static unsigned char OCC[4096][13][13];
static int touched[4096], ntouched;
static unsigned char istouched[4096];

static int test_pair(int p, int e, int q, int f, int chiX, int chiY, int nbX, int nbY, const int *xs, const int *ys) {
  int P1 = ipow(p, e - 1), Q1 = ipow(q, f - 1), hX[16], hY[16];
  hfun(p, chiX, hX); hfun(q, chiY, hY);
  ntouched = 0;
  for (int s = 0; s < 64; s++) {
    int cx = xs[s] % P1, kx = xs[s] / P1, cy = ys[s] % Q1, ky = ys[s] / Q1, b = cx * Q1 + cy;
    if (!istouched[b]) { istouched[b] = 1; touched[ntouched++] = b; memset(OCC[b], 0, sizeof(OCC[b])); }
    if (OCC[b][kx][ky] < 255) OCC[b][kx][ky]++;
  }
  if (!istouched[0]) { istouched[0] = 1; touched[ntouched++] = 0; memset(OCC[0], 0, sizeof(OCC[0])); }
  int code = 0;
  /* block (0,0): gain graph */
  int comp[32], kk[32], V = p + q, nc = 0, st[32];
  for (int v = 0; v < V; v++) comp[v] = -1;
  for (int v0 = 0; v0 < V && !code; v0++) {
    if (comp[v0] >= 0) continue;
    comp[v0] = nc; kk[v0] = 0; int sp = 0; st[sp++] = v0;
    while (sp && !code) {
      int v = st[--sp];
      if (v < p) { for (int r2 = 0; r2 < q; r2++) if (!OCC[0][v][r2]) {
          int u = p + r2, want = kk[v] + hX[v] * hY[r2];
          if (comp[u] < 0) { comp[u] = nc; kk[u] = want; st[sp++] = u; } else if (kk[u] != want) { code = 1; break; } } }
      else { int r2 = v - p; for (int r1 = 0; r1 < p; r1++) if (!OCC[0][r1][r2]) {
          int want = kk[v] - hX[r1] * hY[r2];
          if (comp[r1] < 0) { comp[r1] = nc; kk[r1] = want; st[sp++] = r1; } else if (kk[r1] != want) { code = 1; break; } } }
    }
    nc++;
  }
  if (!code) for (int r1 = 0; r1 < p && !code; r1++) for (int r2 = 0; r2 < q; r2++)
    if (OCC[0][r1][r2] == 1 && comp[r1] == comp[p + r2] && kk[r1] - kk[p + r2] + hX[r1] * hY[r2] == 0) { code = 2; break; }
  /* other blocks: union-find by empty cells; R2' */
  int colsOne = 1, rowsOne = 1;   /* for R3 / R4 over the other blocks */
  if (!code) for (int t = 0; t < ntouched && !code; t++) {
    int b = touched[t]; if (b == 0) continue;
    for (int v = 0; v < V; v++) uf[v] = v;
    for (int r1 = 0; r1 < p; r1++) for (int r2 = 0; r2 < q; r2++) if (!OCC[b][r1][r2]) { int a = fnd(r1), c = fnd(p + r2); if (a != c) uf[a] = c; }
    for (int r1 = 0; r1 < p && !code; r1++) for (int r2 = 0; r2 < q; r2++) if (OCC[b][r1][r2] == 1 && fnd(r1) == fnd(p + r2)) { code = 5; break; }
    for (int r2 = 1; r2 < q; r2++) if (fnd(p + r2) != fnd(p)) colsOne = 0;
    for (int r1 = 1; r1 < p; r1++) if (fnd(r1) != fnd(0)) rowsOne = 0;
  }
  if (!code && nbX) {
    int ok = colsOne;
    for (int r2 = 1; r2 < q && ok; r2++) if (comp[p + r2] != comp[p] || hY[r2] - kk[p + r2] != hY[0] - kk[p]) ok = 0;
    if (ok) code = 3;
  }
  if (!code && nbY) {
    int ok = rowsOne;
    for (int r1 = 1; r1 < p && ok; r1++) if (comp[r1] != comp[0] || kk[r1] + hX[r1] != kk[0] + hX[0]) ok = 0;
    if (ok) code = 4;
  }
  for (int t = 0; t < ntouched; t++) istouched[touched[t]] = 0;
  return code;
}

static int test_single(int p, int e, int chi, const int *xs) {
  int P1 = ipow(p, e - 1), h[16]; hfun(p, chi, h);
  static int occ0[16]; static int ob[2187][16]; static unsigned char tb[2187]; int tl[64], nt = 0;
  memset(occ0, 0, sizeof(occ0));
  for (int s = 0; s < 64; s++) { int c = xs[s] % P1, k = xs[s] / P1;
    if (c == 0) occ0[k]++; else { if (!tb[c]) { tb[c] = 1; tl[nt++] = c; memset(ob[c], 0, sizeof(ob[c])); } ob[c][k]++; } }
  /* block 0: unknowns (c, d); equations c + d h(k) = 0 at empty k. rank over Q of rows (1, h(k)) */
  int r1a = 0, r1b = 0, rank = 0, code = 0;
  for (int k = 0; k < p; k++) if (!occ0[k]) {
    if (rank == 0) { r1a = 1; r1b = h[k]; rank = 1; } else if (rank == 1 && h[k] != r1b) rank = 2; }
  if (rank == 2) code = 1;
  if (!code && rank == 1) for (int k = 0; k < p; k++) if (occ0[k] == 1 && h[k] == r1b) { code = 2; break; }
  if (!code) for (int t = 0; t < nt; t++) { int c = tl[t], e0 = 0, e1 = 0;
    for (int k = 0; k < p; k++) { if (ob[c][k] == 0) e0 = 1; if (ob[c][k] == 1) e1 = 1; } if (e0 && e1) { code = 5; break; } }
  for (int t = 0; t < nt; t++) tb[tl[t]] = 0;
  (void)r1a; return code;
}

static int readtuples(const char *fn, int **out) {
  FILE *f = fopen(fn, "r"); if (!f) { perror(fn); exit(1); }
  int cap = 1024, n = 0, *a = malloc(sizeof(int) * 6 * cap), v[6];
  while (fscanf(f, "%d %d %d %d %d %d", v, v + 1, v + 2, v + 3, v + 4, v + 5) == 6) {
    if (n == cap) { cap *= 2; a = realloc(a, sizeof(int) * 6 * cap); } memcpy(a + 6 * n, v, sizeof(v)); n++; }
  fclose(f); *out = a; return n;
}

int main(int argc, char **argv) {
  for (int s = 0; s < 64; s++) for (int j = 0; j < 6; j++) SG[s][j] = ((s >> (5 - j)) & 1) ? -1 : 1;
  if (argc >= 2 && argv[1][0] == 'P') {
    int p = atoi(argv[2]), e = atoi(argv[3]), q = atoi(argv[4]), f = atoi(argv[5]), cX = atoi(argv[6]), cY = atoi(argv[7]),
        bX = atoi(argv[8]), bY = atoi(argv[9]), maxw = atoi(argv[13]);
    int *R, *C; int nr = readtuples(argv[10], &R), ncand = readtuples(argv[11], &C);
    int X = ipow(p, e), Y = ipow(q, f);
    int *RX = malloc(sizeof(int) * 64 * nr); for (int i = 0; i < nr; i++) dots(R + 6 * i, X, RX + 64 * i);
    FILE *so = fopen(argv[12], "w"); long cnt[6] = {0}, tested = 0, written = 0; int ys[64];
    for (int j = 0; j < ncand; j++) { dots(C + 6 * j, Y, ys);
      for (int i = 0; i < nr; i++) { int c = test_pair(p, e, q, f, cX, cY, bX, bY, RX + 64 * i, ys); cnt[c]++; tested++;
        if (!c && written < maxw) { fprintf(so, "%d %d %d %d %d %d %d\n", i, C[6*j], C[6*j+1], C[6*j+2], C[6*j+3], C[6*j+4], C[6*j+5]); written++; } } }
    fclose(so);
    printf("X %d^%d Y %d^%d chiX %d chiY %d needBX %d needBY %d reps %d cand %d tested %ld survive %ld R1 %ld R2 %ld R2p %ld R3 %ld R4 %ld\n",
           p, e, q, f, cX, cY, bX, bY, nr, ncand, tested, cnt[0], cnt[1], cnt[2], cnt[5], cnt[3], cnt[4]);
    return 0;
  }
  if (argc >= 2 && argv[1][0] == 'X') {
    FILE *in = fopen(argv[2], "r"), *out = fopen(argv[3], "w"); int a[8], mx[6], my[6], xs[64], ys[64]; long n = 0;
    while (fscanf(in, "%d %d %d %d %d %d %d %d", a, a+1, a+2, a+3, a+4, a+5, a+6, a+7) == 8) {
      for (int j = 0; j < 6; j++) fscanf(in, "%d", mx + j); for (int j = 0; j < 6; j++) fscanf(in, "%d", my + j);
      dots(mx, ipow(a[0], a[1]), xs); dots(my, ipow(a[2], a[3]), ys);
      fprintf(out, "%d\n", test_pair(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], xs, ys)); n++; }
    fclose(in); fclose(out); printf("mode X: %ld pairs\n", n); return 0;
  }
  if (argc >= 2 && argv[1][0] == 'S') {
    int p = atoi(argv[2]), e = atoi(argv[3]), chi = atoi(argv[4]); int *T; int n = readtuples(argv[5], &T), xs[64];
    FILE *out = fopen(argv[6], "w"); long cnt[6] = {0};
    for (int i = 0; i < n; i++) { dots(T + 6 * i, ipow(p, e), xs); int c = test_single(p, e, chi, xs); cnt[c]++; fprintf(out, "%d\n", c); }
    fclose(out); printf("mode S: %d^%d chi %d tuples %d survive %ld codes1 %ld codes2 %ld codes5 %ld\n", p, e, chi, n, cnt[0], cnt[1], cnt[2], cnt[5]);
    return 0;
  }
  fprintf(stderr, "usage: see header\n"); return 1;
}
