/* Checks Proposition A.5.5(vi) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(vi): no closing level N has both components 49 and 81. Of the 42^5 = 130,691,232 tuples
   (1, x2, ..., x6) of units modulo 49, 1,278,720 pass the test at 49 alone with h = [k != 0] and 1,255,680 with the
   Legendre symbol, and none of them passes the pair test with the one representative modulo 81 that passes there.

   The method. The kernel contains the component-pair test of appendix_a_5_the_component_pair_sieve_kernel.c unchanged
   (gain graphs with exact integer potentials; for two odd components X = p^e and Y = q^f, in the block (0, 0) the value
   w(kX) + u(kY) + d hX(kX) hY(kY) with d != 0, in every other block w(kX) + u(kY); codes, in order: 1 (R1, d forced 0),
   2 (R2, a singleton of the block (0, 0) forced 0), 5 (R2', a singleton of another block forced 0), 3 and 4 (the value B at
   X or at Y forced 0, not used here), 0 (survives)), with its modes P, X and S, and adds mode G, which generates one side:
       G p e q f chiX chiY repsX ysurv_out lo hi
           the tuples (1, u[i2], ..., u[i6]) over the units u of q^f with i2 in [lo, hi); each is kept when it passes the
           single-component test at q^f with chiY, and each kept tuple is pair-tested against every X representative;
           survivors are written in full as xidx y1 .. y6; the counts enumerated, single, tested, survive, R1, R2 and R2p
           are printed.
   The driver is appendix_a_5_the_pair_49_81.py.
       cc -O2 -o appendix_a_5_the_pair_49_81_kernel appendix_a_5_the_pair_49_81_kernel.c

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
  if (argc >= 12 && argv[1][0] == 'G') {
    int p = atoi(argv[2]), e = atoi(argv[3]), q = atoi(argv[4]), f = atoi(argv[5]), cX = atoi(argv[6]), cY = atoi(argv[7]);
    int lo = atoi(argv[10]), hi = atoi(argv[11]);
    int X = ipow(p, e), Y = ipow(q, f), *R; int nr = readtuples(argv[8], &R);
    int *RX = malloc(sizeof(int) * 64 * (nr ? nr : 1)); for (int i = 0; i < nr; i++) dots(R + 6 * i, X, RX + 64 * i);
    int U[256], nu = 0; for (int u = 1; u < Y; u++) if (u % q) U[nu++] = u;
    if (hi > nu) hi = nu;
    FILE *so = fopen(argv[9], "w"); long enumerated = 0, single = 0, tested = 0, surv = 0, cnt[6] = {0};
    int t[6], ys[64]; t[0] = 1;
    for (int i2 = lo; i2 < hi; i2++) for (int i3 = 0; i3 < nu; i3++) for (int i4 = 0; i4 < nu; i4++) for (int i5 = 0; i5 < nu; i5++) for (int i6 = 0; i6 < nu; i6++) {
      t[1] = U[i2]; t[2] = U[i3]; t[3] = U[i4]; t[4] = U[i5]; t[5] = U[i6]; enumerated++;
      dots(t, Y, ys);
      if (test_single(q, f, cY, ys)) continue;
      single++;
      for (int i = 0; i < nr; i++) { int c = test_pair(p, e, q, f, cX, cY, 0, 0, RX + 64 * i, ys); cnt[c]++; tested++;
        if (!c) { surv++; fprintf(so, "%d %d %d %d %d %d %d\n", i, t[0], t[1], t[2], t[3], t[4], t[5]); } }
    }
    fclose(so);
    printf("G X %d^%d Y %d^%d chiX %d chiY %d reps %d i2 %d..%d enumerated %ld single %ld tested %ld survive %ld R1 %ld R2 %ld R2p %ld\n",
           p, e, q, f, cX, cY, nr, lo, hi, enumerated, single, tested, surv, cnt[1], cnt[2], cnt[5]);
    return 0;
  }
  fprintf(stderr, "usage: see header\n"); return 1;
}
