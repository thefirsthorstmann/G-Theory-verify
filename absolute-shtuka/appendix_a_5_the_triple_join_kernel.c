/* Checks Proposition A.5.5(v) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(v): no closing level N has v2(N) = a and both components of one of the twelve: a <= 1
   with (5, 11), (7, 11), (5, 9) or (7, 9); a = 3 with (3, 11), (3, 13), (5, 7), (5, 9), (5, 11), (5, 13), (7, 9) or
   (7, 11). The binary class of Proposition A.5.1(B) is joined to two odd components X = p^e and Y = q^f.

   The method. Per sign vector s the kernel takes the binary class r(s) of Proposition A.5.1(B) (for a <= 1, kappa(s) =
   (P(s) - 1) mod 2, two classes, special class eps; for a >= 2, ((s.mu2 mod 2^a) + 2^(a-1) kappa(s)) mod 2^a, halved,
   2^(a-1) classes, special class eps 2^(a-2)), and x = s.muX mod X = cX + p^(e-1) kX, y = s.muY mod Y = cY + q^(f-1) kY.
   The blocks are (r, cX, cY) and the cells (kX, kY). In the special block (r*, 0, 0) the value is u(kX) + v(kY) +
   D hX(kX) hY(kY) with D != 0, decided as a gain graph with integer potentials; in every other block it is u(kX) + v(kY),
   decided by the union of empty cells. An empty cell has value 0, a singly occupied cell a nonzero value. Codes, in order:
   1 (R1, D forced 0), 2 (R2, a singleton of the special block forced 0), 5 (R2', a singleton of another block forced 0),
   0 (survives); eps = 2 means that a configuration survives when it survives for eps 0 or for eps 1 (the code reported is
   that of eps 0). A configuration is first tested by the binary-pair test of Proposition A.5.5(iv) at X and at Y, each with
   eps free, and then by the triple test with eps free: this is the decision. The kernel counts besides the configurations
   for which one value of eps passes all three tests (the joint count). With a = -1 the binary class collapses to one class
   with special class 0, which is the component-pair test of Proposition A.5.5(ii), used as a control. Modes:
       T a p e q f chiX chiY repsX candY binfile y0 y1 surv_out max_write   every (binary tuple, X representative, Y
           candidate with index in [y0, y1)); binfile "-" when a <= 1; survivors written as bidx xidx y1 .. y6
       X infile outfile   lines: a p e q f chiX chiY eps mu2[6] muX[6] muY[6]; one code of the triple test per line
   The drivers are appendix_a_5_the_triple_join.py and appendix_a_5_the_pairs_5_9_and_7_9_at_a_at_most_1.py.
       cc -O2 -o appendix_a_5_the_triple_join_kernel appendix_a_5_the_triple_join_kernel.c

   The kernel prints counts and does not assert them.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int SG[64][6], KAP[64];
static int ipow(int b, int e) { int r = 1; while (e-- > 0) r *= b; return r; }
static int legendre(int a, int p) { a %= p; if (a < 0) a += p; if (!a) return 0; long r = 1, b = a; int ex = (p - 1) / 2;
  while (ex) { if (ex & 1) r = r * b % p; b = b * b % p; ex >>= 1; } return r == 1 ? 1 : -1; }
static void hfun(int p, int chi, int *h) { h[0] = 0; for (int k = 1; k < p; k++) h[k] = chi ? legendre(k, p) : 1; }
static void dots(const int *mu, int mod, int *out) { for (int s = 0; s < 64; s++) { long t = 0;
  for (int j = 0; j < 6; j++) t += (long)SG[s][j] * mu[j]; t %= mod; if (t < 0) t += mod; out[s] = (int)t; } }
static void bclass(const int *mu2, int a, int *out) {
  if (a == -1) { for (int s = 0; s < 64; s++) out[s] = 0; return; }
  if (a <= 1) { for (int s = 0; s < 64; s++) out[s] = KAP[s]; return; }
  dots(mu2, 1 << a, out); for (int s = 0; s < 64; s++) out[s] = ((out[s] + (KAP[s] << (a - 1))) % (1 << a)) >> 1; }
static int nclasses(int a) { return a == -1 ? 1 : (a <= 1 ? 2 : 1 << (a - 1)); }
static int rstar(int a, int eps) { return a == -1 ? 0 : (a <= 1 ? eps : eps * (1 << (a - 2))); }

/* ---- the binary-pair test of Proposition A.5.5(iv) (as in appendix_a_5_the_full_binary_joint_kernel.c, test_bin1) ---- */
static unsigned char OC[4096][32];
static unsigned char TB[4096];
static int test_bin1(int a, int q, int f, int chi, int needB, int eps, const int *rs, const int *ys) {
  int Q1 = ipow(q, f - 1), h[32], touched[65], nt = 0, code = 0, R0 = rstar(a, eps) * Q1;
  hfun(q, chi, h);
  for (int s = 0; s < 64; s++) { int row = rs[s] * Q1 + ys[s] % Q1, k = ys[s] / Q1;
    if (!TB[row]) { TB[row] = 1; touched[nt++] = row; memset(OC[row], 0, 32); }
    if (OC[row][k] < 255) OC[row][k]++; }
  if (!TB[R0]) { TB[R0] = 1; touched[nt++] = R0; memset(OC[R0], 0, 32); }
  int hv = 99, mixed = 0;
  for (int k = 0; k < q; k++) if (!OC[R0][k]) { if (hv == 99) hv = h[k]; else if (h[k] != hv) mixed = 1; }
  if (mixed) code = 1;
  else if (hv != 99) { for (int k = 0; k < q; k++) if (OC[R0][k] == 1 && h[k] == hv) { code = 2; break; } }
  if (!code) for (int t = 0; t < nt && !code; t++) { int row = touched[t]; if (row == R0) continue; int e0 = 0, e1 = 0;
    for (int k = 0; k < q; k++) { if (!OC[row][k]) e0 = 1; if (OC[row][k] == 1) e1 = 1; } if (e0 && e1) code = 5; }
  if (!code && needB) { int ok = 1;
    for (int t = 0; t < nt && ok; t++) { int row = touched[t]; if (row == R0) continue; int e0 = 0;
      for (int k = 0; k < q; k++) if (!OC[row][k]) e0 = 1; if (!e0) ok = 0; }
    if (ok) { int e = 0; for (int k = 1; k < q; k++) if (!OC[R0][k]) e = 1; if (!e) ok = 0; }
    if (ok) code = 4; }
  for (int t = 0; t < nt; t++) TB[touched[t]] = 0;
  return code;
}

/* ---- the triple test ---- */
#define MAXB 8192
static unsigned char OCC[MAXB][13][13];
static unsigned char IST[MAXB];
static int TL[MAXB], NT;
static int uf[32];
static int fnd(int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; }
static void touch(int b) { if (!IST[b]) { IST[b] = 1; TL[NT++] = b; memset(OCC[b], 0, sizeof(OCC[b])); } }
static void fill(int P1, int Q1, const int *rs, const int *xs, const int *ys) {
  NT = 0;
  for (int s = 0; s < 64; s++) {
    int cx = xs[s] % P1, kx = xs[s] / P1, cy = ys[s] % Q1, ky = ys[s] / Q1, b = (rs[s] * P1 + cx) * Q1 + cy;
    touch(b); if (OCC[b][kx][ky] < 255) OCC[b][kx][ky]++;
  }
}
static void clear_blocks(void) { for (int t = 0; t < NT; t++) IST[TL[t]] = 0; NT = 0; }
static int eval_triple(int p, int q, const int *hX, const int *hY, int bs) {
  touch(bs);
  int code = 0, comp[32], kk[32], V = p + q, nc = 0, st[32];
  for (int v = 0; v < V; v++) comp[v] = -1;
  for (int v0 = 0; v0 < V && !code; v0++) {
    if (comp[v0] >= 0) continue;
    comp[v0] = nc; kk[v0] = 0; int sp = 0; st[sp++] = v0;
    while (sp && !code) {
      int v = st[--sp];
      if (v < p) { for (int r2 = 0; r2 < q; r2++) if (!OCC[bs][v][r2]) {
          int u = p + r2, want = kk[v] + hX[v] * hY[r2];
          if (comp[u] < 0) { comp[u] = nc; kk[u] = want; st[sp++] = u; } else if (kk[u] != want) { code = 1; break; } } }
      else { int r2 = v - p; for (int r1 = 0; r1 < p; r1++) if (!OCC[bs][r1][r2]) {
          int want = kk[v] - hX[r1] * hY[r2];
          if (comp[r1] < 0) { comp[r1] = nc; kk[r1] = want; st[sp++] = r1; } else if (kk[r1] != want) { code = 1; break; } } }
    }
    nc++;
  }
  if (!code) for (int r1 = 0; r1 < p && !code; r1++) for (int r2 = 0; r2 < q; r2++)
    if (OCC[bs][r1][r2] == 1 && comp[r1] == comp[p + r2] && kk[r1] - kk[p + r2] + hX[r1] * hY[r2] == 0) { code = 2; break; }
  if (!code) for (int t = 0; t < NT && !code; t++) {
    int b = TL[t]; if (b == bs) continue;
    for (int v = 0; v < V; v++) uf[v] = v;
    for (int r1 = 0; r1 < p; r1++) for (int r2 = 0; r2 < q; r2++) if (!OCC[b][r1][r2]) { int x = fnd(r1), y = fnd(p + r2); if (x != y) uf[x] = y; }
    for (int r1 = 0; r1 < p && !code; r1++) for (int r2 = 0; r2 < q; r2++) if (OCC[b][r1][r2] == 1 && fnd(r1) == fnd(p + r2)) { code = 5; break; }
  }
  return code;
}
static int triple_code(int a, int p, int e, int q, int f, int chiX, int chiY, int eps, const int *rs, const int *xs, const int *ys) {
  int P1 = ipow(p, e - 1), Q1 = ipow(q, f - 1), hX[16], hY[16];
  hfun(p, chiX, hX); hfun(q, chiY, hY);
  fill(P1, Q1, rs, xs, ys);
  int c;
  if (eps < 2 || a == -1) c = eval_triple(p, q, hX, hY, rstar(a, eps < 2 ? eps : 0) * P1 * Q1);
  else { int c0 = eval_triple(p, q, hX, hY, rstar(a, 0) * P1 * Q1);
    c = c0 ? (eval_triple(p, q, hX, hY, rstar(a, 1) * P1 * Q1) ? c0 : 0) : 0; }
  clear_blocks();
  return c;
}

static int readtuples(const char *fn, int **out) {
  FILE *f = fopen(fn, "r"); if (!f) { perror(fn); exit(1); }
  int cap = 1024, n = 0, *a = malloc(sizeof(int) * 6 * cap), v[6];
  while (fscanf(f, "%d %d %d %d %d %d", v, v + 1, v + 2, v + 3, v + 4, v + 5) == 6) {
    if (n == cap) { cap *= 2; a = realloc(a, sizeof(int) * 6 * cap); } memcpy(a + 6 * n, v, sizeof(v)); n++; }
  fclose(f); *out = a; return n;
}

int main(int argc, char **argv) {
  for (int s = 0; s < 64; s++) { int P = 0; for (int j = 0; j < 6; j++) { SG[s][j] = ((s >> (5 - j)) & 1) ? -1 : 1; P += SG[s][j] == 1; }
    KAP[s] = ((P - 1) % 2 + 2) % 2; }
  if (argc >= 16 && argv[1][0] == 'T') {
    int a = atoi(argv[2]), p = atoi(argv[3]), e = atoi(argv[4]), q = atoi(argv[5]), f = atoi(argv[6]), cX = atoi(argv[7]), cY = atoi(argv[8]);
    long y0 = atol(argv[12]), y1 = atol(argv[13]), maxw = atol(argv[15]);
    int X = ipow(p, e), Y = ipow(q, f), P1 = ipow(p, e - 1), Q1 = ipow(q, f - 1), R = nclasses(a);
    if ((long)R * P1 * Q1 > MAXB || p > 13 || q > 13) { fprintf(stderr, "too many blocks or too large a prime\n"); return 2; }
    int *B, nb; static int one[6] = {1, 1, 1, 1, 1, 1};
    if (a >= 2) nb = readtuples(argv[11], &B); else { nb = 1; B = one; }
    int *RS = malloc(sizeof(int) * 64 * nb); for (int b = 0; b < nb; b++) bclass(B + 6 * b, a, RS + 64 * b);
    int *RX; int nr = readtuples(argv[9], &RX);
    int *XS = malloc(sizeof(int) * 64 * (nr ? nr : 1)); for (int i = 0; i < nr; i++) dots(RX + 6 * i, X, XS + 64 * i);
    unsigned char *PX = malloc((size_t)nb * (nr ? nr : 1));
    for (int b = 0; b < nb; b++) for (int i = 0; i < nr; i++)
      PX[(size_t)b * nr + i] = a == -1 ? 3 : (unsigned char)((test_bin1(a, p, e, cX, 0, 0, RS + 64 * b, XS + 64 * i) == 0) |
                                                         ((test_bin1(a, p, e, cX, 0, 1, RS + 64 * b, XS + 64 * i) == 0) << 1));
    int *C; long nc = readtuples(argv[10], &C); if (y1 > nc) y1 = nc; if (y0 > y1) y0 = y1;
    int P1Q1 = P1 * Q1, hX[16], hY[16]; hfun(p, cX, hX); hfun(q, cY, hY);
    int bs0 = rstar(a, 0) * P1Q1, bs1 = rstar(a, 1) * P1Q1;
    FILE *so = fopen(argv[14], "w"); long total = 0, pfx = 0, pfy = 0, tested = 0, sreg = 0, sjoint = 0, written = 0, cnt[6] = {0};
    int ys[64];
    for (long j = y0; j < y1; j++) {
      dots(C + 6 * j, Y, ys);
      for (int b = 0; b < nb; b++) {
        const int *rs = RS + 64 * b;
        int py = a == -1 ? 3 : ((test_bin1(a, q, f, cY, 0, 0, rs, ys) == 0) | ((test_bin1(a, q, f, cY, 0, 1, rs, ys) == 0) << 1));
        for (int i = 0; i < nr; i++) {
          int px = PX[(size_t)b * nr + i]; total++;
          if (!px) { pfx++; continue; }
          if (!py) { pfy++; continue; }
          tested++;
          fill(P1, Q1, rs, XS + 64 * i, ys);
          int c0 = eval_triple(p, q, hX, hY, bs0), c1 = -1, reg, joint;
          if (a == -1) { reg = c0 == 0; joint = reg; }
          else if (c0) { c1 = eval_triple(p, q, hX, hY, bs1); reg = c1 == 0; joint = (c1 == 0) && (px & py & 2); }
          else { reg = 1; if (px & py & 1) joint = 1; else { c1 = eval_triple(p, q, hX, hY, bs1); joint = (c1 == 0) && (px & py & 2); } }
          clear_blocks();
          if (reg) { sreg++; if (written < maxw) { fprintf(so, "%d %d %d %d %d %d %d %d\n", b, i, C[6*j], C[6*j+1], C[6*j+2], C[6*j+3], C[6*j+4], C[6*j+5]); written++; } }
          else cnt[c0]++;
          if (joint) sjoint++;
        }
      }
    }
    fclose(so);
    printf("a %d X %d^%d Y %d^%d chiX %d chiY %d bin %d reps %d cand %ld..%ld total %ld prefilterX %ld prefilterY %ld tested %ld survive %ld joint %ld R1 %ld R2 %ld R2p %ld\n",
           a, p, e, q, f, cX, cY, nb, nr, y0, y1, total, pfx, pfy, tested, sreg, sjoint, cnt[1], cnt[2], cnt[5]);
    return 0;
  }
  if (argc >= 4 && argv[1][0] == 'X') {
    FILE *in = fopen(argv[2], "r"), *out = fopen(argv[3], "w"); if (!in || !out) { perror("X"); return 1; }
    int h[8], m2[6], mx[6], my[6], rs[64], xs[64], ys[64]; long n = 0;
    while (fscanf(in, "%d %d %d %d %d %d %d %d", h, h + 1, h + 2, h + 3, h + 4, h + 5, h + 6, h + 7) == 8) {
      for (int j = 0; j < 6; j++) if (fscanf(in, "%d", m2 + j) != 1) return 3;
      for (int j = 0; j < 6; j++) if (fscanf(in, "%d", mx + j) != 1) return 3;
      for (int j = 0; j < 6; j++) if (fscanf(in, "%d", my + j) != 1) return 3;
      int a = h[0], p = h[1], e = h[2], q = h[3], f = h[4];
      bclass(m2, a, rs); dots(mx, ipow(p, e), xs); dots(my, ipow(q, f), ys);
      fprintf(out, "%d\n", triple_code(a, p, e, q, f, h[5], h[6], h[7], rs, xs, ys)); n++; }
    fclose(in); fclose(out); printf("mode X: %ld triples\n", n); return 0;
  }
  fprintf(stderr, "usage: see header\n"); return 1;
}
