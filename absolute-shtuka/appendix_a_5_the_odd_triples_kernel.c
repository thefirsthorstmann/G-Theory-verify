/* Checks Proposition A.5.5(vii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(vii), for the triples (5, 7, 9), (3, 5, 11) and (3, 5, 13): no closing level N with
   v2(N) = 2 has these three components. After eliminating h by differences the conditions are solved modulo the prime
   2^61 - 1 in U = (p + q)(r - 1) + 1 unknowns, U = 25, 33 and 37; every equation has squared norm at most 8, so every minor
   is at most 8^(U/2) = 2^37.5, 2^49.5 and 2^55.5 in modulus (Hadamard's inequality), below 2^61 - 1, and the elimination is
   exact.

   The method. The kernel contains the component-pair test of appendix_a_5_the_component_pair_sieve_kernel.c unchanged and
   adds the odd triple at a = 2. In a block b an empty cell (kX, kY, kZ) gives f(kY, kZ) + g(kX, kZ) + h(kX, kY) = 0, with
   D hX hY hZ added in the block 0. h is eliminated by differences inside its group (kX, kY); the unknowns are
   F(kY, j) = f(kY, j) - f(kY, 0) and G(kX, j) = g(kX, j) - g(kX, 0), j = 1, ..., r - 1, and D. The arithmetic is modulo
   2^61 - 1, and by the bound above membership modulo the prime is membership over Q. Codes, in order: 1 (R1, D forced 0),
   2 (R2, a singleton of the block 0 forced 0), 5 (R2', a singleton of another block forced 0), 0. Modes:
       J p e q f r g cX cY cZ repfile yfile zfile stride surv_out sample_out
           X = p^e: one representative (the first tuple of repfile); Y = q^f and Z = r^g: lists. Every (y, z) is tested by
           the pair (Z, Y) in setting U (every character, no further requirement), then by the odd triple. The kernel prints
           counts, writes the survivors as y1 .. y6 z1 .. z6 and every stride-th pair-passing triple as code y1 .. y6 z1 .. z6.
       T p e q f r g cX cY cZ infile outfile   lines: muX[6] muY[6] muZ[6]; one odd-triple code per line
       Q infile outfile   lines: p e q f chiX chiY muX[6] muY[6]; one pair code per line
   The drivers are appendix_a_5_the_odd_triple_5_7_9.py, appendix_a_5_the_odd_triples_3_5_11_and_3_5_13.py and
   appendix_a_5_second_program_the_odd_triple_5_7_9_on_further_samples.py.
       cc -O2 -o appendix_a_5_the_odd_triples_kernel appendix_a_5_the_odd_triples_kernel.c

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


typedef unsigned long long u64;
static const u64 MP = (1ULL << 61) - 1;
static inline u64 mmul(u64 a, u64 b) { unsigned __int128 z = (unsigned __int128)a * b; u64 r = (u64)(z & MP) + (u64)(z >> 61);
  return r >= MP ? r - MP : r; }
static inline u64 msub(u64 a, u64 b) { return a >= b ? a - b : a + MP - b; }
static u64 mpw(u64 a, u64 e) { u64 r = 1; while (e) { if (e & 1) r = mmul(r, a); a = mmul(a, a); e >>= 1; } return r; }
static inline u64 mint(int v) { return v >= 0 ? (u64)v : MP - (u64)(-v); }

#define MAXU 128
static u64 BAS[MAXU][MAXU]; static int PIV[MAXU], NB, NU;
static int reduce(u64 *v) {           /* v minus its projection on the basis; 1 if v became zero */
  for (int i = 0; i < NB; i++) { u64 c = v[PIV[i]]; if (c) { const u64 *B = BAS[i];
      for (int j = 0; j < NU; j++) if (B[j]) v[j] = msub(v[j], mmul(c, B[j])); } }
  for (int j = 0; j < NU; j++) if (v[j]) return 0;
  return 1;
}
static void insert(u64 *v) {
  if (reduce(v)) return;
  int pc = 0; while (!v[pc]) pc++;
  u64 inv = mpw(v[pc], MP - 2);
  for (int j = 0; j < NU; j++) BAS[NB][j] = mmul(v[j], inv);
  PIV[NB++] = pc;
}
/* the difference E(kx,ky,a) - E(kx,ky,b) in the reduced coordinates */
static void diffrow(u64 *v, int nu, int q, int r, int kx, int ky, int a, int b, int special, const int *hX, const int *hY, const int *hZ) {
  int nF = q * (r - 1);
  for (int j = 0; j < nu; j++) v[j] = 0;
  if (a) v[ky * (r - 1) + a - 1] = 1;
  if (b) v[ky * (r - 1) + b - 1] = MP - 1;
  if (a) v[nF + kx * (r - 1) + a - 1] = 1;
  if (b) v[nF + kx * (r - 1) + b - 1] = MP - 1;
  if (special) v[nu - 1] = mint(hX[kx] * hY[ky] * (hZ[a] - hZ[b]));
}
static unsigned char O3[64][13][13][13];
static int BID[64], NBID;
static int odd_triple(int p, int e, int q, int f, int r, int g, int cX, int cY, int cZ, const int *xs, const int *ys, const int *zs) {
  int P1 = ipow(p, e - 1), Q1 = ipow(q, f - 1), R1 = ipow(r, g - 1), hX[16], hY[16], hZ[16];
  hfun(p, cX, hX); hfun(q, cY, hY); hfun(r, cZ, hZ);
  NBID = 1; BID[0] = 0; memset(O3[0], 0, sizeof(O3[0]));
  for (int s = 0; s < 64; s++) {
    int cx = xs[s] % P1, kx = xs[s] / P1, cy = ys[s] % Q1, ky = ys[s] / Q1, cz = zs[s] % R1, kz = zs[s] / R1;
    int b = (cx * Q1 + cy) * R1 + cz, t;
    for (t = 0; t < NBID; t++) if (BID[t] == b) break;
    if (t == NBID) { BID[NBID] = b; memset(O3[NBID], 0, sizeof(O3[0])); NBID++; }
    if (O3[t][kx][ky][kz] < 255) O3[t][kx][ky][kz]++;
  }
  int nu = (p + q) * (r - 1) + 1; u64 v[MAXU];
  for (int t = 0; t < NBID; t++) {
    int special = (BID[t] == 0);
    NB = 0; NU = nu;
    for (int kx = 0; kx < p; kx++) for (int ky = 0; ky < q; ky++) { int prev = -1;
      for (int kz = 0; kz < r; kz++) if (!O3[t][kx][ky][kz]) {
        if (prev >= 0) { diffrow(v, nu, q, r, kx, ky, kz, prev, special, hX, hY, hZ); insert(v); }
        prev = kz; } }
    if (special) { for (int j = 0; j < nu; j++) v[j] = 0; v[nu - 1] = 1; if (reduce(v)) return 1; }
    for (int kx = 0; kx < p; kx++) for (int ky = 0; ky < q; ky++) {
      int emp = -1; for (int kz = 0; kz < r; kz++) if (!O3[t][kx][ky][kz]) { emp = kz; break; }
      if (emp < 0) continue;                  /* h(kx, ky) appears in no equation: nothing forced */
      for (int kz = 0; kz < r; kz++) if (O3[t][kx][ky][kz] == 1) {
        diffrow(v, nu, q, r, kx, ky, kz, emp, special, hX, hY, hZ);
        if (reduce(v)) return special ? 2 : 5; } }
  }
  return 0;
}
static void wtuple(FILE *f, const int *a) { for (int j = 0; j < 6; j++) fprintf(f, "%d ", a[j]); }

int main(int argc, char **argv) {
  for (int s = 0; s < 64; s++) for (int j = 0; j < 6; j++) SG[s][j] = ((s >> (5 - j)) & 1) ? -1 : 1;
  if (argc >= 17 && argv[1][0] == 'J') {
    int p = atoi(argv[2]), e = atoi(argv[3]), q = atoi(argv[4]), f = atoi(argv[5]), r = atoi(argv[6]), g = atoi(argv[7]),
        cX = atoi(argv[8]), cY = atoi(argv[9]), cZ = atoi(argv[10]); long stride = atol(argv[14]);
    int *R, *Y, *Z; readtuples(argv[11], &R); int ny = readtuples(argv[12], &Y), nz = readtuples(argv[13], &Z);
    FILE *so = fopen(argv[15], "w"), *sa = fopen(argv[16], "w");
    int xs[64], *YS = malloc(sizeof(int) * 64 * (ny + 1)), *ZS = malloc(sizeof(int) * 64 * (nz + 1));
    dots(R, ipow(p, e), xs);
    for (int i = 0; i < ny; i++) dots(Y + 6 * i, ipow(q, f), YS + 64 * i);
    for (int k = 0; k < nz; k++) dots(Z + 6 * k, ipow(r, g), ZS + 64 * k);
    long cnt[6] = {0}, total = 0, pp = 0;
    for (int i = 0; i < ny; i++) for (int k = 0; k < nz; k++) {
      total++;
      if (test_pair(r, g, q, f, cZ, cY, 0, 0, ZS + 64 * k, YS + 64 * i)) continue;
      pp++;
      int c = odd_triple(p, e, q, f, r, g, cX, cY, cZ, xs, YS + 64 * i, ZS + 64 * k); cnt[c]++;
      if (!c) { wtuple(so, Y + 6 * i); wtuple(so, Z + 6 * k); fprintf(so, "\n"); }
      if (stride > 0 && pp % stride == 0) { fprintf(sa, "%d ", c); wtuple(sa, Y + 6 * i); wtuple(sa, Z + 6 * k); fprintf(sa, "\n"); }
    }
    fclose(so); fclose(sa);
    printf("J total %ld pairpass %ld codes1 %ld codes2 %ld codes5 %ld survive %ld\n", total, pp, cnt[1], cnt[2], cnt[5], cnt[0]);
    return 0;
  }
  if (argc >= 13 && argv[1][0] == 'T') {
    int p = atoi(argv[2]), e = atoi(argv[3]), q = atoi(argv[4]), f = atoi(argv[5]), r = atoi(argv[6]), g = atoi(argv[7]),
        cX = atoi(argv[8]), cY = atoi(argv[9]), cZ = atoi(argv[10]);
    FILE *in = fopen(argv[11], "r"), *out = fopen(argv[12], "w"); int m[18], xs[64], ys[64], zs[64]; long n = 0;
    while (1) { int ok = 1; for (int j = 0; j < 18 && ok; j++) ok = (fscanf(in, "%d", m + j) == 1); if (!ok) break;
      dots(m, ipow(p, e), xs); dots(m + 6, ipow(q, f), ys); dots(m + 12, ipow(r, g), zs);
      fprintf(out, "%d\n", odd_triple(p, e, q, f, r, g, cX, cY, cZ, xs, ys, zs)); n++; }
    fclose(in); fclose(out); printf("mode T: %ld triples\n", n); return 0;
  }
  if (argc >= 4 && argv[1][0] == 'Q') {
    FILE *in = fopen(argv[2], "r"), *out = fopen(argv[3], "w"); int a[6], mx[6], my[6], xs[64], ys[64]; long n = 0;
    while (fscanf(in, "%d %d %d %d %d %d", a, a + 1, a + 2, a + 3, a + 4, a + 5) == 6) {
      for (int j = 0; j < 6; j++) fscanf(in, "%d", mx + j); for (int j = 0; j < 6; j++) fscanf(in, "%d", my + j);
      dots(mx, ipow(a[0], a[1]), xs); dots(my, ipow(a[2], a[3]), ys);
      fprintf(out, "%d\n", test_pair(a[0], a[1], a[2], a[3], a[4], a[5], 0, 0, xs, ys)); n++; }
    fclose(in); fclose(out); printf("mode Q: %ld pairs\n", n); return 0;
  }
  fprintf(stderr, "usage: see header\n"); return 1;
}
