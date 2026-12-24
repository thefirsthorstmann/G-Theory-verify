/* Checks Proposition A.5.5(iv) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(iv): no closing level N has an odd prime factor and 2^6 exactly dividing N, nor any of
   the 37 cells (a, Y), v2(N) = a and Y a component of N, listed there. By Proposition A.5.1(B) the binary classes of a
   six-tuple are, with kappa(s) = (P(s) - 1) mod 2 and P(s) the number of plus signs, r(s) = kappa(s) for a <= 1 (two
   classes, special class eps) and r(s) = ((s.m mod 2^a) + 2^(a-1) kappa(s)) mod 2^a, halved, for a >= 2 (2^(a-1) classes,
   special class eps 2^(a-2)), eps being 0 or 1.

   The method. The kernel joins the binary class to one odd component Y = q^f: the rows are (r, cY) with cY = y mod
   q^(f-1), y = s.mY mod Y, and the cells kY = y div q^(f-1). In the special row (r*, 0) the value is c + d h(kY) with
   d != 0; in every other row it is constant in kY. Codes, in order: 1 (R1, d forced 0 in the special row), 2 (R2, a
   singleton of the special row forced 0), 5 (R2', another row holding an empty cell and a singleton), 4 (the value B at Y
   forced 0, used only at the least closing level), 0 (survives); eps = 2 means that a configuration survives when it
   survives for eps 0 or for eps 1. The binary tuples are odd residues modulo 2^a with first entry 1. Modes:
       B a q f chi needB eps repsfile candfile orient survivors_out max_write   orient 0: representatives are binary tuples;
                                                                               orient 1: representatives are Y tuples
       C a outfile   writes every binary tuple with first entry 1 that passes the single binary test (no class other than
                     the special one holds exactly one sign vector) and prints the counts
       X infile outfile   one configuration per line; one code per line
   The driver is appendix_a_5_the_full_binary_condition_table.py.
       cc -O2 -o appendix_a_5_the_full_binary_joint_kernel appendix_a_5_the_full_binary_joint_kernel.c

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
static int KAP[64];
static void bclass(const int *mu2, int a, int *out) {
  if (a <= 1) { for (int s = 0; s < 64; s++) out[s] = KAP[s]; return; }
  dots(mu2, 1 << a, out); for (int s = 0; s < 64; s++) out[s] = ((out[s] + (KAP[s] << (a - 1))) % (1 << a)) >> 1; }
static int nclasses(int a) { return a <= 1 ? 2 : 1 << (a - 1); }
static int rstar(int a, int eps) { return a <= 1 ? eps : eps * (1 << (a - 2)); }
static int single_binary_eps(int a, int eps, const int *rs) { int cnt[64]; memset(cnt, 0, sizeof(cnt));
  for (int s = 0; s < 64; s++) cnt[rs[s]]++; int R = nclasses(a), st = rstar(a, eps);
  for (int r = 0; r < R; r++) if (r != st && cnt[r] == 1) return 5; return 0; }
static int single_binary(int a, const int *rs) { return single_binary_eps(a, 0, rs) && single_binary_eps(a, 1, rs) ? 5 : 0; }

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

static int test_bin(int a, int q, int f, int chi, int needB, int eps, const int *rs, const int *ys) {
  if (eps < 2) return test_bin1(a, q, f, chi, needB, eps, rs, ys);
  int c0 = test_bin1(a, q, f, chi, needB, 0, rs, ys); if (!c0) return 0;
  int c1 = test_bin1(a, q, f, chi, needB, 1, rs, ys); if (!c1) return 0; return c0; }

static int readtuples(const char *fn, int **out) {
  FILE *f = fopen(fn, "r"); if (!f) { perror(fn); exit(1); }
  int cap = 1024, n = 0, *a = malloc(sizeof(int) * 6 * cap), v[6];
  while (fscanf(f, "%d %d %d %d %d %d", v, v + 1, v + 2, v + 3, v + 4, v + 5) == 6) {
    if (n == cap) { cap *= 2; a = realloc(a, sizeof(int) * 6 * cap); } memcpy(a + 6 * n, v, sizeof(v)); n++; }
  fclose(f); *out = a; return n;
}

int main(int argc, char **argv) {
  for (int s = 0; s < 64; s++) { int P = 0; for (int j = 0; j < 6; j++) { SG[s][j] = ((s >> (5 - j)) & 1) ? -1 : 1; P += SG[s][j] == 1; } KAP[s] = ((P - 1) % 2 + 2) % 2; }
  if (argc >= 2 && argv[1][0] == 'B') {
    int a = atoi(argv[2]), q = atoi(argv[3]), f = atoi(argv[4]), chi = atoi(argv[5]), nb = atoi(argv[6]), eps = atoi(argv[7]), orient = atoi(argv[10]),
        maxw = atoi(argv[12]), Y = ipow(q, f);
    int *R, *C; int nr = readtuples(argv[8], &R), nc = readtuples(argv[9], &C);
    int *PR = malloc(sizeof(int) * 64 * (nr ? nr : 1));
    for (int i = 0; i < nr; i++) { if (orient == 0) bclass(R + 6 * i, a, PR + 64 * i); else dots(R + 6 * i, Y, PR + 64 * i); }
    FILE *so = fopen(argv[11], "w"); long cnt[6] = {0}, tested = 0, written = 0; int pc[64];
    for (int j = 0; j < nc; j++) {
      if (orient == 0) dots(C + 6 * j, Y, pc); else bclass(C + 6 * j, a, pc);
      for (int i = 0; i < nr; i++) {
        int c = orient == 0 ? test_bin(a, q, f, chi, nb, eps, PR + 64 * i, pc) : test_bin(a, q, f, chi, nb, eps, pc, PR + 64 * i);
        cnt[c]++; tested++;
        if (!c && written < maxw) { fprintf(so, "%d %d %d %d %d %d %d\n", i, C[6*j], C[6*j+1], C[6*j+2], C[6*j+3], C[6*j+4], C[6*j+5]); written++; } } }
    fclose(so);
    printf("a %d q %d f %d chi %d needB %d eps %d orient %d reps %d cand %d tested %ld survive %ld R1 %ld R2 %ld R2p %ld R4 %ld\n",
           a, q, f, chi, nb, eps, orient, nr, nc, tested, cnt[0], cnt[1], cnt[2], cnt[5], cnt[4]);
    return 0;
  }
  if (argc >= 2 && argv[1][0] == 'C') {
    int a = atoi(argv[2]), M = a <= 1 ? 2 : 1 << a, H = M / 2, mu[6], rs[64]; long n = 0, keep = 0; FILE *o = fopen(argv[3], "w");
    mu[0] = 1; long tot = 1; for (int j = 0; j < 5; j++) tot *= H;
    for (long z = 0; z < tot; z++) { long t = z; for (int j = 5; j >= 1; j--) { mu[j] = 2 * (int)(t % H) + 1; t /= H; }
      bclass(mu, a, rs); n++;
      if (!single_binary(a, rs)) { keep++; fprintf(o, "%d %d %d %d %d %d\n", mu[0], mu[1], mu[2], mu[3], mu[4], mu[5]); } }
    fclose(o); printf("mode C: a %d binary tuples %ld passing the single binary test %ld\n", a, n, keep); return 0;
  }
  if (argc >= 2 && argv[1][0] == 'X') {
    FILE *in = fopen(argv[2], "r"), *out = fopen(argv[3], "w"); int v[6], m2[6], my[6], rs[64], ys[64]; long n = 0;
    while (fscanf(in, "%d %d %d %d %d %d", v, v + 1, v + 2, v + 3, v + 4, v + 5) == 6) {
      for (int j = 0; j < 6; j++) fscanf(in, "%d", m2 + j); for (int j = 0; j < 6; j++) fscanf(in, "%d", my + j);
      bclass(m2, v[0], rs); dots(my, ipow(v[1], v[2]), ys);
      fprintf(out, "%d\n", test_bin(v[0], v[1], v[2], v[3], v[4], v[5], rs, ys)); n++; }
    fclose(in); fclose(out); printf("mode X: %ld\n", n); return 0;
  }
  fprintf(stderr, "usage: see header\n"); return 1;
}
