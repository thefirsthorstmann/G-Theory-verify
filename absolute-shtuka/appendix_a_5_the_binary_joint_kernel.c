/* Checks the coarse binary condition joined to one odd component, used with Proposition A.5.5(iii) and the coarse binary table of Table A.4, of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. The coarse binary classes at 2^a (a >= 3) are r = (s.m mod 2^(a-1)) / 2 over the 64 sign vectors, with
   the special class 0; joined to one odd component Y = q^f, the rows are (r, cY) and the cells kY, the row (0, 0) has the
   value c + d h(kY) with d != 0 and every other row a constant value.

   The method. The kernel decides the forcing exactly. Codes, in order: 1 (R1, d forced 0 in the row (0, 0)), 2 (R2, a
   singleton of the row (0, 0) forced 0), 5 (R2', another row holding an empty cell and a singleton), 4 (the value B at Y
   forced 0; f = 1, trivial character, used only at the least closing level), 0 (survives). Modes:
       B a q f chi needB repsfile candfile orient survivors_out max_write   orient 0: representatives are binary tuples
                                                                           (odd residues modulo 2^(a-1)); orient 1: Y tuples
       C a outfile   writes every binary tuple with first entry 1 that passes the single binary test (no class r != 0
                     holds exactly one sign vector) and prints the counts
       X infile outfile   one configuration per line; one code per line
   The driver is appendix_a_5_the_binary_condition_at_every_single_odd_prime_level.py.
       cc -O2 -o appendix_a_5_the_binary_joint_kernel appendix_a_5_the_binary_joint_kernel.c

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
static void bclass(const int *mu2, int a, int *out) { dots(mu2, 1 << (a - 1), out); for (int s = 0; s < 64; s++) out[s] >>= 1; }
static int single_binary(int a, const int *rs) { int cnt[64]; memset(cnt, 0, sizeof(cnt));
  for (int s = 0; s < 64; s++) cnt[rs[s]]++; for (int r = 1; r < (1 << (a - 2)); r++) if (cnt[r] == 1) return 5; return 0; }

static unsigned char OC[4096][16];
static unsigned char TB[4096];

static int test_bin(int a, int q, int f, int chi, int needB, const int *rs, const int *ys) {
  int Q1 = ipow(q, f - 1), h[16], touched[65], nt = 0, code = 0;
  hfun(q, chi, h);
  for (int s = 0; s < 64; s++) { int row = rs[s] * Q1 + ys[s] % Q1, k = ys[s] / Q1;
    if (!TB[row]) { TB[row] = 1; touched[nt++] = row; memset(OC[row], 0, 16); }
    if (OC[row][k] < 255) OC[row][k]++; }
  if (!TB[0]) { TB[0] = 1; touched[nt++] = 0; memset(OC[0], 0, 16); }
  int hv = 99, mixed = 0;
  for (int k = 0; k < q; k++) if (!OC[0][k]) { if (hv == 99) hv = h[k]; else if (h[k] != hv) mixed = 1; }
  if (mixed) code = 1;
  else if (hv != 99) { for (int k = 0; k < q; k++) if (OC[0][k] == 1 && h[k] == hv) { code = 2; break; } }
  if (!code) for (int t = 0; t < nt && !code; t++) { int row = touched[t]; if (!row) continue; int e0 = 0, e1 = 0;
    for (int k = 0; k < q; k++) { if (!OC[row][k]) e0 = 1; if (OC[row][k] == 1) e1 = 1; } if (e0 && e1) code = 5; }
  if (!code && needB) { int ok = 1;
    for (int t = 0; t < nt && ok; t++) { int row = touched[t]; if (!row) continue; int e0 = 0;
      for (int k = 0; k < q; k++) if (!OC[row][k]) e0 = 1; if (!e0) ok = 0; }
    if (ok) { int e = 0; for (int k = 1; k < q; k++) if (!OC[0][k]) e = 1; if (!e) ok = 0; }
    if (ok) code = 4; }
  for (int t = 0; t < nt; t++) TB[touched[t]] = 0;
  return code;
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
  if (argc >= 2 && argv[1][0] == 'B') {
    int a = atoi(argv[2]), q = atoi(argv[3]), f = atoi(argv[4]), chi = atoi(argv[5]), nb = atoi(argv[6]), orient = atoi(argv[9]),
        maxw = atoi(argv[11]), Y = ipow(q, f);
    int *R, *C; int nr = readtuples(argv[7], &R), nc = readtuples(argv[8], &C);
    int *PR = malloc(sizeof(int) * 64 * (nr ? nr : 1));
    for (int i = 0; i < nr; i++) { if (orient == 0) bclass(R + 6 * i, a, PR + 64 * i); else dots(R + 6 * i, Y, PR + 64 * i); }
    FILE *so = fopen(argv[10], "w"); long cnt[6] = {0}, tested = 0, written = 0; int pc[64];
    for (int j = 0; j < nc; j++) {
      if (orient == 0) dots(C + 6 * j, Y, pc); else bclass(C + 6 * j, a, pc);
      for (int i = 0; i < nr; i++) {
        int c = orient == 0 ? test_bin(a, q, f, chi, nb, PR + 64 * i, pc) : test_bin(a, q, f, chi, nb, pc, PR + 64 * i);
        cnt[c]++; tested++;
        if (!c && written < maxw) { fprintf(so, "%d %d %d %d %d %d %d\n", i, C[6*j], C[6*j+1], C[6*j+2], C[6*j+3], C[6*j+4], C[6*j+5]); written++; } } }
    fclose(so);
    printf("a %d q %d f %d chi %d needB %d orient %d reps %d cand %d tested %ld survive %ld R1 %ld R2 %ld R2p %ld R4 %ld\n",
           a, q, f, chi, nb, orient, nr, nc, tested, cnt[0], cnt[1], cnt[2], cnt[5], cnt[4]);
    return 0;
  }
  if (argc >= 2 && argv[1][0] == 'C') {
    int a = atoi(argv[2]), M = 1 << (a - 1), H = M / 2, mu[6], rs[64]; long n = 0, keep = 0; FILE *o = fopen(argv[3], "w");
    mu[0] = 1; long tot = 1; for (int j = 0; j < 5; j++) tot *= H;
    for (long z = 0; z < tot; z++) { long t = z; for (int j = 5; j >= 1; j--) { mu[j] = 2 * (int)(t % H) + 1; t /= H; }
      bclass(mu, a, rs); n++;
      if (!single_binary(a, rs)) { keep++; fprintf(o, "%d %d %d %d %d %d\n", mu[0], mu[1], mu[2], mu[3], mu[4], mu[5]); } }
    fclose(o); printf("mode C: a %d binary tuples %ld passing the single binary test %ld\n", a, n, keep); return 0;
  }
  if (argc >= 2 && argv[1][0] == 'X') {
    FILE *in = fopen(argv[2], "r"), *out = fopen(argv[3], "w"); int v[5], m2[6], my[6], rs[64], ys[64]; long n = 0;
    while (fscanf(in, "%d %d %d %d %d", v, v + 1, v + 2, v + 3, v + 4) == 5) {
      for (int j = 0; j < 6; j++) fscanf(in, "%d", m2 + j); for (int j = 0; j < 6; j++) fscanf(in, "%d", my + j);
      bclass(m2, v[0], rs); dots(my, ipow(v[1], v[2]), ys);
      fprintf(out, "%d\n", test_bin(v[0], v[1], v[2], v[3], v[4], rs, ys)); n++; }
    fclose(in); fclose(out); printf("mode X: %ld\n", n); return 0;
  }
  fprintf(stderr, "usage: see header\n"); return 1;
}
