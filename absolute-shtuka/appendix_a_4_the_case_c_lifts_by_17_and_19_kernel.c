/* Checks Proposition A.4.5 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
   doi:10.5281/zenodo.25584453.

    The statement. For p in {17, 19} and M one of the seventeen levels of Theorem 7.9 with p not dividing M, M not a
   power of 2 and pM > 120, the 24 pairs (p, M), no six-tuple closes at pM in case (c) at p (Proposition A.4.5): no
   bad mu modulo p with mu_1 = 1 (Table A.2) and closing six-tuple m' at M (Table A.1) have A_c = 0 for every c != 0
   (mod p), A_c being the sum of the terms zeta_4M^(2 s.m' + M k(s)) over the sign vectors s with s.mu = c (mod p)
   (Lemmas A.3.18 and A.3.4(iii)).

   The method. For every mu = (1, a2, ..., a6) of units mod P and every six-tuple m' (entries mod M) of the input
   list, the class sums A_c = sum over the sign vectors s with s.mu = c (mod P) of zeta_4M^(2 s.m' + M k(s)), k(s) =
   (P+ - 1 + 2C) mod 4, are mapped to F_L by zeta_4M -> G (L prime, L = 1 mod 4M, G of order 4M). A mu with a nonzero
   class of size 1 is skipped (one root of unity is not zero); the nonzero classes are tested smallest first and a
   pair stops at its first nonzero image. A pair whose every nonzero class has image 0 is written out as "mu1 ... mu6
   w" and decided exactly by appendix_a_4_the_case_c_lifts_by_17_and_19.py. It prints one line: P, M, the number of
   words, of mu, of mu kept, of pairs and of survivors. Integer arithmetic modulo L with 128-bit products; threads
   share the work.

       Compile: cc -O2 -o appendix_a_4_the_case_c_lifts_by_17_and_19_kernel appendix_a_4_the_case_c_lifts_by_17_and_19_kernel.c -lpthread
       Usage:   ./appendix_a_4_the_case_c_lifts_by_17_and_19_kernel P M L G WORDS_FILE THREADS OUT
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>

static int P, M, NW, NT;
static uint64_t L;
static int (*W)[6];
static int SG[64][6], KS[64];
static uint64_t *E;
static FILE *OUT;
static pthread_mutex_t LOCK = PTHREAD_MUTEX_INITIALIZER;
static long NEXT = 0, NITEMS;
static long MU_TOTAL = 0, MU_KEPT = 0, PAIRS = 0, SURV = 0;

static uint64_t mulm(uint64_t a, uint64_t b) { return (uint64_t)((unsigned __int128)a * b % L); }

static void *work(void *arg) {
  (void)arg;
  long mt = 0, mk = 0, pr = 0, sv = 0;
  int mu[6]; mu[0] = 1;
  for (;;) {
    long item;
    pthread_mutex_lock(&LOCK); item = NEXT++; pthread_mutex_unlock(&LOCK);
    if (item >= NITEMS) break;
    mu[1] = 1 + (int)(item / (P - 1)); mu[2] = 1 + (int)(item % (P - 1));
    for (mu[3] = 1; mu[3] < P; mu[3]++) for (mu[4] = 1; mu[4] < P; mu[4]++) for (mu[5] = 1; mu[5] < P; mu[5]++) {
      int cls[64], n[64];
      memset(n, 0, sizeof n);
      for (int s = 0; s < 64; s++) {
        long t = 0;
        for (int j = 0; j < 6; j++) t += (long)SG[s][j] * mu[j];
        t %= P; if (t < 0) t += P;
        cls[s] = (int)t; n[t]++;
      }
      mt++;
      int single = 0;
      for (int c = 1; c < P; c++) if (n[c] == 1) { single = 1; break; }
      if (single) continue;
      mk++;
      int order[64], no = 0;
      for (int c = 1; c < P; c++) if (n[c] >= 2) order[no++] = c;
      for (int i = 1; i < no; i++) {
        int x = order[i], j = i - 1;
        while (j >= 0 && n[order[j]] > n[x]) { order[j + 1] = order[j]; j--; }
        order[j + 1] = x;
      }
      int mem[64], start[65], pos = 0;
      for (int i = 0; i < no; i++) { start[i] = pos; for (int s = 0; s < 64; s++) if (cls[s] == order[i]) mem[pos++] = s; }
      start[no] = pos;
      for (int w = 0; w < NW; w++) {
        const uint64_t *e = E + (size_t)w * 64;
        int ok = 1;
        pr++;
        for (int i = 0; i < no && ok; i++) {
          uint64_t sum = 0;
          for (int q = start[i]; q < start[i + 1]; q++) sum += e[mem[q]];
          if (sum % L) ok = 0;
        }
        if (ok) {
          sv++;
          pthread_mutex_lock(&LOCK);
          fprintf(OUT, "%d %d %d %d %d %d %d\n", mu[0], mu[1], mu[2], mu[3], mu[4], mu[5], w);
          pthread_mutex_unlock(&LOCK);
        }
      }
    }
  }
  pthread_mutex_lock(&LOCK); MU_TOTAL += mt; MU_KEPT += mk; PAIRS += pr; SURV += sv; pthread_mutex_unlock(&LOCK);
  return NULL;
}

int main(int argc, char **argv) {
  if (argc != 8) { fprintf(stderr, "usage: kernel P M L G words NT out\n"); return 2; }
  P = atoi(argv[1]); M = atoi(argv[2]); L = strtoull(argv[3], NULL, 10);
  uint64_t g = strtoull(argv[4], NULL, 10); NT = atoi(argv[6]);
  if (P < 3 || P > 63 || L >= (1ULL << 57)) { fprintf(stderr, "P or L out of range\n"); return 2; }
  FILE *f = fopen(argv[5], "r"); if (!f) { fprintf(stderr, "no words\n"); return 3; }
  int cap = 1024; W = malloc(sizeof(int[6]) * cap); NW = 0; int b[6];
  while (fscanf(f, "%d %d %d %d %d %d", &b[0], &b[1], &b[2], &b[3], &b[4], &b[5]) == 6) {
    if (NW == cap) { cap *= 2; W = realloc(W, sizeof(int[6]) * cap); }
    memcpy(W[NW++], b, sizeof b);
  }
  fclose(f);
  for (int s = 0; s < 64; s++) {
    int np = 0, c = 0;
    for (int j = 0; j < 6; j++) { SG[s][j] = ((s >> (5 - j)) & 1) ? -1 : 1; if (SG[s][j] == 1) np++; }
    for (int j = 0; j < 6; j++) if (SG[s][(j + 5) % 6] == 1 && SG[s][j] == 1) c++;
    KS[s] = ((np - 1 + 2 * c) % 4 + 4) % 4;
  }
  int N4 = 4 * M;
  uint64_t *G = malloc(sizeof(uint64_t) * N4); G[0] = 1;
  for (int e = 1; e < N4; e++) G[e] = mulm(G[e - 1], g);
  if (mulm(G[N4 - 1], g) != 1) { fprintf(stderr, "g^(4M) != 1\n"); return 4; }
  E = malloc(sizeof(uint64_t) * (size_t)NW * 64);
  for (int w = 0; w < NW; w++) for (int s = 0; s < 64; s++) {
    long t = 0;
    for (int j = 0; j < 6; j++) t += (long)SG[s][j] * W[w][j];
    long ex = (2 * t + (long)M * KS[s]) % N4; if (ex < 0) ex += N4;
    E[(size_t)w * 64 + s] = G[ex];
  }
  OUT = fopen(argv[7], "w"); if (!OUT) return 5;
  NITEMS = (long)(P - 1) * (P - 1);
  pthread_t th[64]; if (NT < 1) NT = 1; if (NT > 64) NT = 64;
  for (int t = 0; t < NT; t++) pthread_create(&th[t], NULL, work, NULL);
  for (int t = 0; t < NT; t++) pthread_join(th[t], NULL);
  fclose(OUT);
  printf("P %d M %d words %d mu_total %ld mu_kept %ld pairs %ld survivors %ld\n", P, M, NW, MU_TOTAL, MU_KEPT, PAIRS, SURV);
  return 0;
}
