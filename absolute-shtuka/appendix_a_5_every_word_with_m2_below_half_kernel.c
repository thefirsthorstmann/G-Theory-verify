/* Checks Proposition A.5.6(ii) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.6(ii): no six-tuple of unit momenta closes at 540, 660, 780 and 1260. The six-tuples with
   m1 = 1 and m2 < N/2 suffice, because the sign vector (+, -, -, +, -, -) of Lemma A.1.1(iv) fixes T and m1 and sends m2 to
   N - m2; they number (phi(N)/2) phi(N)^4: 30,958,682,112, 52,428,800,000, 130,459,631,616 and 990,677,827,584.

   The method. The arithmetic is that of appendix_a_5_every_word_at_a_level_kernel.c restricted to m2 < N/2: every six-tuple
   (1, m2, ..., m6) of units modulo N with m2 < N/2 has its trace mapped to F_l, and a six-tuple with t^2 mod l > 256 does not
   close (exact). The work is cut into chunks (i2, i3), i2 < NU/2 and i3 < NU, of NU^3 six-tuples each, handed out from a
   shared counter. A finished chunk appends its survivors ("S c m2 m3 m4 m5 m6") and then its line "D c words survivors" to
   the progress file, flushed, with a full sync (F_FULLFSYNC) at most every 5 seconds. When the program is started again with
   the same progress file, it reads the file whole; a chunk counts as done only if its D line is complete, its word count is
   NU^3 and its S lines number exactly its survivor count; the file is rewritten with the done chunks alone (temporary file,
   full sync, rename) and the rest is computed. The survivors are written to the output file at the end, and the program
   prints one line: N, units, words, survivors, chunks and chunks resumed.
       cc -O2 -o appendix_a_5_every_word_with_m2_below_half_kernel appendix_a_5_every_word_with_m2_below_half_kernel.c -lpthread
       ./appendix_a_5_every_word_with_m2_below_half_kernel N threads l g out progress
   The driver is appendix_a_5_every_word_at_540_660_780_and_1260.py.

   The kernel prints counts and does not assert them.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <fcntl.h>
#include <unistd.h>
#include <time.h>
typedef unsigned __int128 u128;
static int N, NT, NU, NC, *U, SG[64][6], KS[64];
static uint64_t L, *G;
static FILE *PROG;
static char *DONE; static int *NSURV;
static char **SURVL; static int NS = 0, CAPS = 0;
static int NEXT = 0, RESUMED = 0;
static double LASTSYNC = 0;
static pthread_mutex_t LOCK = PTHREAD_MUTEX_INITIALIZER;
static long long TOT = 0, SURV = 0;
static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static void keep_survivor(const char *line) {
    if (NS == CAPS) { CAPS = CAPS ? 2 * CAPS : 1024; SURVL = realloc(SURVL, sizeof(char *) * CAPS); }
    SURVL[NS++] = strdup(line);
}
static void *work(void *arg) {
    (void)arg; const int N4 = 4 * N; const long long PER = (long long)NU * NU * NU;
    int base5[64], base4[64], base3[64], base2[64];
    for (int s = 0; s < 64; s++) base2[s] = ((2 * SG[s][0] + N * KS[s]) % N4 + N4) % N4;
    char (*buf)[64] = NULL; int nb = 0, capb = 0;
    for (;;) {
        int c;
        pthread_mutex_lock(&LOCK);
        while (NEXT < NC && DONE[NEXT]) NEXT++;
        c = NEXT < NC ? NEXT++ : -1;
        pthread_mutex_unlock(&LOCK);
        if (c < 0) break;
        int i2 = c / NU, i3 = c % NU; int m2 = U[i2], m3 = U[i3]; long long tot = 0; nb = 0;
        for (int s = 0; s < 64; s++) base3[s] = ((base2[s] + 2 * SG[s][1] * m2) % N4 + N4) % N4;
        for (int s = 0; s < 64; s++) base4[s] = ((base3[s] + 2 * SG[s][2] * m3) % N4 + N4) % N4;
        for (int i4 = 0; i4 < NU; i4++) { int m4 = U[i4];
            for (int s = 0; s < 64; s++) base5[s] = ((base4[s] + 2 * SG[s][3] * m4) % N4 + N4) % N4;
            for (int i5 = 0; i5 < NU; i5++) { int m5 = U[i5]; int b6[64];
                for (int s = 0; s < 64; s++) b6[s] = ((base5[s] + 2 * SG[s][4] * m5) % N4 + N4) % N4;
                for (int i6 = 0; i6 < NU; i6++) { int m6 = U[i6]; uint64_t acc = 0;
                    for (int s = 0; s < 64; s++) { int e = b6[s] + (SG[s][5] > 0 ? 2 * m6 : N4 - 2 * m6);
                        if (e >= N4) e -= N4; acc += G[e]; }
                    tot++; acc %= L;
                    if ((uint64_t)((u128)acc * acc % L) <= 256) {
                        if (nb == capb) { capb = capb ? 2 * capb : 64; buf = realloc(buf, sizeof(*buf) * capb); }
                        snprintf(buf[nb++], 64, "1 %d %d %d %d %d", m2, m3, m4, m5, m6); } } } }
        if (tot != PER) { fprintf(stderr, "chunk %d counted %lld words, expected %lld\n", c, tot, PER); exit(4); }
        pthread_mutex_lock(&LOCK);
        for (int j = 0; j < nb; j++) { fprintf(PROG, "S %d %s\n", c, buf[j] + 2); keep_survivor(buf[j]); }
        fprintf(PROG, "D %d %lld %d\n", c, tot, nb);
        fflush(PROG);
        double t = now(); if (t - LASTSYNC >= 5.0) { fcntl(fileno(PROG), F_FULLFSYNC); LASTSYNC = t; }
        DONE[c] = 1; NSURV[c] = nb; TOT += tot; SURV += nb;
        pthread_mutex_unlock(&LOCK);
    }
    free(buf);
    return NULL;
}
static int only_line_chars(const char *a, size_t n) {
    for (size_t i = 0; i < n; i++) { char ch = a[i]; if (!((ch >= '0' && ch <= '9') || ch == ' ' || ch == 'S' || ch == 'D')) return 0; }
    return 1;
}
static void resume(const char *path) {
    FILE *f = fopen(path, "rb"); if (!f) return;
    fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
    char *a = malloc(sz + 1); size_t got = fread(a, 1, sz, f); fclose(f); a[got] = 0;
    const long long PER = (long long)NU * NU * NU;
    int *cnt = calloc(NC, sizeof(int)), *dsurv = calloc(NC, sizeof(int)); char *dok = calloc(NC, 1);
    size_t i = 0;
    for (int pass = 0; pass < 2; pass++) {               /* pass 0: tally; pass 1: keep the lines of done chunks */
        if (pass == 1) {
            for (int c = 0; c < NC; c++) if (dok[c] && cnt[c] == dsurv[c]) { DONE[c] = 1; NSURV[c] = dsurv[c]; RESUMED++; }
        }
        i = 0;
        while (i < got) {
            char *nl = memchr(a + i, '\n', got - i); if (!nl) break;   /* an unterminated last line is dropped */
            size_t n = nl - (a + i);
            if (n > 0 && n < 200 && only_line_chars(a + i, n)) {
                char line[256]; memcpy(line, a + i, n); line[n] = 0;
                int c, m[5], used = 0; long long w; int sv;
                if (line[0] == 'S' && sscanf(line, "S %d %d %d %d %d %d%n", &c, &m[0], &m[1], &m[2], &m[3], &m[4], &used) == 6
                    && used == (int)n && c >= 0 && c < NC) {
                    if (pass == 0) cnt[c]++;
                    else if (DONE[c]) { char s[64]; snprintf(s, 64, "1 %d %d %d %d %d", m[0], m[1], m[2], m[3], m[4]); keep_survivor(s); }
                } else if (line[0] == 'D' && sscanf(line, "D %d %lld %d%n", &c, &w, &sv, &used) == 3 && used == (int)n
                           && c >= 0 && c < NC && w == PER && pass == 0) { dok[c] = 1; dsurv[c] = sv; }
            }
            i = (size_t)(nl - a) + 1;
        }
    }
    free(a); free(cnt); free(dsurv); free(dok);
    /* rewrite the progress file with the done chunks alone */
    char tmp[4096]; snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *o = fopen(tmp, "w");
    /* survivors are tied to chunks through (m2, m3): chunk c = i2 * NU + i3 */
    int *pos = malloc(sizeof(int) * N); for (int j = 0; j < N; j++) pos[j] = -1; for (int j = 0; j < NU; j++) pos[U[j]] = j;
    for (int c = 0; c < NC; c++) if (DONE[c]) {
        for (int j = 0; j < NS; j++) { int a2, a3, a4, a5, a6; sscanf(SURVL[j], "1 %d %d %d %d %d", &a2, &a3, &a4, &a5, &a6);
            if (pos[a2] * NU + pos[a3] == c) fprintf(o, "S %d %d %d %d %d %d\n", c, a2, a3, a4, a5, a6); }
        fprintf(o, "D %d %lld %d\n", c, PER, NSURV[c]);
        TOT += PER; SURV += NSURV[c];
    }
    free(pos);
    fflush(o); fcntl(fileno(o), F_FULLFSYNC); fclose(o);
    rename(tmp, path);
}
int main(int argc, char **argv) {
    if (argc != 7) return 2;
    N = atoi(argv[1]); NT = atoi(argv[2]); L = strtoull(argv[3], NULL, 10); uint64_t g = strtoull(argv[4], NULL, 10);
    const int N4 = 4 * N;
    G = malloc(sizeof(uint64_t) * N4); G[0] = 1;
    for (int e = 1; e < N4; e++) G[e] = (uint64_t)((u128)G[e - 1] * g % L);
    if ((uint64_t)((u128)G[N4 - 1] * g % L) != 1) return 3;
    U = malloc(sizeof(int) * N); NU = 0; for (int a = 1; a < N; a++) if (gcd(a, N) == 1) U[NU++] = a;
    for (int s = 0; s < 64; s++) { int Pp = 0, C = 0;
        for (int j = 0; j < 6; j++) { SG[s][j] = ((s >> j) & 1) ? 1 : -1; Pp += SG[s][j] == 1; }
        for (int j = 0; j < 6; j++) C += (SG[s][(j + 5) % 6] == 1 && SG[s][j] == 1);
        KS[s] = ((Pp - 1 + 2 * C) % 4 + 4) % 4; }
    NC = (NU / 2) * NU; DONE = calloc(NC, 1); NSURV = calloc(NC, sizeof(int));
    resume(argv[6]);
    PROG = fopen(argv[6], "a"); LASTSYNC = now();
    pthread_t th[64];
    for (long t = 0; t < NT; t++) pthread_create(&th[t], NULL, work, (void *)t);
    for (int t = 0; t < NT; t++) pthread_join(th[t], NULL);
    fflush(PROG); fcntl(fileno(PROG), F_FULLFSYNC); fclose(PROG);
    FILE *OUT = fopen(argv[5], "w");
    for (int j = 0; j < NS; j++) fprintf(OUT, "%s\n", SURVL[j]);
    fflush(OUT); fclose(OUT);
    printf("N %d units %d words %lld survivors %lld chunks %d resumed %d\n", N, NU, TOT, SURV, NC, RESUMED);
    return 0;
}
