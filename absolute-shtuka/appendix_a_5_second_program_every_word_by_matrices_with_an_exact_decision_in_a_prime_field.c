/* Checks Proposition A.5.6(iii), and the totals and the values of kappa of Table A.1 at every level from 3 to 84 (the
   second program of the proof of Proposition A.2.1), of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. For a level N and units m = (m1, ..., m6) modulo N, W = F0 E(m1) F0 E(m2) ... F0 E(m6), with
   F0 = (1 + i)/2 [[1, 1], [i, -i]], E(m) = diag(eta^-m, eta^m) and eta = exp(i pi/N); T = 8 tr W is real with |T| <= 16,
   kappa = T^2, and the six-tuple closes when kappa is a whole number. Proposition A.5.6(iii): at the nineteen levels of
   Proposition A.5.6(i) other than 128, and at 540, with the first momentum over 1, and over 1 and N - 1 when 4 divides N
   (Lemma A.1.5(i)), and the other five over every unit, no six-tuple closes; at every level from 3 to 84 the totals and the
   values of kappa are those of Table A.1.

   The method. The first unit runs over R = {1}, or R = {1, N - 1} when 4 divides N, and the other five over every unit: no
   halving and no rotation. Screen, in double precision: T from the product of the 2 x 2 matrices; a six-tuple passes when
   |kappa - rint(kappa)| < 1e-8. The rounding error of kappa is below 1e-11 (six products of unitary matrices, |T| <= 16), so
   every closing six-tuple passes; the error is also measured on every closing six-tuple found. Exact decision: a prime
   p = 1 (mod 4N) with 2^30 < p < 2^31 and g of order 4N modulo p. For each unit u modulo 4N the homomorphism zeta_4N -> g^u
   sends T^2 to k_u in F_p. If T^2 is a whole number kappa, every k_u equals kappa (kappa <= 256 < p). If every k_u equals one
   c <= 256, then T^2 - c lies in p Z[zeta_4N] (p splits completely, so the homomorphisms give an isomorphism of
   Z[zeta_4N]/p onto F_p^phi(4N)); the conjugates of T^2 - c have modulus at most 512 < p, so its norm has modulus below
   p^phi(4N) and is divisible by p^phi(4N), and T^2 = c exactly (Proposition A.1.3(iii)). Progress file: a header line
   binding the level, the units, the representatives, the tolerance, the prime and the sha256 of this source file, checked
   when the program is started again with the same file; one block per task (the first three units), its survivor lines and
   then its D line, written with one fwrite and flushed; a block without its D line is discarded and computed again, and a
   partial last line is cut off. The program prints one line, LEVEL N=... with words, survivors, closing, near (passed the
   screen, decided not closing), the closing six-tuples with first unit 1 and with first unit N - 1, the total over all
   six-tuples, the largest rounding error, the prime, the tasks, the tasks resumed, the values of kappa with their counts,
   the first closing six-tuple and the seconds.
       cc -O2 -o appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field.c -lm -lpthread
       ./appendix_a_5_second_program_every_word_by_matrices_with_an_exact_decision_in_a_prime_field N threads progress-file source-sha256
   The driver for Proposition A.5.6(iii) is appendix_a_5_second_program_the_twenty_levels.py.

   The kernel prints its counts and does not assert them; it refuses (exit status 3) a progress file whose header does not
   match the run.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <pthread.h>
#include <time.h>
#include <unistd.h>

#define TOL 1e-8
static const double PI = 3.14159265358979323846264338327950288;

typedef struct { double r[4], i[4]; } M2;
typedef struct { int t; int m[6]; double k; } Surv;

static int N, NU, NR, L, NT, NTH;
static int *U; static int R[2]; static int RI[2];
static double *Ar[4], *Ai[4];
static char *done; static int next_task = 0;
static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
static FILE *prog;
static Surv *sv = NULL; static long nsv = 0, capsv = 0;
static long tasks_resumed = 0;

static void add_surv(const Surv *s) {
    if (nsv == capsv) { capsv = capsv ? 2 * capsv : 1024; sv = realloc(sv, capsv * sizeof(Surv)); }
    sv[nsv++] = *s;
}
static int gcd_i(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a < 0 ? -a : a; }

/* the letter F0 E(u) = (1+i)/2 [[wb, w], [i wb, -i w]], w = exp(i pi u / N), wb its conjugate */
static void letter(int u, double re[4], double im[4]) {
    double th = PI * (double)u / (double)N, c = cos(th), s = sin(th);
    re[0] = (c + s) / 2;  im[0] = (c - s) / 2;   /* (1+i)/2 * (c - i s) */
    re[1] = (c - s) / 2;  im[1] = (c + s) / 2;   /* (1+i)/2 * (c + i s) */
    re[2] = (s - c) / 2;  im[2] = (c + s) / 2;   /* (i-1)/2 * (c - i s) */
    re[3] = (c + s) / 2;  im[3] = (s - c) / 2;   /* (1-i)/2 * (c + i s) */
}
/* Q = P * letter k; entries 0 = 00, 1 = 01, 2 = 10, 3 = 11 */
static void mmul(const M2 *P, int k, M2 *Q) {
    const double a0r = Ar[0][k], a0i = Ai[0][k], a1r = Ar[1][k], a1i = Ai[1][k];
    const double a2r = Ar[2][k], a2i = Ai[2][k], a3r = Ar[3][k], a3i = Ai[3][k];
    Q->r[0] = P->r[0]*a0r - P->i[0]*a0i + P->r[1]*a2r - P->i[1]*a2i;
    Q->i[0] = P->r[0]*a0i + P->i[0]*a0r + P->r[1]*a2i + P->i[1]*a2r;
    Q->r[1] = P->r[0]*a1r - P->i[0]*a1i + P->r[1]*a3r - P->i[1]*a3i;
    Q->i[1] = P->r[0]*a1i + P->i[0]*a1r + P->r[1]*a3i + P->i[1]*a3r;
    Q->r[2] = P->r[2]*a0r - P->i[2]*a0i + P->r[3]*a2r - P->i[3]*a2i;
    Q->i[2] = P->r[2]*a0i + P->i[2]*a0r + P->r[3]*a2i + P->i[3]*a2r;
    Q->r[3] = P->r[2]*a1r - P->i[2]*a1i + P->r[3]*a3r - P->i[3]*a3i;
    Q->i[3] = P->r[2]*a1i + P->i[2]*a1r + P->r[3]*a3i + P->i[3]*a3r;
}

static void *worker(void *arg) {
    (void)arg;
    double *kk = malloc(sizeof(double) * NU), *dd = malloc(sizeof(double) * NU);
    size_t cap = 1 << 16; char *buf = malloc(cap);
    Surv *loc = NULL; long nloc = 0, caploc = 0;
    for (;;) {
        int t;
        pthread_mutex_lock(&mtx);
        while (next_task < NT && done[next_task]) next_task++;
        t = (next_task < NT) ? next_task++ : -1;
        pthread_mutex_unlock(&mtx);
        if (t < 0) break;
        int r = t / (NU * NU), i2 = (t / NU) % NU, i3 = t % NU;
        M2 P1, P2, P3, P4, P5;
        for (int e = 0; e < 4; e++) { P1.r[e] = Ar[e][RI[r]]; P1.i[e] = Ai[e][RI[r]]; }
        mmul(&P1, i2, &P2); mmul(&P2, i3, &P3);
        size_t len = 0; nloc = 0;
        for (int i4 = 0; i4 < NU; i4++) {
            mmul(&P3, i4, &P4);
            for (int i5 = 0; i5 < NU; i5++) {
                mmul(&P4, i5, &P5);
                const double q0r = P5.r[0], q0i = P5.i[0], q1r = P5.r[1], q1i = P5.i[1];
                const double q2r = P5.r[2], q2i = P5.i[2], q3r = P5.r[3], q3i = P5.i[3];
                /* tr(P5 A) = P00 A00 + P01 A10 + P10 A01 + P11 A11, real part */
                for (int i6 = 0; i6 < NU; i6++) {
                    double tr = q0r*Ar[0][i6] - q0i*Ai[0][i6] + q1r*Ar[2][i6] - q1i*Ai[2][i6]
                              + q2r*Ar[1][i6] - q2i*Ai[1][i6] + q3r*Ar[3][i6] - q3i*Ai[3][i6];
                    double T = 8.0 * tr, k = T * T;
                    kk[i6] = k; dd[i6] = k - rint(k);
                }
                for (int i6 = 0; i6 < NU; i6++) if (fabs(dd[i6]) < TOL) {
                    if (len + 160 > cap) { cap *= 2; buf = realloc(buf, cap); }
                    len += (size_t)snprintf(buf + len, cap - len, "S %d %d %d %d %d %d %d %.12f\n",
                                            t, R[r], U[i2], U[i3], U[i4], U[i5], U[i6], kk[i6]);
                    if (nloc == caploc) { caploc = caploc ? 2 * caploc : 256; loc = realloc(loc, caploc * sizeof(Surv)); }
                    Surv s = { t, { R[r], U[i2], U[i3], U[i4], U[i5], U[i6] }, kk[i6] }; loc[nloc++] = s;
                }
            }
        }
        if (len + 64 > cap) { cap *= 2; buf = realloc(buf, cap); }
        len += (size_t)snprintf(buf + len, cap - len, "D %d %ld\n", t, nloc);
        pthread_mutex_lock(&mtx);
        fwrite(buf, 1, len, prog); fflush(prog);
        for (long j = 0; j < nloc; j++) add_surv(&loc[j]);
        done[t] = 1;
        pthread_mutex_unlock(&mtx);
    }
    free(kk); free(dd); free(buf); free(loc); return NULL;
}

/* arithmetic modulo a prime below 2^31 */
static uint64_t PP;
static uint64_t pm(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1 % m; a %= m;
    while (e) { if (e & 1) r = (r * a) % m; a = (a * a) % m; e >>= 1; }
    return r;
}
static int is_prime(uint64_t n) {
    static const uint64_t sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return 0;
    for (int i = 0; i < 12; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    uint64_t d = n - 1; int s = 0; while ((d & 1) == 0) { d >>= 1; s++; }
    static const uint64_t base[] = {2, 7, 61};   /* deterministic below 4,759,123,141 */
    for (int i = 0; i < 3; i++) {
        uint64_t x = pm(base[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int j = 1; j < s; j++) { x = (x * x) % n; if (x == n - 1) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}
static uint64_t *G;
static int decide(const Surv *s, int *kappa) {
    uint64_t inv2 = (PP + 1) / 2, k0 = 0; int first = 1;
    for (int u = 1; u < L; u++) {
        if (gcd_i(u, L) != 1) continue;
        uint64_t io = G[(int)(((long long)u * N) % L)];               /* image of i = zeta^N */
        uint64_t c = (inv2 * ((1 + io) % PP)) % PP;
        uint64_t F00 = c, F01 = c, F10 = (c * io) % PP, F11 = (PP - (c * io) % PP) % PP;
        uint64_t W00 = 1, W01 = 0, W10 = 0, W11 = 1;
        for (int j = 0; j < 6; j++) {
            int ep = (int)((2LL * u * s->m[j]) % L), em = (L - ep) % L;  /* eta = zeta^2 */
            uint64_t A00 = (F00 * G[em]) % PP, A01 = (F01 * G[ep]) % PP;
            uint64_t A10 = (F10 * G[em]) % PP, A11 = (F11 * G[ep]) % PP;
            uint64_t X00 = ((W00 * A00) % PP + (W01 * A10) % PP) % PP;
            uint64_t X01 = ((W00 * A01) % PP + (W01 * A11) % PP) % PP;
            uint64_t X10 = ((W10 * A00) % PP + (W11 * A10) % PP) % PP;
            uint64_t X11 = ((W10 * A01) % PP + (W11 * A11) % PP) % PP;
            W00 = X00; W01 = X01; W10 = X10; W11 = X11;
        }
        uint64_t T = (8 * ((W00 + W11) % PP)) % PP, k = (T * T) % PP;
        if (first) { k0 = k; first = 0; } else if (k != k0) return 0;
    }
    if (k0 > 256) return 0;
    *kappa = (int)k0; return 1;
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: %s N threads progress-file source-sha256\n", argv[0]); return 2; }
    N = atoi(argv[1]); NTH = atoi(argv[2]); const char *pf = argv[3]; const char *sha = argv[4];
    if (N < 3 || NTH < 1) { fprintf(stderr, "bad arguments\n"); return 2; }
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    L = 4 * N;
    U = malloc(sizeof(int) * N); NU = 0;
    for (int u = 1; u < N; u++) if (gcd_i(u, N) == 1) U[NU++] = u;
    NR = (N % 4 == 0) ? 2 : 1; R[0] = 1; R[1] = N - 1;
    for (int r = 0; r < NR; r++) for (int j = 0; j < NU; j++) if (U[j] == R[r]) RI[r] = j;
    for (int e = 0; e < 4; e++) { Ar[e] = malloc(sizeof(double) * NU); Ai[e] = malloc(sizeof(double) * NU); }
    for (int j = 0; j < NU; j++) { double re[4], im[4]; letter(U[j], re, im); for (int e = 0; e < 4; e++) { Ar[e][j] = re[e]; Ai[e][j] = im[e]; } }
    NT = NR * NU * NU; done = calloc((size_t)NT, 1);
    /* the prime and the root of order L */
    for (uint64_t k = (1ULL << 30) / (uint64_t)L + 1; ; k++) {
        uint64_t q = k * (uint64_t)L + 1;
        if (q >= (1ULL << 31)) { fprintf(stderr, "no prime\n"); return 4; }
        if (is_prime(q)) { PP = q; break; }
    }
    int fac[16], nf = 0, x = L;
    for (int q = 2; q * q <= x; q++) if (x % q == 0) { fac[nf++] = q; while (x % q == 0) x /= q; }
    if (x > 1) fac[nf++] = x;
    uint64_t g = 0;
    for (uint64_t a = 2; ; a++) {
        uint64_t y = pm(a, (PP - 1) / (uint64_t)L, PP); int ok = 1;
        for (int i = 0; i < nf; i++) if (pm(y, (uint64_t)(L / fac[i]), PP) == 1) ok = 0;
        if (ok) { g = y; break; }
    }
    G = malloc(sizeof(uint64_t) * L); G[0] = 1;
    for (int k = 1; k < L; k++) G[k] = (G[k - 1] * g) % PP;
    char header[512];
    snprintf(header, sizeof header, "H level=%d units=%d reps=%d tol=%.0e p=%llu g=%llu src=%s\n",
             N, NU, NR, TOL, (unsigned long long)PP, (unsigned long long)g, sha);
    /* resume */
    FILE *f = fopen(pf, "rb");
    if (f) {
        fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
        char *data = malloc((size_t)sz + 1); size_t got = fread(data, 1, (size_t)sz, f); data[got] = 0; fclose(f);
        long hl = (long)strlen(header);
        if ((long)got < hl || strncmp(data, header, (size_t)hl) != 0) {
            fprintf(stderr, "progress file %s does not carry this run's header; refusing to resume\n", pf); return 3;
        }
        long lastnl = -1; for (long j = (long)got - 1; j >= 0; j--) if (data[j] == '\n') { lastnl = j; break; }
        Surv *pend = NULL; long npend = 0, cappend = 0; int cur = -1;
        long pos = hl;
        while (pos <= lastnl) {
            char *line = data + pos; char *nl = memchr(line, '\n', (size_t)(lastnl - pos + 1));
            *nl = 0; pos = (nl - data) + 1;
            if (line[0] == 'S') {
                Surv s; int n = sscanf(line, "S %d %d %d %d %d %d %d %lf", &s.t, &s.m[0], &s.m[1], &s.m[2], &s.m[3], &s.m[4], &s.m[5], &s.k);
                if (n != 8 || s.t < 0 || s.t >= NT) { npend = 0; cur = -1; continue; }
                if (s.t != cur) { npend = 0; cur = s.t; }
                if (npend == cappend) { cappend = cappend ? 2 * cappend : 256; pend = realloc(pend, cappend * sizeof(Surv)); }
                pend[npend++] = s;
            } else if (line[0] == 'D') {
                int t; long ns;
                if (sscanf(line, "D %d %ld", &t, &ns) != 2 || t < 0 || t >= NT) { npend = 0; cur = -1; continue; }
                if (t != cur) npend = 0;
                if (npend == ns && !done[t]) { for (long j = 0; j < npend; j++) add_surv(&pend[j]); done[t] = 1; tasks_resumed++; }
                npend = 0; cur = -1;
            } else { npend = 0; cur = -1; }
        }
        free(pend); free(data);
        if (truncate(pf, lastnl + 1) != 0) { fprintf(stderr, "cannot cut the partial last line\n"); return 3; }
        prog = fopen(pf, "ab");
    } else {
        prog = fopen(pf, "wb");
        if (!prog) { fprintf(stderr, "cannot open %s\n", pf); return 3; }
        fputs(header, prog); fflush(prog);
    }
    pthread_t *th = malloc(sizeof(pthread_t) * NTH);
    for (int i = 0; i < NTH; i++) pthread_create(&th[i], NULL, worker, NULL);
    for (int i = 0; i < NTH; i++) pthread_join(th[i], NULL);
    fclose(prog);
    long closing = 0, near = 0, c1 = 0, c2 = 0; double maxerr = 0; int hist[257] = {0}; long firstidx = -1;
    for (long j = 0; j < nsv; j++) {
        int kap;
        if (decide(&sv[j], &kap)) {
            closing++; hist[kap]++;
            if (sv[j].m[0] == 1) c1++; else c2++;
            double e = fabs(sv[j].k - (double)kap); if (e > maxerr) maxerr = e;
            if (firstidx < 0) firstidx = j;
        } else near++;
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double secs = (double)(t1.tv_sec - t0.tv_sec) + 1e-9 * (double)(t1.tv_nsec - t0.tv_nsec);
    long long words = (long long)NR * NU * NU * (long long)NU * NU * NU;
    printf("LEVEL N=%d units=%d reps=%d words=%lld survivors=%ld closing=%ld near=%ld closing_m1_1=%ld closing_m1_last=%ld "
           "total=%lld max_err=%.3e p=%llu tasks=%d resumed=%ld kappa={", N, NU, NR, words, nsv, closing, near, c1, c2,
           (long long)closing * NU / NR, maxerr, (unsigned long long)PP, NT, tasks_resumed);
    int firstk = 1;
    for (int k = 0; k <= 256; k++) if (hist[k]) { printf("%s%d:%d", firstk ? "" : ",", k, hist[k]); firstk = 0; }
    printf("} first=");
    if (firstidx >= 0) { const Surv *s = &sv[firstidx]; printf("[%d,%d,%d,%d,%d,%d]", s->m[0], s->m[1], s->m[2], s->m[3], s->m[4], s->m[5]); }
    else printf("[]");
    printf(" seconds=%.1f\n", secs);
    return 0;
}
