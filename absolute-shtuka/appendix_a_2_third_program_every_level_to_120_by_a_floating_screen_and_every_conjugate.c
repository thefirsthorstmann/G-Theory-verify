/* Checks Propositions A.2.1 and A.2.2 and Table A.1 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026),
   version 7, doi:10.5281/zenodo.25584453.

    The statement. For 3 <= N <= 120 a six-tuple of unit momenta closes, that is kappa = T^2 is a whole number,
   exactly when N is one of the seventeen levels of Theorem 7.9, with the counts and the values of kappa of Table A.1
   (Proposition A.2.1); no six-tuple closes at 124, 128, 148, 164, 172, 188, 212, 236 or 244 (Proposition A.2.2).
   This third program shares no code with the other two. It examines every word with the first momentum 1, and also N
   - 1 when 4 divides N, and every unit in the other five places, and counts the two first momenta apart.

   The method. T(m) = 8 tr W with W = F0 E(m1) ... F0 E(m6), F0 = (1+i)/2 G, G = [[1,1],[i,-i]], E(m) = diag(z^-m,
   z^m), z = exp(i pi/N). As (1+i)^6/64 = -i/8, T = -i tr(G E(m1) ... G E(m6)) = Im(tr) - i Re(tr); T is real, so
   Re(tr) = 0 exactly and its computed size measures the rounding; kappa = Im(tr)^2. Screen, in double precision: a
   word passes when |kappa - round(kappa)| <= 10^-9. The partial products have entries of modulus at most 2^(j/2) <=
   8, and each of the at most 30 complex operations adds a relative error of a few units of 2^-53, so the error of tr
   is below about 10^-13 and that of kappa below about 10^-11; this bound is argued and not certified, and the
   program reports the largest |Re(tr)| met. Decision of a passed word, exact by an argument and computed in floating
   point: with k = round(kappa), x = T^2 - k is an algebraic integer of Q(zeta_L), L = lcm(4, 2N), whose conjugates
   are sigma_u(T)^2 - k, u prime to L, with sigma_u(T) = -i^u tr(prod G_u E(u m_j)), G_u = [[1,1],[i^u, -i^u]]. If x
   = 0 every conjugate is 0; if x is not 0 its norm is a nonzero whole number, so some conjugate has modulus at least
   1. The word closes exactly when the largest computed |sigma_u(T)^2 - k| is below 1/2.

   Output: one line per level, with the units, the words, the words that pass the screen, the closing words with m1 =
   1 (and with m1 = N - 1), those with an irrational trace, the largest |Re tr|, the largest deviation of a closing
   word, the least deviation of a passed word that does not close, and the values of kappa with their numbers of
   words. The counts over all six-tuples are those with m1 = 1 times phi(N), or those with m1 = 1 and m1 = N - 1
   together times phi(N)/2 when 4 divides N (Lemma A.1.5(i)). The program prints only; it does not compare with Table
   A.1.

       Compile: cc -O2 -o appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate.c -lm -lpthread
       Usage:   ./appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate LO HI THREADS          (every level from LO to HI)
                ./appendix_a_2_third_program_every_level_to_120_by_a_floating_screen_and_every_conjugate list N1 N2 ... -- THREADS

   Runtime with 8 threads: about 10 seconds from 3 to 84, about 1.5 minutes from 85 to 120 and about 2 minutes at the
   nine further levels.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <pthread.h>
#include <stdatomic.h>

static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

static int N, NU, U[512];
static double C[1024], S[1024];       /* cos, sin of pi*x/N for x in [0, 2N) */
static atomic_int next_job;
static int NJOBS, REPS[2], NREPS;

typedef struct { int m[6]; } word;
typedef struct { word *w; long n, cap; long long words; double maxre; } tres;

static void push(tres *r, const int *m) {
    if (r->n == r->cap) { r->cap = r->cap ? 2 * r->cap : 1024; r->w = realloc(r->w, r->cap * sizeof(word)); }
    memcpy(r->w[r->n].m, m, 6 * sizeof(int)); r->n++;
}

static void *work(void *vv) {
    tres *r = (tres *)vv; int m[6];
    for (;;) {
        int job = atomic_fetch_add(&next_job, 1);
        if (job >= NJOBS) break;
        m[0] = REPS[job / NU]; m[1] = U[job % NU];
        /* row vectors (a, b) of P1 = G E(m1): row1 = (z^-m1, z^m1), row2 = (i z^-m1, -i z^m1) */
        double c1 = C[m[0]], s1 = S[m[0]];
        double complex r1a = c1 - I * s1, r1b = c1 + I * s1, r2a = I * (c1 - I * s1), r2b = -I * (c1 + I * s1);
        double complex A1[2] = {r1a, r1b}, A2[2] = {r2a, r2b};
        /* multiply by G E(m2) */
        #define STEP(P, Q, mm) { double complex zc = C[mm] + I * S[mm]; double complex zb = conj(zc); \
            Q[0] = (P[0] + I * P[1]) * zb; Q[1] = (P[0] - I * P[1]) * zc; }
        double complex B1[2], B2[2]; STEP(A1, B1, m[1]); STEP(A2, B2, m[1]);
        for (int i3 = 0; i3 < NU; i3++) {
            m[2] = U[i3]; double complex C1[2], C2[2]; STEP(B1, C1, m[2]); STEP(B2, C2, m[2]);
            for (int i4 = 0; i4 < NU; i4++) {
                m[3] = U[i4]; double complex D1[2], D2[2]; STEP(C1, D1, m[3]); STEP(C2, D2, m[3]);
                for (int i5 = 0; i5 < NU; i5++) {
                    m[4] = U[i5]; double complex E1[2], E2[2]; STEP(D1, E1, m[4]); STEP(D2, E2, m[4]);
                    /* tr(P5 G E(m6)) = alpha zbar + beta z, alpha = P11 + i P12, beta = P21 - i P22 */
                    double complex al = E1[0] + I * E1[1], be = E2[0] - I * E2[1];
                    double Ai = cimag(al) + cimag(be), Bi = creal(be) - creal(al);
                    double Ar = creal(al) + creal(be), Br = cimag(al) - cimag(be);
                    double mre = r->maxre;
                    for (int i6 = 0; i6 < NU; i6++) {
                        int x = U[i6];
                        double y = Ai * C[x] + Bi * S[x];
                        double re = Ar * C[x] + Br * S[x];
                        if (fabs(re) > mre) mre = fabs(re);
                        double k = y * y, d = k - nearbyint(k);
                        if (fabs(d) <= 1e-9) { m[5] = x; push(r, m); }
                    }
                    r->maxre = mre;
                    r->words += NU;
                }
            }
        }
    }
    return NULL;
}

/* sigma_u(T(m)) by the conjugated matrix product, in double complex */
static double complex sigmaT(int u, const int *m) {
    double complex iu = (u % 4 == 1) ? I : -I;
    double complex P[2][2] = {{1, 0}, {0, 1}};
    for (int j = 0; j < 6; j++) {
        long e = ((long)u * m[j]) % (2 * N);
        double complex z = cexp(I * M_PI * (double)e / N), zb = conj(z);
        double complex Mx[2][2] = {{zb, z}, {iu * zb, -iu * z}};     /* G_u E(u m_j) */
        double complex Q[2][2];
        for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) Q[a][b] = P[a][0] * Mx[0][b] + P[a][1] * Mx[1][b];
        memcpy(P, Q, sizeof P);
    }
    return -iu * (P[0][0] + P[1][1]);
}

static int run_level(int n, int T) {
    N = n; NU = 0;
    for (int u = 1; u < N; u++) if (gcd(u, N) == 1) U[NU++] = u;
    for (int x = 0; x < 2 * N; x++) { C[x] = cos(M_PI * x / N); S[x] = sin(M_PI * x / N); }
    NREPS = (N % 4 == 0) ? 2 : 1; REPS[0] = 1; REPS[1] = N - 1;
    NJOBS = NREPS * NU; atomic_store(&next_job, 0);
    pthread_t th[64]; tres R[64]; memset(R, 0, sizeof R);
    for (int i = 0; i < T; i++) pthread_create(&th[i], NULL, work, &R[i]);
    long long words = 0; double maxre = 0; long passed = 0;
    for (int i = 0; i < T; i++) { pthread_join(th[i], NULL); words += R[i].words; if (R[i].maxre > maxre) maxre = R[i].maxre; passed += R[i].n; }
    /* decide the passed words */
    int L = (N % 2) ? 4 * N : 2 * N;
    long closeA = 0, closeB = 0; double worst_close = 0, best_open = 1e9;
    static long kapA[257], kapB[257]; memset(kapA, 0, sizeof kapA); memset(kapB, 0, sizeof kapB);
    long irrA = 0;
    for (int i = 0; i < T; i++) for (long w = 0; w < R[i].n; w++) {
        int *m = R[i].w[w].m;
        double t = creal(sigmaT(1, m)); long k = lround(t * t); double dev = 0;
        for (int u = 1; u < L; u++) if (gcd(u, L) == 1) {
            double complex s = sigmaT(u, m); double dd = cabs(s * s - (double)k); if (dd > dev) dev = dd;
        }
        if (dev < 0.5) {
            if (dev > worst_close) worst_close = dev;
            if (m[0] == 1) { closeA++; kapA[k]++; double rt = sqrt((double)k); if (fabs(rt - nearbyint(rt)) > 1e-9) irrA++; }
            else { closeB++; kapB[k]++; }
        } else if (dev < best_open) best_open = dev;
    }
    for (int i = 0; i < T; i++) free(R[i].w);
    printf("N %3d units %3d words %12lld passed %6ld close(m1=1) %6ld", N, NU, words, passed, closeA);
    if (NREPS == 2) printf(" close(m1=N-1) %6ld", closeB);
    printf(" irrational(m1=1) %5ld | max|Re tr| %.1e max dev closing %.1e min dev open %.2g |", irrA, maxre, worst_close, best_open);
    for (int k = 0; k <= 256; k++) if (kapA[k] || kapB[k]) { printf(" %d(%ld", k, kapA[k]); if (NREPS == 2) printf("/%ld", kapB[k]); printf(")"); }
    printf("\n"); fflush(stdout);
    return 0;
}

int main(int argc, char **argv) {
    if (!strcmp(argv[1], "list")) {
        int i = 2; for (; i < argc && strcmp(argv[i], "--"); i++); int T = atoi(argv[i + 1]);
        for (int j = 2; j < i; j++) run_level(atoi(argv[j]), T);
        return 0;
    }
    int lo = atoi(argv[1]), hi = atoi(argv[2]), T = atoi(argv[3]);
    for (int n = lo; n <= hi; n++) run_level(n, T);
    return 0;
}
