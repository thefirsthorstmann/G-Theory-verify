/* Checks Proposition A.5.5(i) of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(i): no closing level N has 7 and 13, or 11 and 13, each dividing N exactly once. For
   two primes p, q dividing N once, with r1(s) = s.mu1 mod p and r2(s) = s.mu2 mod q, the joint form is
   A(r1, r2) = w(r1) + u(r2) + d h1(r1) h2(r2), h(0) = 0 and h(r) = chi(r), with d != 0. An empty cell has A = 0 and a cell
   holding one sign vector has A != 0. The empty cells give linear equations with integer coefficients in (w, u, d); a
   residue pair is excluded for a character pair when d vanishes on their solution space (R1) or the form of a singly
   occupied cell vanishes on it (R2).

   The method. The program is written from the statement, before and apart from the pair sieve programs, and has two
   deciders with different algorithms. Decider A uses union-find with gains, every potential being sigma*offset + pi*d with
   pi an integer, in exact integer arithmetic. Decider B uses dense Gaussian elimination modulo P = 2^31 - 1; every row and
   every tested vector has entries in {0, 1, -1} with at most three nonzero entries, so every k x k minor (k <= p + q + 1
   <= 25) has modulus at most 3^(k/2) <= 3^12.5 < P (Hadamard), and ranks and row-space membership modulo P agree with
   those over Q. The occupancy is invariant under a simultaneous permutation and a simultaneous sign change of the entries
   of (mu1, mu2), and scaling mu1 by a unit permutes the rows; so representatives are taken at the prime REP (orbits under
   signs, order and scaling) and every tuple with first entry 1 at the other prime. The program prints the counts per
   character pair, every surviving configuration and, with AB, the number of disagreements between the deciders.
       cc -O2 -o appendix_a_5_third_program_the_pair_test_at_11_13_and_7_13 appendix_a_5_third_program_the_pair_test_at_11_13_and_7_13.c -lpthread
       ./appendix_a_5_third_program_the_pair_test_at_11_13_and_7_13 p q REP deciders threads [maxpairs]
   deciders is A, B or AB, threads at most 4. The runs of the statement are 13 7 7 AB 4, 13 7 13 AB 4, 13 11 11 AB 4 and
   13 11 13 AB 4.

   The program prints its counts and does not assert them: the statement requires survive 0 in every character pair and 0
   disagreements. Runtime: about 40 seconds for the two runs at (13, 7) and about 11 minutes for the two at (13, 11).
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>

#define MAXP 32
#define MAXN (2*MAXP+1)
static const uint64_t MODP = 2147483647ULL;

static int PR, QC;          /* PR rows (prime p), QC columns (prime q) */
static int REP;             /* prime at which representatives are taken */
static int OTH;             /* the other prime */
static int use_A, use_B;
static int nthreads;
static long long maxpairs = -1;

static int legP[MAXP], legQ[MAXP];
static int reps[4096][6];
static int nreps;
static long long n_other;   /* (OTH-1)^5 */

static int legendre(int a, int p) {
    a %= p; if (a < 0) a += p;
    if (a == 0) return 0;
    long long r = 1, b = a; int e = (p - 1) / 2;
    while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; }
    return r == 1 ? 1 : -1;
}

static int absmod(int x, int p) { x %= p; if (x < 0) x += p; return x <= p - x ? x : p - x; }

static int cmp6(const int *a, const int *b) {
    for (int i = 0; i < 6; i++) { if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1; }
    return 0;
}
static void sort6(int *a) {
    for (int i = 1; i < 6; i++) { int v = a[i], j = i - 1; while (j >= 0 && a[j] > v) { a[j+1] = a[j]; j--; } a[j+1] = v; }
}
static void canon(const int *mu, int p, int *out) {
    int best[6], cur[6]; int first = 1;
    for (int a = 1; a < p; a++) {
        for (int j = 0; j < 6; j++) cur[j] = absmod(a * mu[j], p);
        sort6(cur);
        if (first || cmp6(cur, best) < 0) { memcpy(best, cur, sizeof best); first = 0; }
    }
    memcpy(out, best, sizeof best);
}
static void make_reps(int p) {
    int h = (p - 1) / 2; int t[6]; nreps = 0;
    for (t[0] = 1; t[0] <= h; t[0]++) for (t[1] = t[0]; t[1] <= h; t[1]++)
    for (t[2] = t[1]; t[2] <= h; t[2]++) for (t[3] = t[2]; t[3] <= h; t[3]++)
    for (t[4] = t[3]; t[4] <= h; t[4]++) for (t[5] = t[4]; t[5] <= h; t[5]++) {
        int c[6]; canon(t, p, c);
        if (cmp6(c, t) == 0) { memcpy(reps[nreps], t, sizeof t); nreps++; }
    }
}

/* r[s] = sum_j s_j mu_j mod p, bit j of s set means s_j = +1 */
static void sums(const int *mu, int p, int *r) {
    for (int s = 0; s < 64; s++) {
        int v = 0;
        for (int j = 0; j < 6; j++) v += ((s >> j) & 1) ? mu[j] : -mu[j];
        v %= p; if (v < 0) v += p; r[s] = v;
    }
}

/* ---------- decider A: union-find with gains ---------- */
typedef struct { int par[MAXN], sg[MAXN], pi[MAXN]; } UF;
static void uf_find(UF *u, int x, int *root, int *s, int *pi) {
    /* returns val(x) = s*val(root) + pi*d */
    int path[MAXN], np = 0, y = x;
    while (u->par[y] != y) { path[np++] = y; y = u->par[y]; }
    /* compress from the node nearest the root outward */
    for (int k = np - 1; k >= 0; k--) {
        int z = path[k], pz = u->par[z];
        if (pz != y) { /* pz already points to y after compression */
            u->pi[z] = u->sg[z] * u->pi[pz] + u->pi[z];
            u->sg[z] = u->sg[z] * u->sg[pz];
            u->par[z] = y;
        }
    }
    *root = y;
    if (x == y) { *s = 1; *pi = 0; } else { *s = u->sg[x]; *pi = u->pi[x]; }
}
static long long bip_viol = 0; /* row and column in one component with equal signs: must stay 0 */
static int decideA(const unsigned char *cnt, const int *h1, const int *h2) {
    UF u; int n = PR + QC;
    for (int i = 0; i < n; i++) { u.par[i] = i; u.sg[i] = 1; u.pi[i] = 0; }
    for (int a = 0; a < PR; a++) for (int b = 0; b < QC; b++) {
        if (cnt[a * QC + b]) continue;
        int c = h1[a] * h2[b];
        int ra, sa, pa, rb, sb, pb;
        uf_find(&u, a, &ra, &sa, &pa);
        uf_find(&u, PR + b, &rb, &sb, &pb);
        if (ra == rb) {
            if (sa + sb != 0) { __sync_fetch_and_add(&bip_viol, 1); }
            if (pa + pb + c != 0) return 1;           /* R1: d forced to 0 */
        } else {
            u.par[rb] = ra; u.sg[rb] = -sa * sb; u.pi[rb] = -sb * (c + pa + pb);
        }
    }
    for (int a = 0; a < PR; a++) for (int b = 0; b < QC; b++) {
        if (cnt[a * QC + b] != 1) continue;
        int c = h1[a] * h2[b];
        int ra, sa, pa, rb, sb, pb;
        uf_find(&u, a, &ra, &sa, &pa);
        uf_find(&u, PR + b, &rb, &sb, &pb);
        if (ra == rb && pa + pb + c == 0) return 2;  /* R2: a singleton forced to 0 */
    }
    return 0;
}

/* ---------- decider B: Gaussian elimination modulo 2^31 - 1 ---------- */
static inline uint64_t mulm(uint64_t a, uint64_t b) { return (a * b) % MODP; }
static uint64_t invm(uint64_t a) { uint64_t r = 1, e = MODP - 2; while (e) { if (e & 1) r = mulm(r, a); a = mulm(a, a); e >>= 1; } return r; }
typedef struct { uint64_t row[MAXN][MAXN]; int col[MAXN]; int rank; int nc; } EB;
static int eb_reduce(EB *e, uint64_t *v) { /* returns 1 if v reduces to zero */
    for (int k = 0; k < e->rank; k++) {
        uint64_t f = v[e->col[k]];
        if (!f) continue;
        uint64_t nf = MODP - f;
        for (int j = 0; j < e->nc; j++) if (e->row[k][j]) v[j] = (v[j] + mulm(nf, e->row[k][j])) % MODP;
    }
    for (int j = 0; j < e->nc; j++) if (v[j]) return 0;
    return 1;
}
static void eb_add(EB *e, uint64_t *v) {
    int j0 = -1; for (int j = 0; j < e->nc; j++) if (v[j]) { j0 = j; break; }
    uint64_t iv = invm(v[j0]);
    for (int j = 0; j < e->nc; j++) e->row[e->rank][j] = mulm(v[j], iv);
    e->col[e->rank] = j0; e->rank++;
}
static inline uint64_t md(int x) { return x >= 0 ? (uint64_t)x : MODP - (uint64_t)(-x); }
static int decideB(const unsigned char *cnt, const int *h1, const int *h2) {
    EB e; e.rank = 0; e.nc = PR + QC + 1; int nc = e.nc; uint64_t v[MAXN];
    for (int a = 0; a < PR; a++) for (int b = 0; b < QC; b++) {
        if (cnt[a * QC + b]) continue;
        memset(v, 0, sizeof(uint64_t) * nc);
        v[a] = 1; v[PR + b] = 1; v[PR + QC] = md(h1[a] * h2[b]);
        if (!eb_reduce(&e, v)) { eb_add(&e, v); if (e.rank == PR + QC) return 1; }
    }
    memset(v, 0, sizeof(uint64_t) * nc); v[PR + QC] = 1;
    if (eb_reduce(&e, v)) return 1;
    for (int a = 0; a < PR; a++) for (int b = 0; b < QC; b++) {
        if (cnt[a * QC + b] != 1) continue;
        memset(v, 0, sizeof(uint64_t) * nc);
        v[a] = 1; v[PR + b] = 1; v[PR + QC] = md(h1[a] * h2[b]);
        if (eb_reduce(&e, v)) return 2;
    }
    return 0;
}

/* ---------- driver ---------- */
static int H1[2][MAXP], H2[2][MAXP];  /* [0] trivial, [1] Legendre */
typedef struct { long long start, end; long long pairs; long long rej[4][3]; long long disagree; long long survivors; FILE *out; pthread_mutex_t *mx; } Job;

static void other_tuple(long long idx, int *t) {
    t[0] = 1;
    for (int j = 1; j < 6; j++) { t[j] = 1 + (int)(idx % (OTH - 1)); idx /= (OTH - 1); }
}
static void *work(void *arg) {
    Job *jb = (Job *)arg; unsigned char cnt[MAXP * MAXP]; int rP[64], rQ[64];
    for (long long i = jb->start; i < jb->end; i++) {
        int ri = (int)(i / n_other); long long oi = i % n_other;
        int muR[6], muO[6], muP[6], muQ[6];
        memcpy(muR, reps[ri], sizeof muR); other_tuple(oi, muO);
        if (REP == PR) { memcpy(muP, muR, sizeof muP); memcpy(muQ, muO, sizeof muQ); }
        else { memcpy(muQ, muR, sizeof muQ); memcpy(muP, muO, sizeof muP); }
        sums(muP, PR, rP); sums(muQ, QC, rQ);
        memset(cnt, 0, PR * QC);
        for (int s = 0; s < 64; s++) { int c = rP[s] * QC + rQ[s]; if (cnt[c] < 255) cnt[c]++; }
        int any_surv = 0; int res[4];
        for (int cc = 0; cc < 4; cc++) {
            const int *h1 = H1[cc >> 1], *h2 = H2[cc & 1];
            int ra = -1, rb = -1;
            if (use_A) ra = decideA(cnt, h1, h2);
            if (use_B) rb = decideB(cnt, h1, h2);
            if (use_A && use_B && ra != rb) jb->disagree++;
            int r = use_A ? ra : rb;
            res[cc] = r; jb->rej[cc][r]++;
            if (r == 0) any_surv = 1;
        }
        jb->pairs++;
        if (any_surv) {
            jb->survivors++;
            pthread_mutex_lock(jb->mx);
            fprintf(jb->out, "SURVIVOR muP=(%d,%d,%d,%d,%d,%d) muQ=(%d,%d,%d,%d,%d,%d) codes(1,1;1,L;L,1;L,L)=%d,%d,%d,%d\n",
                muP[0], muP[1], muP[2], muP[3], muP[4], muP[5], muQ[0], muQ[1], muQ[2], muQ[3], muQ[4], muQ[5], res[0], res[1], res[2], res[3]);
            pthread_mutex_unlock(jb->mx);
        }
    }
    return NULL;
}

/* stdin mode: lines "muP1..muP6 muQ1..muQ6"; prints the decision codes of A and B for the
   four character pairs in the order (1,1) (1,L) (L,1) (L,L): 0 survive, 1 R1, 2 R2 */
static int stdin_mode(void) {
    int muP[6], muQ[6]; unsigned char cnt[MAXP * MAXP]; int rP[64], rQ[64];
    while (scanf("%d %d %d %d %d %d %d %d %d %d %d %d", &muP[0], &muP[1], &muP[2], &muP[3], &muP[4], &muP[5],
                 &muQ[0], &muQ[1], &muQ[2], &muQ[3], &muQ[4], &muQ[5]) == 12) {
        for (int j = 0; j < 6; j++) { muP[j] = ((muP[j] % PR) + PR) % PR; muQ[j] = ((muQ[j] % QC) + QC) % QC; }
        sums(muP, PR, rP); sums(muQ, QC, rQ);
        memset(cnt, 0, PR * QC);
        for (int s = 0; s < 64; s++) { int c = rP[s] * QC + rQ[s]; if (cnt[c] < 255) cnt[c]++; }
        printf("A");
        for (int cc = 0; cc < 4; cc++) printf(" %d", decideA(cnt, H1[cc >> 1], H2[cc & 1]));
        printf(" B");
        for (int cc = 0; cc < 4; cc++) printf(" %d", decideB(cnt, H1[cc >> 1], H2[cc & 1]));
        printf("\n");
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 4 && strcmp(argv[3], "stdin") == 0) {
        PR = atoi(argv[1]); QC = atoi(argv[2]);
        for (int r = 0; r < PR; r++) { legP[r] = legendre(r, PR); H1[0][r] = r ? 1 : 0; H1[1][r] = legP[r]; }
        for (int r = 0; r < QC; r++) { legQ[r] = legendre(r, QC); H2[0][r] = r ? 1 : 0; H2[1][r] = legQ[r]; }
        return stdin_mode();
    }
    if (argc < 6) { fprintf(stderr, "usage: %s p q REP deciders threads [maxpairs]\n", argv[0]); return 2; }
    PR = atoi(argv[1]); QC = atoi(argv[2]); REP = atoi(argv[3]);
    use_A = strchr(argv[4], 'A') != NULL; use_B = strchr(argv[4], 'B') != NULL;
    nthreads = atoi(argv[5]); if (argc > 6) maxpairs = atoll(argv[6]);
    if (nthreads < 1 || nthreads > 4) { fprintf(stderr, "threads 1..4\n"); return 2; }
    OTH = (REP == PR) ? QC : PR;
    for (int r = 0; r < PR; r++) { legP[r] = legendre(r, PR); H1[0][r] = r ? 1 : 0; H1[1][r] = legP[r]; }
    for (int r = 0; r < QC; r++) { legQ[r] = legendre(r, QC); H2[0][r] = r ? 1 : 0; H2[1][r] = legQ[r]; }
    make_reps(REP);
    n_other = 1; for (int j = 1; j < 6; j++) n_other *= (OTH - 1);
    long long total = (long long)nreps * n_other;
    if (maxpairs >= 0 && maxpairs < total) total = maxpairs;
    printf("p=%d (rows) q=%d (columns); representatives at %d: %d; other prime %d, first entry 1: %lld tuples; pairs %lld; deciders %s%s; threads %d\n",
           PR, QC, REP, nreps, OTH, n_other, total, use_A ? "A" : "", use_B ? "B" : "", nthreads);
    fflush(stdout);
    pthread_t th[4]; Job jobs[4]; pthread_mutex_t mx = PTHREAD_MUTEX_INITIALIZER;
    for (int t = 0; t < nthreads; t++) {
        memset(&jobs[t], 0, sizeof(Job));
        jobs[t].start = total * t / nthreads; jobs[t].end = total * (t + 1) / nthreads;
        jobs[t].out = stdout; jobs[t].mx = &mx;
        pthread_create(&th[t], NULL, work, &jobs[t]);
    }
    long long pairs = 0, rej[4][3] = {{0}}, dis = 0, surv = 0;
    for (int t = 0; t < nthreads; t++) {
        pthread_join(th[t], NULL);
        pairs += jobs[t].pairs; dis += jobs[t].disagree; surv += jobs[t].survivors;
        for (int c = 0; c < 4; c++) for (int k = 0; k < 3; k++) rej[c][k] += jobs[t].rej[c][k];
    }
    const char *nm[4] = {"(trivial, trivial)", "(trivial, Legendre at q)", "(Legendre at p, trivial)", "(Legendre, Legendre)"};
    printf("pairs tested: %lld\n", pairs);
    for (int c = 0; c < 4; c++)
        printf("  %-26s survive %lld | R1 (d forced 0) %lld | R2 (singleton forced 0) %lld\n", nm[c], rej[c][0], rej[c][1], rej[c][2]);
    printf("pairs with at least one surviving character pair: %lld\n", surv);
    if (use_A && use_B) printf("A/B disagreements on the decision code (survive / R1 / R2): %lld\n", dis);
    if (use_A) printf("bipartite sign violations (must be 0): %lld\n", bip_viol);
    return 0;
}
