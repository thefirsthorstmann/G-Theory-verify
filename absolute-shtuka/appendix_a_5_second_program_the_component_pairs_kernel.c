/* Checks Proposition A.5.5(ii), at the pairs of components of its proof other than (25, 27), of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

   The statement. Proposition A.5.5(ii): no closing level N has both components of one of the 22 pairs listed there. The
   draft states that the pairs of components other than (25, 27) are reproduced in full by a second program written from
   the statement; this kernel is that program.

   The method. The kernel is written from the statement and shares no code with appendix_a_5_the_component_pair_sieve_kernel.c.
   Components: R (representatives, read from a file, one six-tuple per line) and E (enumerated: every tuple (1, e2, ..., e6)
   of units modulo its modulus). A component is "B:a" (binary, a >= 3, class r = s.m mod 2^(a-1)) or "O:q:f" (the odd
   prime power q^f); at most two odd components and at most one binary component. Forms per block (the block 0 is the binary
   class 0 with every odd block coordinate 0): with t = 0 odd components, a block other than 0 has value 0 and the block 0 a
   value T != 0; with t = 1, a block other than 0 has a constant v and the block 0 al + de h(k), de != 0; with t = 2, a block
   other than 0 has w(k1) + u(k2) and the block 0 w(k1) + u(k2) + de h1(k1) h2(k2), de != 0. Empty cells have value 0. A
   configuration fails when de is forced to 0 (R1), when a singleton is forced to 0 (R2), or, where required, when the value
   B at an odd component q^1 with trivial character is forced to 0 (RB): B = 0 exactly when the cell function of every block
   at a fixed k_q != 0 lies in the kernel of the remaining odd coordinates. Forcing is decided exactly: gain graphs with
   integer potentials for t = 2, sets of forms for t = 1. Settings: U, every character and no requirement on B, which is the
   statement; L, the restrictions of the least closing level (the Legendre character only at 3, 5 and 7; B required at an
   odd prime dividing N once with trivial character). The kernel prints, per representative, the number of E tuples that
   pass E's own single test and the number of joint survivors, then the survivors per combination of characters, their sum
   and the total.
       cc -O2 -o appendix_a_5_second_program_the_component_pairs_kernel appendix_a_5_second_program_the_component_pairs_kernel.c -lpthread
       ./appendix_a_5_second_program_the_component_pairs_kernel SETTING COMP_R REPSFILE COMP_E NTHREADS [MAXLIST]
   For a pair (X, Y) of Proposition A.5.5(ii) with X > Y the representatives are at X, in
   data/orbits_for_the_component_pairs_kernel/reps_O_<q>_<f>_U.txt, and Y is enumerated; for example
       ./appendix_a_5_second_program_the_component_pairs_kernel U O:5:1 data/orbits_for_the_component_pairs_kernel/reps_O_5_1_U.txt O:3:1 3

   The kernel prints its counts and does not assert them.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>

typedef struct { int bin; int a; int q, f, qf1, mod; } comp_t;

static int SG[64][6];
static int NOCLASS0 = 0;   /* JS_BIN_NO_CLASS0=1: the binary-only single test without the condition on the binary class 0 */
static char SETTING;
static comp_t CR, CE;
static int NREPS;
static int (*REPS)[6];
static int NTH = 1;
static long MAXLIST = 0;

static int legendre(int a, int p) {
    a %= p; if (a < 0) a += p; if (a == 0) return 0;
    long r = 1, b = a; int e = (p - 1) / 2;
    while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; }
    return r == 1 ? 1 : -1;
}


static comp_t parse(const char *s) {
    comp_t c; memset(&c, 0, sizeof c);
    if (s[0] == 'B') { c.bin = 1; c.a = atoi(s + 2); c.mod = 1 << (c.a - 1); }
    else { int q, f; sscanf(s, "O:%d:%d", &q, &f); c.q = q; c.f = f; c.qf1 = 1; for (int i = 1; i < f; i++) c.qf1 *= q; c.mod = c.qf1 * q; }
    return c;
}

static int is_unit(const comp_t *c, int x) { return c->bin ? (x & 1) : (x % c->q != 0); }

/* ---------- the joint test ---------- */
/* odd component list for a test: up to two (q, f, qf1, character h[], needB) */
typedef struct { int q, f, qf1; int h[16]; int needB; } oc_t;

/* t = 2 block analysis.  cnt[i*q2+j].  Returns 0 on failure.  Sets *b1, *b2 to 1 if the block's B-condition at
   component 1 / component 2 is forced. */
static int block2(const int *cnt, int is0, const oc_t *o1, const oc_t *o2, int *b1, int *b2) {
    int p = o1->q, q = o2->q, nv = p + q;
    int comp[32], pot[32], adjn[32], adj[32][16], adjg[32][16];
    for (int v = 0; v < nv; v++) { comp[v] = -1; adjn[v] = 0; }
    for (int i = 0; i < p; i++) for (int j = 0; j < q; j++) if (cnt[i * q + j] == 0) {
        int g = is0 ? o1->h[i] * o2->h[j] : 0;
        adj[i][adjn[i]] = p + j; adjg[i][adjn[i]++] = g;
        adj[p + j][adjn[p + j]] = i; adjg[p + j][adjn[p + j]++] = g;
    }
    int stack[32];
    for (int v = 0; v < nv; v++) if (comp[v] < 0) {
        int sp = 0; stack[sp++] = v; comp[v] = v; pot[v] = 0;
        while (sp) {
            int x = stack[--sp];
            for (int e = 0; e < adjn[x]; e++) {
                int y = adj[x][e], g = adjg[x][e];
                int want = -g - pot[x];          /* pot[R] + pot[C] = -g */
                if (comp[y] < 0) { comp[y] = v; pot[y] = want; stack[sp++] = y; }
                else if (pot[y] != want) { if (is0) return 0; else { fprintf(stderr, "gain-0 imbalance?\n"); exit(2); } }
            }
        }
    }
    /* R2: singletons */
    for (int i = 0; i < p; i++) for (int j = 0; j < q; j++) if (cnt[i * q + j] == 1) {
        int g = is0 ? o1->h[i] * o2->h[j] : 0;
        if (comp[i] == comp[p + j] && pot[i] + pot[p + j] + g == 0) return 0;
    }
    /* B at component 2 (fixed k2 != 0, trivial character there): rows must all be forced equal after adding de*h1 */
    int f2 = 1;
    for (int i = 1; i < p && f2; i++)
        if (!(comp[i] == comp[0] && pot[i] - pot[0] + (is0 ? o1->h[i] : 0) == 0)) f2 = 0;
    int f1 = 1;
    for (int j = 1; j < q && f1; j++)
        if (!(comp[p + j] == comp[p] && pot[p + j] - pot[p] + (is0 ? o2->h[j] : 0) == 0)) f1 = 0;
    *b1 = f1; *b2 = f2;
    return 1;
}

/* t = 1 block analysis: cnt[k], k < q.  Returns 0 on failure; *bf = 1 if the B-condition is forced. */
static int block1(const int *cnt, int is0, const oc_t *o, int *bf) {
    int q = o->q;
    if (!is0) {
        int e = 0, s = 0;
        for (int k = 0; k < q; k++) { if (cnt[k] == 0) e = 1; if (cnt[k] == 1) s = 1; }
        if (e && s) return 0;
        *bf = e;
        return 1;
    }
    /* forms: 0 -> al, +1 -> al+de, -1 -> al-de; index by h value + 1 */
    int inS[3] = {0, 0, 0}, nS = 0;
    /* k = 0 has h = 0 -> form al (index 1); h = +1 -> al + de (index 2); h = -1 -> al - de (index 0) */
    for (int k = 0; k < q; k++) if (cnt[k] == 0) { int idx = o->h[k] + 1; if (!inS[idx]) { inS[idx] = 1; nS++; } }
    if (nS >= 2) return 0;
    for (int k = 0; k < q; k++) if (cnt[k] == 1) { int idx = o->h[k] + 1; if (inS[idx]) return 0; }
    *bf = inS[2];                /* B = al + de (trivial character, k != 0) */
    return 1;
}

/* the joint test for one character choice.  res[c][s]: residues per component (c over the components of the test,
   binary first if present).  Returns 1 if it passes. */
typedef struct { int bin; int binmod; int nodd; oc_t o[2]; } test_t;

static int joint(const test_t *T, int res[3][64]) {
    /* block id and in-block cell for each sign vector */
    int blk[64], cell[64];
    int cpb = 1;
    for (int c = 0; c < T->nodd; c++) cpb *= T->o[c].q;
    for (int s = 0; s < 64; s++) {
        int b = 0, ce = 0, ci = 0;
        if (T->bin) { b = res[0][s]; ci = 1; }
        for (int c = 0; c < T->nodd; c++) {
            int x = res[ci + c][s];
            int cc = x % T->o[c].qf1, kk = x / T->o[c].qf1;
            b = b * T->o[c].qf1 + cc;
            ce = ce * T->o[c].q + kk;
        }
        blk[s] = b; cell[s] = ce;
    }
    /* distinct blocks */
    int ub[64], nub = 0;
    for (int s = 0; s < 64; s++) { int f = 0; for (int i = 0; i < nub; i++) if (ub[i] == blk[s]) { f = 1; break; } if (!f) ub[nub++] = blk[s]; }
    int has0 = 0;
    for (int i = 0; i < nub; i++) if (ub[i] == 0) has0 = 1;
    if (!has0 && !(T->nodd == 0 && NOCLASS0)) return 0;   /* block 0 entirely empty: de (or T) forced 0 */
    int Bforced[2] = {1, 1};
    int cnt[256];
    for (int i = 0; i < nub; i++) {
        int b = ub[i], is0 = (b == 0);
        memset(cnt, 0, sizeof(int) * cpb);
        for (int s = 0; s < 64; s++) if (blk[s] == b) cnt[cell[s]]++;
        if (T->nodd == 0) {
            if (!is0) { if (cnt[0] == 1) return 0; }
            /* block 0 is occupied here (has0), so T is not forced 0 */
        } else if (T->nodd == 1) {
            int bf = 0;
            if (!block1(cnt, is0, &T->o[0], &bf)) return 0;
            if (!bf) Bforced[0] = 0;
        } else {
            int b1 = 0, b2 = 0;
            if (!block2(cnt, is0, &T->o[0], &T->o[1], &b1, &b2)) return 0;
            if (!b1) Bforced[0] = 0;
            if (!b2) Bforced[1] = 0;
        }
    }
    /* blocks never hit are entirely empty: their B-condition is forced, so they do not change Bforced */
    for (int c = 0; c < T->nodd; c++) if (T->o[c].needB && Bforced[c]) return 0;
    return 1;
}

/* the character choices allowed for an odd component in the setting; returns count, fills kinds (0 = T, 1 = L) */
static int kinds_for(int q, int *kinds) {
    if (SETTING == 'U') { kinds[0] = 0; kinds[1] = 1; return 2; }
    if (q == 3 || q == 5 || q == 7) { kinds[0] = 0; kinds[1] = 1; return 2; }
    kinds[0] = 0; return 1;
}

static void set_oc(oc_t *o, const comp_t *c, int kind) {
    o->q = c->q; o->f = c->f; o->qf1 = c->qf1;
    for (int k = 0; k < c->q; k++) o->h[k] = kind == 0 ? (k ? 1 : 0) : legendre(k, c->q);
    o->needB = (SETTING == 'L' && c->f == 1 && kind == 0);
}

/* test with the given components (1 or 2), every allowed character combination; 1 if some passes */
static int any_pass(const comp_t **cs, int nc, const int **mus) {
    int res[3][64];
    /* order: binary first */
    const comp_t *ord[2]; const int *om[2]; int no = 0;
    for (int i = 0; i < nc; i++) if (cs[i]->bin) { ord[no] = cs[i]; om[no++] = mus[i]; }
    for (int i = 0; i < nc; i++) if (!cs[i]->bin) { ord[no] = cs[i]; om[no++] = mus[i]; }
    for (int c = 0; c < no; c++) for (int s = 0; s < 64; s++) {
        int v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * om[c][j];
        v %= ord[c]->mod; if (v < 0) v += ord[c]->mod; res[c][s] = v;
    }
    test_t T; memset(&T, 0, sizeof T);
    int ci = 0;
    if (ord[0]->bin) { T.bin = 1; T.binmod = ord[0]->mod; ci = 1; }
    T.nodd = no - ci;
    int k0[2], k1[2], n0 = 1, n1 = 1;
    if (T.nodd >= 1) n0 = kinds_for(ord[ci]->q, k0);
    if (T.nodd >= 2) n1 = kinds_for(ord[ci + 1]->q, k1);
    for (int a = 0; a < n0; a++) for (int b = 0; b < n1; b++) {
        if (T.nodd >= 1) set_oc(&T.o[0], ord[ci], k0[a]);
        if (T.nodd >= 2) set_oc(&T.o[1], ord[ci + 1], k1[b]);
        if (joint(&T, res)) return 1;
    }
    return 0;
}

/* the test with a given character kind per component (kinds[i] for cs[i]; ignored for a binary component) */
static int pass_with_kinds(const comp_t **cs, int nc, const int **mus, const int *kinds) {
    int res[3][64];
    const comp_t *ord[2]; const int *om[2]; int ok[2]; int no = 0;
    for (int i = 0; i < nc; i++) if (cs[i]->bin) { ord[no] = cs[i]; om[no] = mus[i]; ok[no++] = kinds[i]; }
    for (int i = 0; i < nc; i++) if (!cs[i]->bin) { ord[no] = cs[i]; om[no] = mus[i]; ok[no++] = kinds[i]; }
    for (int c = 0; c < no; c++) for (int s = 0; s < 64; s++) {
        int v = 0; for (int j = 0; j < 6; j++) v += SG[s][j] * om[c][j];
        v %= ord[c]->mod; if (v < 0) v += ord[c]->mod; res[c][s] = v;
    }
    test_t T; memset(&T, 0, sizeof T);
    int ci = 0;
    if (ord[0]->bin) { T.bin = 1; T.binmod = ord[0]->mod; ci = 1; }
    T.nodd = no - ci;
    if (T.nodd >= 1) set_oc(&T.o[0], ord[ci], ok[ci]);
    if (T.nodd >= 2) set_oc(&T.o[1], ord[ci + 1], ok[ci + 1]);
    return joint(&T, res);
}

static int kinds_of(const comp_t *c, int *k) { if (c->bin) { k[0] = 0; return 1; } return kinds_for(c->q, k); }

/* ---------- driver ---------- */
static unsigned char (*SINGLE_R)[2], (*SINGLE_E)[2];
static long CAND[2][2], PSURV[2][2], ANYSURV;
static long NE; static int (*ETUP)[6];    /* E tuples passing E's single test */
static long *SURV; static long LISTED = 0; static pthread_mutex_t MU = PTHREAD_MUTEX_INITIALIZER;
typedef struct { int lo, hi; } rng_t;

static void *worker(void *arg) {
    rng_t *R = (rng_t *)arg;
    const comp_t *cs[2] = {&CR, &CE};
    int kR[2], kE[2], nR = kinds_of(&CR, kR), nE = kinds_of(&CE, kE);
    long cand[2][2] = {{0}}, ps[2][2] = {{0}}, anys = 0;
    for (int r = R->lo; r < R->hi; r++) {
        long cnt = 0;
        for (long e = 0; e < NE; e++) {
            const int *mus[2] = {REPS[r], ETUP[e]};
            int any = 0;
            for (int a = 0; a < nR; a++) for (int b = 0; b < nE; b++) {
                if (!SINGLE_R[r][a] || !SINGLE_E[e][b]) continue;
                cand[a][b]++;
                int kk[2] = {kR[a], kE[b]};
                if (pass_with_kinds(cs, 2, mus, kk)) { ps[a][b]++; any = 1; }
            }
            if (any) {
                anys++;
                cnt++;
                if (MAXLIST) {
                    pthread_mutex_lock(&MU);
                    if (LISTED < MAXLIST) {
                        printf("SURVIVOR rep %d :", r); for (int j = 0; j < 6; j++) printf(" %d", REPS[r][j]);
                        printf(" | E :"); for (int j = 0; j < 6; j++) printf(" %d", ETUP[e][j]); printf("\n");
                        LISTED++;
                    }
                    pthread_mutex_unlock(&MU);
                }
            }
        }
        SURV[r] = cnt;
    }
    pthread_mutex_lock(&MU);
    for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) { CAND[a][b] += cand[a][b]; PSURV[a][b] += ps[a][b]; }
    ANYSURV += anys;
    pthread_mutex_unlock(&MU);
    return NULL;
}

static int check_mode(int argc, char **argv) {
    /* jsieve check SETTING COMP1 [COMP2]: reads tuples (6 or 12 integers per line) from stdin, prints 1/0 per line */
    SETTING = argv[2][0];
    comp_t c1 = parse(argv[3]), c2;
    int nc = 1;
    if (argc > 4) { c2 = parse(argv[4]); nc = 2; }
    const comp_t *cs[2] = {&c1, &c2};
    int m1[6], m2[6];
    while (1) {
        if (scanf("%d %d %d %d %d %d", &m1[0], &m1[1], &m1[2], &m1[3], &m1[4], &m1[5]) != 6) break;
        if (nc == 2 && scanf("%d %d %d %d %d %d", &m2[0], &m2[1], &m2[2], &m2[3], &m2[4], &m2[5]) != 6) break;
        const int *mus[2] = {m1, m2};
        printf("%d\n", any_pass(cs, nc, mus));
    }
    return 0;
}

int main(int argc, char **argv) {
    for (int t = 0; t < 64; t++) for (int j = 0; j < 6; j++) SG[t][j] = ((t >> (5 - j)) & 1) ? -1 : 1;
    if (getenv("JS_BIN_NO_CLASS0") && atoi(getenv("JS_BIN_NO_CLASS0"))) NOCLASS0 = 1;
    if (argc > 1 && strcmp(argv[1], "check") == 0) return check_mode(argc, argv);
    if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
    SETTING = argv[1][0];
    CR = parse(argv[2]);
    const char *repsfile = argv[3];
    CE = parse(argv[4]);
    NTH = atoi(argv[5]); if (NTH < 1) NTH = 1; if (NTH > 3) NTH = 3;
    if (argc > 6) MAXLIST = atol(argv[6]);
    for (int t = 0; t < 64; t++) for (int j = 0; j < 6; j++) SG[t][j] = ((t >> (5 - j)) & 1) ? -1 : 1;
    /* reps */
    FILE *fp = fopen(repsfile, "r"); if (!fp) { perror(repsfile); return 1; }
    int cap = 1024; REPS = malloc(sizeof(int[6]) * cap); NREPS = 0;
    int v[6];
    while (fscanf(fp, "%d %d %d %d %d %d", &v[0], &v[1], &v[2], &v[3], &v[4], &v[5]) == 6) {
        if (NREPS == cap) { cap *= 2; REPS = realloc(REPS, sizeof(int[6]) * cap); }
        memcpy(REPS[NREPS++], v, sizeof v);
    }
    fclose(fp);
    SINGLE_R = calloc(NREPS, 2);
    {
        int kR[2], nR = kinds_of(&CR, kR);
        const comp_t *c1[1] = {&CR};
        for (int r = 0; r < NREPS; r++) for (int a = 0; a < nR; a++) {
            const int *mu1[1] = {REPS[r]}; int kk[1] = {kR[a]};
            SINGLE_R[r][a] = pass_with_kinds(c1, 1, mu1, kk);
        }
    }
    /* E tuples: (1, e2..e6) units, filtered by E's own single test in the setting */
    int units[256], nu = 0;
    for (int x = 0; x < CE.mod; x++) if (is_unit(&CE, x)) units[nu++] = x;
    long total = 1; for (int j = 0; j < 5; j++) total *= nu;
    long ecap = 1 << 16;
    ETUP = malloc(sizeof(int[6]) * (size_t)ecap);
    NE = 0;
    if (CE.q > 16 || CR.q > 16) { fprintf(stderr, "prime too large for the fixed arrays\n"); return 1; }
    const comp_t *cs1[1] = {&CE};
    for (long idx = 0; idx < total; idx++) {
        long x = idx; int m[6]; m[0] = 1;
        for (int j = 5; j >= 1; j--) { m[j] = units[x % nu]; x /= nu; }
        const int *mus[1] = {m};
        if (any_pass(cs1, 1, mus)) {
            if (NE == ecap) { ecap *= 2; ETUP = realloc(ETUP, sizeof(int[6]) * (size_t)ecap); }
            memcpy(ETUP[NE++], m, sizeof m);
        }
    }
    SINGLE_E = calloc(NE, 2);
    {
        int kE[2], nE = kinds_of(&CE, kE);
        for (long e = 0; e < NE; e++) for (int b = 0; b < nE; b++) {
            const int *mu1[1] = {ETUP[e]}; int kk[1] = {kE[b]};
            SINGLE_E[e][b] = pass_with_kinds(cs1, 1, mu1, kk);
        }
    }
    printf("SETTING %c  R = %s (%d representatives)  E = %s: %ld tuples with first entry 1, %ld pass E's single test\n",
           SETTING, argv[2], NREPS, argv[4], total, NE);
    fflush(stdout);
    SURV = calloc(NREPS, sizeof(long));
    pthread_t th[3]; rng_t rg[3];
    int chunk = (NREPS + NTH - 1) / NTH;
    for (int i = 0; i < NTH; i++) { rg[i].lo = i * chunk; rg[i].hi = (i + 1) * chunk > NREPS ? NREPS : (i + 1) * chunk; pthread_create(&th[i], NULL, worker, &rg[i]); }
    for (int i = 0; i < NTH; i++) pthread_join(th[i], NULL);
    long tot = 0; int repsurv = 0;
    for (int r = 0; r < NREPS; r++) { tot += SURV[r]; if (SURV[r]) repsurv++; }
    for (int r = 0; r < NREPS; r++) if (SURV[r]) {
        printf("rep"); for (int j = 0; j < 6; j++) printf(" %d", REPS[r][j]); printf(" : %ld\n", SURV[r]);
    }
    {
        int kR[2], kE[2], nR = kinds_of(&CR, kR), nE = kinds_of(&CE, kE);
        long psum = 0;
        for (int a = 0; a < nR; a++) for (int b = 0; b < nE; b++) {
            printf("COMBO (R %c, E %c): %ld of %ld\n", CR.bin ? '-' : (kR[a] ? 'L' : 'T'), CE.bin ? '-' : (kE[b] ? 'L' : 'T'),
                   PSURV[a][b], CAND[a][b]);
            psum += PSURV[a][b];
        }
        printf("SUM OVER COMBINATIONS %ld; PAIRS SURVIVING SOME COMBINATION %ld\n", psum, ANYSURV);
    }
    printf("TOTAL joint survivors %ld over %d of %d representatives\n", tot, repsurv, NREPS);
    return 0;
}
