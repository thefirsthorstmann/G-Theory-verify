/* The exchange description E_4 decided by enumeration (27 December 2026).

   The program enumerates every descent by exchanges of at most four
   chords on eighteen marks, exactly.

   Setting (Definition 2.1, Definition 2.2, Definition 2.30 of version 8). Marks 0..n-1, n = 3K, the evenly spaced
   triangle 0, K, 2K (mark 0 is the top mark, named n in the paper; every other mark keeps its name). A line passes
   once through each of the L = 3(K-1) marks off the triangle. It is admissible when the drawing (circle, triangle,
   line) is one stroke with every switch open and the line is not the polygon of its marks. X counts the crossings:
   pairs of chords whose ends alternate (line-line and line-triangle; the triangle does not cross itself) -- with
   every switch open no switch adds one.

   Enumeration. Every closed line through the L marks with no chord between neighbouring marks of the circle, each
   once up to direction: the line starts at mark 1 and its second mark is less than its last. Lemma 2.23 (a chord
   whose ends have open switches is crossed; a chord between neighbours crosses nothing) makes this a superset of the
   admissible lines; the validation run on 9, 12 and 15 marks also runs with the pruning off (option -nopr).

   For each admissible line, d = the least j in {2, 3, 4} such that some exchange of j chords gives an admissible line
   with fewer crossings, or 5 when there is none. An exchange of j chords removes j chords (positions c1 < ... < cj),
   leaving j segments s1..sj, and joins them again into one closed line: s1 followed by the other segments in any
   order and orientation, (j-1)! 2^(j-1) arrangements. Every closed line that shares at least L - j chords with the
   line arises in this way, so d is exactly the least number of exchanged chords.

   E_k holds on a line exactly when d > k. E_4 holds exactly on the lines with the fewest crossings exactly when
   d = 5 occurs only at the fewest.

   Parts. The pairs (second mark, third mark) are numbered in the order of the search; part r of P takes the pairs
   whose number is r modulo P. Every line has exactly one such pair, so the P parts cover the enumeration once.

   Usage: e4_enumerate K P r [-nopr]
   Output: counts, the histogram of X, the histogram of d by X, every line with d >= 4 (with a witness for d = 4).
   Integers only. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 30
#define MAXX 400

static int n, K, L;
static int M[MAXN];
static int adjm[MAXN][MAXN];
static unsigned char crs[MAXN][MAXN][MAXN][MAXN];
static int posM[MAXN];

static long long leaves = 0, nadm = 0;
static long long histX[MAXX];
static long long histXd[MAXX][6];
static int prune = 1;

static int cross4(int a, int b, int c, int d) {
    if (a == c || a == d || b == c || b == d) return 0;
    if (a > b) { int t = a; a = b; b = t; }
    int in_c = (a < c && c < b), in_d = (a < d && d < b);
    return in_c != in_d;
}

/* arcsel[a][b][c]: at mark a, with chords to b and to c, the arc paired with the chord to b under the open switch:
   the forward arc (index a) when b is the nearer chord, the backward arc (index a - 1) otherwise (Definition 2.2) */
static unsigned char arcsel[MAXN][MAXN][MAXN];
static int uf[MAXN];
static int findr(int u) { while (uf[u] != u) { uf[u] = uf[uf[u]]; u = uf[u]; } return u; }
static void unite(int u, int v) { u = findr(u); v = findr(v); if (u != v) uf[u] = v; }

/* closed curves with every switch open: arcs 0..n-1 (arc u from mark u to mark u+1), each chord joins the arc it is
   paired with at each end; the curves are the components. */
static int curves(const int *p) {
    for (int u = 0; u < n; u++) uf[u] = u;
    unite(0, K - 1); unite(K, 2 * K - 1); unite(2 * K, n - 1);
    for (int t = 0; t < L; t++) {
        int a = p[t], b = p[(t + 1) % L], pa = p[(t + L - 1) % L], nb = p[(t + 2) % L];
        unite(arcsel[a][b][pa], arcsel[b][a][nb]);
    }
    int c = 0;
    for (int u = 0; u < n; u++) if (findr(u) == u) c++;
    return c;
}

static int is_polygon(const int *p) {
    for (int t = 0; t < L; t++) {
        int d = (posM[p[(t + 1) % L]] - posM[p[t]] + L) % L;
        if (d != 1 && d != L - 1) return 0;
    }
    return 1;
}

static int Xof(const int *p) {
    int g = 0, c = 0;
    for (int t = 0; t < L; t++) {
        int a = p[t], b = p[(t + 1) % L];
        if (a / K != b / K) g++;
        for (int s = t + 2; s < L; s++) {
            if (t == 0 && s == L - 1) continue;
            c += crs[a][b][p[s]][p[(s + 1) % L]];
        }
    }
    return 2 * g + c;
}

static int admissible(const int *p) { return curves(p) == 1 && !is_polygon(p); }

/* permutations of the segments 2..j (0-based 1..j-1) */
static int nperm[5];
static int perms[5][6][3];
static void init_perms(void) {
    nperm[2] = 1; perms[2][0][0] = 1;
    nperm[3] = 2; perms[3][0][0] = 1; perms[3][0][1] = 2; perms[3][1][0] = 2; perms[3][1][1] = 1;
    int q = 0, a[3] = {1, 2, 3};
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++)
        if (i != j && j != k && i != k) { perms[4][q][0] = a[i]; perms[4][q][1] = a[j]; perms[4][q][2] = a[k]; q++; }
    nperm[4] = q;
}

static int witness[MAXN];
static int witnessX;

/* the arrangements of one choice of j removed chords c[0] < ... < c[j-1]; return 1 when one gives an admissible line
   with fewer crossings */
static int try_subset(const int *p, int X0, int j, const int *c) {
    int q[MAXN];
    int segs[4], segl[4];
    /* segment i runs from position c[i]+1 to c[i+1] (indices modulo L), with c[j] = c[0] + L */
    for (int i = 0; i < j; i++) {
        int st = c[i] + 1, en = (i + 1 < j) ? c[i + 1] : c[0] + L;
        segs[i] = st; segl[i] = en - st + 1;
    }
    for (int pi = 0; pi < nperm[j]; pi++) {
        for (int mask = 0; mask < (1 << (j - 1)); mask++) {
            int identity = (mask == 0);
            for (int k = 0; k < j - 1; k++) if (perms[j][pi][k] != k + 1) identity = 0;
            if (identity) continue;
            int w = 0;
            for (int t = 0; t < segl[0]; t++) q[w++] = p[(segs[0] + t) % L];
            for (int k = 0; k < j - 1; k++) {
                int s = perms[j][pi][k];
                if (mask >> k & 1) for (int t = segl[s] - 1; t >= 0; t--) q[w++] = p[(segs[s] + t) % L];
                else for (int t = 0; t < segl[s]; t++) q[w++] = p[(segs[s] + t) % L];
            }
            if (w != L) { fprintf(stderr, "segment length error\n"); exit(3); }
            int X1 = Xof(q);
            if (X1 < X0 && admissible(q)) {
                memcpy(witness, q, sizeof(int) * L); witnessX = X1;
                return 1;
            }
        }
    }
    return 0;
}

static long long tried[5];

/* try every exchange of exactly j chords */
static int try_j(const int *p, int X0, int j) {
    int c[4];
    if (j == 2) {
        for (c[0] = 0; c[0] < L; c[0]++) for (c[1] = c[0] + 1; c[1] < L; c[1]++) {
            tried[2]++; if (try_subset(p, X0, 2, c)) return 1; }
    } else if (j == 3) {
        for (c[0] = 0; c[0] < L; c[0]++) for (c[1] = c[0] + 1; c[1] < L; c[1]++)
            for (c[2] = c[1] + 1; c[2] < L; c[2]++) { tried[3]++; if (try_subset(p, X0, 3, c)) return 1; }
    } else {
        for (c[0] = 0; c[0] < L; c[0]++) for (c[1] = c[0] + 1; c[1] < L; c[1]++)
            for (c[2] = c[1] + 1; c[2] < L; c[2]++) for (c[3] = c[2] + 1; c[3] < L; c[3]++) {
                tried[4]++; if (try_subset(p, X0, 4, c)) return 1; }
    }
    return 0;
}

/* fast path, exact: an uncrossing of two crossing chords (the segment between them reversed) is an exchange of two
   chords; if one gives an admissible line with fewer crossings, d = 2. Otherwise the full enumeration decides. */
static long long fast_hits = 0;
static int fast_two(const int *p, int X0) {
    int q[MAXN];
    for (int i = 0; i < L; i++) {
        int a = p[i], b = p[(i + 1) % L];
        for (int k = i + 2; k < L; k++) {
            if (i == 0 && k == L - 1) continue;
            if (!crs[a][b][p[k]][p[(k + 1) % L]]) continue;
            for (int t = 0; t <= i; t++) q[t] = p[t];
            for (int t = i + 1; t <= k; t++) q[t] = p[k + i + 1 - t];
            for (int t = k + 1; t < L; t++) q[t] = p[t];
            if (admissible(q) && Xof(q) < X0) { memcpy(witness, q, sizeof(int) * L); witnessX = Xof(q); return 1; }
        }
    }
    return 0;
}

static int dlevel(const int *p, int X0) {
    if (fast_two(p, X0)) { fast_hits++; return 2; }
    for (int j = 2; j <= 4; j++) if (try_j(p, X0, j)) return j;
    return 5;
}

static void print_line(const int *p) {
    for (int t = 0; t < L; t++) printf(t ? "-%d" : "%d", p[t] ? p[t] : n);
}

static int path[MAXN], used[MAXN];
static int P, R;
static long long pair_idx = 0;

static void leaf(void) {
    leaves++;
    if (!admissible(path)) return;
    nadm++;
    int X = Xof(path);
    if (X >= MAXX) { fprintf(stderr, "X too large\n"); exit(2); }
    histX[X]++;
    int d = dlevel(path, X);
    histXd[X][d]++;
    if (d >= 4) {
        printf("LINE d=%d X=%d ", d, X); print_line(path);
        if (d == 4) { printf(" witness X=%d ", witnessX); print_line(witness); }
        printf("\n");
    }
}

static void rec(int depth) {
    int last = path[depth - 1];
    if (depth == L) {
        if (path[1] < last && !(prune && adjm[last][path[0]])) leaf();
        return;
    }
    for (int i = 1; i < L; i++) {
        int y = M[i];
        if (used[y] || (prune && adjm[last][y])) continue;
        if (depth == 2) {
            long long me = pair_idx++;
            if (me % P != R) continue;
        }
        used[y] = 1; path[depth] = y;
        rec(depth + 1);
        used[y] = 0;
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: e4_enumerate K P r [-nopr]\n"); return 1; }
    K = atoi(argv[1]); P = atoi(argv[2]); R = atoi(argv[3]);
    if (argc > 4 && !strcmp(argv[4], "-nopr")) prune = 0;
    n = 3 * K; L = 3 * (K - 1);
    int w = 0;
    for (int x = 0; x < n; x++) if (x % K) { posM[x] = w; M[w++] = x; }
    for (int x = 0; x < n; x++) for (int y = 0; y < n; y++)
        adjm[x][y] = (x % K) && (y % K) && (x - y == 1 || y - x == 1);
    for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) for (int c = 0; c < n; c++) for (int d = 0; d < n; d++)
        crs[a][b][c][d] = (unsigned char)cross4(a, b, c, d);
    init_perms();
    for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) for (int c = 0; c < n; c++)
        arcsel[a][b][c] = (unsigned char)(((b - a + n) % n < (c - a + n) % n) ? a : (a - 1 + n) % n);
    clock_t t0 = clock();
    path[0] = M[0]; used[M[0]] = 1;
    rec(1);
    double secs = (double)(clock() - t0) / CLOCKS_PER_SEC;
    printf("SUMMARY n=%d K=%d part=%d/%d prune=%d pairs=%lld leaves=%lld admissible=%lld cpu_s=%.1f\n",
           n, K, R, P, prune, pair_idx, leaves, nadm, secs);
    printf("EXCHANGE-SUBSETS-TRIED j2=%lld j3=%lld j4=%lld; lines settled by the fast path of uncrossings %lld\n",
           tried[2], tried[3], tried[4], fast_hits);
    for (int X = 0; X < MAXX; X++) if (histX[X]) {
        printf("HIST X=%d count=%lld d2=%lld d3=%lld d4=%lld d5=%lld\n", X, histX[X],
               histXd[X][2], histXd[X][3], histXd[X][4], histXd[X][5]);
    }
    return 0;
}
