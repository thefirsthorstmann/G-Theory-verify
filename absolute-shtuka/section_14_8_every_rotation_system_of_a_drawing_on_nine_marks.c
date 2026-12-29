/* Every rotation system of a drawing on nine marks, with the number of faces of each (27 December 2026).

   A drawing of Definition 2.2 on nine marks is a graph with nine marks of degree four and eighteen segments.
   Mark v (0..8) has four ends, numbered 4v + j with j = 0 the forward arc F, 1 the nearer chord N, 2 the farther
   chord R, 3 the backward arc B: the order in which they lie around the mark in the flat drawing.

   Input (stdin): one drawing per line, a name and 36 integers alpha[0..35], alpha[e] being the other end of the
   segment that has the end e.

   A rotation system chooses at every mark one of the six cyclic orders of its four ends, written from F:
   code r = 0..5 for (F, x, y, z) with (x, y, z) = (N,R,B), (N,B,R), (R,N,B), (R,B,N), (B,N,R), (B,R,N).
   Its faces are the cycles of e -> next(alpha[e]), next being the next end in the cyclic order at the mark of
   alpha[e].  With V = 9 and E = 18 a system with f faces lies on the orientable surface of genus (11 - f)/2.

   Output: for every drawing the number of systems with each number of faces, and every system with nine faces
   or more (the torus and the sphere), written as nine digits, the code at the marks 0..8 (mark 0 is the paper's
   mark 9, the top; marks 1..8 are the paper's 1..8).

   Exact: integers only.  Compile: cc -O2 -o section_14_8_every_rotation_system_of_a_drawing_on_nine_marks section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.c */
#include <stdio.h>
#include <string.h>

static const int PERM[6][3] = {{1,2,3},{1,3,2},{2,1,3},{2,3,1},{3,1,2},{3,2,1}};

int main(void) {
    char name[256];
    int alpha[36];
    while (scanf("%255s", name) == 1) {
        for (int e = 0; e < 36; e++) if (scanf("%d", &alpha[e]) != 1) return 1;
        for (int e = 0; e < 36; e++) if (alpha[e] < 0 || alpha[e] > 35 || alpha[alpha[e]] != e || alpha[e] == e) { fprintf(stderr, "bad alpha\n"); return 2; }
        /* nxt[v][r][j]: the end after end j in the cyclic order r at mark v (local numbers 0..3) */
        int nxt[6][4];
        for (int r = 0; r < 6; r++) {
            int o[4] = {0, PERM[r][0], PERM[r][1], PERM[r][2]};
            for (int i = 0; i < 4; i++) nxt[r][o[i]] = o[(i + 1) & 3];
        }
        long long hist[40]; memset(hist, 0, sizeof hist);
        printf("DRAWING %s\n", name);
        int code[9]; memset(code, 0, sizeof code);
        int phi[36];
        long long total = 0;
        for (;;) {
            for (int e = 0; e < 36; e++) { int a = alpha[e]; int v = a >> 2; phi[e] = 4 * v + nxt[code[v]][a & 3]; }
            unsigned long long seen = 0ULL; int f = 0;
            for (int e = 0; e < 36; e++) if (!((seen >> e) & 1ULL)) { f++; int x = e; do { seen |= 1ULL << x; x = phi[x]; } while (x != e); }
            hist[f]++; total++;
            if (f >= 9) { printf("SYSTEM %d ", f); for (int v = 0; v < 9; v++) putchar('0' + code[v]); putchar('\n'); }
            int v = 8;
            while (v >= 0 && code[v] == 5) { code[v] = 0; v--; }
            if (v < 0) break;
            code[v]++;
        }
        printf("FACES");
        for (int f = 0; f < 40; f++) if (hist[f]) printf(" %d:%lld", f, hist[f]);
        printf(" total:%lld\n", total);
        fflush(stdout);
    }
    return 0;
}
