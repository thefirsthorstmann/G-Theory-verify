/* The most faces of a rotation system of a drawing on nine marks with one segment removed (27 December 2026).

   Input (stdin): one drawing per line, a name and 36 integers alpha[0..35], as for
   section_14_8_every_rotation_system_of_a_drawing_on_nine_marks.c (end 4v + j at mark v; j = 0 F, 1 N, 2 R, 3 B).

   For the whole drawing (line WHOLE) and for each of its eighteen segments removed (line WITHOUT a b, the marks of
   the segment, 0 for the paper's mark 9), every rotation system is run: at a mark with four ends the six cyclic
   orders, at a mark that lost an end the two cyclic orders of the three ends left (the codes 0 and 5, a cyclic
   order of four and its reverse, with the lost end left out).  The faces are the cycles of e -> next(alpha[e]).
   With nine marks and E segments a system with f faces lies on the surface of genus (2 - 9 + E - f)/2, so the
   graph is planar exactly when some system has f = E - 7 faces: 11 for the whole drawing, 10 with one segment
   removed.

   Output: WHOLE most <f> systems <how many reach it>; WITHOUT a b end <e> most <f> systems <how many>.
   Exact: integers only.  Compile: cc -O2 -o section_14_8_the_most_faces_with_one_segment_removed section_14_8_the_most_faces_with_one_segment_removed.c */
#include <stdio.h>
#include <string.h>

static const int PERM[6][3] = {{1,2,3},{1,3,2},{2,1,3},{2,3,1},{3,1,2},{3,2,1}};
static int alpha[36];

static void run(int gone) {              /* gone: an end of the removed segment, or -1 */
    int g2 = gone < 0 ? -1 : alpha[gone];
    int va = gone < 0 ? -1 : gone >> 2, vb = gone < 0 ? -1 : g2 >> 2;
    int code[9]; memset(code, 0, sizeof code);
    int best = 0; long long nbest = 0;
    for (;;) {
        int phi[36];
        for (int e = 0; e < 36; e++) {
            if (e == gone || e == g2) continue;
            int a = alpha[e]; int v = a >> 2;
            int o[4] = {0, PERM[code[v]][0], PERM[code[v]][1], PERM[code[v]][2]};
            int i = 0; while (o[i] != (a & 3)) i++;
            int x;
            do { i = (i + 1) & 3; x = 4 * v + o[i]; } while (x == gone || x == g2);
            phi[e] = x;
        }
        unsigned long long seen = 0ULL; int f = 0;
        for (int e = 0; e < 36; e++) {
            if (e == gone || e == g2 || ((seen >> e) & 1ULL)) continue;
            f++; int x = e; do { seen |= 1ULL << x; x = phi[x]; } while (x != e);
        }
        if (f > best) { best = f; nbest = 1; } else if (f == best) nbest++;
        int v = 8;
        for (;;) {
            if (v < 0) break;
            if (v == va || v == vb) { if (code[v] == 0) { code[v] = 5; break; } code[v] = 0; v--; continue; }
            if (code[v] < 5) { code[v]++; break; }
            code[v] = 0; v--;
        }
        if (v < 0) break;
    }
    if (gone < 0) printf("WHOLE most %d systems %lld\n", best, nbest);
    else printf("WITHOUT %d %d end %d most %d systems %lld\n", va, vb, gone, best, nbest);
}

int main(void) {
    char name[256];
    while (scanf("%255s", name) == 1) {
        for (int e = 0; e < 36; e++) if (scanf("%d", &alpha[e]) != 1) return 1;
        for (int e = 0; e < 36; e++) if (alpha[e] < 0 || alpha[e] > 35 || alpha[alpha[e]] != e || alpha[e] == e) { fprintf(stderr, "bad alpha\n"); return 2; }
        printf("DRAWING %s\n", name);
        run(-1);
        for (int e = 0; e < 36; e++) if (e < alpha[e]) run(e);
        fflush(stdout);
    }
    return 0;
}
