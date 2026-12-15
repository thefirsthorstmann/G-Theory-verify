"""Checks Proposition 2.8, Corollary 2.12 and Remark 2.14 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs. The switch rule is that of Definition 2.2 (at each mark the
arc ahead joins the chord whose other end lies fewer marks ahead), implemented as a graph on ports whose connected
components are counted by scipy; crossings are counted by direct comparison of endpoints. Exact integer arithmetic; the
random samples use fixed seeds.
- Proposition 2.8: the curve counts and crossing totals of all 60 lines at nine marks; the mirror-symmetric lines.
- Corollary 2.12: division's, doubling's and the convex figure at 729 marks; the crossings of each chord of division's
  line, with their multiplicities; the one-curve share among comparison classes of lines (a null comparison, stated with
  its tolerance, 1 to 3.5 per cent); a probe with the 243 gap marks joined as 81 triangles.
- Remark 2.14: every single reversal and every paired reversal of division's line at 729 marks, with the count of those
  that keep one stroke.

Exit status 0 when every check holds. Runtime about 85 seconds.
"""
import sys, random, itertools
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

OUT = []
def check(text, ok):
    OUT.append(bool(ok)); print(("OK    " if ok else "FAIL  ") + text, flush=True)

def chords_of(L): return [(L[k], L[(k + 1) % len(L)]) for k in range(len(L))]

def curves(M, chords):
    """Every point open (switch N) on the circle of M marks; labels taken mod M. Number of closed curves."""
    C = np.array(chords, dtype=np.int64) % M
    ends = np.concatenate([C[:, 0], C[:, 1]]); oth = np.concatenate([C[:, 1], C[:, 0]])
    o = np.argsort(ends, kind="stable")
    assert np.array_equal(ends[o], np.repeat(np.arange(M), 2)), "every mark needs exactly two chord ends"
    nb = oth[o].reshape(M, 2); q = np.arange(M)
    dist = (nb - q[:, None]) % M
    near = nb[q, np.argmin(dist, axis=1)]
    pu = 4 * C[:, 0] + 2 + (C[:, 1] != near[C[:, 0]]); pv = 4 * C[:, 1] + 2 + (C[:, 0] != near[C[:, 1]])
    rows = np.concatenate([4 * q, 4 * q, 4 * q + 1, pu]); cols = np.concatenate([4 * ((q + 1) % M) + 1, 4 * q + 2, 4 * q + 3, pv])
    g = coo_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(4 * M, 4 * M))
    return connected_components(g, directed=False)[0]

def lohi(C, M):
    C = np.asarray(C, dtype=np.int64) % M
    return np.minimum(C[:, 0], C[:, 1]), np.maximum(C[:, 0], C[:, 1])
def xmat(A, B, M):
    """Boolean matrix: chord i of A crosses chord j of B (ends alternate; a shared end never crosses)."""
    a0, a1 = lohi(A, M); b0, b1 = lohi(B, M)
    a0, a1, b0, b1 = a0[:, None], a1[:, None], b0[None, :], b1[None, :]
    shared = (a0 == b0) | (a0 == b1) | (a1 == b0) | (a1 == b1)
    return (((a0 < b0) & (b0 < a1)) ^ ((a0 < b1) & (b1 < a1))) & ~shared
def xpair(A, B, M):
    """Elementwise: chord A[k] crosses chord B[k]."""
    a0, a1 = lohi(A, M); b0, b1 = lohi(B, M)
    shared = (a0 == b0) | (a0 == b1) | (a1 == b0) | (a1 == b1)
    return ((((a0 < b0) & (b0 < a1)) ^ ((a0 < b1) & (b1 < a1))) & ~shared).astype(np.int64)
def total(chords, M):
    X = xmat(chords, chords, M); return int(X.sum()) // 2
def counts_against(Q, F, M, chunk=3000):
    out = np.empty(len(Q), dtype=np.int64)
    for s in range(0, len(Q), chunk):
        out[s:s + chunk] = xmat(Q[s:s + chunk], F, M).sum(axis=1)
    return out

# ======================================================================== nine marks
TRI = chords_of([3, 6, 9])
units9 = [1, 2, 4, 5, 7, 8]
lines9 = {}
for p in itertools.permutations(units9[1:]):
    L = [1] + list(p); key = frozenset(frozenset(c) for c in chords_of(L))
    lines9.setdefault(key, L)
rows9 = []
for key, L in lines9.items():
    rows9.append(("".join(map(str, L)), total(chords_of(L) + TRI, 9), curves(9, chords_of(L) + TRI),
                  frozenset(frozenset(9 - x for x in c) for c in key) == key,
                  any(all(L[(s + k) % 6] + L[(s + k + 3) % 6] == 9 for k in range(6)) for s in range(1))))
one9 = sorted(r[0] for r in rows9 if r[2] == 1)
def canon(s):
    s = [int(c) for c in s]; best = None
    for t in (s, s[::-1]):
        for j in range(6):
            u = t[j:] + t[:j]
            if u[0] == 1: best = min(best or "9", "".join(map(str, u)))
    return best
print(f"      nine: {len(rows9)} lines; one curve with every point open: {one9} with crossings {[r[1] for r in sorted(rows9) if r[2] == 1]}")
check("nine: exactly six of the 60 lines are one curve, and they are the six forms 142857, 147285, 147528, 148527, 152847, 174258",
      len(lines9) == 60 and {canon(s) for s in one9} == {canon(s) for s in ("142857", "147285", "147528", "148527", "152847", "174258")})
sym9 = [r for r in rows9 if r[3]]; midy9 = [r for r in rows9 if r[4]]
print(f"      nine: mirror-symmetric drawings {len(sym9)} (one curve: {[r[0] for r in sym9 if r[2] == 1]}); lines with d + d' = 9 half a turn along {len(midy9)}: {[(r[0], r[1], r[2]) for r in midy9]}")
check("nine: 16 lines are mirror-symmetric as drawings and 4 carry the mirror half a turn along (a subset); in each class the one-curve lines are 142857 (15) and 152847 (19)",
      len(sym9) == 16 and len(midy9) == 4 and all(r[3] for r in midy9)
      and sorted((r[0], r[1]) for r in sym9 if r[2] == 1) == sorted((r[0], r[1]) for r in midy9 if r[2] == 1)
      and {canon(r[0]) for r in midy9 if r[2] == 1} == {canon("142857"), canon("152847")})
best_one9 = min(r[1] for r in rows9 if r[2] == 1)
check("nine: the fewest crossings among the one-curve lines is 15, held by the three lines of the set A only",
      best_one9 == 15 and {canon(r[0]) for r in rows9 if r[2] == 1 and r[1] == 15} == {canon(s) for s in ("142857", "147528", "174258")})
pc9 = np.sort(xmat(chords_of([1, 4, 2, 8, 5, 7]), chords_of([1, 4, 2, 8, 5, 7]), 9).sum(axis=1))
check("nine: the six chords of 142857 cross 0, 0, 1, 1, 2, 2 others of the line: 3 self-crossings, each line chord crossing two triangle chords",
      pc9.tolist() == [0, 0, 1, 1, 2, 2] and xmat(chords_of([1, 4, 2, 8, 5, 7]), TRI, 9).sum(axis=1).tolist() == [2] * 6)

# ======================================================================== 729 marks
M, p, b, h = 729, 487, 730, 243
r, dig = 1, []
for _ in range(p - 1):
    r *= b; dig.append(r // p); r %= p
units = [x for x in range(1, M) if x % 3]
GAP = chords_of(list(range(3, M + 1, 3)))
dbl = [pow(2, k, M) for k in range(486)]
fig = chords_of(dig) + GAP
tot_div, self_div = total(fig, M), total(chords_of(dig), M)
tot_dbl, self_dbl = total(chords_of(dbl) + GAP, M), total(chords_of(dbl), M)
tot_cvx, self_cvx = total(chords_of(units) + GAP, M), total(chords_of(units), M)
cur = (curves(M, fig), curves(M, chords_of(dbl) + GAP), curves(M, chords_of(units) + GAP))
print(f"      729: totals (self) division {tot_div} ({self_div}), doubling {tot_dbl} ({self_dbl}), convex {tot_cvx} ({self_cvx}); curves {cur}")
check("Corollary 2.12: at 729 marks division's figure is one curve with 30,375 crossings (29,403 self), doubling seven curves with 49,689 (48,721), convex 244 curves with 486 (0)",
      (tot_div, self_div, tot_dbl, self_dbl, tot_cvx, self_cvx) == (30375, 29403, 49689, 48721, 486, 0) and cur == (1, 7, 244))
pc = xmat(chords_of(dig), chords_of(dig), M).sum(axis=1)
vals, mult = np.unique(pc, return_counts=True)
pg = xmat(chords_of(dig), GAP, M).sum(axis=1)
print(f"      729: crossings of each chord of division's line with the line: {len(vals)} values from {vals.min()} to {vals.max()}, multiplicities {sorted(set(mult.tolist()))}")
check("Corollary 2.12: each value 0 to 242 is taken by exactly two chords of division's line (a mirror pair), so the line crosses itself 0 + 1 + ... + 242 = 242*243/2 = 29,403 times; every line chord crosses exactly two gap chords",
      vals.tolist() == list(range(243)) and set(mult.tolist()) == {2} and set(pg.tolist()) == {2}
      and all(pc[k] == pc[k + h] for k in range(h)))
pcd = xmat(chords_of(dbl), chords_of(dbl), M).sum(axis=1); vd, md = np.unique(pcd, return_counts=True)
print(f"      729: the doubling order's chords: {len(vd)} values from {vd.min()} to {vd.max()}, multiplicities {sorted(set(md.tolist()))}")

# ---------------------------------------------------------------- the one-curve share in comparison classes
rng = random.Random(20261214)
def rand_line():
    L = units[:]; rng.shuffle(L); return L
def rand_midy():
    reps = [u for u in units if u < 365]; rng.shuffle(reps)
    first = [u if rng.random() < 0.5 else M - u for u in reps]
    return first + [M - u for u in first]
N0 = 2000
c_free = sum(curves(M, chords_of(rand_line()) + GAP) == 1 for _ in range(N0))
c_midy = sum(curves(M, chords_of(rand_midy()) + GAP) == 1 for _ in range(N0))
def prim_roots(n, ph, fac):
    return [g for g in range(2, n) if np.gcd(g, n) == 1 and all(pow(g, ph // q, n) != 1 for q in fac)]
g729 = prim_roots(729, 486, (2, 3)); g487 = prim_roots(487, 486, (2, 3))
def undirected(seqs):
    seen = {}
    for s in seqs:
        k = frozenset(frozenset(c) for c in chords_of(s)); seen.setdefault(k, s)
    return list(seen.values())
orb729 = undirected([[pow(g, k, M) for k in range(486)] for g in g729])
orb487 = undirected([[b * pow(g, k, p) // p for k in range(486)] for g in g487])
c729 = sum(curves(M, chords_of(L) + GAP) == 1 for L in orb729)
c487 = sum(curves(M, chords_of(L) + GAP) == 1 for L in orb487)
div_in_487 = any(frozenset(frozenset(c) for c in chords_of(L)) == frozenset(frozenset(c) for c in chords_of(dig)) for L in orb487)
print(f"      one curve: free random lines {c_free}/{N0} ({100 * c_free / N0:.1f} %); random Midy lines {c_midy}/{N0} ({100 * c_midy / N0:.1f} %); "
      f"orbits of full-order steps mod 729 {c729}/{len(orb729)}; digit-map images of full-order steps mod 487 {c487}/{len(orb487)} (division's among them: {div_in_487})")
check("Corollary 2.12, a null comparison: free random lines are one curve between 1 and 3.5 per cent of the time at this program's seed (another seed gave 2.15)", 0.01 < c_free / N0 < 0.035)
SE = lambda k, n: (k / n * (1 - k / n) / n) ** 0.5
print(f"      sampling errors: free {100 * SE(c_free, N0):.1f} %, Midy {100 * SE(c_midy, N0):.1f} %")

# ---------------------------------------------------------------- a probe of the definition of the gaps: 81 triangles
TRI81 = [c for k in range(1, 82) for c in chords_of([3 * k, 3 * k + 243, 3 * k + 486])]
c_div81 = curves(M, chords_of(dig) + TRI81)
c_free81 = sum(curves(M, chords_of(rand_line()) + TRI81) == 1 for _ in range(1000))
c_dbl81 = curves(M, chords_of(dbl) + TRI81)
print(f"      probe, gaps as 81 triangles: division's line {c_div81} curve(s), doubling {c_dbl81}; free random lines one curve {c_free81}/1000")

# ---------------------------------------------------------------- single reversals (Remark 2.14), all of them
n = len(dig); La = np.array(dig, dtype=np.int64); F = np.array(fig, dtype=np.int64)
I, J = [], []
for i in range(n):
    for j in range(i + 2, n):
        if i == 0 and j == n - 1: continue
        I.append(i); J.append(j)
I, J = np.array(I), np.array(J)
a_, b_, c_, d_ = La[I], La[(I + 1) % n], La[J], La[(J + 1) % n]
Cl = counts_against(np.stack([La, np.roll(La, -1)], 1), F, M)          # each line chord k = (L[k], L[k+1]) against the figure
f1, f2 = np.stack([a_, c_], 1), np.stack([b_, d_], 1)
delta = counts_against(f1, F, M) + counts_against(f2, F, M) + xpair(f1, f2, M) - Cl[I] - Cl[J] + xpair(np.stack([a_, b_], 1), np.stack([c_, d_], 1), M)
def rev(L, i, j): return L[:i + 1] + L[i + 1:j + 1][::-1] + L[j + 1:]
srng = random.Random(502); okr = True
for k in srng.sample(range(len(delta)), 40):
    okr = okr and total(chords_of(rev(dig, int(I[k]), int(J[k]))) + GAP, M) == tot_div + int(delta[k])
imp = np.where(delta < 0)[0]
check(f"Remark 2.14: {len(delta)} single reversals; {len(imp)} lower the total; the most improving lowers it by {-int(delta.min())}; 40 random moves agree with a full recount",
      len(delta) == 117369 and len(imp) == 48620 and int(delta.min()) == -484 and okr)
order_ = imp[np.argsort(delta[imp], kind="stable")]
kept_first, best_first = 0, None
for k in order_[:2000]:
    if curves(M, chords_of(rev(dig, int(I[k]), int(J[k]))) + GAP) == 1:
        kept_first += 1; best_first = best_first if best_first is not None else int(delta[k])
kept_all, best_all = 0, 0
for k in order_:
    if curves(M, chords_of(rev(dig, int(I[k]), int(J[k]))) + GAP) == 1:
        kept_all += 1; best_all = min(best_all, int(delta[k]))
ties = int(np.sum(delta[imp] == delta[order_[1999]]))
print(f"      single: of the first 2000 improving (stable order) {kept_first} keep one stroke, the best {best_first}; of all {len(imp)} improving {kept_all} keep one stroke, the best {best_all}; moves tied at the 2000th value: {ties}")
check("Remark 2.14: 984 of the first 2000 improving single reversals keep one stroke, the largest such improvement 479",
      kept_first == 984 and best_first == -479)

# ---------------------------------------------------------------- paired reversals (Remark 2.14), all of them
PI = np.array([i for i in range(h) for j in range(i + 2, i + h)]); PJ = np.array([j for i in range(h) for j in range(i + 2, i + h)])
g = lambda k: La[k % n]
R4 = [np.stack([g(PI), g(PI + 1)], 1), np.stack([g(PJ), g(PJ + 1)], 1), np.stack([g(PI + h), g(PI + h + 1)], 1), np.stack([g(PJ + h), g(PJ + h + 1)], 1)]
A4 = [np.stack([g(PI), g(PJ)], 1), np.stack([g(PI + 1), g(PJ + 1)], 1), np.stack([g(PI + h), g(PJ + h)], 1), np.stack([g(PI + h + 1), g(PJ + h + 1)], 1)]
pdelta = sum(counts_against(A, F, M) for A in A4) - sum(counts_against(E, F, M) for E in R4)
pdelta = pdelta - sum(xpair(A, E, M) for A in A4 for E in R4)
pdelta = pdelta + sum(xpair(R4[k], R4[l], M) + xpair(A4[k], A4[l], M) for k in range(4) for l in range(k + 1, 4))
def prev(L, i, j):
    N = list(L)
    for t in range(j - i):
        N[(i + 1 + t) % n] = L[(j - t) % n]; N[(i + h + 1 + t) % n] = L[(j + h - t) % n]
    return N
okp = True
for k in random.Random(522).sample(range(len(pdelta)), 40):
    N = prev(dig, int(PI[k]), int(PJ[k]))
    okp = okp and all(N[t] + N[t + h] == M for t in range(h)) and total(chords_of(N) + GAP, M) == tot_div + int(pdelta[k])
pimp = np.where(pdelta < 0)[0]
check(f"Remark 2.14: {len(pdelta)} paired reversals keep the mirror; {len(pimp)} lower the total, the most by {-int(pdelta.min())}; 40 random moves agree with a full recount",
      len(pdelta) == 58563 and len(pimp) == 24224 and int(pdelta.min()) == -962 and okp)
porder = pimp[np.argsort(pdelta[pimp], kind="stable")]
pk_first, pfirst = 0, None
for k in porder[:2000]:
    if curves(M, chords_of(prev(dig, int(PI[k]), int(PJ[k]))) + GAP) == 1:
        pk_first += 1; pfirst = pfirst or (int(PI[k]), int(PJ[k]), int(pdelta[k]))
pk_all, pbest = 0, 0
for k in porder:
    if curves(M, chords_of(prev(dig, int(PI[k]), int(PJ[k]))) + GAP) == 1:
        pk_all += 1; pbest = min(pbest, int(pdelta[k]))
print(f"      paired: of the first 2000 improving {pk_first} keep one stroke, the first {pfirst}; of all {len(pimp)} improving {pk_all} keep one stroke, the best {pbest}")
check("Remark 2.14: 963 of the first 2000 improving paired reversals keep one stroke; the first is i = 97, j = 112, lowering the total by 954",
      pk_first == 963 and pfirst == (97, 112, -954))
print(f"      shares: single {len(imp)}/{len(delta)} = {len(imp) / len(delta):.6f}; paired {len(pimp)}/{len(pdelta)} = {len(pimp) / len(pdelta):.6f}; sqrt(2) - 1 = {2 ** 0.5 - 1:.6f}")

print(f"\n{sum(OUT)} of {len(OUT)} checks hold")
sys.exit(0 if all(OUT) else 1)
