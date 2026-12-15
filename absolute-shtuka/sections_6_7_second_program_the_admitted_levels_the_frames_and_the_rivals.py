"""Checks Propositions 6.3, 6.4, 6.5 and 7.4 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs. The letters are unit quaternions with coefficients in the
real sextic field F = Q(c), c = 2 cos(pi/14), held exactly as six Fraction coordinates modulo the minimal polynomial of c;
sigma_b (b = 10, lifted to zeta_28 -> zeta_28^17 so that i is fixed) acts on F by c -> D_17(c), with D_j the Dickson
polynomials; the 24 frames are the signed permutation matrices of determinant one, in integer arithmetic.
- G1 (Proposition 7.4): of the 2304 words at (7, 10), the 48 written by pairs are exactly the 48 with a rational trace and
  exactly the 48 whose trace sigma_b leaves unchanged; all have tr V = -5/8. G1x: sigma_b restricted to F generates
  Gal(F/Q), so for a real trace the two conditions are one.
- G2 (Proposition 6.4): at each of the eight admitted pairs the frames whose letters' axes are a function of their
  remainders' pairs, three distinct, are exactly the eight third turns; the four other classes fail.
- G3 (Proposition 6.3): phi(N)/2 = 3 exactly at N = 7, 9, 14, 18 (to 20,000); the eight admitted pairs.
- G4 (Proposition 6.5): each clause has a rival that fails it alone.
- P1: phi(N) = 6 forces N in {7, 9, 14, 18}, since p - 1 divides 6 for every prime p dividing N.

The step V of the paper is written U in the output. Exit status 0 when every check holds. Runtime about 10 seconds.
"""
import itertools, math, sys, time
from fractions import Fraction as Fr
import sympy as sp

T0 = time.time()
OUT = []
def claim(tag, text, ok):
    OUT.append(bool(ok)); print(f"{'HOLDS' if ok else 'FAILS'}  [{tag}] {text}")

# ------------------------------------------------------------------ the field F = Q(c), c = 2cos(pi/14)
x = sp.symbols('x')
MP = sp.Poly(sp.minimal_polynomial(2 * sp.cos(sp.pi / 14), x), x)
assert MP.degree() == 6 and MP.LC() == 1
MPc = [Fr(int(v)) for v in MP.all_coeffs()[::-1]]          # constant term first; monic of degree 6
DEG = 6
def fred(p):
    p = list(p)
    for d in range(len(p) - 1, DEG - 1, -1):
        cc = p[d]
        if cc:
            p[d] = Fr(0)
            for j in range(DEG):
                p[d - DEG + j] -= cc * MPc[j]
    p = (p + [Fr(0)] * DEG)[:DEG]
    return tuple(p)
def fmul(a, b):
    p = [Fr(0)] * (2 * DEG - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                if v: p[i + j] += u * v
    return fred(p)
def fadd(a, b): return tuple(u + v for u, v in zip(a, b))
def fneg(a): return tuple(-u for u in a)
def fsc(k, a): return tuple(k * u for u in a)
ZERO = tuple([Fr(0)] * DEG); ONE = tuple([Fr(1)] + [Fr(0)] * (DEG - 1)); C = tuple([Fr(0), Fr(1)] + [Fr(0)] * (DEG - 2))
D = [fsc(2, ONE), C]                                          # Dickson: D_j(c) = 2cos(j pi/14)
for j in range(2, 60): D.append(fadd(fmul(C, D[-1]), fneg(D[-2])))
def twocos(j): return D[abs(j)]                               # 2cos(j pi / 14), exact
# check numerically that the representation is the intended one
cnum = 2 * math.cos(math.pi / 14)
evalf = lambda a: sum(float(u) * cnum ** k for k, u in enumerate(a))
assert all(abs(evalf(twocos(j)) - 2 * math.cos(j * math.pi / 14)) < 1e-9 for j in range(0, 40))
def fsub_poly(a, img):                                        # apply the automorphism c -> img
    out, pw = ZERO, ONE
    for u in a:
        if u: out = fadd(out, fsc(u, pw))
        pw = fmul(pw, img)
    return out
SIG = twocos(17)                                              # sigma_17: c -> 2cos(17 pi/14)
assert abs(evalf(SIG) - 2 * math.cos(17 * math.pi / 14)) < 1e-9

# ------------------------------------------------------------------ quaternions over F: (a, b, c, d) = a + b e_x + c e_y + d e_z
def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    m = fmul
    return (fadd(fadd(m(a1, a2), fneg(m(b1, b2))), fadd(fneg(m(c1, c2)), fneg(m(d1, d2)))),
            fadd(fadd(m(a1, b2), m(b1, a2)), fadd(m(c1, d2), fneg(m(d1, c2)))),
            fadd(fadd(m(a1, c2), fneg(m(b1, d2))), fadd(m(c1, a2), m(d1, b2))),
            fadd(fadd(m(a1, d2), m(b1, c2)), fadd(fneg(m(c1, b2)), m(d1, a2))))
def letter(m, axis, s):
    """exp(i s pi m/7 sigma_axis), with i sigma_a -> -e_a (an algebra isomorphism SU(2) -> unit quaternions; traces kept)."""
    co = fsc(Fr(1, 2), twocos(2 * m))                         # cos(pi m/7) = cos(2m pi/14)
    si = fsc(Fr(1, 2), twocos(7 - 2 * m))                     # sin(pi m/7) = cos((7 - 2m) pi/14)
    v = [ZERO, ZERO, ZERO]; v['xyz'.index(axis)] = fsc(-s, si)
    return (co, v[0], v[1], v[2])
assert abs(evalf(letter(1, 'x', 1)[1]) + math.sin(math.pi / 7)) < 1e-12

# ------------------------------------------------------------------ G1 at (7, 10)
ms = (1, 3, 2, -1, -3, -2)                                    # the division of 1 by 7 in base ten, exact negatives
pair = lambda r: abs(r)                                       # the complement pair of a remainder, as 1, 2, 3
halves = [(p, s) for p in itertools.permutations('xyz') for s in itertools.product((1, -1), repeat=3)]
def half(mh, axes, sns):
    q = None
    for m, a, s in zip(mh, axes, sns):
        L = letter(m, a, s); q = L if q is None else qmul(q, L)
    return q
H1 = {h: half(ms[:3], *h) for h in halves}; H2 = {h: half(ms[3:], *h) for h in halves}
written, rational, fixed, values = set(), set(), set(), {}
for h1 in halves:
    for h2 in halves:
        U = qmul(H1[h1], H2[h2]); t = fsc(2, U[0])            # tr U = 2 Re U
        key = (h1, h2)
        ax = dict(); sn = dict(); ok = True
        for m, a, s in zip(ms, h1[0] + h2[0], h1[1] + h2[1]):
            pr = pair(m)
            if ax.setdefault(pr, a) != a or sn.setdefault(pr, s) != s: ok = False
        if ok: written.add(key)
        if all(u == 0 for u in t[1:]): rational.add(key); values[key] = t[0]
        if fsub_poly(t, SIG) == t: fixed.add(key)
wvals = {values.get(k, 'irrational') for k in written}
print(f"   G1: assignments {len(halves) ** 2}; written by pairs {len(written)}; rational {len(rational)}; "
      f"fixed by sigma_b {len(fixed)}; tr U on the written {wvals}")
claim("G1", "of the 2304 literal assignments at (7, 10) the 48 written by pairs are exactly the 48 with a rational trace and "
      "exactly the 48 whose trace sigma_b leaves unchanged; all have tr U = -5/8",
      len(halves) ** 2 == 2304 and len(written) == 48 and written == rational == fixed and wvals == {Fr(-5, 8)})
# G1x: the order of sigma_17 on F
orbit, img = [C], C
for _ in range(10):
    img = fsub_poly(img, SIG)
    if img == C: break
    orbit.append(img)
print(f"   G1x: sigma_17 moves c through {len(orbit)} distinct conjugates before returning")
claim("G1x", "sigma_b restricted to F = Q(zeta_28)^+ has order 6 = [F:Q], so on real traces 'rational' and 'unchanged by "
      "sigma_b' are one condition by Galois theory", len(orbit) == 6)

# ------------------------------------------------------------------ G2: the 24 frames as signed permutation matrices
def matmul(A, B): return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))
def det3(A):
    return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))
FRAMES = []
for perm in itertools.permutations(range(3)):
    for sg in itertools.product((1, -1), repeat=3):
        A = tuple(tuple(sg[i] if j == perm[i] else 0 for j in range(3)) for i in range(3))
        if det3(A) == 1: FRAMES.append(A)
assert len(FRAMES) == 24
I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
def order(A):
    P, k = A, 1
    while P != I3: P = matmul(P, A); k += 1
    return k
def apply(A, v): return tuple(sum(A[i][j] * v[j] for j in range(3)) for i in range(3))
def unsigned(v): return tuple(abs(u) for u in v)
def classify(A):
    o = order(A); ez = (0, 0, 1)
    if o == 3: return 'third'
    if o == 1: return 'commuting'
    if unsigned(apply(A, ez)) == (0, 0, 1) and (o == 4 or A[2][2] == 1): return 'commuting'   # quarter or half turn about z
    # axis of a half turn: a fixed vector (A v = v) other than 0
    if o == 2:
        fixedv = [v for v in itertools.product((-1, 0, 1), repeat=3) if any(v) and apply(A, v) == v][0]
        if fixedv[2] == 0: return 'half_perp'
        if fixedv[0] == 0 and fixedv[1] == 0: return 'commuting'
        return 'half_45'
    if o == 4: return 'quarter_perp'                            # quarter turns about x or y
    raise ValueError(A)
cls = {A: classify(A) for A in FRAMES}
census = {k: sum(1 for v in cls.values() if v == k) for k in sorted(set(cls.values()))}
print(f"   G2: classes of the 24 frames {census}")
def momenta(N, b, a=1):
    r = [a * pow(b, k, N) % N for k in range(3)]
    assert all(a * pow(b, k + 3, N) % N == (-v) % N for k, v in enumerate(r))
    return r + [-v for v in r]
def by_pairs(A, N, b):
    ez, P, seen = (0, 0, 1), A, {}
    for m in momenta(N, b):
        ax = unsigned(apply(P, ez)); pr = min(m % N, (-m) % N)
        if seen.setdefault(pr, ax) != ax: return False
        P = matmul(P, A)
    return len(seen) == 3 and len(set(seen.values())) == 3
ADM = [(7, 3), (7, 5), (9, 2), (9, 5), (14, 3), (14, 5), (18, 5), (18, 11)]
passing = {(N, b): sorted(cls[A] for A in FRAMES if by_pairs(A, N, b)) for N, b in ADM}
print(f"   G2: frames writing by pairs at each admitted pair: {set(tuple(v) for v in passing.values())}")
claim("G2", "at each of the eight admitted (N, b) exactly the eight third turns write their letters by pairs; the four other "
      "classes have four frames each",
      all(v == ['third'] * 8 for v in passing.values())
      and census == {'commuting': 4, 'half_45': 4, 'half_perp': 4, 'quarter_perp': 4, 'third': 8})

# ------------------------------------------------------------------ G3 and G4
LIM = 20000
def phi(n):
    r, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0: m //= p
            r -= r // p
        p += 1
    if m > 1: r -= r // m
    return r
def ordmod(b, n):
    if math.gcd(b, n) != 1: return 0
    k, y = 1, b % n
    while y != 1: y = y * b % n; k += 1
    return k
lev = [n for n in range(3, LIM + 1) if phi(n) == 6]
adm = sorted({(n, b % n) for n in range(3, 201) for b in range(2, 201)
              if math.gcd(b, n) == 1 and phi(n) == 6 and ordmod(b, n) == phi(n)})
claim("G3", f"phi(N)/2 = 3 exactly at N = {lev} (to {LIM}); with clause (i) the admitted (N, b mod N) are {adm}",
      lev == [7, 9, 14, 18] and adm == ADM)
ci = lambda n, b: ordmod(b, n) == phi(n)                       # clause (i): the full period
cii = lambda n: phi(n) == 6                                    # clause (ii) at the level: three pairs
r_i = (ci(7, 2), cii(7), ordmod(2, 7))
r_ii = {(n, b): (ci(n, b), cii(n), phi(n) // 2) for n, b in ((5, 2), (11, 2), (13, 2))}
frames_fail_710 = sorted(cls[A] for A in FRAMES if not by_pairs(A, 7, 3))
both = {(n, b): (ci(n, b), cii(n), phi(n) // 2) for n, b in ((13, 10), (21, 5), (77, 10), (91, 10), (143, 10), (1001, 10))}
print(f"   G4: (7, 2): (i, ii, order) {r_i}; fail (ii) alone {r_ii}; frames failing (ii) at (7, 10) "
      f"{ {k: frames_fail_710.count(k) for k in sorted(set(frames_fail_710))} }; fail both {both}")
claim("G4", "(7, 2) fails (i) only; (5, 2), (11, 2), (13, 2) fail (ii) only with 2, 5, 6 pairs; at (7, 10) the quarter turns "
      "about perpendicular axes and the half turns at 45 degrees fail (ii) and pass (i); the six rivals fail both",
      r_i == (False, True, 3) and all(v[0] and not v[1] for v in r_ii.values()) and [v[2] for v in r_ii.values()] == [2, 5, 6]
      and frames_fail_710.count('quarter_perp') == 4 and frames_fail_710.count('half_45') == 4
      and 'third' not in frames_fail_710 and ci(7, 10)
      and all(not v[0] and not v[1] for v in both.values()) and [v[2] for v in both.values()] == [6, 6, 30, 36, 60, 360])

# ------------------------------------------------------------------ an additional probe: the levels "follow" from (ii)
claim("P1", "clause (ii) at the level is phi(N)/2 = 3, so 'the four admitted levels follow' restates (ii)'s count: phi(N) = 6 "
      "forces N in {7, 9, 14, 18} by p - 1 | 6 for every prime p | N", lev == [7, 9, 14, 18])
print(f"\n{sum(OUT)} of {len(OUT)} claims hold, {time.time() - T0:.1f} s")
sys.exit(0 if all(OUT) else 1)
