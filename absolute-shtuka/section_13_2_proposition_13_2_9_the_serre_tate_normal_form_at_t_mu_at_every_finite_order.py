#!/usr/bin/env python3
"""The Serre-Tate normal form at t^mu in equal characteristic, at every finite order (24 December 2026).

The program decides which isomorphism of formal neighbourhoods follows, and whether it is the one compatible with the
local model diagram (Proposition 13.2.9). Builds on
section_13_2_proposition_13_2_4_the_walks_cell_the_jet_tangent_spaces_and_the_finite_order_comparison.py (H3: the
first-order deformations at t^mu are the lower unipotent directions modulo t^4, the tangent space of the local model
is the upper unipotent directions modulo t^4).

Setting: A = F_2[eps]/(eps^n), n = 2..8; K = GL_2(A[[t]]); b0 = t^mu = diag(t^2, t^-2); sigma raises eps to eps^2
and fixes t; phi(h) = b0 sigma(h) b0^-1; H1 = {h in K : lower-left entry in t^4 A[[t]]}; n^-(z) = [[1, 0], [z, 1]].

Pinned, all exact:
- I1 for random k in GL_2(A[t]) with k = 1 mod eps, the iteration k = h n^-(z), k -> n^-(z) phi(h) stops after at
  most ceil(log2 n) + 1 steps at some n^-(z) with z in eps A[t] of t-degree < 4, and with g the product of the h,
  g^-1 (k b0) sigma(g) = n^-(z) b0 exactly; every phi(h) met is integral.
- I2 the normal form is an invariant: for random h in H1 with h = 1 mod eps, the normal form of h^-1 n^-(z) phi(h)
  is z again.
- I3 b0^-1 n^-(z) b0 is integral, so n^-(z) fixes y = b0 L0: the section through the normal form sends every
  deformation to the one point y of the local model; the lattices n^+(x) y for x in eps A[t] of t-degree < 4 are
  pairwise distinct.

READING, open (may or may not be physics in terms of our current understanding): none in this program.
"""
import math
import random
import time

T_START = time.time()
random.seed(20261224)
FAILS = []
NCHECK = [0]


def claim(tag, ok, detail=""):
    NCHECK[0] += 1
    print(("HOLD  " if ok else "FAIL  ") + tag + (("  [" + detail + "]") if detail else ""))
    if not ok:
        FAILS.append(tag)


Z0 = frozenset()
ONE = [[frozenset({(0, 0)}), Z0], [Z0, frozenset({(0, 0)})]]


def A_mul(x, y, n):
    out = set()
    for (i1, e1) in x:
        for (i2, e2) in y:
            if i1 + i2 < n:
                out ^= {(i1 + i2, e1 + e2)}
    return frozenset(out)


def AM(A, B, n):
    return [[A_mul(A[r][0], B[0][c], n) ^ A_mul(A[r][1], B[1][c], n) for c in range(2)] for r in range(2)]


def AS(A, n):
    return [[frozenset((2 * i, e) for (i, e) in x if 2 * i < n) for x in row] for row in A]


def A_add(A, B):
    return [[A[r][c] ^ B[r][c] for c in range(2)] for r in range(2)]


def inv_unip(k, n):
    N = A_add(k, ONE)
    out, P = ONE, ONE
    for _ in range(n):
        P = AM(P, N, n)
        out = A_add(out, P)
    return out


def s_inv_unip(d, n):                                  # inverse of a scalar d = 1 mod eps
    N = d ^ frozenset({(0, 0)})
    out, P = frozenset({(0, 0)}), frozenset({(0, 0)})
    for _ in range(n):
        P = A_mul(P, N, n)
        out = out ^ P
    return out


B0 = [[frozenset({(0, 2)}), Z0], [Z0, frozenset({(0, -2)})]]
B0I = [[frozenset({(0, -2)}), Z0], [Z0, frozenset({(0, 2)})]]


def phi(h, n):
    return AM(AM(B0, AS(h, n), n), B0I, n)


def nminus(z):
    return [[frozenset({(0, 0)}), Z0], [z, frozenset({(0, 0)})]]


def nplus(x):
    return [[frozenset({(0, 0)}), x], [Z0, frozenset({(0, 0)})]]


def integral(M):
    return all(e >= 0 for row in M for x in row for (i, e) in x)


def refactor(k, n):
    """k = h n^-(z) with h in H1 and z of t-degree < 4 (over F_2, n^-(z)^-1 = n^-(z))."""
    cz = A_mul(k[1][0], s_inv_unip(k[1][1], n), n)
    z = frozenset((i, e) for (i, e) in cz if e < 4)
    h = AM(k, nminus(z), n)
    return h, z


def normal_form(k, n):
    g, steps = ONE, 0
    ok_int = True
    while True:
        h, z = refactor(k, n)
        if not all(e >= 4 for (i, e) in h[1][0]):
            raise RuntimeError("refactoring left H1")
        if h == ONE:
            return z, g, steps, ok_int
        ph = phi(h, n)
        ok_int &= integral(ph)
        k = AM(nminus(z), ph, n)
        g = AM(g, h, n)
        steps += 1
        if steps > 40:
            raise RuntimeError("no termination")


def rand_poly(n, emin=0, emax=6, density=0.3):
    return frozenset((i, e) for i in range(1, n) for e in range(emin, emax + 1) if random.random() < density)


def rand_k(n):
    return [[frozenset({(0, 0)}) ^ rand_poly(n), rand_poly(n)], [rand_poly(n), frozenset({(0, 0)}) ^ rand_poly(n)]]


def rand_h1(n):
    return [[frozenset({(0, 0)}) ^ rand_poly(n), rand_poly(n)], [rand_poly(n, 4, 9), frozenset({(0, 0)}) ^ rand_poly(n)]]


print("Proposition 13.2.9: the Serre-Tate normal form at t^mu in equal characteristic, at every finite order")
ok1 = ok_int_all = ok_steps = True
ok2 = ok3 = True
maxsteps = {}
TRIALS = 60
for n in range(2, 9):
    bound = math.ceil(math.log2(n)) + 1
    for _ in range(TRIALS):
        k = rand_k(n)
        z, g, steps, oki = normal_form(k, n)
        maxsteps[n] = max(maxsteps.get(n, 0), steps)
        ok_steps &= steps <= bound
        ok_int_all &= oki
        lhs = AM(AM(inv_unip(g, n), AM(k, B0, n), n), AS(g, n), n)
        ok1 &= lhs == AM(nminus(z), B0, n) and all(i >= 1 and 0 <= e < 4 for (i, e) in z)
        h = rand_h1(n)
        k2 = AM(AM(inv_unip(h, n), nminus(z), n), phi(h, n), n)
        ok2 &= integral(phi(h, n)) and normal_form(k2, n)[0] == z
        ok3 &= integral(AM(AM(B0I, nminus(z), n), B0, n))
claim("I1 every random k = 1 mod eps is sigma-conjugate to n^-(z) t^mu with z of t-degree < 4, exactly", ok1,
      f"{TRIALS} trials for each n = 2..8")
claim("I1 the iteration stops within ceil(log2 n) + 1 steps, and every phi(h) met is integral",
      ok_steps and ok_int_all, "largest step counts " + str(maxsteps))
claim("I2 the normal form is invariant under sigma-conjugation by H1", ok2)
claim("I3 n^-(z) fixes y = t^mu L0 (b0^-1 n^-(z) b0 integral): the normal-form section is constant at y", ok3)
n = 3
xs = [frozenset((1, e) for e in range(4) if (m >> e) & 1) for m in range(16)]
ok4 = True
for a in range(16):
    for b in range(a + 1, 16):
        d = AM(AM(B0I, nplus(xs[a] ^ xs[b]), n), B0, n)   # n^+(x) y = n^+(x') y iff b0^-1 n^+(x - x') b0 integral
        ok4 &= not integral(d)
claim("I3 the sixteen lattices n^+(x) y, x in eps F_2[t] of t-degree < 4 (n = 3), are pairwise distinct", ok4)
print()
print(f"checks: {NCHECK[0]}; checks failing: {len(FAILS)}; time {time.time() - T_START:.1f} s")
print("ALL HOLD" if not FAILS else "FAILING: " + "; ".join(FAILS))
