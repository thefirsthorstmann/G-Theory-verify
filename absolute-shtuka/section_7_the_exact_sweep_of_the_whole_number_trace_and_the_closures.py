"""Checks Theorem 7.5 and Remark 7.6 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

For a word with complement halves whose first half has the momenta m1, m2, m3, and a third-turn frame, Theorem 7.1 gives
8 tr V = F = 4(t1 + t2 + t3) - t1 t2 t3, with tj = 2 cos(2 pi mj/N) = zeta^mj + zeta^-mj and zeta = exp(2 pi i/N). F
depends only on the three pairs {mj, -mj}, and kappa = F^2. A unit u acts on the words by multiplying the momenta, and
F(u.T) = sigma_u(F(T)), where sigma_u is the automorphism zeta -> zeta^u; so F, or kappa, is rational on a whole orbit
or on none of it, and every orbit has a representative whose first pair is {1, -1}.

Method, exact throughout:
- For each level N the program takes a prime l = 1 (mod N) below 2^31 and an element g of order exactly N modulo l.
  The map zeta -> g is a ring homomorphism from Z[zeta_N] onto a subring of F_l. If F is rational, then sigma_u(F) = F
  and the two have the same image modulo l. For every representative and every generator u of the units modulo N the
  program compares the images of F and sigma_u(F) (of kappa and sigma_u(kappa) for Remark 7.6). A difference modulo
  l proves that F (or kappa) is not rational.
- Every representative whose images agree for every generator is then decided in Z[x]: F, with its exponents taken
  modulo N, is reduced modulo the cyclotomic polynomial Phi_N (and F^2 likewise), and it is rational exactly when the
  remainder is a constant.
No decision rests on floating point.

Checked:
- T75 (Theorem 7.5): at every level 3 <= N <= 2000, and at N = 2520, over every triple of three distinct pairs of units
  up to the action of the units (C(P - 1, 2) representatives when the units form P pairs; 41,041 at 2520), F is
  rational exactly at N = 7, 9, 14 and 18, on the triples (1, 2, 3), (1, 2, 4), (1, 3, 5) and (1, 5, 7), where
  F = -5, 1, 5 and -1.
- R76 (Remark 7.6): at every level 3 <= N <= 2000, over every word with complement halves (three pairs, repeats
  allowed) up to the action of the units, kappa is rational exactly at the eleven levels 3, 4, 6, 7, 8, 9, 12, 14, 18,
  28 and 36: F = -11, 0 and 11 at 3, 4 and 6, whose units form one pair; at 8 and 12, whose units form two pairs, F is
  irrational and kappa is 72 and 200 at 8, 147 and 243 at 12; at 28 and 36 the closing words lie on three distinct
  pairs, with F irrational and kappa = 175 and 3.
- S4 (Remark 7.6): at every level N <= 2000 divisible by 4, u = 1 + N/2 is a unit and u m = m + N/2 (mod N) for every
  unit m. Since zeta^(N/2) = -1, sigma_u(t_m) = -t_m and sigma_u(F) = -F, so a rational F there is 0.

The closing words found at every closing level are printed. An optional argument M replaces the upper level 2000 by M,
and the checks then state the same expectations for the levels from 3 to M; the progress lines list the levels at
which kappa, and 8 tr V on three distinct pairs, have been found rational so far. Exit status 0 when every check
holds. Runtime about one minute with the default.
"""
import sys
import time
from math import gcd

import numpy as np
import sympy as sp

T0 = time.time()
X = sp.symbols('x')
OUT = []


def claim(tag, text, ok, info=""):
    OUT.append(bool(ok))
    print(f"[{'HOLDS' if ok else 'FAILS'}] {tag}: {text}" + (f"\n      {info}" if info else ""), flush=True)


def prime_and_root(N):
    """a prime l = 1 (mod N), 2^30 <= l < 2^31, and g of order exactly N modulo l"""
    k = (1 << 30) // N + 1
    while not sp.isprime(k * N + 1):
        k += 1
    l = k * N + 1
    assert l < (1 << 31)
    ps = sp.primefactors(N)
    h = 2
    while True:
        g = pow(h, (l - 1) // N, l)
        if all(pow(g, N // p, l) != 1 for p in ps):
            return l, g
        h += 1


def generators(N):
    """a set of units generating the units modulo N"""
    H, gens = {1}, []
    for u in range(2, N):
        if gcd(u, N) != 1 or u in H:
            continue
        gens.append(u)
        frontier = list(H)
        while frontier:
            nxt = []
            for h in frontier:
                for v in gens:
                    w = h * v % N
                    if w not in H:
                        H.add(w)
                        nxt.append(w)
            frontier = nxt
    return gens


PHI = {}


def exact(N, ms, square):
    """F (or F^2) for the first-half momenta ms, reduced modulo Phi_N in Z[x]; returns the rational value or None"""
    c = {}
    for m in ms:
        for e in (m, -m):
            c[e % N] = c.get(e % N, 0) + 4
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                e = (s1 * ms[0] + s2 * ms[1] + s3 * ms[2]) % N
                c[e] = c.get(e, 0) - 1
    if square:
        c2 = {}
        for i, v in c.items():
            for j, w in c.items():
                c2[(i + j) % N] = c2.get((i + j) % N, 0) + v * w
        c = c2
    coeffs = [0] * N
    for e, v in c.items():
        coeffs[e] += v
    if N not in PHI:
        PHI[N] = sp.Poly(sp.cyclotomic_poly(N, X), X)
    r = sp.Poly(list(reversed(coeffs)), X).rem(PHI[N])
    if r.is_zero:
        return sp.Integer(0)
    return r.LC() if r.degree() == 0 else None


def sweep(N, multisets=True):
    """screen every representative (1, x, y) modulo l, then decide the survivors exactly"""
    l, g = prime_and_root(N)
    G = [1] * N
    for m in range(1, N):
        G[m] = G[m - 1] * g % l
    T = np.array([(G[m] + G[(N - m) % N]) % l for m in range(N)], dtype=np.int64)
    pairs = [m for m in range(1, N // 2 + 1) if gcd(m, N) == 1]
    P = len(pairs)
    pr = np.array(pairs, dtype=np.int64)

    def F_of(u):
        t = T[(u * pr) % N]
        t1 = int(T[u % N])
        A, B = t[:, None], t[None, :]
        s = (t1 + A + B) % l
        p = ((t1 * A) % l) * B % l
        return (4 * s - p) % l

    F0 = F_of(1)
    K0 = F0 * F0 % l
    same_F = np.ones((P, P), dtype=bool)
    same_K = np.ones((P, P), dtype=bool)
    for u in generators(N):
        Fu = F_of(u)
        same_F &= Fu == F0
        same_K &= (Fu * Fu % l) == K0
    upper = np.triu(np.ones((P, P), dtype=bool))
    distinct = np.triu(np.ones((P, P), dtype=bool), 1)
    distinct[0, :] = False
    n_tri = int(distinct.sum())
    n_multi = int(upper.sum())
    whole, closing, false_pass = [], [], 0
    cand = np.argwhere((same_K & upper) if multisets else (same_F & distinct))
    for i, j in cand:
        ms = (1, pairs[i], pairs[j])
        f = exact(N, ms, False)
        if f is not None:
            if i > 0 and j > i:
                whole.append((ms, int(f)))
            closing.append((ms, int(f) ** 2, int(f)))
            continue
        if not multisets:
            false_pass += 1
            continue
        k = exact(N, ms, True)
        if k is None:
            false_pass += 1
        else:
            closing.append((ms, int(k), None))
    return dict(P=P, n_tri=n_tri, n_multi=n_multi, whole=whole, closing=closing, false_pass=false_pass, l=l)


# ------------------------------------------------------------------ the sweep, every level from 3 to NMAX (2000 by default)
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
res = {}
for N in range(3, NMAX + 1):
    res[N] = sweep(N)
    if N % 250 == 0 or N == NMAX:
        print(f"   levels to {N} done, {time.time() - T0:.0f} s; kappa rational at "
              f"{sorted(M for M, r in res.items() if r['closing'])}; 8 tr V rational on three distinct pairs at "
              f"{sorted(M for M, r in res.items() if r['whole'])}", flush=True)
n_tri = sum(r["n_tri"] for r in res.values())
n_multi = sum(r["n_multi"] for r in res.values())
fp = sum(r["false_pass"] for r in res.values())
print(f"   representatives: {n_tri:,} triples of three distinct pairs, {n_multi:,} words with repeats allowed; "
      f"{fp} passed the modular comparison and were then found irrational in Z[x]")

whole = {N: r["whole"] for N, r in res.items() if r["whole"]}
claim("T75", f"for 3 <= N <= {NMAX}, F is rational on three distinct pairs exactly at 7, 9, 14, 18, on (1, 2, 3), (1, 2, 4), "
      "(1, 3, 5), (1, 5, 7), with F = -5, 1, 5, -1",
      whole == {7: [((1, 2, 3), -5)], 9: [((1, 2, 4), 1)], 14: [((1, 3, 5), 5)], 18: [((1, 5, 7), -1)]}, str(whole))

r2520 = sweep(2520, multisets=False)
claim("T75 at 2520", f"{r2520['n_tri']:,} triples of three distinct pairs up to the action of the units (41,041 as "
      f"stated), none with F rational", r2520["n_tri"] == 41041 and not r2520["whole"],
      f"P = {r2520['P']} pairs; {r2520['false_pass']} passed the modular comparison and were found irrational in Z[x]")

closing = {N: sorted(r["closing"], key=lambda c: (c[0], c[1])) for N, r in res.items() if r["closing"]}
for N, c in closing.items():
    print(f"   closing at {N}: " + "; ".join(f"{ms} kappa {k}" + (f", F = {f}" if f is not None else ", F irrational")
                                         for ms, k, f in c))
lv = sorted(closing)
claim("R76 levels", f"for 3 <= N <= {NMAX} the words with complement halves close (kappa rational) at exactly eleven levels: "
      "3, 4, 6, 7, 8, 9, 12, 14, 18, 28, 36", lv == [3, 4, 6, 7, 8, 9, 12, 14, 18, 28, 36], str(lv))
one_pair = {N: [(ms, f) for ms, k, f in closing.get(N, [])] for N in (3, 4, 6)}
claim("R76 one pair", "at 3, 4 and 6 the units form one pair and F = -11, 0, 11",
      all(res[N]["P"] == 1 for N in (3, 4, 6))
      and one_pair == {3: [((1, 1, 1), -11)], 4: [((1, 1, 1), 0)], 6: [((1, 1, 1), 11)]}, str(one_pair))
two_pairs = {N: sorted({k for ms, k, f in closing.get(N, [])}) for N in (8, 12)}
claim("R76 two pairs", "at 8 and 12 the units form two pairs, every closing word has F irrational, and kappa is 72 and "
      "200 at 8, 147 and 243 at 12",
      all(res[N]["P"] == 2 for N in (8, 12)) and two_pairs == {8: [72, 200], 12: [147, 243]}
      and all(f is None for N in (8, 12) for ms, k, f in closing[N]), str(two_pairs))
three = {N: sorted({k for ms, k, f in closing.get(N, [])}) for N in (28, 36)}
claim("R76 28 and 36", "at 28 and 36 (six pairs each) every closing word lies on three distinct pairs, F is irrational, "
      "and kappa = 175 and 3",
      all(res[N]["P"] == 6 for N in (28, 36)) and three == {28: [175], 36: [3]}
      and all(f is None and len(set(ms)) == 3 for N in (28, 36) for ms, k, f in closing[N]), str(three))

# ------------------------------------------------------------------ the sign change at levels divisible by 4
ok4 = True
for N in range(4, NMAX + 1, 4):
    u = 1 + N // 2
    ok4 &= gcd(u, N) == 1 and all(u * m % N == (m + N // 2) % N for m in range(1, N) if gcd(m, N) == 1)
rational_at_4 = {N: [f for ms, k, f in closing.get(N, []) if f is not None] for N in range(4, NMAX + 1, 4) if N in closing}
claim("S4", f"at every level N <= {NMAX} divisible by 4, u = 1 + N/2 is a unit with u m = m + N/2 for every unit m, so "
      "sigma_u(F) = -F; the only rational F found at such a level is 0, at 4",
      ok4 and rational_at_4 == {4: [0], 8: [], 12: [], 28: [], 36: []}, str(rational_at_4))

print(f"\n{sum(OUT)} of {len(OUT)} hold; runtime {time.time() - T0:.1f} s")
sys.exit(0 if all(OUT) else 1)
