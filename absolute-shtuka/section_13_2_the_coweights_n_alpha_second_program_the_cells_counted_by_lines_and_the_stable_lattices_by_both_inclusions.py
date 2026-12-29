"""28 December 2026. Independent recomputation of the finite statements.

Run: python3 -B <this file>. Exact arithmetic (integers, fractions). No input, no files written.

Method, chosen to differ from the first program (which lists Hermite forms and applies generators of GL_2):
Part 1. A lattice of exact position k*alpha with the determinant of Lam0 is g diag(pi^-k, pi^k) Lam0, and
  L = pi^k Lam is a sublattice of Lam0 with Lam0/L cyclic of length 2k; such L correspond to the free lines
  of R^2, R = O/pi^(2k). The lines are listed here as canonical pairs (1, t) or (t', 1), t' in the maximal
  ideal, with inverses taken from a brute-force table. Predicted (13.2.126(ii)): q^(2k-1)(q+1).
Part 2. The matrix 1 + pi^(2N-1) E12 acting on the free lines of (O/pi^(2N))^2 (the open cell). Predicted (13.2.127(v)): it moves exactly q^(2N) of them.
Part 3. Stability, tested by BOTH inclusions of the bound: pi^N b_a sigma(Lam) in Lam and pi^N Lam in
  b_a sigma(Lam), with b_a = diag(pi^a, pi^-a) and sigma the Witt Frobenius (omega -> omega^2, i fixed) on
  O = W(F_q)[i], q = 2 (O = Z_2[i]) or q = 4 (O = Z_2[omega][i]). Lattices in the box pi^B Lam0 <= Lam <= Lam0.
  Predicted (13.2.128(iv), 13.2.137(i)): the counts printed in the output of the first program; and the second inclusion
  never excludes a lattice that the first admits (det b_a = 1).
"""
from fractions import Fraction as Fr
from itertools import product

# ---- the field Q(omega, i) in the basis 1, w, i, w i, with w^2 = -1 - w, i^2 = -1 ----
def mul(a, b):
    # (a0 + a1 w)(b0 + b1 w) with w^2 = -1 - w
    def m2(x0, x1, y0, y1):
        return (x0 * y0 - x1 * y1, x0 * y1 + x1 * y0 - x1 * y1)
    A0, A1, B0, B1 = (a[0], a[1]), (a[2], a[3]), (b[0], b[1]), (b[2], b[3])
    r0 = m2(*A0, *B0); r1 = m2(*A1, *B1); s0 = m2(*A0, *B1); s1 = m2(*A1, *B0)
    return (r0[0] - r1[0], r0[1] - r1[1], s0[0] + s1[0], s0[1] + s1[1])
def add(a, b): return tuple(x + y for x, y in zip(a, b))
def sub(a, b): return tuple(x - y for x, y in zip(a, b))
ZERO, ONE = (0, 0, 0, 0), (1, 0, 0, 0)
W = (0, 1, 0, 0); I = (0, 0, 1, 0)
PI = (1, 0, 1, 0)
PIINV = (Fr(1, 2), 0, Fr(-1, 2), 0)
def sig(a):  # w -> w^2 = -1 - w, i fixed
    return (a[0] - a[1], -a[1], a[2] - a[3], -a[3])
def pw(a, n):
    r = ONE
    if n >= 0:
        for _ in range(n): r = mul(r, a)
        return r
    raise ValueError
def pipow(n):
    return pw(PI, n) if n >= 0 else pw(PIINV, -n)
def vpi(a):
    """pi-adic valuation of a nonzero element of Q(w, i); 2 = -i pi^2."""
    if a == ZERO: return 10 ** 9
    a = tuple(Fr(x) for x in a)
    e = 0
    while not all(x.denominator == 1 for x in a):
        a = tuple(2 * x for x in a); e -= 1
    a = tuple(int(x) for x in a)
    while all(x % 2 == 0 for x in a):
        a = tuple(x // 2 for x in a); e += 1
    red = ((a[0] + a[2]) % 2, (a[1] + a[3]) % 2)  # O/pi = F_4 : i -> 1
    return 2 * e + (1 if red == (0, 0) else 0)

def in_hermite(v, x, y, beta):
    """v in span_O((pi^x, 0), (beta, pi^y))?"""
    v1, v2 = v
    if v2 != ZERO and vpi(v2) < y: return False
    c = mul(v2, pipow(-y))
    r = sub(v1, mul(c, beta))
    return r == ZERO or vpi(r) >= x

def teich(q):
    return [ZERO, ONE] if q == 2 else [ZERO, ONE, W, sub(sub(ZERO, ONE), W)]

def box_forms(q, B):
    T = teich(q)
    for x in range(B + 1):
        for y in range(B + 1):
            lo = max(0, x + y - B)
            for digs in product(T, repeat=x - lo):
                beta = ZERO
                for j, c in enumerate(digs):
                    beta = add(beta, mul(c, pipow(lo + j)))
                yield x, y, beta

def stable_counts(q, B, N):
    s = (lambda a: a) if q == 2 else sig  # over F_2 the Frobenius of Z_2[i] is the identity
    tot = 0; one = [0] * (N + 1); both = [0] * (N + 1); split = 0
    for x, y, beta in box_forms(q, B):
        tot += 1
        if beta == ZERO: split += 1
        sb = s(beta)
        for a in range(N + 1):
            # first inclusion: F = diag(pi^(N+a), pi^(N-a)) sigma
            g1 = (pipow(N + a + x), ZERO); g2 = (mul(pipow(N + a), sb), pipow(N - a + y))
            f = in_hermite(g1, x, y, beta) and in_hermite(g2, x, y, beta)
            # second inclusion: pi^N Lam in b_a sigma(Lam)  <=>  pi^N b_a^-1 Lam in sigma(Lam)
            h1 = (pipow(N - a + x), ZERO); h2 = (mul(pipow(N - a), beta), pipow(N + a + y))
            g = in_hermite(h1, x, y, sb) and in_hermite(h2, x, y, sb)
            if f: one[a] += 1
            if f and g: both[a] += 1
    return tot, split, one, both

# ---- Parts 1 and 2 in R = O/pi^(2k) = O/2^k, elements as 4-tuples of integers modulo 2^k ----
def ring(q, k):
    M = 2 ** k
    if q == 2: els = [(a, 0, c, 0) for a in range(M) for c in range(M)]
    else: els = [(a, b, c, d) for a in range(M) for b in range(M) for c in range(M) for d in range(M)]
    red = lambda t: tuple(int(z) % M for z in t)
    isunit = lambda t: ((t[0] + t[2]) % 2, (t[1] + t[3]) % 2) != (0, 0)
    return els, red, isunit

def lines(q, k):
    els, red, isunit = ring(q, k)
    units = [e for e in els if isunit(e)]
    inv = {}
    for u in units:
        for v in units:
            if red(mul(u, v)) == (1, 0, 0, 0): inv[u] = v; break
    def canon(w1, w2):
        if isunit(w1): return ((1, 0, 0, 0), red(mul(w2, inv[w1])))
        return (red(mul(w1, inv[w2])), (1, 0, 0, 0))
    L = set()
    for w1 in els:
        for w2 in els:
            if isunit(w1) or isunit(w2): L.add(canon(w1, w2))
    return L, red, canon, len(els), len(units)

def main():
    ok = True
    print("Part 1: free lines of (O/pi^(2k))^2 = lattices of exact position k alpha")
    for q, kmax in ((2, 4), (4, 2)):
        for k in range(1, kmax + 1):
            L, red, canon, nR, nU = lines(q, k)
            pred = q ** (2 * k - 1) * (q + 1)
            ok &= (len(L) == pred)
            print(f"  q = {q}, k = {k}: |R| = {nR}, units {nU}, lines {len(L)}, predicted q^(2k-1)(q+1) = {pred}")
    print("Part 1, totals 1 + sum_k: q = 2:", [1 + sum(2 ** (2 * k - 1) * 3 for k in range(1, N + 1)) for N in (3, 4)],
          " q = 4:", [1 + sum(4 ** (2 * k - 1) * 5 for k in range(1, N + 1)) for N in (3, 4)])
    print("Part 2: lines of (O/pi^(2N))^2 moved by 1 + pi^(2N-1) E12")
    for q, N in ((2, 1), (2, 2), (2, 3), (2, 4), (4, 1), (4, 2)):
        L, red, canon, nR, nU = lines(q, N)
        p = red(pw(PI, 2 * N - 1))
        moved = sum(1 for (w1, w2) in L if canon(red(add(w1, mul(p, w2))), w2) != (w1, w2))
        ok &= (moved == q ** (2 * N))
        print(f"  q = {q}, N = {N}: {len(L)} lines in the open cell, {moved} moved, predicted q^(2N) = {q ** (2 * N)}")
    print("Part 3: lattices in the box pi^B Lam0 <= Lam <= Lam0 bounded by N alpha relative to b_a sigma")
    expected = {(2, 10, 3): [6119, 383, 221, 121], (2, 10, 4): [6119, 639, 383, 221, 121],
            (4, 7, 3): [5555, 643, 211, 64]}
    for (q, B, N), want in expected.items():
        tot, split, one, both = stable_counts(q, B, N)
        ok &= (one == want) and (both == one)
        print(f"  q = {q}, B = {B}, N = {N}: {tot} lattices, {split} split; stable for a = 0..N: one inclusion {one},"
              f" both inclusions {both}; predicted {want}")
    print("ALL CHECKS PASS" if ok else "SOME CHECK FAILED")

if __name__ == "__main__":
    main()
