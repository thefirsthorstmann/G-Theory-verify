"""26 December 2026. Two small exact checks.

Builds on nothing but the integers.  It supports Drinfeld's lemma with one leg (Section 13.1) and Proposition 13.1.75(ii) at
the prime 3.

Pinned, all exact:
- Part 1, the shifted tower.  Let H_0 <- H_1 <- H_2 <- ... be a tower of abelian groups with transition maps
  r_n: H_(n+1) -> H_n, and let t_n: H_n -> H_(n+1) be homomorphisms.  On the product of the H_n put
  (1 - r)(x)_n = x_n - r_n x_(n+1) and T(x)_n = r_n t_n x_n.
  (a) If t_n r_n = r_(n+1) t_(n+1) for all n, then T carries the image of 1 - r into itself:
      T((1 - r) x) = (1 - r) y with y_n = r_n t_n x_n.  So T acts on the cokernel of 1 - r, the first derived limit.
  (b) For every g there are d and e with T(d) - d - g = (1 - r)(e): take d_0 = 0, d_n = t_(n-1) d_(n-1) - g_n,
      e_0 = -d_0 - g_0, e_n = -t_(n-1) d_(n-1).  So T - 1 is surjective on the cokernel of 1 - r.  No relation
      between the t_n and the r_n is used in (b).
  Both are checked on towers of free Z-modules of rank 3 with random integer matrices, on a window of indices
  (the identities are index by index, so a window suffices), and (a) is seen to fail when the t_n do not commute
  with the r_n (control).
- Part 2, the prime 3 in Z[zeta_36]: Phi_36 = x^12 - x^6 + 1 is (x^2 + 1)^6 modulo 3, and x^2 + 1 has no root
  modulo 3.  So Z[zeta_36] has one prime over 3, with ramification index 6 and residue degree 2.

READING, open (may or may not be physics in terms of our current understanding): none is made here.
"""
import random
import sys

FAILS = []
NCHECK = [0]


def check(c, label):
    NCHECK[0] += 1
    print(("PASS  " if c else "FAIL  ") + label)
    sys.stdout.flush()
    if not c:
        FAILS.append(label)


K = 3


def mat(rng, lo=-4, hi=4):
    return [[rng.randint(lo, hi) for _ in range(K)] for _ in range(K)]


def mm(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(K)) for j in range(K)] for i in range(K)]


def mv(A, v):
    return [sum(A[i][k] * v[k] for k in range(K)) for i in range(K)]


def vadd(a, b):
    return [x + y for x, y in zip(a, b)]


def vsub(a, b):
    return [x - y for x, y in zip(a, b)]


def vec(rng):
    return [rng.randint(-9, 9) for _ in range(K)]


rng = random.Random(20261226)
NIDX = 12            # indices 0 .. NIDX of the tower; identities are read at 0 .. NIDX - 2
TRIALS = 200

# ---------------------------------------------------------------- Part 1 (a): T respects the image of 1 - r
ok_a, ok_ctl = True, False
for _ in range(TRIALS):
    # a compatible pair: constant tower with r_n = R and t_n = a polynomial in R, so t_n r_n = r_(n+1) t_(n+1)
    R = mat(rng)
    R2 = mm(R, R)
    c0, c1, c2 = rng.randint(-3, 3), rng.randint(-3, 3), rng.randint(-3, 3)
    Tm = [[c0 * (1 if i == j else 0) + c1 * R[i][j] + c2 * R2[i][j] for j in range(K)] for i in range(K)]
    assert mm(Tm, R) == mm(R, Tm)
    x = [vec(rng) for _ in range(NIDX + 1)]
    one_minus_r_x = [vsub(x[n], mv(R, x[n + 1])) for n in range(NIDX)]
    lhs = [mv(R, mv(Tm, one_minus_r_x[n])) for n in range(NIDX)]            # T((1 - r) x)_n
    y = [mv(R, mv(Tm, x[n])) for n in range(NIDX + 1)]
    rhs = [vsub(y[n], mv(R, y[n + 1])) for n in range(NIDX)]                # ((1 - r) y)_n
    ok_a = ok_a and lhs == rhs
    # control: a t that does not commute with r
    Tbad = mat(rng)
    if mm(Tbad, R) != mm(R, Tbad):
        lhs_bad = [mv(R, mv(Tbad, one_minus_r_x[n])) for n in range(NIDX)]
        ybad = [mv(R, mv(Tbad, x[n])) for n in range(NIDX + 1)]
        rhs_bad = [vsub(ybad[n], mv(R, ybad[n + 1])) for n in range(NIDX)]
        ok_ctl = ok_ctl or lhs_bad != rhs_bad
check(ok_a, "1(a) for t_n r_n = r_(n+1) t_(n+1): T((1 - r) x) = (1 - r)(y), y_n = r_n t_n x_n, in %d random towers" % TRIALS)
check(ok_ctl, "1(a) control: the identity fails for some t that does not commute with r")

# ---------------------------------------------------------------- Part 1 (b): T - 1 is surjective modulo the image of 1 - r
ok_b = True
for _ in range(TRIALS):
    r = [mat(rng) for _ in range(NIDX + 1)]            # arbitrary transition maps r_n: H_(n+1) -> H_n
    t = [mat(rng) for _ in range(NIDX + 1)]            # arbitrary t_n: H_n -> H_(n+1)
    g = [vec(rng) for _ in range(NIDX + 1)]
    d = [[0] * K]
    for n in range(1, NIDX + 1):
        d.append(vsub(mv(t[n - 1], d[n - 1]), g[n]))
    e = [vsub([-v for v in d[0]], g[0])]
    for n in range(1, NIDX + 1):
        e.append([-v for v in mv(t[n - 1], d[n - 1])])
    for n in range(NIDX):
        left = vsub(vsub(mv(r[n], mv(t[n], d[n])), d[n]), g[n])          # (T d - d - g)_n
        right = vsub(e[n], mv(r[n], e[n + 1]))                             # ((1 - r) e)_n
        ok_b = ok_b and left == right
check(ok_b, "1(b) T(d) - d - g = (1 - r)(e) for d_0 = 0, d_n = t_(n-1) d_(n-1) - g_n, e_0 = -d_0 - g_0, "
            "e_n = -t_(n-1) d_(n-1), in %d random towers with arbitrary r and t" % TRIALS)
# control: with a wrong recursion the identity fails
bad = False
r = [mat(rng) for _ in range(NIDX + 1)]
t = [mat(rng) for _ in range(NIDX + 1)]
g = [vec(rng) for _ in range(NIDX + 1)]
d = [[0] * K]
for n in range(1, NIDX + 1):
    d.append(vadd(mv(t[n - 1], d[n - 1]), g[n]))        # wrong sign
e = [vsub([-v for v in d[0]], g[0])]
for n in range(1, NIDX + 1):
    e.append([-v for v in mv(t[n - 1], d[n - 1])])
for n in range(NIDX):
    left = vsub(vsub(mv(r[n], mv(t[n], d[n])), d[n]), g[n])
    right = vsub(e[n], mv(r[n], e[n + 1]))
    bad = bad or left != right
check(bad, "1(b) control: the identity fails for the recursion with the opposite sign")


# ---------------------------------------------------------------- Part 2: the prime 3 in Z[zeta_36]
def pmul(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] = (c[i + j] + x * y) % p
    return c


f = [1]
for _ in range(6):
    f = pmul(f, [1, 0, 1], 3)                             # (x^2 + 1)^6 modulo 3
phi36 = [1, 0, 0, 0, 0, 0, -1 % 3, 0, 0, 0, 0, 0, 1]     # x^12 - x^6 + 1
check(f == phi36, "2.1 Phi_36 = x^12 - x^6 + 1 is (x^2 + 1)^6 modulo 3")
check(all((a * a + 1) % 3 for a in range(3)), "2.2 x^2 + 1 has no root modulo 3: one prime over 3 in Z[zeta_36], e = 6, f = 2")

print("")
print("CHECKS: %d   FAILS: %d" % (NCHECK[0], len(FAILS)))
for x in FAILS:
    print("  FAILED: " + x)
