"""The identities of the text, checked exactly as identities of polynomials.

Places 1..6 are the indices 0..5.  A sign datum is a bit mask b (bit k = 1 for delta_(k+1) = -1).
sgn(J) = (-1)^(E(J) + |J and b|), E(J) = number of hexagon edges inside J.  In a Laurent polynomial the set J
carries the monomial prod_k u_k^(s_k) with s_k = -1 for k in J and +1 otherwise (c(J) of Lemma 13.4.26).

(A) the sum of the signs: M0(b) = sum_J sgn(J) is 16 s(b) for tail I, 0 otherwise, s(b) = (-1)^(b2 b3 + b2 b5 + b4 b5).
(B) the sixteen-term form: 4 F = sum over N with tail(b xor N) = I of s(b xor N) prod_(k in N) (u_k - 1/u_k)
    prod_(k not in N) (u_k + 1/u_k), for all 64 sign data.
(C) the square: F^2 = 64 prod(delta) + sum over the 18 independent sets K of 2^|K| delta_K
    prod_(k not in K) (u_k^2 + (-1)^(n_K(k)) u_k^-2), n_K(k) = number of neighbours of k in K, for all 64 sign data.
(D) the passage to signed momenta: for classes t and signs eps with delta_k = eps_(k-1) eps_(k+1) gamma_k, where
    gamma is the standard sign datum of the tail, F(t, delta) = +-F(eps t, gamma) as Laurent polynomials in one z.
(E) the moment polynomials M_n^G(beta) = sum_J sgn_gamma(J) (sum_k s_k beta_k)^n, n <= 6, for the four tails,
    against the closed forms of the text; those that vanish identically are listed.
"""
import itertools, random
EDGE = [(k, (k + 1) % 6) for k in range(6)]
POP = [bin(x).count("1") for x in range(64)]
EPAR = [sum(1 for a, c in EDGE if (J >> a) & 1 and (J >> c) & 1) & 1 for J in range(64)]
def sgn(b, J): return -1 if (EPAR[J] + POP[J & b]) & 1 else 1
def tail(b): return (POP[b & 0b010101] & 1, POP[b & 0b101010] & 1)      # (odd places, even places)
NAME = {(0, 0): "I", (1, 0): "Ga", (0, 1): "Gb", (1, 1): "Gc"}
def padd(P, Q, c=1):
    R = dict(P)
    for m, v in Q.items():
        R[m] = R.get(m, 0) + c * v
        if R[m] == 0: del R[m]
    return R
def pmul(P, Q):
    R = {}
    for m1, v1 in P.items():
        for m2, v2 in Q.items():
            m = tuple(x + y for x, y in zip(m1, m2)); R[m] = R.get(m, 0) + v1 * v2
    return {m: v for m, v in R.items() if v}
def mono(k, e): return tuple(e if i == k else 0 for i in range(6))
ONE = {(0,) * 6: 1}
def F_poly(b):
    return {tuple(-1 if (J >> k) & 1 else 1 for k in range(6)): sgn(b, J) for J in range(64)}

# (A)
M0 = [sum(sgn(b, J) for J in range(64)) for b in range(64)]
def s_closed(b):
    x = [(b >> k) & 1 for k in range(6)]          # x[0] = b1, ..., x[5] = b6
    return -1 if (x[1] * x[2] + x[1] * x[4] + x[3] * x[4]) & 1 else 1
okA = all(M0[b] == (16 * s_closed(b) if tail(b) == (0, 0) else 0) for b in range(64))
print("(A) M0(b) = 16 s(b) on tail I and 0 on the other tails, s(b) = (-1)^(b2b3+b2b5+b4b5):", okA,
      "; s = +1 on", sum(1 for b in range(64) if M0[b] == 16), "and -1 on", sum(1 for b in range(64) if M0[b] == -16))

# (B)
okB = True
for b in range(64):
    R = {}
    for N in range(64):
        if tail(b ^ N) != (0, 0): continue
        term = {(0,) * 6: s_closed(b ^ N)}
        for k in range(6):
            fac = {mono(k, 1): 1, mono(k, -1): (-1 if (N >> k) & 1 else 1)}
            term = pmul(term, fac)
        R = padd(R, term)
    L = {m: 4 * v for m, v in F_poly(b).items()}
    okB &= (L == R)
print("(B) the sixteen-term form, as an identity in u_1..u_6, for all 64 sign data:", okB)

# (C)
INDEP = [K for K in range(64) if EPAR[K] == 0 and not any((K >> a) & 1 and (K >> c) & 1 for a, c in EDGE)]
okC = True
for b in range(64):
    Fp = F_poly(b); L = pmul(Fp, Fp)
    R = {(0,) * 6: 64 * (-1) ** POP[b]}
    for K in INDEP:
        term = {(0,) * 6: 2 ** POP[K] * (-1) ** POP[K & b]}
        for k in range(6):
            if (K >> k) & 1: continue
            n = ((K >> ((k - 1) % 6)) & 1) + ((K >> ((k + 1) % 6)) & 1)
            term = pmul(term, {mono(k, 2): 1, mono(k, -2): (-1) ** n})
        R = padd(R, term)
    okC &= (L == R)
print("(C) the square formula, as an identity in u_1..u_6, for all 64 sign data:", okC,
      "; independent sets:", len(INDEP), "by size", [sum(1 for K in INDEP if POP[K] == j) for j in range(4)])

# (D)
GAMMA = {"I": 0, "Ga": 1, "Gb": 32, "Gc": 33}
def F_one(cl, b):
    P = {}
    for J in range(64):
        e = sum(-cl[k] if (J >> k) & 1 else cl[k] for k in range(6)); P[e] = P.get(e, 0) + sgn(b, J)
    return {e: v for e, v in P.items() if v}
rng = random.Random(3127); okD = True; ntest = 0
for _ in range(40):
    t = [rng.randint(1, 30) for _ in range(6)]
    for b in range(64):
        d = [-1 if (b >> k) & 1 else 1 for k in range(6)]
        eps = [1, 1, d[1], d[2], d[1] * d[3], d[2] * d[4]]          # eps_1 = eps_2 = 1
        g = [-1 if (GAMMA[NAME[tail(b)]] >> k) & 1 else 1 for k in range(6)]
        assert all(d[k] == eps[(k - 1) % 6] * eps[(k + 1) % 6] * g[k] for k in range(6))
        A1 = F_one(t, b); A2 = F_one([eps[k] * t[k] for k in range(6)], GAMMA[NAME[tail(b)]])
        okD &= (A1 == A2 or A1 == {e: -v for e, v in A2.items()}); ntest += 1
print("(D) F(t, delta) = +-F(eps t, gamma) for %d pairs of random classes and all sign data:" % ntest, okD)

# (E)
MOM = {(G, n): {} for G in GAMMA for n in range(7)}
for J in range(64):
    form = {mono(k, 1): (-1 if (J >> k) & 1 else 1) for k in range(6)}
    P = ONE
    for n in range(7):
        for G in GAMMA: MOM[(G, n)] = padd(MOM[(G, n)], P, sgn(GAMMA[G], J))
        if n < 6: P = pmul(P, form)
B = [{mono(k, 1): 1} for k in range(6)]                              # B[0] = beta_1, ...
def lin(*idx_sign):
    R = {}
    for k, c in idx_sign: R = padd(R, B[k - 1], c)
    return R
def scal(P, c): return {m: c * v for m, v in P.items()}
def prod(*Ps):
    R = ONE
    for P in Ps: R = pmul(R, P)
    return R
def power(P, n): return prod(*([P] * n))
Po = lin((1, 1), (3, 1), (5, 1)); Pe = lin((2, 1), (4, 1), (6, 1))
area = padd(padd(prod(B[0], Pe), prod(B[2], lin((4, 1), (6, 1), (2, -1)))), prod(B[4], lin((6, 1), (2, -1), (4, -1))))
J3 = padd(prod(B[1], B[2], lin((4, 1), (6, 1))), prod(B[4], B[5], lin((2, 1), (4, 1))))
I4 = {}
for q in [(1, 2, 3, 4), (1, 2, 3, 6), (1, 2, 5, 6), (1, 4, 5, 6), (2, 3, 4, 5), (3, 4, 5, 6)]:
    I4 = padd(I4, prod(*[B[i - 1] for i in q]))
CLOSED = {("I", 0): scal(ONE, 16), ("Ga", 1): scal(Po, 16), ("Gb", 1): scal(Pe, 16),
          ("I", 2): scal(padd(power(Po, 2), power(Pe, 2)), 16), ("Gc", 2): scal(area, 32),
          ("Ga", 3): scal(padd(padd(power(Po, 3), scal(prod(Po, Pe, Pe), 3)), scal(J3, -12)), 16),
          ("I", 4): scal(padd(padd(padd(power(Po, 4), scal(prod(Po, Po, Pe, Pe), 6)), power(Pe, 4)), scal(I4, -48)), 16)}
for G in ("I", "Ga", "Gb", "Gc"):
    print("(E) tail %-2s: M_n vanishes identically for n in %s" % (G, [n for n in range(7) if not MOM[(G, n)]]))
for key in sorted(CLOSED, key=lambda x: (x[1], x[0])):
    print("(E) closed form of M_%d for tail %-2s holds:" % (key[1], key[0]), MOM[key] == CLOSED[key],
          "" if MOM[key] == CLOSED[key] else "; with the opposite sign: %s" % (MOM[key] == scal(CLOSED[key], -1)))
def show(P):
    return " ".join("%+d*%s" % (v, "".join("b%d" % (i + 1) + ("^%d" % e if e > 1 else "") for i, e in enumerate(m) if e))
                    for m, v in sorted(P.items(), reverse=True))
print("(E) M_3 for tail Gb, divided by 16:", show({m: v // 16 for m, v in MOM[("Gb", 3)].items()}))
print("(E) all coefficients of M_n^G divisible by 16 for n <= 6:", all(v % 16 == 0 for P in MOM.values() for v in P.values()))
print("ALL CHECKS:", "PASS" if (okA and okB and okC and okD and all(MOM[k] == CLOSED[k] for k in CLOSED)) else "FAIL")
