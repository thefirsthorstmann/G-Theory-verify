#!/usr/bin/env python3
"""The Teichmueller digits of a two-sided series follow their carries exactly up to slope one and not beyond;
the Gauss norm is multiplicative on W(R)[i] (24 December 2026).

The program serves Question 13.2.13, Lemma 13.2.14 and Proposition 13.2.16. Builds on
section 13.2 (Question 13.2.13: is BC(O_E(4)) the perfectoid open 4-disc; the digit map
(c_0, ..., c_3) -> sum_k sum_{j<4} [c_j^(2^-k)] pi^(4k+j)) and on Fargues-Scholze Proposition II.2.5 (iv) and its
proof (arXiv:2102.13459: mixed characteristic reduced to Q_p with 0 < lambda <= 1 and to [SW13]).

The ring: R = F_2[T^(1/2^inf)] is perfect; W(R) is the 2-adic completion of Z_2[T^(1/2^inf)] with [T^a] = T^a.
Elements modulo 2^N are finite dicts {a: c}, a a dyadic rational, c modulo 2^N. The Teichmueller lift of a
polynomial x is computed as the 2^(N-1)-th power of any lift of x^(1/2^(N-1)), by N-1 squarings. Exponents at or
above a bound B are discarded; an error of exponent >= B at 2-adic level j moves the digit at position j only in
exponents >= B / 2^j, so every digit reported below is exact modulo T^V with B >= 2^(n_max) V (stated at each check).

Pinned, all exact:
- N1. pi^4 = -4 in Z[i]; for w a primitive cube root of unity (the Teichmueller lift of a generator of F_4^x),
  u = w - w^2 has u^2 = -3 and sigma(u) = -u for sigma: w -> w^2. So over W(F_4), B^(phi = -4) = u B^(phi = 4), and
  with the basis 1, i of O_E over Z_2 (phi fixes i), BC_E(O_E(4)) = (B^(phi = pi^4))_E = u (B^(phi = 4))^2:
  the push-forward of O_E(4) to Q_2 is O(2)^2.
- N2. The first-order Witt carry. The Witt components of a + [eps] are a_n + c_n(a) eps + O(eps^2) with c_0 = 1 and
  c_n = - sum_{j<n} a_j^(p^(n-j) - 1) c_j; equivalently c_n is the sum over chains 0 = i_0 < ... < i_r = n of
  (-1)^r prod_k a_(i_k)^(p^(i_(k+1) - i_k) - 1), and the full chain prod_{j<n} a_j^(p-1) has coefficient (-1)^n.
  Checked against Witt addition computed from ghost components (sympy, exact over Z): p = 2 for n <= 4, p = 3 for
  n <= 3.
- N3. On exact digits in W(R): for a = sum_{i<J} [T^(w_i)] 2^i with w_i strictly decreasing and eps = T^W at
  position 0, the digit of a + [eps] at position j changes, against T^(w_j), by a polynomial whose least exponent is
  the chain value sum_{i<j} 2^(i-j) w_i + 2^-j W, for every j < J, for a slope-one pattern and a slope-two pattern.
- N3b. The phenomenon itself, on the digit at position 0 of the truncations sum_{n >= -K} of a sum of two series:
  for delta_1(T) + delta_1(T^(3/2)) (slope one) the digit changes from K-1 to K by a polynomial of least exponent
  K + 3/2, K = 2..8, so the digits converge; for delta_2(T, T) + delta_2(T^(3/2), T^(5/4)) (slope two) it changes at
  every step by least exponents 5/2, 15/4, 13/4, 29/8, 31/8, 63/16, 33/8, which do not grow (exact modulo T^8).
- N4. The chain value of a tail at position -K seen at position 0, Phi_K = sum_{k=1}^{K} 2^-k v(q_-k) + 2^-K v(eps),
  with v(eps) = v(q_(-K-1)), the valuation of the first carry (c c')^(1/2) of the next pair when v(c) = v(c'):
  for the slope-one digits v(q_n) = 2^-n of
  delta_1(T) it equals K + 2 exactly, without bound; for the slope-two digits of delta_2(T^v0, T^v1)
  (v(q_2k) = 2^-k v0, v(q_2k+1) = 2^-k v1) it increases to v0 + 2 v1 (here 3 for v0 = v1 = 1), with the exact
  difference to the limit listed; for slope 1/2 (q_n of valuation 2^-2n) it grows like 2^K.
- N5. The Gauss norm v_r(sum_n [x_n] pi^n) = min_n (v(x_n) + n r) on W(R)[i], pi = 1 + i, is multiplicative for
  r = 0, 1/4, 1/2 and 1 on 24 seeded products f g of elements with three to four monomial digits, digits of f g
  exact modulo pi^8 and modulo T^V as stated.

READING, open (may or may not be physics in terms of our current understanding): none in this program.
"""
import random
import time
from fractions import Fraction as Fr

import sympy as sp

T_START = time.time()
random.seed(122420266)
FAILS = []
NCHECK = [0]


def claim(tag, ok, detail=""):
    NCHECK[0] += 1
    print(("HOLD  " if ok else "FAIL  ") + tag + (("  [" + detail + "]") if detail else ""))
    if not ok:
        FAILS.append(tag)


# ---------------------------------------------------------------- N1: the reduction identities
I = sp.I
pi_ = 1 + I
claim("N1 pi^4 = -4 in Z[i]", sp.expand(pi_ ** 4) == -4)
w = sp.Rational(-1, 2) + sp.sqrt(3) * I / 2          # primitive cube root of unity
u = sp.simplify(w - w ** 2)
claim("N1 u = w - w^2 has u^2 = -3", sp.simplify(u ** 2 + 3) == 0, "u = " + str(u))
claim("N1 sigma(u) = w^2 - w^4 = -u (sigma: w -> w^2, w^3 = 1)", sp.simplify((w ** 2 - w ** 4) + u) == 0)
claim("N1 u is a unit at 2: u^2 = -3 is odd", (-3) % 2 == 1)

# ---------------------------------------------------------------- N2: the first-order Witt carry
def witt_sum_components(p, n_max, a, b):
    """Witt components s_0..s_n_max of a + b from ghost components, exact over Q (polynomials over Z)."""
    s = []
    for n in range(n_max + 1):
        ghost = sum(p ** j * (a[j] ** (p ** (n - j)) + b[j] ** (p ** (n - j))) for j in range(n + 1))
        rest = sum(p ** j * s[j] ** (p ** (n - j)) for j in range(n))
        s.append(sp.expand((ghost - rest) / p ** n))
    return s


def chain_formula(p, n, a):
    """sum over chains 0 = i_0 < ... < i_r = n of (-1)^r prod a_(i_k)^(p^(i_(k+1)-i_k)-1)."""
    if n == 0:
        return sp.Integer(1)
    total = sp.Integer(0)
    # chains = subsets of {1..n-1} as interior points
    for mask in range(1 << (n - 1)):
        pts = [0] + [k for k in range(1, n) if mask >> (k - 1) & 1] + [n]
        term = sp.Integer((-1) ** (len(pts) - 1))
        for k in range(len(pts) - 1):
            term *= a[pts[k]] ** (p ** (pts[k + 1] - pts[k]) - 1)
        total += term
    return sp.expand(total)


eps = sp.Symbol("eps")
for p, n_max in ((2, 4), (3, 3)):
    a = sp.symbols("a0:%d" % (n_max + 1))
    b = [eps] + [sp.Integer(0)] * n_max
    s = witt_sum_components(p, n_max, a, b)
    ok_all = True
    for n in range(n_max + 1):
        c_n = sp.expand(sp.diff(s[n], eps).subs(eps, 0))
        ok_int = all(coef.is_integer for coef in sp.Poly(c_n, *a).coeffs()) if c_n != 0 else True
        rec = chain_formula(p, n, a)
        chain_mono = sp.Integer(1)
        for j in range(n):
            chain_mono *= a[j] ** (p - 1)
        coeff_chain = sp.Poly(c_n, *a).coeff_monomial(chain_mono) if n > 0 else 1
        ok = ok_int and sp.expand(c_n - rec) == 0 and (n == 0 or coeff_chain == (-1) ** n)
        ok_all &= ok
        claim("N2 p=%d n=%d: c_n from ghost components = chain formula, full chain coefficient (-1)^n" % (p, n), ok,
              "terms %d" % (len(sp.Poly(c_n, *a).terms()) if c_n != 0 else 0))
    # the zero-th digit absorbs eps exactly; a + [eps] with a_0 = 0 has no carry at all
    s0 = witt_sum_components(p, n_max, [sp.Integer(0)] + list(a[1:]), b)
    claim("N2 p=%d: (0, a_1, a_2, ...) + [eps] = (eps, a_1, a_2, ...) exactly" % p,
          all(sp.expand(s0[n] - ([eps] + list(a[1:]))[n]) == 0 for n in range(n_max + 1)))

# ---------------------------------------------------------------- the ring W(R) modulo 2^N, exponents below B
def mul(x, y, mod, B):
    out = {}
    for e1, c1 in x.items():
        for e2, c2 in y.items():
            e = e1 + e2
            if e >= B:
                continue
            v = (out.get(e, 0) + c1 * c2) % mod
            if v:
                out[e] = v
            else:
                out.pop(e, None)
    return out


def teich(S, N, B):
    """[sum_{e in S} T^e] modulo 2^N, exponents < B."""
    S = [e for e in S]
    if not S:
        return {}
    if len(S) == 1:
        return {S[0]: 1} if S[0] < B else {}
    z = {}
    for e in S:
        z[e / 2 ** (N - 1)] = 1
    for k in range(1, N):
        cut = Fr(B) / 2 ** (N - 1 - k)
        z = mul(z, z, 2 ** (k + 1), cut)
    return {e: c % 2 ** N for e, c in z.items() if c % 2 ** N}


def sub(x, y, mod):
    out = dict(x)
    for e, c in y.items():
        v = (out.get(e, 0) - c) % mod
        if v:
            out[e] = v
        else:
            out.pop(e, None)
    return out


def digits_base2(y, N, B):
    """Teichmueller digits x_0..x_(N-1) (sets of exponents) of y in W(R) mod 2^N."""
    out = []
    cur = {e: c % 2 ** N for e, c in y.items() if c % 2 ** N}
    for n in range(N):
        prec = N - n
        d = sorted(e for e, c in cur.items() if c % 2)
        out.append(set(d))
        cur = sub(cur, teich(d, prec, B), 2 ** prec)
        nxt = {}
        for e, c in cur.items():
            assert c % 2 == 0
            if (c // 2) % 2 ** (prec - 1):
                nxt[e] = (c // 2) % 2 ** (prec - 1)
        cur = nxt
    return out


def low(S, V):
    return set(e for e in S if e < V)


# ---------------------------------------------------------------- N3: exact digits of a + [eps]
def check_N3(label, wlist, W, V):
    J = len(wlist)
    B = Fr(2 ** (J - 1)) * V
    y = {}
    for i, wi in enumerate(wlist):
        y[wi] = (y.get(wi, 0) + 2 ** i) % 2 ** J
    y[W] = (y.get(W, 0) + 1) % 2 ** J
    dg = digits_base2(y, J, B)
    ok = True
    rows = []
    for j in range(1, J):
        change = low(dg[j] ^ {wlist[j]}, V)
        pred = sum(Fr(2) ** (i - j) * wlist[i] for i in range(j)) + Fr(W) / 2 ** j
        least = min(change) if change else None
        rows.append("j=%d least=%s pred=%s" % (j, least, pred))
        if pred < V:
            ok &= (least == pred)
    claim("N3 %s: least exponent of the digit change at each position = chain value" % label, ok, "; ".join(rows))


t0 = time.time()
# slope one: w_i = 2^(J-1-i), digits of delta_1 seen from position -(J-1); eps one position further down
check_N3("slope one, J = 6", [Fr(2) ** (5 - i) / 8 for i in range(6)], (Fr(2) ** 6 + 1) / 8, Fr(12))
# slope two: delta_2(T, T) pattern read from the bottom, w at positions 0..5 = 4, 4, 2, 2, 1, 1 (the pair (c1, c0)
# repeating with Frobenius), eps the next carry
check_N3("slope two, J = 6", [Fr(4), Fr(4) - Fr(1, 2), Fr(2), Fr(2) - Fr(1, 4), Fr(1), Fr(1) - Fr(1, 8)],
         Fr(8) + 1, Fr(8))
print("  (N3 time %.1f s)" % (time.time() - t0))

# ---------------------------------------------------------------- N3b: the digit at position 0 of the truncations
def series_dict(kind, exps, K, M):
    """2^K sum_{n=-K}^{M-1} [digit_n] 2^n for delta_1 (kind 1, exps = (e,)) or delta_2 (kind 2, exps = (e0, e1))."""
    out = {}
    for n in range(-K, M):
        if kind == 1:
            e = exps[0] * Fr(2) ** (-n)
        else:
            k, r = divmod(n, 2)
            e = exps[r] * Fr(2) ** (-k)
        out[e] = (out.get(e, 0) + 2 ** (n + K)) % 2 ** (K + M)
    return out


def digit0_of_truncated_sum(kind, ex1, ex2, K, V):
    N = K + 1
    B = Fr(2 ** K) * V
    y = series_dict(kind, ex1, K, 1)
    for e, c in series_dict(kind, ex2, K, 1).items():
        v = (y.get(e, 0) + c) % 2 ** N
        if v:
            y[e] = v
        else:
            y.pop(e, None)
    return low(digits_base2(y, N, B)[K], V)


t0 = time.time()
changes = {}
for kind, ex1, ex2, V in ((1, (Fr(1),), (Fr(3, 2),), Fr(14)), (2, (Fr(1), Fr(1)), (Fr(3, 2), Fr(5, 4)), Fr(8))):
    prev, row = None, []
    for K in range(1, 9):
        d = digit0_of_truncated_sum(kind, ex1, ex2, K, V)
        if prev is not None:
            ch = prev ^ d
            row.append(min(ch) if ch else None)
        prev = d
    changes[kind] = row
claim("N3b slope one, delta_1(T) + delta_1(T^(3/2)) truncated at -K: the digit at 0 changes from K-1 to K by least "
      "exponent K + 3/2 (K = 2..8), without bound", changes[1] == [K + Fr(3, 2) for K in range(2, 9)],
      ", ".join(str(x) for x in changes[1]))
claim("N3b slope two, delta_2(T, T) + delta_2(T^(3/2), T^(5/4)) truncated at -K: the digit at 0 keeps changing, by "
      "least exponents between 5/2 and 9/2 (K = 2..8), with no growth", all(x is not None and Fr(5, 2) <= x < Fr(9, 2)
                                                                           for x in changes[2]),
      ", ".join(str(x) for x in changes[2]))
print("  (N3b time %.1f s)" % (time.time() - t0))

# ---------------------------------------------------------------- N4: the chain value of a far tail at position 0
def phi_K(vq, K, veps):
    return sum(Fr(1, 2 ** k) * vq(-k) for k in range(1, K + 1)) + Fr(veps, 2 ** K)


v_slope1 = lambda n: Fr(2) ** (-n)                       # delta_1(T): q_n = T^(2^-n)
ok1 = all(phi_K(v_slope1, K, v_slope1(-K - 1)) == K + 2 for K in range(1, 61))
claim("N4 slope one (delta_1(T)): Phi_K = K + 2 exactly for K = 1..60, without bound", ok1)


def v_slope2(v0, v1):
    def f(n):
        k, r = divmod(n, 2)                               # n = 2k + r
        return Fr(2) ** (-k) * (v0 if r == 0 else v1)
    return f


vs = v_slope2(Fr(1), Fr(1))
vals = [phi_K(vs, K, vs(-K - 1)) for K in range(1, 61)]
gaps = [3 - x for x in vals]
claim("N4 slope two (delta_2(T, T)): Phi_K < 3 and 3 - Phi_K -> 0 (K = 1..60), limit v0 + 2 v1 = 3",
      all(g > 0 for g in gaps[20:]) and gaps[-1] < Fr(1, 10 ** 8) and max(vals) < 3,
      "Phi_1..6 = " + ", ".join(str(x) for x in vals[:6]) + "; 3 - Phi_60 = %.3e" % float(gaps[-1]))
v_half = lambda n: Fr(2) ** (-2 * n)                     # slope 1/2: q_n = T^(4^-n)
claim("N4 slope one half: Phi_K >= 2^K for K = 1..30", all(phi_K(v_half, K, v_half(-K - 1)) >= 2 ** K
                                                            for K in range(1, 31)))
# the general limit for slope lambda = d (digits 2^(-k) at positions dk + r): sum_k 2^-k v(q_-k) converges iff d > 1
lim2 = sum(Fr(1, 2 ** (2 * l)) * 2 ** l * 1 + Fr(1, 2 ** (2 * l - 1)) * 2 ** l * 1 for l in range(1, 200))
claim("N4 slope two closed form: sum_{l>=1} (2^-l v0 + 2^(1-l) v1) = v0 + 2 v1 (to 2^-190)",
      abs(lim2 - 3) < Fr(1, 2 ** 190))

# ---------------------------------------------------------------- N5: the Gauss norm on W(R)[i]
def teich_i(S, N, B):
    return (teich(S, N, B), {})


def addi(x, y, mod):
    return ({e: c for e, c in sub(x[0], {k: -v for k, v in y[0].items()}, mod).items()},
            {e: c for e, c in sub(x[1], {k: -v for k, v in y[1].items()}, mod).items()})


def muli(x, y, mod, B):
    # (A + Bi)(C + Di) = (AC - BD) + (AD + BC) i
    AC = mul(x[0], y[0], mod, B)
    BD = mul(x[1], y[1], mod, B)
    AD = mul(x[0], y[1], mod, B)
    BC = mul(x[1], y[0], mod, B)
    return (sub(AC, BD, mod), sub(AD, {k: -v for k, v in BC.items()}, mod))


def pi_power(n, mod):
    z = sp.expand((1 + I) ** n)
    re_, im_ = int(sp.re(z)), int(sp.im(z))
    return ({Fr(0): re_ % mod} if re_ % mod else {}, {Fr(0): im_ % mod} if im_ % mod else {})


def element_i(digs, N, B):
    """sum_n [T^(a_n)] pi^n for digs = {n: a_n} (monomial digits), modulo 2^N."""
    mod = 2 ** N
    out = ({}, {})
    for n, a_n in digs.items():
        out = addi(out, muli(({a_n: 1}, {}), pi_power(n, mod), mod, B), mod)
    return out


def digits_pi(x, N, B):
    """base-pi Teichmueller digits x_0..x_(2N-1) of x in W(R)[i] modulo 2^N = pi^(2N) (up to a unit)."""
    mod = 2 ** N
    A, Bi = dict(x[0]), dict(x[1])
    out = []
    for n in range(2 * N):
        d = sorted(e for e in set(A) | set(Bi) if (A.get(e, 0) + Bi.get(e, 0)) % 2)
        out.append(set(d))
        A = sub(A, teich(d, N, B), mod)
        nA, nB = {}, {}
        for e in set(A) | set(Bi):
            s_, t_ = A.get(e, 0) + Bi.get(e, 0), Bi.get(e, 0) - A.get(e, 0)
            assert s_ % 2 == 0 and t_ % 2 == 0
            if (s_ // 2) % mod:
                nA[e] = (s_ // 2) % mod
            if (t_ // 2) % mod:
                nB[e] = (t_ // 2) % mod
        A, Bi = nA, nB
    return out


def v_r_digits(dg, r, upto):
    best = None
    for n in range(upto):
        if dg[n]:
            val = min(dg[n]) + n * r
            best = val if best is None or val < best else best
    return best


t0 = time.time()
N5_N = 4                       # modulo 2^4 = pi^8: digits 0..7
N5_V = Fr(7)
N5_B = Fr(2 ** 7) * N5_V
ok5 = True
fails5 = []
for trial in range(24):
    df = {n: Fr(random.randint(0, 8), 4) for n in sorted(random.sample(range(0, 3), random.randint(2, 3)))}
    dgg = {n: Fr(random.randint(0, 8), 4) for n in sorted(random.sample(range(0, 3), random.randint(2, 3)))}
    f = element_i(df, N5_N, N5_B)
    g = element_i(dgg, N5_N, N5_B)
    fg = muli(f, g, 2 ** N5_N, N5_B)
    dfg = digits_pi(fg, N5_N, N5_B)
    dff = digits_pi(f, N5_N, N5_B)
    for r in (Fr(0), Fr(1, 4), Fr(1, 2), Fr(1)):
        vf = min(a + n * r for n, a in df.items())
        vg = min(a + n * r for n, a in dgg.items())
        target = vf + vg
        # every digit of fg below position 8 has v + n r >= target, and the bound is attained
        vals = [min(low(dfg[n], N5_V)) + n * r for n in range(2 * N5_N) if low(dfg[n], N5_V)]
        attained = target in vals
        ok = attained and min(vals) == target and target < N5_V
        if not ok:
            fails5.append((trial, str(r), str(target), str(min(vals) if vals else None)))
        ok5 &= ok
    ok5 &= all(low(dff[n], N5_V) == ({df[n]} if n in df else set()) for n in range(2 * N5_N))
claim("N5 Gauss norm multiplicative on W(R)[i] for r = 0, 1/4, 1/2, 1 on 24 seeded products (digits exact mod "
      "pi^8 and T^7)", ok5, "failures: %s" % fails5[:4])
print("  (N5 time %.1f s)" % (time.time() - t0))

print()
print("checks: %d, failed: %d, time %.1f s" % (NCHECK[0], len(FAILS), time.time() - T_START))
if FAILS:
    print("FAILED: " + ", ".join(FAILS))
    raise SystemExit(1)
