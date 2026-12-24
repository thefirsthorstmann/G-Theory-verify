"""Checks Lemma A.4.4 (the factors of R_(n,kappa) with every root in [-16, 16]) of C. Horstmann, "The Absolute Shtuka on
Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Alternative (ii) of Theorem A.3.17 does not occur (Lemma A.4.4): if it did, with p in {17, 19}, p
dividing N once, M = N/p and t = T_M(m') = T_N(m) + pB (Lemma A.3.2(a)), t would be a root of R_(n,kappa)(t) =
Res_y(psi_n(y), (t - p y)^2 - kappa), psi_n the minimal polynomial of 2 cos(2 pi/n), with every conjugate real in [-16,
16] (Lemma A.1.2 at level M) and kappa odd (Lemma A.3.11(i)). For every n of Theorem A.3.17(ii) and every kappa from 0
to 256 there are 3,346 irreducible factors; with kappa odd, those with every root in [-16, 16] are t^2 +- 17t + 61 (n =
5 and 10, kappa = 245) and t^2 - 192 (n = 12, kappa = 243) at 17, and t^2 +- 19t + 59 (n = 5 and 10, kappa = 245) at 19.

The method. Exact arithmetic throughout (sympy). Checks: 1. psi_n is the irreducible factor of Res_z(Phi_n(z), z^2 - x z
+ 1), which is psi_n squared up to sign; the n from 3 to 18 kept are those whose psi_n has every root in [-32/p, 32/p]
(Sturm counting with sympy count_roots, exact), compared with the n of Theorem A.3.17(ii) and their polynomials; psi_19
has a root in [32/17, 2] and cos decreases on [0, pi], so no n of 19 or more qualifies. 2. For each irrational psi_n
kept and each kappa from 0 to 256, R(t) = Res_y(psi_n(y), (t - p y)^2 - kappa) has as roots every p beta +- sqrt(kappa),
beta a root of psi_n; its irreducible factors over Q are the Galois orbits, so some choice of B and of the sign of T_N
meets the bound exactly when some irreducible factor has every root in [-16, 16] (Sturm counting). With kappa odd the
survivors are kappa = 245 at 17 and at 19 (n = 5 and 10), factors t^2 + 17t + 61, t^2 - 17t + 61, t^2 + 19t + 59 and t^2
- 19t + 59, and kappa = 243 at 17 (n = 12), factor t^2 - 192, so T_M(m') = +-8 sqrt 3 and kappa_M = 192, even. With
kappa even, survivors at 17 for kappa = 180 (n = 5, 10), 72, 98, 128, 162, 200, 242 (n = 8) and 192 (n = 12), and at 19
for 128, 162, 200, 242 (n = 8), all excluded by Lemma A.3.11(i). 3. Margins: each real root of each factor is isolated
in an interval with rational endpoints of width below 10^-12 (sympy intervals, exact), and the smallest distance of a
modulus from 16 is printed as a rational interval; it lies in [0.002500840490, 0.002500840491], at p = 17, n = 7, kappa
= 27, the 0.0025 that appendix_a_4_second_program_the_irrational_values_of_b_at_17_and_19_at_60_digits.py prints.

Usage: python3 appendix_a_4_the_irrational_values_of_b_at_17_and_19_by_sturm_sequences.py. It prints OK or FAIL for each
check and a last line ALL True when all hold; the exit status is 0 in either case. Runtime between 1 and 4 minutes.
"""
import sys, time
import sympy as sp
from sympy import Rational as Q

x, y, t, z = sp.symbols("x y t z")
TABLE = {17: {3: "x + 1", 4: "x", 5: "x**2 + x - 1", 6: "x - 1", 7: "x**3 + x**2 - 2*x - 1", 8: "x**2 - 2",
              9: "x**3 - 3*x + 1", 10: "x**2 - x - 1", 12: "x**2 - 3", 14: "x**3 - x**2 - 2*x + 1",
              16: "x**4 - 4*x**2 + 2", 18: "x**3 - 3*x - 1"},
         19: {3: "x + 1", 4: "x", 5: "x**2 + x - 1", 6: "x - 1", 8: "x**2 - 2", 10: "x**2 - x - 1"}}
res = []
def check(name, ok, detail=""):
    res.append(bool(ok)); print(("OK  " if ok else "FAIL"), name, ("| " + detail) if detail else ""); sys.stdout.flush()

def psi(n):
    R = sp.Poly(sp.resultant(sp.cyclotomic_poly(n, z), z**2 - x*z + 1, z), x)
    c, fl = R.factor_list()
    assert len(fl) == 1 and fl[0][1] == 2, (n, fl)
    f = fl[0][0]
    return f if f.LC() > 0 else -f

t0 = time.time()
psis = {n: psi(n) for n in range(3, 20)}
for p in (17, 19):
    kept = [n for n in range(3, 19) if psis[n].count_roots(-Q(32, p), Q(32, p)) == psis[n].degree()]
    same_n = kept == sorted(TABLE[p])
    same_poly = all(psis[n] == sp.Poly(sp.sympify(TABLE[p][n]), x) for n in kept if n in TABLE[p])
    check(f"1 at {p}: the n from 3 to 18 with every root of psi_n in [-32/{p}, 32/{p}] are those of Theorem A.3.17(ii), with their polynomials",
          same_n and same_poly, f"kept {kept}")
check("1: psi_19 has a root in [32/17, 2], so no n of 19 or more qualifies", psis[19].count_roots(Q(32, 17), 2) >= 1)

survivors = []; best = {"odd": None, "all": None}; ncomp = 0
def note_margin(key, lo, hi, where):
    if best[key] is None or lo < best[key][0]: best[key] = (lo, hi, where)
for p in (17, 19):
    for n in sorted(TABLE[p]):
        f = psis[n]
        if f.degree() < 2: continue
        fy = f.as_expr().subs(x, y)
        for kap in range(0, 257):
            R = sp.Poly(sp.resultant(fy, (t - p*y)**2 - kap, y), t)
            for F, e in R.factor_list()[1]:
                d = F.degree(); ncomp += 1
                if F.count_roots(-16, 16) == d:
                    survivors.append((p, n, kap, F))
                for (a, b), mult in F.intervals(eps=Q(1, 10**12)):
                    a, b = Q(a), Q(b)
                    lo_abs = a if a >= 0 else (-b if b <= 0 else Q(0)); hi_abs = max(abs(a), abs(b))
                    if hi_abs <= 16: dlo, dhi = 16 - hi_abs, 16 - lo_abs
                    elif lo_abs >= 16: dlo, dhi = lo_abs - 16, hi_abs - 16
                    else: dlo, dhi = Q(0), max(16 - lo_abs, hi_abs - 16)
                    where = (p, n, kap, str(F.as_expr()))
                    note_margin("all", dlo, dhi, where)
                    if kap % 2 == 1: note_margin("odd", dlo, dhi, where)
print(f"factors compared: {ncomp}; {time.time() - t0:.1f} s")
odd = sorted({(p, n, kap, str(F.as_expr())) for p, n, kap, F in survivors if kap % 2 == 1})
even = sorted({(p, n, kap, str(F.as_expr())) for p, n, kap, F in survivors if kap % 2 == 0})
for s in odd: print("  survivor, kappa odd:", s, "| roots", sp.roots(sp.Poly(sp.sympify(s[3]), t)))
for s in even: print("  survivor, kappa even (excluded by Lemma A.3.11(i)):", s)
expected = {(17, 5, 245), (17, 10, 245), (19, 5, 245), (19, 10, 245), (17, 12, 243)}
check("2: with kappa odd the survivors are exactly kappa = 245 at 17 and 19 (n = 5, 10) and kappa = 243 at 17 (n = 12)",
      {(p, n, k) for p, n, k, _ in odd} == expected, f"{sorted({(p, n, k) for p, n, k, _ in odd})}")
fac245 = {(p, s) for p, n, k, s in odd if k == 245}
want245 = {(17, "t**2 + 17*t + 61"), (17, "t**2 - 17*t + 61"), (19, "t**2 + 19*t + 59"), (19, "t**2 - 19*t + 59")}
check("2: the kappa = 245 factors are t^2 +- 17t + 61 and t^2 +- 19t + 59, roots (+-17 +- 3 sqrt 5)/2 and (+-19 +- 5 sqrt 5)/2",
      fac245 == want245, f"{sorted(fac245)}")
fac243 = {s for p, n, k, s in odd if k == 243}
check("2: the kappa = 243 factor is t^2 - 192 (T_M = +-8 sqrt 3), so kappa_M = 192, even", fac243 == {"t**2 - 192"}, f"{fac243}")
for key in ("odd", "all"):
    lo, hi, where = best[key]
    print(f"3: smallest distance of a compared modulus from 16, kappa {key}: in [{float(lo):.12f}, {float(hi):.12f}] at {where}")
lo, hi, where = best["odd"]
check("3: the smallest distance over odd kappa is 0.0025 at the precision the second program prints", round(float(lo), 4) == 0.0025,
      f"{float(lo):.6f}")
print("ALL", all(res), sum(res), "of", len(res), f"| {time.time() - t0:.1f} s")
