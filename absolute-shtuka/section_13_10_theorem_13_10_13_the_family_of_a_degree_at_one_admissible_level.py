"""
At one odd level N and one odd exponent r, for a degree k (r^k = 2 mod N), every clause of the
integrality lemma and of the family in the coordinates of the legs, for the sixteen third turns and the momenta.

usage:  python3 -B <this file> N r [k or -] [momenta: a-b or a,b,c]

Pinned, for each crossing Y = F E_z(m), with tau = sigma_r (k > 0) or sigma_r^-1 (k < 0), n = |k|, h = order of r,
Y0 = Y or tau(Y)^-1, A0 = pi Y0, T = A0 tau(A0) ... tau^(h-1)(A0) = pi^h V0, B = A0 ... tau^(n-1)(A0) = pi^n Q0:
  exact in Z[zeta_4N]:  det A0 = pi^2; tau(t) = t for t = tr T; t is a unit at every place over 2, with the residue
      prod_j taubar^j(zbar^-m + zbar^m); B is not zero modulo pi at any place over 2;
  modulo 2^M:  the root x+ of y^2 - t y + pi^(2h) in pi O_2 is pi^(2h) times a unit and is fixed by tau; e+ and e-
      are complementary idempotents of trace 1; A0 tau(e) = e A0; the four matrices e+Y0/pi, pi e-Y0, pi Y0^-1 e+,
      Y0^-1 e-/pi and the four with Q0 and pi^n are integral with a unit entry at each place; Q0 sigma_2(e) = e Q0;
      det(P^2 M+ + M-) = P^2 identically in P (M+ = e+Q0/pi^n, M- = pi^n e-Q0); and the 2^n coefficient products
      of X(u_1) tau(X)(u_2) ... tau^(n-1)(X)(u_n) are e+Q0, e-Q0 or 0.
The program shares no code with any other program of this folder.
"""
import sys
sys.dont_write_bytecode = True
from itertools import product
import section_13_10_library_the_ring_z_zeta_4n_exactly_and_modulo_a_power_of_two as L

def crossing(R, a, m):
    a0, a1, a2, a3 = a
    twoF = ((a0, a3), (a2, a1), (-a2, a1), (a0, -a3))            # the entries p + q i of 2F
    piF = [R.gauss((p - q) // 2, (p + q) // 2) for p, q in twoF]  # (1 + i)(p + q i)/2
    zm, zp = R.ypow(-2 * m), R.ypow(2 * m)                        # zeta_2N^-m, zeta_2N^m
    return (R.mul(piF[0], zm), R.mul(piF[1], zp), R.mul(piF[2], zm), R.mul(piF[3], zp))

def chain(R, A0, et, count, mod=None):
    P, X = A0, A0
    for _ in range(count - 1):
        X = L.m_sig(R, X, et, mod)
        P = L.m_mul(R, P, X, mod)
    return P

def div_unit(R, Mx, j):
    if not all(R.all_divisible(x, j) for x in Mx):
        return False
    return R.nonzero_at_every_place([[v >> j for v in x] for x in Mx])

def residue_formula(R, m, c, h):
    N, acc = R.N, 1
    for j in range(h):
        e = (m * pow(c, j, N) * ((N + 1) // 2)) % N
        acc = R.f2_mod(R.f2_mul(acc, (1 << e) ^ (1 << ((-e) % N))), (1 << N) | 1)
    return R.f2_mod(acc, R.PhiN2)

def check(R, A, m, k, h, et, e2, c, M, full):
    mod, n, ok = 1 << M, abs(k), {}
    A0 = A if k > 0 else L.m_sig(R, L.m_adj(R, A), et)
    ok["det(pi Y0) = pi^2, exactly"] = R.is_zero(R.sub(L.m_det(R, A0), R.scal(2, R.i)))
    T = chain(R, A0, et, h)
    t = L.m_tr(R, T)
    ok["tau(t) = t, exactly"] = R.is_zero(R.sub(R.sigma(t, et), t))
    ok["t is a unit at every place over 2"] = R.unit_at_every_place(t)
    ok["t mod pi is the product formula"] = R.f2_mod(R.residue(t), R.PhiN2) == residue_formula(R, m, c, h)
    if not ok["t is a unit at every place over 2"]:
        return ok
    pi2h = R.scal(1 << h, R.ypow(R.N * h))                       # (2i)^h = pi^(2h)
    tinv, x = R.inverse(t, mod), R.const(0)
    for _ in range(M + 2):
        xn = R.mul(R.add(R.mul(x, x, mod), pi2h, mod), tinv, mod)
        if xn == x:
            break
        x = xn
    xp, xm = x, R.sub(t, x, mod)
    ok["x+ x- = pi^(2h)"] = R.is_zero(R.sub(R.mul(xp, xm, mod), pi2h), mod)
    ok["x+ is pi^(2h) times a unit"] = R.all_divisible(xp, h) and R.unit_at_every_place([v >> h for v in xp])
    ok["tau(x+) = x+"] = R.is_zero(R.sub(R.sigma(xp, et, mod), xp), mod)
    d, Tm, z = R.inverse(R.sub(xm, xp, mod), mod), L.m_red(R, T, mod), R.const(0)
    em = L.m_scal(R, d, L.m_sub(R, Tm, (xp, z, z, xp), mod), mod)
    ep = L.m_scal(R, d, L.m_sub(R, (xm, z, z, xm), Tm, mod), mod)
    one = (R.one, z, z, R.one)
    ok["e+ e+ = e+, e+ e- = 0, e+ + e- = 1, tr e+ = 1"] = (
        L.m_zero(R, L.m_sub(R, L.m_mul(R, ep, ep, mod), ep), mod) and L.m_zero(R, L.m_mul(R, ep, em, mod), mod)
        and L.m_zero(R, L.m_sub(R, L.m_add(R, ep, em), one), mod) and R.is_zero(R.sub(L.m_tr(R, ep), R.one), mod))
    ok["Y0 tau(e+) = e+ Y0 and Y0 tau(e-) = e- Y0"] = all(
        L.m_zero(R, L.m_sub(R, L.m_mul(R, A0, L.m_sig(R, e, et, mod), mod), L.m_mul(R, e, A0, mod)), mod) for e in (ep, em))
    B, adA = chain(R, A0, et, n), L.m_adj(R, A0)
    adB = L.m_adj(R, B)
    for name, X, adX, j in (("Y0", A0, adA, 1), ("Q0", B, adB, n)):
        w = "" if j == 1 else "^n"
        ok["e+ %s/pi%s integral, unit entry at each place" % (name, w)] = div_unit(R, L.m_mul(R, ep, X, mod), j)
        ok["pi%s e- %s integral, unit entry at each place" % (w, name)] = div_unit(R, L.m_mul(R, em, X, mod), 0)
        ok["pi%s %s^-1 e+ integral, unit entry at each place" % (w, name)] = div_unit(R, L.m_mul(R, adX, ep, mod), 0)
        ok["%s^-1 e-/pi%s integral, unit entry at each place" % (name, w)] = div_unit(R, L.m_mul(R, adX, em, mod), j)
    ok["pi^n Q0 is not zero modulo pi at any place (exactly n coroots)"] = R.nonzero_at_every_place(list(B))
    ok["Q0 sigma_2(e+) = e+ Q0"] = L.m_zero(R, L.m_sub(R, L.m_mul(R, B, L.m_sig(R, ep, e2, mod), mod), L.m_mul(R, ep, B, mod)), mod)
    EpB, EmB, low = L.m_mul(R, ep, B, mod), L.m_mul(R, em, B, mod), 1 << (M - n)
    Mp = tuple([v >> n for v in x] for x in EpB)                  # i^n times e+Q0/pi^n, modulo 2^(M-n)
    ok["det(P^2 M+ + M-) = P^2 for every P"] = (
        R.is_zero(L.m_det(R, Mp, low), low) and R.is_zero(L.m_det(R, EmB, low), low)
        and R.is_zero(R.sub(L.m_tr(R, L.m_mul(R, Mp, L.m_adj(R, EmB, low), low), low), R.ypow(R.N * n)), low))
    if full:
        good, E = True, {0: L.m_mul(R, ep, A0, mod), 1: L.m_mul(R, em, A0, mod)}
        for s in product((0, 1), repeat=n):
            P = E[s[0]]
            for j in range(1, n):
                X = E[s[j]]
                for _ in range(j):
                    X = L.m_sig(R, X, et, mod)
                P = L.m_mul(R, P, X, mod)
            want = EpB if not any(s) else (EmB if all(s) else None)
            good = good and (L.m_zero(R, P, mod) if want is None else L.m_zero(R, L.m_sub(R, P, want), mod))
        ok["the 2^n coefficient products are e+Q0, e-Q0 or 0"] = good
    return ok

def main():
    N, r = int(sys.argv[1]), int(sys.argv[2])
    assert N % 2 == 1 and N >= 3 and r % 2 == 1 and r >= 3 and L.gcd(r, N) == 1
    R, h, f = L.Ring(N), L.order(r, N), L.order(2, N)
    powers = [pow(r, j, N) for j in range(h)]
    print("level N = %d, exponent r = %d = %d mod N; order of r: h = %d; order of 2: f = %d; places over 2: g = %d"
          % (N, r, r % N, h, f, L.phi(N) // f))
    print("powers of r modulo N:", powers)
    if 2 % N not in powers:
        print("2 is not a power of r modulo N: no power of sigma_r is sigma_2, and the level has no degree.")
        return 0
    k0 = powers.index(2 % N)
    k = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] != "-" else (k0 if 2 * k0 <= h else k0 - h)
    assert k != 0 and pow(r, k % h, N) == 2 % N
    n, c = abs(k), (r % N if k > 0 else pow(r, -1, N))
    et, e2 = R.exponent(c), R.exponent(2)
    assert pow(et, n, R.L) == e2 and pow(et, h, R.L) == 1, "tau^n = sigma_2 and tau^h = 1 on Z[zeta_4N]"
    M = max(48, 2 * h + 2 * n + 16)
    spec = sys.argv[4] if len(sys.argv) > 4 else "1-%d" % (2 * N - 1)
    moms = list(range(int(spec.split("-")[0]), int(spec.split("-")[1]) + 1)) if "-" in spec else [int(v) for v in spec.split(",")]
    moms = [m for m in moms if m % N]
    print("degrees: %d + %dZ; degree checked: k = %d, n = %d legs; tau = sigma_%d; tau^n = sigma_2 and tau^h = 1: True"
          % (k0, h, k, n, c))
    print("2-adic precision: 2^%d; momenta: %s; third turns: 16; crossings: %d" % (M, spec, 16 * len(moms)))
    tally, total, shown = {}, 0, False
    for a in product((1, -1), repeat=4):
        for m in moms:
            ok = check(R, crossing(R, a, m), m, k, h, et, e2, c, M, n <= 4 or (m == moms[0]))
            total += 1
            for key, val in ok.items():
                tally.setdefault(key, [0, 0])
                tally[key][0] += bool(val)
                tally[key][1] += 1
    for key, (good, cnt) in tally.items():
        print("  %-66s %4d of %4d" % (key, good, cnt))
    bad = sum(cnt - good for good, cnt in tally.values())
    print("crossings: %d; clauses that failed: %d" % (total, bad))
    okN = check(R, crossing(R, (1, 1, 1, 1), N), N, k, h, et, e2, c, M, False)
    print("momentum m = N (not admissible): t is a unit at every place over 2: %s"
          % okN["t is a unit at every place over 2"])
    return 1 if bad else 0

if __name__ == "__main__":
    sys.exit(main())
