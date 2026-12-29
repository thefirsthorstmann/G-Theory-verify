#!/usr/bin/env python3
"""section_13_11_the_kept_forms_over_the_series_ring_at_level_9 (28 December 2026).  Level 9, letter 2, every third turn F (16) and unit momentum m (6).

Over the series ring O_2[[u]] with c(u) = u, phi(u) = u^2 and sigma_2 on O_2 = Z_2[i][zeta_9], a sesquilinear form
M(u) = sum M_k u^k is kept by a lift X(u) when X(u)* M(u) X(u) = phi(M)(u).  At order 0 this is Y* M_0 Y = sigma(M_0),
Y = F E_z(m); for k >= 1 the coefficient M_k is determined by the lower ones.  So the kept forms over the series ring
with 2 inverted form the space of kept forms of Y, and the question is integrality.  For each lift the program
computes the lattice L_K of initial values whose coefficients up to the order K are integral, and whether L_K
contains a perfect form (det M_0 a unit).
Lifts:  P  = (-i lambda/lambdabar) Y                       (control: keeps the torus form, M_k = 0 for k >= 1);
        C  = A_F diag(e1/lambda, e2 lambda) B_F E        (Proposition 9.18, one leg, determinant one);
        Mi = A_F diag(-i e1/lambdabar, e2 lambda) B_F E  (Proposition 9.24, the minuscule lift that is not split).
lambda = pi - u, lambdabar = pibar - u, pi = 1 + i, pibar = 1 - i.
Also part A: the orbits of doubling on the units modulo 7 and 9, and complex conjugation among them.
Usage: python3 -B <this file> [K]

Statement of the paper: Proposition 13.11.17e(ii) and (iii).
"""
import sys
from fractions import Fraction as Fr
from section_13_11_library_the_field_q_i_zeta_n_in_exact_arithmetic import *

def partA():
    for N in (7, 9):
        units = [a for a in range(1, N) if all(a % p for p in (3, 7) if N % p == 0)]
        orbits, seen = [], set()
        for a in units:
            if a in seen: continue
            o, x = [], a
            while x not in o: o.append(x); x = (2*x) % N
            orbits.append(o); seen |= set(o)
        minus = N - 1
        same = [o for o in orbits if 1 in o][0]
        print("A  level", N, ": orbits of doubling", orbits, "| -1 in the orbit of 1:", minus in same,
              "| powers of 2 equal to -1:", [k for k in range(1, 7) if pow(2, k, N) == minus])

N, E2 = 9, 2
F = K(N)
ONE, ZERO = F.const(G1), F.zero()
I_ = F.const(GI)
PI, PIB = F.const((Fr(1), Fr(1))), F.const((Fr(1), Fr(-1)))
sig = lambda a: F.sig(a, E2)

def zeta2N(m):
    # zeta_{2N}^m = (-1)^m zeta_N^{m (N+1)/2}
    z = F.mono((m*(N + 1)//2) % N)
    return z if m % 2 == 0 else F.neg(z)

def turns():
    h = Fr(1, 2); out = []
    for s1 in (1, -1):
        for s2 in (1, -1):
            for s3 in (1, -1):
                for s4 in (1, -1):
                    p, q = F.const((s1*h, s2*h)), F.const((s3*h, s4*h))
                    out.append([[p, q], [F.neg(F.conj(q)), F.conj(p)]])
    return out

def series_inv_lambdabar(KM):
    # 1/(pibar - u) = sum pibar^-(n+1) u^n
    ib = F.inv(PIB); out, cur = [], ib
    for n in range(KM + 1): out.append(cur); cur = F.mul(cur, ib)
    return out

def lifts(Fm, m, KM):
    Ez = [[zeta2N(-m % (2*N)), ZERO], [ZERO, zeta2N(m % (2*N))]]
    d1 = Fm[0][0]; r = F.mul(Fm[0][1], F.inv(d1)); l = F.mul(Fm[1][0], F.inv(d1))
    d2 = F.mul(mat_det(F, Fm), F.inv(d1))
    e1, e2 = F.mul(d1, PI), F.mul(d2, F.inv(PI))
    A = [[ONE, ZERO], [l, ONE]]; B = [[ONE, r], [ZERO, ONE]]
    assert mat_eq(mat_mul(F, mat_mul(F, A, [[F.mul(e1, F.inv(PI)), ZERO], [ZERO, F.mul(e2, PI)]]), B), Fm)
    lam = [PI, F.neg(ONE)] + [ZERO]*(KM - 1)
    ilb = series_inv_lambdabar(KM)
    ilam = [F.mul(F.inv(PI), F.const(G1))]
    ip = F.inv(PI); cur = ip; ilam = []
    for n in range(KM + 1): ilam.append(cur); cur = F.mul(cur, ip)
    def diagser(s1, s2):
        return [mat_mul(F, mat_mul(F, mat_mul(F, A, [[s1[k], ZERO], [ZERO, s2[k]]]), B), Ez) for k in range(KM + 1)]
    Y = mat_mul(F, Fm, Ez)
    # P: (lambda / lambdabar) Y
    s = [ZERO]*(KM + 1)
    for k in range(KM + 1):
        acc = ZERO
        for j in range(k + 1):
            if j < 2: acc = F.add(acc, F.mul(lam[j], ilb[k - j]))
        s[k] = F.mul(F.neg(I_), acc)   # -i lambda/lambdabar, which is 1 at u = 0
    P = [mat_map(Y, lambda x, sk=s[k]: F.mul(sk, x)) for k in range(KM + 1)]
    C = diagser([F.mul(e1, x) for x in ilam], [F.mul(e2, x) for x in lam])
    e1p = F.mul(F.neg(I_), e1)
    Mi = diagser([F.mul(e1p, x) for x in ilb], [F.mul(e2, x) for x in lam])
    return Y, {"P": P, "C": C, "Mi": Mi}

def kept_at_zero(Y):
    """basis over Q(i) of {M in M_2(K): Y* M Y = sigma(M)} by elimination on 24 coordinates."""
    d = F.d; n = 4*d
    def unit(idx):
        M = [[ZERO, ZERO], [ZERO, ZERO]]; e, j = divmod(idx, d)
        M[e // 2][e % 2] = F.mono(j); return M
    def L(M):
        R = mat_sub(F, mat_mul(F, mat_mul(F, mat_star(F, Y), M), Y), mat_map(M, sig))
        return [R[e // 2][e % 2][j] for e in range(4) for j in range(d)]
    # L is Q(i)-linear; columns of its matrix:
    cols = [L(unit(idx)) for idx in range(n)]
    Mx = [[cols[c][r] for c in range(n)] for r in range(n)]
    piv, rref, rw = [], [row[:] for row in Mx], 0
    for c in range(n):
        p = next((r for r in range(rw, n) if rref[r][c] != G0), None)
        if p is None: continue
        rref[rw], rref[p] = rref[p], rref[rw]
        iv = ginv(rref[rw][c]); rref[rw] = [gmul(iv, x) for x in rref[rw]]
        for r in range(n):
            if r != rw and rref[r][c] != G0:
                f = rref[r][c]; rref[r] = [gsub(x, gmul(f, y)) for x, y in zip(rref[r], rref[rw])]
        piv.append(c); rw += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        x = [G0]*n; x[fc] = G1
        for i, pc in enumerate(piv): x[pc] = gneg(rref[i][fc])
        M = [[ZERO, ZERO], [ZERO, ZERO]]
        for idx in range(n):
            if x[idx] != G0:
                e, j = divmod(idx, d); M[e // 2][e % 2] = F.add(M[e // 2][e % 2], F.mono(j, x[idx]))
        basis.append(M)
    return basis

def extend(X, M0, KM):
    Yi = mat_inv(F, X[0]); Yis = mat_star(F, Yi)
    Ms = [M0]; Xs = [mat_star(F, Xk) for Xk in X]
    for k in range(1, KM + 1):
        R = mat_map(Ms[k // 2], sig) if k % 2 == 0 else [[ZERO, ZERO], [ZERO, ZERO]]
        for i in range(k + 1):
            for j in range(k - i + 1):
                l = k - i - j
                if j == k: continue
                R = mat_sub(F, R, mat_mul(F, mat_mul(F, Xs[i], Ms[j]), X[l]))
        Ms.append(mat_mul(F, mat_mul(F, Yis, R), Yi))
    return Ms

def coords(M): return [M[r][c][j] for r in range(2) for c in range(2) for j in range(F.d)]

def lattice(vecs):
    """vecs: pairs (a, b) of Gaussian rationals; returns the basis l1, l2 of the dual lattice and v_pi of its index."""
    vecs = [v for v in vecs if v != (G0, G0)]
    p = min((v for v in vecs if v[0] != G0), key=lambda v: vpi(v[0]))
    rest = []
    for v in vecs:
        if v is p: continue
        f = gmul(v[0], ginv(p[0])); rest.append(gsub(v[1], gmul(f, p[1])))
    rest = [b for b in rest if b != G0]
    bq = min(rest, key=vpi)
    ap, bp = p
    l1 = (ginv(ap), G0)
    l2 = (gneg(gmul(bp, ginv(gmul(ap, bq)))), ginv(bq))
    return l1, l2, -(vpi(ap) + vpi(bq))

def comb(M1, M2, x):
    return [[F.add(F.scal(x[0], M1[r][c]), F.scal(x[1], M2[r][c])) for c in range(2)] for r in range(2)]

def main():
    KM = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    partA()
    summary = {}
    cases = 0
    for fi, Fm in enumerate(turns()):
        for m in (1, 2, 4, 5, 7, 8):
            cases += 1
            Y, Ls = lifts(Fm, m, KM)
            assert mat_eq(mat_mul(F, mat_star(F, Y), Y), [[ONE, ZERO], [ZERO, ONE]])
            basis = kept_at_zero(Y)
            assert len(basis) == 2, len(basis)
            for name, X in Ls.items():
                assert mat_eq(X[0], Y)
                S1, S2 = extend(X, basis[0], KM), extend(X, basis[1], KM)
                trail = []
                for KK in range(KM + 1):
                    vecs = []
                    for k in range(KK + 1):
                        vecs += list(zip(coords(S1[k]), coords(S2[k])))
                    l1, l2, idx = lattice(vecs)
                    perfect = False
                    for x in (l1, l2, (gadd(l1[0], l2[0]), gadd(l1[1], l2[1]))):
                        D = mat_det(F, comb(S1[0], S2[0], x))
                        if F.is_unit_integral(D): perfect = True
                    trail.append((idx, perfect))
                key = name
                summary.setdefault(key, {})
                summary[key][tuple(trail)] = summary[key].get(tuple(trail), 0) + 1
                if name == "P":
                    assert all(S1[k] == [[ZERO]*2]*2 or all(S1[k][r][c] == ZERO for r in range(2) for c in range(2)) for k in range(1, KM + 1))
    print("cases:", cases, " order K up to", KM)
    for key in ("P", "C", "Mi"):
        for trail, cnt in summary[key].items():
            print(key, "| in", cnt, "cases | (v_pi of the index of L_K in L_0 relative, perfect form in L_K) for K = 0..%d:" % KM,
                  [(t[0], t[1]) for t in trail])

main()
