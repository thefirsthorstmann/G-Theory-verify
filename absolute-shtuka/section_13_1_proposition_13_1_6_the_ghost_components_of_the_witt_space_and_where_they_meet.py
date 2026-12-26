"""The ghost components of Borger's Witt space and where they meet (24 December 2026).

The program tests the requirement that the legs move in a family, on the field's terms, along the route through
Borger's Witt space of Spec Z "with legs passing between ghost components at the primes where they meet"
(Proposition 13.1.6).
Sources read at source: Borger, The basic geometry of Witt vectors I
(arXiv:0801.1691v6), 1.10 (p. 10), 2.7, 8.1 (pp. 35-37), 8.3; II (arXiv:1006.0092v2), (0.0.3)
(p. 3), 10.6, 16.22 (16.22.1) (p. 38), 17.3 (p. 39); Lambda-rings and the field with one element
(arXiv:0906.3146v1), 1.1, 1.2 (pp. 6-7), 7.3, 7.4 (pp. 25-26).

Pinned, all exact (integer lattices, reduced Hermite normal forms, no floating point):
- 2-typical W_n(Z) in ghost coordinates is the Dwork lattice x_{k+1} = x_k mod 2^(k+1) (Borger I 1.10);
  integer Witt vectors land in it and every vector of it has integer Witt coordinates (sampled and
  boxed); its index in Z^(n+1) is 2^(n(n+1)/2); {1, V(1), ..., V^n(1)} is a Z-basis with
  V^i(1) V^j(1) = 2^i V^j(1) for i <= j (Borger II (16.22.1)); W_n(Z) = W_{n-1}(Z) x_{Z/2^n} Z
  (Borger I 8.1(f)).
- For R = Z[zeta_N], N = 7 and 9, with Frobenius lift sigma_2 (an automorphism): the vectors
  2^i (0, ..., 0, e, s e, s^2 e, ...) form a Z-basis of the Dwork lattice of W_n(R); for every
  j < k <= n the image w_j(ker w_k) is exactly 2^(j+1) R, so the ghost components Gamma_j and
  Gamma_k (each a copy of Spec R) meet in Spec R/2^(j+1) R, whose points are the places over 2;
  the gluing is x_k = sigma_2^(k-j)(x_j) mod 2^(j+1); sigma_2 fixes every place over 2 and acts on
  each residue field as squaring.
- Big Witt vectors of Z on the truncation set of divisors of 72: Gamma_m and Gamma_n meet exactly
  when m/n is a power of one prime p, over p, in Spec Z/p^(1+ord_p(min(m,n))); otherwise they are
  disjoint. Over Z_(2) (odd primes inverted) only the 2-power ratios meet: the big Witt space of a
  Z_(2)-algebra is a disjoint union, over the odd parts, of 2-typical Witt spaces (Borger I 5.4, 2.7).
- The threefold power (Spec Z) x_F1 (Spec Z) x_F1 (Spec Z) = W*(Spec Z) x_Z W*(Spec Z): every
  component is a copy of Spec Z (Krull dimension 1), and two components meet only over a prime p
  that both coordinate ratios are powers of.

READING, open (may or may not be physics in terms of our current understanding): none is made here;
the program pins the geometry that the statements of Proposition 13.1.6 about legs rest on.
"""

from math import gcd
import random
import sys

random.seed(20261224)

# ----------------------------------------------------------------------------------------------
# exact integer linear algebra
# ----------------------------------------------------------------------------------------------

def hnf(rows):
    """Reduced row Hermite normal form of the Z-module spanned by the rows (unique)."""
    rows = [list(r) for r in rows if any(r)]
    if not rows:
        return []
    ncols = len(rows[0])
    out = []
    r = 0
    A = rows
    for c in range(ncols):
        # bring gcd of column c (rows r..) to row r
        piv = None
        for i in range(r, len(A)):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        changed = True
        while changed:
            changed = False
            for i in range(r + 1, len(A)):
                if A[i][c] != 0:
                    # Euclid step between rows r and i on column c
                    a, b = A[r][c], A[i][c]
                    if abs(b) < abs(a) or a == 0:
                        A[r], A[i] = A[i], A[r]
                        a, b = b, a
                    q = b // a
                    A[i] = [x - q * y for x, y in zip(A[i], A[r])]
                    changed = True
        if A[r][c] < 0:
            A[r] = [-x for x in A[r]]
        for i in range(r):
            q = A[i][c] // A[r][c]
            if q:
                A[i] = [x - q * y for x, y in zip(A[i], A[r])]
        r += 1
        if r == len(A):
            break
    out = [row for row in A[:r] if any(row)]
    return out


def int_kernel(M, n):
    """Z-basis of {x in Z^n : M x = 0}, M a list of rows of length n (may be empty)."""
    m = len(M)
    aug = []
    for j in range(n):
        aug.append([M[i][j] for i in range(m)] + [1 if t == j else 0 for t in range(n)])
    H = hnf(aug)
    return [row[m:] for row in H if all(x == 0 for x in row[:m])]


def lattice_from_congruences(C, moduli, n):
    """Z-basis of {a in Z^n : C[r] . a = 0 mod moduli[r] for every r}."""
    r = len(C)
    M = []
    for t in range(r):
        M.append(list(C[t]) + [(-moduli[t] if s == t else 0) for s in range(r)])
    K = int_kernel(M, n + r)
    return hnf([row[:n] for row in K])


def det_of_square(rows):
    H = hnf(rows)
    assert len(H) == len(rows[0]), "not full rank"
    d = 1
    for i, row in enumerate(H):
        d *= row[i]
    return d


def in_span(vec, H):
    """Is vec in the Z-span of the reduced HNF basis H?"""
    v = list(vec)
    for row in H:
        c = next(i for i, x in enumerate(row) if x != 0)
        if v[c] % row[c] != 0:
            return False
        q = v[c] // row[c]
        v = [x - q * y for x, y in zip(v, row)]
    return not any(v)


FAILS = []


def check(cond, label):
    print(("PASS  " if cond else "FAIL  ") + label)
    if not cond:
        FAILS.append(label)


# ----------------------------------------------------------------------------------------------
# Part A: 2-typical W_n(Z)
# ----------------------------------------------------------------------------------------------

print("== Part A: 2-typical Witt vectors of Z (Borger I 1.10, 8.1(f); Borger II (16.22.1))")


def ghost_from_witt(a, p=2):
    """Ghost vector of the p-typical Witt vector with Witt coordinates a (integers)."""
    n = len(a) - 1
    return [sum(p ** i * a[i] ** (p ** (k - i)) for i in range(k + 1)) for k in range(n + 1)]


def witt_from_ghost(x, p=2):
    """Witt coordinates from ghost coordinates; returns None if some coordinate is not integral."""
    a = []
    for k in range(len(x)):
        s = x[k] - sum(p ** i * a[i] ** (p ** (k - i)) for i in range(k))
        if s % (p ** k) != 0:
            return None
        a.append(s // p ** k)
    return a


def dwork_Z(x, p=2):
    return all((x[k + 1] - x[k]) % p ** (k + 1) == 0 for k in range(len(x) - 1))


for n in range(1, 7):
    # necessity: integer Witt vectors satisfy Dwork
    ok_nec = all(dwork_Z(ghost_from_witt([random.randint(-9, 9) for _ in range(n + 1)]))
                 for _ in range(400))
    # sufficiency: random Dwork vectors have integer Witt coordinates
    ok_suf = True
    for _ in range(400):
        x = [random.randint(-10 ** 6, 10 ** 6)]
        for k in range(n):
            x.append(x[-1] + 2 ** (k + 1) * random.randint(-10 ** 6, 10 ** 6))
        if witt_from_ghost(x) is None:
            ok_suf = False
    # boxed sufficiency mod 2^(n+1) for small n
    ok_box = True
    if n <= 3:
        mod = 2 ** (n + 1)
        import itertools
        for x in itertools.product(range(mod), repeat=n + 1):
            if dwork_Z(list(x)) and witt_from_ghost(list(x)) is None:
                ok_box = False
                break
    # the lattice and its index
    C = []
    mods = []
    for k in range(n):
        row = [0] * (n + 1)
        row[k + 1], row[k] = 1, -1
        C.append(row)
        mods.append(2 ** (k + 1))
    L = lattice_from_congruences(C, mods, n + 1)
    idx = det_of_square(L)
    # V^i(1) in ghost coordinates
    V = [[0] * i + [2 ** i] * (n + 1 - i) for i in range(n + 1)]
    basis_ok = hnf(V) == L
    rel_ok = all([V[i][t] * V[j][t] for t in range(n + 1)] == [2 ** i * V[j][t] for t in range(n + 1)]
                 for i in range(1, n + 1) for j in range(i, n + 1))
    # 8.1(f): W_n = W_{n-1} x_{Z/2^n} Z
    if n >= 2:
        Cp = [r[:n] for r in C[:-1]]
        Lp = lattice_from_congruences(Cp, mods[:-1], n)
    else:
        Lp = [[1]]
    gens = [list(v) + [v[-1]] for v in Lp] + [[0] * n + [2 ** n]]
    fib_ok = hnf(gens) == L
    check(ok_nec and ok_suf and ok_box, f"n={n}: integer Witt vectors <-> Dwork lattice (sampled; boxed mod 2^{n+1} for n<=3)")
    check(idx == 2 ** (n * (n + 1) // 2), f"n={n}: index of W_n(Z) in Z^{n+1} is 2^{n*(n+1)//2} (found {idx})")
    check(basis_ok and rel_ok, f"n={n}: 1, V(1), ..., V^n(1) is a Z-basis and V^i V^j = 2^i V^j (i<=j)")
    check(fib_ok, f"n={n}: W_n(Z) = W_(n-1)(Z) x_(Z/2^n) Z  (Borger I 8.1(f))")
    # meeting ideals w_j(ker w_k)
    allmeet = True
    for k in range(n + 1):
        Lk = [v for v in hnf(L)]
        # kernel of x -> x_k on the lattice
        coeffs = int_kernel([[v[k] for v in Lk]], len(Lk))
        Kk = [[sum(c[t] * Lk[t][s] for t in range(len(Lk))) for s in range(n + 1)] for c in coeffs]
        for j in range(n + 1):
            if j == k:
                continue
            g = 0
            for v in Kk:
                g = gcd(g, v[j])
            if g != 2 ** (min(j, k) + 1):
                allmeet = False
                print(f"   n={n} j={j} k={k}: w_j(ker w_k) = {g}Z")
    check(allmeet, f"n={n}: Gamma_j and Gamma_k meet in Spec Z/2^(min(j,k)+1) for all j != k")

# ----------------------------------------------------------------------------------------------
# Part B: 2-typical W_n(R), R = Z[zeta_N], N = 7, 9, Frobenius lift sigma_2
# ----------------------------------------------------------------------------------------------

print("== Part B: 2-typical Witt vectors of Z[zeta_N], N = 7 and 9, with psi_2 = sigma_2")


def cyclotomic(N):
    import sympy as sp
    T = sp.symbols('T')
    P = sp.Poly(sp.cyclotomic_poly(N, T), T)
    return [int(c) for c in reversed(P.all_coeffs())]  # low to high, monic


def polymod(coeffs, phi):
    """Reduce an integer polynomial (low to high) modulo the monic phi (low to high)."""
    c = list(coeffs)
    d = len(phi) - 1
    while len(c) > d:
        lead = c.pop()
        deg = len(c)
        for t in range(d):
            c[deg - d + t] -= lead * phi[t]
    return c + [0] * (d - len(c))


def sigma_matrix(N, b):
    phi = cyclotomic(N)
    d = len(phi) - 1
    cols = []
    for a in range(d):
        v = [0] * (a * b + 1)
        v[a * b] = 1
        cols.append(polymod(v, phi))
    # matrix acting on column vectors: S[r][c] = coefficient r of sigma(zeta^c)
    return [[cols[c][r] for c in range(d)] for r in range(d)]


def matvec(S, v):
    return [sum(S[r][c] * v[c] for c in range(len(v))) for r in range(len(S))]


def matpow_vec(S, k, v):
    for _ in range(k):
        v = matvec(S, v)
    return v


def mulpoly(a, b, phi):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                c[i + j] += x * y
    return polymod(c, phi)


for N in (7, 9):
    phi = cyclotomic(N)
    d = len(phi) - 1
    S = sigma_matrix(N, 2)
    detS = det_of_square([[S[r][c] for c in range(d)] for r in range(d)])
    check(abs(detS) == 1, f"N={N}: sigma_2 is an automorphism of Z[zeta_{N}] (|det| = 1)")
    # Frobenius lift: sigma_2(x) = x^2 mod 2 on a basis and on random elements
    flift = True
    for _ in range(50):
        x = [random.randint(-5, 5) for _ in range(d)]
        lhs = matvec(S, x)
        rhs = mulpoly(x, x, phi)
        if any((u - w) % 2 for u, w in zip(lhs, rhs)):
            flift = False
    check(flift, f"N={N}: sigma_2(x) = x^2 mod 2 (Frobenius lift at 2)")
    n = 4
    # basis of the Dwork lattice of W_n(R) inside R^(n+1) = Z^(d(n+1))
    B = []
    for i in range(n + 1):
        for e in range(d):
            v = [0] * (d * (n + 1))
            ee = [1 if t == e else 0 for t in range(d)]
            for k in range(i, n + 1):
                w = matpow_vec(S, k - i, ee)
                for t in range(d):
                    v[k * d + t] = 2 ** i * w[t]
            B.append(v)
    # Dwork congruences x_{k+1} - sigma(x_k) in 2^(k+1) R
    def dwork_R(x):
        for k in range(n):
            xk = x[k * d:(k + 1) * d]
            xk1 = x[(k + 1) * d:(k + 2) * d]
            sx = matvec(S, xk)
            if any((u - w) % 2 ** (k + 1) for u, w in zip(xk1, sx)):
                return False
        return True
    check(all(dwork_R(v) for v in B), f"N={N}: the triangular vectors lie in the Dwork lattice of W_{n}(R)")
    idx = det_of_square(B)
    check(idx == 2 ** (d * n * (n + 1) // 2),
          f"N={N}: their index is 2^(phi(N) n(n+1)/2) = [R^(n+1) : W_n(R)], so they are a Z-basis")
    # the Dwork lattice computed directly from its congruences, compared with the span of B
    Cd, md = [], []
    for k in range(n):
        for t in range(d):
            row = [0] * (d * (n + 1))
            row[(k + 1) * d + t] += 1
            for c in range(d):
                row[k * d + c] -= S[t][c]
            Cd.append(row)
            md.append(2 ** (k + 1))
    Ld = lattice_from_congruences(Cd, md, d * (n + 1))
    check(hnf(B) == Ld, f"N={N}: the span of the triangular vectors equals the lattice cut out by x_(k+1) = sigma_2(x_k) mod 2^(k+1)")
    surj = all(hnf([v[k * d:(k + 1) * d] for v in B]) == [[1 if t == s else 0 for t in range(d)] for s in range(d)]
               for k in range(n + 1))
    check(surj, f"N={N}: every ghost map w_k: W_{n}(R) -> R is surjective (sigma_2 is an automorphism)")
    # w_j(ker w_k) = 2^(j+1) R
    allm = True
    for k in range(n + 1):
        coeffs = int_kernel([[v[k * d + t] for v in B] for t in range(d)], len(B))
        Kk = [[sum(c[s] * B[s][u] for s in range(len(B)) if c[s]) for u in range(d * (n + 1))] for c in coeffs]
        for j in range(n + 1):
            if j == k:
                continue
            img = hnf([v[j * d:(j + 1) * d] for v in Kk])
            target = hnf([[2 ** (min(j, k) + 1) if t == s else 0 for t in range(d)] for s in range(d)])
            if img != target:
                allm = False
                print(f"   N={N} j={j} k={k}: image differs")
    check(allm, f"N={N}: w_j(ker w_k) = 2^(min(j,k)+1) R for all j != k <= {n}: Gamma_j, Gamma_k meet in Spec R/2^(min+1)")
    # gluing: x_k = sigma^(k-j) x_j mod 2^(j+1)
    glue = True
    for _ in range(200):
        c = [random.randint(-20, 20) for _ in range(len(B))]
        x = [sum(c[s] * B[s][u] for s in range(len(B))) for u in range(d * (n + 1))]
        for j in range(n + 1):
            for k in range(j + 1, n + 1):
                xj = x[j * d:(j + 1) * d]
                xk = x[k * d:(k + 1) * d]
                if any((u - w) % 2 ** (j + 1) for u, w in zip(xk, matpow_vec(S, k - j, xj))):
                    glue = False
    check(glue, f"N={N}: gluing x_k = sigma_2^(k-j)(x_j) mod 2^(j+1) on 200 random Witt vectors")
    # places over 2 and the action of sigma_2 on them
    import sympy as sp
    T = sp.symbols('T')
    fac = sp.factor_list(sp.cyclotomic_poly(N, T), modulus=2)[1]
    degs = sorted(sp.degree(f, T) for f, _ in fac)
    print(f"   N={N}: Phi_N mod 2 = " + " * ".join(str(sp.Poly(f, T, modulus=2).as_expr()) for f, _ in fac))
    fixes = all(sp.rem(sp.Poly(f.subs(T, T ** 2), T, modulus=2), sp.Poly(f, T, modulus=2)).is_zero for f, _ in fac)
    check(fixes, f"N={N}: f(T^2) = 0 mod (2, f(T)) for each factor f: sigma_2 fixes every place over 2 ({len(fac)} places, residue degrees {degs})")
    # sigma_2 acts on each residue field as squaring: g(T^2) = g(T)^2 mod 2 for random g
    sq = True
    for _ in range(30):
        g = sp.Poly([random.randint(0, 1) for _ in range(d)], T, modulus=2)
        for f, _ in fac:
            fp = sp.Poly(f, T, modulus=2)
            lhs = sp.rem(sp.Poly(g.as_expr().subs(T, T ** 2), T, modulus=2), fp)
            rhs = sp.rem(g ** 2, fp)
            if not (lhs - rhs).is_zero:
                sq = False
    check(sq, f"N={N}: on each residue field sigma_2 is the squaring Frobenius (the gluing twists residue fields by Frob^(k-j))")

# ----------------------------------------------------------------------------------------------
# Part C: big Witt vectors of Z on a truncation set
# ----------------------------------------------------------------------------------------------

print("== Part C: big Witt vectors of Z (Borger I 1.10) on the divisors of 72")


def primes_of(n):
    ps = []
    m, p = n, 2
    while m > 1:
        if m % p == 0:
            ps.append(p)
            while m % p == 0:
                m //= p
        p += 1
    return ps


def ordp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def big_witt_lattice(Tset, invert=()):
    Tl = sorted(Tset)
    pos = {t: i for i, t in enumerate(Tl)}
    C, mods = [], []
    for j in Tl:
        for p in (2, 3, 5, 7):
            if p * j in pos and p not in invert:
                row = [0] * len(Tl)
                row[pos[p * j]] += 1
                row[pos[j]] -= 1
                C.append(row)
                mods.append(p ** (1 + ordp(j, p)))
    return Tl, pos, lattice_from_congruences(C, mods, len(Tl))


def meet_table(Tl, pos, L):
    D = {}
    for n_ in Tl:
        coeffs = int_kernel([[v[pos[n_]] for v in L]], len(L))
        K = [[sum(c[s] * L[s][u] for s in range(len(L)) if c[s]) for u in range(len(Tl))] for c in coeffs]
        for m_ in Tl:
            if m_ == n_:
                continue
            g = 0
            for v in K:
                g = gcd(g, v[pos[m_]])
            D[(m_, n_)] = g
    return D


def predicted(m_, n_, invert=()):
    a, b = max(m_, n_), min(m_, n_)
    if a % b != 0:
        return 1
    r = a // b
    ps = primes_of(r)
    if len(ps) != 1 or ps[0] in invert:
        return 1
    p = ps[0]
    return p ** (1 + ordp(b, p))


T72 = [t for t in range(1, 73) if 72 % t == 0]
Tl, pos, L = big_witt_lattice(T72)
D = meet_table(Tl, pos, L)
ok = all(D[k] == predicted(*k) for k in D)
check(ok, "divisors of 72: Gamma_m, Gamma_n meet iff m/n is a power of one prime p, in Spec Z/p^(1+ord_p(min))")
print("   sample meeting ideals:", {k: D[k] for k in [(1, 2), (2, 4), (1, 4), (3, 6), (6, 18), (2, 3), (4, 6), (1, 6), (8, 72), (9, 72)]})
Tl2, pos2, L2 = big_witt_lattice(T72, invert=(3,))
D2 = meet_table(Tl2, pos2, L2)
ok2 = all(D2[k] == predicted(*k, invert=(3,)) for k in D2)
check(ok2, "with 3 inverted (the case of Z_(2) on these indices): only 2-power ratios meet; the space splits by odd part")

# ----------------------------------------------------------------------------------------------
# Part D: the threefold power over F1
# ----------------------------------------------------------------------------------------------

print("== Part D: (Spec Z)^(x_F1 3) = W*(Spec Z) x_Z W*(Spec Z) on the divisors of 12")
T12 = [t for t in range(1, 13) if 12 % t == 0]
Tl3, pos3, L3 = big_witt_lattice(T12)
D3 = meet_table(Tl3, pos3, L3)


def ideal(m_, n_):
    return 0 if m_ == n_ else D3[(m_, n_)]


comps = [(a, b) for a in T12 for b in T12]
meet = {}
for c1 in comps:
    for c2 in comps:
        if c1 < c2:
            g = gcd(ideal(c1[0], c2[0]), ideal(c1[1], c2[1]))
            meet[(c1, c2)] = g
ok3 = True
for (c1, c2), g in meet.items():
    # predicted: nonempty iff there is one prime p over which both coordinate pairs meet (or agree)
    def primes_meet(a, b):
        if a == b:
            return None  # any prime
        pr = predicted(a, b)
        return set(primes_of(pr)) if pr > 1 else set()
    s1, s2 = primes_meet(c1[0], c2[0]), primes_meet(c1[1], c2[1])
    if s1 is None and s2 is None:
        pred_nonempty = True
    elif s1 is None:
        pred_nonempty = bool(s2)
    elif s2 is None:
        pred_nonempty = bool(s1)
    else:
        pred_nonempty = bool(s1 & s2)
    if (g != 1) != pred_nonempty:
        ok3 = False
check(ok3, f"{len(comps)} components, each a copy of Spec Z: two meet only over a prime for which both ratios are powers of it")
nm = sum(1 for g in meet.values() if g != 1)
print(f"   meeting pairs: {nm} of {len(meet)}; example: Gamma_(1,1) and Gamma_(2,4) meet in Spec Z/{meet[((1,1),(2,4))]}; "
      f"Gamma_(1,1) and Gamma_(2,3): Z/{meet[((1,1),(2,3))]} (empty)")

print()
print("FAILS:", len(FAILS))
sys.exit(1 if FAILS else 0)
