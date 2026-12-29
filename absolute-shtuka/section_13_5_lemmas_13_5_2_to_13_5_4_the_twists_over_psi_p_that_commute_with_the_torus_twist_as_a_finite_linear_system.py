"""27 December 2026. Which twists M psi_p on O^2 over the torus commute with the
torus twist G psi_r, G = F diag(s^-a, s^a)? The question is a finite linear system, solved here exactly.

The statement (Lemma 13.5.2, proved by hand). Let r >= 2, p >= 2, a not 0, F invertible over
Q(i), and M a 2 x 2 matrix of Laurent polynomials over Q(i) with M psi_p commuting with G psi_r. Then every
exponent e of M satisfies (r - 1)|e| <= (p + 1)|a|, and if (p + 1)|a| < r - 1 then M = 0.

The commutation is M psi_p(G) = G psi_r(M). It is Q(i)-linear in M. The program takes M with exponents in a window
[-B, B], B one more than the bound, writes the system over Q (each coefficient x + iy as two unknowns), and
computes its rank by exact elimination.

Pinned, all exact:
  A  positive control: for p = r the twist itself commutes, so the solution space contains G and is not zero;
  B  for every case tested with (p + 1)|a| < r - 1 the solution space is zero;
  C  in every case tested, zero or not, no solution has an exponent beyond the bound of the lemma (the window is
     one larger than the bound and the extra coefficients vanish on the whole solution space);
  D  the exponents of Theorem 13.5.1 with p = 2: for r = 5, 38, 47, 59, 101 and each a tested, the dimension of the
     solution space over Q(i), and for a nonzero solution space the determinant and the value at s = 1 of each
     basis element;
  E  (added after the first run) a second positive control, p = r^2, where the second iterate commutes; and the
     odd primes p = 3, 7, 11, 13 for r = 5, 38, 47, 59.
"""
import sys
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from section_13_5_library_the_cyclotomic_fields_and_the_laurent_ring_of_the_torus import Lau, mmul, mmap, mdet, third_turns, D

CHECKS = FAILS = 0


def ok(cond, msg):
    global CHECKS, FAILS
    CHECKS += 1
    if not cond:
        FAILS += 1
        print("  FAIL:", msg)


def defect(M, F, a, r, p):
    """M psi_p(G) - G psi_r(M) for G = F diag(s^-a, s^a)."""
    G = mmul(F, D(a))
    L = mmul(M, mmap(lambda x: x.psi(p), G))
    R = mmul(G, mmap(lambda x: x.psi(r), M))
    return [[L[i][j] - R[i][j] for j in range(2)] for i in range(2)]


def unknowns(B):
    return [(e, j, k, c) for e in range(-B, B + 1) for j in range(2) for k in range(2) for c in range(2)]


def unit_matrix(e, j, k, c):
    x = Lau({(e, c): Fr(1)})                                   # s^e or i s^e
    return [[x if (jj, kk) == (j, k) else Lau() for kk in range(2)] for jj in range(2)]


def solve(F, a, r, p, B):
    """A basis over Q of the solutions with exponents in [-B, B]; each as a dict unknown -> Fraction."""
    U = unknowns(B)
    cols = []
    rows_index = {}
    for u in U:
        Dm = defect(unit_matrix(*u), F, a, r, p)
        col = {}
        for jj in range(2):
            for kk in range(2):
                for key, v in Dm[jj][kk].d.items():
                    col[rows_index.setdefault((jj, kk) + key, len(rows_index))] = v
        cols.append(col)
    n = len(U)
    rows = [dict() for _ in range(len(rows_index))]
    for c, col in enumerate(cols):
        for ri, v in col.items():
            rows[ri][c] = v
    pivots = {}                                                 # column -> reduced row
    for row in rows:
        row = dict(row)
        while row:
            c = min(row)
            if c in pivots:
                f = row[c]
                for cc, v in pivots[c].items():
                    nv = row.get(cc, 0) - f * v
                    if nv:
                        row[cc] = nv
                    else:
                        row.pop(cc, None)
            else:
                f = row[c]
                pivots[c] = {cc: v / f for cc, v in row.items()}
                break
    free = [c for c in range(n) if c not in pivots]
    basis = []
    for fcol in free:                                           # back substitution, pivots in decreasing order
        x = {fcol: Fr(1)}
        for c in sorted(pivots, reverse=True):
            s = sum(v * x.get(cc, 0) for cc, v in pivots[c].items() if cc != c)
            if s:
                x[c] = -s
        basis.append({U[c]: v for c, v in x.items() if v})
    return basis


def as_matrix(sol):
    M = [[Lau(), Lau()], [Lau(), Lau()]]
    for (e, j, k, c), v in sol.items():
        M[j][k] = M[j][k] + Lau({(e, c): v})
    return M


def run(F, a, r, p):
    bound = (p + 1) * abs(a) // (r - 1)
    basis = solve(F, a, r, p, bound + 1)
    for sol in basis:
        Dm = defect(as_matrix(sol), F, a, r, p)
        ok(all(Dm[i][j].iszero() for i in range(2) for j in range(2)), "a computed solution commutes")
        ok(all(abs(e) <= bound for (e, j, k, c) in sol), f"exponents within the bound, r={r} p={p} a={a}")
    ok(len(basis) % 2 == 0, "the dimension over Q is even")
    return len(basis) // 2, basis


lifts = third_turns()
F0 = lifts[0][1]

print("Part A. Positive control: for p = r the twist itself commutes")
for r in (2, 3, 5):
    for a in (1, 2):
        dim, basis = run(F0, a, r, r)
        ok(dim >= 1, f"r = p = {r}, a = {a}: the solution space contains G")
        print(f"  r = p = {r}, a = {a}: dimension over Q(i) = {dim}")

print("Part B. No nonzero solution when (p + 1)|a| < r - 1")
nB = 0
for r in (5, 8, 11, 38, 47):
    for p in (2, 3, 5, 7):
        for a in (1, -1, 2, 4, 5):
            if (p + 1) * abs(a) < r - 1:
                for name, F in (lifts[0], lifts[5], lifts[10]):
                    dim, _ = run(F, a, r, p)
                    ok(dim == 0, f"r={r} p={p} a={a} lift {name}: dimension {dim}")
                    nB += 1
print(f"  {nB} cases with (p + 1)|a| < r - 1: the solution space is zero in each")

print("Part D. The exponents of Theorem 13.5.1 with p = 2")


def zero_at_one(M):
    """Whether M(1) = 0: at s = 1 each entry is the sum of its coefficients, separately for 1 and i."""
    return all(sum(v for (e, c), v in M[j][k].d.items() if c == cc) == 0
               for j in range(2) for k in range(2) for cc in range(2))


nonzero_cases = []
for r in (5, 38, 47, 59, 101):
    line = []
    for a in (1, 2, 4, 5, 8, 10, 11, 13, 16, 17, 19, 20):
        dims = set()
        for name, F in (lifts[0], lifts[5], lifts[10], lifts[15]):
            dim, basis = run(F, a, r, 2)
            dims.add(dim)
            if dim:
                for sol in basis:
                    M = as_matrix(sol)
                    d = mdet(M)
                    nonzero_cases.append((r, a, name, dim, len(d.d), zero_at_one(M)))
                    if a % 2 and r % 2:
                        ok(zero_at_one(M), f"r={r} a={a}: Lemma 13.5.3 asks M(1) = 0 for r and a odd")
        line.append(f"a={a}:{sorted(dims)}")
    print(f"  r = {r}: dimension over Q(i) for four lifts: " + "  ".join(line))
print(f"  cases with a nonzero solution space: {len(set(c[:3] for c in nonzero_cases))}")
for r, a, name, dim, nterms, z in nonzero_cases[:24]:
    print(f"    r={r} a={a} lift {name}: dimension {dim}; a basis element has det with {nterms} terms"
          f" (a unit needs exactly 1); M(1) = 0: {z}")

print("Part E (added after the first run). Odd primes p, and the iterates as a second positive control")
for r, p in ((2, 4), (3, 9), (5, 25)):
    dim, basis = run(F0, 1, r, p)
    ok(dim >= 1, f"p = r^2 = {p}: the second iterate commutes")
    print(f"  r = {r}, p = r^2 = {p}, a = 1: dimension over Q(i) = {dim} (the second iterate is a solution)")
for r in (5, 38, 47, 59):
    line = []
    for p in (3, 7, 11, 13):
        dims = set()
        for a in (1, 2, 4, 5):
            for name, F in (lifts[0], lifts[10]):
                dim, basis = run(F, a, r, p)
                dims.add(dim)
        line.append(f"p={p}:{sorted(dims)}")
    print(f"  r = {r}, a in (1, 2, 4, 5), two lifts: dimension over Q(i): " + "  ".join(line))

print(f"checks: {CHECKS}, failures: {FAILS}")
sys.exit(1 if FAILS else 0)
