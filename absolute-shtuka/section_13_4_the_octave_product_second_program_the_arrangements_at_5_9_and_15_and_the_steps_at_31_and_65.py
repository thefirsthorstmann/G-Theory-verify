"""Own code. (1) For n = 5, 9, 15 and the multisets of Propositions 13.4.43g-13.4.43i,
the closing sign data per placement by arrangement, with F reduced exactly: F rational -> its value;
at 5 an irrational closing F is written a*sqrt5 with sqrt5 = z + z^4 - z^2 - z^3; at 9 and 15 F^2 is printed.
(2) At 31: the group V of sign vectors ((-1)^n(x,J'))_{x in R} for the 20 three-sets R, and whether V u -V is
all 8 vectors. (3) At 65: the exact inequalities of the hand proof, with Fractions."""
from itertools import combinations, permutations, product
from collections import Counter, defaultdict
from fractions import Fraction as Fr
import sympy

x = sympy.symbols('x')
EDG = {frozenset((k, (k + 1) % 6)) for k in range(6)}
JS = [frozenset(c) for r in range(7) for c in combinations(range(6), r)]
def E(J): return sum(1 for e in EDG if e <= J)
def sgn(J, d):
    v = (-1) ** E(J)
    for k in J: v *= d[k]
    return v
def tail(d):
    return {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[(d[0]*d[2]*d[4], d[1]*d[3]*d[5])]
def arr(R):
    R = frozenset(R); e = sum(1 for f in EDG if f <= R)
    return {0: 'alternate', 2: 'consecutive', 1: 'edge+apart'}[e]
def Fpoly(t, d, n):
    c = Counter()
    for J in JS:
        c[(sum(t[k] for k in range(6) if k not in J) - sum(t[k] for k in J)) % n] += sgn(J, d)
    return sum(v * x ** r for r, v in c.items())
def red(p, n):
    return sympy.Poly(sympy.rem(sympy.expand(p), sympy.cyclotomic_poly(n, x), x), x)
def const(P):
    cs = P.all_coeffs()
    return int(cs[-1]) if all(c == 0 for c in cs[:-1]) else None

def table(n, ms, sq5=False):
    out = defaultdict(Counter)
    for t in sorted(set(permutations(ms))):
        cls = sorted(set(t)); 
        key = ''
        if len(cls) == 2:
            R = [k for k in range(6) if t[k] == cls[0]]
            key = arr(R) if len(R) == 3 else f'block {len(R)}'
        for d in product((1, -1), repeat=6):
            F = Fpoly(t, d, n)
            F2 = const(red(F * F, n))
            if F2 is None: continue
            v = const(red(F, n))
            if v is not None: lab = f'F={v}'
            elif sq5:
                w = const(red(F * (x + x**4 - x**2 - x**3), n)); lab = f'F={Fr(w,5)}*sqrt5'
            else: lab = f'F^2={F2}'
            out[key][(tail(d), lab)] += 1
    for k in sorted(out):
        print(f'   n={n} {ms} {k}:', dict(sorted(out[k].items())))

table(5, (1, 1, 1, 2, 2, 2), sq5=True)
table(5, (1, 1, 1, 1, 1, 1), sq5=True)
table(9, (1, 1, 1, 1, 1, 2))
table(15, (1, 1, 1, 4, 4, 4))

print('31: V for the three kinds of R')
for R in combinations(range(6), 3):
    S = [k for k in range(6) if k not in R]
    V = set()
    for r in range(4):
        for Jp in combinations(S, r):
            V.add(tuple((-1) ** sum(1 for y in Jp if frozenset((xx, y)) in EDG) for xx in R))
    full = V | {tuple(-a for a in v) for v in V}
    print('  ', [k + 1 for k in R], arr(R), 'size V', len(V), 'V u -V all 8:', len(full) == 8)

print('65: exact steps')
print('   4*(16/13)^2 =', 4 * Fr(16, 13) ** 2, '< 7:', 4 * Fr(16, 13) ** 2 < 7)
print('   12*(16/5)^2 =', 12 * Fr(16, 5) ** 2, '< 123:', 12 * Fr(16, 5) ** 2 < 123)
sols = [(a, b) for a in (0, 2, -2, 4, -4) for b in range(-12, 13, 2) if 13 * a + 5 * b in (16, -16, 0)]
print('   13 S5 + 5 S13 in {16,-16,0}:', sols)
print('   25*140 + 40*4 + 12*16 =', 25 * 140 + 40 * 4 + 12 * 16, ' vs 12*256 =', 12 * 256)
