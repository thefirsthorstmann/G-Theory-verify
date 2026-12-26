"""Level 8: the cases of Proposition 13.4.2 written line by line, each line checked
(25 December 2026; Proposition 13.4.22: the sign cases at 8 written out in place of the exact check alone).

Builds on Step 1 of the proof of Theorem 7.3: with theta_j = pi m_j / 8 and
theta+-_r = theta_r +- theta_(r+3),
  C/8 = c+1 c+2 c-3 + c+1 c-2 c+3 + c-1 c+2 c+3 - c-1 c-2 c-3,
  S/(-8 eps) = s+1 s+2 s+3 + s+1 s-2 s-3 - s-1 s+2 s-3 + s-1 s-2 s+3,
(c = cos, s = sin): the cosine patterns are the four with an odd number of minus signs, with sign - only at
(-,-,-); the sine patterns the four with an even number, with sign - only at (-,+,-).  The kinds E, H, K, L of an
axis are m_(r+3) = m_r, m_r + 4, -m_r, 4 - m_r (mod 8), represented exactly by these integers (another
representative changes the sign of one letter, so of T, C and S together).

Pinned, all exact (arithmetic in Q(sqrt 2) with rational coordinates; the word itself by section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates.py):
- the table of the four values per axis, with g = sqrt(2)/2, c = +1 for m = +-1 and -1 for m = +-3 (mod 8),
  d = +1 for m = 1, 3 and -1 for m = 5, 7 (mod 8):
     E: cos+ = g c, cos- = 1, sin+ = g d, sin- = 0        K: cos+ = 1, cos- = g c, sin+ = 0, sin- = g d
     H: cos+ = -g d, cos- = 0, sin+ = g c, sin- = -1     L: cos+ = 0, cos- = g d, sin+ = 1, sin- = -g c;
- the four cases, on all 64 assignments of kinds and all 64 residues (4,096 in all):
  (i) three axes of cosine type: C != 0; S = 0 exactly when #K is odd;
  (ii) three axes of sine type: S != 0; C = 0 exactly when #L is even;
  (iii) two of cosine type, r and s, one of sine type: S != 0; C = 0 exactly when #E + #L is even and
        xi_r = -xi_s; C is then +-4 (xi_r + xi_s) times a unit sign... in units: C = 8 g X (sigma1 c_r + sigma2 c_s);
  (iv) one of cosine type, two of sine type, s and t: C != 0; S = 0 exactly when #E + #L is even and xi_s = -xi_t;
- the sign identity of case (iv): sign(q1) sign(q2) = u_s u_t eta_s eta_t in all twelve position cases, with
  u = (1, -1, 1), eta = +1 for H and -1 for L;
- C = 0 and S = 0 read from the table agree with the exact C and S of the word on all 4,096 tuples of units
  modulo 8, and the rule of Proposition 13.4.2 agrees with "S = 0 or C = 0" on all of them.
"""
import itertools
from fractions import Fraction as Fr
import numpy as np
from section_13_4_library_the_trace_and_its_cosine_and_sine_parts_in_exact_coordinates import coords

ok = True


class Q2:
    """a + b sqrt 2 with rational a, b."""
    def __init__(self, a, b=0):
        self.a, self.b = Fr(a), Fr(b)
    def __add__(self, o):
        return Q2(self.a + o.a, self.b + o.b)
    def __sub__(self, o):
        return Q2(self.a - o.a, self.b - o.b)
    def __mul__(self, o):
        return Q2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)
    def scale(self, k):
        return Q2(self.a * k, self.b * k)
    def iszero(self):
        return self.a == 0 and self.b == 0
    def __eq__(self, o):
        return self.a == o.a and self.b == o.b
    def norm(self):
        return self.a * self.a - 2 * self.b * self.b


ZERO, ONE = Q2(0), Q2(1)
G = Q2(0, Fr(1, 2))   # sqrt(2)/2


def cos_pi8(k):
    """cos(pi k / 8) for k = 0 mod 2 (multiples of pi/4), exact in Q(sqrt 2)."""
    k %= 16
    assert k % 2 == 0
    table = {0: ONE, 2: G, 4: ZERO, 6: G.scale(-1), 8: ONE.scale(-1), 10: G.scale(-1), 12: ZERO, 14: G}
    return table[k]


def sin_pi8(k):
    return cos_pi8(k - 4)


def cfun(m):
    return 1 if m % 8 in (1, 7) else -1


def dfun(m):
    return 1 if m % 8 in (1, 3) else -1


REP = {'E': lambda m: m, 'H': lambda m: m + 4, 'K': lambda m: -m, 'L': lambda m: 4 - m}
TYPE = {'E': 'cos', 'K': 'cos', 'H': 'sin', 'L': 'sin'}
GEN = {'E': '+', 'H': '+', 'K': '-', 'L': '-'}


def axis_values(kind, m):
    m3 = REP[kind](m)
    tp, tm = m + m3, m - m3                      # theta+- = pi (m +- m3) / 8
    return {('c', '+'): cos_pi8(tp), ('c', '-'): cos_pi8(tm), ('s', '+'): sin_pi8(tp), ('s', '-'): sin_pi8(tm)}


# the table
tab_ok = True
for m in (1, 3, 5, 7):
    c, d = cfun(m), dfun(m)
    expect = {
        'E': (G.scale(c), ONE, G.scale(d), ZERO),
        'K': (ONE, G.scale(c), ZERO, G.scale(d)),
        'H': (G.scale(-d), ZERO, G.scale(c), ONE.scale(-1)),
        'L': (ZERO, G.scale(d), ONE, G.scale(-c)),
    }
    for kind in 'EKHL':
        v = axis_values(kind, m)
        got = (v[('c', '+')], v[('c', '-')], v[('s', '+')], v[('s', '-')])
        tab_ok &= all(x == y for x, y in zip(got, expect[kind]))
ok &= tab_ok
print("the table of the four values per axis:", tab_ok)

CPAT = {('+', '+', '-'): 1, ('+', '-', '+'): 1, ('-', '+', '+'): 1, ('-', '-', '-'): -1}
SPAT = {('+', '+', '+'): 1, ('+', '-', '-'): 1, ('-', '+', '-'): -1, ('-', '-', '+'): 1}
U = (1, -1, 1)


def parts(kinds, ms):
    vals = [axis_values(k, m) for k, m in zip(kinds, ms)]
    C = ZERO
    S = ZERO
    for pat, sg in CPAT.items():
        term = ONE
        for r in range(3):
            term = term * vals[r][('c', pat[r])]
        C = C + term.scale(sg)
    for pat, sg in SPAT.items():
        term = ONE
        for r in range(3):
            term = term * vals[r][('s', pat[r])]
        S = S + term.scale(sg)
    return C, S          # C/8 and S/(-8 eps)


def xi(kind, m, r):
    c = cfun(m)
    return {'E': c, 'K': -c, 'H': -U[r] * c, 'L': U[r] * c}[kind]


case_ok = {'i': True, 'ii': True, 'iii': True, 'iv': True}
count = {'i': 0, 'ii': 0, 'iii': 0, 'iv': 0}
rule_vs_parts = True
for kinds in itertools.product('EKHL', repeat=3):
    ncos = sum(1 for k in kinds if TYPE[k] == 'cos')
    nE = kinds.count('E'); nK = kinds.count('K'); nL = kinds.count('L')
    for ms in itertools.product((1, 3, 5, 7), repeat=3):
        C, S = parts(kinds, ms)
        xis = [xi(k, m, r) for r, (k, m) in enumerate(zip(kinds, ms))]
        if ncos == 3:
            count['i'] += 1
            case_ok['i'] &= (not C.iszero()) and (S.iszero() == (nK % 2 == 1))
        elif ncos == 0:
            count['ii'] += 1
            case_ok['ii'] &= (not S.iszero()) and (C.iszero() == (nL % 2 == 0))
        elif ncos == 2:
            count['iii'] += 1
            r, s = [i for i in range(3) if TYPE[kinds[i]] == 'cos']
            expect_zero = ((nE + nL) % 2 == 0) and xis[r] == -xis[s]
            case_ok['iii'] &= (not S.iszero()) and (C.iszero() == expect_zero)
        else:
            count['iv'] += 1
            s_, t_ = [i for i in range(3) if TYPE[kinds[i]] == 'sin']
            expect_zero = ((nE + nL) % 2 == 0) and xis[s_] == -xis[t_]
            case_ok['iv'] &= (not C.iszero()) and (S.iszero() == expect_zero)
        # Proposition 13.4.2's rule
        if ncos in (0, 3):
            rule = (nE + nL) % 2 == 0
        else:
            two = 'cos' if ncos == 2 else 'sin'
            a, b = [i for i in range(3) if TYPE[kinds[i]] == two]
            rule = ((nE + nL) % 2 == 0) and xis[a] == -xis[b]
        rule_vs_parts &= rule == (C.iszero() or S.iszero())
for k in ('i', 'ii', 'iii', 'iv'):
    print(f"case ({k}): {count[k]} assignments of kinds and residues, the stated outcome on every one: {case_ok[k]}")
    ok &= case_ok[k]
print("Proposition 13.4.2's rule equals 'S = 0 or C = 0' read from the table, on all 4,096:", rule_vs_parts)
ok &= rule_vs_parts

# the sign identity of case (iv) in its twelve position cases
spec = {'E': '-', 'H': '-', 'K': '+', 'L': '+'}
eta = {'H': 1, 'L': -1}
ident_ok = True
ncases = 0
for rpos in range(3):
    others = [i for i in range(3) if i != rpos]
    for rk in 'EK':
        for sk, tk in itertools.product('HL', repeat=2):
            kinds = [None] * 3
            kinds[rpos] = rk
            kinds[others[0]], kinds[others[1]] = sk, tk
            nE = kinds.count('E'); nL = kinds.count('L')
            if (nE + nL) % 2:
                continue
            ncases += 1
            s_, t_ = others
            q1 = [None] * 3; q2 = [None] * 3
            q1[rpos] = q2[rpos] = GEN[rk]
            q1[s_], q1[t_] = GEN[sk], spec[tk]
            q2[s_], q2[t_] = spec[sk], GEN[tk]
            lhs = SPAT[tuple(q1)] * SPAT[tuple(q2)]
            rhs = U[s_] * U[t_] * eta[sk] * eta[tk]
            ident_ok &= (lhs == rhs)
print(f"case (iv): sign(q1) sign(q2) = u_s u_t eta_s eta_t in all {ncases} position cases with #E + #L even: {ident_ok}")
ok &= ident_ok and ncases == 12

# the table against the word itself: zero tests of the exact C and S on all 4,096 tuples of units modulo 8
KIND_OF = {}
for m in (1, 3, 5, 7):
    for kind in 'EKHL':
        KIND_OF[(m, REP[kind](m) % 8)] = kind
tuples = list(itertools.product((1, 3, 5, 7), repeat=6))
Mt = np.array(tuples, dtype=np.int64)
Cx = coords(Mt, 8, part='C')
Sx = coords(Mt, 8, part='S')
agree = True
for i, m in enumerate(tuples):
    kinds = [KIND_OF[(m[r], m[r + 3])] for r in range(3)]
    C, S = parts(kinds, m[:3])
    agree &= (C.iszero() == bool(np.all(Cx[i] == 0))) and (S.iszero() == bool(np.all(Sx[i] == 0)))
print("C = 0 and S = 0 from the table agree with the exact word on all 4,096 tuples:", agree)
ok &= agree
print("ALL HOLD:", ok)
