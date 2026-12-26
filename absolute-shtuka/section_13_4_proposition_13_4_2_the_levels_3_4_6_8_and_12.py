"""section_13_4_proposition_13_4_2_the_levels_3_4_6_8_and_12.py -- the closing six-tuples at the levels 3, 4, 6, 8 and 12, by hand, checked exactly.

Written 23 December 2026 for Open problem 4 of "The Absolute Shtuka on Discrete Terms", version 7.

The axis form (Step 1 of the proof of Theorem 7.3, sense eps = -1 of the turning unit F0): with
A_r = m_r + m_(r+3), B_r = m_r - m_(r+3) for r = 1, 2, 3 (integers, from the representatives
1..N-1), c(x) = 2 cos(pi x / N) and s(x) = 2 sin(pi x / N),

    T = C + S ,
    C = c(A1)c(A2)c(B3) + c(A1)c(B2)c(A3) + c(B1)c(A2)c(A3) - c(B1)c(B2)c(B3) ,
    S = s(A1)s(A2)s(A3) + s(A1)s(B2)s(B3) - s(B1)s(A2)s(B3) + s(B1)s(B2)s(A3) .

At the five levels every value c(x), s(x) lies in Q(sqrt d), d = 3 at 3, 6, 12 and d = 2 at 4, 8; this
module computes C and S exactly there (values of 2 cos and 2 sin taken from sympy's exact radicals and
converted to a + b sqrt d with rational a, b), checks T^2 against the independent exact decision
section_13_4_library_the_exact_decision_of_closing_in_cyclotomic_integers.py.kappa_exact (64 roots of unity reduced modulo Phi_4N), and checks each hand-stated criterion
of Proposition 13.4.2 against every tuple and against the recorded closing lists of the archive.

Pinned, all exact, for every one of the phi(N)^6 tuples:
  * T computed from the axis form equals 8 tr W up to sign: T^2 = kappa_exact(m) whenever kappa is whole,
    and T^2 is irrational exactly when kappa_exact returns None;
  * levels 3 and 6: closes iff m1...m6 = -1 (mod N); T = -11 or 11 when all three axes are complements
    (kappa 121) and T = +-5 when exactly one is (kappa 25);
  * level 4: every tuple closes; |T| = 16 exactly in the cases of Theorem B.3, T = 0 otherwise;
  * level 8: the kind rule of Theorem B.4 (kinds E, H, K, L; the parity of #E + #L; the sign rule);
  * level 12: every tuple closes, T in Z when sigma_pi is odd and T in sqrt(3) Z when it is even.
"""
import itertools, os, sys
from fractions import Fraction
from collections import Counter
import sympy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_4_library_the_exact_decision_of_closing_in_cyclotomic_integers import units, kappa_exact

ARCH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                    "data",
                    "closing_words")


class Q:
    """a + b sqrt(d), a and b rational."""
    __slots__ = ('a', 'b', 'd')

    def __init__(self, a, b, d):
        self.a, self.b, self.d = Fraction(a), Fraction(b), d

    def __add__(self, o): return Q(self.a + o.a, self.b + o.b, self.d)
    def __sub__(self, o): return Q(self.a - o.a, self.b - o.b, self.d)
    def __mul__(self, o): return Q(self.a * o.a + self.d * self.b * o.b, self.a * o.b + self.b * o.a, self.d)
    def __eq__(self, o): return self.a == o.a and self.b == o.b
    def __repr__(self): return "%s+%s*sqrt%d" % (self.a, self.b, self.d)


_TAB = {}


def _to_Q(expr, d):
    expr = sympy.nsimplify(sympy.expand(expr))
    r = sympy.sqrt(d)
    b = sympy.expand(expr).coeff(r)
    a = sympy.simplify(expr - b * r)
    assert a.is_rational and b.is_rational, (expr, d)
    return Q(Fraction(int(a.p), int(a.q)), Fraction(int(b.p), int(b.q)), d)


def cs(x, N, d):
    key = (x % (2 * N), N)
    if key not in _TAB:
        t = sympy.pi * key[0] / N
        _TAB[key] = (_to_Q(2 * sympy.cos(t), d), _to_Q(2 * sympy.sin(t), d))
    return _TAB[key]


def T_axis(m, N, d):
    A = [m[r] + m[r + 3] for r in range(3)]
    B = [m[r] - m[r + 3] for r in range(3)]
    cA = [cs(x, N, d)[0] for x in A]; cB = [cs(x, N, d)[0] for x in B]
    sA = [cs(x, N, d)[1] for x in A]; sB = [cs(x, N, d)[1] for x in B]
    C = cA[0] * cA[1] * cB[2] + cA[0] * cB[1] * cA[2] + cB[0] * cA[1] * cA[2] - cB[0] * cB[1] * cB[2]
    S = sA[0] * sA[1] * sA[2] + sA[0] * sB[1] * sB[2] - sB[0] * sA[1] * sB[2] + sB[0] * sB[1] * sA[2]
    return C, S


def recorded(N):
    f = os.path.join(ARCH, "closing_words_at_%03d.txt" % N)
    return set(tuple(map(int, l.split())) for l in open(f) if l.strip())


# ----------------------------------------------------------------------------- the hand criteria

def crit_3_6(m, N):
    p = 1
    for x in m:
        p = p * x % N
    return p == N - 1


def crit_4(m):
    """|T| = 16 or 0 (Theorem B.3).  Returns the predicted |T|."""
    eq = [m[r] == m[r + 3] for r in range(3)]
    q = sum(eq)
    d = 1 if (m[0] * m[1] * m[2]) % 4 == 1 else -1      # chi_4(m1 m2 m3)
    if q == 3:
        return 16 if d == -1 else 0
    if q == 1:
        e = eq.index(True)
        if e == 1:                                        # the equal axis is the middle one
            return 16 if d == -1 else 0
        return 16 if d == 1 else 0
    return 0


U8 = (1, -1, 1)


def kind8(x, y):
    if y == x: return 'E'
    if y == (x + 4) % 8: return 'H'
    if y == (-x) % 8: return 'K'
    if y == (4 - x) % 8: return 'L'
    raise ValueError


def crit_8(m):
    """(closes, predicted kappa or None) by Theorem B.4."""
    kinds = [kind8(m[r], m[r + 3]) for r in range(3)]
    c = [1 if m[r] % 8 in (1, 7) else -1 for r in range(3)]          # sign of cos(pi m_r / 4)
    xi = []
    for r, k in enumerate(kinds):
        xi.append({'E': c[r], 'K': -c[r], 'H': -U8[r] * c[r], 'L': U8[r] * c[r]}[k])
    nE, nL = kinds.count('E'), kinds.count('L')
    tau = kinds.count('H') + kinds.count('L')
    if (nE + nL) % 2 == 1:
        return False, None
    if tau in (0, 3):
        return True, None            # kappa 72 or 200
    sin_type = [r for r, k in enumerate(kinds) if k in 'HL']
    cos_type = [r for r, k in enumerate(kinds) if k in 'EK']
    pair = cos_type if tau == 1 else sin_type
    return xi[pair[0]] == -xi[pair[1]], 8


def crit_8_kappa_all(m):
    """kappa in the cases tau in {0, 3}: 200 when the three xi agree, else 72 (Theorem B.4 (ii))."""
    kinds = [kind8(m[r], m[r + 3]) for r in range(3)]
    c = [1 if m[r] % 8 in (1, 7) else -1 for r in range(3)]
    xi = [{'E': c[r], 'K': -c[r], 'H': -U8[r] * c[r], 'L': U8[r] * c[r]}[k] for r, k in enumerate(kinds)]
    return 200 if len(set(xi)) == 1 else 72


def pi_sum(m):
    return sum(1 for r in range(3) if (m[r] - m[r + 3]) % 4 == 0)


# ----------------------------------------------------------------------------- the check

def check(N):
    d = 2 if N in (4, 8) else 3
    rec = recorded(N)
    closing = set(); kap = Counter(); bad = []
    for m in itertools.product(units(N), repeat=6):
        C, S = T_axis(m, N, d)
        T = C + S
        T2 = T * T
        k = kappa_exact(m, N)
        whole = (T2.b == 0 and T2.a.denominator == 1)
        assert whole == (k is not None), (m, T, k)
        if whole:
            assert int(T2.a) == k, (m, T2, k)
            closing.add(m); kap[k] += 1
        # the hand criteria
        if N in (3, 6):
            assert crit_3_6(m, N) == whole, m
            if whole:
                ncomp = sum(1 for r in range(3) if (m[r] + m[r + 3]) % N == 0)
                assert (ncomp, abs(T.a)) in ((3, 11), (1, 5)) and T.b == 0, (m, T, ncomp)
        elif N == 4:
            assert whole and T.b == 0 and abs(T.a) == crit_4(m), (m, T)
        elif N == 8:
            cl, kk = crit_8(m)
            assert cl == whole, (m, T)
            if whole:
                assert T.a == 0, m                 # never a whole trace
                if kk is None:
                    assert k == crit_8_kappa_all(m), (m, k)
                else:
                    assert k == kk, (m, k)
        elif N == 12:
            assert whole
            sp = pi_sum(m)
            assert (T.b == 0) if sp % 2 == 1 else (T.a == 0 and T.b != 0), (m, T)
    assert closing == rec, (N, len(closing), len(rec))
    return len(closing), dict(sorted(kap.items()))


if __name__ == "__main__":
    for N in (3, 4, 6, 8, 12):
        n, kap = check(N)
        print("level %2d: %4d closing tuples = the recorded list; kappa %s; every hand criterion holds on all %d tuples"
              % (N, n, kap, len(units(N)) ** 6))
