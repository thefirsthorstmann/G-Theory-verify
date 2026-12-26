"""section_13_4_necessity_at_36_the_equation_in_sixth_roots_of_unity.py -- necessity at level 36 (n = 9), 24 December 2026.

Builds on: Proposition 13.4.3 and the paragraph after it; section_13_4_lemma_13_4_4_the_parity_condition.py; the
paragraph "Necessity at 36 is an equation in sixth roots of unity" of subsection 13.4 (the proofs by hand).

Pinned, all exact (arithmetic in Z[omega], omega = exp(2 pi i/3), elements a + b omega):
  - (Lemma 9.1) write beta_k = eps_k (1 + 3 t_k), t_k in Z/3, s_k = (-1)^(L_k) with L as in Proposition 13.4.3's tails
    and the flips; z_k = s_k omega^(t_k), a sixth root of unity.  A two-axis word at n = 9 closes exactly when
        (E9)   Z + omega E4 = 0,   Z = z_1 + ... + z_6,   E4 = sum over k < l of (-1)^[k,l adjacent] prod_(m != k,l) z_m.
    The equivalence is proved by hand; here it is checked on every word of every tail (46,656 x 4) against the enumerated sets,
    as a check of the derivation and not as part of the proof.
  - (Lemma 9.2, modulo 1 - omega) (E9) forces the minus signs of s to be: none; one place; two adjacent places;
    the three odd or the three even places; all six.  Checked over all 64 sign vectors, by the formula in
    (a, b) = (number of minus signs, number of sign changes) and directly.
  - (Lemma 3, parity) t has two places of each value, or five places of one value a and one of a - 1.
  - (Proposition 9.3, by hand) for s = all plus and s = all minus: (E9) holds exactly when t has two places of
    each value and the six sums t_k + t_(k+1) around the hexagon take each value twice: 36 vectors t each.
  - (Lemma 9.4, the residual check) for the other admitted sign vectors, the t satisfying (E9) among the 108
    parity-allowed t; the totals are 36 (tail I), 81 (Ga), 81 (Gb), 72 (Gc) solutions z, four words each,
    which are the enumerated C_G(9): 144, 324, 324, 288.

READING, open (may or may not be physics in terms of our current understanding): none is offered here.
"""
import sys, os, itertools, random, cmath
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights import units, T_float, TAILS
from collections import Counter, defaultdict

n = 9
OP4 = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'section_13_4_the_closing_two_axis_words_at_the_odd_levels')
LTAIL = {'I': (0, 0, 0, 0, 0, 0), 'Ga': (1, 0, 0, 0, 0, 0), 'Gb': (0, 0, 0, 0, 0, 1), 'Gc': (1, 0, 0, 0, 0, 1)}


def load(t):
    return {tuple(map(int, l.split())) for l in open(os.path.join(OP4, 'C_%s_%d.txt' % (t, n))) if l.strip()}


# Z[omega]: (a, b) = a + b omega, omega^2 = -1 - omega
def add(x, y): return (x[0] + y[0], x[1] + y[1])
def mul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0] - x[1] * y[1])
def neg(x): return (-x[0], -x[1])
OMEGA_POW = [(1, 0), (0, 1), (-1, -1)]
ZERO = (0, 0)


def adjacent(k, l):
    return (l - k) % 6 in (1, 5)


def E9(z):
    Z = ZERO
    for v in z:
        Z = add(Z, v)
    E4 = ZERO
    for k, l in itertools.combinations(range(6), 2):
        p = (1, 0)
        for m in range(6):
            if m != k and m != l:
                p = mul(p, z[m])
        E4 = add(E4, neg(p) if adjacent(k, l) else p)
    return add(Z, mul(OMEGA_POW[1], E4))


def tail_of_signs(s):
    odd = sum(1 for k in (0, 2, 4) if s[k] == -1) % 2
    even = sum(1 for k in (1, 3, 5) if s[k] == -1) % 2
    return {(0, 0): 'I', (1, 0): 'Ga', (0, 1): 'Gb', (1, 1): 'Gc'}[(odd, even)]


def to_ts(beta, tail):
    L = list(LTAIL[tail])
    t = []
    for k, x in enumerate(beta):
        if x % 3 == 1:
            t.append((x - 1) // 3)
        else:
            t.append(((-x) % n - 1) // 3)
            L[(k - 1) % 6] ^= 1
            L[(k + 1) % 6] ^= 1
    return tuple(t), tuple((-1) ** l for l in L)


def zvec(t, s):
    return [OMEGA_POW[tt] if ss == 1 else neg(OMEGA_POW[tt]) for tt, ss in zip(t, s)]


def parity_allowed_t():
    out = []
    for t in itertools.product(range(3), repeat=6):
        c = Counter(t)
        if all(c[v] == 2 for v in range(3)):
            out.append(t)
        elif any(c[a] == 5 and c[(a - 1) % 3] == 1 for a in range(3)):
            out.append(t)
    return out


def shape(s):
    a = sum(1 for x in s if x == -1)
    b = sum(1 for k in range(6) if s[k] != s[(k + 1) % 6])
    return a, b


def main():
    out = []
    pr = out.append
    # 1. (E9) against the enumerated sets, every word (a check of the derivation)
    for tail in ('I', 'Ga', 'Gb', 'Gc'):
        C = load(tail)
        agree = 0
        for beta in itertools.product(units(n), repeat=6):
            t, s = to_ts(beta, tail)
            assert tail_of_signs(s) == tail
            if (E9(zvec(t, s)) == ZERO) == (beta in C):
                agree += 1
        pr("Lemma 9.1, tail %-2s: (E9) agrees with the enumerated closing set on %d of %d words" % (tail, agree, 6 ** 6))
        assert agree == 6 ** 6
    pr("")
    # 2. Lemma 9.2: the condition modulo 1 - omega on the signs
    allowed_signs = []
    for s in itertools.product((1, -1), repeat=6):
        P = 1
        for x in s:
            P *= x
        direct = sum(s) + P * sum((-1 if adjacent(k, l) else 1) * s[k] * s[l]
                                  for k, l in itertools.combinations(range(6), 2))
        a, b = shape(s)
        formula = (6 - 2 * a) + (-1) ** a * (((6 - 2 * a) ** 2 - 6) // 2 - 2 * (6 - 2 * b))
        assert direct == formula
        if direct % 3 == 0:
            allowed_signs.append(s)
    shapes = Counter(shape(s) for s in allowed_signs)
    pr("Lemma 9.2: sign vectors with Z + omega E4 = 0 mod (1 - omega): %d; (minus signs, sign changes): %s"
       % (len(allowed_signs), dict(sorted(shapes.items()))))
    pr("    by tail: %s" % dict(Counter(tail_of_signs(s) for s in allowed_signs)))
    pr("")
    # 3. the parity-allowed t
    PT = parity_allowed_t()
    pr("Lemma 3 at n = 9: parity-allowed t: %d (90 with two of each value, 18 of the form five a's and one a - 1)" % len(PT))
    pr("")
    # 4. Proposition 9.3: s = all plus, all minus
    def equidistributed_adjacent(t):
        c = Counter((t[k] + t[(k + 1) % 6]) % 3 for k in range(6))
        return all(c[v] == 2 for v in range(3))
    for s in ((1,) * 6, (-1,) * 6):
        sol = [t for t in PT if E9(zvec(t, s)) == ZERO]
        pred = [t for t in PT if sorted(Counter(t).values()) == [2, 2, 2] and equidistributed_adjacent(t)]
        pr("Proposition 9.3, s = %s: solutions %d; predicted by hand (two of each value, adjacent sums"
           " equidistributed) %d; equal: %s" % ('+' * 6 if s[0] == 1 else '-' * 6, len(sol), len(pred), sol == pred))
        assert sol == pred
        # the (5,1) values computed by hand: tail I gives 6 omega^(a-1) ... ; record the values
        vals = Counter(E9(zvec(t, s)) for t in PT if sorted(Counter(t).values()) == [1, 5])
        pr("    on the 18 t of type (5,1): values of Z + omega E4 = %s (never 0)" % dict(vals))
    pr("")
    # 4b. the reductions used in the proofs by hand (of the paragraph on necessity at 36), checked on all 108 x 64 pairs (t, s)
    def conj(x):
        return (x[0] - x[1], -x[1])
    def wp(e):
        return OMEGA_POW[e % 3]
    bad = Counter()
    for t in PT:
        two = sorted(Counter(t).values()) == [2, 2, 2]
        for s in itertools.product((1, -1), repeat=6):
            z = zvec(t, s)
            E = E9(z)
            Pz = (1, 0)
            for v in z:
                Pz = mul(Pz, v)
            Z = ZERO
            for v in z:
                Z = add(Z, v)
            Z0 = ZERO
            for tt in t:
                Z0 = add(Z0, wp(tt))
            N = ZERO
            for k in range(6):
                term = wp(-(t[k] + t[(k + 1) % 6]))
                N = add(N, term if s[k] * s[(k + 1) % 6] == 1 else neg(term))
            Zb = conj(Z)
            inner = add(add(mul(Zb, Zb), neg(Z0)), mul((-4, 0), N))
            rhs = add(mul((2, 0), Z), mul(mul(OMEGA_POW[1], Pz), inner))
            if rhs != mul((2, 0), E):
                bad['the identity 2(Z + omega E4) = 2Z + omega P (conj(Z)^2 - Z0 - 4N)'] += 1
            a, b = shape(s)
            M = [k for k in range(6) if s[k] == -1]
            closes = (E == ZERO)
            if two and (a, b) in ((0, 0), (6, 0)):
                N0 = ZERO
                for k in range(6):
                    N0 = add(N0, wp(-(t[k] + t[(k + 1) % 6])))
                if closes != (N0 == ZERO):
                    bad['all plus or all minus, two of each: closes iff N0 = 0'] += 1
            if two and (a, b) == (1, 2):
                al = t[M[0]]
                if closes != (N == neg(wp(al + 1))):
                    bad['one minus, two of each: closes iff N = -omega^(alpha+1)'] += 1
            if two and (a, b) == (2, 2):
                al, ga = t[M[0]], t[M[1]]
                de = (-(al + ga)) % 3
                pred = (al != ga) and (N == neg(wp(de + 1)))
                if closes != pred:
                    bad['adjacent pair, two of each: closes iff alpha != gamma and N = -omega^(delta+1)'] += 1
            if two and (a, b) == (3, 6):
                odd_t = [t[k] for k in M]
                N0 = ZERO
                for k in range(6):
                    N0 = add(N0, wp(-(t[k] + t[(k + 1) % 6])))
                if closes != (len(set(odd_t)) == 3 and N0 == ZERO):
                    bad['alternating, two of each: closes iff the minus places carry distinct t and N0 = 0'] += 1
            if not two and (a, b) in ((0, 0), (6, 0), (2, 2), (3, 6)) and closes:
                bad['five and one: no solution for these sign shapes'] += 1
            if not two and (a, b) == (1, 2):
                c = Counter(t)
                sp = [k for k in range(6) if c[t[k]] == 1][0]
                m = M[0]
                pred = (m != sp) and ((m - sp) % 6 not in (1, 5))
                if closes != pred:
                    bad['five and one, one minus: closes iff the minus place is neither the odd place nor next to it'] += 1
    pr("reductions of Section 4 checked on all 108 x 64 pairs (t, s): %s"
       % ('all hold' if not bad else dict(bad)))
    assert not bad
    pr("")
    # 5. Lemma 9.4: residual check over the other admitted sign vectors
    total = Counter()
    bytype = defaultdict(Counter)
    sols_all = defaultdict(list)
    for s in allowed_signs:
        tail = tail_of_signs(s)
        for t in PT:
            if E9(zvec(t, s)) == ZERO:
                total[tail] += 1
                kind = 'two of each' if sorted(Counter(t).values()) == [2, 2, 2] else 'five and one'
                bytype[(tail, shape(s))][kind] += 1
                sols_all[tail].append((t, s))
    for key in sorted(bytype):
        pr("Lemma 9.4: tail %-2s, signs (minus, changes) = %s: solutions %s" % (key[0], key[1], dict(bytype[key])))
    pr("totals of solutions z: %s" % dict(total))
    pr("")
    # 6. canonical classes under the dihedral group and the shift t -> t + c
    def canon(t, s):
        best = None
        for k in range(6):
            for rev in (False, True):
                idx = [(k - i) % 6 for i in range(6)] if rev else [(k + i) % 6 for i in range(6)]
                for c in range(3):
                    key = (tuple((t[i] + c) % 3 for i in idx), tuple(s[i] for i in idx))
                    if best is None or key < best:
                        best = key
        return best
    for tail in ('I', 'Ga', 'Gb', 'Gc'):
        cl = Counter(canon(t, s) for t, s in sols_all[tail])
        pr("classes, tail %-2s:" % tail)
        for (t, s), c in sorted(cl.items()):
            pr("    t = %s   s = %s   solutions in tail %s: %d" % (t, ''.join('+' if x == 1 else '-' for x in s), tail, c))
    pr("")
    # 7. back to words, against the enumerated sets (each z has four words: the kernel of the flip map)
    for tail in ('I', 'Ga', 'Gb', 'Gc'):
        sol = set(sols_all[tail])
        words = set()
        for beta in itertools.product(units(n), repeat=6):
            if to_ts(beta, tail) in sol:
                words.add(beta)
        C = load(tail)
        pr("tail %-2s: words from the solutions: %d; the enumerated C_%s(9): %d; equal: %s" % (tail, len(words), tail, len(C), words == C))
        assert words == C
    pr("all checks passed")
    return out


if __name__ == '__main__':
    print("\n".join(main()))
