"""section_13_4_necessity_at_20_the_three_and_three_words_by_sign_polynomials.py -- the three-and-three words at level 20 decided by hand:
the class sums as sign polynomials on the three shapes of P, and their zeros (24 December 2026).

Builds on: section_13_4_necessity_at_20_the_prime_above_5_and_the_one_class_words.py (class_sums, normalized_signs; Lemmas 20.1, 20.2) and
section_13_4_library_the_two_axis_words_by_the_closed_form_of_the_weights.py, imported, not modified; the paragraph "Necessity at 20 is read at the prime above 5" of subsection 13.4.

Pinned, all exact:
  - P is the set of the three places whose entries are +-1 (mod 5); R_(a,b) = sum over J with |J & P| = a,
    |J - P| = b of (-1)^q(J) s_J.  For P = {1,2,3}, {1,3,5} and {1,2,4} (consecutive, alternating, a pair and an
    isolated place) the five class sums R_(1,0), R_(3,0), R_(1,1), R_(1,2), R_(3,1) are printed as polynomials;
  - with the tail profile s5 = t s1 s3, s6 = t s2 s4 (t = +1 for I, -1 for Gc) the polynomials f = W1 - W2 and
    g = W1 + W2 of s1..s4, W1 = 1 + R_(1,2) + R_(3,1), W2 = R_(1,1) + R_(1,0) + R_(3,0), printed with a split on
    two signs;
  - f and g equal W1 - W2 and W1 + W2 of the class sums of all 1,280 three-and-three words of each tail, up to the
    common sign of each word;
  - the zeros: tail I closes (f = 0) at 6, 10 and 4 of the 16 sign vectors of the three shapes; tail Gc closes
    (f g = 0) at 10, 10 and 8;
  - each of the 20 placements of P has the count of its shape; the closing pairs (P, s) number 104 (I) and 176 (Gc),
    four words each; with the one-class words of Lemma 20.2 the closing words are 464 (I) and 728 (Gc), equal as sets
    to the enumerated C_I(5) and C_Gc(5).
"""
import sys, os, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import section_13_4_necessity_at_20_the_prime_above_5_and_the_one_class_words as L20

OP4 = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'section_13_4_the_closing_two_axis_words_at_the_odd_levels')
S = sp.symbols('s1:7')
EDGES = {frozenset((k, k % 6 + 1)) for k in range(1, 7)}


def E(X):
    return sum(1 for p in itertools.combinations(sorted(X), 2) if frozenset(p) in EDGES)


def R_poly(P, a, b):
    Q = [k for k in range(1, 7) if k not in P]
    out = 0
    for A in itertools.combinations(P, a):
        for B in itertools.combinations(Q, b):
            J = set(A) | set(B)
            m = (-1) ** E(J)
            for k in J:
                m *= S[k - 1]
            out += m
    return sp.expand(out)


def reduce_signs(e, free):
    p = sp.Poly(sp.expand(e), *free)
    out = 0
    for mon, c in p.terms():
        out += c * sp.Mul(*[free[i] ** (mon[i] % 2) for i in range(len(free))])
    return sp.expand(out)


def fg(P, t):
    R = {ab: R_poly(P, *ab) for ab in ((1, 0), (3, 0), (1, 1), (1, 2), (3, 1))}
    W1 = 1 + R[(1, 2)] + R[(3, 1)]
    W2 = R[(1, 1)] + R[(1, 0)] + R[(3, 0)]
    sub = {S[4]: t * S[0] * S[2], S[5]: t * S[1] * S[3]}
    free = S[:4]
    return R, reduce_signs((W1 - W2).subs(sub), free), reduce_signs((W1 + W2).subs(sub), free)


def best_split(f):
    best = None
    for i, j in itertools.combinations(range(4), 2):
        pieces = [((vi, vj), sp.factor(sp.expand(f.subs({S[i]: vi, S[j]: vj}))))
                  for vi, vj in itertools.product((1, -1), repeat=2)]
        cost = sum(len(str(p)) for _, p in pieces)
        if best is None or cost < best[0]:
            best = (cost, (i, j), pieces)
    return best[1], best[2]


def zeros(f):
    return [v for v in itertools.product((1, -1), repeat=4) if f.subs(dict(zip(S[:4], v))) == 0]


def shape_of(P):
    P = set(P)
    if any(P == {k, k % 6 + 1, (k + 1) % 6 + 1} for k in range(1, 7)):
        return 'consecutive'
    if P in ({1, 3, 5}, {2, 4, 6}):
        return 'alternating'
    return 'pair and isolated'


def numeric_W12(P, s):
    """W1 - W2 and W1 + W2 from the definition of R_(a,b), for any P (places 1..6) and s (tuple, places 1..6)."""
    R = {}
    for J in itertools.product((0, 1), repeat=6):
        a = sum(J[k - 1] for k in P)
        b = sum(J) - a
        m = (-1) ** (sum(J[k] * J[(k + 1) % 6] for k in range(6)) % 2)
        for k in range(6):
            if J[k]:
                m *= s[k]
        R[(a, b)] = R.get((a, b), 0) + m
    W1 = 1 + R[(1, 2)] + R[(3, 1)]
    W2 = R[(1, 1)] + R[(1, 0)] + R[(3, 0)]
    return W1 - W2, W1 + W2


def load(t, n):
    return {tuple(map(int, l.split())) for l in open(os.path.join(OP4, 'C_%s_%d.txt' % (t, n))) if l.strip()}


def main():
    out = []
    ok = True
    sg = lambda v: '+' if v == 1 else '-'
    reps = {'consecutive': (1, 2, 3), 'alternating': (1, 3, 5), 'pair and isolated': (1, 2, 4)}
    expected = {('consecutive', 'I'): 6, ('alternating', 'I'): 10, ('pair and isolated', 'I'): 4,
                ('consecutive', 'Gc'): 10, ('alternating', 'Gc'): 10, ('pair and isolated', 'Gc'): 8}
    polys = {}
    for name, P in reps.items():
        out.append("== P = %s (%s)" % (P, name))
        for t, tail in ((1, 'I'), (-1, 'Gc')):
            R, f, g = fg(P, t)
            if t == 1:
                for ab in ((1, 0), (3, 0), (1, 1), (1, 2), (3, 1)):
                    out.append("   R%s = %s" % (ab, R[ab]))
            polys[(name, tail)] = (f, g)
            labels = [('f = W1 - W2', f)] + ([('g = W1 + W2', g)] if tail == 'Gc' else [])
            for lab, h in labels:
                (i, j), pieces = best_split(h)
                out.append("   tail %s: %s = %s" % (tail, lab, h))
                for (vi, vj), p in pieces:
                    out.append("      s%d = %s, s%d = %s:  %s" % (i + 1, sg(vi), j + 1, sg(vj), p))
            zs = zeros(f) if tail == 'I' else sorted(set(zeros(f)) | set(zeros(g)), reverse=True)
            out.append("   tail %s closes at %d of 16: %s" % (tail, len(zs), ' '.join(''.join(sg(x) for x in v) for v in zs)))
            ok = ok and len(zs) == expected[(name, tail)]
    # the polynomials against the class sums of every three-and-three word
    for tail, t in (('I', 1), ('Gc', -1)):
        bad = 0
        cnt = 0
        for beta in itertools.product(range(1, 5), repeat=6):
            P = tuple(k + 1 for k in range(6) if beta[k] in (1, 4))
            if len(P) != 3:
                continue
            cnt += 1
            s = L20.normalized_signs(beta, tail)
            W = L20.class_sums(beta, tail)
            d, e = numeric_W12(P, s)
            if not ((W[1] - W[2], W[1] + W[2]) == (d, e) or (W[1] - W[2], W[1] + W[2]) == (-d, -e)):
                bad += 1
            if P in reps.values():
                f, g = polys[(shape_of(P), tail)]
                sub = dict(zip(S[:4], s[:4]))
                if (f.subs(sub), g.subs(sub)) != (d, e):
                    bad += 1
        out.append("tail %s: %d three-and-three words; the polynomials and the class sums disagree on %d" % (tail, cnt, bad))
        ok = ok and bad == 0 and cnt == 1280
    # every placement has its shape's count; the closing words; comparison with the enumerated sets
    for tail in ('I', 'Gc'):
        prof = (0, 0) if tail == 'I' else (1, 1)
        npairs = 0
        bad = 0
        for P in itertools.combinations(range(1, 7), 3):
            c = 0
            for s in itertools.product((1, -1), repeat=6):
                if (sum(1 for k in (0, 2, 4) if s[k] == -1) % 2, sum(1 for k in (1, 3, 5) if s[k] == -1) % 2) != prof:
                    continue
                d, e = numeric_W12(P, s)
                if (d == 0) if tail == 'I' else (d * e == 0):
                    c += 1
            if c != expected[(shape_of(P), tail)]:
                bad += 1
            npairs += c
        closing = set()
        for beta in itertools.product(range(1, 5), repeat=6):
            P = tuple(k + 1 for k in range(6) if beta[k] in (1, 4))
            s = L20.normalized_signs(beta, tail)
            if len(P) == 3:
                d, e = numeric_W12(P, s)
                if (d == 0) if tail == 'I' else (d * e == 0):
                    closing.add(beta)
            elif len(P) in (0, 6):
                minus = [k for k in range(6) if s[k] == -1]
                if len(minus) == 2:
                    gap = (minus[1] - minus[0]) % 6
                    if (tail == 'I' and gap % 2 == 0) or (tail == 'Gc' and gap == 3):
                        closing.add(beta)
        op4 = load(tail, 5)
        out.append("tail %s: placements off their shape's count %d; closing pairs (P, s) %d; closing words %d, equal to "
                   "the enumerated C_%s(5) (%d words): %s" % (tail, bad, npairs, len(closing), tail, len(op4), closing == op4))
        ok = ok and bad == 0 and closing == op4 and npairs == {'I': 104, 'Gc': 176}[tail]
    out.append("all checks passed" if ok else "A CHECK FAILED")
    return out


if __name__ == '__main__':
    print("\n".join(main()))
