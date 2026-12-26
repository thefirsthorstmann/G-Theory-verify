"""section_13_4_necessity_at_28_44_52_and_68_the_parity_lemma.py -- the parity lemma at the primes 7, 11, 13, 17 (levels 28, 44, 52, 68).

Written 24 December 2026.  Run: python3 section_13_4_necessity_at_28_44_52_and_68_the_parity_lemma.py > outputs/section_13_4_necessity_at_28_44_52_and_68_the_parity_lemma.out.txt

Statement (Lemma N.2, the parity lemma of the paragraph "Necessity at 28, 44, 52 and 68 is read from class sums at
a prime", subsection 13.4): if a two-axis word beta at an odd prime p
closes, then S(c) = #{x : sum_k t_k (1 - 2x_k) = c mod p} is odd for every c != 0 and even at c = 0.
Equivalently, prod_k (X^t_k + X^-t_k) = sum_{c != 0} X^c in F_2[X]/(X^p - 1), and, at a primitive p-th root
xi in an algebraic closure of F_2, prod_k L(t_k) = 1 with L(b) = xi^b + xi^-b.

Checked here, exactly:
 (a) the field facts used by the hand derivation: the degree of F_2(xi), the multiplicative order of L(b) for
     each class b, and the cosets of the subgroup <2, -1> of the units mod p;
 (b) the multisets of six classes that satisfy the polynomial identity (a search over multisets of classes,
     not over words: C((p-1)/2 + 5, 6) multisets), grouped up to the scalings u;
 (c) the lemma's conclusion on every enumerated closing word of every tail (data/section_13_4_the_closing_two_axis_words_at_the_odd_levels/), as a consistency check;
 (d) that every class-sum pattern allowed by the paragraph after Proposition 13.4.3 (section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums.py.targets) is odd off 0 and even at 0.
"""
import sys, os, itertools, collections
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from section_13_4_library_the_hexagon_form_of_the_two_axis_class_sums import targets


def pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1; b >>= 1
    return r


def pmod(a, m):
    dm = m.bit_length() - 1
    while a and a.bit_length() - 1 >= dm:
        a ^= m << (a.bit_length() - 1 - dm)
    return a


def irreducible(m):
    d = m.bit_length() - 1
    for k in range(2, 1 << (d // 2 + 1)):
        if 1 <= k.bit_length() - 1 <= d // 2 and pmod(m, k) == 0:
            return False
    return True


def fpow(a, e, M):
    r = 1
    while e:
        if e & 1:
            r = pmod(pmul(r, a), M)
        a = pmod(pmul(a, a), M); e >>= 1
    return r


def order(a, M, q):
    for d in sorted(x for x in range(1, q) if (q - 1) % x == 0):
        if fpow(a, d, M) == 1:
            return d


def parity_ok(ms, p):
    S = collections.Counter({0: 1})
    for b in ms:
        T = collections.Counter()
        for c, v in S.items():
            T[(c + b) % p] += v; T[(c - b) % p] += v
        S = T
    return all((S[c] % 2) == (0 if c == 0 else 1) for c in range(p))


for p in (7, 11, 13, 17):
    d = 1
    while pow(2, d, p) != 1:
        d += 1
    M = next(m for m in range(1 << d, 1 << (d + 1)) if m & 1 and irreducible(m)); q = 1 << d
    xi = next(fpow(a, (q - 1) // p, M) for a in range(2, q) if fpow(a, (q - 1) // p, M) != 1)
    L = lambda b: fpow(xi, b % p, M) ^ fpow(xi, (-b) % p, M)
    orders = {b: order(L(b), M, q) for b in range(1, (p + 1) // 2)}
    H = set(); x = 1
    for _ in range(2 * p):
        H |= {x, (-x) % p}; x = 2 * x % p
    cos, seen = [], set()
    for b in range(1, p):
        if b not in seen:
            c = sorted({b * h % p for h in H}); cos.append(c); seen |= set(c)
    print(f'p={p}: F_2(xi) = F_2^{d}; order of L(b) for b = 1..{(p - 1) // 2}: {orders}; cosets of <2,-1>: {cos}')
    # (b)
    classes = range(1, (p + 1) // 2)
    ok = [ms for ms in itertools.combinations_with_replacement(classes, 6) if parity_ok(ms, p)]
    canon = lambda ms: min(tuple(sorted(min(u * b % p, (-u * b) % p) for b in ms)) for u in range(1, p))
    grp = collections.Counter(canon(ms) for ms in ok)
    print(f'   multisets satisfying the parity identity: {len(ok)} of {len(list(itertools.combinations_with_replacement(classes, 6)))}; up to scaling: {dict(grp)}')
    # (c)
    for tail in ('I', 'Ga', 'Gb', 'Gc'):
        words = [tuple(int(z) for z in Ln.split()) for Ln in open(os.path.join(HERE, 'data', 'section_13_4_the_closing_two_axis_words_at_the_odd_levels', f'C_{tail}_{p}.txt')) if Ln.strip()]
        bad = sum(1 for w in words if not parity_ok(w, p))
        print(f'   closing words, tail {tail}: {len(words)}, violating the parity conclusion: {bad}')
    # (d)
    for tail in ('I', 'Ga', 'Gb', 'Gc'):
        for name, tg in targets(p, tail):
            assert tg[0] % 2 == 0 and all(tg[c] % 2 == 1 for c in range(1, p)), (p, tail, name)
    print('   every allowed pattern is even at 0 and odd off 0')
