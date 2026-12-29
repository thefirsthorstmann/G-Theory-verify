"""The cells of the Schubert variety of n alpha are the orbits of GL_2(O / pi^(2n)); the open cell has the upper
triangular group as stabilizer; the orders of the jet groups; jets of order 2n - 1 do not suffice.

27 December 2026. Run: python3 -B <this file>. Exact integer arithmetic; no input.
O = W(F_q)[i], R = O / pi^L with L = 2n; a lattice of the Schubert variety is a submodule of R^2 of colength L.

Pinned, all exact:
- Part C (q = 2: n = 1..4; q = 4: n = 1..3): under the elementary and diagonal generators of GL_2(R) the
  Hermite forms of colength L fall into exactly n + 1 orbits, the cells of exact position k alpha, k = 0..n; the
  orbit of the line R e1 is the open cell, of q^(2n-1) (q + 1) points. For (q, n) = (2, 2) the action on Hermite
  forms is compared with the action on the sets of vectors.
- Part D (|R| <= 256): |GL_2(R)| = q^(4(L-1)) (q^2-1)(q^2-q), counted by the products ad and bc with ad - bc a
  unit; |Bor(R)| = |R^x|^2 |R| = q^(3(L-1)) (q-1)^2 q, counted; the quotient is the number of points of the open
  cell. So the q-degrees are 8n, 6n and 2n. For (2, 1), (2, 2), (4, 1) the group is listed in full and the
  stabilizer of the line R e1 is exactly the set of the matrices with lower left entry 0.
- Part E: the matrix 1 + pi^(L-1) E12, which is trivial modulo pi^(L-1), moves exactly q^L lattices (16 of 31
  for q = 2, n = 2); the lattices fixed by the whole kernel of GL_2(R) -> GL_2(R / pi^(L-1)) are exactly those
  outside the open cell. So the action on the Schubert variety of n alpha does not factor through jets of
  order 2n - 1.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_2_library_the_finite_chain_rings_of_witt_vectors_with_i_and_the_hermite_forms import ChainRing

def lifts(R):
    """Lifts to R of an F_2-basis of the residue field."""
    return [R.one] if R.f == 1 else [R.one, R._red((0, 1), (0, 0))]

def generators(R):
    z, o, L = R.zero, R.one, R.L
    gens = []
    for c in lifts(R):
        for t in (c, R.mul(c, R.pi)):
            gens += [((o, t), (z, o)), ((o, z), (t, o))]
        if c != o:
            gens += [((c, z), (z, o)), ((o, z), (z, c))]
        for j in range(1, L):
            u = R.add(o, R.mul(c, R.pipow(j)))
            gens += [((u, z), (z, o)), ((o, z), (z, u))]
    return gens

def partC():
    for q, ns in ((2, (1, 2, 3, 4)), (4, (1, 2, 3))):
        for n in ns:
            L = 2 * n
            R = ChainRing(q, L)
            forms = list(R.hermite_forms(L))
            index = {f: i for i, f in enumerate(forms)}
            parent = list(range(len(forms)))
            def find(i):
                while parent[i] != i:
                    parent[i] = parent[parent[i]]
                    i = parent[i]
                return i
            gens = generators(R)
            for f in forms:
                for g in gens:
                    i, j = find(index[f]), find(index[R.act(g, f)])
                    if i != j:
                        parent[i] = j
            orbits = {}
            for f in forms:
                orbits.setdefault(find(index[f]), []).append(f)
            assert len(orbits) == n + 1
            sizes = {}
            for orb in orbits.values():
                ks = {n - min(a, b, R.val(beta)) for (a, b, beta) in orb}
                assert len(ks) == 1
                sizes[ks.pop()] = len(orb)
            assert sizes == {k: (1 if k == 0 else q ** (2 * k - 1) * (q + 1)) for k in range(n + 1)}
            line = (0, L, R.zero)
            assert len(orbits[find(index[line])]) == q ** (L - 1) * (q + 1)
            print("part C: q = %d, n = %d: %d generators, %d orbits = the cells, sizes %s; the orbit of R e1 has %d points"
                  % (q, n, len(gens), len(orbits), [sizes[k] for k in range(n + 1)], sizes[n]))
    R = ChainRing(2, 4)
    els = list(R.elements())
    vecs = [(x, y) for x in els for y in els]
    for f in R.hermite_forms(4):
        S = [v for v in vecs if R.contains(f, v)]
        for g in generators(R):
            img = {(R.add(R.mul(g[0][0], v[0]), R.mul(g[0][1], v[1])), R.add(R.mul(g[1][0], v[0]), R.mul(g[1][1], v[1]))) for v in S}
            h = R.act(g, f)
            assert img == {v for v in vecs if R.contains(h, v)}
    print("part C: q = 2, n = 2: the action on Hermite forms agrees with the action on sets of vectors, 31 forms")

def partD():
    for q, n in ((2, 1), (2, 2), (2, 3), (2, 4), (4, 1), (4, 2)):
        L = 2 * n
        R = ChainRing(q, L)
        els = list(R.elements())
        prod = {}
        for x in els:
            for y in els:
                p = R.mul(x, y)
                prod[p] = prod.get(p, 0) + 1
        unit = {x for x in els if R.val(x) == 0}
        gl = sum(c1 * c2 for s, c1 in prod.items() for t, c2 in prod.items() if R.sub(s, t) in unit)
        bor = len(unit) ** 2 * len(els)
        assert gl == q ** (4 * (L - 1)) * (q * q - 1) * (q * q - q)
        assert bor == q ** (3 * (L - 1)) * (q - 1) ** 2 * q
        assert gl % bor == 0 and gl // bor == q ** (L - 1) * (q + 1)
        print("part D: q = %d, n = %d: |GL_2(R)| = %d, |Bor(R)| = %d, quotient %d = q^%d (q + 1)" % (q, n, gl, bor, gl // bor, L - 1))
        if len(els) <= 16:
            line, count, stab = (0, L, R.zero), 0, 0
            for a in els:
                for b in els:
                    for c in els:
                        for d in els:
                            if R.sub(R.mul(a, d), R.mul(b, c)) in unit:
                                count += 1
                                fixed = R.act(((a, b), (c, d)), line) == line
                                assert fixed == (c == R.zero)
                                stab += fixed
            assert count == gl and stab == bor
            print("        listed in full: %d matrices, %d fix the line R e1, exactly those with lower left entry 0" % (count, stab))

def partE():
    for q, ns in ((2, (1, 2, 3, 4)), (4, (1, 2, 3))):
        for n in ns:
            L = 2 * n
            R = ChainRing(q, L)
            z, o = R.zero, R.one
            forms = list(R.hermite_forms(L))
            top = R.pipow(L - 1)
            moved = sum(1 for f in forms if R.act(((o, top), (z, o)), f) != f)
            assert moved == q ** L
            ker = []
            for c in lifts(R):
                t = R.mul(c, top)
                ker += [((o, t), (z, o)), ((o, z), (t, o)), ((R.add(o, t), z), (z, o)), ((o, z), (z, R.add(o, t)))]
            fixed = [f for f in forms if all(R.act(g, f) == f for g in ker)]
            assert all(min(a, b, R.val(beta)) >= 1 for (a, b, beta) in fixed)
            assert len(fixed) == len(forms) - q ** (L - 1) * (q + 1)
            print("part E: q = %d, n = %d: 1 + pi^%d E12 moves %d of %d lattices; the kernel of reduction modulo pi^%d fixes %d,"
                  " those outside the open cell" % (q, n, L - 1, moved, len(forms), L - 1, len(fixed)))

if __name__ == "__main__":
    partC()
    partD()
    partE()
    print("ALL CHECKS PASS")
