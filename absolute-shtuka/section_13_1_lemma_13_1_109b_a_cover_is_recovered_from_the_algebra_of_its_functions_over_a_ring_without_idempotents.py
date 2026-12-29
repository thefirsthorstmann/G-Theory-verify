"""27 December 2026. Finite core of Lemma 13.1.109b.

Statement checked, exactly, by enumeration:
  For finite sets S (source cover fibre) and S' (target cover fibre) and a finite ring Lam = Z/m,
  the unital Lam-algebra homomorphisms  Lam^(S') -> Lam^S  are counted and compared with the
  maps of sets S -> S'.
  (a) For Lam = Z/3 (a field, idempotents 0 and 1 only) and for Lam = Z/9 (not reduced, idempotents
      0 and 1 only) the homomorphisms are exactly the pullbacks h^* of the maps h : S -> S':
      the count is |S'|^|S| and each homomorphism equals some h^*.  This includes |S| = 3 and
      |S'| = 3, where the degree is divisible by the characteristic 3, and |S| = 2, |S'| = 2,
      where the degree is divisible by 2.
  (b) For Lam = Z/15, which has the idempotents 0, 1, 6, 10, there are more homomorphisms than maps
      of sets, so the hypothesis on idempotents cannot be dropped.
A Lam-algebra homomorphism Lam^(S') -> Lam^S is determined by the images e_t of the |S'| basis
idempotents; the conditions are e_t * e_t = e_t, e_t * e_u = 0 for t != u, and sum_t e_t = 1 in Lam^S.
All tuples are enumerated; nothing is sampled.
"""
import itertools, sys

def idempotents(m):
    return [a for a in range(m) if (a * a - a) % m == 0]

def algebra_homs(m, nS, nSp):
    """All unital Z/m-algebra homomorphisms (Z/m)^nSp -> (Z/m)^nS, as tuples (e_t)_t of vectors."""
    vecs = list(itertools.product(range(m), repeat=nS))
    idem = [v for v in vecs if all((a * a - a) % m == 0 for a in v)]
    homs = []
    for tup in itertools.product(idem, repeat=nSp):
        ok = True
        for t in range(nSp):
            for u in range(t + 1, nSp):
                if any((tup[t][k] * tup[u][k]) % m for k in range(nS)):
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        if all(sum(tup[t][k] for t in range(nSp)) % m == 1 for k in range(nS)):
            homs.append(tup)
    return homs

def pullbacks(nS, nSp):
    """The homomorphisms h^* for all maps h : S -> S'.  h^*(e_t) is the indicator of h^{-1}(t)."""
    out = set()
    for h in itertools.product(range(nSp), repeat=nS):
        out.add(tuple(tuple(1 if h[k] == t else 0 for k in range(nS)) for t in range(nSp)))
    return out

def main():
    fails = 0
    checks = 0
    print("ring  idempotents        |S| |S'|  algebra homs  maps of sets  every hom is a pullback")
    for m in (3, 9, 15):
        ids = idempotents(m)
        for nS in range(0, 4):
            for nSp in range(0, 4):
                homs = algebra_homs(m, nS, nSp)
                pb = pullbacks(nS, nSp)
                n_maps = nSp ** nS
                all_pb = set(homs) == pb
                print("Z/%-3d %-18s %3d %3d  %12d  %12d  %s" % (m, ids, nS, nSp, len(homs), n_maps, all_pb))
                checks += 1
                if len(pb) != n_maps:
                    fails += 1
                    print("   FAIL: pullbacks of distinct maps coincide")
                if ids == [0, 1]:
                    if not all_pb:
                        fails += 1
                        print("   FAIL: expected exactly the pullbacks")
                else:
                    # with more idempotents the pullbacks are still homomorphisms, and for
                    # nS >= 1, nSp >= 2 there are strictly more homomorphisms
                    if not pb <= set(homs):
                        fails += 1
                        print("   FAIL: a pullback is not a homomorphism")
                    if nS >= 1 and nSp >= 2 and len(homs) <= n_maps:
                        fails += 1
                        print("   FAIL: expected strictly more homomorphisms")
    print("cases:", checks, " failures:", fails)
    return 1 if fails else 0

if __name__ == "__main__":
    sys.exit(main())
