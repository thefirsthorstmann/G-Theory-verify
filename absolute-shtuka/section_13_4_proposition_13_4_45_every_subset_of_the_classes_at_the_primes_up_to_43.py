"""27 December 2026.  A search over every subset of the classes at each odd prime up to
43: the product of gamma_t over each of the 2^((p-1)/2) subsets is computed (Gray code, one
multiplication by gamma_t or by its inverse per step) and compared with the unit of A_p.  It
gives l(p), the number of shortest relations and the shortest relations themselves, without the
ideal of relations.  The result is then compared with that of section_13_4_library_the_relations_over_the_galois_rings_first_version.
"""
import time
import section_13_4_library_the_relations_over_the_galois_rings_first_version as C


def search(p):
    ring = C.Ring(p)
    n = (p - 1) // 2
    f = C.order_f(p)
    M = (1 << f) - 1
    gam = [ring.gamma(t) for t in range(1, n + 1)]
    inv = [ring.pow(x, M - 1) for x in gam]
    for x, y in zip(gam, inv):
        assert ring.mul(x, y) == ring.E
    cur = ring.E
    mask = 0
    best, found = None, []
    for k in range(1, 1 << n):
        b = (k & -k).bit_length() - 1      # the bit that flips
        if (mask >> b) & 1:
            cur = ring.mul(cur, inv[b])
        else:
            cur = ring.mul(cur, gam[b])
        mask ^= 1 << b
        if cur == ring.E:
            c = bin(mask).count("1")
            if best is None or c < best:
                best, found = c, [mask]
            elif c == best:
                found.append(mask)
    sets = sorted(sorted(t + 1 for t in range(n) if (m >> t) & 1) for m in found)
    return best, sets


if __name__ == "__main__":
    print(__doc__)
    allok = True
    for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]:
        t0 = time.time()
        ell, sets = search(p)
        info = C.relation_ideal(p)
        ell2, short = C.shortest(info)
        sets2 = sorted(C.vector_to_set(V, info["f"], info["g"], info["w"], p) for V in short)
        ok = (ell == ell2) and (sets == sets2)
        allok &= ok
        print("p = %d: every subset: l = %d, %d shortest; ideal method: l = %d, %d shortest; equal: %s (%.1f s)"
              % (p, ell, len(sets), ell2, len(sets2), ok, time.time() - t0))
        if p in (37,):
            for S in sets:
                print("    ", S)
    print("ALL HOLD:", allok)
