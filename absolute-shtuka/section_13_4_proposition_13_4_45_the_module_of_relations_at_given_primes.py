"""27 December 2026.  The shortest relations prod_(t in S) gamma_t = 1 among distinct
classes, gamma_t = z^t + z^(-t) in A_p = F_2[z]/(Phi_p), at every odd prime p below a bound.

Question (version 8): are the shortest relations,
at every prime, products over the orbits of doubling or over their halves?

Method.  A set S of classes is a vector V in (Z/M)^g, M = 2^f - 1; R = ker psi is an
ideal of (Z/M)[x]/(x^g - 2).  For each l^a || M, R_l is found from the primitive idempotents e_i
of (Z/l^a)[x]/(x^g - 2) (l does not divide g): R_l meets the Galois ring e_i Lambda in
l^(b_i) e_i Lambda, b_i the largest l-exponent of the order of psi((M/l^a) e_i x^k), k < g.
When l divides g, every vector of (Z/l^a)^g is tested.  R is enumerated by the Chinese remainder
theorem; l(p) = min(f, least number of binary digits of a nonzero vector of R).

Every shortest relation is evaluated again as a product of binomials in F_2[z]/(z^p - 1) and
compared with the unit E of A_p, and every set reported as a relation is checked.  For each
divisor e < f of f it is recorded whether the product over some orbit of t -> 2^e t is 1 (the
norm of some gamma_r to the field with 2^e elements is 1).

Null: C(n, l(p)) |R| / M^g, the number of sets of l(p) classes expected to have product 1 if the
products of such sets were spread uniformly over the image of psi.

Second version (27 December 2026): section_13_4_library_the_relations_over_the_galois_rings_with_discrete_logarithms (a) classifies the single class at p = 3 as the
orbit of doubling (the first version printed "kept by no power", since f = 1 there); (b) finds R_l
by discrete logarithms in one component field when l divides g (the first version left 241
undecided); (c) at every prime with g > 1, for every l^a || M with a = 1, l not dividing g and
l <= 20000, R_l is found by both methods and compared; (d) reports the least e dividing f with
R contained in (M/(2^e - 1)) times the ring (then every relation is a union of orbits of
t -> 2^e t, a product of norms to the field with 2^e elements).

Third version, section_13_4_proposition_13_4_45_the_module_of_relations_at_given_primes (27 December 2026): the same treatment with section_13_4_library_the_relations_over_the_galois_rings_with_lifted_logarithms (R_l by lifting
when l divides g and a > 1), at the primes given on the command line.

Usage: python3 -B <this file> P1,P2,... [PER_PRIME_SECONDS]
"""
import sys
import time
import multiprocessing as mp
from fractions import Fraction

from sympy import primerange, divisors

import section_13_4_library_the_relations_over_the_galois_rings_with_lifted_logarithms as C


def treat(p, q):
    t0 = time.time()
    info = C.relation_ideal(p)
    f, g, w = info["f"], info["g"], info["w"]
    out = dict(p=p, f=f, g=g, w=w, fac=info["fac"], method=info["method"], size=info["size"])
    if info["R"] is None:
        out["undecided"] = True
        q.put(out)
        return
    ring = info["ring"]
    # every element of R is a relation (direct check on all, from the definitions)
    checkR = info["R"] if len(info["R"]) <= 20000 else info["R"][::max(1, len(info["R"]) // 20000)]
    out["checked_R"] = len(checkR)
    for V in checkR:
        S = C.vector_to_set(V, f, g, w, p)
        assert ring.product_of_gammas(S) == ring.E, (p, V)
    ell, short = C.shortest(info)
    sets = [C.vector_to_set(V, f, g, w, p) for V in short]
    for S in sets:
        assert len(S) == ell
        assert ring.product_of_gammas(S) == ring.E
    kinds = {}
    examples = {}
    for S in sets:
        e, k = C.kind(S, p, f)
        kinds[k] = kinds.get(k, 0) + 1
        examples.setdefault(k, S)
    # norm relations: orbits of t -> 2^e t with product 1
    norms = []
    for e in divisors(f):
        if e == f:
            continue
        hits = 0
        seen = set()
        for t in range(1, (p - 1) // 2 + 1):
            orb = tuple(sorted({C.cls(pow(2, e * k, p) * t, p) for k in range(f)}))
            if orb in seen:
                continue
            seen.add(orb)
            if ring.product_of_gammas(orb) == ring.E:
                hits += 1
        if hits:
            norms.append((e, f // e, hits, len(seen)))
    n = (p - 1) // 2
    out.update(ell=ell, count=len(sets), kinds=kinds, examples=examples, norms=norms,
               null=C.chance_expectation(n, ell, info["size"], f, g), secs=time.time() - t0,
               undecided=False)
    # (c) cross-check of the two methods
    cross = []
    if g > 1:
        for l, a in sorted(info["fac"].items()):
            if a == 1 and g % l and l <= 20000:
                el2, how2 = C.relation_part_by_logs(p, f, g, w, l, a)
                cross.append((l, el2 == info["parts"][l]))
                assert el2 == info["parts"][l], (p, l)
    out["cross"] = cross
    # (d) least e | f with R inside (M/(2^e-1)) Lambda
    M = (1 << f) - 1
    out["e_R"] = None
    for e in divisors(f):
        c = M // ((1 << e) - 1) if M > 1 else 1
        if all(v % c == 0 for V in info["R"] for v in V):
            out["e_R"] = e
            break
    q.put(out)


def main():
    plist = [int(x) for x in sys.argv[1].split(",")]
    limit = float(sys.argv[2]) if len(sys.argv) > 2 else 600.0
    bound = max(plist) + 1
    print(__doc__)
    print("bound", bound, "per-prime limit (s)", limit)
    print()
    t_all = time.time()
    summary = []
    for p in plist:
        q = mp.Queue()
        pr = mp.Process(target=treat, args=(p, q))
        pr.start()
        pr.join(limit)
        if pr.is_alive():
            pr.terminate()
            pr.join()
            print("p = %d: UNDECIDED (time limit %.0f s)" % (p, limit))
            summary.append((p, None))
            continue
        if pr.exitcode != 0:
            print("p = %d: FAILED (exit code %s)" % (p, pr.exitcode))
            summary.append((p, "failed"))
            continue
        o = q.get()
        if o.get("undecided"):
            print("p = %d: f = %d, g = %d: UNDECIDED (%s; |R| = %s)" % (p, o["f"], o["g"], o["method"], o["size"]))
            summary.append((p, None))
            continue
        fac = " . ".join("%d^%d" % (l, a) if a > 1 else "%d" % l for l, a in sorted(o["fac"].items()))
        print("p = %d: f = %d, g = %d, w = %d, M = %s, |R| = %d, l(p) = %d, shortest relations: %d"
              % (p, o["f"], o["g"], o["w"], fac or "1", o["size"], o["ell"], o["count"]))
        nl = o["null"]
        print("   null C(n, l) |R| / M^g = %s (about %.3g)" % (nl if nl.denominator < 10**6 else "", float(nl)))
        for k, c in sorted(o["kinds"].items()):
            print("   %3d  %s" % (c, k))
            if not (k.startswith("orbit of doubling")):
                print("        e.g. %s" % o["examples"][k])
                print("        e = %s" % (C.kind(o["examples"][k], p, o["f"])[0],))
        if o["norms"]:
            print("   orbits of t -> 2^e t with product 1 (e, size f/e, how many, of how many): %s" % o["norms"])
        print("   R inside (M/(2^e - 1)) Lambda for e = %s; two methods compared at l = %s" % (o["e_R"], o["cross"]))
        print("   (%.1f s)" % o["secs"])
        summary.append((p, o))
    print()
    print("SUMMARY")
    und = [p for p, o in summary if o is None or o == "failed"]
    print("primes treated:", len(summary), " undecided or failed:", und)
    print("l(p) < f at:", [(p, o["ell"], o["f"]) for p, o in summary if o not in (None, "failed") and o["ell"] < o["f"]])
    other = [(p, {k: c for k, c in o["kinds"].items() if not (k.startswith("orbit of doubling") or k.startswith("half orbit"))})
             for p, o in summary if o not in (None, "failed")]
    other = [(p, k) for p, k in other if k]
    print("primes with a shortest relation that is neither an orbit of doubling nor a half orbit:")
    for p, k in other:
        print("   ", p, k)
    print("least e with R inside (M/(2^e-1)) Lambda, where e < f:", [(p, o["e_R"], o["f"]) for p, o in summary if o not in (None, "failed") and o["e_R"] is not None and o["e_R"] < o["f"]])
    print("two methods compared at", sum(len(o["cross"]) for p, o in summary if o not in (None, "failed")), "prime factors l; all equal (else the run stops)")
    print("R != 0 at:", [p for p, o in summary if o not in (None, "failed") and o["size"] > 1])
    print("total time %.1f s" % (time.time() - t_all))


if __name__ == "__main__":
    main()
