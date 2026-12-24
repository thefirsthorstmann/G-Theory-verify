#!/usr/bin/env python3
"""Checks Proposition A.3.8 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

The statement. A six-tuple mu of units modulo n is bad when no signing is zero-sum-free, that is, when for every s in
{+1, -1}^6 some non-empty set J of places has sum over j in J of s_j mu_j = 0 modulo n (Definition A.3.3). Bad
six-tuples exist modulo every prime from 3 to 31, modulo 2, 4, 8 and 16, and modulo 9, 27 and 25, in the numbers of
Table A.2; none exists modulo any prime from 37 to 211, nor modulo 32, 81, 125, 49, 121, 169, 289, 361, 529, 841 or 961
(Proposition A.3.8). This program decides every prime from 3 to 211 and the moduli 2, 4, 8, 16, 32, 9, 27, 81, 25, 125,
49, 121, 169, 289 and 361.

The method. Scaling by a unit, changing the sign of a coordinate and changing the order all preserve badness, so every
six-tuple is carried to a normal form (1, a <= b <= c <= d <= e) with a to e among the units from 1 to n/2; flipping all
six signs preserves zero-sum-freeness, so the first sign is +. For a beginning of k coordinates and a signing of it that
is still zero-sum-free, the set S of its subset sums, the empty one included, is kept as a string of n bits. A new
coordinate x with sign + keeps the signing zero-sum-free exactly when -x is not in S, and with sign - exactly when x is
not in S; so a sixth residue e completes a bad six-tuple exactly when e and -e both lie in S for every zero-sum-free
signing of the five-term beginning. Exact integer and bit-string arithmetic.

Usage: python3 appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py controls | python3
appendix_a_3_the_six_tuples_without_a_zero_sum_free_signing.py full OUTPUT_JSON [PROCESSES]. Mode controls compares the
counts with a direct enumeration of the 32 signings and the 63 sets of places at 5, 7, 11, 13, 8, 9 and 16. Mode full
decides every modulus in a pool of processes (4 by default), writes the table to OUTPUT_JSON, prints one line per
modulus and the checks marked HOLDS or FAILS: no bad six-tuple modulo any prime from 37 to 211, in 44,114,259 five-term
beginnings; bad six-tuples modulo each prime from 3 to 31, with the numbers of bad normal forms 6, 20, 100, 178, 386,
473, 447, 79 and 17 at 5 to 31; none modulo 32; bad six-tuples modulo 2, 4, 8, 16, 9, 27 and 25 and none modulo 81, 125,
49 and 121. The counts at 169, 289 and 361 are printed without a test. Exit status 0 when every check holds and 1
otherwise. Runtime of mode full about 3.5 minutes in one process.
"""
import sys, os, math, json, time, itertools
from multiprocessing import Pool


def units_to_half(n): return [u for u in range(1, n // 2 + 1) if math.gcd(u, n) == 1]


def table(n):
    """The six-tuples (1, a <= b <= c <= d <= e), entries units from 1 to n/2, without a zero-sum-free signing modulo n.
    Returns (n, number of five-term beginnings, number of such six-tuples, the first one found or None, seconds)."""
    t0 = time.time(); H = units_to_half(n); h = len(H); FULL = (1 << n) - 1
    unit_mask = 0
    for u in range(1, n):
        if math.gcd(u, n) == 1: unit_mask |= 1 << u

    def extend(alive, x):
        y = n - x; out = []
        for S, Nn in alive:
            if not (Nn >> x) & 1:                                  # sign +: -x is not a subset sum
                out.append((S | (((S << x) | (S >> y)) & FULL), Nn | (((Nn << y) | (Nn >> x)) & FULL)))
            if not (S >> x) & 1:                                   # sign -: x is not a subset sum
                out.append((S | (((S << y) | (S >> x)) & FULL), Nn | (((Nn << x) | (Nn >> y)) & FULL)))
        return out

    start = [((1 | (1 << (1 % n))), (1 | (1 << ((n - 1) % n))))]
    count = 0; first = None; beginnings = 0
    for ia in range(h):
        A2 = extend(start, H[ia])
        for ib in range(ia, h):
            A3 = extend(A2, H[ib])
            for ic in range(ib, h):
                A4 = extend(A3, H[ic])
                for i_d in range(ic, h):
                    x = H[i_d]; y = n - x; beginnings += 1; I = unit_mask
                    for S, Nn in A4:
                        if not (Nn >> x) & 1:
                            I &= (S | (((S << x) | (S >> y)) & FULL)) & (Nn | (((Nn << y) | (Nn >> x)) & FULL))
                            if not I: break
                        if not (S >> x) & 1:
                            I &= (S | (((S << y) | (S >> x)) & FULL)) & (Nn | (((Nn << x) | (Nn >> y)) & FULL))
                            if not I: break
                    if I:
                        for ie in range(i_d, h):
                            if (I >> H[ie]) & 1:
                                count += 1
                                if first is None: first = (1, H[ia], H[ib], H[ic], x, H[ie])
    return (n, beginnings, count, first, round(time.time() - t0, 1))


def naive(n):
    """The same count by direct enumeration: every signing with first sign +, every non-empty set of places."""
    H = units_to_half(n); count = 0; first = None
    places = [J for r in range(1, 7) for J in itertools.combinations(range(6), r)]
    for rest in itertools.combinations_with_replacement(H, 5):
        mu = (1,) + rest; free = False
        for signs in itertools.product((1, -1), repeat=5):
            s = (1,) + signs
            if all(sum(s[j] * mu[j] for j in J) % n for J in places): free = True; break
        if not free:
            count += 1
            if first is None: first = mu
    return count, first


PRIMES_37_TO_211 = [p for p in range(37, 212) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
PRIMES_3_TO_31 = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
STATED = {5: 6, 7: 20, 11: 100, 13: 178, 17: 386, 19: 473, 23: 447, 29: 79, 31: 17}
WITH = [2, 4, 8, 16, 9, 27, 25]; WITHOUT = [32, 81, 125, 49, 121]; REPORTED = [169, 289, 361]

if __name__ == "__main__":
    mode = sys.argv[1]; ok = True
    if mode == "controls":
        for n in (5, 7, 11, 13, 8, 9, 16):
            a = table(n); b = naive(n); good = a[2] == b[0]; ok &= good
            print(f"[{'HOLDS' if good else 'FAILS'}] control at {n}: {a[1]} beginnings; six-tuples without a zero-sum-free signing: {a[2]} by the sets of subset sums, {b[0]} by direct enumeration; first found {a[3]} and {b[1]}", flush=True)
        print("CONTROLS HOLD" if ok else "CONTROLS FAIL"); sys.exit(0 if ok else 1)
    out_path = sys.argv[2]; procs = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    assert len(PRIMES_37_TO_211) == 36
    moduli = sorted(set(PRIMES_37_TO_211 + PRIMES_3_TO_31 + WITH + WITHOUT + REPORTED), key=lambda n: -len(units_to_half(n)))
    res = {}
    with Pool(procs) as pool:
        for n, beginnings, count, first, secs in pool.imap_unordered(table, moduli, chunksize=1):
            res[n] = {"five-term beginnings": beginnings, "six-tuples without a zero-sum-free signing": count, "first found": first, "seconds": secs}
            print(f"modulus {n:4d}: {beginnings:9d} beginnings | without a zero-sum-free signing {count:6d} | first {first} | {secs} s", flush=True)
    json.dump({str(k): v for k, v in sorted(res.items())}, open(out_path, "w"), indent=1)
    c = lambda n: res[n]["six-tuples without a zero-sum-free signing"]

    def say(good, text):
        global ok
        ok &= bool(good); print(f"[{'HOLDS' if good else 'FAILS'}] {text}", flush=True)
    bad_primes = [p for p in PRIMES_37_TO_211 if c(p)]
    say(not bad_primes, f"Proposition A.3.8: no six-tuple of units is without a zero-sum-free signing modulo any of the {len(PRIMES_37_TO_211)} primes from 37 to 211"
        + (f"; exceptions {[(p, res[p]['first found']) for p in bad_primes]}" if bad_primes else f" ({sum(res[p]['five-term beginnings'] for p in PRIMES_37_TO_211)} five-term beginnings in all)"))
    say(all(c(p) for p in PRIMES_3_TO_31), f"Proposition A.3.8, existence: such six-tuples exist modulo each prime from 3 to 31; counts {[(p, c(p)) for p in PRIMES_3_TO_31]}")
    same = {p: c(p) == v for p, v in STATED.items()}
    print(f"     the numbers of bad normal forms (1, a <= b <= c <= d <= e): {'all nine equal' if all(same.values()) else 'differences at ' + str([(p, c(p), STATED[p]) for p in STATED if not same[p]])}")
    say(c(32) == 0, f"Proposition A.3.8: none modulo 32 ({res[32]['five-term beginnings']} five-term beginnings)")
    say(all(c(n) for n in WITH) and not any(c(n) for n in WITHOUT), f"Proposition A.3.8: they exist modulo {[(n, c(n)) for n in WITH]} and none modulo {[(n, c(n)) for n in WITHOUT]}")
    print(f"     reported, no claim: {[(n, c(n), res[n]['first found']) for n in REPORTED]}")
    print("ALL HOLD" if ok else "SOME FAIL"); sys.exit(0 if ok else 1)
