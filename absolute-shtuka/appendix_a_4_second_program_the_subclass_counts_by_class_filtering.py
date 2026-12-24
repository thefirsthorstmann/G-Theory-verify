"""Checks Table A.3 from 9 to 169 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7,
doi:10.5281/zenodo.25584453.

The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q1 = p^(e-1). For a lift mu~
modulo p^e of a bad six-tuple mu modulo q1 (Definition A.3.3), condition Q of Lemma A.4.2(iii) asks that for every class
c != 0 (mod q1) of s.mu~ the p sub-classes c + q1 k, k modulo p, are all occupied or none holds exactly one sign vector;
the cases (a'), (b') and (c') of Lemma A.4.2(ii) are admitted or excluded by the occupancy of the sub-classes q1 k of
the class of 0 (Lemma A.4.2(iii)). Table A.3 gives, at each modulus p^e, the bad normal forms, their lifts, the lifts
that satisfy Q and the number of these admitting each case; the rows from 121 to 961, with the shape of the class of 0
on every passing lift and the largest classes among the bad forms, enter the proof of Proposition A.4.3.

The method. For each bad normal form f modulo q1 = p^(e-1) (mu_1 = 1, mu_2 <= ... <= mu_6 units in [1, q1/2], enumerated
here) the p^5 lifts f + q1 t are not histogrammed one by one: the nonzero classes c mod q1 are imposed one at a time,
smallest first, each as a filter on the surviving t (sub-class index k_s(t) = ((s.f - c)/q1 + s'.t) mod p), and the
class of 0 is read only on the survivors. The reduction itself, that every mu of a closing six-tuple reaches a tested
lift, is validated: at 25 and 27 every mu with mu_1 = 1 is enumerated directly and its orbit's canonical form compared
with those of the passing lifts, and the invariance of Q and of the admissibility by occupancy under scaling, sign
changes and arbitrary permutations is tested on random tuples modulo 121 and 169. It also prints, per modulus, the
largest class of 0 and the largest nonzero class among the bad forms, and the shape of the class of 0 on every passing
lift at 121 and 169. Exact integer arithmetic (numpy int64).

Usage: python3 appendix_a_4_second_program_the_subclass_counts_by_class_filtering.py. It prints the counts per modulus,
the shapes, the comparisons of the direct enumeration at 25 and 27, and the time; the counts are compared with Table A.3
by reading them, and the exit status is 0 in every case. Runtime about 1 minute to 169; the direct enumeration at 25 and
27 takes several minutes more.
"""
import itertools, math, sys, time
import numpy as np

SIG = np.array(list(itertools.product((1, -1), repeat=6)), dtype=np.int64)


def bad_forms(p, e):
    q1 = p ** (e - 1)
    half = [x for x in range(1, q1 // 2 + 1) if x % p]
    out = []
    for rest in itertools.combinations_with_replacement(half, 5):
        f = np.array((1,) + rest, dtype=np.int64)
        cnt = np.bincount((SIG @ f) % q1, minlength=q1)
        if not np.any(cnt == 1):
            out.append(f)
    return out, math.comb(len(half) + 4, 5)


def flags_from_counts(cnt, p, q1):
    """cnt: m x q (q = p q1) sub-class occupancy -> (Q, a', b', c') as stated in Lemma A.4.2(iii)."""
    okq = np.ones(cnt.shape[0], dtype=bool)
    for c in range(1, q1):
        sub = cnt[:, [c + q1 * k for k in range(p)]]
        okq &= np.all(sub > 0, axis=1) | ~np.any(sub == 1, axis=1)
    n0 = cnt[:, [q1 * k for k in range(p)]]
    sq = {(x * x) % p for x in range(1, p)}
    S_ = [k for k in range(1, p) if k in sq]; N_ = [k for k in range(1, p) if k not in sq]
    a = np.all(n0[:, 1:] > 0, axis=1); c_ = ~np.any(n0[:, 1:] == 1, axis=1)
    eS, eN = np.any(n0[:, S_] == 0, axis=1), np.any(n0[:, N_] == 0, axis=1)
    sS, sN = np.any(n0[:, S_] == 1, axis=1), np.any(n0[:, N_] == 1, axis=1)
    b = ~(eS & eN) & ~(eS & sS) & ~(eN & sN)
    return okq, a, b, c_


def passing_lifts(p, e, f, T):
    """T: all t in [0,p)^5 (rows). Returns the surviving t and their class-0 occupancy (m x p)."""
    q1 = p ** (e - 1)
    sf = SIG @ f; c = sf % q1; a = (sf - c) // q1
    cls = {cc: np.nonzero(c == cc)[0] for cc in range(q1)}
    order = sorted([cc for cc in range(1, q1) if len(cls[cc])], key=lambda cc: len(cls[cc]))
    t = T
    for cc in order:
        idx = cls[cc]
        K = (a[idx][None, :] + t @ SIG[idx, 1:].T) % p
        Ks = np.sort(K, axis=1)
        eq = Ks[:, 1:] == Ks[:, :-1]
        partner = np.zeros(Ks.shape, dtype=bool)
        partner[:, 1:] |= eq; partner[:, :-1] |= eq
        single = ~np.all(partner, axis=1)
        full = (1 + (~eq).sum(axis=1)) == p
        t = t[full | ~single]
        if len(t) == 0:
            break
    idx0 = cls[0]
    if len(t) == 0:
        return t, np.zeros((0, p), dtype=np.int64)
    K0 = (a[idx0][None, :] + t @ SIG[idx0, 1:].T) % p
    n0 = np.zeros((len(t), p), dtype=np.int64)
    np.add.at(n0, (np.repeat(np.arange(len(t)), len(idx0)), K0.ravel()), 1)
    return t, n0


def run_lifts(p, e, describe=False):
    q1 = p ** (e - 1)
    T = np.array(list(itertools.product(range(p), repeat=5)), dtype=np.int64)
    forms, nforms = bad_forms(p, e)
    tot = np.zeros(5, dtype=np.int64); shapes = {}; codes = set(); maxz = maxnz = 0
    for f in forms:
        cnt_mod = np.bincount((SIG @ f) % q1, minlength=q1)
        maxz = max(maxz, int(cnt_mod[0])); maxnz = max(maxnz, int(cnt_mod[1:].max()) if q1 > 1 else 0)
        t, n0 = passing_lifts(p, e, f, T)
        if len(t) == 0:
            continue
        # full occupancy of class 0 is not needed for the flags beyond n0; Q already imposed on nonzero classes
        sq = {(x * x) % p for x in range(1, p)}
        S_ = [k for k in range(1, p) if k in sq]; N_ = [k for k in range(1, p) if k not in sq]
        a = np.all(n0[:, 1:] > 0, axis=1); c_ = ~np.any(n0[:, 1:] == 1, axis=1)
        eS, eN = np.any(n0[:, S_] == 0, axis=1), np.any(n0[:, N_] == 0, axis=1)
        sS, sN = np.any(n0[:, S_] == 1, axis=1), np.any(n0[:, N_] == 1, axis=1)
        b = ~(eS & eN) & ~(eS & sS) & ~(eN & sN)
        tot += np.array([len(t), a.sum(), b.sum(), c_.sum(), (a | b | c_).sum()])
        mu = (f[None, :] + q1 * np.concatenate([np.zeros((len(t), 1), dtype=np.int64), t], axis=1)) % (p * q1)
        for row in mu:
            codes.add(canon(row, p * q1))
        if describe:
            for r in n0:
                nz = [k for k in range(1, p) if r[k]]
                key = (int(r[0]), tuple(int(r[k]) for k in nz), tuple(sorted({min(k, p - k) for k in nz})) and
                       ('pair +-k0' if len(nz) == 2 and (nz[0] + nz[1]) % p == 0 else f'positions {nz}'))
                shapes[key] = shapes.get(key, 0) + 1
    return dict(forms=nforms, bad=len(forms), lifts=len(forms) * p ** 5, passing=int(tot[0]), a=int(tot[1]),
                b=int(tot[2]), c=int(tot[3]), any=int(tot[4]), maxz=maxz, maxnz=maxnz, shapes=shapes, codes=codes)


def canon(mu, q):
    best = None
    for j in range(6):
        inv = pow(int(mu[j]), -1, q)
        v = sorted(min((inv * int(x)) % q, q - (inv * int(x)) % q) for x in mu)
        best = v if best is None or v < best else best
    return tuple(best)


def brute(p, e):
    """every mu mod q with mu_1 = 1 and unit entries: bad mod q1, Q, flags; canonical forms of the passing ones."""
    q1, q = p ** (e - 1), p ** e
    U = np.array([x for x in range(q) if x % p], dtype=np.int64)
    G = np.array(np.meshgrid(*([U] * 5), indexing='ij')).reshape(5, -1).T
    mus = np.concatenate([np.ones((len(G), 1), dtype=np.int64), G], axis=1)
    codes = {}; npass = 0
    for i in range(0, len(mus), 200000):
        m = mus[i:i + 200000]
        w = (m @ SIG.T) % q
        cnt = np.bincount((np.arange(len(m))[:, None] * q + w).ravel(), minlength=len(m) * q).reshape(len(m), q)
        cls = cnt.reshape(len(m), p, q1).sum(axis=1)       # residue c + q1 k -> class c
        bad = ~np.any(cls == 1, axis=1)
        okq, a, b, c_ = flags_from_counts(cnt, p, q1)
        sel = np.nonzero(bad & okq)[0]
        npass += len(sel)
        for r in sel:
            codes.setdefault(canon(m[r], q), set()).add((bool(a[r]), bool(b[r]), bool(c_[r])))
    return npass, codes


def invariance(p, n=3000, seed=11):
    rng = np.random.default_rng(seed); q = p * p
    U = np.array([x for x in range(q) if x % p])
    mus = U[rng.integers(0, len(U), size=(n, 6))]
    def fl(m):
        w = (m @ SIG.T) % q
        cnt = np.bincount((np.arange(len(m))[:, None] * q + w).ravel(), minlength=len(m) * q).reshape(len(m), q)
        return np.stack(flags_from_counts(cnt, p, p), axis=1)
    base = fl(mus)
    sc = U[rng.integers(0, len(U), size=n)][:, None]
    sg = rng.choice([-1, 1], size=(n, 6))
    perm = np.argsort(rng.random((n, 6)), axis=1)
    img = np.take_along_axis((sc * sg * mus) % q, perm, axis=1)
    return bool(np.all(fl(img) == base)), int(base[:, 0].sum())


def main():
    t0 = time.time()
    print('invariance of (Q, a\', b\', c\') under a random scaling, sign change and permutation (3,000 tuples each):')
    for p in (11, 13):
        print(f'  mod {p * p}: identical flags {invariance(p)}')
    table = {}
    for p, e in ((3, 2), (3, 3), (3, 4), (5, 2), (5, 3), (7, 2), (11, 2), (13, 2)):
        r = run_lifts(p, e, describe=(p >= 11))
        table[(p, e)] = r
        print(f'q {p ** e}: forms {r["forms"]} bad {r["bad"]} lifts {r["lifts"]} passing {r["passing"]} '
              f"a' {r['a']} b' {r['b']} c' {r['c']} any {r['any']}; largest class 0 {r['maxz']}, "
              f'largest nonzero class {r["maxnz"]} (mod {p ** (e - 1)}); {time.time() - t0:.0f} s', flush=True)
        if r['shapes']:
            for k, v in sorted(r['shapes'].items(), key=lambda kv: str(kv[0])):
                print(f'    class 0 shape (sub-class 0 size, nonzero sizes, where): {k}: {v} lifts')
    for p, e in ((5, 2), (3, 3)):
        npass, codes = brute(p, e)
        lc = table[(p, e)]['codes']
        print(f'brute force at {p ** e}: {npass} passing mu with mu_1 = 1; orbits {len(codes)}; '
              f'orbits met by the passing lifts {len(lc)}; equal sets: {set(codes) == lc}; '
              f'flags constant on each orbit: {all(len(v) == 1 for v in codes.values())}', flush=True)
    print(f'time {time.time() - t0:.1f} s')


if __name__ == '__main__':
    main()
