"""Checks Table A.3 from 121 to 961 and the shapes and class sizes used in the proof of Proposition A.4.3 of C.
Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), version 7, doi:10.5281/zenodo.25584453.

The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q1 = p^(e-1). For a lift mu~
modulo p^e of a bad six-tuple mu modulo q1 (Definition A.3.3), condition Q of Lemma A.4.2(iii) asks that for every class
c != 0 (mod q1) of s.mu~ the p sub-classes c + q1 k, k modulo p, are all occupied or none holds exactly one sign vector;
the cases (a'), (b') and (c') of Lemma A.4.2(ii) are admitted or excluded by the occupancy of the sub-classes q1 k of
the class of 0 (Lemma A.4.2(iii)). Table A.3 gives, at each modulus p^e, the bad normal forms, their lifts, the lifts
that satisfy Q and the number of these admitting each case; the rows from 121 to 961, with the shape of the class of 0
on every passing lift and the largest classes among the bad forms, enter the proof of Proposition A.4.3.

The method. As in appendix_a_4_library_the_subclass_counts_by_linear_algebra_and_their_validation.py, whose
functions it imports (linear algebra over F_p), with one addition for speed: a nonzero class of exactly 4 members (4 <
p) passes Q exactly when its members split into sub-class blocks of sizes {4} or {2, 2}, which is the union of the three
pairings (12)(34), (13)(24), (14)(23); up to three such classes are branched on (each branch adds two linear equations),
and the branches' survivors are united and de-duplicated. A class and its mirror -c give the same equations (k(-s) =
-k(s) - 1), so only c <= (p - 1)/2 contribute equations; every class is still imposed as a filter, and the survivors are
re-checked directly. Per modulus it prints the bad forms, the lifts, the passing lifts and the numbers admitting (a'),
(b') and (c'), the largest class of 0 and the largest nonzero class, and the shapes of the class of 0 on the passing
lifts.

Usage: python3 appendix_a_4_second_program_the_subclass_counts_from_121_to_961_by_linear_algebra.py p [p ...], for
example python3 appendix_a_4_second_program_the_subclass_counts_from_121_to_961_by_linear_algebra.py 11 13 17 19 23 29
31 for the moduli 121 to 961; the control p = 13 must give 79 passing lifts, none admissible. The counts are compared
with Table A.3 by reading them; the exit status is 0 in every case. Runtime about 25 seconds for p from 11 to 31.
"""
import itertools, sys, time
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from appendix_a_4_library_the_subclass_counts_by_linear_algebra_and_their_validation import SIG, bad_forms, lin_solve, flags_n0, flags_mu


def filt(t, cls, order, a, p):
    for cc in order:
        idx = cls[cc]
        K = np.sort((a[idx][None, :] + t @ SIG[idx, 1:].T) % p, axis=1)
        eq = K[:, 1:] == K[:, :-1]
        partner = np.zeros(K.shape, dtype=bool); partner[:, 1:] |= eq; partner[:, :-1] |= eq
        t = t[((1 + (~eq).sum(axis=1)) == p) | np.all(partner, axis=1)]
        if not len(t):
            break
    return t


def pair_eq(i, j, a):
    return (SIG[i, 1:] - SIG[j, 1:], a[j] - a[i])


def passing_branch(p, f, stats):
    sf = SIG @ f; c = sf % p; a = (sf - c) // p
    cls = {cc: np.nonzero(c == cc)[0] for cc in range(p)}
    order = sorted([cc for cc in range(1, p) if len(cls[cc])], key=lambda cc: len(cls[cc]))
    base, fours = [], []
    for cc in range(1, (p - 1) // 2 + 1):
        idx = cls[cc]
        if 2 <= len(idx) <= 3:
            base += [pair_eq(idx[0], j, a) for j in idx[1:]]
        elif len(idx) == 4:
            fours.append(idx)
    branches = [[]]
    for idx in fours[:3]:
        i1, i2, i3, i4 = idx
        opts = [[pair_eq(i1, i2, a), pair_eq(i3, i4, a)], [pair_eq(i1, i3, a), pair_eq(i2, i4, a)],
                [pair_eq(i1, i4, a), pair_eq(i2, i3, a)]]
        branches = [b + o for b in branches for o in opts]
    surv = []
    for br in branches:
        sol = lin_solve(base + br, p)
        if sol is None:
            stats['empty'] = stats.get('empty', 0) + 1
            continue
        t0, Bm = sol; d = Bm.shape[0]
        stats[d] = stats.get(d, 0) + 1
        heads = [None] if d <= 4 else list(range(p))
        for h in heads:
            rest = d if h is None else d - 1
            Z = (np.array(list(itertools.product(range(p), repeat=rest)), dtype=np.int64).reshape(-1, rest)
                 if rest else np.zeros((1, 0), dtype=np.int64))
            if h is not None:
                Z = np.concatenate([np.full((len(Z), 1), h, dtype=np.int64), Z], axis=1)
            t = (t0[None, :] + Z @ Bm) % p if d else t0[None, :].copy()
            t = filt(t, cls, order, a, p)
            if len(t):
                surv.append(t)
    if not surv:
        return np.zeros((0, 6), dtype=np.int64), np.zeros((0, p), dtype=np.int64)
    t = np.unique(np.concatenate(surv), axis=0)
    idx0 = cls[0]
    K0 = (a[idx0][None, :] + t @ SIG[idx0, 1:].T) % p
    n0 = np.zeros((len(t), p), dtype=np.int64)
    np.add.at(n0, (np.repeat(np.arange(len(t)), len(idx0)), K0.ravel()), 1)
    mu = (f[None, :] + p * np.concatenate([np.zeros((len(t), 1), dtype=np.int64), t], axis=1)) % (p * p)
    return mu, n0


def run(p):
    t1 = time.time(); stats = {}; forms = bad_forms(p, 2)
    tot = np.zeros(5, dtype=np.int64); sh = {}; maxz = maxnz = 0; allmu = []
    for f in forms:
        cm = np.bincount((SIG @ f) % p, minlength=p)
        maxz, maxnz = max(maxz, int(cm[0])), max(maxnz, int(cm[1:].max()))
        mu, n0 = passing_branch(p, f, stats)
        if not len(mu):
            continue
        a, b, c_ = flags_n0(n0, p)
        tot += np.array([len(mu), a.sum(), b.sum(), c_.sum(), (a | b | c_).sum()])
        allmu.append(mu)
        for r in n0:
            nz = [k for k in range(1, p) if r[k]]
            key = (int(r[0]), tuple(int(r[k]) for k in nz),
                   'pair at +-k0' if len(nz) == 2 and (nz[0] + nz[1]) % p == 0 else f'at {nz}')
            sh[key] = sh.get(key, 0) + 1
    if allmu:
        mu = np.concatenate(allmu)
        bad, okq, a, b, c_ = flags_mu(mu, p, 2)
        recheck = bool(bad.all() and okq.all() and not (a | b | c_).any()) if not tot[4] else None
    else:
        recheck = 'no passing lift'
    print(f'q {p * p}: bad forms {len(forms)}, lifts {len(forms) * p ** 5}, passing {tot[0]}, a\' {tot[1]} '
          f'b\' {tot[2]} c\' {tot[3]} any {tot[4]}; largest class 0 {maxz}, largest nonzero class {maxnz}; '
          f'branch dimensions {dict(sorted(stats.items(), key=str))}; direct recheck of the survivors: {recheck}; '
          f'{time.time() - t1:.1f} s', flush=True)
    for k, v in sorted(sh.items(), key=str):
        print(f'    class 0: sub-class 0 of {k[0]}, nonzero sub-classes of sizes {k[1]} {k[2]}: {v} lifts', flush=True)


if __name__ == '__main__':
    for p in map(int, sys.argv[1:]):
        run(p)
