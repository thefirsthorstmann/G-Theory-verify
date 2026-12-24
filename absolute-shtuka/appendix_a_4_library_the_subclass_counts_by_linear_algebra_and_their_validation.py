"""Checks no statement by itself; it is the helper module of
appendix_a_4_second_program_the_subclass_counts_from_121_to_961_by_linear_algebra.py, the program by linear algebra of
Table A.3 from 121 to 961 in the proof of Proposition A.4.3 of C. Horstmann, "The Absolute Shtuka on Discrete Terms"
(2026), version 7, doi:10.5281/zenodo.25584453; run with the mode validate, it validates the method.

The statement. Let p be an odd prime with p^e dividing the level exactly, e >= 2, and q1 = p^(e-1). For a lift mu~
modulo p^e of a bad six-tuple mu modulo q1 (Definition A.3.3), condition Q of Lemma A.4.2(iii) asks that for every class
c != 0 (mod q1) of s.mu~ the p sub-classes c + q1 k, k modulo p, are all occupied or none holds exactly one sign vector;
the cases (a'), (b') and (c') of Lemma A.4.2(ii) are admitted or excluded by the occupancy of the sub-classes q1 k of
the class of 0 (Lemma A.4.2(iii)). Table A.3 gives, at each modulus p^e, the bad normal forms, their lifts, the lifts
that satisfy Q and the number of these admitting each case; the rows from 121 to 961, with the shape of the class of 0
on every passing lift and the largest classes among the bad forms, enter the proof of Proposition A.4.3.

The method. Linear algebra over F_p. For a bad normal form f modulo q1 and lifts f + q1 t (t in F_p^5), a nonzero class
with n = 2 or 3 members (n < p) passes Q exactly when all its members share one sub-class, which is the linear system
(s'_1 - s'_j).t = a_j - a_1 (mod p); these systems are solved by Gaussian elimination, only the affine solution space is
enumerated, every nonzero class is then imposed as a filter (Q exactly as stated), and the class of 0 is read on the
survivors.

Usage: python3 appendix_a_4_library_the_subclass_counts_by_linear_algebra_and_their_validation.py MODE. Mode
validate: a direct enumeration at 25 and 27 against the orbits of the passing lifts, vectorized; the invariance of the
flags on every passing lift under random scalings, sign changes and permutations; the counts at 121 and 169, which
appendix_a_4_second_program_the_subclass_counts_by_class_filtering.py also computes; and the shape of the class of 0 at
169. Mode high: 289, 361, 529, 841 and 961 without the branching of
appendix_a_4_second_program_the_subclass_counts_from_121_to_961_by_linear_algebra.py. It prints its comparisons and the
time; the exit status is 0 in every case. Runtime of the mode validate about 2 minutes.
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
        if not np.any(np.bincount((SIG @ f) % q1, minlength=q1) == 1):
            out.append(f)
    return out


def lin_solve(eqs, p, nv=5):
    rows = [[int(x) % p for x in c] + [int(r) % p] for c, r in eqs]
    piv, r = [], 0
    for col in range(nv):
        pr = next((i for i in range(r, len(rows)) if rows[i][col]), None)
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = pow(rows[r][col], -1, p)
        rows[r] = [(x * inv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col]:
                fc = rows[i][col]
                rows[i] = [(x - fc * y) % p for x, y in zip(rows[i], rows[r])]
        piv.append(col); r += 1
    if any(rows[i][nv] for i in range(r, len(rows))):
        return None
    free = [c for c in range(nv) if c not in piv]
    t0 = [0] * nv
    for i, col in enumerate(piv):
        t0[col] = rows[i][nv]
    basis = []
    for fc in free:
        v = [0] * nv; v[fc] = 1
        for i, col in enumerate(piv):
            v[col] = (-rows[i][fc]) % p
        basis.append(v)
    return np.array(t0, dtype=np.int64), np.array(basis, dtype=np.int64).reshape(len(free), nv)


def flags_n0(n0, p):
    sq = {(x * x) % p for x in range(1, p)}
    S_ = [k for k in range(1, p) if k in sq]; N_ = [k for k in range(1, p) if k not in sq]
    a = np.all(n0[:, 1:] > 0, axis=1); c_ = ~np.any(n0[:, 1:] == 1, axis=1)
    eS, eN = np.any(n0[:, S_] == 0, axis=1), np.any(n0[:, N_] == 0, axis=1)
    sS, sN = np.any(n0[:, S_] == 1, axis=1), np.any(n0[:, N_] == 1, axis=1)
    b = ~(eS & eN) & ~(eS & sS) & ~(eN & sN)
    return a, b, c_


def flags_mu(mus, p, e):
    q1, q = p ** (e - 1), p ** e
    w = (mus @ SIG.T) % q
    cnt = np.bincount((np.arange(len(mus))[:, None] * q + w).ravel(), minlength=len(mus) * q).reshape(len(mus), q)
    okq = np.ones(len(mus), dtype=bool)
    for c in range(1, q1):
        sub = cnt[:, [c + q1 * k for k in range(p)]]
        okq &= np.all(sub > 0, axis=1) | ~np.any(sub == 1, axis=1)
    bad = ~np.any(cnt.reshape(len(mus), p, q1).sum(axis=1) == 1, axis=1)
    a, b, c_ = flags_n0(cnt[:, [q1 * k for k in range(p)]], p)
    return bad, okq, a, b, c_


def passing_linear(p, e, f, stats):
    q1 = p ** (e - 1)
    sf = SIG @ f; c = sf % q1; a = (sf - c) // q1
    cls = {cc: np.nonzero(c == cc)[0] for cc in range(q1)}
    eqs = []
    for cc in range(1, q1):
        idx = cls[cc]
        if 2 <= len(idx) <= 3 and len(idx) < p:
            for j in idx[1:]:
                eqs.append((SIG[idx[0], 1:] - SIG[j, 1:], a[j] - a[idx[0]]))
    sol = lin_solve(eqs, p)
    if sol is None:
        stats['inconsistent'] = stats.get('inconsistent', 0) + 1
        return np.zeros((0, 6), dtype=np.int64), np.zeros((0, p), dtype=np.int64)
    t0, Bm = sol
    d = Bm.shape[0]
    stats[d] = stats.get(d, 0) + 1
    order = sorted([cc for cc in range(1, q1) if len(cls[cc])], key=lambda cc: len(cls[cc]))
    surv = []
    zs_head = [()] if d <= 4 else [(z0,) for z0 in range(p)]
    for head in zs_head:
        rest = d - len(head)
        Z = np.array(list(itertools.product(range(p), repeat=rest)), dtype=np.int64).reshape(-1, rest)
        if head:
            Z = np.concatenate([np.full((len(Z), 1), head[0], dtype=np.int64), Z], axis=1)
        t = (t0[None, :] + Z @ Bm) % p if d else t0[None, :].copy()
        for cc in order:
            idx = cls[cc]
            K = np.sort((a[idx][None, :] + t @ SIG[idx, 1:].T) % p, axis=1)
            eq = K[:, 1:] == K[:, :-1]
            partner = np.zeros(K.shape, dtype=bool); partner[:, 1:] |= eq; partner[:, :-1] |= eq
            t = t[((1 + (~eq).sum(axis=1)) == p) | np.all(partner, axis=1)]
            if not len(t):
                break
        if len(t):
            surv.append(t)
    if not surv:
        return np.zeros((0, 6), dtype=np.int64), np.zeros((0, p), dtype=np.int64)
    t = np.concatenate(surv)
    idx0 = cls[0]
    K0 = (a[idx0][None, :] + t @ SIG[idx0, 1:].T) % p
    n0 = np.zeros((len(t), p), dtype=np.int64)
    np.add.at(n0, (np.repeat(np.arange(len(t)), len(idx0)), K0.ravel()), 1)
    mu = (f[None, :] + q1 * np.concatenate([np.zeros((len(t), 1), dtype=np.int64), t], axis=1)) % (p * q1)
    return mu, n0


def run(p, e, shapes=False):
    t1 = time.time(); stats = {}
    forms = bad_forms(p, e)
    mus, tot, sh, maxz, maxnz = [], np.zeros(5, dtype=np.int64), {}, 0, 0
    q1 = p ** (e - 1)
    for f in forms:
        cm = np.bincount((SIG @ f) % q1, minlength=q1)
        maxz, maxnz = max(maxz, int(cm[0])), max(maxnz, int(cm[1:].max()))
        mu, n0 = passing_linear(p, e, f, stats)
        if not len(mu):
            continue
        a, b, c_ = flags_n0(n0, p)
        tot += np.array([len(mu), a.sum(), b.sum(), c_.sum(), (a | b | c_).sum()])
        mus.append(mu)
        if shapes:
            for r in n0:
                nz = [k for k in range(1, p) if r[k]]
                key = (int(r[0]), tuple(int(r[k]) for k in nz),
                       'pair at +-k0' if len(nz) == 2 and (nz[0] + nz[1]) % p == 0 else f'at {nz}')
                sh[key] = sh.get(key, 0) + 1
    print(f'q {p ** e}: bad forms {len(forms)}, lifts {len(forms) * p ** 5}, passing {tot[0]}, a\' {tot[1]} b\' {tot[2]} '
          f'c\' {tot[3]} any {tot[4]}; largest class 0 {maxz}, largest nonzero class {maxnz}; solution-space '
          f'dimensions {dict(sorted(stats.items(), key=str))}; {time.time() - t1:.1f} s', flush=True)
    for k, v in sorted(sh.items(), key=str):
        print(f'    class 0: sub-class 0 of {k[0]}, nonzero sub-classes of sizes {k[1]} {k[2]}: {v} lifts', flush=True)
    return (np.concatenate(mus) if mus else np.zeros((0, 6), dtype=np.int64)), tot


def canon_codes(mus, q):
    inv = np.zeros(q, dtype=np.int64)
    for x in range(1, q):
        if math.gcd(x, q) == 1:
            inv[x] = pow(x, -1, q)
    best = None
    for j in range(6):
        v = (inv[mus[:, j]][:, None] * mus) % q
        v = np.sort(np.minimum(v, q - v), axis=1)
        code = np.zeros(len(mus), dtype=np.int64)
        for i in range(6):
            code = code * q + v[:, i]
        best = code if best is None else np.minimum(best, code)
    return best


def brute(p, e):
    q = p ** e
    U = np.array([x for x in range(q) if x % p], dtype=np.int64)
    G = np.array(np.meshgrid(*([U] * 5), indexing='ij')).reshape(5, -1).T
    allc = []
    for i in range(0, len(G), 250000):
        m = np.concatenate([np.ones((len(G[i:i + 250000]), 1), dtype=np.int64), G[i:i + 250000]], axis=1)
        bad, okq, a, b, c_ = flags_mu(m, p, e)
        sel = bad & okq
        code = canon_codes(m[sel], q)
        allc.append(code * 8 + 4 * a[sel] + 2 * b[sel] + c_[sel])
    comb = np.unique(np.concatenate(allc))
    codes = np.unique(comb // 8)
    return codes, len(codes) == len(comb)


def main(mode):
    t0 = time.time()
    if mode == 'validate':
        for p, e in ((5, 2), (3, 3)):
            mu, tot = run(p, e)
            lc = np.unique(canon_codes(mu, p ** e))
            codes, constant = brute(p, e)
            print(f'  brute force at {p ** e}: passing orbits {len(codes)}, orbits met by the passing lifts {len(lc)}, '
                  f'equal: {np.array_equal(codes, lc)}; flags constant on each orbit: {constant}', flush=True)
            rng = np.random.default_rng(5)
            fl0 = np.stack(flags_mu(mu, p, e), axis=1)
            same = True
            for _ in range(40):
                q = p ** e; U = np.array([x for x in range(q) if x % p])
                img = np.take_along_axis((U[rng.integers(0, len(U), size=(len(mu), 1))] *
                                          rng.choice([-1, 1], size=mu.shape) * mu) % q,
                                         np.argsort(rng.random(mu.shape), axis=1), axis=1)
                same &= bool(np.all(np.stack(flags_mu(img, p, e), axis=1) == fl0))
            print(f'  flags of all {len(mu)} passing lifts unchanged under 40 random group elements each: {same}')
        for p in (11, 13):
            mu, tot = run(p, 2, shapes=True)
            rng = np.random.default_rng(6); q = p * p; U = np.array([x for x in range(q) if x % p])
            fl0 = np.stack(flags_mu(mu, p, 2), axis=1); same = True
            for _ in range(200):
                img = np.take_along_axis((U[rng.integers(0, len(U), size=(len(mu), 1))] *
                                          rng.choice([-1, 1], size=mu.shape) * mu) % q,
                                         np.argsort(rng.random(mu.shape), axis=1), axis=1)
                same &= bool(np.all(np.stack(flags_mu(img, p, 2), axis=1) == fl0))
            print(f'  every passing lift at {q}: bad {fl0[:, 0].all()}, Q {fl0[:, 1].all()}, admissible none '
                  f'{not fl0[:, 2:].any()}; unchanged under 200 random group elements each: {same}', flush=True)
    else:
        for p in (17, 19, 23, 29, 31):
            run(p, 2, shapes=True)
    print(f'time {time.time() - t0:.1f} s')


if __name__ == '__main__':
    main(sys.argv[1])
