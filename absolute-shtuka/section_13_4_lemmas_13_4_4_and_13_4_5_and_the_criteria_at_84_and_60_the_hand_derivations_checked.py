"""The derivations by hand in Proposition 13.4.3, Lemmas 13.4.4 and 13.4.5 and the criteria at 84 and 60, checked
exactly (25 December 2026).

Pinned, all exact (integers, rationals and Laurent polynomials):
- (a) the signs of Proposition 13.4.3: with theta = (1, -chi_1, -chi_2, chi_1 chi_3, chi_2 chi_4, -chi_1 chi_3 chi_5) and
  the tail read from (chi_1 chi_3 chi_5, chi_2 chi_4 chi_6), gamma_k = -chi_k theta_(k-1) theta_(k+1) at every place
  for all 64 patterns chi, where gamma is -1 at place 1 for Ga, at place 6 for Gb and at both for Gc;
- (b) the transfer form of the two-axis word: 8 tr(X(b_1) Z(b_2) X(b_3) Z(b_4) X(b_5) Z(b_6) G) equals
  c_G sum_J (-1)^E(J) gamma_J x^(sigma_J), with x_k = zeta^(b_k), c_G = 1, -i, -i, -1 for I, Ga, Gb, Gc, as an identity
  of Laurent polynomials in x_1, ..., x_6 with coefficients in Q(i);
- (c) the change of representatives: for every set J' and every set N of places and every tail,
  (-1)^E(J' + N) gamma_(J' + N) = (-1)^E(N) gamma_N (-1)^E(J') prod_(k in J') eps_(k-1) eps_(k+1) gamma_k,
  with eps_k = -1 exactly on N (J' + N the symmetric difference);
- (d) Lemma 13.4.5(ii): S_k = -chi_k e_(k-1) e_k with e_k = sgn(m_(k+1)/m_k) equals
  delta_k sgn(t_k/t_(k-1)) sgn(t_(k+1)/t_k), on 20,000 seeded six-tuples at each of 28, 44, 52 and 68, and the scaling by
  a unit u = 1 (mod 4) fixes S and multiplies the classes by u; Lemma 13.4.5(i): s = S with S_k = -chi_k nu_(k-1) nu_(k+1)
  on 20,000 seeded six-tuples at each of 20, 36, 60 and 84;
- (e) the splitting at 60 and 84: with the terms grouped by |J| modulo 3 into F_0, F_1, F_2 (class functions of
  r = c(J) read modulo 5 or 7), the complement gives F_0(-r) = Pi s F_0(r) and F_1(r) = Pi s F_2(-r), so that
  B = A - Pi s * conj(A) for A = F_0 - F_2, B = F_1 - F_2, on every placement of distinct classes and every sign datum
  with all representatives = 1 (mod 3), at n = 15 (type X and type Y) and n = 21.
"""
import itertools, random
import sympy

ok = True
PL = range(6)


def E(S):
    return sum(1 for k in PL if k in S and (k + 1) % 6 in S)


def gam_of(tail):
    g = [1] * 6
    if tail in ('Ga', 'Gc'):
        g[0] = -1
    if tail in ('Gb', 'Gc'):
        g[5] = -1
    return g


TAIL = {(-1, -1): 'I', (1, -1): 'Ga', (-1, 1): 'Gb', (1, 1): 'Gc'}
a_ok = True
for chi in itertools.product([1, -1], repeat=6):
    c1, c2, c3, c4, c5, c6 = chi
    th = [1, -c1, -c2, c1 * c3, c2 * c4, -c1 * c3 * c5]
    tail = TAIL[(c1 * c3 * c5, c2 * c4 * c6)]
    g = gam_of(tail)
    a_ok &= all(g[k] == -chi[k] * th[(k - 1) % 6] * th[(k + 1) % 6] for k in PL)
ok &= a_ok
print('(a) gamma_k = -chi_k theta_(k-1) theta_(k+1) at every place, for all 64 patterns chi:', a_ok)

# (b) the transfer form, as Laurent polynomials
xs = sympy.symbols('x1:7')
I2 = sympy.eye(2)
Bm = sympy.Matrix([[1, 1], [1, -1]])
Gm = {'I': I2, 'Ga': -sympy.I * sympy.Matrix([[0, 1], [1, 0]]), 'Gb': -sympy.I * sympy.Matrix([[1, 0], [0, -1]]),
      'Gc': -sympy.I * sympy.Matrix([[0, -sympy.I], [sympy.I, 0]])}
cG = {'I': 1, 'Ga': -sympy.I, 'Gb': -sympy.I, 'Gc': -1}
b_ok = True
for tail in ('I', 'Ga', 'Gb', 'Gc'):
    W = I2
    for k in PL:
        Zk = sympy.diag(1 / xs[k], xs[k])
        if k % 2 == 0:
            W = W * (Bm * Zk * Bm / 2)
        else:
            W = W * Zk
    lhs = sympy.expand(8 * (W * Gm[tail]).trace())
    g = gam_of(tail)
    rhs = 0
    for J in itertools.product([0, 1], repeat=6):
        S = {k for k in PL if J[k]}
        w = (-1) ** E(S)
        for k in S:
            w *= g[k]
        mon = 1
        for k in PL:
            mon *= xs[k] if J[k] else 1 / xs[k]
        rhs += w * mon
    rhs = sympy.expand(cG[tail] * rhs)
    b_ok &= sympy.simplify(lhs - rhs) == 0
ok &= b_ok
print('(b) 8 tr(X Z X Z X Z G) = c_G sum_J (-1)^E(J) gamma_J x^sigma_J for the four tails:', b_ok)

# (c) the change of representatives
c_ok = True
for tail in ('I', 'Ga', 'Gb', 'Gc'):
    g = gam_of(tail)
    for Jb in range(64):
        Jp = {k for k in PL if (Jb >> k) & 1}
        for Nb in range(64):
            N = {k for k in PL if (Nb >> k) & 1}
            eps = [-1 if k in N else 1 for k in PL]
            J = Jp ^ N
            lhs = (-1) ** E(J)
            for k in J:
                lhs *= g[k]
            rhs = (-1) ** E(N)
            for k in N:
                rhs *= g[k]
            rhs *= (-1) ** E(Jp)
            for k in Jp:
                rhs *= eps[(k - 1) % 6] * eps[(k + 1) % 6] * g[k]
            c_ok &= lhs == rhs
ok &= c_ok
print('(c) the weight of J = J\' + N is (-1)^E(N) gamma_N times (-1)^E(J\') delta_J\' with delta_k = eps_(k-1) eps_(k+1) gamma_k:', c_ok)

# (d) Lemma 13.4.5
rng = random.Random(20261225)
H = {7: {1, 2, 4}, 11: {1, 3, 4, 5, 9}, 13: {pow(2, i, 13) for i in range(6)}, 17: set(range(1, 9))}


def chis(m, n):
    return [1 if (n * mk) % 4 == 1 else -1 for mk in m]


def theta_tail(chi):
    c1, c2, c3, c4, c5, c6 = chi
    th = [1, -c1, -c2, c1 * c3, c2 * c4, -c1 * c3 * c5]
    return th, TAIL[(c1 * c3 * c5, c2 * c4 * c6)]


d_ok = True
for p in (7, 11, 13, 17):
    N = 4 * p
    units = [u for u in range(N) if sympy.gcd(u, N) == 1]
    sg = lambda v: 1 if v % p in H[p] else -1
    inv8 = pow(8, -1, p)
    for trial in range(20000):
        m = [rng.choice(units) for _ in PL]
        chi = chis(m, p)
        th, tail = theta_tail(chi)
        g = gam_of(tail)
        beta = [(th[k] * m[k] * inv8) % p for k in PL]
        eight_beta = [(8 * b) % p for b in beta]
        t = [v if v <= (p - 1) // 2 else p - v for v in eight_beta]
        eps = [1 if eight_beta[k] == t[k] else -1 for k in PL]
        delta = [eps[(k - 1) % 6] * eps[(k + 1) % 6] * g[k] for k in PL]
        e = [sg(m[(k + 1) % 6] * pow(m[k], -1, p)) for k in PL]
        S = [-chi[k] * e[(k - 1) % 6] * e[k] for k in PL]
        S2 = [delta[k] * sg(t[k] * pow(t[(k - 1) % 6], -1, p)) * sg(t[(k + 1) % 6] * pow(t[k], -1, p)) for k in PL]
        d_ok &= S == S2
        u = rng.choice([v for v in units if v % 4 == 1])
        mu = [(u * x) % N for x in m]
        chiu = chis(mu, p)
        eu = [sg(mu[(k + 1) % 6] * pow(mu[k], -1, p)) for k in PL]
        Su = [-chiu[k] * eu[(k - 1) % 6] * eu[k] for k in PL]
        thu, _ = theta_tail(chiu)
        beta_u = [(thu[k] * mu[k] * inv8) % p for k in PL]
        cls = lambda v: min(v % p, (-v) % p)
        d_ok &= Su == S and all(cls(beta_u[k]) == cls(u * beta[k]) for k in PL)
for n in (5, 9, 15, 21):
    N = 4 * n
    units = [u for u in range(N) if sympy.gcd(u, N) == 1]
    inv8 = pow(8, -1, n)
    for trial in range(20000):
        m = [rng.choice(units) for _ in PL]
        chi = chis(m, n)
        th, tail = theta_tail(chi)
        g = gam_of(tail)
        nu = [(1 if mk % 3 == 1 else -1) if n >= 9 else (1 if mk % 5 in (1, 2) else -1) for mk in m]
        beta = [(th[k] * m[k] * inv8) % n for k in PL]
        eight_beta = [(8 * b) % n for b in beta]
        rep = [v if ((v % 3 == 1) if n >= 9 else (v % 5 in (1, 2))) else (-v) % n for v in eight_beta]
        eps = [1 if eight_beta[k] == rep[k] else -1 for k in PL]
        s = [eps[(k - 1) % 6] * eps[(k + 1) % 6] * g[k] for k in PL]
        S = [-chi[k] * nu[(k - 1) % 6] * nu[(k + 1) % 6] for k in PL]
        d_ok &= s == S
ok &= d_ok
print('(d) Lemma 13.4.5: S from the momenta equals delta read through the half systems at 28, 44, 52, 68, the scaling by u = 1 (mod 4) '
      'fixes S and multiplies the classes by u, and s = S at 20, 36, 60, 84 (20,000 seeded six-tuples at each):', d_ok)

# (e) the splitting at 60 and 84
e_ok = True
for n, q, reps in ((15, 5, [1, 4]), (15, 5, [7, 13, 1]), (21, 7, None)):
    if reps is None:
        placements = list(itertools.permutations([1, 4, 16, 64 % 21, 256 % 21, 1024 % 21]))   # the six classes +-2^j, rep = 1 mod 3
        placements = [tuple(v if v % 3 == 1 else (-v) % 21 for v in pl) for pl in placements]
    elif len(reps) == 2:
        placements = [pl for pl in itertools.product(reps, repeat=6) if sorted(pl).count(1) == 3]
    else:
        placements = [pl for pl in itertools.product(reps, repeat=6) if pl.count(7) == 1 and pl.count(13) == 2]
    for pl in placements:
        assert all(v % 3 == 1 for v in pl)
        for s in itertools.product([1, -1], repeat=6):
            Pis = 1
            for v in s:
                Pis *= v
            F = [[0] * q for _ in range(3)]
            for J in itertools.product([0, 1], repeat=6):
                Sset = {k for k in PL if J[k]}
                w = (-1) ** E(Sset)
                for k in Sset:
                    w *= s[k]
                x = sum(pl[k] if J[k] else -pl[k] for k in PL)
                r = x % q
                F[len(Sset) % 3][r] += w
            A = [F[0][r] - F[2][r] for r in range(q)]
            Bf = [F[1][r] - F[2][r] for r in range(q)]
            e_ok &= all(F[0][(-r) % q] == Pis * F[0][r] for r in range(q))
            e_ok &= all(F[1][r] == Pis * F[2][(-r) % q] for r in range(q))
            e_ok &= all(Bf[r] == A[r] - Pis * A[(-r) % q] for r in range(q))
ok &= e_ok
print('(e) the complement relations and B = A - Pi s * conj(A) at 60 (types Y and X) and 84, every placement and sign vector:', e_ok)
print('ALL HOLD:', ok)
