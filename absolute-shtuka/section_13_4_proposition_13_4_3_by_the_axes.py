"""Proposition 13.4.3 by hand: the facts its proof by the axes uses, checked exactly (25 December 2026).

Pinned:
- exactly (sympy matrices over Q(i, sqrt 2)): F0 = (1 + i sigma_x + i sigma_y + i sigma_z)/2 acts on the axes by
  conjugation as z -> y -> x -> z; the quarter turn Q_+ = exp(-i pi sigma_z/4) sends y to -x, and Q_- = exp(i pi sigma_z/4)
  sends y to x; so with a = F0(z) = y and b = F0^2(z) = x, Q_chi(a) = -chi b, the constant c = -1 of the proof;
- exactly (integers): with eta = zeta_(8n), Q_chi = diag(eta^(-chi n), eta^(chi n)) and Z(b) = diag(eta^(-8b), eta^(8b)),
  so E(m) = +-Q_chi Z(b) exactly when m = chi n + 8b (mod 4n); this holds for every unit m modulo 4n at n = 5, 7, 9, 11,
  13, 15, 17, 21 with chi = +1 exactly when n m = 1 (mod 4) and b = m 8^-1 (mod n);
- as a screen (floating point, to 1e-9): 8 tr W = +-T_G(beta) on 300 seeded six-tuples at each of the eight levels 4n,
  with beta_k = theta_k m_k 8^-1 and G read from (chi_1 chi_3 chi_5, chi_2 chi_4 chi_6) as in Proposition 13.4.3; the
  identity itself is checked exactly by the archive's program of Proposition 13.4.3.
"""
import random, cmath
import numpy as np
import sympy
from sympy import I, Matrix, eye, exp, pi, simplify

ok = True
sx = Matrix([[0, 1], [1, 0]]); sy = Matrix([[0, -I], [I, 0]]); sz = Matrix([[1, 0], [0, -1]])
F0 = (eye(2) + I * sx + I * sy + I * sz) / 2
conj = lambda U, s: simplify(U * s * U.inv())
a1 = conj(F0, sz) == sy and conj(F0, sy) == sx and conj(F0, sx) == sz
Qp = Matrix([[exp(-I * pi / 4), 0], [0, exp(I * pi / 4)]])
Qm = Qp.inv()
a2 = simplify(conj(Qp, sy) + sx) == Matrix.zeros(2) and simplify(conj(Qm, sy) - sx) == Matrix.zeros(2)
ok &= a1 and a2
print('F0 sends z -> y -> x -> z:', a1, '; Q_+ sends y to -x and Q_- sends y to x:', a2)

dec_ok = True
for n in (5, 7, 9, 11, 13, 15, 17, 21):
    N = 4 * n
    inv8 = pow(8, -1, n)
    for m in range(N):
        if sympy.gcd(m, N) != 1:
            continue
        chi = 1 if (n * m) % 4 == 1 else -1
        b = (m * inv8) % n
        dec_ok &= (m - chi * n - 8 * b) % N == 0
ok &= dec_ok
print('m = chi n + 8 b (mod 4n), so E(m) = +-Q_chi Z(m 8^-1), for every unit m at the eight levels 4n:', dec_ok)

rng = random.Random(20261225)
TAIL = {(-1, -1): 'I', (1, -1): 'Ga', (-1, 1): 'Gb', (1, 1): 'Gc'}
F0n = np.array([[0.5 + 0.5j, 0.5 + 0.5j], [-0.5 + 0.5j, 0.5 - 0.5j]])
assert np.allclose(F0n, np.array(F0.evalf().tolist(), dtype=complex))
sxn = np.array([[0, 1], [1, 0]]); syn = np.array([[0, -1j], [1j, 0]]); szn = np.array([[1, 0], [0, -1]])
Gn = {'I': np.eye(2), 'Ga': -1j * sxn, 'Gb': -1j * szn, 'Gc': -1j * syn}
Hn = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
num_ok = True
for n in (5, 7, 9, 11, 13, 15, 17, 21):
    N = 4 * n
    units = [u for u in range(N) if sympy.gcd(u, N) == 1]
    inv8 = pow(8, -1, n)
    for trial in range(300):
        m = [rng.choice(units) for _ in range(6)]
        chi = [1 if (n * mk) % 4 == 1 else -1 for mk in m]
        c1, c2, c3, c4, c5, c6 = chi
        th = [1, -c1, -c2, c1 * c3, c2 * c4, -c1 * c3 * c5]
        tail = TAIL[(c1 * c3 * c5, c2 * c4 * c6)]
        beta = [(th[k] * m[k] * inv8) % n for k in range(6)]
        W = np.eye(2, dtype=complex)
        for mk in m:
            W = W @ F0n @ np.diag([cmath.exp(-1j * cmath.pi * mk / N), cmath.exp(1j * cmath.pi * mk / N)])
        T = 8 * np.trace(W)
        V = np.eye(2, dtype=complex)
        for k in range(6):
            Zk = np.diag([cmath.exp(-2j * cmath.pi * beta[k] / n), cmath.exp(2j * cmath.pi * beta[k] / n)])
            V = V @ (Hn @ Zk @ Hn if k % 2 == 0 else Zk)
        TG = 8 * np.trace(V @ Gn[tail])
        num_ok &= bool(abs(T - TG) < 1e-9 or abs(T + TG) < 1e-9)
ok &= num_ok
print('screen: 8 tr W = +-T_G(beta) on 300 seeded six-tuples at each of the eight levels 4n:', num_ok)
print('ALL HOLD:', ok)
