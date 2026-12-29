"""27 December 2026. At a level point the commuting twists are the multiples of the powers of the
twist by the field Q(i)[V], V the step, and some of them have a leg over an odd prime.

Exact arithmetic in Q(z), z a primitive 4N-th root of unity (N = 7 or 9), as polynomials in z modulo the
cyclotomic polynomial; i = z^N and zeta_2N = z^2.  The twist of the division (N, b) with frame F and starting
unit m is Phi = G0.sigma, G0 = F.diag(zeta_2N^-m, zeta_2N^m), sigma(zeta_2N) = zeta_2N^b', sigma(i) = i, with
b' = b modulo N and b' odd.  The program checks, for both letters, the units m = 1, 2 and two third turns:
 (1) the step V = Phi^6 is linear, 8.tr V = -5 (N = 7) and 1 (N = 9), det V = 1, 8V has integral entries;
 (2) the Q-dimension of the space of matrices M over Q(z) with M.G0 = G0.sigma(M) is 4, that is 2 over Q(i),
     and 1 and V span it;
 (3) det(V - c) = c^2 - t.c + 1 for integers c, with t = tr V;
 (4) for q = 11 and k with b^k = 11 modulo N, the map X.sigma^k with X = (V - c).G0.sigma(G0)...sigma^(k-1)(G0)
     commutes with Phi, for c = -1 at N = 7 (det(V + 1) = 11/8) and c = 3 at N = 9 (det(V - 3) = 77/8).
"""
from fractions import Fraction as Fr
import itertools

def cyclo(N):                      # Phi_4N for N = 7, 9 as coefficient lists, lowest degree first
    return {7: [1, 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1], 9: [1, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 1]}[N]

class Field:
    def __init__(self, N):
        self.N, self.mod, self.deg = N, cyclo(N), 12
        self.zpow = {}
    def red(self, a):
        a = list(a)
        for e in range(len(a) - 1, self.deg - 1, -1):
            c = a[e]
            if c:
                for j in range(self.deg + 1): a[e - self.deg + j] -= c * self.mod[j]
        a = a[:self.deg]; return tuple(a + [Fr(0)] * (self.deg - len(a)))
    def mul(self, a, b):
        c = [Fr(0)] * (2 * self.deg - 1)
        for x, u in enumerate(a):
            if u:
                for y, v in enumerate(b):
                    if v: c[x + y] += u * v
        return self.red(c)
    def add(self, a, b): return tuple(x + y for x, y in zip(a, b))
    def sub(self, a, b): return tuple(x - y for x, y in zip(a, b))
    def const(self, q): return tuple([Fr(q)] + [Fr(0)] * (self.deg - 1))
    def z(self, e):                # z^e for any integer e
        e %= 4 * self.N
        if e not in self.zpow: self.zpow[e] = self.red([Fr(0)] * e + [Fr(1)])
        return self.zpow[e]
    def sigma(self, a, B):         # z -> z^B
        out = self.const(0)
        for e, u in enumerate(a):
            if u: out = self.add(out, tuple(u * w for w in self.z(e * B)))
        return out

def mm(K, A, B):
    return [[K.add(K.mul(A[i][0], B[0][j]), K.mul(A[i][1], B[1][j])) for j in (0, 1)] for i in (0, 1)]
def msig(K, A, B): return [[K.sigma(x, B) for x in row] for row in A]
def det(K, A): return K.sub(K.mul(A[0][0], A[1][1]), K.mul(A[0][1], A[1][0]))
def rational(K, a): return a[0] if all(x == 0 for x in a[1:]) else None

def turn(K, a0, b, c, d):          # (a0 + i(b.sx + c.sy + d.sz))/2 with i = z^N
    h, i = Fr(1, 2), K.z(K.N)
    g = lambda re, im: K.add(K.const(h * re), tuple(h * im * w for w in i))
    return [[g(a0, d), g(c, b)], [g(-c, b), g(a0, -d)]]

def qrank(rows):                   # rank over Q of a list of rows of Fractions
    rows = [list(r) for r in rows]; rk = 0; ncol = len(rows[0])
    for c in range(ncol):
        pv = next((k for k in range(rk, len(rows)) if rows[k][c] != 0), None)
        if pv is None: continue
        rows[rk], rows[pv] = rows[pv], rows[rk]
        inv = 1 / rows[rk][c]; rows[rk] = [x * inv for x in rows[rk]]
        for k in range(len(rows)):
            if k != rk and rows[k][c] != 0:
                f = rows[k][c]; rows[k] = [x - f * y for x, y in zip(rows[k], rows[rk])]
        rk += 1
    return rk

def commutant_dimension(K, G0, B):
    """Q-dimension of {M : M.G0 = G0.sigma_B(M)}: 48 unknowns, the map M -> M.G0 - G0.sigma(M) on a basis."""
    cols = []
    for (i, j, e) in itertools.product((0, 1), (0, 1), range(12)):
        M = [[K.const(0), K.const(0)], [K.const(0), K.const(0)]]; M[i][j] = K.z(e)
        L, R = mm(K, M, G0), mm(K, G0, msig(K, M, B))
        cols.append([x for a in (0, 1) for b in (0, 1) for x in K.sub(L[a][b], R[a][b])])
    return 48 - qrank([list(r) for r in zip(*cols)])

ok = True
for N, letters, cleg in ((7, (3, 5), -1), (9, (2, 5), 3)):
    K = Field(N)
    for b, m, signs in itertools.product(letters, (1, 2), ((-1, -1, -1, -1), (1, 1, -1, 1))):
        B = next(x for x in range(1, 4 * N) if x % N == b % N and x % 4 == 1)
        Fm = turn(K, *signs); z2 = lambda e: K.z(2 * e)
        E = [[z2(-m), K.const(0)], [K.const(0), z2(m)]]
        G0 = mm(K, Fm, E)
        it = [G0]
        for _ in range(5): it.append(msig(K, it[-1], B))          # sigma^j(G0)
        V = it[0]
        for j in range(1, 6): V = mm(K, V, it[j])
        t = rational(K, K.add(V[0][0], V[1][1])); dV = rational(K, det(K, V))
        integral = all(x.denominator == 1 for row in V for a in row for x in (8 * y for y in a))
        commutes = mm(K, V, G0) == mm(K, G0, msig(K, V, B))
        dim = commutant_dimension(K, G0, B)
        one = [[K.const(1), K.const(0)], [K.const(0), K.const(1)]]
        independent = any(V[0][1][e] != 0 for e in range(12)) or V[0][0] != V[1][1]
        dets = []
        for c in range(-3, 4):
            Vc = [[K.sub(V[0][0], K.const(c)), V[0][1]], [V[1][0], K.sub(V[1][1], K.const(c))]]
            dc = rational(K, det(K, Vc)); dets.append(dc); ok &= (dc == c * c - t * c + 1)
        k = next(k for k in range(6) if pow(b, k, N) == 11 % N)
        X = [[K.sub(V[0][0], K.const(cleg)), V[0][1]], [V[1][0], K.sub(V[1][1], K.const(cleg))]]
        for j in range(k): X = mm(K, X, it[j])
        sk = it[k % 6] if k < 6 else None                          # sigma^k(G0)
        partner = mm(K, G0, msig(K, X, B)) == mm(K, X, sk)
        dleg = cleg * cleg - t * cleg + 1
        ok &= (t == (Fr(-5, 8) if N == 7 else Fr(1, 8))) and dV == 1 and integral and commutes and dim == 4
        ok &= independent and partner and dleg == (Fr(11, 8) if N == 7 else Fr(77, 8))
        print("N=%d b=%d m=%d turn=%s  8trV=%s detV=%s 8V integral=%s V commutes=%s  dim_Q commutant=%d  "
              "k(11)=%d partner (V-(%d)).Phi^k commutes=%s  det(V-(%d))=%s  64(t^2-4)=%s"
              % (N, b, m, signs, 8 * t, dV, integral, commutes, dim, k, cleg, partner, cleg, dleg, 64 * (t * t - 4)))
        print("      8.det(V-c), c=-3..3:", [str(8 * x) for x in dets])
print("all checks hold:", ok)
