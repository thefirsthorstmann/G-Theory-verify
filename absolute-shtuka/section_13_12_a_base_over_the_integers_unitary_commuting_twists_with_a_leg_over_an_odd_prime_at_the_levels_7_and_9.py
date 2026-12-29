"""27 December 2026. At a level point there are commuting twists that keep the hermitian form and
have a leg over an odd prime.

Exact arithmetic in Q(z), z a primitive 4N-th root of unity (N = 7 or 9), as in section_13_12_a_base_over_the_integers_commuting_twists_with_a_leg_over_an_odd_prime_at_the_levels_7_and_9 (the field class and the
construction of the step V = Phi^6 are copied from that program).  For c = u + v.i in Z[i] put y = V - c and
x = y.(V^-1 - conj(c))^-1.  The program checks, for both letters, the units m = 1, 2 and two third turns:
 (1) det(V - c) = c^2 - t.c + 1 in Q(i), t = tr V;
 (2) x commutes with Phi (x.G0 = G0.sigma(x)) and x.x^dagger = 1, the dagger being the conjugate transpose for
     the complex conjugation z -> 1/z; so x.Phi^k commutes with Phi and keeps the hermitian form for every k;
 (3) det x = det(V - c)/conj(det(V - c));
and prints the factorization of the norm of 8.det(V - c), which shows over which primes x is not invertible.
"""
import itertools
from fractions import Fraction as Fr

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

def factor(n):
    n, out, p = abs(int(n)), {}, 2
    while p * p <= n:
        while n % p == 0: out[p] = out.get(p, 0) + 1; n //= p
        p += 1
    if n > 1: out[n] = out.get(n, 0) + 1
    return out
def gauss(K, a):                   # an element of Q(i) inside K as (re, im), or None
    if any(x != 0 for e, x in enumerate(a) if e not in (0, K.N)): return None
    return (a[0], a[K.N])
def adj(K, A): return [[A[1][1], K.sub(K.const(0), A[0][1])], [K.sub(K.const(0), A[1][0]), A[0][0]]]
def scal(K, A, q): return [[K.mul(x, q) for x in row] for row in A]

ok = True
CS = ((1, 1), (0, 1), (1, 2), (2, 1), (-1, 1), (0, 2))
for N, letters in ((7, (3, 5)), (9, (2, 5))):
    K = Field(N); i = K.z(N)
    for b, m, signs in itertools.product(letters, (1, 2), ((-1, -1, -1, -1), (1, 1, -1, 1))):
        B = next(x for x in range(1, 4 * N) if x % N == b % N and x % 4 == 1)
        Fm = turn(K, *signs)
        G0 = mm(K, Fm, [[K.z(-2 * m), K.const(0)], [K.const(0), K.z(2 * m)]])
        it = [G0]
        for _ in range(5): it.append(msig(K, it[-1], B))
        V = it[0]
        for j in range(1, 6): V = mm(K, V, it[j])
        t = rational(K, K.add(V[0][0], V[1][1])); Vinv = adj(K, V)
        ok &= rational(K, det(K, V)) == 1 and t == (Fr(-5, 8) if N == 7 else Fr(1, 8))
        line = []
        for (u, v) in CS:
            c = K.add(K.const(u), tuple(v * w for w in i)); cb = K.add(K.const(u), tuple(-v * w for w in i))
            y = [[K.sub(V[0][0], c), V[0][1]], [V[1][0], K.sub(V[1][1], c)]]
            yb = [[K.sub(Vinv[0][0], cb), Vinv[0][1]], [Vinv[1][0], K.sub(Vinv[1][1], cb)]]
            dy, dyb = gauss(K, det(K, y)), gauss(K, det(K, yb))
            cc = (Fr(u * u - v * v), Fr(2 * u * v))                         # c^2
            want = (cc[0] - t * u + 1, cc[1] - t * v)                       # c^2 - t.c + 1
            ok &= dy == want and dyb == (want[0], -want[1])
            nb = dyb[0] ** 2 + dyb[1] ** 2
            inv_dyb = K.add(K.const(dyb[0] / nb), tuple(-dyb[1] / nb * w for w in i))
            x = scal(K, mm(K, y, adj(K, yb)), inv_dyb)
            xdag = [[K.sigma(x[j][k], -1) for j in (0, 1)] for k in (0, 1)]  # conjugate transpose
            one = [[K.const(1), K.const(0)], [K.const(0), K.const(1)]]
            commutes = mm(K, x, G0) == mm(K, G0, msig(K, x, B)); unitary = mm(K, x, xdag) == one
            dx = gauss(K, det(K, x)); n2 = want[0] ** 2 + want[1] ** 2
            dxw = ((want[0] ** 2 - want[1] ** 2) / n2, 2 * want[0] * want[1] / n2)   # w / conj(w)
            ok &= commutes and unitary and dx == dxw
            line.append("c=%d%+di: 8det=(%s%+si) norm %s" % (u, v, 8 * want[0], 8 * want[1],
                        dict(sorted(factor((8 * want[0]) ** 2 + (8 * want[1]) ** 2).items()))))
        print("N=%d b=%d m=%d turn=%s  all x commute and are unitary so far: %s" % (N, b, m, signs, ok))
        if (b, m, signs) == (letters[0], 1, (-1, -1, -1, -1)):
            for s in line: print("     ", s)
print("all checks hold:", ok)
