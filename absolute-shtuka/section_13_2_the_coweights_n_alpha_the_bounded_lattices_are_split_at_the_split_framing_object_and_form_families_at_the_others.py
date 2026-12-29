"""The lattices Lam with pi^n b sigma(Lam) <= Lam, for b = diag(pi^a, pi^-a) with 0 <= a <= n, n = 3 and 4.

27 December 2026. Run: python3 -B <this file>. Exact integer arithmetic; no input.
O = W(F_q)[i], q = 2 or 4, sigma the Frobenius of W(F_q) with sigma(pi) = pi (the identity for q = 2). A lattice
Lam between pi^B Lam0 and Lam0 is a submodule of (O / pi^B)^2, with Hermite form < (pi^x, 0), (beta, pi^y) >.
It is bounded by n alpha for the framing object b when F(Lam) <= Lam with F = pi^n b sigma =
diag(pi^(n+a), pi^(n-a)) sigma, which maps Lam0 to itself and pi^B Lam0 to itself.

Pinned, all exact, in the boxes B listed in the output:
- a = n (the split framing object diag(pi^n, pi^-n)): the stable lattices are exactly the split ones, beta = 0,
  and there are (B + 1)^2 of them in the box.
- 1 <= a < n: a lattice is stable exactly when v(beta) >= x - (n - a). So for fixed x >= n - a and
  y <= B - (n - a) there are exactly q^(n-a) stable lattices: the stable lattices form families of dimension
  n - a, and the set of the stable lattices is not discrete.
- a = 0: a lattice is stable exactly when v(sigma(beta) - beta) >= x - n; for q = 2 every lattice is stable.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from section_13_2_library_the_finite_chain_rings_of_witt_vectors_with_i_and_the_hermite_forms import ChainRing

def stable(R, form, n, a):
    up, lo = R.pipow(min(R.L, n + a)), R.pipow(min(R.L, n - a))
    for v in R.generators(form):
        w = (R.mul(up, R.sigma(v[0])), R.mul(lo, R.sigma(v[1])))
        if not R.contains(form, w):
            return False
    return True

def run(q, B, n):
    R = ChainRing(q, B)
    forms = list(R.hermite_forms())
    assert len(forms) == sum(q ** min(x, B - y) for x in range(B + 1) for y in range(B + 1))
    for a in range(n, -1, -1):
        st = [f for f in forms if stable(R, f, n, a)]
        nonsplit = [f for f in st if f[2] != R.zero]
        if a == n:
            assert not nonsplit and len(st) == (B + 1) ** 2
            note = "all split"
        elif a >= 1:
            for (x, y, beta) in forms:
                assert ((x, y, beta) in set_of(st)) == (R.val(beta) >= x - (n - a))
            for x in range(n - a, B + 1):
                for y in range(0, B - (n - a) + 1):
                    assert sum(1 for f in st if f[0] == x and f[1] == y) == q ** (n - a)
            note = "stable exactly when v(beta) >= x - %d; q^%d = %d for each x >= %d, y <= %d" % (n - a, n - a, q ** (n - a), n - a, B - (n - a))
        else:
            for (x, y, beta) in forms:
                lift = R.sub(R.sigma(beta), beta)
                assert ((x, y, beta) in set_of(st)) == (R.val(lift) >= x - n)
            if q == 2:
                assert len(st) == len(forms)
            note = "stable exactly when v(sigma(beta) - beta) >= x - %d" % n
        print("q = %d, box B = %d, n = %d, b = diag(pi^%d, pi^-%d): %d lattices in the box, %d stable, %d of them not split; %s"
              % (q, B, n, a, a, len(forms), len(st), len(nonsplit), note))

_cache = {}
def set_of(lst):
    key = id(lst)
    if key not in _cache:
        _cache.clear()
        _cache[key] = set(lst)
    return _cache[key]

if __name__ == "__main__":
    for q, B, n in ((2, 10, 3), (2, 10, 4), (4, 7, 3), (4, 8, 4)):
        run(q, B, n)
    print("ALL CHECKS PASS")
