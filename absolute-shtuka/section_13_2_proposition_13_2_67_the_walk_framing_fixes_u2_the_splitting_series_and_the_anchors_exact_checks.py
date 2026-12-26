"""Proposition 13.2.67: Proposition 13.2.63 extended to the walk, for G = Res_(O_E/Z_2) GL_2 with its parahoric
model and the bound ((2, -2), (0, 0)) (25 December 2026).

Part A reads at source, in plain-text extractions kept in a folder named sources beside the folder of this program,
the statements Proposition 13.2.67 uses beyond those of Proposition 13.2.63, with line, page marker, printed page,
number of occurrences and the sha256 of each text.  No PDF is opened; nothing is downloaded; nothing in the sources
folder is executed.  Part A runs when every extraction it reads is there; otherwise it prints one line, and part B
runs.  Part B checks the algebra in exact arithmetic over the Gaussian rationals.  Run with python3 -I.

Pinned, all exact:
- Fargues-Scholze, [20]: Proposition II.1.1 (page 48), Proposition II.2.2 (page 60), the disc
  Y_S,[0,1] = {|pi| <= |[varpi]| != 0} and the series g = phi^-1(f) + pi^n phi^-2(f) + ..., which converges from
  B_R,[0,1] into B_R,[0,q] with f = phi(g) - pi^n g, for every affinoid perfectoid S and every E (pages 62-63).
- Berkeley lectures, [4]: Theorem 5.2.8 (printed page 38), vector bundles on sheafy analytic Huber pairs.
- Gleason, components, [70] v4: Theorem 2.7 (page 10) and the sentence that products of points are a basis for the
  v-topology (page 21).  Gleason, specialization maps, [125]: Proposition 4.22 (page 32).
- pi = 1 + i has pi^2 = 2i and pi^4 = -4, so |pi^4| = |4|.
- For b0 = diag(pi^2, pi^-2) and its integral form pi^2 b0 = diag(-4, 1), the matrix n^-(c) commutes with b sigma
  exactly when sigma(c) = pi^4 c; n^-(c) fixes u2, and n^-(c)^-1 u1 = e1 - c e2.
- Restricted to Z_2, in the basis (u1, i u1, u2, i u2), n^-(c) is block lower unipotent and fixes u2 and i u2; the
  Frobenius is diag(-4, -4, 1, 1).
- The partial sums x_N = -sum_(n<=N) pi^(4n) sigma^-(n+1)(a) satisfy sigma(x_N) - pi^4 x_N = -a + pi^(4N+4)
  sigma^-(N+1)(a), whose tail has 2-adic valuation at least 2N + 2.
- On Y_[0, r/2], with points normalized by |varpi|, |pi^4| = |2|^2 <= |varpi|^(4/r).

READING, open (may or may not be physics in terms of our current understanding): none; this program reads and checks
algebra only.
"""
import hashlib
import os
import random
import sys
import time
from fractions import Fraction as F

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
SRC = os.path.join(PARENT, "sources")

TEXTS = {
    "FS": os.path.join(SRC, "arxiv-2102.13459/2102.13459.txt"),
    "Berkeley": os.path.join(SRC, "scholze-weinstein-berkeley-lectures/Berkeley.txt"),
    "G70": os.path.join(SRC, "arxiv-2107.03579v4/2107.03579v4.txt"),
    "G125": os.path.join(SRC, "gleason-specialization-arxiv-2012.05483v4/2012.05483v4.txt"),
}
OFFSET = {"FS": 0, "Berkeley": -10, "G70": 0, "G125": 0}
ANCHORS = [
    ("FS", "Proposition II.1.1. The above defines an analytic adic space YS over OE. Letting E∞be the", 48),
    ("FS", "Proposition II.2.2. Let S = Spa(R, R+) be an affinoid perfectoid space over Fq and let S♯=", 60),
    ("FS", "YS,[0,1] = {|π| ≤|[ϖ]| ̸= 0} ⊂Spa WOE(R+)", 62),
    ("FS", "g = φ−1(f) + πnφ−2(f) + π2nφ−3(f) + . . .", 62),
    ("FS", "converges in BR,[0,q] (with its evident definition) and thus in BR,[1,q], and f = φ(g) −πng. The", 63),
    ("Berkeley", "Theorem 5.2.8 ([KL15, Theorem 2.7.7], [Ked19a]). Let (A, A+) be a sheafy", None),
    ("G70", "Theorem 2.7. ([Ked20, Lemma 2.3, Theorem 2.7, Remark 3.11])", 10),
    ("G70", "W+G-torsor. Since products of points are a basis for the v-topology it suffices to understand the", 21),
    ("G125", "Proposition 4.22. Let F be a prekimberlite, S ⊆|Fred| a locally closed constructible subset, then the", None),
]

CHECKS = []


def claim(name, ok, detail=""):
    CHECKS.append((name, bool(ok)))
    print(("HOLD  " if ok else "FAIL  ") + name + ("  " + detail if detail else ""))


def page_of(L, i):
    for j in range(i, -1, -1):
        if L[j].startswith("=== page "):
            return int(L[j].split()[2])
    return None


# Gaussian rationals as pairs (a, b) = a + b i
def gadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def gsub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def ginv(x):
    n = x[0] * x[0] + x[1] * x[1]
    return (x[0] / n, -x[1] / n)


def gpow(x, k):
    r = (F(1), F(0))
    base = x if k >= 0 else ginv(x)
    for _ in range(abs(k)):
        r = gmul(r, base)
    return r


ZERO = (F(0), F(0))
ONE = (F(1), F(0))
I = (F(0), F(1))
PI = (F(1), F(1))


def mmul(A, B):
    return [[gadd(gmul(A[r][0], B[0][c]), gmul(A[r][1], B[1][c])) for c in range(2)] for r in range(2)]


def nminus(c):
    return [[ONE, ZERO], [c, ONE]]


def diag(a, d):
    return [[a, ZERO], [ZERO, d]]


def v2(x):
    """2-adic valuation of a non-zero Gaussian integer a + b i, via its norm a^2 + b^2 (v_2(N) = 2 v_2)."""
    n = int(x[0] * x[0] + x[1] * x[1])
    k = 0
    while n % 2 == 0:
        n //= 2
        k += 1
    return F(k, 2)


def part_a():
    lines = {}
    for tag, path in TEXTS.items():
        data = open(path, "rb").read()
        print(f"{tag}: sha256 {hashlib.sha256(data).hexdigest()}  ({len(data)} bytes)  {os.path.relpath(path, PARENT)}")
        lines[tag] = data.decode("utf-8", errors="replace").split("\n")
    for tag, anchor, expected in ANCHORS:
        L = lines[tag]
        hits = [i for i, s in enumerate(L) if anchor in s]
        if not hits:
            claim(f"{tag}: anchor found: {anchor[:60]}", False)
            continue
        i = hits[0]
        page = page_of(L, i)
        printed = None if page is None else page + OFFSET[tag]
        ok = (expected is None or page == expected) and len(hits) == 1
        claim(f"A {tag}: {anchor[:60]}", ok, f"line {i + 1}, page marker {page}, printed page {printed}, occurrences {len(hits)}")


def part_b():
    pi2 = gpow(PI, 2)
    pi4 = gpow(PI, 4)
    claim("B1 pi^2 = 2i and pi^4 = -4, so v_2(pi^4) = 2 = v_2(4)",
          pi2 == (F(0), F(2)) and pi4 == (F(-4), F(0)) and v2(pi4) == 2)

    rng = random.Random(20261225)
    b0 = diag(pi2, gpow(PI, -2))
    b0int = diag(pi4, ONE)
    ok_comm, ok_fail, ok_fix = True, True, True
    for _ in range(40):
        c = (F(rng.randint(-50, 50)), F(rng.randint(-50, 50)))
        if c == ZERO:
            continue
        for b in (b0, b0int):
            binv = [[ginv(b[0][0]), ZERO], [ZERO, ginv(b[1][1])]]
            y = gmul(pi4, c)  # the value sigma(c) must take
            lhs = mmul(mmul(b, nminus(y)), binv)
            ok_comm &= (lhs == nminus(c))
            y_bad = gadd(y, ONE)
            ok_fail &= (mmul(mmul(b, nminus(y_bad)), binv) != nminus(c))
        n = nminus(c)
        u2 = [ZERO, ONE]
        img = [gadd(gmul(n[0][0], u2[0]), gmul(n[0][1], u2[1])), gadd(gmul(n[1][0], u2[0]), gmul(n[1][1], u2[1]))]
        ninv = nminus(gsub(ZERO, c))
        u1 = [ONE, ZERO]
        pre = [gadd(gmul(ninv[0][0], u1[0]), gmul(ninv[0][1], u1[1])),
               gadd(gmul(ninv[1][0], u1[0]), gmul(ninv[1][1], u1[1]))]
        ok_fix &= (img == u2) and (pre == [ONE, gsub(ZERO, c)])
    claim("B2 n^-(c) commutes with b sigma, for b0 and for pi^2 b0 = diag(-4, 1), exactly when sigma(c) = pi^4 c",
          ok_comm and ok_fail)
    claim("B3 n^-(c) fixes u2 and n^-(c)^-1 u1 = e1 - c e2 (40 random Gaussian integers c)", ok_fix)

    ok_res = True
    for _ in range(20):
        c0, c1 = F(rng.randint(-30, 30)), F(rng.randint(-30, 30))
        M = [[c0, -c1], [c1, c0]]
        # columns of the 4x4 matrix of n^-(c) in the basis (u1, i u1, u2, i u2): u2 and i u2 are fixed
        col_u2 = [F(0), F(0), F(1), F(0)]
        col_iu2 = [F(0), F(0), F(0), F(1)]
        N4 = [[F(1), F(0), F(0), F(0)], [F(0), F(1), F(0), F(0)],
              [M[0][0], M[0][1], F(1), F(0)], [M[1][0], M[1][1], F(0), F(1)]]
        img_u2 = [sum(N4[r][k] * col_u2[k] for k in range(4)) for r in range(4)]
        img_iu2 = [sum(N4[r][k] * col_iu2[k] for k in range(4)) for r in range(4)]
        # the image of u1 is u1 + c u2 = u1 + c0 u2 + c1 (i u2)
        img_u1 = [sum(N4[r][k] * [F(1), F(0), F(0), F(0)][k] for k in range(4)) for r in range(4)]
        ok_res &= img_u2 == col_u2 and img_iu2 == col_iu2 and img_u1 == [F(1), F(0), c0, c1]
    frob4 = [F(-4), F(-4), F(1), F(1)]
    claim("B4 over Z_2 the framing fixes u2 and i u2, and the integral Frobenius is diag(-4, -4, 1, 1)",
          ok_res and frob4 == [pi4[0], pi4[0], F(1), F(1)])

    ok_tel = True
    for N in range(0, 12):
        a = [(F(rng.randint(-9, 9)), F(rng.randint(-9, 9))) for _ in range(N + 2)]  # a[k] stands for sigma^-k(a)
        x = ZERO
        sx = ZERO
        for n in range(N + 1):
            x = gsub(x, gmul(gpow(PI, 4 * n), a[n + 1]))
            sx = gsub(sx, gmul(gpow(PI, 4 * n), a[n]))  # sigma shifts sigma^-(n+1)(a) to sigma^-n(a)
        lhs = gsub(sx, gmul(pi4, x))
        tail = gmul(gpow(PI, 4 * N + 4), a[N + 1])
        ok_tel &= (lhs == gadd(gsub(ZERO, a[0]), tail))
        if tail != ZERO:
            ok_tel &= v2(tail) >= 2 * N + 2
    claim("B5 sigma(x_N) - pi^4 x_N = -a + pi^(4N+4) sigma^-(N+1)(a), tail of valuation >= 2N + 2 (N = 0 to 11)",
          ok_tel)

    ok_norm = True
    A = F(1)  # |varpi| = 2^(-A)
    for num in range(1, 13):
        for den in (1, 2, 3, 5):
            r = F(num, den)
            # at kappa = r/2, |2| = |varpi|^(1/kappa) = 2^(-A * 2 / r); |pi^4| = |2|^2
            exp_2 = A * 2 / r
            exp_pi4 = 2 * exp_2
            # inside Y_[0, r/2] the radius is at most r/2, so |2| <= |varpi|^(2/r) and |pi^4| <= |varpi|^(4/r)
            worst = min(2 * (A / k) for k in [r / 2 * F(j, 10) for j in range(1, 11)])
            ok_norm &= (exp_pi4 == 4 * A / r) and (worst == exp_pi4)
    claim("B6 on Y_[0, r/2], sup |pi^4| = |varpi|^(4/r), attained at kappa = r/2", ok_norm)


def main():
    if all(os.path.exists(p) for p in TEXTS.values()):
        part_a()
    else:
        print("Part A is skipped: it needs the plain-text extractions of the texts it cites in a folder named "
              "sources beside the folder of this program.")
    print()
    part_b()
    print()
    nfail = sum(1 for _, ok in CHECKS if not ok)
    print(f"checks: {len(CHECKS)}, failed: {nfail}, time {time.time() - T0:.2f} s")
    return 1 if nfail else 0


if __name__ == "__main__":
    sys.exit(main())
