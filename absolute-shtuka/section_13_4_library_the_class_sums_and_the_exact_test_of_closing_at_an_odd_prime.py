"""Shared exact routines for Open problem 4, 27 December 2026.

Everything here is exact integer arithmetic.  The definitions are those of Lemma 13.4.26 and
Theorem 13.4.27 of version 8 of the paper:

- a two-axis word at an odd prime p has classes t_1..t_6 in {1, ..., (p-1)/2} and a sign datum
  delta in {+1, -1}^6;
- for a set J of places, c(J) = sum over k not in J of t_k minus the sum over k in J of t_k, and
  sgn(J) = (-1)^E(J) times the product of delta over J, with E(J) the number of hexagon edges
  inside J;
- the class sum A(r) is the sum of sgn(J) over the sets J with c(J) = r modulo p;
- the tail is I, Ga, Gb or Gc as the products of delta over the odd places (1, 3, 5) and over the
  even places (2, 4, 6) are (+, +), (-, +), (+, -) or (-, -);
- the word closes exactly when (R) the tail is I or Gc and A is constant off 0, or (L) the tail is
  Gc and p = 1 mod 4, or Ga or Gb and p = 3 mod 4, and A(0) = 0 and A(r) = mu (r/p) off 0.

The module also holds the arithmetic of F_2[z]/(z^p - 1), with an element stored as a Python
integer whose bit r is the coefficient of z^r.
"""
from itertools import product

PLACES = 6
EDGES = [(k, (k + 1) % 6) for k in range(6)]

# E(J) for the 64 sets J, J as a bit mask (bit k = place k+1 of the paper)
EDGE_COUNT = [sum(1 for (a, b) in EDGES if (J >> a) & 1 and (J >> b) & 1) for J in range(64)]
POPCOUNT = [bin(J).count("1") for J in range(64)]


def legendre(r, p):
    r %= p
    if r == 0:
        return 0
    return 1 if pow(r, (p - 1) // 2, p) == 1 else -1


def tail(delta):
    odd = delta[0] * delta[2] * delta[4]
    even = delta[1] * delta[3] * delta[5]
    return {(1, 1): "I", (-1, 1): "Ga", (1, -1): "Gb", (-1, -1): "Gc"}[(odd, even)]


def sign_of_set(J, delta):
    s = -1 if EDGE_COUNT[J] & 1 else 1
    for k in range(6):
        if (J >> k) & 1:
            s *= delta[k]
    return s


def c_of_set(J, t):
    return sum(-t[k] if (J >> k) & 1 else t[k] for k in range(6))


def class_sums(p, t, delta):
    """A(0), ..., A(p-1) of Lemma 13.4.26."""
    A = [0] * p
    for J in range(64):
        A[c_of_set(J, t) % p] += sign_of_set(J, delta)
    return A


def class_sizes(p, t):
    """d(0), ..., d(p-1): the number of sets J with c(J) = r."""
    d = [0] * p
    for J in range(64):
        d[c_of_set(J, t) % p] += 1
    return d


def branch(p, t, delta):
    """Return 'rational', 'character' or None by the equalities of Theorem 13.4.27."""
    A = class_sums(p, t, delta)
    G = tail(delta)
    if G in ("I", "Gc") and all(A[r] == A[1] for r in range(1, p)):
        return "rational"
    allowed = (G == "Gc" and p % 4 == 1) or (G in ("Ga", "Gb") and p % 4 == 3)
    if allowed and A[0] == 0 and all(A[r] == legendre(r, p) * A[1] for r in range(1, p)):
        return "character"
    return None


def closes(p, t, delta):
    return branch(p, t, delta) is not None


ALL_DELTAS = list(product((1, -1), repeat=6))


# ---------------------------------------------------------------- F_2[z]/(z^p - 1)

def rot(x, s, p):
    """multiply the element x of F_2[z]/(z^p - 1) by z^s"""
    s %= p
    mask = (1 << p) - 1
    return ((x << s) | (x >> (p - s))) & mask if s else x


def times_gamma(x, t, p):
    """multiply x by z^t + z^(-t)"""
    return rot(x, t, p) ^ rot(x, -t, p)


def product_of_gammas(classes, p):
    """the product of z^t + z^(-t) over the list `classes`, in F_2[z]/(z^p - 1)"""
    x = 1
    for t in classes:
        x = times_gamma(x, t, p)
    return x


def is_one_in_A(x, p):
    """is x = 1 in A_p = F_2[z]/(Phi_p)?  The multiples of Phi_p in F_2[z]/(z^p - 1) are 0 and
    Phi_p itself, so x = 1 in A_p exactly when x is 1 or 1 + Phi_p."""
    full = (1 << p) - 1
    return x == 1 or x == (full ^ 1)


def is_zero_in_A(x, p):
    full = (1 << p) - 1
    return x == 0 or x == full


def support(x, p):
    return [r for r in range(p) if (x >> r) & 1]


def order_of_two_up_to_sign(p):
    """f: the least f >= 1 with 2^f = +1 or -1 modulo p"""
    x, f = 2 % p, 1
    while x not in (1, p - 1):
        x = (2 * x) % p
        f += 1
    return f


def cls(x, p):
    """the class of x modulo p up to sign, as a number in 1..(p-1)/2"""
    x %= p
    return min(x, p - x)
