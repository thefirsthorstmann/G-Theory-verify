"""27 December 2026. The algebra of the case delta = 2 on O(1) + O over Q, checked with symbols.

Setting (proof of Theorem 13.1.55zg, over Q, delta = 2): xi = f1/w1 = x1/T + x2/T^2 + x3/T^3 + x4/T^4 + ...,
w1 = T^2 + p1 T + p2, w2 = theta T + theta0, W = (f | w), A1 = W (I + zeta N0^T) psi(W)^-1,
zeta = r/(T - s) + r'/(T - s)^2. Pinned, all exact, with x1..x4, r, r', s, c symbols over Q:
  1. With D = x1 x3 - x2^2:  f1 (x1 T - x2) = D + x1^2 w1,  w2 = (x1 T - x2)/D,  f1 w2 - 1 = f2 w1 with
     f2 = x1^2/D, and 1/D = theta (p1 theta0 - p2 theta) - theta0^2.
  2. With the images hx_j = x_j + E_j for j = 1, 2, 3 and hx_4 = x_4 + E_4 + c, where
     E_j = r s^(j-1) + (j-1) r' s^(j-2): the matrix (T - s)^2 A1 is a polynomial in T of degree two with the
     leading coefficient [[1, c], [0, 1]], so A1 has the value I + c N0 at infinity (the relation for j = 4
     gains the upper right value at infinity), and det A1 = 1.
  3. The coefficient of 1/T in the lower left entry of A1 is theta - psi(theta), the statement behind
     Lemma 13.1.55zf: the entry has order T^-2 at infinity exactly when psi(theta) = theta.
"""
import sympy as sp

T, s, r, rp, c = sp.symbols("T s r rp c")
X = sp.symbols("x1:5")


def build(x):
    """w1, f1, w2, f2, theta, theta0, p1, p2, D from the first four coefficients of xi (Pade, degree two)."""
    x1, x2, x3, x4 = x
    p1, p2 = sp.symbols("p1 p2")
    sol = sp.solve([x3 + p1*x2 + p2*x1, x4 + p1*x3 + p2*x2], [p1, p2], dict=True)[0]
    p1, p2 = sp.cancel(sol[p1]), sp.cancel(sol[p2])
    D = x1*x3 - x2**2
    w1 = T**2 + p1*T + p2
    f1 = x1*T + x2 + p1*x1
    w2 = (x1*T - x2)/D
    f2 = sp.cancel((f1*w2 - 1)/w1)
    return w1, f1, w2, f2, x1/D, -x2/D, p1, p2, D


def zero(e):
    return sp.cancel(sp.together(e)) == 0


if __name__ == "__main__":
    w1, f1, w2, f2, th, th0, p1, p2, D = build(X)
    assert zero(f1*(X[0]*T - X[1]) - D - X[0]**2*w1)
    assert zero(f2 - X[0]**2/D) and zero(f1*w2 - f2*w1 - 1)
    assert zero(1/D - (th*(p1*th0 - p2*th) - th0**2))
    print("1. f1 (x1 T - x2) = D + x1^2 w1; w2 = (x1 T - x2)/D; f2 = x1^2/D; 1/D = theta (p1 theta0 - p2 theta) - theta0^2: True")

    E = [r*s**(j - 1) + (j - 1)*rp*s**(j - 2) for j in range(1, 5)]
    hx = [X[0] + E[0], X[1] + E[1], X[2] + E[2], X[3] + E[3] + c]
    hw1, hf1, hw2, hf2, hth, hth0, _, _, _ = build(hx)
    zeta = r/(T - s) + rp/(T - s)**2
    Wm = sp.Matrix([[f1, w1], [f2, w2]])
    hWinv = sp.Matrix([[hw2, -hw1], [-hf2, hf1]])
    A = Wm * sp.Matrix([[1, 0], [zeta, 1]]) * hWinv
    B = (A * (T - s)**2).applyfunc(lambda e: sp.cancel(sp.together(e)))
    lead, degs = [], []
    for e in B:
        num, den = sp.fraction(e)
        assert T not in den.free_symbols, "an entry of (T - s)^2 A1 is not a polynomial in T"
        P = sp.Poly(num, T)
        degs.append(P.degree())
        lead.append(sp.cancel(P.coeff_monomial(T**2)/den))
    print("2. degrees in T of (T - s)^2 A1:", degs, " coefficients of T^2:", lead)
    assert max(degs) <= 2 and lead == [1, c, 0, 1]
    assert zero(A.det() - 1)
    num, den = sp.fraction(B[1, 0])
    k1 = sp.cancel(sp.Poly(num, T).coeff_monomial(T**1)/den)   # coefficient of 1/T in the lower left entry of A1
    print("3. coefficient of 1/T in the lower left entry, minus (theta - psi(theta)):", sp.cancel(k1 - (th - hth)))
    assert zero(k1 - (th - hth))
    print("   det A1 = 1: True")
    print("ALL CHECKS PASSED")
