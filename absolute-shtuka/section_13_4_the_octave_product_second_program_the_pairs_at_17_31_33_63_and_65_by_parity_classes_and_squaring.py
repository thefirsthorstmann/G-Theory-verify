"""Independent of the code of the first program.
Pairs (t, delta): classes t_k in 1..(n-1)/2 prime to n, signs delta_k, places on a hexagon.
F = sum_J sgn(J) z^c(J), c(J) = sum_{k not in J} t_k - sum_{k in J} t_k  (mod n).
Parity classes: multisets with prod (z^t + z^-t) = 1 in F2[z]/(Phi_n), computed with bit masks
mod z^n - 1 and an F2 remainder by Phi_n mod 2.
Closing: F^2 computed exactly in Z[z]/(z^n - 1), reduced modulo Phi_n with an integer table
of z^k mod Phi_n; closes iff the reduction is a constant. Usage: python3 -B <this file> n [n ...]"""
import sys
from itertools import combinations, combinations_with_replacement, permutations, product
from collections import Counter
from math import gcd
import numpy as np
import sympy

def phi_int(n):
    x = sympy.symbols('x')
    return [int(c) for c in reversed(sympy.Poly(sympy.cyclotomic_poly(n, x), x).all_coeffs())]

def f2_mod(a, m):  # bit masks, F2 polynomials
    dm = m.bit_length() - 1
    while a and a.bit_length() - 1 >= dm:
        a ^= m << (a.bit_length() - 1 - dm)
    return a

def f2_mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r

def parity_classes(n):
    ph = phi_int(n)
    m2 = sum((c & 1) << i for i, c in enumerate(ph))
    cls = [t for t in range(1, (n - 1) // 2 + 1) if gcd(t, n) == 1]
    fac = {t: f2_mod((1 << t) ^ (1 << (n - t)), m2) for t in cls}
    out = []
    for ms in combinations_with_replacement(cls, 6):
        p = 1
        for t in ms:
            p = f2_mod(f2_mul(p, fac[t]), m2)
        if p == 1:
            out.append(ms)
    return cls, out

EDGES = [(k, (k + 1) % 6) for k in range(6)]
JS = [frozenset(c) for r in range(7) for c in combinations(range(6), r)]
JM = np.array([[1 if k in J else 0 for k in range(6)] for J in JS], dtype=np.int64)
EJ = np.array([sum(1 for a, b in EDGES if a in J and b in J) for J in JS])
DS = list(product((1, -1), repeat=6))
SG = np.array([[(-1) ** EJ[i] * int(np.prod([d[k] for k in JS[i]])) for i in range(64)] for d in DS], dtype=np.int64)

def tail(d):
    return {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[(d[0]*d[2]*d[4], d[1]*d[3]*d[5])]

def run(n):
    ph = phi_int(n)
    deg = len(ph) - 1
    # table z^k mod Phi_n for k < n
    T = np.zeros((n, deg), dtype=object)
    cur = [0] * deg
    for k in range(n):
        if k < deg:
            v = [0] * deg; v[k] = 1
        else:
            # v = z * previous, reduce
            prev = list(T[k - 1])
            top = prev[-1]
            v = [0] + prev[:-1]
            for i in range(deg):
                v[i] -= top * ph[i]
        T[k] = v
    T = np.array(T.tolist(), dtype=np.int64)
    cls, adm = parity_classes(n)
    print(f'n = {n}: unit classes {len(cls)}, multisets {sum(1 for _ in combinations_with_replacement(cls, 6))}, passing parity {len(adm)}')
    print('   ', adm)
    tot = Counter(); npairs = 0
    for ms in adm:
        for t in sorted(set(permutations(ms))):
            t = np.array(t, dtype=np.int64)
            c = (t.sum() - 2 * JM @ t) % n          # 64 residues
            F = np.zeros((64, n), dtype=np.int64)
            for i in range(64):
                np.add.at(F[i], c, SG[i])
            # cyclic square
            Fs = np.zeros((64, n), dtype=np.int64)
            for r in range(n):
                if True:
                    Fs += F[:, r:r+1] * np.roll(F, r, axis=1)
            R = Fs @ T
            npairs += 64
            for i in range(64):
                if not R[i, 1:].any():
                    tot[(ms, tail(DS[i]), int(R[i, 0]))] += 1
    print(f'   pairs tested {npairs}; closing {sum(tot.values())}')
    for k, v in sorted(tot.items()):
        print('   ', k, v)

for a in sys.argv[1:]:
    run(int(a))
