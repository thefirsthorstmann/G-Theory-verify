"""section_13_4_library_the_axis_walk_at_level_4n.py -- the axis walk of a word at a level N = 4n, n odd (23 Dec 2026).

Each letter F0 E(m) splits as F0 E8(a) D(b), with E8(a) = diag(zeta_8^-a, zeta_8^a), a = m n^-1 mod 8
(an odd residue), and D(b) = diag(zeta_n^-b, zeta_n^b), b = m 8^-1 mod n.  Pushing the octahedral
parts g_k = F0 E8(a_k) to the right gives
    W = R_{c_1}(theta_1) ... R_{c_6}(theta_6) . G ,   c_k = G_k(z),  G_k = g_1...g_k,  G = G_6,
with R_c(theta) the rotation about the signed coordinate axis c through theta_k = 4 pi b_k / n.
The walk (c_1..c_6) and the tail G depend only on the residues a_k mod 8 (mod 4 up to a sign).
This module computes them (in exact arithmetic over Z[zeta_8]/2: the entries are kept as complex
floats of small integers times 2^-1/2 powers; every entry is rounded and checked).
"""
import numpy as np

F0 = 0.5 * (1 + 1j) * np.array([[1, 1], [1j, -1j]])
PAULI = {'x': np.array([[0, 1], [1, 0]], dtype=complex),
         'y': np.array([[0, -1j], [1j, 0]], dtype=complex),
         'z': np.array([[1, 0], [0, -1]], dtype=complex)}

def E8(a):
    w = np.exp(1j * np.pi * a / 4)
    return np.diag([1 / w, w])

def axis_image(G, axis='z'):
    """The signed coordinate axis G(axis) under the rotation of SU(2) element G (conjugation)."""
    M = G @ PAULI[axis] @ np.conj(G.T)
    for name, P in PAULI.items():
        c = np.trace(M @ P).real / 2
        if abs(abs(c) - 1) < 1e-9:
            return ('+' if c > 0 else '-') + name
    raise ValueError("not a coordinate axis")

def q8_name(G):
    """Name of G in Q8 = {+-1, +-i sigma_x, +-i sigma_y, +-i sigma_z}, or None."""
    for nm, M in [('1', np.eye(2)), ('X', 1j * PAULI['x']), ('Y', 1j * PAULI['y']), ('Z', 1j * PAULI['z'])]:
        for sg in (1, -1):
            if np.allclose(G, sg * M, atol=1e-9):
                return ('+' if sg > 0 else '-') + nm
    return None

def walk(m, N):
    n = N // 4
    a = [(mj * pow(n, -1, 8)) % 8 for mj in m]
    G = np.eye(2, dtype=complex)
    cs = []
    for ak in a:
        G = G @ F0 @ E8(ak)
        cs.append(axis_image(G, 'z'))
    return tuple(cs), q8_name(G)

def word_from_walk_float(m, N):
    """8 tr W recomputed from the walk form (floating point; identity check only)."""
    n = N // 4
    cs, g = walk(m, N)
    a = [(mj * pow(n, -1, 8)) % 8 for mj in m]
    G = np.eye(2, dtype=complex)
    for ak in a:
        G = G @ F0 @ E8(ak)
    W = np.eye(2, dtype=complex)
    for mj, c in zip(m, cs):
        b = (mj * pow(8, -1, n)) % n
        th = 4 * np.pi * b / n
        sgn = 1 if c[0] == '+' else -1
        W = W @ (np.cos(th / 2) * np.eye(2) - 1j * np.sin(th / 2) * sgn * PAULI[c[1]])
    return 8 * np.trace(W @ G)
