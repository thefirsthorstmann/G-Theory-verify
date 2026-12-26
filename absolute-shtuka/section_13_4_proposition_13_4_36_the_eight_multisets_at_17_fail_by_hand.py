"""The eight multisets u.{1, 1, 1, 2, 2, 8} at 17 carry no closing pair: the hand argument checked line by line
(25 December 2026; Proposition 13.4.36(iii)).

Classes {1, 1, 1, 2, 2, 8} at p = 17, with X, Y and z the places of the classes 1, 2 and 8, and the hexagon places
0, ..., 5 with z at 0 (a rotation) and Y read up to the reflection k -> 6 - k that fixes 0.  The argument:
- c(J) = 15 - 2|J n X| - 4|J n Y| + |J n {z}| (mod 17); so A(0) = 0, A(15) = 1, A(16) = delta_z, A(13) = sum over X;
- the rational branch with tail Gc is impossible; the rational branch with tail I needs A(r) = 1 for r != 0, the
  character branch with tail Gc needs A(r) = (r/17); in both, delta_z = 1, exactly one place x* of X has delta = -1,
  and prod delta = +1 makes the two places of Y carry opposite signs;
- by the complement rule, A(3) = sum_{j in X} (-1)^[j ~ z] delta_j and A(11) = -sum_{j in X} (-1)^E(X - {j}) delta_j;
  the rational branch needs A(3) = A(11) = 1 and the character branch A(3) = A(11) = -1, since (3/17) = (11/17) = -1;
- the table of (A(3), A(11)) over the six positions of Y and the three choices of x* leaves (Y, x*) = ({2, 3}, 5) in
  the rational branch and ({1, 2}, 3) in the character branch; the tail then fixes the place y* of Y with delta = -1
  (y* = 3, tail I; y* = 2, tail Gc); there A(7) = 5 and A(9) = -3, against 1 and 1.
Pinned, all exact (integers): every formula and value above, from the class sums computed directly over the 64 sets J,
for every arrangement of the six classes with z at 0 and every admissible sign datum; and the conclusion, no closing
pair on any of the 60 arrangements of {1, 1, 1, 2, 2, 8} with any of the 64 sign data.
"""
import itertools
from sympy import jacobi_symbol
from sympy.utilities.iterables import multiset_permutations

p = 17
ok = True
SUBS = list(itertools.product([0, 1], repeat=6))


def class_sums(t, d):
    A = [0] * p
    for J in SUBS:
        c = sum(t[k] * (1 - 2 * J[k]) for k in range(6)) % p
        E = sum(J[k] * J[(k + 1) % 6] for k in range(6))
        s = (-1) ** E
        for k in range(6):
            if J[k]:
                s *= d[k]
        A[c] += s
    return A


def adj(a, b):
    return (a - b) % 6 in (1, 5)


chi = [0] + [int(jacobi_symbol(r, p)) for r in range(1, p)]
good = chi[3] == -1 and chi[11] == -1 and chi[15] == chi[16] == chi[13] == chi[9] == 1 and chi[7] == -1
ok &= good
print('(3/17) = (11/17) = (7/17) = -1 and (15/17) = (16/17) = (13/17) = (9/17) = 1:', good)

TABLE = {(1, 2): {3: (-1, -1), 4: (-1, 3), 5: (3, -1)}, (1, 3): {2: (-1, -3), 4: (-1, 1), 5: (3, 1)},
         (1, 4): {2: (-1, 1), 3: (-1, 1), 5: (3, -3)}, (1, 5): {2: (1, -1), 3: (1, 3), 4: (1, -1)},
         (2, 3): {1: (1, -3), 4: (-3, 1), 5: (1, 1)}, (2, 4): {1: (1, -1), 3: (-3, -1), 5: (1, -1)}}
formulas_ok = table_ok = True
survivors = []
for Y in TABLE:
    X = [k for k in range(1, 6) if k not in Y]
    t = [8] + [2 if k in Y else 1 for k in range(1, 6)]
    for xs in X:
        for ys in Y:
            d = [1] * 6
            d[xs] = -1
            d[ys] = -1
            A = class_sums(t, d)
            tail = {(1, 1): 'I', (-1, -1): 'Gc'}.get((d[0] * d[2] * d[4], d[1] * d[3] * d[5]))
            # the formulas
            f0 = A[0] == 0 and A[15] == 1 and A[16] == d[0] and A[13] == sum(d[j] for j in X)
            f3 = A[3] == sum((-1) ** adj(j, 0) * d[j] for j in X)
            f11 = A[11] == -sum((-1) ** sum(adj(a, b) for a, b in itertools.combinations([k for k in X if k != j], 2)) * d[j] for j in X)
            formulas_ok &= f0 and f3 and f11 and tail is not None
            table_ok &= (A[3], A[11]) == TABLE[Y][xs]
            if tail == 'I' and (A[3], A[11]) == (1, 1):
                survivors.append((Y, xs, ys, tail, A[7], A[9]))
            if tail == 'Gc' and (A[3], A[11]) == (-1, -1):
                survivors.append((Y, xs, ys, tail, A[7], A[9]))
ok &= formulas_ok and table_ok
print('the formulas for A(0), A(15), A(16), A(13), A(3) and A(11), with the tail I or Gc for every such sign datum:', formulas_ok)
print('the table of (A(3), A(11)) over the six positions of Y and the three choices of x*:', table_ok)
good = len(survivors) == 2 and {s[:4] for s in survivors} == {((2, 3), 5, 3, 'I'), ((1, 2), 3, 2, 'Gc')} \
    and all((s[4] == 5) if s[3] == 'I' else (s[5] == -3) for s in survivors)
ok &= good
print('the cases left by A(3) and A(11), with A(7) and A(9):', survivors, ':', good)

# the necessary conditions are forced: delta_z = 1 and one -1 on X, on every closing candidate (all sign data)
forced_ok = True
nclose = 0
for t in multiset_permutations([1, 1, 1, 2, 2, 8]):
    for d in itertools.product([1, -1], repeat=6):
        A = class_sums(t, d)
        tail = {(1, 1): 'I', (-1, 1): 'Ga', (1, -1): 'Gb', (-1, -1): 'Gc'}[(d[0] * d[2] * d[4], d[1] * d[3] * d[5])]
        rat = tail in ('I', 'Gc') and all(A[r] == A[1] for r in range(1, p))
        leg = tail == 'Gc' and all(A[r] - A[0] == chi[r] * (A[1] - A[0]) for r in range(1, p))
        if rat or leg:
            nclose += 1
        zpos = t.index(8)
        xs_ = [k for k in range(6) if t[k] == 1]
        if (tail == 'I' and all(A[r] == 1 for r in (15, 16, 13))) or (tail == 'Gc' and all(A[r] == chi[r] for r in (15, 16, 13))):
            forced_ok &= d[zpos] == 1 and sorted(d[k] for k in xs_) == [-1, 1, 1]
ok &= forced_ok and nclose == 0
print('A(15), A(16) and A(13) at their values force delta_z = 1 and exactly one -1 on X:', forced_ok, '; closing pairs on {1, 1, 1, 2, 2, 8}:', nclose)
print('ALL HOLD:', ok)
