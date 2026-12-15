"""Checks Proposition 6.4 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

For each of the 24 rotations of the cube, as unit quaternions F, the axes F(z), F^2(z) and F^3(z) up to sign: the third
turns give three distinct axes with F^3 fixing each; every other class covers at most two axes. These are the per-class
facts used in the proof of Proposition 6.4. Exact.

Exit status 0 in every case; the claim is printed HOLDS or FAILS. Runtime under one second.
"""
import itertools, math
def qmul(p, q):
    a1,b1,c1,d1 = p; a2,b2,c2,d2 = q
    return (a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2, a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2)
def rot(q, v):
    w = qmul(qmul(q, (0,)+v), (q[0],-q[1],-q[2],-q[3])); return tuple(round(x, 9) for x in w[1:])
s = 1/math.sqrt(2); qs = set()
for sg in itertools.product((1,-1), repeat=4): qs.add(tuple(0.5*x for x in sg))
for i in range(4):
    for sg in (1,-1):
        v = [0,0,0,0]; v[i] = sg; qs.add(tuple(v))
for i, j in itertools.combinations(range(4), 2):
    for s1, s2 in itertools.product((1,-1), repeat=2):
        v = [0,0,0,0]; v[i] = s1*s; v[j] = s2*s; qs.add(tuple(v))
rots = {}
for q in qs:
    key = q if (q[0] > 1e-12 or (abs(q[0]) < 1e-12 and next(x for x in q if abs(x) > 1e-12) > 0)) else tuple(-x for x in q)
    rots[tuple(round(x, 9) for x in key)] = key
assert len(rots) == 24, len(rots)
z = (0.0, 0.0, 1.0)
def ax(v): return tuple(abs(x) for x in v)
ok = True; tally = {}
for q in rots.values():
    a = q[0]; n = (q[1], q[2], q[3]); ang = 2*math.degrees(math.acos(max(-1,min(1,abs(a)))))
    q2 = qmul(q, q); q3 = qmul(q2, q)
    A = [rot(q, z), rot(q2, z), rot(q3, z)]
    axes = {ax(v) for v in A}
    if round(ang) == 120: cls = 'third'
    elif round(ang) == 0: cls = 'commuting(identity)'
    elif abs(n[0]) < 1e-9 and abs(n[1]) < 1e-9: cls = 'commuting(about z)'
    elif round(ang) == 90: cls = 'quarter perpendicular'
    elif abs(n[2]) > 1e-9: cls = 'half at 45'
    else: cls = 'half perpendicular'
    tally[cls] = tally.get(cls, 0) + 1
    if cls == 'third':
        ok &= len(axes) == 3 and all(ax(rot(q3, v)) == ax(v) for v in A)
    else:
        ok &= len(axes) <= 2
        if cls == 'quarter perpendicular': ok &= A[1] == (0.0, 0.0, -1.0) and A[2] == tuple(-x+0.0 for x in A[0])
        if cls == 'half at 45': ok &= ax(A[1]) == (0.0, 0.0, 1.0) and A[1][2] > 0
        if cls == 'half perpendicular': ok &= A[0] == (0.0, 0.0, -1.0)
        if cls.startswith('commuting'): ok &= ax(A[0]) == (0.0, 0.0, 1.0)
print(tally); print("HOLDS" if ok else "FAILS", " third turns: three distinct axes fixed by F^3; other classes: at most two axes, with the stated per-class forms")
