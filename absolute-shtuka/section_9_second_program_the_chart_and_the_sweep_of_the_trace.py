"""Checks Proposition 9.13, Theorem 7.5, Proposition 11.1(e) and Proposition 11.3 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs.
- Exact: the chart a^2 + 2a + 2 + bc of the naive local model over Z_2 has content 1; its partial derivatives (2a + 2, c, b)
  reduce modulo 2 to (0, c, b), and on the special fibre a^2 + bc = 0 they vanish together only at a = b = c = 0
  (Proposition 9.13).
- Exact: among k = 1 to 40, doubling has two cycles on the units modulo 2^k - 1 and one modulo 2^k + 1 only at k = 3
  (Proposition 11.1(e); output label "Prop 9.1(e)", an earlier numbering).
- Exact: N - phi(N) = 3 for N up to 2000 only at N = 9 (Proposition 11.3).
- Floating point at 1e-7 with invariance under every unit: over the 42 candidate levels of Theorem 7.5 and every level
  from 3 to 300, a whole-number 4e1 - e3 on three distinct pairs of units occurs only at 7 (1, 2, 3), 9 (1, 2, 4),
  14 (1, 3, 5) and 18 (1, 5, 7).

The program prints its results; the exit status is 0 whatever they are, so each printed line is to be read against the
statement it names. Runtime about 8 seconds.
"""
import sympy as sp, math, itertools, numpy as np
from math import gcd
a,b,c=sp.symbols('a b c'); f=a**2+2*a+2+b*c
print("content:",sp.Poly(f,a,b,c).content(),"| mod 2: a^2 + b*c (irreducible by hand: no product of two linear forms)")
J=[sp.diff(f,v) for v in (a,b,c)]
print("partials:",J,"-> mod 2:",[sp.Poly(j,a,b,c,modulus=2).as_expr() for j in J])
# singular points of the special fibre over F_2-bar: b = c = 0 forces a^2 = 0; Jacobian criterion over Z_2: smooth iff (b,c) != (0,0)
print("special fibre points with b = c = 0:",sp.solve([a**2],[a]))
tot=sp.totient
ks=[k for k in range(1,41) if (1 if k==1 else tot(2**k-1)//sp.n_order(2,2**k-1))==2 and tot(2**k+1)//sp.n_order(2,2**k+1)==1]
print("Prop 9.1(e) k with two cycles below and one above, k = 1..40:",ks)
print("N <= 2000 with N - phi(N) = 3:",[N for N in range(2,2001) if N-tot(N)==3])
# Theorem 6.5: 4e1 - e3 rational on three distinct pairs, third-turn closed form; screen numerically, confirm by Galois invariance
def levels_hit(Ns):
    hits={}
    for N in Ns:
        P=np.array([m for m in range(1,(N+1)//2) if gcd(m,N)==1])
        if len(P)<3: continue
        U=[u for u in range(1,N) if gcd(u,N)==1]
        T=lambda u: 2*np.cos(2*np.pi*((u*P)%N)/N)
        tri=np.array(list(itertools.combinations(range(len(P)),3)))
        def val(u):
            t=T(u)[tri]; return 4*t.sum(1)-t.prod(1)
        v=val(1); keep=np.abs(v-np.round(v))<1e-7
        for u in U[1:]:
            if not keep.any(): break
            keep&=np.abs(val(u)-v)<1e-7
        if keep.any(): hits[N]=[tuple(P[tri[k]]) for k in np.nonzero(keep)[0]]
    return hits
cand=sorted({2**i*3**j*5**k*7**l for i in range(4) for j in range(3) for k in range(2) for l in range(2)} )
cand=[N for N in cand if N>=3 and (N//math.prod(sp.primefactors(N))) in (1,2,3,4,6)]
# 14 Dec: the first enumeration allowed 2-power exponents to 2 only and found 34 levels; N1 = 4 needs 8 || N (42 levels)
print("candidate levels:",len(cand),"largest",max(cand))
h=levels_hit(sorted(set(range(3,301))|set(cand)))
print("levels with a whole-number trace on three distinct pairs (N <= 300 and the candidates):",{N:h[N] for N in h})
