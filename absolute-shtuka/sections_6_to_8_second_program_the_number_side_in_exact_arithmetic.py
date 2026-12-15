"""Checks Lemma 6.6, Theorem 7.3, Remark 7.6 and Proposition 8.3 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs. Arithmetic in Z[zeta_L], L = lcm(2N, 4), with coefficients
reduced modulo the cyclotomic polynomial of order L, and integer matrices; the eight third turns are
2F = [[1 + s3 i, s1 i + s2], [s1 i - s2, 1 - s3 i]]; the generator acts on the constants through b'' = b (mod N),
b'' = 1 (mod 4), so that it fixes i.
- Lemma 6.6: Phi^6 = +V at levels 7 and 9 and Phi^6 = -V at 14 and 18, for all eight third turns, every unit a and both
  generators; 8 tr V = -5, 1, 5, -1 and 8 tr Phi^6 = -5, 1, -5, 1.
- Theorem 7.3 (output label "Thm 6.3"): with the frame F0, exactly 48 of the 46,656 six-tuples close at each of the four
  levels, all with complement halves on three distinct pairs, kappa = 25, 1, 25, 1. Exact.
- Proposition 8.3 (output line "13:"): at level 13 the two closing traces are (-7 +- 5 sqrt 13)/2, in floating point to six
  decimals.
- Remark 7.6 (output label "Remark 6.6"): the whole, Galois-fixed value of kappa on three distinct pairs is 175 alone at
  level 28 and 3 alone at level 36, in floating point at 1e-9 with invariance under every unit.

The step V of the paper is written U in the output. The program prints its results; the exit status is 0 whatever they
are, so each printed line is to be read against the statement it names. Runtime about 10 seconds.
"""
import itertools, math, numpy as np, sympy as sp
from math import gcd
def cyclo(L):
    x=sp.symbols('x'); c=sp.Poly(sp.cyclotomic_poly(L,x),x).all_coeffs()[::-1]; return [int(v) for v in c]
class Field:
    def __init__(s,L):
        s.L=L; s.ph=cyclo(L); s.n=len(s.ph)-1; n=s.n
        # reduction of x^k for k < 2n
        K=max(2*n,L); red=np.zeros((K,n),dtype=np.int64)
        for k in range(K):
            v=[0]*K; v[k]=1
            for j in range(K-1,n-1,-1):
                if v[j]:
                    q=v[j]
                    for i in range(n+1): v[j-n+i]-=q*s.ph[i]
            red[k]=v[:n]
        s.red=red
        s.T=np.zeros((n,n,n),dtype=np.int64)
        for i in range(n):
            for j in range(n): s.T[i,j]=red[i+j]
    def root(s,k):
        k%=s.L; v=np.zeros(s.n,dtype=np.int64); 
        if k<s.n: v[k]=1
        else: v=s.red[k].copy()
        return v
    def mul(s,a,b): return np.einsum('...i,...j,ijk->...k',a,b,s.T)
def matmul(F,A,B):
    m=F.mul
    return np.stack([np.stack([m(A[...,0,0,:],B[...,0,0,:])+m(A[...,0,1,:],B[...,1,0,:]),m(A[...,0,0,:],B[...,0,1,:])+m(A[...,0,1,:],B[...,1,1,:])],-2),
                     np.stack([m(A[...,1,0,:],B[...,0,0,:])+m(A[...,1,1,:],B[...,1,0,:]),m(A[...,1,0,:],B[...,0,1,:])+m(A[...,1,1,:],B[...,1,1,:])],-2)],-3)
def setup(N):
    L=N*4//gcd(N,4) if N%2 else (2*N*4)//gcd(2*N,4); L=(2*N*4)//gcd(2*N,4)
    F=Field(L); I=F.root(L//4); one=F.root(0); z=np.zeros(F.n,dtype=np.int64)
    def Ez(m):  # diag(zeta_2N^-m, zeta_2N^m), zeta_2N = zeta_L^(L/2N)
        e=L//(2*N); return np.array([[F.root(-m*e),z],[z,F.root(m*e)]])
    frames=[]
    for s in itertools.product([1,-1],repeat=3):  # 2F = I + i(s1 sx + s2 sy + s3 sz)
        sx,sy,sz=s
        a=one+sz*I; d=one-sz*I; b=sx*I+sy*one; c=sx*I-sy*one   # i*sx -> [[0,i],[i,0]]; i*sy -> [[0,1],[-1,0]]; i*sz -> diag(i,-i)
        frames.append((s,np.array([[a,b],[c,d]])))
    return F,Ez,frames,I,one
def tr8(F,M):  # M = product of six (2F E) ; 8 tr = tr(M)/8
    return M[...,0,0,:]+M[...,1,1,:]
def is_rat(v): return not np.any(v[...,1:])
out=[]
for N,bs in [(7,(3,5)),(9,(2,5)),(14,(3,5)),(18,(5,11))]:
    F,Ez,frames,I,one=setup(N); L=F.L
    # b'' : b mod N, 1 mod 4
    res=set(); res6=set(); sign_ok=True
    for b in bs:
        bb=next(x for x in range(L) if x%N==b%N and x%4==1 and gcd(x,L)==1)
        units=[a for a in range(1,N) if gcd(a,N)==1]
        for (s,F2) in frames:
            for a in units:
                n=[(a*pow(bb,j,2*N))%(2*N) for j in range(6)]
                P6=F2@np.eye(1) if False else None
                M=matmul(F,F2,Ez(n[0]))
                for j in range(1,6): M=matmul(F,M,matmul(F,F2,Ez(n[j])))
                r=[(a*pow(b,j,N))%N for j in range(3)]
                ms=r+[-x for x in r]
                Uu=matmul(F,F2,Ez(ms[0]))
                for j in range(1,6): Uu=matmul(F,Uu,matmul(F,F2,Ez(ms[j])))
                expect = 1 if N%2 else -1
                if not np.array_equal(M,expect*Uu): sign_ok=False
                t=tr8(F,Uu); t6=tr8(F,M)
                assert is_rat(t) and t[0]%8==0 and is_rat(t6)
                res.add(t[0]//8); res6.add(t6[0]//8)
    out.append(f"N={N}: Phi^6 = {'+' if N%2 else '-'}U for all frames/units/b: {sign_ok}; 8trU={sorted(res)}; 8trPhi6={sorted(res6)}")
print("\n".join(out))
# Theorem 6.3: all tuples with F0 = frame s=(+,+,+)
import time
for N in (7,9,14,18):
    t0=time.time(); F,Ez,frames,I,one=setup(N); F0=frames[0][1]
    units=[a for a in range(1,N) if gcd(a,N)==1]
    Ms=np.array([matmul(F,F0,Ez(m)) for m in units])   # (6,2,2,n)
    prod=Ms.copy(); idx=[(m,) for m in units]
    for step in range(5):
        prod=matmul(F,prod[:,None],Ms[None,:]).reshape(-1,2,2,F.n); idx=[i+(m,) for i in idx for m in units]
    t=tr8(F,prod); t2=F.mul(t,t)
    ok=(~np.any(t2[:,1:],axis=1))&(t2[:,0]%64==0)
    clos=[idx[k] for k in np.nonzero(ok)[0]]
    pairs=lambda m: min(m%N,(-m)%N)
    comp=all(c[3]%N==(-c[0])%N and c[4]%N==(-c[1])%N and c[5]%N==(-c[2])%N and len({pairs(c[0]),pairs(c[1]),pairs(c[2])})==3 for c in clos)
    kap=sorted(set(int(t2[k,0])//64 for k in np.nonzero(ok)[0]))
    print(f"Thm 6.3 N={N}: {len(idx)} tuples, closing {len(clos)}, all complement halves on three pairs: {comp}, kappa {kap}, {time.time()-t0:.1f}s")
# Prop 7.3 at 13 and Remark 6.6 at 28, 36 (closed form, floats, then integrality)
def v(ms,N): t=[2*math.cos(2*math.pi*m/N) for m in ms]; return 4*sum(t)-t[0]*t[1]*t[2]
print("13:",round(v([1,10,9],13),6),round(v([2,7,5],13),6),"vs",round((-7+5*13**.5)/2,6),round((-7-5*13**.5)/2,6))
for N in (28,36):
    P=[m for m in range(1,N//2) if gcd(m,N)==1]; U=[u for u in range(1,N) if gcd(u,N)==1]; found=set()
    for tr in itertools.combinations(P,3):
        k=v(tr,N)**2
        if abs(k-round(k))<1e-9 and all(abs(v([u*x for x in tr],N)**2-k)<1e-9 for u in U): found.add(round(k))
    print(f"Remark 6.6 N={N}: integral Galois-fixed kappa on three distinct pairs: {sorted(found)}")
