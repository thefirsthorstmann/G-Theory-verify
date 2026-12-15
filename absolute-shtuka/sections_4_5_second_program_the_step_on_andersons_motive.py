"""Checks Remark 4.2 and Proposition 5.2 of C. Horstmann, "The Absolute Shtuka on Discrete Terms" (2026), doi:10.5281/zenodo.25237676.

A second program; it shares no code with the first programs. Exact arithmetic over F_2[t], polynomials as bit integers,
L = F_2[t]/P, twisted polynomials over L.
- The irreducible P over F_2 of degree 1 to 6 number 2, 1, 2, 3, 6 and 9 (23), and the Carlitz module has phi_P = tau^d at
  each of them (Remark 4.2).
- The rank-two modules phi_t = theta + g tau + Delta tau^2, Delta nonzero, at P of degree 2 to 5 number 12, 112, 720 and
  5952 (6796); each satisfies tau^(2d) - phi_a tau^d + phi_P = 0 for exactly one a of degree at most d, and that a has
  degree at most d/2; every a of degree at most d/2 occurs (Proposition 5.2).
- With tau^(d-1) in place of tau^d, none of the 844 modules of degree 2 to 4 satisfies a relation of that form.
- On Anderson's motive M = L{tau}, with basis 1, tau over L[t], the twist has matrix A = [[0, Delta^-1 (t - theta)],
  [1, Delta^-1 g]], and the step U = A sigma(A) ... sigma^(d-1)(A) has trace a and determinant P for all 6796 modules
  (Proposition 5.2).
- det A = Delta^-1 (t - theta) vanishes at exactly one of the d places of L(t) over P, for all 6796 modules (Remark 4.2).

The program prints its results; the exit status is 0 whatever they are, so each printed line is to be read against the
statement it names. Runtime about 4.5 minutes.
"""
def deg(a): return a.bit_length()-1
def pmul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1; b>>=1
    return r
def pmod(a,m):
    dm=deg(m)
    while a and deg(a)>=dm: a^=m<<(deg(a)-dm)
    return a
def irreducible(P):
    d=deg(P)
    return d>=1 and all(pmod(P,q)!=0 for q in range(2,1<<(d//2+1)) if deg(q)>=1)
class Fq:  # L = F_2[t]/P
    def __init__(s,P): s.P=P; s.d=deg(P)
    def mul(s,a,b): return pmod(pmul(a,b),s.P)
    def pw(s,a,e):
        r=1
        while e:
            if e&1: r=s.mul(r,a)
            a=s.mul(a,a); e>>=1
        return r
    def inv(s,a): return s.pw(a,(1<<s.d)-2)
    def fr(s,a,k): return s.pw(a,1<<k)
def tmul(L,A,B):  # twisted polys: lists of coeffs, (sum a_i tau^i)(sum b_j tau^j)
    R=[0]*(len(A)+len(B)-1)
    for i,a in enumerate(A):
        if a:
            for j,b in enumerate(B):
                if b: R[i+j]^=L.mul(a,L.fr(b,i))
    return R
def tadd(A,B):
    n=max(len(A),len(B)); return [(A[i] if i<len(A) else 0)^(B[i] if i<len(B) else 0) for i in range(n)]
def phi_of(L,phit,a):  # Horner in t
    R=[0]
    for k in range(deg(a),-1,-1):
        R=tmul(L,R,phit)
        if (a>>k)&1: R=tadd(R,[1])
    return R
def iszero(A): return not any(A)
tau=lambda n:[0]*n+[1]
irr={d:[P for P in range(1<<d,1<<(d+1)) if irreducible(P)] for d in range(1,7)}
print("irreducibles by degree:",[len(irr[d]) for d in range(1,7)],"total 1-6:",sum(len(irr[d]) for d in range(1,7)))
# (a) Carlitz
strip=lambda A: A[:max([i+1 for i,x in enumerate(A) if x] or [0])]  # 14 Dec: the first comparison kept a trailing zero of
# the Horner list and printed False; the polynomials were equal (a slip of this program, not of the statement)
ok=all(strip(phi_of(Fq(P),[2 if deg(P)>1 else pmod(2,P),1],P))==tau(deg(P)) for d in range(1,7) for P in irr[d])
print("Carlitz phi_P = tau^d for all 23:",ok)
# (b), (c), motive
cnt={}; occur={}; bad=0; motive_ok=True; one_mod=True; cnt_c=0; bad_c=0
for d in range(2,6):
    for P in irr[d]:
        L=Fq(P); th=pmod(2,P); n=0
        for g in range(1<<d):
            for D in range(1,1<<d):
                phit=[th,g,D]; phP=phi_of(L,phit,P); n+=1
                sols=[a for a in range(1<<(d+1)) if iszero(tadd(tadd(tau(2*d),tmul(L,phi_of(L,phit,a),tau(d))),phP))]
                if len(sols)!=1 or deg(sols[0])>d//2 if sols else True: bad+=1; continue
                a=sols[0]; occur.setdefault(d,set()).add(a)
                if d<=4:
                    cnt_c+=1
                    if any(iszero(tadd(tadd(tau(2*(d-1)),tmul(L,phi_of(L,phit,b),tau(d-1))),phP)) for b in range(1<<(d+1))): bad_c+=1
                # Anderson motive: Phi(v) = A sigma(v), A=[[0,Di(t-th)],[1,Di g]] entries in L[t] as coeff lists
                Di=L.inv(D)
                A=[[[0],[L.mul(Di,th),Di]],[[1],[L.mul(Di,g)]]]
                def padd(p,q):
                    m=max(len(p),len(q)); return [(p[i] if i<len(p) else 0)^(q[i] if i<len(q) else 0) for i in range(m)]
                def pml(p,q):
                    r=[0]*(len(p)+len(q)-1)
                    for i,x in enumerate(p):
                        for j,y in enumerate(q): r[i+j]^=L.mul(x,y)
                    return r
                def mm(X,Y): return [[padd(pml(X[i][0],Y[0][j]),pml(X[i][1],Y[1][j])) for j in range(2)] for i in range(2)]
                def sg(X,k): return [[[L.fr(c,k) for c in X[i][j]] for j in range(2)] for i in range(2)]
                U=A
                for k in range(1,d): U=mm(U,sg(A,k))
                trU=padd(U[0][0],U[1][1]); detU=padd(pml(U[0][0],U[1][1]),pml(U[0][1],U[1][0]))
                strip=lambda p:[c for c in p] if any(p) else [0]
                tov=lambda x:[ (x>>i)&1 for i in range(max(1,deg(x)+1))]
                def eq(p,x):
                    q=tov(x); m=max(len(p),len(q)); return all((p[i] if i<len(p) else 0)==(q[i] if i<len(q) else 0) for i in range(m))
                if not (eq(trU,a) and eq(detU,P)): motive_ok=False
                # clause 4 versus Drinfeld: det A = Di (t - th); its zeros among the d places t = th^(2^j)
                zeros=sum(1 for j in range(d) if L.fr(th,j)==th)
                if zeros!=1: one_mod=False
        cnt[d]=cnt.get(d,0)+n
print("rank-two modules by degree:",cnt,"total",sum(cnt.values()),"failures of (b):",bad)
print("every a of degree <= d/2 occurs:",all(len(occur[d])==(1<<(d//2+1)) for d in occur), {d:len(occur[d]) for d in occur})
print("(c): modules",cnt_c,"with a relation one short:",bad_c)
print("step on Anderson's motive has trace a and determinant P for all:",motive_ok)
print("det of the twist vanishes at exactly one of the d places over P (Drinfeld: one leg; clause 4: d legs):",one_mod)
