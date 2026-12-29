"""Exact finite checks for S42. Python 3.9+, no third-party packages."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
from math import comb
from collections import defaultdict
import json

if not __debug__:
    raise RuntimeError("Run without -O to keep assertions enabled")

def frame():
    I = range(7)
    arrows = [(i,j) for i in I for j in I if i != j]
    count = 0
    for s in product((-1,0,1), repeat=7):
        # twice the residual
        r = {(i,j):s[i]+s[j] for i,j in arrows}
        assert sum(v*v for v in r.values()) == 2*(5*sum(v*v for v in s)+sum(s)**2)
        for i in I:
            j,k = [v for v in I if v != i][:2]
            assert r[i,j]+r[i,k]-r[j,k] == 2*s[i]
            assert sum(r[i,v]-r[v,i] for v in I if v!=i)==0
        assert all(2*s[i]==s[i]-s[j]+r[i,j] for i,j in arrows)
        count += 1
    return count

def mu(n):
    d,sign = 2,1
    while d*d<=n:
        if n%d==0:
            n//=d
            if n%d==0:
                return 0
            sign=-sign
        d+=1
    return -sign if n>1 else sign

def root_floor(n,r):
    a,b=0,1
    while b**r<=n:
        b*=2
    while b-a>1:
        mid=(a+b)//2
        if mid**r<=n: a=mid
        else: b=mid
    return a

def arithmetic():
    tests=0
    for z in (31,64,99,120,255,512):
        # Compact support and cutoff endpoints, not the original analytic weight.
        f=lambda k:(k-z)*(2*z-k) if z<k<2*z else 0
        A=lambda k:sum(mu(n)*f(k*n) for n in range(1,2*z//k+1))
        for D in (2,3,5,8,11):
            L=D+4
            weight=lambda k:max(0,min(L,2*L-k))
            lam=lambda j: 1 if j%2 else -1
            S=0
            row=defaultdict(int)
            for k in range(1,2*L+1):
                b=sum(mu(d)*lam(k//d) for d in range(1,D+1) if k%d==0)
                if k>D:
                    S+=b*weight(k)*A(k)
                for j in range(1,k+1):
                    if k%j==0:
                        row[k//j]+=lam(j)*weight(k)*A(k)
            assert S==-sum(mu(d)*v for d,v in row.items() if d>D)
            assert sum(mu(d)*v for d,v in row.items())==L*(A(1)-2*A(2))
            for d in range(1,D+1):
                assert sum(lam(j)*A(j*d) for j in range(1,2*z//d+1))==0
            tests+=1
    boundaries=0
    for m in (2,3,4,7,11):
        D,L,z=m**42,m**48,m**84
        for d in (D-1,D,D+1,m**47-1,m**47,m**47+1,L,2*L-1,2*L):
            for j in (1,2,2*m-1,2*m,2*m**6-1,2*m**6):
                k=j*d
                for n in (z//k,z//k+1,2*z//k,2*z//k+1):
                    if n<1: continue
                    allowed = d>D and k<2*L and z<k*n<2*z
                    first = 1+max(root_floor(k//2,48),root_floor((k*n)//2,84))
                    last = min(root_floor(d-1,42),root_floor(k*n-1,84))
                    swapped = first<=m<=last
                    assert allowed==swapped
                    if allowed:
                        assert j<2*m**6
                        if d>m**47: assert j<2*m
                    boundaries+=1
    return dict(toy_convolutions=tests, boundary_cases=boundaries)

def schur():
    for N in range(1,51):
        A,B,L=N*N+1,N,1
        assert A*L-B*B==1
        x,y=1,-N
        assert F(A*x*x+2*B*x*y+L*y*y,x*x+y*y)==F(1,1+N*N)
    return 50

def jets():
    # c_k = (-i)^(k+q) d_k, with real d. Store derivatives, not Taylor coefficients.
    cases=0
    for q,N,a,nu in product(range(1,13),(2,5),(3,-2),(F(1,3),F(1,7))):
        derivatives=[{-q:F(5)}]
        for r in range(q):
            new={}
            for k in range(-q-r-1,-q+r+2):
                diffusion=-nu*(1+k*k*N*N)*derivatives[r].get(k,0)
                conv=sum(comb(r,h)*(-nu*N*N)**h*
                         (derivatives[r-h].get(k-1,0)-derivatives[r-h].get(k+1,0))
                         for h in range(r+1))
                new[k]=diffusion+F(a,2)*conv
            derivatives.append(new)
        assert all(row.get(0,0)==0 for row in derivatives[:q])
        assert derivatives[q][0]==5*F(a,2)**q
        cases+=1
    return cases

def wedge(A,B):
    out=defaultdict(int)
    for i,u in A.items():
        for j,v in B.items():
            if set(i).isdisjoint(j):
                sign=(-1)**sum(x>y for x in i for y in j)
                out[tuple(sorted(i+j))]+=sign*u*v
    return {k:v for k,v in out.items() if v}

def rank(forms):
    basis={}
    for form in forms:
        d={k:F(v) for k,v in form.items() if v}
        while d:
            p=min(d)
            c=d[p]
            if p not in basis:
                basis[p]={k:v/c for k,v in d.items()}
                break
            for k,v in basis[p].items():
                d[k]=d.get(k,0)-c*v
                if not d[k]: del d[k]
    return len(basis)

def hodge():
    # Pull back dx ^ dy along z_j, z_j+z_k and z_j+i z_k.
    def pair(x,y):
        return wedge({(i,):c for i,c in x.items()},{(i,):c for i,c in y.items()})
    divs=[pair({j:1},{j+1:1}) for j in range(0,8,2)]
    for j,k in combinations(range(0,8,2),2):
        divs.append(pair({j:1,k:1},{j+1:1,k+1:1}))
        divs.append(pair({j:1,k+1:-1},{j+1:1,k:1}))
    pairs=[wedge(a,b) for a,b in combinations_with_replacement(divs,2)]
    triple=[wedge(a,b) for a in pairs for b in divs]
    ranks=[1,rank(divs),rank(pairs),rank(triple),
           rank(wedge(a,b) for a in pairs for b in pairs)]
    assert ranks==[comb(4,p)**2 for p in range(5)]
    return dict(divisors=len(divs),pairs=len(pairs),ranks=ranks)

def projections():
    count=0
    for g in range(1,10):
        for j,k in product(range(g),repeat=2):
            P=tuple('P' if i==j else 'O' for i in range(g))
            assert (P[k]=='P')==(j==k)
            count+=1
    return count

def cycles():
    out=[]
    for n,edges in [(7,list(combinations(range(7),2))),
                    (7,[(i,j) for i in range(7) for j in range(7) if i!=j]),
                    (2,[(0,1),(0,1),(1,1)]),(1,[(0,0)])]:
        incidence=[{} if i==j else {i:-1,j:1} for i,j in edges]
        out.append(len(edges)-rank(incidence))
    assert out==[15,36,2,1]
    return out

def discrete():
    X=set(range(4))
    opens={frozenset(i for i in X if mask>>i&1) for mask in range(16)}
    for f in product((0,1),repeat=4):
        assert all(frozenset(i for i in X if f[i] in target) in opens
                   for target in (set(),{0},{1},{0,1}))
    return 16

if __name__=='__main__':
    print(json.dumps({'frame_states':frame(),'RH':arithmetic(),'schur_cases':schur(),
        'NS_jets':jets(),'Hodge_E4':hodge(),'coordinate_compositions':projections(),
        'cycle_ranks':cycles(),'discrete_functions':discrete()},indent=2))

