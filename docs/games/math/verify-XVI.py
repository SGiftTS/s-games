"""S42 XVI, Python 3.9+ without -O. --mixed, --list13, --pairs7 read 105 values from JSON."""
from fractions import Fraction as Q
from math import comb,gcd,prod
from itertools import product,combinations
from collections import Counter
import json,sys
if not __debug__:raise SystemExit('Remove -O')
V=tuple(range(15));P=list(combinations(V,2))
F=[p for p in P if p[1]-p[0] not in (1,14)]+[tuple(sorted((i,(i+2)%15,(i+4)%15))) for i in V]
def enc(x,forms=F):return [sum(x[i] for i in p) for p in forms]
table=[5,6,7,8,9,10,2,1,12,14,4,3]
def plan(i):
    def edge(*a):return F.index(tuple(sorted((i+v)%15 for v in a)))
    R=[[(edge(0,a,b),3),(edge(a,b),-3)] for a,b in [(2,4),(11,13),(2,13)]]
    for j,k in enumerate(table,2):
        R.append([(edge(0,j),3),(edge(k,k+2,k+4),1)]+[(edge(j,k+r),-1) for r in (0,2,4)])
    return R
plans=[plan(i) for i in V]
def votes(y):return [[sum(y[q]*a for q,a in row) for row in R] for R in plans]
def decoded(y):return [Q(sorted(v)[7])/3 for v in votes(y)]
def report(x,y,forms=F):return dict(x=[str(z) for z in x],errors=[i for i,(a,b) in enumerate(zip(enc(x,forms),y),1) if a!=b])
def list13(y):
    opts=[[Q(a)/3 for a,n in Counter(v).items() if n>=2] for v in votes(y)]
    out=[]
    # At least two correct votes per coordinate. Each wrong partial answer consumes a mismatch budget.
    groups=[[q for q,f in enumerate(F) if max(f)==i] for i in V]
    def visit(x,r):
        i=len(x)
        if i==15:out.append(report(x,y));return
        for t in opts[i]:
            w=x+[t]
            d=sum(sum(w[a] for a in F[q])!=y[q] for q in groups[i])
            if d<=r:visit(w,r-d)
    visit([],13)
    return sorted(out,key=lambda w:len(w['errors']))
def pairs7(y):
    def e(i,j):return y[P.index(tuple(sorted((i,j))))]
    out={}
    for i in V:
        a=Q(sorted(e(i,j)+e(i,k)-e(j,k) for j,k in P if i not in (j,k))[45])/2
        z=tuple(a if j==i else e(i,j)-a for j in V)
        h=report(z,y,P)
        if len(h['errors'])<=7:out[z]=h
    return list(out.values())
def checks():
    assert len(set(F))==105
    for i,R in enumerate(plans):
        assert len(R)==15 and len(set(q for row in R for q,a in row))==66
        for row in R:
            assert sum(abs(a) for q,a in row)<=7
            for v in V:assert sum(a for q,a in row if v in F[q])==3*(v==i)
    h=[7,1,-4]+[1]*12
    w=enc(h);bad=[q for q,z in enumerate(w) if abs(z)>3]
    assert len(bad)==14
    y=[0]*105
    for i,k in enumerate(bad):y[k]=w[k]*(1 if i<7 else -1)
    for s in [1,-1]:assert sum(abs(s*z-t)>3 for z,t in zip(w,y))==7
    assert decoded(y)[0]==0
    star=[q for q,f in enumerate(F) if 0 in f]
    nums=[]
    for r in range(7,14):
        k=15-r;y=[0]*105
        for j,q in enumerate(star):y[q]=min(j//k,15//k-1)
        nums.append(sum(len(z['errors'])<=r for z in list13(y)))
    assert nums==[1,2,2,3,3,5,7]
    assert len(pairs7([1]*7+[0]*98))==2
    co=Counter(sum(i in f and j in f for f in F) for i,j in P)
    assert co=={0:15,1:60,2:15,3:15}
    return dict(formulas=225,basis=3375,covered=sum(comb(105,k) for k in range(8)),sharp=nums,codegrees=sorted(co.items()),noise_bad=[q+1 for q in bad])
def sieve(N):
    b=[1]*(N+1);b[0]=0
    primes=[];mark=[True]*(N+1)
    for p in range(2,N+1):
        if not mark[p]:continue
        for t in range(p,N+1,p):mark[t]=False;b[t]*=-2 if p>3 else 0
        for t in range(p*p,N+1,p*p):b[t]=0
        if p>=5:primes.append(p)
    return b,primes
def laver():
    N=65536;b,primes=sieve(N);z=[0]*(N+1)
    for j in range(5):
        step=16**j
        for k in range(1,N//step+1):z[k*step]+=(1,-2,1,0)[j%4]*b[k]
    # Verify the coefficients at each log p separately, including prime powers and the base 2.
    terms=0
    for p in [2]+primes:
        def val(n):
            a=0
            while n%p==0:n//=p;a+=1
            return a
        # Only multiples of p have nontrivial equations.
        for n in range(p,N+1,p):
            lhs=val(n)*z[n];rhs=0
            if p==2:
                d=16;j=1
                while d<=n and n%d==0:
                    rhs+=4*(-2+4*(j%4==0))*z[n//d];d*=16;j+=1
            else:
                d=p;k=1
                while d<=n and n%d==0:
                    rhs-=2**k*z[n//d];d*=p;k+=1
            assert lhs==rhs,(n,p,lhs,rhs)
            terms+=1
    return dict(limit=N,equations=terms,nonzero=sum(bool(a) for a in z),first=[[n,c] for n,c in enumerate(z[:100]) if c])
def bsd():
    p=67;residues=[]
    for d,m in [(2,32),(p,16),(2*p,16)]:
        R={(d*u**4+4*p*p//d*v**4)%m for u,v in product(range(m),repeat=2) if u%2 or v%2}
        assert not R&{i*i%m for i in range(m)}
        residues.append([d,m,sorted(R)])
    lo,hi=Q(9834,10000),Q(9838,10000)
    assert (Q(314,100)/134)**2>2*Q(165,10000)**2 and (Q(22,7)/134)**2<2*Q(166,10000)**2
    assert hi*(1+Q(165,10000))>1 and pow(-32,33,67)==1
    a=Counter()
    for j,k in product(range(10),range(-9,10)):
        n=(2*j+1)**2+4*k*k
        if n<401 and n%p:a[n]+=(2*j+1)*(-1 if (j+k)%2 else 1)*(1 if pow(n,33,p)==1 else -1)
    bound=sum(c*(lo if c>0 else hi)**n/n for n,c in a.items())-2*hi**401/(1-hi**4)
    assert bound>Q(9,100)
    return dict(residues=residues,level=32*p*p,coefficients=sorted((n,v) for n,v in a.items() if v),lower=str(bound))
def rank(n,b):
    K=[i for i in range(1,n//2+1) if gcd(i,n)==1]
    A=[[1 if i*j%n+i*j*b%n<n else -1 for j in K] for i in K]
    r=0
    for i in range(len(K)):
        v=next((j for j in range(r,len(K)) if A[j][i]),None)
        if v is None:continue
        A[v],A[r]=A[r],A[v]
        for j in range(r+1,len(K)):
            if not A[j][i]:continue
            t=[x*A[r][i]-y*A[j][i] for x,y in zip(A[j],A[r])]
            h=gcd(*t) or 1;A[j]=[u//h for u in t]
        r+=1
    return r
def hodge():
    for p,e in [(3,14),(5,7),(29,1)]:
        m=435//p
        assert pow(p,e,m)==m-1
    return [[n,b,rank(n,b)] for n,b in [(9,4),(45,7),(63,1),(435,7)]]
def topology():
    def reduce(W):
        s=[]
        for a in W:
            if s and a==-s[-1]:s.pop()
            else:s.append(a)
        return s
    def power(j,k):return [j if k>0 else -j]*abs(k)
    count=0
    for m in range(2,9):
        for signs in product([1,-1],repeat=m):
            for t in [-2,-1,0,1,2]:
                d=3
                u=[t*((e==1)-(signs[j-1]==-1))+(d if j==0 else 0) for j,e in enumerate(signs)]
                W=[]
                for j,e in enumerate(signs):
                    W+=power(1,u[j])+(power(1,-t)+[2] if e==1 else [-2]+power(1,t))
                # Rotate a trailing A^t to the front for an inverse last letter.
                if signs[-1]==-1 and t:W=power(1,t)+W[:-abs(t)]
                assert reduce(W)==power(1,d)+power(2,sum(signs))
                count+=1
    return count
def binary():
    H=Counter(sum(sum(x[i] for i in p)%2 for p in F) for x in product((0,1),repeat=15))
    assert H[0]==1 and min(k for k in H if k)==15
    return dict(sorted(H.items()))
if __name__=='__main__':
    if len(sys.argv)==1:out=dict(mixed=checks(),laver=laver(),bsd=bsd(),hodge=hodge(),words=topology(),binary=binary())
    elif sys.argv[1:] in (['--mixed'],['--list13'],['--pairs7']):
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if len(y)!=105:raise ValueError('105 readings required')
        if sys.argv[1]=='--pairs7':out=pairs7(y)
        elif sys.argv[1]=='--list13':out=list13(y)
        else:
            out=report(decoded(y),y);out['within_seven']=len(out['errors'])<=7
    else:raise SystemExit(__doc__)
    print(json.dumps(out,indent=2))
