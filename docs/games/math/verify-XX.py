"""S42 XX, Python 3.9+ without -O. --mixed, --list17, --pairs9 read 171 values from JSON."""
from fractions import Fraction as Q
from math import comb,gcd,prod
from itertools import product,combinations
from collections import Counter
import json,sys
if not __debug__:raise SystemExit('Remove -O')
V=tuple(range(19));P=list(combinations(V,2))
F=[p for p in P if p[1]-p[0] not in (1,18)]+[tuple(sorted((i,(i+2)%19,(i+5)%19))) for i in V]
def enc(x,forms=F):return [sum(x[i] for i in p) for p in forms]
table=[4,5,6,7,8,9,10,11,12,13,15,16,1,18,3,2]
def plan(i):
    def edge(*a):return F.index(tuple(sorted((i+v)%19 for v in a)))
    R=[[(edge(0,a,b),3),(edge(a,b),-3)] for a,b in [(2,5),(14,16),(3,17)]]
    for j,k in enumerate(table,2):
        R.append([(edge(0,j),3),(edge(k,k+2,k+5),1)]+[(edge(j,k+r),-1) for r in (0,2,5)])
    return R
plans=[plan(i) for i in V]
def votes(y):return [[sum(y[q]*a for q,a in row) for row in R] for R in plans]
def decoded(y):return [Q(sorted(v)[9])/3 for v in votes(y)]
def report(x,y,forms=F):return dict(x=[str(z) for z in x],errors=[i for i,(a,b) in enumerate(zip(enc(x,forms),y),1) if a!=b])
def list17(y):
    opts=[[Q(a)/3 for a,n in Counter(v).items() if n>=2] for v in votes(y)]
    out=[]
    # At least two correct votes per coordinate. Each wrong partial answer consumes a mismatch budget.
    groups=[[q for q,f in enumerate(F) if max(f)==i] for i in V]
    def visit(x,r):
        i=len(x)
        if i==19:out.append(report(x,y));return
        for t in opts[i]:
            w=x+[t]
            d=sum(sum(w[a] for a in F[q])!=y[q] for q in groups[i])
            if d<=r:visit(w,r-d)
    visit([],17)
    return sorted(out,key=lambda w:len(w['errors']))
def pairs9(y):
    def e(i,j):return y[P.index(tuple(sorted((i,j))))]
    out={}
    for i in V:
        a=Q(sorted(e(i,j)+e(i,k)-e(j,k) for j,k in P if i not in (j,k))[76])/2
        z=tuple(a if j==i else e(i,j)-a for j in V)
        h=report(z,y,P)
        if len(h['errors'])<=9:out[z]=h
    return list(out.values())
def checks():
    assert len(set(F))==171
    for i,R in enumerate(plans):
        assert len(R)==19 and len(set(q for row in R for q,a in row))==86
        for row in R:
            assert sum(abs(a) for q,a in row)<=7
            for v in V:assert sum(a for q,a in row if v in F[q])==3*(v==i)
    h=[7,1,-4]+[1]*16
    w=enc(h);bad=[q for q,z in enumerate(w) if abs(z)>3]
    assert len(bad)==18
    y=[0]*171
    for i,k in enumerate(bad):y[k]=w[k]*(1 if i<9 else -1)
    for s in [1,-1]:assert sum(abs(s*z-t)>3 for z,t in zip(w,y))==9
    assert decoded(y)[0]==0
    star=[q for q,f in enumerate(F) if 0 in f]
    nums=[]
    for r in range(9,18):
        k=19-r;y=[0]*171
        for j,q in enumerate(star):y[q]=min(j//k,19//k-1)
        nums.append(sum(len(z['errors'])<=r for z in list17(y)))
    assert nums==[1,2,2,2,3,3,4,6,9]
    assert len(pairs9([1]*9+[0]*162))==2
    co=Counter(sum(i in f and j in f for f in F) for i,j in P)
    assert co=={0:19,1:95,2:57}
    return dict(formulas=361,basis=6859,covered=sum(comb(171,k) for k in range(10)),sharp=nums,codegrees=sorted(co.items()),noise_bad=[q+1 for q in bad])

def bsd():
    p=139;out=[]
    for d,m in [(2,32),(p,16),(2*p,16)]:
        r={(d*i**4+4*p*p//d*j**4)%m for i,j in product(range(m),repeat=2) if i%2 or j%2}
        assert not r&{i*i%m for i in range(m)}
        out.append([d,m,sorted(r)])
    l,h=Q(99203,100000),Q(99206,100000)
    t,T=Q(7990,10**6),Q(7992,10**6)
    assert (Q(31415,10000)/278)**2>2*t*t and (Q(31416,10000)/278)**2<2*T*T
    assert l<1-T+T**2/2-T**3/6 and h>1-t+t**2/2 and pow(-32,69,p)==1
    a=Counter()
    for j,k in product(range(16),range(-15,16)):
        n=(2*j+1)**2+4*k*k
        if n<1001 and n%p:a[n]+=(2*j+1)*(-1 if (j+k)%2 else 1)*(1 if pow(n,69,p)==1 else -1)
    b=sum(v*(l if v>0 else h)**n/n for n,v in a.items())-2*h**1001/(1-h**4)
    assert b>Q(85,1000)
    return dict(residues=out,level=32*p*p,lower_floor_12=str(Q((b*10**12).__floor__(),10**12)),coefficients=sorted(a.items()))

def group():
    assign=[2,1,18,3,4,5,6,7,8,9,10,11,12,13,16,15]
    for i in V:
        def pos(*w):return F.index(tuple(sorted((i+j)%19 for j in w)))
        rows=[[(pos(0,j,k),1),(pos(j,k),-1)] for j,k in [(2,5),(14,16),(3,17)]]
        for j,k in enumerate(assign,2):
            a,b=sorted({k,(k+2)%19,(k+5)%19}-{j})
            rows.append([(pos(0,j),1),(pos(j,a,b),1),(pos(j,a),-1),(pos(j,b),-1)])
        assert len(rows)==19 and len({q for row in rows for q,c in row})==70
        for row in rows:
            for r in V:assert sum(c for q,c in row if r in F[q])==(r==i)
    return dict(assign=assign,rows=361,tests=6859)
def laver():
    from math import factorial
    a=Q(6,10**26); U=45*10**23-320; B=U*U-40000
    sigma=1/(8*a*800); M=10**67
    assert sigma*B/(8*M)>500
    assert sum(Q(500**k,factorial(k)) for k in range(100))>10**70
    assert (1/(2*a)+Q(1,2))<=sigma*(U+200)/8
    assert sigma*B/8>100 and 2**100>10**25
    # Signed discrete Laplace sample and the separating polynomial.
    from itertools import product
    qs=[Q(i,80) for i in range(1,8)]
    tested=0
    for z in product((-2,1),repeat=len(qs)):
        p=[Q(1)]
        for i in range(len(qs)-1):
            if z[i]*z[i+1]>=0:continue
            r=(qs[i]+qs[i+1])/2
            p=[0]+p
            for j in range(len(p)-1):p[j]-=r*p[j+1]
        k=len(p)-1
        val=[c*sum(t*q**j for j,t in enumerate(p)) for q,c in zip(qs,z)]
        assert all(v*val[0]>0 for v in val)
        m=[sum(c*q**j for c,q in zip(z,qs)) for j in range(k+2)]
        assert abs(m[k+1])<=qs[-1]*abs(m[k])+sum(abs(p[j])*(abs(m[j+1])+qs[-1]*abs(m[j])) for j in range(k))
        tested+=1
    return dict(sign_patterns=tested,max_changes=M-1,orders='unbounded')
def hodge():
    units=[j for j in range(265) if gcd(j,265)==1]
    def f(n,x):return 1 if 2*(x%n)<n else -1
    for u in units:
        for r in (1,2):
            assert sum(f(265,u*t) for t in units if t%5==r)==f(5,u*r)-f(5,2*u*r)
    def w(a,b):return (a,b,-a-b,a-b)
    for a,b in product(range(-20,21),repeat=2):
        m=min(abs(a),abs(b));x=(a>0)-(a<0);y=(b>0)-(b<0)
        parts=[(m,w(x,y)),(abs(a)-m,w(x,0)),(abs(b)-m,w(0,y))]
        for j,v in enumerate(w(a,b)):
            assert sum(c*p[j] for c,p in parts)==v
            assert sum(c*abs(p[j]) for c,p in parts)==abs(v)
    return dict(lifts=2*len(units),conformal=41**2)
def topology():
    def normal(P):
        S=Counter()
        for a,c in P:S[a]+=c
        return {k:v for k,v in S.items() if v}
    n=0;passed=0
    for r,s,j,k in product(range(-8,9),repeat=4):
        p=r+s;q=j+k
        if not r*s*j*k*p*q or gcd(p,q)!=1:continue
        H=normal([(0,1),(q*r,-1),(q*r-p*j,1),(p*k,-1)])
        center=min(H)+max(H)
        ok=all(H.get(center-t)==-v for t,v in H.items())
        assert ok==(r==s or j==k)
        n+=1;passed+=ok
    return dict(words=n,passed=passed)
def binary():
    # Update only incident checks in Gray order.
    stars=[[q for q,f in enumerate(F) if i in f] for i in V]
    H=Counter([0]); check=[0]*171;w=0
    for t in range(1,1<<19):
        i=(t&-t).bit_length()-1
        for q in stars[i]:
            check[q]^=1
            w+=1 if check[q] else -1
        H[w]+=1
    assert H[0]==1 and min(k for k in H if k)==19
    return dict(sorted(H.items()))
if __name__=='__main__':
    if len(sys.argv)==1:out=dict(mixed=checks(),group=group(),laver=laver(),bsd=bsd(),hodge=hodge(),words=topology(),binary=binary())
    elif sys.argv[1:] in (['--mixed'],['--list17'],['--pairs9']):
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if len(y)!=171:raise ValueError('171 readings required')
        if sys.argv[1]=='--pairs9':out=pairs9(y)
        elif sys.argv[1]=='--list17':out=list17(y)
        else:
            out=report(decoded(y),y);out['within_nine']=len(out['errors'])<=9
    else:raise SystemExit(__doc__)
    print(json.dumps(out,indent=2))
