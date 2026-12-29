"""S42 XVIII, Python 3.9+ without -O. --mixed, --list15, --pairs8 read 136 values from JSON."""
from fractions import Fraction as Q
from math import comb,gcd,prod
from itertools import product,combinations
from collections import Counter
import json,sys
if not __debug__:raise SystemExit('Remove -O')
V=tuple(range(17));P=list(combinations(V,2))
F=[p for p in P if p[1]-p[0] not in (1,16)]+[tuple(sorted((i,(i+2)%17,(i+5)%17))) for i in V]
def enc(x,forms=F):return [sum(x[i] for i in p) for p in forms]
table=[4,5,6,7,8,9,10,11,13,14,1,3,16,2]
def plan(i):
    def edge(*a):return F.index(tuple(sorted((i+v)%17 for v in a)))
    R=[[(edge(0,a,b),3),(edge(a,b),-3)] for a,b in [(2,5),(12,14),(3,15)]]
    for j,k in enumerate(table,2):
        R.append([(edge(0,j),3),(edge(k,k+2,k+5),1)]+[(edge(j,k+r),-1) for r in (0,2,5)])
    return R
plans=[plan(i) for i in V]
def votes(y):return [[sum(y[q]*a for q,a in row) for row in R] for R in plans]
def decoded(y):return [Q(sorted(v)[8])/3 for v in votes(y)]
def report(x,y,forms=F):return dict(x=[str(z) for z in x],errors=[i for i,(a,b) in enumerate(zip(enc(x,forms),y),1) if a!=b])
def list15(y):
    opts=[[Q(a)/3 for a,n in Counter(v).items() if n>=2] for v in votes(y)]
    out=[]
    # At least two correct votes per coordinate. Each wrong partial answer consumes a mismatch budget.
    groups=[[q for q,f in enumerate(F) if max(f)==i] for i in V]
    def visit(x,r):
        i=len(x)
        if i==17:out.append(report(x,y));return
        for t in opts[i]:
            w=x+[t]
            d=sum(sum(w[a] for a in F[q])!=y[q] for q in groups[i])
            if d<=r:visit(w,r-d)
    visit([],15)
    return sorted(out,key=lambda w:len(w['errors']))
def pairs8(y):
    def e(i,j):return y[P.index(tuple(sorted((i,j))))]
    out={}
    for i in V:
        a=Q(sorted(e(i,j)+e(i,k)-e(j,k) for j,k in P if i not in (j,k))[59])/2
        z=tuple(a if j==i else e(i,j)-a for j in V)
        h=report(z,y,P)
        if len(h['errors'])<=8:out[z]=h
    return list(out.values())
def checks():
    assert len(set(F))==136
    for i,R in enumerate(plans):
        assert len(R)==17 and len(set(q for row in R for q,a in row))==76
        for row in R:
            assert sum(abs(a) for q,a in row)<=7
            for v in V:assert sum(a for q,a in row if v in F[q])==3*(v==i)
    h=[7,1,-4]+[1]*14
    w=enc(h);bad=[q for q,z in enumerate(w) if abs(z)>3]
    assert len(bad)==16
    y=[0]*136
    for i,k in enumerate(bad):y[k]=w[k]*(1 if i<8 else -1)
    for s in [1,-1]:assert sum(abs(s*z-t)>3 for z,t in zip(w,y))==8
    assert decoded(y)[0]==0
    star=[q for q,f in enumerate(F) if 0 in f]
    nums=[]
    for r in range(8,16):
        k=17-r;y=[0]*136
        for j,q in enumerate(star):y[q]=min(j//k,17//k-1)
        nums.append(sum(len(z['errors'])<=r for z in list15(y)))
    assert nums==[1,2,2,2,3,4,5,8]
    assert len(pairs8([1]*8+[0]*128))==2
    co=Counter(sum(i in f and j in f for f in F) for i,j in P)
    assert co=={0:17,1:68,2:51}
    return dict(formulas=289,basis=4913,covered=sum(comb(136,k) for k in range(9)),sharp=nums,codegrees=sorted(co.items()),noise_bad=[q+1 for q in bad])

def bsd():
    p=107;out=[]
    for d,m in [(2,32),(p,16),(2*p,16)]:
        r={(d*i**4+4*p*p//d*j**4)%m for i,j in product(range(m),repeat=2) if i%2 or j%2}
        assert not r&{i*i%m for i in range(m)}
        out.append([d,m,sorted(r)])
    l,h=Q(98966,100000),Q(98969,100000)
    t,T=Q(10379,10**6),Q(10382,10**6)
    assert (Q(31415,10000)/214)**2>2*t*t and (Q(31416,10000)/214)**2<2*T*T
    assert l<1-T+T**2/2-T**3/6 and h>1-t+t**2/2 and pow(-32,53,p)==1
    a=Counter()
    for j,k in product(range(14),range(-14,15)):
        n=(2*j+1)**2+4*k*k
        if n<801 and n%p:a[n]+=(2*j+1)*(-1 if (j+k)%2 else 1)*(1 if pow(n,53,p)==1 else -1)
    b=sum(v*(l if v>0 else h)**n/n for n,v in a.items())-2*h**801/(1-h**4)
    assert b>Q(11,10)
    return dict(residues=out,level=32*p*p,lower=str(b),coefficients=sorted(a.items()))
def laver():
    from math import factorial
    def low(x,n):return sum(x**i/Q(factorial(i)) for i in range(n+1))
    a=Q(6,10**26);T=3*10**12;b=Q(4,10**13)
    assert a*(T*T-Q(1,4))>Q(1,2)
    assert (b-a)**2/(4*a)-Q(1,2)-a/4>Q(16,100)
    assert low(Q(32),80)>10**13
    assert Q(15,100)*(1+T*T)*T*T/Q(10**65)<Q(1,10**8)
    assert low(Q(9),36)>8000
    coeff=Q(7,10000)*Q(80,51)+Q(1,10**8)
    assert Q(3,1)*Q(1,20)*37/8000 < Q(7,10000) and coeff<Q(11,10000)
    rem=20000/low(Q(18),55)+100/low(Q(50),100)+Q(1,10**6)
    assert rem<Q(4,10000) and coeff+rem<Q(2,1000)
    U=T*T//2-320
    for u in (200,U-1,U,U+1,10**25,10**100):
        width=max(0,u-U)/(2*u*(T*T-Q(1,4)))
        assert 0<=width<a and -Q(T*T,4)+Q(u,2)-width*u*(T*T-Q(1,4))<=-160
    for q in (Q(1,4),Q(1,16),-Q(1,5)):
        trunc=sum(c*q**j for j,c in enumerate([1,-2,1,0]*25))
        assert trunc/(1-q**100)==(1-q)**2/(1-q**4)
    return dict(T=T,unaveraged_through=U,a=str(a),window=str(b),toy_threshold=str(Q(4,1599)))
def hodge():
    levels=[(5,53),(173,797),(1277,7757)]
    for p,q in levels:
        for x,y in [(p,q),(q,p)]:
            assert x%24==5 and all(x%k for k in range(2,int(x**.5)+1))
            assert pow(x,(y-1)//2,y)==y-1
    assert all(gcd(prod(x),prod(y))==1 for x,y in combinations(levels,2))
    return levels
def topology():
    n=0
    for j,k in product(range(-90,91),repeat=2):
        if j*k and abs(j+k)==1:
            z=-Q(k,j)
            assert j*z+k==0 and j/z+k!=0 and z!=1
            n+=1
    return n
def binary():
    masks=[sum(1<<i for i in f) for f in F]
    parity=[0]
    for i in V:parity += [1-t for t in parity]
    H=Counter(sum(parity[x&m] for m in masks) for x in range(1<<17))
    assert H[0]==1 and min(k for k in H if k)==17
    return dict(sorted(H.items()))
if __name__=='__main__':
    if len(sys.argv)==1:out=dict(mixed=checks(),laver=laver(),bsd=bsd(),hodge=hodge(),words=topology(),binary=binary())
    elif sys.argv[1:] in (['--mixed'],['--list15'],['--pairs8']):
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if len(y)!=136:raise ValueError('136 readings required')
        if sys.argv[1]=='--pairs8':out=pairs8(y)
        elif sys.argv[1]=='--list15':out=list15(y)
        else:
            out=report(decoded(y),y);out['within_eight']=len(out['errors'])<=8
    else:raise SystemExit(__doc__)
    print(json.dumps(out,indent=2))
