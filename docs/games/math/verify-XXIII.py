"""S42 XXIII. python3 -B verify-XXIII.py [--pairs|--list20|--robust] with 231 rational readings."""
from fractions import Fraction as Q
from math import gcd,comb,isqrt
from itertools import combinations,product
from collections import Counter
import json,sys
if not __debug__:raise SystemExit("Remove -O")
V=range(22);P=list(combinations(V,2));idx={e:q for q,e in enumerate(P)}
def edge(i,j):return idx[min(i,j),max(i,j)]
def enc(x):return [x[i]+x[j] for i,j in P]
def plan(i):
    R=[k for k in V if k!=i]
    return [(edge(i,j),edge(j,k),edge(j,l),edge(k,l)) for r,j in enumerate(R)
        for k,l in [(R[(r+1)%21],R[(r+3)%21])]]
plans=[plan(i) for i in V]
def twice(y):return [sorted(2*y[a]-y[b]-y[c]+y[d] for a,b,c,d in rows)[10] for rows in plans]
def report(x,y):return dict(x=[str(Q(s)/2) for s in x],errors=[i+1 for i,(a,b) in enumerate(zip(enc(x),y)) if a!=2*b])
def list20(y):
    out={}
    def e(i,j):return y[edge(i,j)]
    for i in V:
        a=sorted(e(i,k)+e(i,j)-e(j,k) for j,k in P if i not in (j,k))[104]
        z=[a if j==i else 2*e(i,j)-a for j in V]
        bad=[p for p,b,c in zip(P,enc(z),y) if b!=2*c]
        for j in V:
            if j==i:continue
            rest=20-sum(j not in p for p in bad)
            if rest<0:continue
            for t,m in Counter(2*e(j,k)-z[k] for k in V if k!=j).items():
                if 21-m<=rest:
                    w=z[:];w[j]=t
                    out[tuple(w)]=report(w,y)
    return sorted(out.values(),key=lambda v:len(v['errors']))
def robust(y):
    def e(a,b):return y[edge(a,b)]
    def med(v):
        return sorted(v)[(len(v)-1)//2]
    return [med([med([e(i,j)+e(i,k)-e(j,k) for k in V if k not in (i,j) and e(i,k)!=None and e(j,k)!=None])
       for j in V if i!=j and e(i,j)!=None]) for i in V]
def exactmask():
    for i,rows in enumerate(plans):
        assert len({e for row in rows for e in row})==84
        for a,b,c,d in rows:
            for k in V:assert 2*(k in P[a])-(k in P[b])-(k in P[c])+(k in P[d])==2*(k==i)
    h=[5,-3]+[1]*20;y=[0]+[3]*10+[-3]*10+[0]*210
    for sign in [-1,1]:
        assert sum(abs(sign*t-2*u)>2 for t,u in zip(enc(h),y))==10
    assert twice(y)[0]==0 and max(map(abs,enc([3]+[-1]*21)))==2
    sizes=[]
    for r in range(10,21):
        m=21-r
        z=[min(i//m,21//m-1) for i in range(21)]+[0]*210
        sizes.append(sum(len(a['errors'])<=r for a in list20(z)))
    assert sizes==[1,2,2,2,3,3,4,5,7,10,21]
    L=list20([0]+[1]*20+[0]*210)
    assert any(a['x']==['0']*22 for a in L) and any(a['x']==['1','-1']+['0']*20 for a in L)
    from random import Random
    rng=Random(23)
    for t in range(10):
        for j in range(12):
            x=[rng.randrange(-100,100) for i in V]
            z=[a+rng.choice([-1,1]) for a in enc(x)]
            loc=rng.sample(range(231),19-t)
            for k in loc[:t]:z[k]+=400
            for k in loc[t:]:z[k]=None
            assert max(abs(u-2*v) for u,v in zip(robust(z),x))<=3
    return dict(votes=462,tests=10164,masks=sum(comb(231,j) for j in range(11)),sizes=sizes,noisy=120)
def group():
    for i,j in P:
        R=[k for k in V if k not in (i,j)]
        used={edge(i,j)}
        for k,l in zip(R,R[1:]+R[:1]):
            row=[edge(i,k),edge(k,l),edge(l,j)]
            assert not used.intersection(row)
            used.update(row)
            for v in V:assert sum(a*(v in P[q]) for a,q in zip([1,-1,1],row))==(v in (i,j))
        assert len(used)==61
    return dict(tests=231*20*22)
def bsd(p):
    assert p%8==3 and all(p%q for q in range(2,isqrt(p)+1))
    out=[]
    for d,m in [(2,32),(p,16),(2*p,16)]:
        r={(d*i**4+4*p*p//d*j**4)%m for i,j in product(range(m),repeat=2) if i%2 or j%2}
        assert not r&{i*i%m for i in range(m)}
        out.append([d,m,sorted(r)])
    # rational bounds on pi/(2*p*sqrt(2))
    D=10**11
    def approx(u):return Q(isqrt((u*D)**2//(8*p*p*10**18)),D)
    t,T=approx(3141592653),approx(3141592654)+Q(1,D)
    assert t*t*8*p*p<Q(3141592653,10**9)**2 and T*T*8*p*p>Q(3141592654,10**9)**2
    l=Q(int((1-T+T*T/2-T**3/6)*D),D)
    h=Q(int((1-t+t*t/2)*D)+1,D)
    assert pow(-32,(p-1)//2,p)==1
    a=Counter();N=2001
    for j,k in product(range(23),range(-23,24)):
        n=(2*j+1)**2+4*k*k
        if n<N and n%p:a[n]+=(2*j+1)*(-1 if (j+k)%2 else 1)*(1 if pow(n,(p-1)//2,p)==1 else -1)
    b=sum(v*(l if v>0 else h)**n/n for n,v in a.items())-2*h**N/(1-h**4)
    assert b>0
    return dict(level=32*p*p,residues=out,l=str(l),h=str(h),lower_floor12=int(b*10**12),coefficients=sorted(a.items()))
def topology():
    counts=[]
    for m in (2,3,4):
        n=ok=both=0
        for v in product([-2,-1,1,2],repeat=2*m):
            r=v[::2];j=v[1::2];p=sum(r);q=sum(j)
            if p*q==0 or gcd(p,q)!=1:continue
            A=[];B=[];t=0
            for a,b in zip(r,j):
                A.append(t);t+=q*a;B.append(t);t-=p*b
            if len(set(A+B))!=2*m:continue
            g,h=[m-len(set(x%a for x in A)) for a in (p,q)]
            if max(g,h)>1:continue
            c=min(A+B)+max(A+B)
            sym={c-a for a in A}==set(B)
            rev=any(all(r[i]==r[(l-i)%m] and j[i]==j[(l-i-1)%m] for i in range(m)) for l in range(m))
            assert sym==rev
            n+=1;ok+=sym;both+=int(g==h==1)
        counts.append([m,n,ok,both])
    return counts
def hodge():
    out=[]
    for M in (53,53**2,53*173,53**2*173):
        n=5*M
        def f(m,t):return 1 if 2*(t%m)<m else -1
        U=[t for t in range(1,n,5) if gcd(t,n)==1]
        sums=[sum(f(n,i*t) for t in U) for i in range(1,5) if gcd(i,n)==1]
        def inv(x):return pow(x,-1,5)
        primes=[p for p in (53,173) if M%p==0]
        g={i:f(5,i) for i in range(1,5)}
        for p in primes:g={i:g[i]-g[i*inv(p)%5] for i in g}
        assert sums==list(g.values())
        out.append([M,len(U),sums])
    return out
def ns():
    mx=Q(0)
    for d in range(8):
        for bits in product([0,2],repeat=d+1):
            t=[u+v for u,v in zip([1,5]+[16*n*n for n in range(1,d)],bits)]
            L=[]
            for x in t:
                a=Q(1)
                for y in t:
                    if x!=y:a*=Q(y,y-x)
                L.append(a)
            assert all(sum(l*x**k for l,x in zip(L,t))==(k==0) for k in range(d+1))
            mx=max(mx,sum(abs(l)*x for l,x in zip(L,t)))
    return dict(tests=510,max_sample=str(mx))
def ym():
    for k in range(2,9):
        for n in range(1,25):
            assert sum((b-a+1)**k-2*(b-a)**k+(b-a-1)**k for a,b in combinations(range(n),2))+n==n**k
    return dict(minmax=168)
def laver():
    for m in range(1,50):
        c=Counter(i-j for i in range(m+1) for j in range(m+1))
        assert all(c[k]==m+1-abs(k) for k in range(-m,m+1))
    for a in (Q(1,10),Q(11,100)):
        assert 4*a<Q(1,2) and 1+2*a+2*a<2
    return dict(fejer=49,exponent='1/10')
if __name__=='__main__':
    if len(sys.argv)==1:
        r=dict(game=exactmask(),laver=laver(),yang=ym(),navier=ns(),hodge=hodge(),bsd=bsd(211),topology=topology(),group=group())
    else:
        y=[None if t is None else Q(t) for t in json.load(sys.stdin,parse_float=Q)]
        if len(y)!=231:raise ValueError("231 readings required")
        if sys.argv[1:]==['--robust'] and y.count(None)<=19:
            r=dict(x=[str(Q(t)/2) for t in robust(y)],erasures=y.count(None))
        elif None in y:raise ValueError("null only in --robust with at most 19 erasures")
        elif sys.argv[1:]==['--pairs']:
            r=report(twice(y),y);r['within_ten']=len(r['errors'])<=10
        elif sys.argv[1:]==['--list20']:r=list20(y)
        else:raise SystemExit(__doc__)
    print(json.dumps(r,indent=2))
