"""S42 XXII. Python 3.9+. --triples or --pairs10 reads a JSON array."""
import json,sys
from fractions import Fraction as Q
from itertools import combinations,product
from collections import Counter
from math import comb,gcd,isqrt
from random import Random
if not __debug__:raise SystemExit("Remove -O")
V=range(21); B=[list(range(i,i+7)) for i in (0,7,14)]
P=list(combinations(V,2))
local=[list(combinations(b,3)) for b in B]
cross=[(a,7+(a+d)%7,14+(a+2*d)%7) for a in range(7) for d in range(1,7)]
F=sum(local,[])+cross
def enc(x,forms=F):return [sum(x[i] for i in f) for f in forms]
def report(x,y,forms=F):
    return dict(x=[str(a) for a in x],errors=[k+1 for k,(z,w) in enumerate(zip(enc(x,forms),y)) if z!=w])
def pairs(y):
    lookup=dict(zip(P,y))
    def e(i,j):return lookup[tuple(sorted((i,j)))]
    out=[]
    for i in V:
        t=sorted(e(i,j)+e(i,k)-e(j,k) for j,k in P if i not in (j,k))[94]/Q(2)
        z=[t if j==i else e(i,j)-t for j in V]
        r=report(z,y,P)
        if len(r['errors'])<=10 and r not in out:out.append(r)
    return out
def maj(v):
    a,k=Counter(v).most_common(1)[0]
    return a if 2*k>len(v) else None
def decode(y):
    H=dict(zip(F,y))
    def e(*a):return H[tuple(sorted(a))]
    def block(g):
        b=B[g]; z={b[0]:0}
        diff={(i,j):maj([e(i,k,l)-e(j,k,l) for k,l in combinations([a for a in b if a not in (i,j)],2)]) for i,j in combinations(b,2)}
        for _ in range(6):
            for (i,j),v in diff.items():
                if v is None:continue
                if i in z:z[j]=z[i]-v
                if j in z:z[i]=z[j]+v
        if len(z)<7:return None
        w=maj([H[f]-sum(z[i] for i in f) for f in local[g]])
        return None if w is None else {i:u+w/Q(3) for i,u in z.items()}
    blocks=[block(g) for g in range(3)]
    def valid(z):
        return len(z)==21 and sum(sum(z[i] for i in f)!=H[f] for f in F)<=10
    def suggest(i,forms,z):
        return maj([H[f]-sum(z[k] for k in f if k!=i) for f in forms if i in f])
    if all(blocks):
        z={i:a for block in blocks for i,a in block.items()}
        if valid(z):return report([z[i] for i in V],y)
    for g in range(3):
        others=[block for j,block in enumerate(blocks) if j!=g]
        if not all(others):continue
        z={i:a for block in others for i,a in block.items()}
        for i in B[g]:
            a=suggest(i,cross,z)
            if a is not None:z[i]=a
        if valid(z):return report([z[i] for i in V],y)
        for i in B[g]:
            if not all(k in z for k in B[g] if k!=i):continue
            w=z.copy();a=suggest(i,local[g],w)
            if a is None:continue
            w[i]=a
            if valid(w):return report([w[i] for i in V],y)
    return None
def blockbound():
    best=[]
    for k in range(1,8):
        m=0
        for p in range(k+1):
            q=k-p;r=7-k
            m=max(m,comb(r,3)+p*q*r+p*q*(max(p,q)-1)//2)
        best.append(35-m)
    assert min(best)==15
    return best
def tests():
    assert len(F)==len(set(F))==147
    assert all(sum(i in f for f in F)==21 for i in V)
    assert all(sum(i in f and k in f for f in cross)<=1 for i,k in P)
    x=[Q(i-9,13) for i in V]
    rng=Random(22)
    for j in range(300):
        y=enc(x)
        if j<21:S=rng.sample([k for k,f in enumerate(F) if j in f],10)
        elif j<60:S=rng.sample(range(35),5)+rng.sample(range(35,70),5)
        elif j<105:S=rng.sample(range(35),6)+rng.sample([k for k in range(105,147) if j%7 in F[k]],4)
        elif j<160:S=rng.sample(range(35),10)
        else:S=rng.sample(range(147),j%11)
        for i in S:y[i]+=rng.choice([-1,1])*Q(7,5)
        r=decode(y)
        assert r==report(x,y)
    for i in V:
        y=[0]*147
        for k in [j for j,f in enumerate(F) if i in f][:11]:y[k]=1
        assert decode(y)['x'][i]=='1'
    assert len(pairs([1]*10+[0]*200))==2
    binary=Counter()
    for s in range(128):
        w=sum(sum((s>>i)&1 for i in f)%2 for f in local[0])
        binary[w]+=1
    assert min(w for w in binary if w)==15
    return dict(minimum=147,lower_by_support=blockbound(),binary=dict(binary),trials=300,wrong_at_11=21,masks=sum(comb(147,j) for j in range(11)))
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
        n=ok=neg=0
        for v in product([-2,-1,1,2],repeat=2*m):
            r=v[::2];j=v[1::2];p=sum(r);q=sum(j)
            if p*q==0 or gcd(p,q)!=1:continue
            A=[];B=[];t=0
            for a,b in zip(r,j):
                A.append(t);t+=q*a;B.append(t);t-=p*b
            if not (len(set(x%p for x in A))==len(set(x%q for x in A))==m or min(r)>0 or min(j)>0):continue
            assert len(set(A+B))==2*m and t==0
            c=min(A+B)+max(A+B)
            sym={c-a for a in A}==set(B)
            rev=any(all(r[i]==r[(l-i)%m] and j[i]==j[(l-i-1)%m] for i in range(m)) for l in range(m))
            assert sym==rev
            n+=1;ok+=sym;neg+=min(r)<0 and min(j)<0
        counts.append([m,n,ok,neg])
    return counts
def hodge():
    p=53
    q=next(q for q in range(77,5000,24) if q%5 in (2,3) and all(q%a for a in range(2,isqrt(q)+1)) and pow(q,26,p)==p-1)
    n=5*p*q
    def f(m,t):return 1 if 2*(t%m)<m else -1
    sums=[sum(f(n,t) for t in range(i,n,5) if gcd(t,n)==1) for i in range(1,5)]
    assert sums==[f(5,i)-f(5,i*pow(p,-1,5))-f(5,i*pow(q,-1,5))+f(5,i*pow(p*q,-1,5)) for i in range(1,5)]
    return dict(level=n,primes=[p,q],sums=sums,codimension=(p-1)*(q-1)//2+1)
def ns():
    mx=Q(0)
    for d in range(7):
        for bits in product([0,2],repeat=d+1):
            t=[(i+1)**3+u for i,u in enumerate(bits)]
            L=[]
            for x in t:
                a=Q(1)
                for y in t:
                    if x!=y:a*=Q(y,y-x)
                L.append(a)
            assert all(sum(l*x**k for l,x in zip(L,t))==(k==0) for k in range(d+1))
            mx=max(mx,sum(abs(l)*x for l,x in zip(L,t)))
    return dict(tests=254,max_sample=str(mx))
def laver():
    # Formal power series (1-q^4)R(q)=(1-q)^2.
    r=([1,-2,1,0]*32)
    assert [r[j]-(r[j-4] if j>=4 else 0) for j in range(128)]==[1,-2,1]+[0]*125
    # For the monomial P(y)=y^j, Z = cos(theta/2)^(2(N+j)).
    # Test the frequency bound, and vanishing derivatives for P=(1-y)^m.
    cases=0
    for n in range(1,15):
        for m in range(1,n+1):
            a=Counter()
            for j in range(m+1):
                p=n+j
                for k in range(-p,p+1):
                    a[k]+=Q((-1)**j*comb(m,j)*comb(2*p,p+k),4**p)
            assert max(map(abs,a))<=2*n
            assert all(sum(v*k**s for k,v in a.items())==0 for s in range(2*m))
            assert sum(v*k**(2*m) for k,v in a.items())!=0
            cases+=1
    return dict(period_terms=len(r),vanishing_tests=cases)
if __name__=='__main__':
    if len(sys.argv)==1:
        r=dict(game=tests(),laver=laver(),navier=ns(),hodge=hodge(),bsd=bsd(179),words=topology())
    else:
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if sys.argv[1:]==['--triples'] and len(y)==147:r=decode(y)
        elif sys.argv[1:]==['--pairs10'] and len(y)==210:r=pairs(y)
        else:raise SystemExit(__doc__)
    print(json.dumps(r,indent=2))

