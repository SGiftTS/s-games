"""S42 XVII, Python 3.9+ without -O. --pairs or --list14 reads a JSON list of 120 rational numbers."""
import sys,json
from math import gcd,comb,prod,isqrt,factorial,log,pi,exp,sqrt,fsum
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations,product
if not __debug__:raise SystemExit('Remove -O')
V=tuple(range(16));P=list(combinations(V,2))
index={e:i for i,e in enumerate(P)}
def edge(i,j):return index[min(i,j),max(i,j)]
def enc(x):return [x[i]+x[j] for i,j in P]
def plan(i):
    R=[j for j in V if j!=i]
    return [(edge(i,j),edge(j,k),edge(j,l),edge(k,l)) for r,j in enumerate(R)
            for k,l in [(R[(r+1)%15],R[(r+3)%15])]]
plans=[plan(i) for i in V]
def decoded(y):
    return [sorted(2*y[a]-y[b]-y[c]+y[d] for a,b,c,d in row)[7] for row in plans]
def report(x,y):
    return dict(x=[str(Q(s)/2) for s in x],errors=[q+1 for q,(a,b) in enumerate(zip(enc(x),y)) if a!=2*b])
def list14(y):
    out={}
    def t(i,j):return y[edge(i,j)]
    Y=[2*a for a in y]
    for i in V:
        s=sorted(t(i,j)+t(i,k)-t(j,k) for j,k in P if i not in (j,k))[52]
        x=[s if k==i else 2*t(i,k)-s for k in V]
        mismatch=[q for q,(a,b) in enumerate(zip(enc(x),Y)) if a!=b]
        for j in V:
            if i==j:continue
            left=14-sum(j not in P[q] for q in mismatch)
            if left<0:continue
            for v,n in Counter(2*t(j,k)-x[k] for k in V if k!=j).items():
                if 15-n>left:continue
                w=x[:];w[j]=v
                out[tuple(w)]=report(w,y)
    return sorted(out.values(),key=lambda d:len(d['errors']))
def finite():
    for i,R in enumerate(plans):
        assert len(set(q for row in R for q in row))==60
        for a,b,c,d in R:
            for v in V:assert 2*(v in P[a])-(v in P[b])-(v in P[c])+(v in P[d])==2*(i==v)
    h=[5,-3]+[1]*14;y=[0]+[3]*7+[-3]*7+[0]*105
    for s in [1,-1]:assert sum(abs(s*z-2*w)>2 for z,w in zip(enc(h),y))==7
    assert decoded(y)[0]==0
    counts=[]
    for r in range(7,15):
        k=15-r
        v=[min(j//k,15//k-1) for j in range(15)]+[0]*105
        L=list14(v)
        counts.append(sum(len(u['errors'])<=r for u in L))
    assert counts==[1,2,2,3,3,5,7,15]
    L=list14([0]+[1]*14+[0]*105)
    assert any(w['x']==['1','-1']+['0']*14 for w in L) and any(w['x']==['0']*16 for w in L)
    x=[Q(i*i-23,7) for i in V];y=enc(x)
    for D in [[],range(7),range(14),[edge(i,i+1) for i in range(14)],[edge(i,j) for i in range(3) for j in range(3,7)]]:
        z=y[:]
        for q in D:z[q]+=Q((-1)**q*(q+3),19)
        if len(D)<=7:assert decoded(z)==[2*t for t in x]
        assert any(w['x']==list(map(str,x)) for w in list14(z))
    return dict(estimates=240,basis=3840,covered=sum(comb(120,j) for j in range(8)),max_list=counts,
                distance_bounds=[120-comb(16-k,2)-k*k//4 for k in range(1,17)])
def bsd():
    p=83;residues=[]
    for d,m in [(2,32),(p,16),(2*p,16)]:
        R={(d*u**4+4*p*p//d*v**4)%m for u,v in product(range(m),repeat=2) if u%2 or v%2}
        assert not R&{i*i%m for i in range(m)}
        residues.append([d,m,sorted(R)])
    lo,hi=Q(98670,100000),Q(98672,100000)
    t,T=Q(13381,10**6),Q(13384,10**6)
    assert (Q(31415,10000)/166)**2>2*t*t and (Q(31416,10000)/166)**2<2*T*T
    assert lo<1-T+T**2/2-T**3/6 and hi>1-t+t**2/2 and pow(-32,41,83)==1
    a=Counter()
    for j,k in product(range(12),range(-12,13)):
        n=(2*j+1)**2+4*k*k
        if n<601 and n%p:a[n]+=(2*j+1)*(-1 if (j+k)%2 else 1)*(1 if pow(n,41,p)==1 else -1)
    bound=sum(c*(lo if c>0 else hi)**n/n for n,c in a.items())-2*hi**601/(1-hi**4)
    assert bound>Q(12,100)
    return dict(residues=residues,level=32*p*p,coefficients=sorted((n,v) for n,v in a.items()),lower=str(bound))
def hodge():
    P=[5,53,173,797,1277,7757];R=prod(P);out=[]
    for p in P:
        assert p%24==5 and all(p%k for k in range(2,isqrt(p)+1))
        assert all(pow(p,(q-1)//2,q)==q-1 for q in P if p!=q)
        e=2*prod((q-1)//4 for q in P if q!=p)
        assert pow(p,e,R//p)==R//p-1
        out.append([p,R//p,e])
    assert pow(5,5,11)==1
    return out
def primes():
    N=65536
    b=[1]*(N+1);d=b.copy();P=[];mark=[0]*(N+1)
    for p in range(2,N+1):
        if mark[p]:continue
        if p>=5:P.append(p)
        for k in range(p,N+1,p):mark[k]=1;b[k]*=-2 if p>=5 else 0
        for k in range(p*p,N+1,p*p):b[k]=0
        r=p
        while r<=N:
            for k in range(r,N+1,r):d[k]*=2 if p>=5 else 0
            r*=p
    e=[0]*(N+1)
    for n in range(1,N+1):
        if b[n]:
            for k in range(1,N//n+1):e[n*k]+=b[n]*d[k]
    assert e[1]==1 and not any(e[2:])
    # Compare the three logarithmic sums coefficient by coefficient on each prime label.
    layers=[(16**j,(1,-2,1,0)[j%4]) for j in range(5)]
    a=[0]*(N+1)
    for q,c in layers:
        for n in range(1,N//q+1):a[q*n]+=c*b[n]
    out=[0]*(N+1)
    for n in range(1,N+1):
        if a[n]:
            for k in range(1,N//n+1):out[n*k]+=a[n]*d[k]
    for p in P:
        for j in range(1,N//p+1):assert out[j]==dict(layers).get(j,0)
    def sample(X):
        y=fsum(c*log(p)*exp(-log(q*p/X)**2) for q,c in layers for p in P if p*q<=N)
        A=sqrt(pi)*exp(.25)*(1-1/16)**2/(1-16**-4)
        return [X,y,(A*X-y)/sqrt(X)]
    return dict(limit=N,prime_labels=len(P),samples=[sample(x) for x in [32,128,512,2048,8192]])
def constants():
    def partial(x,n):return sum(x**j/Q(factorial(j)) for j in range(n+1))
    x=Q(1,16);h=partial(x,8)
    assert (Q(532,1000)*85/24)**2<Q(31415,10000)*h*h
    assert Q(31416,10000)*(h+2*x**9/factorial(9))**2<(Q(534,1000)*85/24)**2
    assert partial(Q(9),35)>8000 and partial(Q(20),60)>400000000
    assert Q(80,51)/1000+Q(100000,400000000)<Q(2,1000)
    return True
def topology():
    n=0
    for r,j,k in product(range(-7,8),repeat=3):
        if r and j!=k and j%(j-k)==0 and gcd(2*r,j+k)==1:
            a=j//(j-k)
            assert 1-2*a==-(j+k)//(j-k)
            n+=1
    return n
def binary():
    C=Counter(sum(x[i]!=x[j] for i,j in P) for x in product((0,1),repeat=16))
    assert C[0]==2 and min(k for k in C if k)==15
    return dict(sorted(C.items()))
if __name__=='__main__':
    if len(sys.argv)==1:out=dict(pairs=finite(),laver=primes(),bounds=constants(),bsd=bsd(),hodge=hodge(),word_checks=topology(),binary=binary())
    elif sys.argv[1:] in (['--pairs'],['--list14']):
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if len(y)!=120:raise ValueError('120 readings required')
        if sys.argv[1]=='--list14':out=list14(y)
        else:
            out=report(decoded(y),y);out['within_seven']=len(out['errors'])<=7
    else:raise SystemExit(__doc__)
    print(json.dumps(out,indent=2))
