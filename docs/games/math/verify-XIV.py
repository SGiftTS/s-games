"""Python 3.9+ without -O. --mixed, --list9, --pairs6 read a JSON list in the order specified in XIV."""
import sys,json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,product
from math import comb,gcd,prod,exp,log,fsum
if not __debug__:raise SystemExit('Remove -O')
V=range(13);P=list(combinations(V,2))
F=[p for p in P if p[1]-p[0] not in (1,12)]+[tuple(sorted((i,(i+2)%13,(i+4)%13))) for i in V]
def enc(x,forms=F):return [sum(x[i] for i in p) for p in forms]
table=[(5,6),(5,8),(6,7),(7,12),(8,12),(1,10),(2,10),(2,3),(3,4),(1,4)]
def plan(i):
    def edge(*a):return F.index(tuple(sorted((i+v)%13 for v in a)))
    def t(k):return edge(k,k+2,k+4)
    R=[]
    for a,b in [(2,4),(9,11),(2,11)]:R.extend([[(edge(0,a,b),3),(edge(a,b),-3)]]*2)
    for j,ks in enumerate(table,2):
        for k in ks:R.append([(edge(0,j),3),(t(k),1)]+[(edge(j,k+r),-1) for r in (0,2,4)])
    return R
plans=[plan(i) for i in V]
def votes(y):
    return [[sum(y[q]*a for q,a in row) for row in R] for R in plans]
def decoded(y):
    return [Q(sorted(v)[12])/3 for v in votes(y)]
def report(x,y,forms=F):
    return dict(x=[str(z) for z in x],errors=[i for i,(a,b) in enumerate(zip(enc(x,forms),y),1) if a!=b])
def list9(y):
    options=[[Q(t)/3 for t,n in Counter(v).items() if n>=8] for v in votes(y)]
    groups=[[q for q,f in enumerate(F) if max(f)==i] for i in V]
    out=[]
    def visit(x,r):
        i=len(x)
        if i==13:out.append(report(x,y));return
        for t in options[i]:
            w=x+[t]
            d=sum(sum(w[a] for a in F[q])!=y[q] for q in groups[i])
            if d<=r:visit(w,r-d)
    visit([],9)
    return sorted(out,key=lambda a:len(a['errors']))
def pairs6(y):
    def e(i,j):return y[P.index(tuple(sorted((i,j))))]
    out={}
    for i in V:
        x=sorted(e(i,j)+e(i,k)-e(j,k) for j,k in P if i not in (j,k))
        a=Q(x[32])/2
        z=tuple(a if j==i else e(i,j)-a for j in V)
        h=report(z,y,P)
        if len(h['errors'])<=6:out[z]=h
    return list(out.values())
def finite():
    assert len(set(F))==78
    for i,R in enumerate(plans):
        assert len(R)==26
        for row in R:
            assert sum(abs(a) for q,a in row)<=7
            for v in V:assert sum(a for q,a in row if v in F[q])==3*(v==i)
        assert max(Counter(q for row in R for q,a in row).values())==2
    h=[7,1,-4]+[1]*10
    w=enc(h);bad=[q for q,z in enumerate(w) if abs(z)>3]
    assert len(bad)==12
    y=[0]*78
    for i,k in enumerate(bad):y[k]=w[k]*(1 if i<6 else -1)
    for s in [1,-1]:assert sum(abs(s*z-t)>3 for z,t in zip(w,y))==6
    assert decoded(y)[0]==0
    star=[q for q,f in enumerate(F) if 0 in f]
    assert len(star)==13
    nums=[]
    for r in range(6,10):
        w=[0]*78
        for k,q in enumerate(star):w[q]=k//(13-r)
        nums.append(sum(len(z['errors'])<=r for z in list9(w)))
    assert nums==[1,2,2,3]
    assert len(pairs6([1]*6+[0]*72))==2
    counts=Counter()
    for x in product((0,1),repeat=13):counts[sum(v%2 for v in enc(x))]+=1
    assert counts[0]==1 and min(k for k in counts if k)==13
    assert min(sum(t!=0 for t in enc([int(k==i)-int(k==j) for k in V])) for i,j in P)==20
    return dict(votes=338,basis=4394,load=sorted(Counter(Counter(q for r in plans[0] for q,a in r).values()).items()),
                masks_covered=sum(comb(78,k) for k in range(7)),noise_bad=[q+1 for q in bad],lists=nums,binary=dict(sorted(counts.items())))
def bsd():
    for d,m in [(2,32),(43,16),(86,16)]:
        sq={n*n%m for n in range(m)}
        residues={(d*u**4+(7396//d)*v**4)%m for u,v in product(range(m),repeat=2) if u%2 or v%2}
        assert not sq&residues
    lo,hi=Q(974,1000),Q(975,1000)
    assert (Q(314,100)/86)**2>2*Q(258,10000)**2
    assert (Q(22,7)/86)**2<2*Q(26,1000)**2
    assert hi*(1+Q(258,10000))>1 and pow(-32,21,43)==1
    a=Counter()
    for j,k in product(range(7),range(-6,7)):
        n=(2*j+1)**2+4*k*k
        if n<161 and n%43:a[n]+=(2*j+1)*(-1 if (j+k)%2 else 1)*(1 if pow(n,21,43)==1 else -1)
    bound=sum(c*(lo if c>0 else hi)**n/n for n,c in a.items())-2*hi**161/(1-hi**4)
    assert bound>Q(14,10)
    return dict(coefficients=sorted((n,v) for n,v in a.items() if v),lower=str(bound))
def hodge():
    result=[]
    for T in [(11,17),(23,53,149),(11,23)]:
        for p in T:
            m=prod(T)//p
            e=next((k for k in range(1,m) if pow(p,k,m)==m-1),None)
            assert (e is None)==(p==23 and m==11)
            result.append([p,m,e])
    return result
# Integer enclosures, unit = 1/10^18. The log remainder after 16 terms is < 2/(33*3^33*(1-1/9)).
SCALE=10**18
def up(n,d):return -(-n//d)
def log_unit(a,b):
    assert b<=a<=2*b
    r,s=a-b,a+b
    lo=sum(2*SCALE*r**k//(k*s**k) for k in range(1,33,2))
    return lo,lo+16+up(18*SCALE,8*33*3**33)
def kernel(n,x):
    if n<x:n,x=x,n
    k=n.bit_length()-x.bit_length()
    if x<<k>n:k-=1
    l,h=log_unit(n,x<<k)
    L,H=log_unit(2,1)
    l+=k*L;h+=k*H
    p=l*l//SCALE;q=up(h*h,SCALE)
    m=2**28
    a=SCALE-up(q,m)
    b=SCALE-p//m+up(q*q,2*m*m*SCALE)
    assert a>=0
    for _ in range(28):a,b=a*a//SCALE,up(b*b,SCALE)
    return a,b
def certify(C):
    from math import factorial
    L,H=log_unit(2,1)
    assert 69*SCALE<100*L and 100*H<70*SCALE
    assert sum(Q(345,100)**(2*k)/factorial(k) for k in range(31))>100000
    assert Q(4*65536,15*100000)*(Q(70,5)+Q(17,25)+Q(2,125))<3
    cert=[]
    for X in [128,512,2048]:
        l=h=0
        for n,c in enumerate(C):
            if c:
                a,b=kernel(n,X)
                l+=min(c*a,c*b);h+=max(c*a,c*b)
        assert (l>3*SCALE if X<2048 else h<-3*SCALE)
        cert.append(dict(X=X,partial_floor_milli=l*1000//SCALE,partial_ceil_milli=up(h*1000,SCALE),tail_lt=3))
    return cert

def balance():
    # Direct grouped product coefficients against a pair expansion and two geometric layer sums.
    N=65536
    mu=[0]*(N+1);mu[1]=1
    for i in range(1,N+1):
        for j in range(i+i,N+1,i):mu[j]-=mu[i]
    A=[0]*(N+1);B=A.copy()
    for i in range(1,N+1):
        if gcd(i,6)>1 or not mu[i]:continue
        for j in range(1,N//i+1):
            if gcd(j,6*i)==1 and i!=j:A[i*j]+=mu[i]*mu[j]
    for z in range(2,N+1):
        if gcd(z,6)!=1 or not mu[z]:continue
        r=z;k=0;d=2
        while d*d<=r:
            if r%d==0:k+=1;r//=d
            d+=1
        B[z]=mu[z]*2**(k+(r>1))
    assert A==B
    C=[0]*(N+1);D=C.copy()
    for r in range(5):
        a=(0,-1,2,-1)[r%4]
        for z in range(1,N//16**r+1):C[z*16**r]=a*A[z]
    for q,sg in [(16,1),(256,-1)]:
        k=1
        while k<=N:
            for j in range(1,N//k+1):D[j*k]+=sg*B[j]
            k*=q;sg=-sg
    assert C==D
    data=[]
    for X in [128,512,2048,8192,32768]:
        v=[c*exp(-log(n/X)**2) for n,c in enumerate(C) if c]
        data.append([X,fsum(x for x in v if x>0),-fsum(x for x in v if x<0)])
    return dict(limit=N,coefficients=sum(bool(v) for v in C),truncated=data,certificates=certify(C))
if __name__=='__main__':
    if len(sys.argv)==1:out=dict(finite=finite(),laver=balance(),bsd=bsd(),hodge=hodge())
    elif sys.argv[1:] in (['--mixed'],['--list9'],['--pairs6']):
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if len(y)!=78:raise ValueError('78 readings required')
        if sys.argv[1]=='--pairs6':out=pairs6(y)
        elif sys.argv[1]=='--list9':out=list9(y)
        else:
            out=report(decoded(y),y);out['within_six']=len(out['errors'])<=6
    else:raise SystemExit(__doc__)
    print(json.dumps(out,indent=2))
