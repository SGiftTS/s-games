"""S42 XIX, Python 3.9+ without -O. --pairs or --list16 reads a JSON list of 153 rational numbers."""
import sys,json
from math import gcd,comb,prod,isqrt,factorial,log,pi,exp,sqrt,fsum
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations,product
if not __debug__:raise SystemExit('Remove -O')
V=tuple(range(18));P=list(combinations(V,2))
index={e:i for i,e in enumerate(P)}
def edge(i,j):return index[min(i,j),max(i,j)]
def enc(x):return [x[i]+x[j] for i,j in P]
def plan(i):
    R=[j for j in V if j!=i]
    return [(edge(i,j),edge(j,k),edge(j,l),edge(k,l)) for r,j in enumerate(R)
            for k,l in [(R[(r+1)%17],R[(r+3)%17])]]
plans=[plan(i) for i in V]
def decoded(y):
    return [sorted(2*y[a]-y[b]-y[c]+y[d] for a,b,c,d in row)[8] for row in plans]
def report(x,y):
    return dict(x=[str(Q(s)/2) for s in x],errors=[q+1 for q,(a,b) in enumerate(zip(enc(x),y)) if a!=2*b])
def list16(y):
    out={}
    def t(i,j):return y[edge(i,j)]
    Y=[2*a for a in y]
    for i in V:
        s=sorted(t(i,j)+t(i,k)-t(j,k) for j,k in P if i not in (j,k))[67]
        x=[s if k==i else 2*t(i,k)-s for k in V]
        mismatch=[q for q,(a,b) in enumerate(zip(enc(x),Y)) if a!=b]
        for j in V:
            if i==j:continue
            left=16-sum(j not in P[q] for q in mismatch)
            if left<0:continue
            for v,n in Counter(2*t(j,k)-x[k] for k in V if k!=j).items():
                if 17-n>left:continue
                w=x[:];w[j]=v
                out[tuple(w)]=report(w,y)
    return sorted(out.values(),key=lambda d:len(d['errors']))
def finite():
    for i,R in enumerate(plans):
        assert len(set(q for row in R for q in row))==68
        for a,b,c,d in R:
            for v in V:assert 2*(v in P[a])-(v in P[b])-(v in P[c])+(v in P[d])==2*(i==v)
    h=[5,-3]+[1]*16;y=[0]+[3]*8+[-3]*8+[0]*136
    for s in [1,-1]:assert sum(abs(s*z-2*w)>2 for z,w in zip(enc(h),y))==8
    assert decoded(y)[0]==0
    counts=[]
    for r in range(8,17):
        k=17-r
        v=[min(j//k,17//k-1) for j in range(17)]+[0]*136
        L=list16(v)
        counts.append(sum(len(u['errors'])<=r for u in L))
    assert counts==[1,2,2,2,3,4,5,8,17]
    L=list16([0]+[1]*16+[0]*136)
    assert any(w['x']==['1','-1']+['0']*16 for w in L) and any(w['x']==['0']*18 for w in L)
    x=[Q(i*i-23,7) for i in V];y=enc(x)
    for D in [[],range(8),range(16),[edge(i,i+1) for i in range(16)],[edge(i,j) for i in range(3) for j in range(3,7)]]:
        z=y[:]
        for q in D:z[q]+=Q((-1)**q*(q+3),19)
        if len(D)<=8:assert decoded(z)==[2*t for t in x]
        assert any(w['x']==list(map(str,x)) for w in list16(z))
    return dict(estimates=306,basis=5508,covered=sum(comb(153,j) for j in range(9)),max_list=counts,
                distance_bounds=[153-comb(18-k,2)-k*k//4 for k in range(1,19)])
def bsd():
    p=131;out=[]
    for d,m in [(2,32),(p,16),(2*p,16)]:
        r={(d*i**4+4*p*p//d*j**4)%m for i,j in product(range(m),repeat=2) if i%2 or j%2}
        assert not r&{i*i%m for i in range(m)}
        out.append([d,m,sorted(r)])
    l,h=Q(99154,100000),Q(99157,100000)
    t,T=Q(8478,10**6),Q(8480,10**6)
    assert (Q(31415,10000)/262)**2>2*t*t and (Q(31416,10000)/262)**2<2*T*T
    assert l<1-T+T**2/2-T**3/6 and h>1-t+t**2/2 and pow(-32,65,p)==1
    a=Counter()
    for j,k in product(range(16),range(-15,16)):
        n=(2*j+1)**2+4*k*k
        if n<1001 and n%p:a[n]+=(2*j+1)*(-1 if (j+k)%2 else 1)*(1 if pow(n,65,p)==1 else -1)
    b=sum(v*(l if v>0 else h)**n/n for n,v in a.items())-2*h**1001/(1-h**4)
    assert b>Q(1015,1000)
    return dict(residues=out,level=32*p*p,lower_floor_12=str(Q((b*10**12).__floor__(),10**12)),coefficients=sorted(a.items()))
def laver():
    from math import factorial
    a=Q(6,10**26); U=45*10**23-320; B=U*U-200**2
    sigma=1/(8*a*800);M=10**67;h=Q(B,4*M)
    assert sigma>2*10**21 and B>2*10**49 and sigma*h/2>500
    assert sum(Q(500**k,factorial(k)) for k in range(100))>10**70
    assert (1/(2*a)+Q(1,2))<=sigma*(U+200)/8
    assert sigma*B/8>100 and 2**100>10**25
    # A finite signed measure with positive entries and a negative minor.
    # K(s) = 1 - 1/2 exp(-s), tested at two exponents with exp(-s_i)=1/2 and 1/4.
    vals=[Q(1,2),Q(1,4)]
    H=[[1-x*y/2 for y in vals] for x in vals]
    det=H[0][0]*H[1][1]-H[1][0]**2
    assert all(x>0 for row in H for x in row) and det==-Q(1,32)
    # Test coefficient recurrence for a geometric sum in exact rational arithmetic.
    roots=[Q(1,5),Q(1,7),Q(1,9),Q(1,12)]
    poly=[1]
    for q in roots:
        poly=[0]+poly
        for i in range(len(poly)-1):poly[i]-=q*poly[i+1]
    w=[sum((-1)**i*(i+1)*q**j for i,q in enumerate(roots)) for j in range(40)]
    assert all(sum(c*w[j+k] for k,c in enumerate(poly))==0 for j in range(36))
    return dict(U=U,B=B,sigma=str(sigma),sizes_through=M,toy_det=str(det))
def hodge():
    n=265
    units=[t for t in range(n) if gcd(t,n)==1]
    def f(n,t):return 1 if 2*(t%n)<n else -1
    chosen=[t for t in units if t%5==1]
    assert len(chosen)==52
    for u in units:
        assert sum(f(n,t*u) for t in chosen)+f(5,-u)+f(5,2*u)==0
    assert all(any(f(n,t*u)!=f(n,t) for u in units if u%5==1) for t in units)
    assert pow(5,26,53)==52 and pow(53,2,5)==4
    return dict(units=len(units),chosen=chosen)
def topology():
    from itertools import product
    bad=good=0
    for coeff in product(range(-3,4),repeat=3):
        if sum(coeff)!=1 or 0 in coeff:continue
        if coeff[0]!=coeff[2]:bad+=1
        else:good+=1
    assert good and bad
    return dict(symmetric=good,excluded=bad)
def binary():
    from itertools import product
    # Difference of option costs, one per distinct noncomplementary class.
    H=Counter()
    for i,j in P:
        rest=[v for v in V if v not in (i,j)]
        used={edge(i,j)}
        for k,l in zip(rest,rest[1:]+rest[:1]):
            row=[edge(i,k),edge(k,l),edge(l,j)]
            assert not used.intersection(row)
            used.update(row)
            for v in V: assert sum(a*(v in P[q]) for a,q in zip([1,-1,1],row))==(v in (i,j))
        assert len(used)==49
    for bits in product((0,1),repeat=18):
        h=sum(bits)
        H[h*(18-h)]+=1
    assert H[0]==2 and min(x for x in H if x)==17
    return dict(sorted(H.items()))
if __name__=='__main__':
    if len(sys.argv)==1:out=dict(pairs=finite(),laver=laver(),bsd=bsd(),hodge=hodge(),word_checks=topology(),binary=binary())
    elif sys.argv[1:] in (['--pairs'],['--list16']):
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if len(y)!=153:raise ValueError('153 readings required')
        if sys.argv[1]=='--list16':out=list16(y)
        else:
            out=report(decoded(y),y);out['within_eight']=len(out['errors'])<=8
    else:raise SystemExit(__doc__)
    print(json.dumps(out,indent=2))
