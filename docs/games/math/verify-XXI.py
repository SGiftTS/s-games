"""S42 XXI. python3 -B verify-XXI.py [--pairs|--list18] with 190 rational readings."""
from fractions import Fraction as Q
from math import gcd,comb,isqrt
from itertools import combinations,product
from collections import Counter
import json,sys
if not __debug__:raise SystemExit("Remove -O")
V=range(20);P=list(combinations(V,2));idx={e:q for q,e in enumerate(P)}
def edge(i,j):return idx[min(i,j),max(i,j)]
def enc(x):return [x[i]+x[j] for i,j in P]
def plan(i):
    R=[k for k in V if k!=i]
    return [(edge(i,j),edge(j,k),edge(j,l),edge(k,l)) for r,j in enumerate(R)
        for k,l in [(R[(r+1)%19],R[(r+3)%19])]]
plans=[plan(i) for i in V]
def twice(y):return [sorted(2*y[a]-y[b]-y[c]+y[d] for a,b,c,d in rows)[9] for rows in plans]
def report(x,y):return dict(x=[str(Q(s)/2) for s in x],errors=[i+1 for i,(a,b) in enumerate(zip(enc(x),y)) if a!=2*b])
def list18(y):
    out={}
    def e(i,j):return y[edge(i,j)]
    for i in V:
        a=sorted(e(i,k)+e(i,j)-e(j,k) for j,k in P if i not in (j,k))[85]
        z=[a if j==i else 2*e(i,j)-a for j in V]
        bad=[p for p,b,c in zip(P,enc(z),y) if b!=2*c]
        for j in V:
            if j==i:continue
            rest=18-sum(j not in p for p in bad)
            if rest<0:continue
            for t,m in Counter(2*e(j,k)-z[k] for k in V if k!=j).items():
                if 19-m<=rest:
                    w=z[:];w[j]=t
                    out[tuple(w)]=report(w,y)
    return sorted(out.values(),key=lambda v:len(v['errors']))
def finite():
    for i,rows in enumerate(plans):
        assert len({e for row in rows for e in row})==76
        for a,b,c,d in rows:
            for k in V:assert 2*(k in P[a])-(k in P[b])-(k in P[c])+(k in P[d])==2*(k==i)
    x=[5,-3]+[1]*18;y=[0]+[3]*9+[-3]*9+[0]*171
    for sign in [-1,1]:assert sum(abs(sign*t-2*u)>2 for t,u in zip(enc(x),y))==9
    assert twice(y)[0]==0
    sizes=[]
    for r in range(9,19):
        m=19-r
        z=[min(i//m,19//m-1) for i in range(19)]+[0]*171
        sizes.append(sum(len(a['errors'])<=r for a in list18(z)))
    assert sizes==[1,2,2,2,3,3,4,6,9,19]
    L=list18([0]+[1]*18+[0]*171)
    assert any(a['x']==['0']*20 for a in L) and any(a['x']==['1','-1']+['0']*18 for a in L)
    return dict(formulae=380,tests=7600,masks=sum(comb(190,k) for k in range(10)),sizes=sizes)
def bsd():
    p=163;res=[]
    for d,m in [(2,32),(p,16),(2*p,16)]:
        r={(d*i**4+4*p*p//d*j**4)%m for i,j in product(range(m),repeat=2) if i%2 or j%2}
        assert not r&{i*i%m for i in range(m)}
        res.append([d,m,sorted(r)])
    l,h=Q(99319,100000),Q(99323,100000)
    t,T=Q(6813,10**6),Q(6816,10**6)
    assert (Q(31415,10000)/326)**2>2*t*t and (Q(31416,10000)/326)**2<2*T*T
    assert l<1-T+T**2/2-T**3/6 and h>1-t+t**2/2 and pow(-32,81,p)==1
    a=Counter()
    for j,k in product(range(17),range(-17,18)):
        n=(2*j+1)**2+4*k*k
        if n<1201 and n%p:a[n]+=(2*j+1)*(-1 if (j+k)%2 else 1)*(1 if pow(n,81,p)==1 else -1)
    b=sum(v*(l if v>0 else h)**n/n for n,v in a.items())-2*h**1201/(1-h**4)
    assert b>Q(4,5)
    return dict(level=32*p*p,residues=res,lower_floor_12=str(Q((b*10**12).__floor__(),10**12)),coefficients=sorted(a.items()))
def laver():
    # Algebraic checks of the proof's exponents and Fourier coefficient identity
    d=Q(1,100); p=Q(1,5); q=Q(7,10)
    assert 2*d<p and q+p<1 and q>Q(1,2)+3*d/2
    for n in range(2,24):
        C=Counter(i-j for i,j in product(range(n+1),repeat=2))
        assert all(C[k]==n+1-abs(k) for k in range(-n,n+1))
    return dict(v_exponent=str(d),power=str(p),degree=str(q))
def ns():
    for d in range(6):
        for bits in product([1,2],repeat=d+1):
            t=[u*8**i+1 for i,u in enumerate(bits)]
            L=[]
            for x in t:
                a=Q(1)
                for y in t:
                    if x!=y:a*=Q(y,y-x)
                L.append(a)
            assert all(sum(l*x**k for l,x in zip(L,t))==(k==0) for k in range(d+1))
            assert sum(abs(l)*x for l,x in zip(L,t))<200
    return 126
def hodge():
    out=[]
    for q in range(5,400):
        if q%24!=5 or q%5 not in (2,3) or any(q%i==0 for i in range(2,isqrt(q)+1)):continue
        assert pow(5,(q-1)//2,q)==q-1 and pow(q,2,5)==4
        n=5*q;units=[t for t in range(n) if gcd(t,n)==1]
        def f(m,t):return 1 if 2*(t%m)<m else -1
        for j in (1,2):
            for r in (1,2,3,4):
                assert sum(f(n,t) for t in units if t%5==j*r%5)==f(5,j*r)-f(5,j*r*pow(q,-1,5))
        out.append([q,(q+1)//2])
    return out
def topology():
    counts=[]
    for m in (2,3,4,5):
        n=ok=0
        for v in product(range(1,4),repeat=2*m):
            r=v[::2];j=v[1::2];p=sum(r);q=sum(j)
            if gcd(p,q)!=1:continue
            A=[];B=[];t=0
            for a,b in zip(r,j):
                A.append(t);t+=q*a;B.append(t);t-=p*b
            assert len(set(A+B))==2*m and t==0
            c=min(A+B)+max(A+B)
            sym={c-a for a in A}==set(B)
            rev=any(all(r[i]==r[(l-i)%m] and j[i]==j[(l-i-1)%m] for i in range(m)) for l in range(m))
            assert sym==rev
            n+=1;ok+=sym
        counts.append([m,n,ok])
    return counts
def group():
    for i,j in P:
        R=[k for k in V if k not in (i,j)]
        used={edge(i,j)}
        for k,l in zip(R,R[1:]+R[:1]):
            row=[edge(i,k),edge(k,l),edge(l,j)]
            assert not used.intersection(row)
            used.update(row)
            for v in V:assert sum(a*(v in P[q]) for a,q in zip([1,-1,1],row))==(v in (i,j))
        assert len(used)==55
    return dict(tests=190*18*20,weights={k*(20-k):sum(comb(20,i) for i in V if i*(20-i)==k*(20-k))+(k==0) for k in range(11)})
if __name__=='__main__':
    if len(sys.argv)==1:answer=dict(pairs=finite(),laver=laver(),navier=ns(),hodge=hodge(),bsd=bsd(),topology=topology(),group=group())
    elif sys.argv[1:] in (['--pairs'],['--list18']):
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if len(y)!=190:raise ValueError('190 readings required')
        if sys.argv[1]=='--list18':answer=list18(y)
        else:
            answer=report(twice(y),y);answer['within_nine']=len(answer['errors'])<=9
    else:raise SystemExit(__doc__)
    print(json.dumps(answer,indent=2))
