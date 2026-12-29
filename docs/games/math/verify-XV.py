"""S42 XV, Python 3.9+ without -O. --pairs or --list12 reads a JSON list of 91 rational numbers."""
import sys,json
from math import gcd,comb
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations,product
if not __debug__:raise SystemExit('Remove -O')
V=tuple(range(14));P=list(combinations(V,2))
index={e:i for i,e in enumerate(P)}
def edge(i,j):return index[min(i,j),max(i,j)]
def enc(x):return [x[i]+x[j] for i,j in P]
def plan(i):
    R=[j for j in V if j!=i]
    return [(edge(i,j),edge(j,k),edge(j,l),edge(k,l)) for r,j in enumerate(R)
            for k,l in [(R[(r+1)%13],R[(r+3)%13])]]
plans=[plan(i) for i in V]
def decoded(y):
    return [sorted(2*y[a]-y[b]-y[c]+y[d] for a,b,c,d in row)[6] for row in plans]
def report(x,y):
    return dict(x=[str(Q(s)/2) for s in x],errors=[q+1 for q,(a,b) in enumerate(zip(enc(x),y)) if a!=2*b])
def list12(y):
    out={}
    def t(i,j):return y[edge(i,j)]
    Y=[2*a for a in y]
    for i in V:
        s=sorted(t(i,j)+t(i,k)-t(j,k) for j,k in P if i not in (j,k))[38]
        x=[s if k==i else 2*t(i,k)-s for k in V]
        mismatch=[q for q,(a,b) in enumerate(zip(enc(x),Y)) if a!=b]
        for j in V:
            if i==j:continue
            left=12-sum(j not in P[q] for q in mismatch)
            if left<0:continue
            for v,n in Counter(2*t(j,k)-x[k] for k in V if k!=j).items():
                if 13-n>left:continue
                w=x[:];w[j]=v
                out[tuple(w)]=report(w,y)
    return sorted(out.values(),key=lambda d:len(d['errors']))
def finite():
    for i,R in enumerate(plans):
        assert len(set(q for row in R for q in row))==52
        for a,b,c,d in R:
            for v in V:assert 2*(v in P[a])-(v in P[b])-(v in P[c])+(v in P[d])==2*(i==v)
    h=[5,-3]+[1]*12;y=[0]+[3]*6+[-3]*6+[0]*78
    for s in [1,-1]:assert sum(abs(s*z-2*w)>2 for z,w in zip(enc(h),y))==6
    assert decoded(y)[0]==0
    counts=[]
    for r in range(6,13):
        k=13-r
        v=[min(j//k,13//k-1) for j in range(13)]+[0]*78
        L=list12(v)
        counts.append(sum(len(u['errors'])<=r for u in L))
    assert counts==[1,2,2,3,4,6,13]
    L=list12([0]+[1]*12+[0]*78)
    assert any(w['x']==['1','-1']+['0']*12 for w in L) and any(w['x']==['0']*14 for w in L)
    x=[Q(i*i-23,7) for i in V];y=enc(x)
    for D in [[],range(6),range(12),[edge(i,i+1) for i in range(12)],[edge(i,j) for i in range(3) for j in range(3,7)]]:
        z=y[:]
        for q in D:z[q]+=Q((-1)**q*(q+3),19)
        if len(D)<=6:assert decoded(z)==[2*t for t in x]
        assert any(w['x']==list(map(str,x)) for w in list12(z))
    return dict(estimates=182,basis=2548,covered=sum(comb(91,j) for j in range(7)),max_list=counts,
                distance_bounds=[91-comb(14-k,2)-k*k//4 for k in range(1,15)])
def bsd():
    p=59
    residues=[]
    for d,m in [(2,32),(p,16),(2*p,16)]:
        R={(d*u**4+4*p*p//d*v**4)%m for u,v in product(range(m),repeat=2) if u%2 or v%2}
        assert not R&{i*i%m for i in range(m)}
        residues.append([d,m,sorted(R)])
    lo,hi=Q(981,1000),Q(9816,10000)
    assert (Q(314,100)/118)**2>2*Q(188,10000)**2 and (Q(22,7)/118)**2<2*Q(19,1000)**2
    assert hi*(1+Q(188,10000))>1 and pow(-32,29,59)==1
    a=Counter()
    for j,k in product(range(10),range(-9,10)):
        n=(2*j+1)**2+4*k*k
        if n<401 and n%p:a[n]+=(2*j+1)*(-1 if (j+k)%2 else 1)*(1 if pow(n,29,p)==1 else -1)
    bound=sum(c*(lo if c>0 else hi)**n/n for n,c in a.items())-2*hi**401/(1-hi**4)
    assert bound>Q(1,10)
    return dict(residues=residues,level=32*p*p,coefficients=sorted((n,v) for n,v in a.items() if v),lower=str(bound))
def laver():
    def a(i):return (0,-1,2,-1)[i%4]
    def b(i):return min(2**i,4) if i<2 else (3 if i==2 else 4)
    for k in range(100):
        assert sum(-a(j+1)*b(k-j) for j in range(k+1))==int(k==0)
    assert Q(19,17)**320>4*10**14
    assert 3*(4*10**14)**16*4**320<10**440
    assert Q(5,4)**2/(1-Q(1,4)**4)==Q(80,51)
    assert Q(5,4)*Q(17,16)/Q(3,4)==Q(85,48)
    return dict(direct=[-a(i+1) for i in range(16)],inverse=[b(i) for i in range(16)],checked=100)
def hodge():
    assert pow(13,1,7)==6 and pow(7,6,13)==12 and pow(5,3,91)*pow(-6,9,91)%91==90
    K=[j for j in range(1,46) if gcd(j,91)==1]
    def rank(b):
        S=[[1 if i*j%91+i*j*b%91<91 else -1 for j in K] for i in K]
        r=0
        for i in range(len(K)):
            v=next((j for j in range(r,len(K)) if S[j][i]),None)
            if v is None:continue
            S[v],S[r]=S[r],S[v]
            for j in range(r+1,len(K)):
                t=[x*S[r][i]-y*S[j][i] for x,y in zip(S[j],S[r])]
                h=gcd(*t) or 1;S[j]=[u//h for u in t]
            r+=1
        return r
    ranks=[rank(b) for b in (2,5,9)]
    assert ranks==[34,36,12]
    return dict(types=[2,5,9],ranks=ranks)
def matchings(V):
    if not V:yield ();return
    for b in V[1:]:
        for rest in matchings(tuple(t for t in V[1:] if t!=b)):yield ((V[0],b),)+rest
def topology():
    def typ(M):
        a,b,c=M
        def cross(x,y):return (x[0]<y[0]<x[1])!=(x[0]<y[1]<x[1])
        return sum(cross(x,y) for x,y in combinations(M,2))
    def single(A,B):
        Q={i:j for x,y in A for i,j in [(x,y),(y,x)]}
        R={i:j for x,y in B for i,j in [(x,y),(y,x)]}
        v=[0]
        for j in range(6):v.append((Q if j%2==0 else R)[v[-1]])
        return len(set(v))==6
    L=list(matchings(tuple(range(6))))
    X=[M for M in L if typ(M) in [2,3]]
    hits=[(M,N) for M,N in product(X,repeat=2) if single(M,N)]
    assert len(hits)==6 and all(typ(M)==typ(N)==2 for M,N in hits)
    return dict(all_matchings=len(L),crossings=sorted(Counter(map(typ,L)).items()),connected=hits)
def binary():
    H=Counter(sum((x[i]+x[j])%2 for i,j in P) for x in product((0,1),repeat=14))
    assert H[0]==2 and min(k for k in H if k)==13
    return dict(sorted(H.items()))
if __name__=='__main__':
    if len(sys.argv)==1:out=dict(pairs=finite(),laver=laver(),bsd=bsd(),hodge=hodge(),topology=topology(),binary=binary())
    elif sys.argv[1:] in (['--pairs'],['--list12']):
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if len(y)!=91:raise ValueError('91 readings required')
        if sys.argv[1]=='--list12':out=list12(y)
        else:
            out=report(decoded(y),y);out['within_six']=len(out['errors'])<=6
    else:raise SystemExit(__doc__)
    print(json.dumps(out,indent=2))
