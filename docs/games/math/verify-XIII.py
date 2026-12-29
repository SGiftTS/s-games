"""S42 XIII, Python 3.9+, no -O. Use --pairs or --list9 on a JSON array of 66 integer,
decimal or quoted rational readings in lexicographic order by numeric pairs."""
from fractions import Fraction as Q
from itertools import combinations,product
from collections import Counter
from math import gcd,comb
import sys,json
if not __debug__:raise SystemExit('Remove -O')
V=tuple(range(12))
P=list(combinations(V,2))
index={e:k for k,e in enumerate(P)}
def edge(i,j):return index[min(i,j),max(i,j)]
def enc(x):return [x[i]+x[j] for i,j in P]
def plan(i):
    R=[j for j in V if j!=i]
    return [(edge(i,j),edge(j,k),edge(j,l),edge(k,l)) for r,j in enumerate(R)
            for k,l in [(R[(r+1)%11],R[(r+3)%11])]]
plans=[plan(i) for i in V]
def decoder(y):
    return tuple(sorted(2*y[a]-y[b]-y[c]+y[d] for a,b,c,d in row)[5] for row in plans)
def list9(y):
    # Work with twice the coordinates and twice the observations.
    candidates={}
    def check(x):
        x=tuple(x[k] for k in V)
        diff=[i+1 for i,(v,w) in enumerate(zip(enc(x),y)) if v!=2*w]
        if len(diff)<=9:candidates[x]=diff
    for r in (0,1,2):
        for bad in combinations(V,r):
            good=[i for i in V if i not in bad]
            def t(i,j):return y[edge(i,j)]
            def med(i):
                a=sorted(t(i,j)+t(i,k)-t(j,k) for j,k in combinations(good,2) if i not in (j,k))
                return a[len(a)//2]
            if r<=1:pool=[{i:med(i) for i in good}]
            else:
                pool=[]
                for i in good:
                    c=med(i)
                    x={j:c if i==j else 2*t(i,j)-c for j in good}
                    if sum(x[a]+x[b]!=2*t(a,b) for a,b in combinations(good,2))<=4:
                        pool.append(x);break
            for x in pool:
                for vals in product(*[{2*t(i,j)-x[j] for j in good} for i in bad]):
                    x.update(zip(bad,vals));check(x)
    return [dict(x=[str(Q(t)/2) for t in x],errors=b) for x,b in sorted(candidates.items(),key=lambda u:len(u[1]))]
def pairs():
    for i,row in enumerate(plans):
        assert len({k for w in row for k in w})==44
        for a,b,c,d in row:
            assert all(2*(v in P[a])-(v in P[b])-(v in P[c])+(v in P[d])==2*(v==i) for v in V)
    hist=Counter()
    owner=[0]*66
    for i,row in enumerate(plans[0]):
        for k in row:owner[k]=1<<i
    bit=[bin(i).count('1') for i in range(2048)]
    for k in range(6):
        for J in combinations(range(66),k):
            mask=0
            for j in J:mask|=owner[j]
            hist[bit[mask]]+=1
    assert sum(hist.values())==9705620 and max(hist)==5
    h=[5,-3]+[1]*10
    y=[0]+[3]*5+[-3]*5+[0]*55
    assert decoder(y)[0]==0
    assert [sum(abs(s*v-2*b)>2 for v,b in zip(enc(h),y)) for s in [1,-1]]==[5,5]
    x=[Q(i*i-19,11) for i in V];base=enc(x)
    for S in [(),range(5),range(9),[edge(i,(i+1)%12) for i in range(9)],
              [edge(i,j) for i in range(3) for j in range(3,6)],[edge(i,i+1) for i in range(0,12,2)]]:
        z=base.copy()
        for j in S:z[j]+=Q((-1)**j*(j+1),13)
        if len(S)<=5:assert decoder(z)==tuple(2*t for t in x)
        assert any(u['x']==list(map(str,x)) for u in list9(z))
    lists=[list9([i//k for i in range(11)]+[0]*55) for k in (6,4,3,2)]
    assert [len(L) for L in lists]==[2,3,4,5]
    return dict(rows=132,histogram=dict(sorted(hist.items())),radii=[sum(comb(66,j) for j in range(k+1)) for k in range(6)],
                sharp=[sum(len(v["errors"])<=11-k for v in list9([j//k for j in range(11)]+[0]*55)) for k in (6,5,4,3,2)])
def mu(n):
    sign=1;i=2
    while i*i<=n:
        if n%i==0:
            n//=i;sign*=-1
            if n%i==0:return 0
        i+=1
    return sign if n==1 else -sign
def c(n):
    v=(n&-n).bit_length()-1
    return (0,-1,2,-1)[(v//4)%4]*mu(n>>(4*(v//4)))
def unit(a,b):
    return mu(a)*mu(b) if gcd(a,b)==gcd(a*b,6)==1 else 0
def hp(a,b):
    def val(p,x):
        k=0
        while x%p==0:k+=1;x//=p
        return k,x
    i,a=val(2,a);j,b=val(2,b)
    z=c(2**i)*mu(2**j)
    i,a=val(3,a);j,b=val(3,b)
    z*=mu(3**i)*mu(3**j)
    k=5
    while a>1 or b>1:
        i,a=val(k,a);j,b=val(k,b)
        if i!=0 or j!=0:
            if i*j==0:return 0
            z*=comb(i+j-2,i-1)
        k+=2
    return z
def arithmetic():
    N=256;U=range(1,N+1)
    div=[[] for i in range(N+1)]
    for d in U:
        for k in range(d,N+1,d):div[k].append(d)
    H={(a,b):hp(a,b) for a,b in product(U,repeat=2) if a%16==0}
    F={(a,b):unit(a,b) for a,b in product(U,repeat=2)}
    for a,b in product(U,repeat=2):
        assert sum(H.get((i,j),0)*F[a//i,b//j] for i in div[a] for j in div[b])==c(a)*mu(b)
    assert [hp(16*5**i,5**j) for i,j in [(1,1),(2,3),(3,3)]]==[-1,-3,-6]
    vals={}
    for a,b in product(range(1,512,2),repeat=2):
        x=mu(a)*mu(b)
        if x:
            assert vals.setdefault(a*b,x)==x
    return dict(table=N*N,fixed_product=len(vals),nonzero_H=sum(v!=0 for v in H.values()))
def bsd():
    for d,m in [(2,32),(19,16),(38,16)]:
        squares={i*i%m for i in range(m)}
        assert all((d*u**4+(1444//d)*v**4)%m not in squares for u,v in product(range(m),repeat=2) if u%2 or v%2)
    r=Q(944,1000);l=Q(58,1000)
    assert (Q(314,100)/38)**2>2*l*l and (Q(22,7)/38)**2<2*Q(59,1000)**2 and r*(1+l+l*l/2)>1
    a=Counter()
    for j,k in product(range(5),range(-4,5)):
        n=(2*j+1)**2+4*k*k
        if n<81 and n%19:a[n]+=(1-2*((j+k)%2))*(2*j+1)*(1 if pow(n,9,19)==1 else -1)
    err=sum(-v*r**n/n for n,v in a.items() if v<0)+2*r**81/(1-r**4)
    assert err<Q(87,100)
    return dict(coefficients=sorted((n,v) for n,v in a.items() if v),bound=str(err))

def hodge(n,b):
    K=[i for i in range(1,n//2+1) if gcd(i,n)==1]
    # Exact rank by fraction-free row operations and primitive row normalization.
    S=[[1 if (i*j%n+i*j*b%n)<n else -1 for i in K] for j in K]
    r=0
    for i in range(len(K)):
        j=next((j for j in range(r,len(K)) if S[j][i]),None)
        if j is None:continue
        S[j],S[r]=S[r],S[j]
        for j in range(r+1,len(K)):
            a,b=S[j][i],S[r][i]
            if a:
                v=[b*x-a*y for x,y in zip(S[j],S[r])]
                d=gcd(*v) or 1;S[j]=[x//d for x in v]
        r+=1
    return r
def matching():
    # Matchings on one punctured torus, in the same boundary numbering on both sides.
    mates=[(1,0,3,2),(3,2,1,0),(2,3,0,1)]
    out=[]
    for l,r in combinations(range(3),2):
        a,b=mates[l],mates[r]
        w=[0,a[0],b[a[0]],a[b[a[0]]]]
        assert len(set(w))==4 and b[w[-1]]==0
        def exponent(k,x):
            if k==2:return None
            pairs=[(0,1),(2,3)] if k==0 else [(1,2),(3,0)]
            return sum(1 if (x[j],x[j+1]) in (pairs[0],pairs[1][::-1]) else -1 for j in (0,2))
        u,v=exponent(l,w),exponent(r,w[1:]+w[:1])
        assert (u,v)==(0,0) or (abs(u)==2 and v is None)
        out.append([l,r,w,u,v])
    return out
def binary():
    F=[p for p in P if 11 in p or p[1]-p[0] not in (1,10)]+[(i,(i+1)%11,(i+2)%11) for i in range(11)]
    assert len(set(F))==66
    weights=Counter(sum(sum(x[i] for i in p)%2 for p in F) for x in product(range(2),repeat=12))
    assert weights[0]==1 and min(t for t in weights if t)==11
    return dict(sorted(weights.items()))
def main():
    return dict(pairs=pairs(),laver=arithmetic(),E19=bsd(),matchings=matching(),binary=binary(),
                ranks=[[n,b,hodge(n,b)] for n,b in [(187,1),(187,2),(253,1),(143,1)]])
if __name__=='__main__':
    if len(sys.argv)==1:out=main()
    elif sys.argv[1:] in (['--pairs'],['--list9']):
        y=list(map(Q,json.load(sys.stdin,parse_float=Q)))
        if len(y)!=66:raise ValueError('66 values required')
        if sys.argv[1]=='--list9':out=list9(y)
        else:
            u=decoder(y)
            errors=[i+1 for i,(a,b) in enumerate(zip(enc(u),y)) if a!=2*b]
            out=dict(x=[str(Q(t)/2) for t in u],errors=errors,exact_within_five=len(errors)<=5)
    else:raise SystemExit(__doc__)
    print(json.dumps(out,indent=2))
