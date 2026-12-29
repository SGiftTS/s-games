"""S42 X. Python 3.9+ without -O. Default: reproduce checks-X.json.
--decode mixed|pairs reads a JSON list of 36 integers or quoted rationals.
Pairs lexicographically (skip cyclic neighbours in mixed), then cyclic triples."""
from fractions import Fraction as Q
from itertools import combinations,product,permutations
from math import gcd,isqrt,comb
from collections import Counter
import json,sys
if not __debug__:raise SystemExit("Run without -O")
V=range(9)
pairs=list(combinations(V,2))
P=[(a,b) for a,b in pairs if b-a not in (1,8)]
tri=[(i,(i+1)%9,(i+2)%9) for i in V]
mixed=P+tri
def readings(x,E):return [sum(x[i] for i in e) for e in E]
def decode(data,E=mixed):
    if len(data)!=36:raise ValueError('Expected 36 values')
    y=list(map(Q,data))
    r=dict(zip(E,y))
    out={}
    for i in V:
        a={j:r[tuple(sorted((i,j)))] for j in V if tuple(sorted((i,j))) in r}
        med=sorted((a[j]+a[k]-r[j,k])/2 for j,k in combinations(a,2) if (j,k) in r)
        c=med[len(med)//2]
        x={j:v-c for j,v in a.items()}
        x[i]=c
        missing=[j for j in V if j not in x]
        opts=[{r[e]-x[k] for k in a for e in [tuple(sorted((j,k)))] if e in r} for j in missing]
        for z in product(*opts):
            x.update(zip(missing,z))
            t=tuple(x[k] for k in V)
            bad=[j+1 for j,(u,v) in enumerate(zip(readings(t,E),y)) if u!=v]
            if len(bad)<=4:out[t]=bad
    return [dict(x=list(map(str,x)),errors=out[x]) for x in sorted(out)]
def masks(E):
    centers=[]
    for i in V:
        star={j for j,e in enumerate(E) if len(e)==2 and i in e}
        A=set().union(*(set(E[j]) for j in star))-{i}
        B=set(V)-A-{i}
        inside={j for j,e in enumerate(E) if len(e)==2 and set(e)<=A}
        assert len(inside)==(10 if B else 28)
        assert all(sum(len(e)==2 and v in e and bool(A.intersection(e)) for e in E)==5 for v in B)
        centers.append(star)
    result=Counter()
    for t in range(5):
        for S in combinations(range(36),t):
            c=sum(s.isdisjoint(S) for s in centers)
            assert c>0
            result[c]+=1
    return dict(sorted(result.items()))
def four():
    a=[int(i==0 and j<=4) for i,j in pairs]
    assert len(decode(a,pairs))==2
    x=[Q(i*i-8,7) for i in V]
    for E in [pairs,mixed]:
        for S in [(0,1,2,3),(20,24,29,34),(2,5,8,12),(32,33,34,35)]:
            y=readings(x,E)
            for j in S:y[j]+=Q(j+1,11)
            assert decode(y,E)==[dict(x=list(map(str,x)),errors=[i+1 for i in S])]
    h=[-3,1,1,-1,0,0,0,0,0]
    assert sum(abs(v)>1 for v in readings(h,mixed))==8
    return dict(tie=decode(a,pairs),pairs=masks(pairs),mixed=masks(mixed),noise=noise())

from itertools import combinations
V=range(9)
P=[(i,j) for i,j in combinations(V,2) if j-i not in (1,8)]
def walk(minimum):
    # Retain exactly 19 pairs. Test the distinguished vertex 0 up to rotation.
    E=[e for e in P if 0 not in e]
    counts=[0]*7
    for r in range(1,7):
        for A in combinations(range(2,8),r):
            # If a triangle already survives through 0, its bound is 3/2.
            F=[e for e in E if not all(v in A for v in e)]
            if len(F)<minimum-r:continue
            for L in combinations(F,minimum-r):
                B={j for i,j in L if i in A}|{i for i,j in L if j in A}
                assert (minimum==19 and ((1,8) in L or any(tuple(sorted(((i-1)%9,(i+1)%9))) in L for i in A))) or any(i in B and j in B for i,j in L),(A,L)
                counts[r]+=1
    return counts
def noise():return [walk(19),walk(20)]
from functools import lru_cache

@lru_cache(None)
def cores(edges):
    def orders(v):
        e=[i for i,t in enumerate(edges) if v in t]
        return [(e[0],)+s for s in permutations(e[1:])]
    out=[]
    for rot in product(*map(orders,range(4))):
        step={}
        for v,seq in enumerate(rot):
            for i,j in zip(seq,seq[1:]+seq[:1]):
                step[sum(edges[i])-v,i]=(v,j)
        seen=set()
        faces=0
        for start in step:
            if start not in seen:
                faces+=1
                while start not in seen:
                    seen.add(start)
                    start=step[start]
        if 4-len(edges)+faces==2:out.append(rot)
    return out

def graphs(p,q):
    for c in range(q//2+1):
        for d in range(c,q//2+1):
            if c+d==0:continue
            a,b=p-c-d,q-c-d
            for k in range((a//2 if b==0 else 0)+1):
                base=[(0,1),(0,1),(2,3),(0,2),(1,3),(0,3),(1,2)]
                edges,weights=zip(*[(e,t) for e,t in zip(base,[a-k,k,b,c,c,d,d]) if t])
                for rot in cores(edges):
                    seq=[]
                    for v,r in enumerate(rot):
                        seq.append([(i,j) for i in r for j in
                                    (range(weights[i]) if v==edges[i][0] else reversed(range(weights[i])))])
                    lookup={(v,t):(v,j) for v,row in enumerate(seq) for j,t in enumerate(row)}
                    yield {(v,j):lookup[sum(edges[t[0]])-v,t] for v,row in enumerate(seq) for j,t in enumerate(row)}
def canonical(w):
    r=tuple(-x for x in reversed(w))
    return min(v[i:]+v[:i] for v in (w,r) for i in range(len(w)))

@lru_cache(None)
def canon(words):
    return min(tuple(sorted(canonical(tuple(sub[i] for i in w)) for w in words))
                for a,b in product((1,-1,2,-2),repeat=2) if abs(a)!=abs(b)
                for sub in ({1:a,-1:-a,2:b,-2:-b},))
def single(n):
    words=Counter()
    for q in range(2,n//2+1):
        p=n-q
        for arcs in graphs(p,q):
            for t,u in product(range(p),range(q)):
                seen=set()
                e=(0,0)
                w=[]
                while e not in seen:
                    v,j=e
                    dest=(v^1, ((t if v<2 else u)-j)%(p if v<2 else q))
                    w.append((1+v//2)*(-1)**v)
                    seen.update((e,dest))
                    e=arcs[dest]
                if len(w)!=n:continue
                if gcd(w.count(1)-w.count(-1),w.count(2)-w.count(-2))!=1:continue
                s=canon((tuple(w),))[0]
                key=''.join({1:'x',2:'y',-1:'X',-2:'Y'}[j] for j in s)
                words[key]+=1
    return dict(words)
def hodge(d):
    counts=Counter()
    for a,b in product(range(1,d),repeat=2):
        c=(-a-b)%d
        if not c:continue
        g=gcd(gcd(a,b),d)
        m=d//g
        units=[i for i in range(m) if gcd(i,m)==1]
        S=[u for u in units if sum((v//g*u)%m for v in (a,b,c))==m]
        assert len(S)*2==len(units)
        kind='elliptic'
        if len(S)==3:
            k=7 if m%7==0 else 3
            residues={i*i%k for i in range(1,k)}
            kind='induced' if len({u%k in residues for u in S})==1 else 'primitive'
        counts[(m,kind)]+=1
    assert sum(counts.values())==(d-1)*(d-2)
    return [[m,t,c,c//(6 if t!='elliptic' else 2)] for (m,t),c in sorted(counts.items())]
def bsd():
    assert 10**3+900*10==100**2
    for b,d,m in [(-225,3,16),(900,3,9),(900,5,25),(900,6,9),(900,15,9),(900,30,9)]:
        assert not any((d*u**4+b//d*v**4)%m in {i*i%m for i in range(m)}
                       for u,v in product(range(m),repeat=2) if gcd(gcd(u,v),m)==1)
    c=Counter()
    def chi(n,p):return 0 if n%p==0 else (1 if pow(n,(p-1)//2,p)==1 else -1)
    N=61
    for j,k in product(range(5),range(-4,5)):
        n=(2*j+1)**2+4*k*k
        if n<N:c[n]+=(1-2*((j+k)%2))*(2*j+1)*chi(n,3)*chi(n,5)
    l,r=Q(74,1000),Q(93,100)
    assert r*(1+l+l*l/2)>1 and (Q(314,100)/30)**2>2*l*l and (Q(22,7)/30)**2<2*Q(75,1000)**2
    tail=sum(abs(v)*r**n/(n*n*l) for n,v in c.items() if v<0)+2*r**N/(N*l*(1-r**4))
    assert tail<Q(1,2)
    return dict(coefficients=sorted((n,v) for n,v in c.items() if v),bound=str(tail))
def laver():
    prev=None
    result=[]
    for n in range(1,11):
        N=2**n
        U=range(1,N+1)
        a=[[0]*(N+1) for i in range(N+1)]
        a[N]=list(range(N+1))
        for i in range(N-1,0,-1):
            a[i][1]=i+1
            for j in range(1,N):a[i][j+1]=a[a[i][j]][i+1]
            assert min(a[i][1:])>i
        C=[]
        x=2
        while x not in C:C.append(x);x=a[x][2]
        assert x==2 and a[1][1:]==C*(N//len(C))
        if prev:
            def pi(i):return (i-1)%(N//2)+1
            assert all(pi(a[i][j])==prev[pi(i)][pi(j)] for i in U for j in U)
            assert list(map(pi,C))==old*(len(C)//len(old))
        prev,old=a,C
        result.append(C)
        if n==5:
            assert C==[2,12,14,16,18,28,30,32]
            assert all(a[i][a[j][k]]==a[a[i][j]][a[i][k]] for i,j,k in product(U,repeat=3))
            for t in (0,1,2,3,4,8):
                M=Counter()
                for i in U:
                    x=i
                    for _ in range(t):x=a[x][2]
                    M[x]+=1
                assert sum(M.values())==N
                if t==4:mass=[M[i] for i in C];assert sum(mass)==32
                if t==3:assert sum(M[i] for i in C)<32
    m=[0]*4097
    for i in range(1,len(m)):
        m[i]=int(i==1)-sum(m[d] for d in range(1,i//2+1) if i%d==0)
    D=[0]*len(m)
    for i in range(1,len(m)):m[i]+=m[i-1]
    for i in range(1,len(m)):
        x=i;j=0
        while x:
            D[i]+=m[x]*([1,0,0,0,-1,0,0,0][j%8])
            x//=2;j+=1
    for i in range(1,len(m)):
        assert m[i]==D[i]+D[i//16]
    return dict(cycles=result,mass4=mass,identity=len(m)-1)
def binary():
    a=[tuple(sum(w[i] for i in e)%2 for e in mixed) for w in product([0,1],repeat=9)]
    return [len(set(a)),min(sum(t) for t in a[1:])]
if __name__=='__main__':
    if len(sys.argv)>1:
        if sys.argv[1:] not in [['--decode','mixed'],['--decode','pairs']]:raise SystemExit(__doc__)
        print(json.dumps(decode(json.load(sys.stdin,parse_float=Q),mixed if sys.argv[2]=='mixed' else pairs)))
    else:
        print(json.dumps(dict(S=four(),laver=laver(),CM=[hodge(d) for d in (14,18)],E15=bsd(),
                  words={n:single(n) for n in range(5,9)},binary=binary()),indent=2))
