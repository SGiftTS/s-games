"""S42 XI. Python 3.9+, run without -O.
Pass --pairs with a JSON list of 45 pair sums on stdin, lexicographic by indices.
Rational numbers can be given as strings. Outputs estimates and exact list to radius 5."""
from fractions import Fraction as Q
from itertools import combinations,product,permutations
from collections import Counter
from math import comb,gcd
import json,sys
if not __debug__:raise SystemExit("Please remove -O")
V=range(10)
P=list(combinations(V,2))
index={p:j for j,p in enumerate(P)}
def e(i,j):return index[min(i,j),max(i,j)]
def encode(x):return [x[i]+x[j] for i,j in P]
plan=[[(e(i,j),[(e(j,k),e(j,l),e(k,l)) for k,l in P if i not in (k,l) and j not in (k,l)])
       for j in V if j!=i] for i in V]
def robust(y):
    # Twice the estimates. Choose the lower of the two central inner entries.
    return tuple(sorted(2*y[q]-sorted(y[a]+y[b]-y[c] for a,b,c in row)[13]
                        for q,row in inner)[4] for inner in plan)
tri=[[(e(i,j),e(i,k),e(j,k)) for j,k in P if i not in (j,k)] for i in V]
def list5(y):
    med=tuple(sorted(y[a]+y[b]-y[c] for a,b,c in row)[17] for row in tri)
    pool={med}
    for i in V:pool.add(tuple(med[i] if i==j else 2*y[e(i,j)]-med[i] for j in V))
    return [(x,bad) for x in sorted(pool)
            if len(bad:=[p for p,(a,b) in enumerate(zip(encode(x),y)) if a!=2*b])<=5]
def decode(y):
    if len(y)!=45:raise ValueError('Expected 45 pair sums')
    y=list(map(Q,y))
    fmt=lambda x:list(map(str,(Q(t)/2 for t in x)))
    L=list5(y)
    return dict(robust=fmt(robust(y)),solutions=[dict(x=fmt(x),wrong_pairs=[[P[k][0]+1,P[k][1]+1] for k in b]) for x,b in L])
def masks():
    hist=Counter()
    examples={}
    for t in range(5):
        for J in combinations(range(45),t):
            deg=[0]*10
            for k in J:
                i,j=P[k];deg[i]+=1;deg[j]+=1
            hist[deg.count(0)]+=1
            examples[tuple(sorted(deg))]=J
    assert min(hist)>=2 and sum(hist.values())==164221
    x=[i*i-17 for i in V]
    for J in list(examples.values())+[(0,17,30,39,44),(0,1,2,3,4)]:
        y=encode(x)
        for k in J:y[k]+=(-1)**k*(k+11)
        assert any(z==tuple(2*a for a in x) for z,b in list5(y))
        if len(J)<=4:assert robust(y)==tuple(2*a for a in x)
    h=[5,-3]+[1]*8
    y=[0]+[3]*4+[-3]*4+[0]*36
    assert robust(y)[0]==0
    for s in (-1,1):assert sum(abs(s*a-2*b)>2 for a,b in zip(encode(h),y))==4
    L=decode([1]*5+[0]*40)
    assert [len(v['wrong_pairs']) for v in L['solutions']]==[5,4]
    return dict(clean_centers=dict(sorted(hist.items())),shapes=len(examples),tie=L)
def laver():
    N=65536
    mu=[0]*(N+1);mu[1]=1
    for d in range(1,N+1):
        for k in range(2*d,N+1,d):mu[k]-=mu[d]
    M=[0]*(N+1);D=M.copy();B=M.copy();A=M.copy()
    summary=[]
    for n in range(1,N+1):
        M[n]=M[n-1]+mu[n]
        D[n]=M[n]-D[n//16]
        B[n]=M[n]+B[n//16]
        v=(n&-n).bit_length()-1
        A[n]=A[n-1]+(-1)**(v//4)*mu[n>>(4*(v//4))]
        assert A[n]==D[n]
        assert B[n]-D[n]==B[n//16]+D[n//16]
        if n&(n-1)==0:summary.append([n,M[n],B[n],D[n]])
    return summary
def bsd():
    for d in (11,22):
        assert not any((d*u**4+484//d*v**4)%16 in (0,1,4,9)
                       for u,v in product(range(16),repeat=2) if u%2 or v%2)
    assert 2 not in {k*k%11 for k in range(11)}
    c=Counter()
    for j,k in product(range(4),range(-3,4)):
        n=(2*j+1)**2+4*k*k
        if n<45 and n%11:c[n]+=(1-2*((j+k)%2))*(2*j+1)*(1 if pow(n,5,11)==1 else -1)
    r=Q(905,1000)
    assert r*(1+Q(1,10)+Q(1,200))>1
    assert 2*(22*Q(1,10))**2<Q(314,100)**2 and Q(22,7)**2<2*(22*Q(11,100))**2
    err=sum(-a*r**n/n for n,a in c.items() if a<0)+2*r**45/(1-r**4)
    assert err<Q(61,100)
    return dict(coefficients=sorted((n,v) for n,v in c.items() if v),bound=str(err))
def rank(p,a,b):
    k=(p-1)//2
    S=[[Q(1 if (i*j*a%p+i*j*b%p)<p else -1) for i in range(1,k+1)] for j in range(1,k+1)]
    r=0
    for i in range(k):
        j=next((j for j in range(r,k) if S[j][i]),None)
        if j is None:continue
        S[j],S[r]=S[r],S[j]
        for j in range(r+1,k):
            z=S[j][i]/S[r][i]
            S[j]=[a-z*b for a,b in zip(S[j],S[r])]
        r+=1
    return r
def binary():
    words=list(product((0,1),repeat=10))
    C=Counter(tuple(t%2 for t in encode(w)) for w in words)
    assert all(t==2 for t in C.values())
    return [len(C),min(sum(w) for w in C if any(w))]

from itertools import permutations
def diagrams(w='AABAAbb'):
    n=len(w)
    for a in permutations([1,3,4]):
        for b in permutations([5,6]):
            R={};D={};adj={}
            for order in ((0,)+a,(2,)+b):
                for i,j in zip(order,order[1:]+order[:1]):
                    R[i,1]=(j,1);R[j,-1]=(i,-1)
                    adj[i,1]=(j,-1);adj[j,-1]=(i,1)
            for i,s in enumerate(w):
                j=(i+1)%n
                f=(i,-1 if s.isupper() else 1)
                g=(j,1 if w[j].isupper() else -1)
                D[f]=g;D[g]=f
            faces={}
            for u in R:
                if u not in faces:
                    v=u
                    while v not in faces:
                        faces[v]=u;v=D[R[v]]
            if len(set(faces.values()))==n-2:
                seq=list(dict.fromkeys(faces.values()))
                edge=[(seq.index(faces[i,1]),seq.index(faces[adj[i,1]]),s.upper()) for i,s in enumerate(w)]
                yield ((0,)+a,(2,)+b),edge
def peripheral():
    ds=list(diagrams())
    assert len(ds)==2
    for (a,b),edges in ds:
        base=2 if a[1]==3 else 0
        paths=[[4,7,6,3],[-3,-6,1,2,3],[-3,-6,-7,5]] if base==2 else [[3,7,6,2],[1,2],[3,4,5,6,2]]
        words=[]
        tree={2,3,6,7} if base==2 else {2,3,5,6}
        assert len(tree)==4
        chords=[[abs(k) for k in path if abs(k) not in tree] for path in paths]
        assert all(len(row)==1 for row in chords)
        assert sorted(row[0] for row in chords)==sorted(set(range(1,8))-tree)
        graph={base}
        for _ in range(5):
            for k in tree:
                i,j,_=edges[k-1]
                if i in graph or j in graph:graph.update([i,j])
        assert len(graph)==5
        for path in paths:
            t=base;w=''
            for k in path:
                i,j,s=edges[abs(k)-1]
                if k<0:i,j,s=j,i,s.lower()
                assert t==i
                w+=s;t=j
            assert t==base
            words.append(w)
        assert words==(['ABBB','bbAAB','bbbA'] if base==2 else ['BBBA','AA','BAABA'])
    return ds
def independent_words(n):
    """Check all cyclic signed words via endpoint rotations, without bundles."""
    def canonical(w):
        v=w[::-1].swapcase()
        return min(h[i:]+h[:i] for x in (w,v)
                   for a,b in product('AaBb',repeat=2) if a.upper()!=b.upper()
                   for h in (x.translate(str.maketrans('AaBb',a+a.swapcase()+b+b.swapcase())),)
                   for i in range(n))
    cases=set()
    for r in product('AaBb',repeat=n-1):
        w='A'+''.join(r)
        if min(w.upper().count(c) for c in 'AB')<2:continue
        if gcd(w.count('A')-w.count('a'),w.count('B')-w.count('b'))!=1:continue
        if any(s==t.swapcase() for s,t in zip(w,w[1:]+w[:1])):continue
        cases.add(canonical(w))
    result=[]
    for w in sorted(cases):
        pos=[[i for i,c in enumerate(w) if c.upper()==h] for h in 'AB']
        partner={}
        cross=Counter()
        for i,c in enumerate(w):
            j=(i+1)%n
            d=w[j]
            x=2*i+int(c.islower());y=2*j+int(d.isupper())
            partner[x]=y;partner[y]=x
            if c.upper()!=d.upper():cross[tuple(sorted((c.swapcase(),d)))]+=1
        if 2*max(cross.values())>min(map(len,pos)):continue
        for u,v in product(*(permutations(t[1:]) for t in pos)):
            step={}
            for t,tail in zip(pos,(u,v)):
                order=(t[0],)+tail
                for i,j in zip(order,order[1:]+order[:1]):
                    step[partner[2*i+1]]=2*j+1
                    step[partner[2*j]]=2*i
            seen=set();faces=0
            for i in range(2*n):
                if i not in seen:
                    faces+=1
                    while i not in seen:
                        seen.add(i);i=step[i]
            if faces==n-2:
                result.append(w)
                break
    return [len(cases),result]

if __name__=='__main__':
    if sys.argv[1:]==['--pairs']:out=decode(json.load(sys.stdin,parse_float=Q))
    elif len(sys.argv)>1:raise SystemExit(__doc__)
    else:
        words={n:independent_words(n) for n in range(5,9)}
        assert [r[1] for r in words.values()]==[['AAABB','AABaB'],[],
            ['AAAAABB','AAAABBB','AAAABaB','AAABaaB','AABAAbb'],['AAAAABBB']]
        out=dict(words=words,pairs=masks(),laver=laver(),E11=bsd(),peripheral=peripheral(),binary=binary(),
            hodge={p:[rank(p,1,b) for b in range(1,p-1)] for p in (7,11,17,23,29)})
    print(json.dumps(out,indent=2))
