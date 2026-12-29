"""S42 XII. Python 3.9+ without -O. Default: audit.
--decode pairs|mixed reads 55 integers or decimal/quoted rational values as JSON on stdin.
Pairs lexicographic, omit cyclic neighbours for mixed and append cyclic triples by start."""
from fractions import Fraction as Q
from itertools import combinations,product
from collections import Counter
from math import gcd,comb
import json,sys
if not __debug__:raise SystemExit("Remove -O")
V=range(11)
P=list(combinations(V,2))
E=[(i,j) for i,j in P if j-i not in (1,10)]
M=E+[(i,(i+1)%11,(i+2)%11) for i in V]
def enc(x,F):return [sum(x[i] for i in e) for e in F]
def decode(data,F):
    if len(data)!=55:raise ValueError('Expected 55 readings')
    y=list(map(Q,data));z=dict(zip(F,y));out={}
    for i in V:
        a={j:z[e] for j in V for e in [tuple(sorted((i,j)))] if e in z}
        t=sorted((a[j]+a[k]-z[j,k])/2 for j,k in combinations(a,2) if (j,k) in z)
        c=t[len(t)//2]
        x={j:v-c for j,v in a.items()};x[i]=c
        missing=[j for j in V if j not in x]
        choices=[{z[e]-x[k] for k in a for e in [tuple(sorted((j,k)))] if e in z} for j in missing]
        for v in product(*choices):
            x.update(zip(missing,v));u=tuple(x[i] for i in V)
            bad=[k+1 for k,(s,b) in enumerate(zip(enc(u,F),y)) if s!=b]
            if len(bad)<=5:out[u]=bad
    return [dict(x=list(map(str,u)),errors=out[u]) for u in sorted(out)]
def audit(F):
    touch=[(1<<e[0])|(1<<e[1]) if len(e)==2 else 0 for e in F]
    for i in V:
        A={v for e in F if len(e)==2 and i in e for v in e if v!=i}
        assert sum(len(e)==2 and set(e)<=A for e in F)==(21 if F==M else 45)
        assert all(sum(len(e)==2 and j in e and bool(A.intersection(e)) for e in F)==7 for j in V if j!=i and j not in A)
    hist=Counter()
    bits=[bin(i).count('1') for i in range(2048)]
    for t in range(6):
        for S in combinations(range(55),t):
            mask=0
            for j in S:mask|=touch[j]
            hist[11-bits[mask]]+=1
    assert min(hist)>=1 and sum(hist.values())==3847592
    x=[Q(i*i-13,7) for i in V]
    for S in [(),(0,),(1,3,4,11,39),(0,1,2,3,4),(4,17,32,44,54),(50,51,52,53,54)]:
        y=enc(x,F)
        for j in S:y[j]+=(j+1)*Q(1,3)
        assert decode(y,F)==[dict(x=list(map(str,x)),errors=[i+1 for i in S])]
    return dict(sorted(hist.items()))
def walks():
    best=[100]*9
    for rest in product(range(3),repeat=10):
        r=rest.count(1)
        if not r or 1 in (rest[0],rest[-1]):continue
        c=(3,)+rest
        loss=sum(tuple(sorted((c[i],c[j]))) in [(0,3),(2,3),(1,1),(2,2),(0,1)] for i,j in E)
        best[r]=min(best[r],loss)
    assert min(best)>10
    h=[-3,1,1,-1]+[0]*7
    assert sum(abs(t)>1 for t in enc(h,M))==10
    return best[1:]
def laver():
    N=65536
    mu=[0]*(N+1);mu[1]=1
    for d in range(1,N+1):
        for k in range(d*2,N+1,d):mu[k]-=mu[d]
    v=[0]*(N+1);c=v.copy();a=v.copy();b=v.copy()
    signs=[0,-1,2,-1];rows=[]
    for n in range(1,N+1):
        v[n]=v[n-1]+mu[n];a[n]=v[n]-a[n//16];b[n]=v[n]-b[n//256]
        j=(n&-n).bit_length()-1
        c[n]=signs[(j//4)%4]*mu[n>>(4*(j//4))]
        assert a[n]-b[n]-a[n-1]+b[n-1]==c[n]
        if n&(n-1)==0:rows.append([n,v[n],a[n],b[n],c[n]])
    assert c[16]==-1 and c[256]==2 and c[48]==1
    def conv(x,y):
        z=[0]*(N+1)
        for i in range(1,N+1):
            if x[i]:
                for j in range(1,N//i+1):z[i*j]+=x[i]*y[j]
        return z
    alt=[-1+2*(j%2) for j in range(N+1)]
    q=conv(c,alt)
    support=sorted((i,t) for i,t in enumerate(q) if t)
    expected={}
    for j in range(5):
        n=16**j;d=signs[j%4]
        if d:
            expected[n]=d
            if n*2<=N:expected[n*2]=-2*d
    assert dict(support)==expected
    prefix=0;peak=0
    for n in range(1,N+1):
        prefix+=q[n];peak=max(peak,abs(prefix))
    assert peak==3
    for R in range(1,49):
        for j in range(1,R+1):
            assert sum(comb(k,j-1) << (R-k-1) for k in range(j-1,R))==sum(comb(R,k) for k in range(j,R+1))
    t=conv(q,mu)
    assert all(t[i]==c[i]-(0 if i%2 else 2*c[i//2]) for i in range(1,N+1))
    return dict(layers=rows,sparse=support,checked=N,peak=peak,euler_limits=48)
def bsd():
    assert 13+52*3**4==65**2
    assert all((2*i**4+338*j**4)%32 not in {w*w%32 for w in range(32)}
               for i,j in product(range(32),repeat=2) if i%2 or j%2)
    c=Counter()
    for j,k in product(range(4),range(-4,5)):
        n=(2*j+1)**2+4*k*k
        if n<53 and n%13:c[n]+=(1-2*((j+k)%2))*(2*j+1)*(1 if pow(n,6,13)==1 else -1)
    l,r=Q(85,1000),Q(92,100)
    assert r*(1+l+l*l/2)>1 and (Q(314,100)/26)**2>2*l*l and (Q(22,7)/26)**2<2*Q(86,1000)**2
    err=sum(-v*r**n/(n*n*l) for n,v in c.items() if v<0)+2*r**53/(53*l*(1-r**4))
    assert err<Q(1,4)
    return dict(coefficients=sorted((n,v) for n,v in c.items() if v),error=str(err))

def geom(p,t,u=1):
    P,Q,R,S=range(4)
    D={}
    for i in range(p-2):
        D[P,i]=Q,p-3-i
    D[P,p-2]=(R,1);D[P,p-1]=(S,2);D[Q,p-2]=(S,1);D[Q,p-1]=(R,2);D[R,0]=(S,0)
    D.update({v:k for k,v in D.items()})
    faces={}
    for a in D:
        if a not in faces:
            b=a
            while b not in faces:
                faces[b]=a;v,j=b;b=D[v,(j+1)%(p if v<2 else 3)]
    ind=list(dict.fromkeys(faces.values()))
    def f(v,j):return ind.index(faces[v,j])
    path=[]
    for i in range(p):
        a=(Q,(t-i)%p);word=''
        while True:
            a=D[a]
            if a[0]==P:break
            assert a[0]>=2 and len(word)<3
            word+=('B' if a[0]==R else 'b')
            a=(a[0]^1,(u-a[1])%3)
        path.append((a[1],word))
    return path,[[f(v,i) for i in range(p if v<2 else 3)] for v in range(4)], [(f(v,i),f(v+1,(w-i-1)%n)) for v,w,n in ((0,t,p),(2,u,3)) for i in range(n)]
def topology():
    checked=single=0
    for p in range(3,81):
        for t in range(p):
            path,gaps,edge=geom(p,t)
            L=(p-3-t)%p
            assert gaps==[list(range(p)),[(p-4-j)%p if j!=p-2 else p for j in range(p)],[p-2,p-3,p],[p,p-1,p-2]]
            assert edge==[(j,(j+L)%p if (j+L)%p!=p-2 else p) for j in range(p)]+[(p-2,p),(p-3,p-2),(p,p-1)]
            jump=list(range(p));jump[-2:]=jump[-2:][::-1]
            assert [j for j,w in path]==[jump[(i+L)%p] for i in range(p)]
            assert sorted(w for j,w in path if w)==['B','bb']
            seen=set();x=0
            while x not in seen:seen.add(x);x=jump[(x+L)%p]
            assert (len(seen)==p)==(gcd(p,L)==2)
            checked+=1
            if len(seen)==p:
                single+=1
                r=p//2
                s=next(i for i in range(1,r) if (p-1+i*L)%p==p-3)
                assert gcd(r,s)==1
                # Check the three loops directly against the gap graph.
                walk=[];x=p-1
                while not walk or x!=p-1:
                    dest,w=path[x];walk.append(w);x=dest
                assert abs(walk.index('B')-walk.index('bb'))==r
                nxt={'A':dict(edge[:p]),'B':dict(edge[p:])}
                paths=['A'*r,'A'*s+'BBB','A'*s+'B'+'A'*r+'B']
                omit={('A',(p-1-L)%p),('B',p-2),('A',(p-2-L)%p)}
                for word in paths:
                    x=p-1;chords=[]
                    for char in word:
                        if (char,x) in omit:chords.append((char,x))
                        x=nxt[char][x]
                    assert x==p-1 and len(chords)==1
                verts={p-1}
                while True:
                    size=len(verts)
                    for char in nxt:
                        for a,b in nxt[char].items():
                            if (char,a) not in omit and (a in verts or b in verts):verts.update([a,b])
                    if len(verts)==size:break
                assert len(verts)==p+1
    return dict(shifts=checked,connected=single)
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
def certificates():
    def p(i,j):return tuple(sorted((i,j)))
    base=[{(10,0,1):6,(1,10):-6}]
    for j,k,l in [(2,4,6),(5,7,9),(7,1,3),(9,1,4),(4,7,10),(3,6,9),(6,1,8),(8,3,10)]:
        base.append({(0,j):6,p(j,k):-3,p(j,l):-3,p(k,l):3})
    base.extend([{(0,1,2):6,(1,2,3):-4,(1,5):-2,(2,5):-2,(3,5):4},
                 {(9,10,0):6,(8,9,10):-4,(2,10):-2,(2,9):-2,(2,8):4}])
    idx={frozenset(e):i for i,e in enumerate(M)}
    assert len(idx)==55
    def rot(row,r):return {idx[frozenset((v+r)%11 for v in e)]:a for e,a in row.items()}
    for r in V:
        rows=[rot(row,r) for row in base]
        assert len(rows)==11 and len(set().union(*rows))==sum(map(len,rows))==44
        for row in rows:
            assert sum(abs(a) for a in row.values())<=18
            assert all(sum(a for j,a in row.items() if v in M[j])==6*(v==r) for v in V)
    return dict(identities=121,distinct_per_vertex=44)


def main():
    tie=decode([1]*5+[0]*50,P)
    assert len(tie)==2
    weights=Counter(sum(t%2 for t in enc(x,M)) for x in product(range(2),repeat=11))
    assert weights[0]==1 and min(t for t in weights if t)==11
    return dict(certificates=certificates(),pairs=audit(P),mixed=audit(M),tie=tie,noise=walks(),laver=laver(),
                E13=bsd(),topology=topology(),binary=dict(sorted(weights.items())),
                ranks=[[n,b,hodge(n,b)] for n,b in [(7,2),(13,1),(13,3),(17,3),(25,1),(49,1),(121,1),(121,7),(125,2)]])
if __name__=='__main__':
    if len(sys.argv)==1:out=main()
    elif sys.argv[1:] in (['--decode','mixed'],['--decode','pairs']):
        out=decode(json.load(sys.stdin,parse_float=Q),M if sys.argv[2]=='mixed' else P)
    else:raise SystemExit(__doc__)
    print(json.dumps(out,indent=2))
