"""S42-VIII. Python >=3.9. Без ключей полный аудит. --quick без перебора диаграмм.
--pairs принимает суммы в порядке 12 ... 17 23 ... 27 ... 67.
Дополнительные опции --total T или --repeat 12 r перед --pairs.
--directed и --median принимают 42 направленные суммы построчно без диагонали.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from functools import lru_cache
from math import gcd,isqrt,comb,factorial
from statistics import median
import argparse,json
if not __debug__: raise RuntimeError('Уберите -O')
V=range(7)
pairs=list(combinations(V,2))
arrows=list(permutations(V,2))

def words(xs,order):
    return [xs[i]+xs[j] for i,j in order]

def decode(data,dual=False,total=None,repeat=None):
    order=arrows if dual else pairs
    budget=5 if dual else 3
    if len(data)!=len(order):raise ValueError("Неверное число показаний")
    if repeat is not None and repeat[0] not in (arrows if dual else pairs):raise ValueError('Неверное ребро')
    y=list(map(Q,data))
    b=dict(zip(order,y))
    if not dual:b.update({(j,i):v for (i,j),v in zip(order,y)})
    ans={}
    # There is at least one vertex with no errors among the six outgoing entries.
    for i in V:
        others=[j for j in V if j!=i]
        t=median([b[i,j]+b[i,k]-b[j,k] for j,k in combinations(others,2)])/2
        x=tuple(t if j==i else b[i,j]-t for j in V)
        if x in ans:continue
        z=words(x,order)
        bad=[str(a+1)+str(c+1) for (a,c),u,v in zip(order,y,z) if u!=v]
        if total is not None and sum(x)!=Q(total):bad.append('T')
        if repeat is not None:
            (j,k),r=repeat
            if x[j]+x[k]!=Q(r):bad.append('repeat')
        if len(bad)<=budget:ans[x]=bad
    assert len(ans)<= (1 if dual or total is not None else 2)
    return ans

# For each vertex, 120 triangle estimates using both directions.
triangles=[]
for i in V:
    ts=[]
    for j,k in combinations([j for j in V if j!=i],2):
        ts.extend(product(*[(arrows.index(e),arrows.index(e[::-1])) for e in [(i,j),(i,k),(j,k)]]))
    triangles.append(ts)

def noisy42(y):
    if len(y)!=42: raise ValueError('Нужно 42 показания')
    y=list(map(Q,y))
    return tuple(median([y[a]+y[b]-y[c] for a,b,c in ts])/2 for ts in triangles)

def control():
    x=(0,0,0,1,1,1,0)
    tests=amb=0
    for n in range(4):
        for mask in combinations(range(21),n):
            y=words(x,pairs)
            for j in mask:y[j]+=7
            plain=decode(y)
            assert x in plain
            star=n==3 and any(all(i in pairs[j] for j in mask) for i in V)
            assert len(plain)==1+int(star)
            if star:
                a,b=plain
                edge=next((i,k) for i,k in pairs if a[i]+a[k]!=b[i]+b[k])
                assert list(decode(y,repeat=(edge,x[edge[0]]+x[edge[1]])))==[x]
                amb+=1
            tests+=1
    assert amb==140 and tests==1562
    withtotal=0
    for n in range(4):
        for mask in combinations(range(22),n):
            y=words(x,pairs)+[sum(x)]
            for j in mask:y[j]-=3
            assert list(decode(y[:-1],total=y[-1]))==[x]
            withtotal+=1
    # Exhaustively count contaminated triangle estimates without real rounding.
    hist=Counter()
    for ts in triangles:
        masks=[sum(1<<k for k,t in enumerate(ts) if i in t) for i in range(42)]
        for a,b,c in combinations(masks,3):
            hist[bin(a|b|c).count('1')]+=1
    assert max(hist)<60
    y=words(x,arrows)
    for j in (0,1,2):y[j]+=99
    assert noisy42(y)==x
    for j in (3,4):y[j]+=99
    assert list(decode(y,True))==[x]
    h=[3]+[-1]*6
    assert max(map(abs,words(h,arrows)))==2
    return dict(plain_masks=tests,star_ties=amb,total_masks=withtotal,
                median_touches=hist,max_touched=max(hist),directed_distance=12)

def rh():
    # Off-diagonal squared moduli in the Gram matrix at gaps >=1.
    values=[]
    for k in (10,100,1000):
        delta=Q(1,k)
        row=max(sum(delta**2/(delta**2+(j-t)**2) for j in range(7) if j!=t)
                for t in range(7))
        assert row<=6*delta**2
        values.append(str(row))
    return {"seven_frequency_squared_off_diagonal_row_max":values}

def ym():
    d=20
    radius=Q(1,2**32)
    x=2*radius*2**(d+1)
    assert d*d*x<1 and x/(1-d*d*x)<Q(1,2)
    return {"radius":str(radius),"ratio":str(d*d*x),"sum_bound":str(x/(1-d*d*x))}

def ns():
    # Schur kernel for the nonlinear term has row sum 3+2 sqrt(2)<6.
    assert 3**2>2**2*2
    assert 4*4*4==64 and 64*6*4*5==7680 and 4**2*3<=7**2
    for k in range(10):
        for l in range(10):
            j0=0 if abs(k-l)<3 else max(k,l)-1
            assert sum(4*min(2**j,2**k,2**l) for j in range(j0,max(k,l)+2))<=64*2**min(k,l)
    return dict(dyadic_pairs=100,heat_bound=7,nonlinear_bound=7680)

def hodge():
    U=[1,2,3,4,5,6]
    chars={(a,b,(-a-b)%7) for a,b in product(U,repeat=2) if (a+b)%7}
    res={1,2,4}
    hist=Counter()
    while chars:
        v=min(chars)
        if len(set(v))==3:
            v=next(tuple(t*x%7 for x in v) for t in U if set(t*x%7 for x in v)==res)
        else:
            v=next(tuple(t*x%7 for x in v) for t in U if sum(t*x%7==1 for x in v)==2)
        orbit={t:tuple(t*x%7 for x in v) for t in U}
        assert set(orbit.values())<=chars
        chars-=set(orbit.values())
        typ=tuple(sum(sum(w)==7 for t,w in orbit.items() if (t in res)==flag)
                  for flag in [True,False])
        hist[str(typ)]+=1
    assert hist=={'(2, 1)':3,'(3, 0)':2}
    assert len({(a%120,a%7) for a in range(840) if gcd(a,840)==1})==32*6
    return dict(orbit_types=hist,joint_units=192)

def bsd():
    for d,m in [(2,125)]:
        sq={z*z%m for z in range(m)}
        assert not any((2*u**4-50*v**4)%m in sq for u,v in product(range(m),repeat=2) if u%5 or v%5)
    for d,m in [(2,16),(5,25),(10,16)]:
        sq={z*z%m for z in range(m)}
        assert not any((d*u**4+(400//d)*v**4)%m in sq for u,v in product(range(m),repeat=2)
                       if gcd(gcd(u,v),m)==1)
    ch=lambda n:(0,1,-1,-1,1)[n%5]
    for a in range(1,5):
        b,=[b for b in range(1,5) if (1+64*a*b)%5==0]
        assert ch(a)==ch(b) and 5*((1+64*a*b)//5)-64*a*b==1
    nmax=4096
    k=[0]*(nmax+1)
    for a in range(1,65,2):
        for j in range(-32,33):
            n=a*a+4*j*j
            if n<=nmax:k[n]+=a*(-1)**((a-1)//2)*ch(n)
    assert [(i,t) for i,t in enumerate(k[:29]) if t]==[(1,1),(9,-3),(13,6),(17,-2)]
    e=[0]*(nmax+1)
    e[1]=1
    primes=[p for p in range(3,nmax+1) if p!=5 and all(p%j for j in range(2,isqrt(p)+1))]
    for p in primes:
        sq=[0]*p
        for z in range(p):sq[z*z%p]+=1
        ap=p-sum(sq[(x**3-100*x)%p] for x in range(p))
        power=p
        a,b=1,ap
        while power<=nmax:
            for i in range(1,nmax//power+1):
                if i%p:e[i*power]=e[i]*b
            a,b=b,ap*b-p*a
            power*=p
    assert k==e
    r,l=Q(87,100),Q(3,20)
    assert (1+l)*r>1
    tail=Q(3,9)*r**9+Q(2,17)*r**17+2*r**29/(1-r**4)
    assert tail<Q(1,5)
    return dict(primes=len(primes),bound=nmax,tail_upper=str(tail))

def logic():
    # Test a point-mass shift within the symmetric weight groups.
    diff=[(-1)**k*comb(7,k) for k in range(8)]
    assert all(sum(a*k**j for k,a in enumerate(diff))==0 for j in range(7))
    return {"signed_weight_histogram":diff}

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

def curves(arcs,p,q,t,u):
    # Start crossing at input end, jump across a cut and follow an arc.
    def jump(e):
        v,j=e
        return (v^1,((t if v<2 else u)-j)%(p if v<2 else q))
    seen=set()
    columns=[]
    label={}
    for e in arcs:
        if e in seen:continue
        if len(columns)>=2:return
        w=[]
        while e not in seen:
            dest=jump(e)
            s=1 if e[0]%2==0 else -1
            w.append(s*(1+e[0]//2))
            seen.update([dest,e])
            label[e if s<0 else dest]=s*(len(columns)+1)
            e=arcs[dest]
        if len(w)<5 or min(w.count(i)+w.count(-i) for i in (1,2))<2:return
        columns.append(tuple(w))
    if len(columns)!=2:return
    (A,B),(C,D)=[[w.count(i)-w.count(-i) for i in (1,2)] for w in columns]
    if abs(A*D-B*C)!=1:return
    # Signs for the swapped roles agree up to simultaneous reversal.
    rows=[tuple(label[v,j] for j in range(n)) for v,n in [(1,p),(3,q)]]
    transitions=Counter()
    for w in rows:
        for i,j in zip(w,w[1:]+w[:1]):
            if i==-j:return
            transitions[tuple(sorted((i,-j)))]+=1
    limit=min(map(len,columns))
    if any(2*n>limit for (x,y),n in transitions.items() if abs(x)!=abs(y)):return
    return tuple(columns),tuple(rows)

def canonical(w):
    r=tuple(-x for x in reversed(w))
    return min(v[i:]+v[:i] for v in (w,r) for i in range(len(w)))

@lru_cache(None)
def canon(words):
    return min(tuple(sorted(canonical(tuple(sub[i] for i in w)) for w in words))
                for a,b in product((1,-1,2,-2),repeat=2) if abs(a)!=abs(b)
                for sub in ({1:a,-1:-a,2:b,-2:-b},))

def bucket(p,q):
    def reverse(n,b):
        for s in range(n):
            ys=list(range(s,-1,-1))+list(range(n-1,s,-1))
            yield tuple(b+n+i for i in ys)+tuple(b+i for i in ys)
    # signs are position on the incoming boundary
    letters=[1]*p+[-1]*p+[2]*q+[-2]*q
    size=2*p+2*q
    return list(reverse(p,0)),list(reverse(q,2*p)),letters,size

def read_gluing(arcs,jump,letter,size,p,q):
    seen=0
    labels=[0]*size
    cols=[]
    for i in range(size):
        if seen>>i&1: continue
        if len(cols)==2:return
        w=[]
        while not (seen>>i&1):
            a=letter[i]
            j=jump[i]
            seen|=(1<<i)|(1<<j)
            if a>0:labels[j]=len(cols)+1
            else:labels[i]=-1-len(cols)
            w.append(a)
            i=arcs[j]
        if len(w)<5 or min(w.count(k)+w.count(-k) for k in (1,2))<2:return
        cols.append(w)
    if len(cols)!=2:return
    (A,B),(C,D)=[[w.count(i)-w.count(-i) for i in (1,2)] for w in cols]
    if abs(A*D-B*C)!=1:return
    counts=Counter()
    for w in (labels[p:2*p],labels[2*p+q:]):
        for i,j in zip(w,w[1:]+w[:1]):
            if i==-j:return
            if abs(i)!=abs(j):counts[tuple(sorted((i,-j)))]+=1
    if 2*max(counts.values(),default=0)>min(map(len,cols)):return
    return tuple(map(tuple,cols))

def enumerate_length(L):
    out=Counter()
    s=Counter()
    for q in range(5,L//2+1):
        p=L-q
        U,VV,letters,size=bucket(p,q)
        offsets=[0,p,2*p,2*p+q]
        for e in graphs(p,q):
            s['graphs']+=1
            s['gluings']+=p*q
            arcs=[0]*size
            for (a,i),(b,j) in e.items():
                arcs[offsets[a]+i]=offsets[b]+j
            assert all(arcs[arcs[i]]==i and arcs[i]!=i for i in range(size))
            for t,r in enumerate(U):
                for u,v in enumerate(VV):
                    found=read_gluing(arcs,r+v,letters,size,p,q)
                    if found:
                        reference=curves(e,p,q,t,u)
                        assert reference and canon(reference[0])==canon(found)
                        s['kept']+=1
                        out[canon(found)]+=1
    return out,s


certs={
    ("YYYYXyX","YXXYx"): (5, (0, -1, 1, 1), (0, 2, 2, 2)),
    ("YYXyxyX","YXyXYx"): (5, (0, -1, 1, 2), (1, 1, 0, 1)),
    ("YYYYYYXyX","YXXYx"): (7, (0, -1, 1, 1), (1, 1, 0, 1)),
    ("YYYYXyxyX","YXyXYx"): (7, (0, -1, 1, 2), (0, 2, 3, 2)),
    ("YYYXyxyX","YYxyXyx"): (7, (0, -1, 1, 3), (0, 6, 1, 2)),
    ("YYYXyxxyX","YXyXYx"): (7, (0, -1, 1, 2), (0, 2, 3, 2)),
    ("YYYYYXyyX","YYXXXXYYx"): (29, (0, -1, 1, 5), (1, 15, 2, 2)),
    ("YYYYXyX","YXXYxYXXXYx"): (29, (0, -1, 1, 3), (0, 12, 12, 5)),
    ("YYXyxYxyX","YXXYxyXyx"): (7, (0, -1, 1, 3), (0, 3, 2, 3)),
    ("YYYXXyxyXX","YXXyXXYxx"): (11, (0, -1, 1, 2), (0, 7, 3, 2)),
    ("YYYXyxyX","YXXYxYXyXYx"): (11, (0, -1, 1, 4), (1, 10, 0, 1)),
    ("YYYYYYYYYXyyX","YYXXYYx"): (11, (0, -1, 1, 1), (1, 6, 0, 1)),
    ("YYYYYXXXX","YYYXYYYXyyX"): (5, (0, -1, 1, 0), (0, 1, 4, 2)),
    ("YYYYYXyXYYYYXyX","YXXYx"): (11, (0, -1, 1, 1), (1, 1, 0, 1)),
    ("YYYYYYYYXyX","YXYxYXXYx"): (5, (0, -1, 1, 2), (0, 2, 2, 1)),
    ("YYYYYYYYXXyXX","YXXXYxx"): (5, (0, -1, 1, 2), (0, 1, 4, 1)),
    ("YYYYXXX","YXXYXXYxYXXYx"): (5, (0, -1, 1, 1), (0, 1, 4, 0)),
    ("YYYYYYXyXyX","YXXXXYxYx"): (29, (0, -1, 1, 5), (1, 13, 9, 2)),
    ("YYYYXXyxyXX","YXXyXXYxx"): (13, (0, -1, 1, 2), (1, 7, 0, 1)),
    ("YYYYXyxyX","YXXYxYXyXYx"): (13, (0, -1, 1, 5), (1, 12, 0, 1)),
    ("YYYYXyyxyyX","YYYxyyXyyx"): (11, (0, -1, 1, 3), (0, 1, 10, 2)),
    ("YYYYYYXyyxyyX","YYXyXYYx"): (11, (0, -1, 1, 4), (1, 5, 0, 1)),
    ("YYYXyxyXYYYXyyX","YXyXYx"): (11, (0, -1, 1, 2), (1, 1, 0, 1)),
    ("YYYYYYYXyXyX","YXXXXYxYx"): (5, (0, -1, 1, 2), (1, 1, 3, -1)),
    ("YYXyxxyXYYXyxyX","YXyXYx"): (11, (0, -1, 1, 2), (1, 1, 0, 1)),
    ("YYYYYYYYYYYXyyX","YYXXYYx"): (13, (0, -1, 1, 1), (1, 7, 0, 1)),
    ("YYYYYYXyXYYYYYXyX","YXXYx"): (13, (0, -1, 1, 1), (0, 5, 5, 2)),
    ("YYYYYYYYYYXyX","YXYxYXXYx"): (11, (0, -1, 1, 3), (1, 3, 0, 1)),
    ("YYYYYYYYYYXXyXX","YXXXYxx"): (11, (0, -1, 1, 3), (0, 5, 2, 2)),
    ("YYYYYXyyxyyX","YYYYxyyXyyx"): (13, (0, -1, 1, 3), (0, 6, 2, 2)),
    ("YYYYYYXyyxyyX","YYYxyyXyyx"): (13, (0, -1, 1, 4), (0, 1, 12, 2)),
    ("YYYYYYYYXyyxyyX","YYXyXYYx"): (13, (0, -1, 1, 5), (0, 4, 3, 2)),
    ("YYYYYXXX","YYYXYYYXyyxxyyX"): (5, (0, -1, 1, 1), (0, 1, 4, 2)),
    ("YYYYXXYYYYXXX","YYYXYYYXyX"): (5, (0, -1, 1, 2), (1, 1, 3, -1)),
    ("YYYYYYYYYYYXXX","YXYXYXYxx"): (11, (0, -1, 1, 1), (0, 10, 1, 2)),
    ("YYYYYYYYYYXyXyX","YXXXYxYx"): (11, (0, -1, 1, 0), (1, 1, 0, 1)),
    ("YYYXyXYYYXyXyX","YYXYYXyyX"): (5, (0, -1, 1, 1), (0, 1, 4, 0)),
    ("YYYYXyxyXYYYYXyyX","YXyXYx"): (13, (0, -1, 1, 2), (0, 3, 4, 2)),
    ("YYYXyXyX","YYXYYXyyXYYXyyX"): (5, (0, -1, 1, 2), (1, 1, 3, -1)),
    ("YYYYYXXX","YYYXyyxxyyxxyyX"): (5, (0, -1, 1, 1), (0, 1, 4, 2)),
    ("YYYYYYYYYYYXXXX","YXXXYxYx"): (11, (0, -1, 1, 0), (1, 1, 0, 1)),
    ("YYYXXyxxxyXX","YXYxxyXXyxx"): (7, (0, -1, 1, 2), (0, 3, 2, 1)),
    ("YYYXyyXXyyX","YYxYYxyxyxyx"): (5, (0, -1, 1, 2), (1, 4, 1, 0)),
    ("YYYYYXXX","YYXXYYXXYYXXYYx"): (5, (0, -1, 1, 1), (0, 1, 4, 2)),
    ("YYYYXXXYXXX","YYYXXyxxxyXX"): (5, (0, -1, 1, 1), (1, 2, 0, 1)),
    ("YYYXyxxyXYYYXyxyX","YXyXYx"): (13, (0, -1, 1, 2), (0, 3, 4, 2)),
    ("YYYYXXYXX","YYYXyxxyXyxxyX"): (5, (0, -1, 1, 0), (0, 1, 4, 2)),
    ("YYYXyxxyXYYXyxxyX","YXyXYx"): (13, (0, -1, 1, 2), (0, 3, 4, 2)),
    ("YYYXyxxyX","YXYxyXyxYxyXyx"): (7, (0, -1, 1, 3), (0, 1, 6, 1)),
    ("YYXYxxYXYxxYX","YXYXYxYxYx"): (5, (0, -1, 1, 0), (0, 1, 4, 2)),
    ("YYYYYYYXXyyXX","YYXXXXXYYxx"): (7, (0, -1, 1, 2), (0, 1, 6, 1)),
    ("YYYYXyXYYYXyX","YXXYxYXXXYx"): (7, (0, -1, 1, 2), (1, 1, 6, 0)),
    ("YYYYYYYXXXX","YYYYXYYYYXyyyX"): (7,(0,-1,1,0),(0,1,6,2)),
    ("YYYYYYYYYYYYYXXX","YXYXYXYxx"): (13,(0,-1,1,1),(0,12,1,2)),
    ("YYYYYYYYYYYYXyXyX","YXXXYxYx"): (13,(0,-1,1,0),(0,3,4,2)),
    ("YYYXYYYxyyyx","YYYXyyXYYYxxx"): (17,(0,-1,1,2),(0,3,11,2)),
    ("YYYYYYYYYYYYYXXXX","YXXXYxYx"): (13,(0,-1,1,0),(0,3,4,2)),
    ("YYYYXXXyXyXXX","YXXXyXXXYxxx"): (17,(0,-1,1,2),(1,6,0,1)),
    ("YYYYXXXyxyXXX","YXXXyXXXYxxx"): (19,(0,-1,1,2),(1,13,0,1)),
    ("YYYXXyxxxyXX","YXYXYxxyXXyxx"): (5,(0,-1,1,1),(1,2,0,1)),
    ("YYYXXYxxxYXX","YXXYxxyXyXyxx"): (17,(0,-1,1,7),(5,9,5,16)),
    ("YYYYYYYXXXXX","YXXYXXYXXYxxx"): (29,(0,-1,1,5),(0,7,4,3)),
    ("YYYYXXXYXYXXX","YYYXXyxxxyXX"): (17,(0,-1,1,7),(0,3,11,3)),
    ("YYYYXXX","YXXYXXYxYXXYxYXXYx"): (7,(0,-1,1,1),(0,1,6,0)),
    ("YYYXXYxxxYXX","YYXXYxYxYxYXX"): (17,(0,-1,1,7),(5,9,5,16)),
    ("YYYYXXYXYXX","YYYXyxxyXyxxyX"): (17,(0,-1,1,2),(1,13,4,2)),
    ("YYYYYYYXXXX","YXXXYxYXXXYxYx"): (29,(0,-1,1,0),(1,12,17,2)),
    ("YYYYXyxyX","YXYXYxYXXYxYXXYx"): (17,(0,-1,1,5),(0,2,8,2)),
    ("YYYXYxxxYX","YXYxyXXyxYXYxyx"): (17,(0,-1,1,3),(2,2,10,2)),
    ("YYYXyxxxyX","YYXyxYxyXyxYxyX"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYXYxxYXYxxYX","YYXYxYxYxYX"): (17,(0,-1,1,2),(1,9,4,3)),
    ("YYYYXyxyX","YXXYxYXXYxYXyXYx"): (19,(0,-1,1,5),(1,18,0,1)),
    ("YYYXyxyX","YXXYxYXyXYxYXyXYx"): (17,(0,-1,1,4),(0,5,10,2)),
    ("YYYYYYYXyyX","YYXXYYxYYXXXYYx"): (7,(0,-1,1,2),(0,6,1,1)),
    ("YYYXyyxYYxyyX","YYXXYYxyyXyyx"): (7,(0,-1,1,3),(0,6,1,2)),
    ("YYYYYXyyX","YYXXXYYxYYXXXXYYx"): (7,(0,-1,1,1),(1,4,0,1)),
    ("YYYYXXyxxxyXX","YXYXYxxyXXyxx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYXXYxxxYXX","YXXYxxyXyXyxx"): (13,(0,-1,1,2),(4,5,4,2)),
    ("YYYXyXYxyyxYXyX","YYXYYXyXXyX"): (17,(0,-1,1,1),(0,1,16,7)),
    ("YYXXYYXyXyX","YYXyXYXyXYYxyyx"): (17,(0,-1,1,1),(0,8,2,3)),
    ("YYYYXYxxxYX","YXYxyXXyxYXYxyx"): (13,(0,-1,1,6),(1,6,5,5)),
    ("YYYYXyxxxyX","YXXYxyXyxYxyXyx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYXyxYxyX","YXYxyXyxYXXYxyXyx"): (7,(0,-1,1,2),(0,2,3,3)),
    ("YYYXYYYXXYXX","YYYXXXYYYXyxxyX"): (17,(0,-1,1,2),(0,1,16,7)),
    ("YYYYXXXYXYXYXXX","YYYXXyxxxyXX"): (13,(0,-1,1,2),(1,1,4,5)),
    ("YYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (13,(0,-1,1,6),(2,1,5,3)),
    ("YYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (13,(0,-1,1,2),(0,2,6,2)),
    ("YYXYYXyXYXyX","YYXXYYXXYYXyXyX"): (17,(0,-1,1,8),(0,3,11,3)),
    ("YYYYXYxxYXYxxYX","YYYXYxYxYxYX"): (13,(0,-1,1,5),(1,5,6,5)),
    ("YYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (13,(0,-1,1,2),(1,1,2,3)),
    ("YYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (13,(0,-1,1,1),(1,8,2,4)),
    ("YYYYYYYYYYYYYYXyyyX","YYYXXYYYx"): (17,(0,-1,1,1),(0,10,5,2)),
    ("YYYYYYYYYXyyyyX","YYYYXXXXYYYYx"): (79,(0,-1,1,29),(3,45,23,3)),
    ("YYYYYYYXyyyyX","YYYYXXXXXXYYYYx"): (43,(0,-1,1,8),(1,15,3,3)),
    ("YYYYYXyXYYYYYXyXYYYYXyX","YXXYx"): (17,(0,-1,1,1),(0,4,4,2)),
    ("YYYYYYYYYYYYXyX","YXYxYXYxYXXYx"): (13,(0,-1,1,3),(0,5,5,2)),
    ("YYYYYYYYYYYYXXXyXXX","YXXXXYxxx"): (13,(0,-1,1,3),(0,2,6,2)),
    ("YYYYYYYYXyXyXyX","YXXXXXXYxYxYx"): (7,(0,-1,1,2),(1,1,6,0)),
    ("YYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (7,(0,-1,1,2),(0,1,6,3)),
    ("YYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYXyX","YXXYxYXXYxYXXYxYXXXYx"): (79,(0,-1,1,6),(1,9,3,28)),
    ("YYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (7,(0,-1,1,1),(0,1,6,3)),
    ("YYYYYYXyX","YXYxYXXYxYXXYxYXXYx"): (43,(0,-1,1,4),(1,17,13,7)),
    ("YYYYXyxYXyXYxyX","YXXYxyXYxYXyx"): (11,(0,-1,1,5),(0,7,3,3)),
    ("YYYYYYXyyyxyyyX","YYYYYxyyyXyyyx"): (17,(0,-1,1,3),(0,11,3,2)),
    ("YYYYYYYYYYXyyyxyyyX","YYYXyXYYYx"): (17,(0,-1,1,7),(1,6,0,1)),
    ("YYYYYYYXXX","YYYYXYYYYXyyyxxyyyX"): (7,(0,-1,1,1),(0,6,1,2)),
    ("YYYYYYYXXX","YYYYXyyyxxyyyxxyyyX"): (7,(0,-1,1,1),(0,6,1,2)),
    ("YYYYYYYXXX","YYYXXYYYXXYYYXXYYYx"): (7,(0,-1,1,1),(0,6,1,2)),
    ("YYYYXXYYYYXXYYYYXXX","YYYXYYYXyX"): (7,(0,-1,1,2),(0,2,3,0)),
    ("YYYYYYYYYYYYYYXXX","YXXYxYXXYxYx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYXyXYYYXyXYYYXyXyX","YYXYYXyyX"): (7,(0,-1,1,0),(0,1,6,3)),
    ("YYYYXyyXYYYXyxyXYYYXyyX","YXyXYx"): (17,(0,-1,1,2),(1,1,0,1)),
    ("YYYXyXyX","YYXYYXyyXYYXyyXYYXyyX"): (7,(0,-1,1,1),(0,2,3,3)),
    ("YYYYYYYYYYYYYYXXXXX","YXXYXXYxxx"): (5,(0,-1,1,2),(0,1,4,0)),
    ("YYYYYXXyxxxyXX","YXYXYXYxxyXXyxx"): (5,(0,-1,1,2),(0,1,4,0)),
    ("YYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (13,(0,-1,1,2),(1,4,7,3)),
    ("YYYXXyyxxxyyXX","YYXYYxxyyXXyyxx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (13,(0,-1,1,2),(2,2,8,2)),
    ("YYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (5,(0,-1,1,1),(0,1,4,2)),
    ("YYYYYXyxxxxyX","YXXXYxyXyxYxyXyx"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYXyxxyXYYXyxxyXYYXyxyX","YXyXYx"): (17,(0,-1,1,2),(1,1,0,1)),
    ("YYXyxxyXYYXyxyX","YXyXYxYXyXYxyx"): (5,(0,-1,1,2),(1,4,1,0)),
    ("YYXyxYXyxyXYxyX","YXyXYxyXYxYXyx"): (11,(0,-1,1,3),(2,1,1,1)),
    ("YYYYYYYYYYYYYYYYXyyyX","YYYXXYYYx"): (19,(0,-1,1,1),(0,2,9,2)),
    ("YYYYXYYYYxyyyyx","YYYYXYXYYYYxxxx"): (23,(0,-1,1,2),(1,17,0,1)),
    ("YYYYXYYYYxyyyyx","YYYYXyXYYYYxxxx"): (5,(0,-1,1,2),(1,1,0,1)),
    ("YYYYYYXyXYYYYYXyXYYYYYXyX","YXXYx"): (19,(0,-1,1,1),(1,1,0,1)),
    ("YYYYYYYYYYYYYYXyX","YXYxYXYxYXXYx"): (7,(0,-1,1,2),(1,1,6,0)),
    ("YYYYYYYYYYXXXXXXX","YXXXYXXXYxxxx"): (7,(0,-1,1,2),(0,1,6,0)),
    ("YYYYYYYYXXyyyXX","YYYXXXXXXXYYYxx"): (11,(0,-1,1,1),(1,7,0,1)),
    ("YYYYYYYYYYYYYYXXXyXXX","YXXXXYxxx"): (7,(0,-1,1,2),(1,2,3,0)),
    ("YYYYYYYYYYXXX","YXXYxYXXYxYXXYxYx"): (7,(0,-1,1,1),(0,1,6,0)),
    ("YYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (13,(0,-1,1,1),(6,12,0,11)),
    ("YYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYYYYXyxYXyXYxyX","YXXYxyXYxYXyx"): (7,(0,-1,1,3),(1,2,3,0)),
    ("YYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (5,(0,-1,1,1),(1,2,0,1)),
    ("YYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (13,(0,-1,1,5),(0,3,4,4)),
    ("YYYYXyXYYYXyX","YXXYxYXXXYxYXXXYx"): (11,(0,-1,1,2),(1,1,10,0)),
    ("YYYYXyxyX","YXYXYxYXXYxYXXYxYXXYx"): (23,(0,-1,1,5),(0,7,13,2)),
    ("YYYYXyxyX","YXXYxYXXYxYXXYxYXyXYx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYXyyyxyyyX","YYYYYYxyyyXyyyx"): (19,(0,-1,1,3),(0,14,4,2)),
    ("YYYYYYYYYYYYXyyyxyyyX","YYYXyXYYYx"): (19,(0,-1,1,5),(0,8,7,2)),
    ("YYYYYYYYXyyyxyyyX","YYYYYxyyyXyyyx"): (19,(0,-1,1,9),(1,13,0,1)),
    ("YYYYYXyyyxxxyyyX","YYYXyyyXYYYxyyx"): (7,(0,-1,1,3),(1,1,1,2)),
    ("YYYYYYYYYYYYYYYYXXX","YXXYxYXXYxYx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYYXyxyXYYYYXyyXYYYYXyyX","YXyXYx"): (19,(0,-1,1,2),(0,7,8,2)),
    ("YYYXyyxxyyX","YYXyyXYYxYYXyyXYYxyx"): (5,(0,-1,1,1),(0,2,2,2)),
    ("YYYYYYYYYYYYYYYYXXXXX","YXXYXXYxxx"): (5,(0,-1,1,2),(0,1,4,0)),
    ("YYYYYYYYYYYXXX","YXXYxYXXYxYXXYxYx"): (43,(0,-1,1,1),(0,2,21,4)),
    ("YYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (13,(0,-1,1,1),(3,2,9,2)),
    ("YYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYYYYYXXXXXXX","YXXXYXXXYxxxx"): (43,(0,-1,1,8),(0,3,14,4)),
    ("YYYYYXXyyxxxyyXX","YYXYYxxyyXXyyxx"): (17,(0,-1,1,1),(1,6,6,3)),
    ("YYYXyxxyXYYXyxxyXYYYXyxyX","YXyXYx"): (19,(0,-1,1,2),(0,7,8,2)),
    ("YYYYXyxYXyxyXYxyX","YXyXYxyXYxYXyx"): (7,(0,-1,1,1),(3,6,0,5)),
    ("YYYXyxYXyxyXYxyX","YYxyXYxyXyxYXyx"): (7,(0,-1,1,3),(0,3,2,1)),
    ("YYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (13,(0,-1,1,6),(0,3,4,5)),
    ("YYYXyxxyXYYXyxxyXYYXyxxyX","YXyXYx"): (19,(0,-1,1,2),(0,7,8,2)),
    ("YYYXyxxyXYYXyxxyX","YXYxyXyxYxyXyx"): (17,(0,-1,1,6),(0,4,4,3)),
    ("YYYXyxxyX","YXYxyXyxYXYxyXyxYxyXyx"): (7,(0,-1,1,1),(0,3,2,3)),
    ("YYYXyxYXyxxyXYxyX","YXyXYxyXYxYXyx"): (7,(0,-1,1,1),(3,6,0,5)),
    ("YYYYYYYYYYYYYYYYYXXyyXX","YYXXXYYxx"): (19,(0,-1,1,4),(0,2,9,2)),
    ("YYYYYYYYYXyXYYYYYYYYXyX","YXYxYXXYx"): (19,(0,-1,1,4),(1,4,0,1)),
    ("YYYYXXXYYYXYYYXXX","YYYXyXYYYXyxxyX"): (11,(0,-1,1,5),(0,10,1,4)),
    ("YYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (7,(0,-1,1,1),(0,1,6,3)),
    ("YYYYXYxxxYxxxYX","YXYxxxxYXYxyXXXyx"): (5,(0,-1,1,2),(0,1,4,0)),
    ("YYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (7,(0,-1,1,1),(0,1,6,3)),
    ("YYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (7,(0,-1,1,2),(0,1,6,3)),
    ("YYYXXYYYXXYYxxxYYXX","YYXXYXXYYxYYx"): (11,(0,-1,1,2),(3,4,4,2)),
    ("YYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (7,(0,-1,1,2),(0,2,3,3)),
    ("YYYYXXYxYxYXX","YXYxYXYxYXXyxxyXXYx"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYYYYYYYYYYXXXXX","YYYXXXYYYXXXYYYxx"): (11,(0,-1,1,3),(0,7,3,2)),
    ("YYYYYXXXYYYXYYYXXX","YYYXyyxxyyxxyyX"): (11,(0,-1,1,5),(1,5,0,1)),
    ("YYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (13,(0,-1,1,1),(1,7,0,1)),
    ("YYYYXXyyyXyyyXX","YYYXYYYxxyxxyxxyxx"): (19,(0,-1,1,9),(0,1,18,3)),
    ("YYYYYYYXXXYxYXXX","YYYYYYXyXyxxxyXyX"): (11,(0,-1,1,2),(0,3,7,2)),
    ("YYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (13,(0,-1,1,3),(1,11,0,1)),
    ("YYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYXYYxxxYYXYYxxxYYX","YYXYXYYxxYYxx"): (11,(0,-1,1,4),(4,7,2,1)),
    ("YYYYXXXYYYYXyX","YYYXyxxyXyxxyXyxxyX"): (19,(0,-1,1,5),(1,5,5,7)),
    ("YYYYXyxyXYYYXyxyX","YXXYxYXXYxYXyXYx"): (5,(0,-1,1,2),(0,1,4,2)),
    ("YYYYXXXYYYYXXXYYYXXX","YXXYXXYxYXXYx"): (11,(0,-1,1,1),(0,2,5,2)),
    ("YYYYYYYXXXyyxyyXXX","YYXXXyyXXXYYxxx"): (5,(0,-1,1,2),(1,1,0,1)),
    ("YYYYYXyXyxxxxyXyX","YXXXYxYxyXyXyxYx"): (5,(0,-1,1,2),(0,1,4,0)),
    ("YYYYYXyxxyXyxxyX","YXYXYXYxyXyxxyXyx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYXYYXYxxyxxYX","YXYXXYXYxYxYxYxYxYx"): (11,(0,-1,1,2),(0,1,10,1)),
    ("YYYYYYYYYYYYXyyyyyX","YYYYYXXXXYYYYYx"): (101,(0,-1,1,22),(2,31,62,2)),
    ("YYYYYYYYYYYYYYYYYXyyX","YYXYYxYYXXYYx"): (19,(0,-1,1,4),(0,18,1,2)),
    ("YYYYYYYYYYYYYYYYYYYXXyyXX","YYXXXYYxx"): (5,(0,-1,1,2),(1,4,1,0)),
    ("YYYYXyyyxYYYxyyyX","YYYXXYYYxyyyXyyyx"): (7,(0,-1,1,2),(1,2,4,2)),
    ("YYYYYYYYYYXyXYYYYYYYYYXyX","YXYxYXXYx"): (5,(0,-1,1,2),(0,2,2,1)),
    ("YYYYYYYYXXXXXyXXXXX","YXXXXXXXXYxxxxx"): (13,(0,-1,1,2),(1,2,6,0)),
    ("YYYYYYYXyyyXYYYYXyyyX","YYYXXXXXXYYYx"): (5,(0,-1,1,2),(1,4,1,0)),
    ("YYYYYYYYXyyyX","YYYXXXYYYxYYYXXXXYYYx"): (11,(0,-1,1,1),(0,5,2,2)),
    ("YYYYYXyyxxyyX","YYXYYxyyXyyxYYxyyXyyx"): (17,(0,-1,1,6),(2,3,1,2)),
    ("YYYYYYYYXXXXXXX","YYYYYXXYYYYYXXyyyXX"): (7,(0,-1,1,2),(1,3,4,6)),
    ("YYYYYYYYYXXyXXYYYYYYYYXXyXX","YXXXYxx"): (19,(0,-1,1,4),(0,4,14,2)),
    ("YYYYYYXXyXX","YXXXYxxYXXXYxxYXXXXXYxx"): (5,(0,-1,1,0),(0,1,4,2)),
    ("YYYYYYYXyyX","YYXXYYxYYXXXYYxYYXXXYYx"): (11,(0,-1,1,2),(0,10,1,1)),
    ("YYYYXXyyyXyyyXyyyXX","YYYXYYYxxyxxyxx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYXXyxxxyXXYYXXyxxxyXX","YXYxxyXXyxx"): (17,(0,-1,1,1),(3,8,2,0)),
    ("YYYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (13,(0,-1,1,1),(1,8,2,4)),
    ("YYYYYYYXXXYxxYXXX","YYYYYYXXyxyxyxyXX"): (7,(0,-1,1,2),(0,2,3,3)),
    ("YYYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (13,(0,-1,1,6),(2,1,5,3)),
    ("YYYYXXXYYYXXX","YXXYXXYxYXXYXXYxYXXYx"): (7,(0,-1,1,1),(1,1,0,1)),
    ("YYYYXXyxyxyxyXX","YYYXXyxxxyXXyxxxyXX"): (11,(0,-1,1,1),(2,2,6,1)),
    ("YYYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (5,(0,-1,1,1),(0,1,4,2)),
    ("YYYYXXXYxYXXX","YYYXyXYYYXyXYYYXyxxyX"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYXXyXyXyXyXX","YYYYYXXyxyXXyxyXX"): (7,(0,-1,1,3),(0,1,6,3)),
    ("YYYYYYXYxxxYxxxYX","YXYxxxxYXYxyXXXyx"): (5,(0,-1,1,2),(0,1,4,0)),
    ("YYYYXyX","YXXYxYXXYxYXXXYxYXXYxYXXXYx"): (101,(0,-1,1,4),(0,10,10,22)),
    ("YYYYYYYYXyX","YXYxYXXYxYXYxYXXYxYXXYx"): (13,(0,-1,1,2),(0,5,5,1)),
    ("YYYYXyxyXYYYXyxyX","YXXYxYXyXYxYXyXYx"): (37,(0,-1,1,14),(1,1,0,1)),
    ("YYYYYXXXYxxYXXX","YYYYXXyxyxyxyxyxyXX"): (7,(0,-1,1,2),(1,2,0,1)),
    ("YYYYYYYXXXyyxxyyXXX","YYXXXyyXXXYYxxx"): (37,(0,-1,1,2),(1,31,0,1)),
    ("YYYXXyyxxYYxxyyXX","YYXXXYYxxyyXXyyxx"): (11,(0,-1,1,2),(3,2,8,2)),
    ("YYYYXXyXyXyXyXyXyXX","YYYXXyxyXXyxyXX"): (7,(0,-1,1,3),(1,6,0,1)),
    ("YYYYYYXXYxYxYXX","YXYxYXYxYXXyxxyXXYx"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYXyxYXyxYxyXYxyX","YXXYxyXYxyXyxYXyx"): (13,(0,-1,1,3),(1,5,8,2)),
    ("YYXyxYxyX","YXYxyXyxYXYxyXyxYXXYxyXyx"): (7,(0,-1,1,3),(0,6,1,2)),
    ("YYXyxYxyXYXyxYxyX","YXYxyXyxYXXYxyXyx"): (11,(0,-1,1,1),(1,7,0,1)),
    ("YYYYYYYYYXXXXX","YYYYYxyyyyxyyyyxyyyyx"): (5,(0,-1,1,2),(0,4,1,1)),
    ("YYYYYXYYYYYxyyyyyx","YYYYYXYXYYYYYxxxx"): (29,(0,-1,1,2),(1,23,0,1)),
    ("YYYYYXYYYYYxyyyyyx","YYYYYXyXYYYYYxxxx"): (31,(0,-1,1,2),(1,6,0,1)),
    ("YYYYYYYYYYYYYYYYYYYXXXX","YXYXYXYXYxxx"): (19,(0,-1,1,0),(1,4,0,1)),
    ("YYYYYXyyyxxxxyyyX","YYYXyyyXYYYxyyxyyx"): (5,(0,-1,1,1),(0,1,4,2)),
    ("YYYYYYYYYYYYYYYYYYYXXXXX","YXXXXYxYxYx"): (19,(0,-1,1,4),(1,4,0,1)),
    ("YYYYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (37,(0,-1,1,16),(1,10,19,6)),
    ("YYYYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYYYYYYYYYYYXXXXX","YYXXYYXXYYXXYYxxx"): (79,(0,-1,1,29),(0,29,49,6)),
    ("YYYYYXXXX","YXXXYxYXXXYxYXXXYxYXXXYxYx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (5,(0,-1,1,1),(1,2,0,1)),
    ("YYYYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (37,(0,-1,1,4),(0,2,18,7)),
    ("YYYYXyXYYYYXyxyX","YYYXyxxyXyxxyXyxxyX"): (5,(0,-1,1,2),(1,4,1,0)),
    ("YYYYYYYXyxyXyxyX","YXYxYXXYxYXYxYXyXYx"): (19,(0,-1,1,2),(0,2,9,2)),
    ("YYYYXXyyyxyyyXX","YYYXXXYYYxxyxxyxxyxx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYYYYYXXyXXyxyXXyXX","YXXyXXyXXYxxYxx"): (19,(0,-1,1,2),(0,8,7,2)),
    ("YYYYYYYXXXXYYYYYYXXXX","YXXXYxYXXXYxYx"): (79,(0,-1,1,0),(1,7,57,5)),
    ("YYYYXyxyX","YXYXYxYXXYxYXXYxYXXYxYXXYx"): (29,(0,-1,1,5),(1,28,0,1)),
    ("YYYYXyxxxyX","YXXYxyXyxYXXYxyXyxYxyXyx"): (5,(0,-1,1,2),(0,2,2,1)),
    ("YYYYXyxyX","YXXYxYXXYxYXXYxYXXYxYXyXYx"): (31,(0,-1,1,5),(0,12,18,2)),
    ("YYYYYYYYYYYYYYYYYYYXyyyyX","YYYYXXYYYYx"): (23,(0,-1,1,1),(1,6,0,1)),
    ("YYYYYYYYYYYYYYYYYYYXyyX","YYXYYxYYXXYYx"): (5,(0,-1,1,2),(0,4,1,1)),
    ("YYYYYYYXXXXXX","YYYYXYYYYXyyyXYYYYXyyyX"): (29,(0,-1,1,0),(0,4,7,3)),
    ("YYYYYXyXYYYYYXyXYYYYYXyXYYYYXyX","YXXYx"): (23,(0,-1,1,1),(1,1,0,1)),
    ("YYYYYYYYYYYYYYYYXyX","YXYxYXYxYXYxYXXYx"): (17,(0,-1,1,1),(0,4,4,2)),
    ("YYYYYYYYYYYYYXXXX","YYXXXYYxYYXXXYYxYYx"): (79,(0,-1,1,0),(0,8,69,6)),
    ("YYYYYYYYYYXXyXXYYYYYYYYYXXyXX","YXXXYxx"): (5,(0,-1,1,2),(0,1,4,1)),
    ("YYYYYYXXXXX","YXXXYXXXYxxYXXXYxxYXXXYxx"): (29,(0,-1,1,5),(0,3,19,0)),
    ("YYYYYYXXXyxyXXX","YXXXXYxxxYXXXyXXXYxxx"): (7,(0,-1,1,3),(0,1,6,2)),
    ("YYYYYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (7,(0,-1,1,1),(0,1,6,3)),
    ("YYYYYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (7,(0,-1,1,2),(0,2,3,3)),
    ("YYYXYYxxYYxxYYX","YYXYYxxxYYXYYxyyXXyyx"): (5,(0,-1,1,0),(0,1,4,1)),
    ("YYYXXYYxYYxYYXX","YYXYYxYYXXyyxxyyXXYYx"): (5,(0,-1,1,2),(0,1,4,1)),
    ("YYYYYYXXyxyXX","YXXXYxxYXXXYxxYXXyXXYxx"): (7,(0,-1,1,1),(1,5,0,1)),
    ("YYYYXXYxxyXyXyxxYXX","YXXYxxyXXYxYXXyxx"): (17,(0,-1,1,3),(0,10,5,3)),
    ("YYYXyXYxyyxYXyX","YYXYYXyXXyXYYXYYXyXyX"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYYYYYYXyxyXyxyX","YXYxYXXYxYXYxYXyXYx"): (5,(0,-1,1,0),(0,1,4,1)),
    ("YYXYYXyXyXYYXXYYXyXyX","YYXyXYXyXYYxyyx"): (5,(0,-1,1,1),(1,2,0,1)),
    ("YYYYYYYXXXXXYYYYYYXXXXX","YXXYXXYXXYxxx"): (79,(0,-1,1,29),(0,21,15,6)),
    ("YYYYYYYYYYXXXyyyXXX","YYYXXXXXXXXYYYxxx"): (131,(0,-1,1,10),(1,28,47,7)),
    ("YYYYYYYYYYYYYYYYXXXXyXXXX","YXXXXXYxxxx"): (17,(0,-1,1,1),(0,4,4,2)),
    ("YYYYYYYYYYXyXyXyXyX","YXXXXXXXXYxYxYxYx"): (11,(0,-1,1,1),(0,2,5,2)),
    ("YYYYYYYYXXyXXyxyXXyXX","YXXyXXyXXYxxYxx"): (5,(0,-1,1,1),(0,1,4,1)),
    ("YYYXYYXXyxyyxyXXYYX","YYXYxxYXYYXXyXyXX"): (5,(0,-1,1,2),(1,4,1,0)),
    ("YYYYXyXYYYXyXYYYXyX","YXXYxYXXXYxYXXXYx"): (131,(0,-1,1,10),(3,49,19,5)),
    ("YYYXyXYYXyxxyXYYXyX","YYXyXYxYXXXYxYXyX"): (5,(0,-1,1,1),(0,4,1,2)),
    ("YYYYXYxyXyXyxYX","YXYxyXYxYXyxYXYxyXXyx"): (17,(0,-1,1,8),(0,5,10,3)),
    ("YYYYYYYYXyyyyxyyyyX","YYYYYYYxyyyyXyyyyx"): (23,(0,-1,1,3),(0,2,11,2)),
    ("YYYYYYYYYYYYYYXyyyyxyyyyX","YYYYXyXYYYYx"): (23,(0,-1,1,7),(1,6,0,1)),
    ("YYYYYYYYYYYYYYYYYYYYYXXXX","YXYXYXYXYxxx"): (5,(0,-1,1,0),(0,1,4,1)),
    ("YYYYYYYYYYYXXX","YYYXXYYYXXYYYxYYYXXYYYx"): (11,(0,-1,1,1),(0,1,10,2)),
    ("YYYYYYYYYYYYYYYYYYYYYXXXXX","YXXXXYxYxYx"): (5,(0,-1,1,2),(0,2,2,1)),
    ("YYYYYXyyyyXXXyyyyX","YYYYxxYYYYxyxyxyxyx"): (13,(0,-1,1,6),(0,2,6,4)),
    ("YYYYYYYXyyxyyX","YYXXYYxYYXXYYxYYXyyXYYx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYYXyyXYYYYXyyXYYYXyxyXYYYXyyX","YXyXYx"): (23,(0,-1,1,2),(1,1,0,1)),
    ("YYYYYYXyyyXYxYXYxYXyyyX","YYYYYXyxyXyxyX"): (19,(0,-1,1,5),(0,14,4,2)),
    ("YYYYYXYXYYYYYXXXXX","YYYYYXyyyyxxxxyyyyX"): (13,(0,-1,1,6),(0,2,6,4)),
    ("YYYYYYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (13,(0,-1,1,1),(1,6,0,1)),
    ("YYYYYYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (17,(0,-1,1,3),(0,1,16,4)),
    ("YYYYYXXXYYYYYXXXXYYYYYXXXX","YYYXYYYXyyX"): (11,(0,-1,1,2),(0,3,7,3)),
    ("YYYYYYYXXXXYYYxYYYXXXX","YYYYXyyyxxxyyyX"): (19,(0,-1,1,8),(1,1,1,2)),
    ("YYYYYYYYYXXXXXXX","YXXXXXYxxYXXXXXYxxYxx"): (29,(0,-1,1,3),(0,2,14,1)),
    ("YYYYYXXyyyxxxyyyXX","YYYXYYYxxyyyXXyyyxx"): (13,(0,-1,1,4),(0,1,12,6)),
    ("YYYYYYYYYYYYYYYYXXyxyXX","YXYXYxxYXXXYxx"): (31,(0,-1,1,14),(1,10,19,5)),
    ("YYYYYYYYYYYYYYYYXXyXyXX","YXYxxYXXyXXYxx"): (31,(0,-1,1,5),(0,6,5,6)),
    ("YYYYXXXyxyXXXYYYXXXyxyXXX","YXXXyXXXYxxx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYYYYXyXyyxyxyxyxyxyyXyX","YYXyXyXYYxYx"): (19,(0,-1,1,1),(1,16,0,1)),
    ("YYYYYXXyyyxxxyyyXX","YYYXXyyyXXYYYxxyyxx"): (13,(0,-1,1,4),(0,1,12,6)),
    ("YYYYYYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (17,(0,-1,1,7),(5,9,5,16)),
    ("YYYYYYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (13,(0,-1,1,3),(0,3,4,2)),
    ("YYXYYXYYXYYxyx","YYXXYYxYYXXYYxYYXXYYxYx"): (19,(0,-1,1,5),(0,7,8,9)),
    ("YYYYYYYYYYYYYXXXXX","YXYXYXYXYXYXYXYxxxx"): (79,(0,-1,1,29),(0,6,13,6)),
    ("YYYYYYYYYXXXXX","YXXYXXYXXYxxxYXXYXXYxxx"): (29,(0,-1,1,5),(0,2,14,1)),
    ("YYYYYYYYYYYYXyXyXyXyX","YXXXXXXXYxYxYxYx"): (79,(0,-1,1,0),(1,7,57,5)),
    ("YYYYYYYYYYYYXXXXXXX","YXXYXXYXXYXXYxxxxx"): (29,(0,-1,1,3),(0,1,28,0)),
    ("YYYYYYXXyxyxyxyXX","YXYXYxxyXXyxxxyXXyxx"): (5,(0,-1,1,2),(0,4,1,1)),
    ("YYYYYYXyxxxyXyxxxyX","YXXYXXYxyXyxxxyXyx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYYYYYYYYYYYXXXXXXXX","YXXXXXXXYxYxYxYx"): (79,(0,-1,1,0),(1,7,57,5)),
    ("YYYYYYYYYYYYXXXXX","YXXXXYxYxYXXXXYxYxYx"): (29,(0,-1,1,5),(0,4,7,0)),
    ("YYYYYYYXyxxyxxyxxyX","YXXYXXYxyXyxxxyXyx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYYYXXYXYXX","YYYYXyxxyXyxxyXyxxyXyxxyX"): (13,(0,-1,1,3),(0,4,3,6)),
    ("YYYYYYYXXyxyxyxyXX","YXYXYxYXYXYxxyXXyxx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYYYYXyXyxxxyXyX","YXXYxYXXYxYxyXyXyxYx"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYXyxxyXYYXyxxyXYYXyxxyXYYXyxyX","YXyXYx"): (23,(0,-1,1,2),(1,1,0,1)),
    ("YYYXYxxYXYxxYXYxxYXYxxYX","YYXYxYxYxYxYX"): (13,(0,-1,1,3),(1,1,4,5)),
    ("YYXyxxyXYYXyxxyXYYXyxyX","YXyXYxYXyXYxyx"): (13,(0,-1,1,3),(1,9,0,1)),
    ("YYXyxxyXYYXyxyX","YXyXYxYXyXYxyxYXyXYxyx"): (13,(0,-1,1,1),(1,9,0,1)),
    ("YYYYYYYYYYYYYYYYYYYYYXyyyyX","YYYYXXYYYYx"): (5,(0,-1,1,1),(0,4,1,2)),
    ("YYYYYYYYYYYXyyyyyyX","YYYYYYXXXXXXYYYYYYx"): (239,(0,-1,1,6),(0,119,2,37)),
    ("YYYYYYYYYYYYYYYYYYYYYYYXXXX","YYXXXYYxYYx"): (23,(0,-1,1,0),(0,3,15,2)),
    ("YYYYYYYYYYYXXXXXXXX","YYYYYYxyyyyyxyyyyyx"): (11,(0,-1,1,0),(0,1,10,2)),
    ("YYYYYYYYYYYYXXXYYYYYYYYYYYXXX","YXYXYXYxx"): (23,(0,-1,1,1),(0,22,1,2)),
    ("YYYYYYYYYYYYYYYXXyyyyXX","YYYYXXXXXYYYYxx"): (113,(0,-1,1,9),(0,54,23,3)),
    ("YYYYYYXyXYYYYYXyXYYYYYXyXYYYYYXyX","YXXYx"): (5,(0,-1,1,1),(0,2,2,2)),
    ("YYYYYYYYYYYYYYYYYYXyX","YXYxYXYxYXYxYXXYx"): (19,(0,-1,1,1),(1,1,0,1)),
    ("YYYYXXXyXXXYxxxYXXXyXXX","YYYXXXyxxxxyXXX"): (5,(0,-1,1,2),(0,2,2,1)),
    ("YYYYYYYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (13,(0,-1,1,1),(5,10,2,12)),
    ("YYYXyyxYYxyyX","YYXYYxyyXyyxYYXXYYxyyXyyx"): (11,(0,-1,1,1),(0,2,5,2)),
    ("YYYYYYYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (13,(0,-1,1,5),(1,1,2,3)),
    ("YYYYYYYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYYXyXYYYYXyXYYYYXyXYYYXyX","YXXYxYXXXYx"): (113,(0,-1,1,9),(0,15,15,3)),
    ("YYYYYYYXyXYYYYYYXyX","YXYxYXXYxYXXYxYXXYx"): (11,(0,-1,1,2),(1,1,10,0)),
    ("YYXYYxyxYYXYYxyxYYXXYYxyx","YYXyyXYYxYxYx"): (5,(0,-1,1,2),(1,1,0,1)),
    ("YYYYYYYYYYYYYYYYYYXXXXyXXXX","YXXXXXYxxxx"): (19,(0,-1,1,1),(1,1,0,1)),
    ("YYYXYYYXYYYXXyXXyXX","YYYXXyXXYYXXyXXYYYx"): (17,(0,-1,1,8),(4,3,1,1)),
    ("YYYYYYYXXXYxYXXYxYXXX","YYYYYYXyXyxxxyXyX"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYYYYYXXYxxyXyXyxxYXX","YXXYxxyXXYxYXXyxx"): (11,(0,-1,1,4),(1,9,0,1)),
    ("YYYXYYYXYxxyyxxYX","YYXYxYxYxYxYxYxYXYYXX"): (5,(0,-1,1,2),(0,2,2,1)),
    ("YYYYYYXYxyXyXyxYX","YXYxyXYxYXyxYXYxyXXyx"): (11,(0,-1,1,2),(1,8,0,1)),
    ("YYYYYYYYYYYYYXXXXyyXXXX","YYXXXXXXXYYxxxx"): (11,(0,-1,1,2),(0,3,7,1)),
    ("YYYYXXYXXYxYXXYXX","YYYXXXYYYXXXYYYXyxxyX"): (17,(0,-1,1,5),(1,12,3,3)),
    ("YYYYYYYYXXX","YXXYxYXXYxYXXYxYXXYxYXXYxYx"): (11,(0,-1,1,1),(0,1,10,0)),
    ("YYYYYYXyX","YXYxYXXYxYXXYxYXXYxYXXYxYXXYx"): (239,(0,-1,1,37),(4,59,150,2)),
    ("YYYYYYYYYXyyyyxyyyyX","YYYYYYYYxyyyyXyyyyx"): (5,(0,-1,1,2),(1,1,0,1)),
    ("YYYYYYYYYYYYYYYYXyyyyxyyyyX","YYYYXyXYYYYx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYYYYXyyyyxyyyyX","YYYYYYYxyyyyXyyyyx"): (5,(0,-1,1,1),(0,2,2,2)),
    ("YYYYYYYYYYYYYYYYYYYYYYYXXX","YYXYYXYYXYYxx"): (23,(0,-1,1,1),(0,4,17,2)),
    ("YYYYYYYYYYYYYYYYYYYYYYXyXyX","YYXYXYXYYxYx"): (23,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYXyyyyxxxyyyyX","YYYYXyyyyXYYYYxyyyx"): (23,(0,-1,1,5),(1,16,6,5)),
    ("YYYYYYYYXXXYYYYYYYYXXXX","YYYYYXYYYYYXyyyX"): (7,(0,-1,1,2),(0,2,3,0)),
    ("YYYYYYYYYYYYYXyyyXyyyX","YYYXXXXXXYYYxYYYx"): (7,(0,-1,1,2),(0,2,3,0)),
    ("YYYYYYYYYYYYYYYYYYYYXXX","YXYXYXYxxYXYXYxx"): (7,(0,-1,1,1),(0,1,6,0)),
    ("YYYYYYYYYYYXXXXYYYYYYYYYYYXyXyX","YXXXYxYx"): (23,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYYYYYYYYYYYYYXyXyX","YXXYxYxYXXXYxYx"): (7,(0,-1,1,2),(0,2,3,0)),
    ("YYYYYYYYYXyyxyyX","YYXYYXYYxYYXXYYxYYXXYYx"): (37,(0,-1,1,13),(1,19,0,1)),
    ("YYYYYYYXyyxyyX","YYXXYYxYYXyyXYYxYYXyyXYYx"): (37,(0,-1,1,14),(0,9,4,2)),
    ("YYYYXyxyXYYYYXyyXYYYYXyyXYYYYXyyX","YXyXYx"): (5,(0,-1,1,2),(1,1,0,1)),
    ("YYYYYYYYXyyxyyX","YYXYXYYxYYXyXYYxYYXyXYYx"): (37,(0,-1,1,5),(1,18,0,1)),
    ("YYYYYYXyyyyXYxYXYxYXyyyyX","YYYYYXyxyXyxyX"): (5,(0,-1,1,0),(0,1,4,1)),
    ("YYYYYYYYYYYYXXXXYYYYYYYYYYYXXXX","YXXXYxYx"): (23,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYXXXYYYxYYYXXX","YYYYXyyyxxyyyxxyyyX"): (5,(0,-1,1,2),(1,1,0,1)),
    ("YYYYYYYYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (13,(0,-1,1,6),(1,6,5,5)),
    ("YYYYYYYYYYXyyyXyyyX","YYYXXXXXXXXXYYYxYYYx"): (13,(0,-1,1,0),(0,2,6,2)),
    ("YYYYYYXXXYYYYYYXXyXX","YYYYYXXYYYYYXXyxyXX"): (11,(0,-1,1,4),(0,1,10,2)),
    ("YYYYYYYXXyyyxxxyyyXX","YYYXYYYxxyyyXXyyyxx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYYYYYYYYYYYYXXyxyXX","YXYXYxxYXXXYxx"): (7,(0,-1,1,2),(1,2,0,1)),
    ("YYYYYYYYYYYYYYYYYYXXyXyXX","YXYxxYXXyXXYxx"): (7,(0,-1,1,3),(1,6,0,1)),
    ("YYYYXXXyxxyXXXYYYXXXyxxyXXX","YXXXyXXXYxxx"): (37,(0,-1,1,2),(0,7,21,2)),
    ("YYYYYYYYXyXyyxyxyxyxyxyyXyX","YYXyXyXYYxYx"): (5,(0,-1,1,2),(0,1,4,1)),
    ("YYYYYYYYYYYYYYYYYXXXXX","YXYXYXYXYXYXYxxxx"): (239,(0,-1,1,15),(0,37,155,37)),
    ("YYYYYYYYYYYYYYYYYYYXXyXXyXX","YXXXXXYxxYxx"): (7,(0,-1,1,2),(1,3,4,6)),
    ("YYYYYYYYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (13,(0,-1,1,2),(1,1,4,5)),
    ("YYYYYYYYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (5,(0,-1,1,1),(0,1,4,2)),
    ("YYYYXXXyXyXXXYYYYXXXyxxyXXX","YXXXyXXXYxxx"): (37,(0,-1,1,2),(0,7,21,2)),
    ("YYYXYYYxyxxyxxyx","YYYXYXyyXyyXyyXyyXyyXYX"): (19,(0,-1,1,4),(0,3,6,7)),
    ("YYYYYYXXXYYYYYYXXXYXXX","YYYYYXXYYYYYXXXXX"): (13,(0,-1,1,1),(1,8,0,1)),
    ("YYYYYYYYYYYYYYYYYYYYXXXXXXX","YXXXXXYxxYxx"): (7,(0,-1,1,2),(1,3,4,6)),
    ("YYYYYYYYYXXXyxxyXXX","YXXYXXYxxxYXXXXXYxxx"): (31,(0,-1,1,6),(0,14,11,4)),
    ("YYYYYYYXXX","YYXXYYXXYYxYYXXYYXXYYxYYXXYYx"): (7,(0,-1,1,1),(0,3,2,2)),
    ("YYYYYYYXXyyxxxyyXX","YYXYYXYYXYYxxyyXXyyxx"): (5,(0,-1,1,2),(0,4,1,1)),
    ("YYYYYXXXyXyXXXYYYYXXXyXyXXX","YXXXyXXXYxxx"): (37,(0,-1,1,2),(0,7,21,2)),
    ("YYYYYYYXXXyxxxxyXXX","YXYXYXYXYxxxyXXXyxxx"): (5,(0,-1,1,2),(1,4,1,0)),
    ("YYYYYYXXXYxYXXX","YYYYYXyXYYYYYXyXyxxxyXyX"): (19,(0,-1,1,2),(1,8,0,1)),
    ("YYYXXyxyXXYYXXyxyXX","YXXyXXYxxYXXyXyXXYxx"): (17,(0,-1,1,2),(2,1,7,4)),
    ("YYYYYXXYYXXYYXXYYXXYYXX","YYYXYYYXXXYYYXXX"): (13,(0,-1,1,0),(0,2,6,2)),
    ("YYYYYYYYYYYYYYYYYXXXXXXX","YXXXXXXYxYxYxYx"): (239,(0,-1,1,6),(1,114,124,36)),
    ("YYYYYXXXyyxxxxxyyXXX","YYXXYYxxxyyXXXyyxxx"): (7,(0,-1,1,3),(1,6,0,1)),
    ("YYYXXYYxxyyXyyxxYYXX","YYXYYXYYxYYXXYXXYYx"): (13,(0,-1,1,1),(0,2,6,3)),
    ("YYYYYYXyXyX","YXXXXYxYxYXXXXYxYxYXXXXXYxYx"): (7,(0,-1,1,0),(0,2,3,2)),
    ("YYYYYYYXXXXXYYXXXXX","YYYYYXXXyyxxxxxyyXXX"): (5,(0,-1,1,2),(1,4,1,0)),
    ("YYYYYYXXXXYYYYYXXXX","YXXXYxYXXXYxYXXXYxYx"): (43,(0,-1,1,0),(0,2,21,4)),
    ("YYYYYYYYYXXyxyxyxyXX","YXYXYxYXYXYxxyXXyxx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYYYYYYXyXyxxxyXyX","YXXYxYXXYxYxyXyXyxYx"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYYYXyxxxxyXYYYYXyxxxyX","YYYXyxYxyXyxYxyX"): (5,(0,-1,1,1),(1,2,0,1)),
    ("YYYYXyxxyXYxYXyxxyX","YYYXyxYxyXYYYXyxxxyX"): (5,(0,-1,1,0),(0,1,4,2)),
    ("YYYXyxxyXYYXyxxyXYYXyxxyXYYYXyxyX","YXyXYx"): (5,(0,-1,1,2),(1,1,0,1)),
    ("YYYYYYYYYYYXXXXXXX","YYXXXYYXXXYYXXXYYxxxx"): (43,(0,-1,1,8),(0,10,30,4)),
    ("YYYYYYYXXYXXYxYXXYXX","YYYYYYXXXyxxyxxyXXX"): (17,(0,-1,1,4),(0,3,11,8)),
    ("YYYXXXYYYXXyXX","YYXXYYXXYYXXYYXXYYXXyxyXX"): (11,(0,-1,1,2),(0,2,5,2)),
    ("YYYYYXXyyXXYYxxYYXXyyXX","YYYXXyyxxxxxyyXX"): (17,(0,-1,1,5),(1,4,13,2)),
    ("YYYYYYYYYXXyXyXX","YXYxxYXXyXXYxxYXXyXXYxx"): (31,(0,-1,1,6),(0,11,14,4)),
    ("YYXYYXYYXXyyxxYxxyyXX","YYXXYXXYYxxyyXyyxx"): (5,(0,-1,1,1),(0,2,2,2)),
    ("YYYYYYYYYXyxxyxxyxxyX","YXXYXXYxyXyxxxyXyx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYYYYYYYXyXyX","YXXXYxYxYXXXYxYxYXXXXYxYx"): (13,(0,-1,1,2),(0,3,4,0)),
    ("YYYXXyXXYYYXXyXXYYYXXyXyXX","YYXXYYXXyxyXX"): (5,(0,-1,1,2),(0,1,4,2)),
    ("YYYYYYYYXyxxxyXyxxxyX","YXXYXXYxyXyxxxyXyx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYYYYYXyxxxxxyX","YXXXXYxyXyxYxyXyxYxyXyx"): (5,(0,-1,1,2),(0,4,1,1)),
    ("YYYXYxxYxxYXYYYXYxxxYX","YYXYxxYXyxyXYxxYX"): (13,(0,-1,1,3),(2,6,7,2)),
    ("YYYXyxxyXYYXyxxyXYYXyxxyXYYXyxxyX","YXyXYx"): (5,(0,-1,1,2),(1,1,0,1)),
    ("YYYXyxxyXYYXyxxyXYYXyxxyX","YXYxyXyxYxyXyx"): (5,(0,-1,1,1),(1,2,0,1)),
    ("YYXYYXYxYxYxYxYxYxYX","YYXYxxYXYYXYxxyxxYX"): (17,(0,-1,1,2),(1,8,2,0)),
    ("YYYXyxxyXYYXyxxyX","YXYxyXyxYXYxyXyxYxyXyx"): (7,(0,-1,1,1),(0,3,2,2)),
    ("YYXYxxYXYYXYxxYXYxxYX","YXYXYxYxYXYXYxYxYx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYXyxxyX","YXYxyXyxYXYxyXyxYXYxyXyxYxyXyx"): (23,(0,-1,1,1),(1,3,1,4)),
    ("YYYYYYYYYYYYYYYYYYYYYYYYYXXXX","YYXXXYYxYYx"): (5,(0,-1,1,0),(0,1,4,2)),
    ("YYYYYYXYYYYYYxyyyyyyx","YYYYYYXYXYYYYYYxxxx"): (5,(0,-1,1,2),(0,1,4,2)),
    ("YYYYYYXYYYYYYxyyyyyyx","YYYYYYXyXYYYYYYxxxx"): (37,(0,-1,1,2),(0,17,13,2)),
    ("YYYYYYYYYYXyyyxyyyX","YYYXXYYYxYYYXyyyXYYYx"): (5,(0,-1,1,1),(0,1,4,2)),
    ("YYYYYYYYYYYYYXXXYYYYYYYYYYYYXXX","YXYXYXYxx"): (5,(0,-1,1,1),(0,4,1,2)),
    ("YYYYYYXXXXYXXXX","YXYXXXXYxxxYXXXXYxxxYXXXX"): (7,(0,-1,1,0),(1,3,0,1)),
    ("YYYYYXXyyyyXyyyyXyyyyXX","YYYYXYYYYxxyxxyxx"): (13,(0,-1,1,4),(0,6,2,4)),
    ("YYYYYYYYYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (7,(0,-1,1,1),(0,1,6,3)),
    ("YYYYYYYYYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (5,(0,-1,1,2),(0,2,2,2)),
    ("YYYYYYYYYYYYYYYYYYXXXXX","YXYXYXYXYXYXYxxxx"): (29,(0,-1,1,5),(0,4,7,0)),
    ("YYYYYYYYYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (5,(0,-1,1,1),(1,2,0,1)),
    ("YYYYYYXXXYXXX","YXYXXXYxxYXXXYxxYXXXYxxYXXX"): (7,(0,-1,1,1),(0,1,6,2)),
    ("YYYYYYYYYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (7,(0,-1,1,2),(0,2,3,3)),
    ("YYYYYYXXXyxyxyXXX","YXYxxxyXXXyxxxxyXXXyxxx"): (7,(0,-1,1,0),(1,3,0,1)),
    ("YYYYYYYXyyxxxxyyX","YYXXXYYxyyXyyxYYxyyXyyx"): (5,(0,-1,1,2),(0,1,4,1)),
    ("YYYXXyxxxyXXYxxYXXyxxxyXX","YYXXyxxYXYxxyXX"): (5,(0,-1,1,1),(0,1,4,1)),
    ("YYXYYxyyXYXyyxYYxyyXYXyyx","YYXXYYxyyXyXyyx"): (5,(0,-1,1,1),(0,4,1,2)),
    ("YYYYYYYYYYYYYYYYYYXXXXXXX","YXXXXXXYxYxYxYx"): (29,(0,-1,1,3),(1,11,13,28)),
    ("YYYYYYYYXXXyXyXyXXX","YXXYxxxYXXXyXyXXXYxxx"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYYYXXyxxxyXXYYYXXyxxxyXX","YXYXYXYxxyXXyxx"): (5,(0,-1,1,2),(0,2,2,1)),
    ("YYYYYYYYXYxxxxYxxxxYX","YXYxxxxxYXYxyXXXXyx"): (23,(0,-1,1,3),(0,2,11,4)),
    ("YYYYXXXYxYXXX","YYYXyXYYYXyXYYYXyXYYYXyxxyX"): (13,(0,-1,1,2),(0,6,2,2)),
    ("YYYYXXXYYYYXyXYYYYXyX","YYYXyxxyXyxxyXyxxyX"): (5,(0,-1,1,2),(1,4,1,0)),
    ("YYYYYXXYYYYYXXYxYxYXX","YYYYXXYxYXYxYXYxYXX"): (7,(0,-1,1,2),(0,6,1,1)),
    ("YYYYYYXXyxyxyXX","YXYxxyXXyxxxyXXyxxxyXXyxx"): (7,(0,-1,1,1),(0,1,6,2)),
    ("YYYYXXXYxyyyxYXXX","YYYXYYYXXXYXXYXXYXXYXXX"): (7,(0,-1,1,3),(0,2,3,2)),
    ("YYYYYYYYYYYXXyyXXyyXX","YYXXXXXXXXXYYxxYYxx"): (131,(0,-1,1,10),(0,68,52,8)),
    ("YYYYXXXyyyXyyyXXX","YYYXXYYYxxxyxxxyxxxyxxx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYYYYYYXXXyXyXXX","YXXYxxxYXXXyXXXYxxx"): (5,(0,-1,1,2),(0,2,2,1)),
    ("YYYYYYYYYYYYXXyxyXX","YXYXYxxYXXXYxxYXXXYxx"): (5,(0,-1,1,2),(0,4,1,1)),
    ("YYYYYYXyXyXYYYYYXyXyX","YXXXXYxYxYXXXXXYxYx"): (131,(0,-1,1,10),(1,33,24,7)),
    ("YYYYYYYYXXyxyxyXX","YXYXYXYxxYXXXYxxYXXXYxx"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYYYXXyxyXXYYYXXyxyXXYYYXXyxyXX","YXXyXXYxx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYYXXYxYxYXX","YXYxYXYxYXYxYXXyxxyXXYx"): (23,(0,-1,1,9),(0,5,9,4)),
    ("YYYYXyxyX","YXYXYxYXXYxYXXYxYXXYxYXXYxYXXYx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYXyxxyXyxYxyXyxxyX","YXXYxYXXYxyXyxxyXyx"): (17,(0,-1,1,7),(1,1,1,2)),
    ("YYYYXyxyX","YXXYxYXXYxYXXYxYXXYxYXXYxYXyXYx"): (37,(0,-1,1,5),(1,36,0,1)),
    ("YYYYXyxyXyxYxyXyxyX","YXYxYXXYxYXYxyXyxyXyx"): (17,(0,-1,1,4),(0,8,2,3)),
    ("YYYYYYYYYYYYYXXXXX","YYYYYYYXYYYYYYYXyyyyyyX"): (79,(0,-1,1,29),(1,21,19,5)),
    ("YYYYYYYYYYYYYYYYYYYYYYYYYXXX","YYXYYXYYXYYxx"): (5,(0,-1,1,1),(1,2,0,1)),
    ("YYYYYYYYYYYYYYYYYYYYYYYYXyXyX","YYXYXYXYYxYx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYYYYYXXXXX","YYYYYYxyyyyyxyyyyyxyyyyyx"): (11,(0,-1,1,3),(0,5,2,2)),
    ("YYYYYYYYYYYXyyyxyyyX","YYYXXYYYxYYYXyyyXYYYx"): (37,(0,-1,1,17),(0,4,9,2)),
    ("YYYYYYYXYYYYYYYXXXX","YYYYYYYXyyyyyxxxyyyyyX"): (17,(0,-1,1,1),(0,2,8,2)),
    ("YYYYYYYXXXYYYYYYYXyyyX","YYYYXYYYYXyyyxxyyyX"): (19,(0,-1,1,6),(0,14,4,3)),
    ("YYYYYYXyyyyXYYYXYYYXyyyyX","YYYXyXyXYYYxyyyx"): (19,(0,-1,1,3),(1,2,10,2)),
    ("YYYYYYXyXyXYYYYYYXyyyyX","YYYXYYYXyyyxYxyyyX"): (19,(0,-1,1,9),(3,1,18,0)),
    ("YYYYYYYYXyyxyyXyyxyyX","YYYYYYYxyyXyyxyyXyyx"): (19,(0,-1,1,1),(0,3,6,2)),
    ("YYYYYXyyXyyXYYYYYXyyyyyX","YYYXyyXYYYxyyxyyx"): (19,(0,-1,1,2),(0,14,4,3)),
    ("YYYYYYYYYYYYYYYYYYYYYYXXX","YXYXYXYxxYXYXYxx"): (7,(0,-1,1,1),(0,1,6,0)),
    ("YYYYYYYYYYYYXXXXYYYYYYYYYYYYXyXyX","YXXXYxYx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYYYYYYYYYYYYYYYXyXyX","YXXYxYxYXXXYxYx"): (7,(0,-1,1,2),(0,2,3,0)),
    ("YYYYYYXXYYYYYYXXYXX","YYYYYXYYYYYXXXYYYYYXXX"): (13,(0,-1,1,0),(1,5,0,1)),
    ("YYYYYYYYYYYYYXXXXYYYYYYYYYYYYXXXX","YXXXYxYx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYXXXXYxxxxxYXXXX","YXXXXYxxxxyXyXyXyxxxx"): (17,(0,-1,1,5),(1,3,1,4)),
    ("YYYYYYYYYYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (23,(0,-1,1,7),(0,9,5,8)),
    ("YYYYYYYYYYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (5,(0,-1,1,0),(1,1,0,1)),
    ("YYYYYYYYYYYYYYYYYYXXYxYXX","YXYxYXXYxYxYXXYx"): (31,(0,-1,1,11),(4,19,2,2)),
    ("YYYYYXyyXYYxYYXyyX","YYYXyyxxxyyXYYYXyyxxyyX"): (17,(0,-1,1,0),(5,1,11,16)),
    ("YYYYYXYXYXYXYYYYYXXXXX","YYYYYXyyyyxxxxyyyyX"): (17,(0,-1,1,3),(2,1,5,3)),
    ("YYYYYYYYYYYYYYYYYYYYYXXyXXyXX","YXXXXXYxxYxx"): (7,(0,-1,1,2),(1,3,4,6)),
    ("YYYYYYYYYYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (5,(0,-1,1,2),(1,3,0,1)),
    ("YYYYYYYYYYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (23,(0,-1,1,9),(2,16,5,6)),
    ("YYYYXXXYxxYXYxxYXXX","YXYXYxxYXXXyxxxyXXXYxx"): (41,(0,-1,1,11),(0,10,4,10)),
    ("YYYYXYYYXYYYYXyXXXyX","YYYYXyXXyXYYYYXyxYxyX"): (17,(0,-1,1,2),(1,11,2,6)),
    ("YYYYYYYYYYYYYYYYYYXXYXXXYXX","YXYXXYxxyxxYXX"): (31,(0,-1,1,5),(2,20,5,4)),
    ("YYYYYYYYYYYYYYYYYYYYYYXXXXXXX","YXXXXXYxxYxx"): (7,(0,-1,1,2),(1,3,4,6)),
    ("YYYYYYYYYXXyyxxxyyXX","YYXYYXYYXYYxxyyXXyyxx"): (13,(0,-1,1,5),(0,2,6,1)),
    ("YYYYYXXXXYxxxxxYXXXX","YYYYXXXXYxYxYxYxYXXXX"): (17,(0,-1,1,5),(1,3,1,4)),
    ("YYYYXXYxYXXYYYYXyX","YYYYXXYxyyyxYXYxyyyxYXX"): (5,(0,-1,1,2),(0,2,2,1)),
    ("YYYYYYXXYxYXXYxYXXYxYXX","YYYYYXyXYYYYYXyxyX"): (29,(0,-1,1,1),(0,9,16,6)),
    ("YYYXXyXyXX","YYXXyxxYxxyXXyxxYxxyXXyxxYxxyXX"): (19,(0,-1,1,9),(3,2,7,5)),
    ("YYYYYXXXX","YXXXYxYXXXYxYXXXYxYXXXYxYXXXYxYx"): (11,(0,-1,1,0),(0,1,10,3)),
    ("YYYYXXXyXyXyXyXyXyXXX","YYYXXXyxxyXXXyxxyXXX"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYXYYXYYXXYYxYxYYXX","YYXXYYxyxYYXXYYxyyXyyx"): (13,(0,-1,1,3),(0,1,12,3)),
    ("YYYXXyXyXX","YYXXyxxYxxyXXyxxYxxyXXYYXXyxyXX"): (19,(0,-1,1,9),(3,2,7,5)),
    ("YYYYYXXXYYYYYXXXYYYXXX","YYXXYYXXYYXXYYXXYYx"): (7,(0,-1,1,2),(0,1,6,0)),
    ("YYYYXYYYYxxyyyxx","YYYYXXXYYYYxxYxxYxxYxxYxx"): (29,(0,-1,1,1),(0,14,2,11)),
    ("YYYYYYYYYXXXyxxxxyXXX","YXYXYXYXYxxxyXXXyxxx"): (11,(0,-1,1,3),(0,1,10,2)),
    ("YYYYYXXyyxyyXX","YYXXyyXXYYxxYYXXyyXyyXXYYxx"): (17,(0,-1,1,2),(1,9,6,4)),
    ("YYYYYYYYYYYYXXyxyXyxyXX","YXYXYxxYXXyxyXXYxx"): (11,(0,-1,1,0),(1,1,0,1)),
    ("YYYXXYXyyxyyXYXX","YYXXYXyyXYXyyXYXyyXYXXYYx"): (5,(0,-1,1,2),(0,1,4,1)),
    ("YYYXXyXyXX","YYXXyxxYxxyXXYYXXyxyXXYYXXyxyXX"): (19,(0,-1,1,9),(3,2,7,5)),
    ("YYYYYXXX","YXXYXXYxYXXYxYXXYxYXXYxYXXYxYXXYx"): (79,(0,-1,1,1),(0,8,69,29)),
    ("YYYYYXXXYYXXX","YYYXXYYYXXYYYXXYYYXXYYYXXXXX"): (13,(0,-1,1,2),(3,3,2,11)),
    ("YYYYYYYYXXXXXYYYYYXXXXX","YYYXXXXYYYXXXXYYYx"): (7,(0,-1,1,2),(0,1,6,1)),
    ("YYYYYXXXYxxYXXXYxxYXXX","YYYYXXyxyxyxyxyxyXX"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYYYYYYYYYYYYXXyxyXX","YXYXYxxYXXXYxxYXXXYxx"): (23,(0,-1,1,9),(1,4,0,1)),
    ("YYYYYYXXXyXyXyXyXXX","YYYYYXXXyxxyXXXyxxyXXX"): (5,(0,-1,1,2),(0,2,2,1)),
    ("YYYYXXYxxyXyxxYXX","YYYXXYxYxYXXYYYXXYxxxYXX"): (13,(0,-1,1,1),(0,1,12,4)),
    ("YYYXXyXyXX","YYXXYYXXyxyXXYYXXyxyXXYYXXyxyXX"): (19,(0,-1,1,9),(3,2,7,5)),
    ("YYYYYXYxxYXYxxYXYxxYXYxxYX","YYYYXYxYxYxYxYX"): (17,(0,-1,1,6),(1,2,10,4)),
    ("YYYYXYxxYxYxxYX","YXYxxYxxYXYxyXXyxYXYxyXXyx"): (41,(0,-1,1,15),(0,16,23,10)),
    ("YYXYxxYXYxxYXYYXYxxYXYxxYXYxxYX","YXYXYxYxYx"): (17,(0,-1,1,2),(1,8,5,7)),
    ("YYYYYYYYYYYYYXXXyXyXXX","YXXYxxxYXXXyXXXYxxx"): (23,(0,-1,1,3),(0,17,4,2)),
    ("YYYYYYYXXXYxxYXXXYxxYXXX","YYYYYYXXyxyxyxyXX"): (5,(0,-1,1,2),(0,4,1,1)),
    ("YYYXXYYYXXYYYXXYxxyXyxxYXX","YYXXYxYXYXYxYXX"): (17,(0,-1,1,2),(1,3,2,7)),
    ("YYYYYXXYXYXYXYXX","YYYYXyxxyXyxxyXyxxyXyxxyX"): (17,(0,-1,1,6),(0,2,8,3)),
    ("YYYYXXyxyXXYYYYXXyxyXXYYYXXyxyXX","YXXyXXYxx"): (37,(0,-1,1,2),(0,22,5,2)),
    ("YYYYXyXyxxxxyXyXYYYYXyXyxxxyXyX","YXyXyXYxYx"): (19,(0,-1,1,2),(1,6,0,1)),
    ("YYYYYXyxxxxyXYYYYXyxxxxyX","YXXXYxyXyxYxyXyx"): (13,(0,-1,1,4),(4,6,0,10)),
    ("YYYYYYYYYXyxxxxxyX","YXXXXYxyXyxYxyXyxYxyXyx"): (11,(0,-1,1,3),(0,7,3,2)),
    ("YYYYYXYxxxxYX","YXYxyXXXyxYXYxyxYXYxyxYXYxyx"): (17,(0,-1,1,3),(1,4,5,4)),
    ("YYYYYYYXyyyyyXXyyyyyX","YYYYYxYYYYYxyyxyyxyyx"): (17,(0,-1,1,8),(1,5,0,1)),
    ("YYYYYXyyyyxYYYYxyyyyX","YYYYXXYYYYxyyyyXyyyyx"): (23,(0,-1,1,3),(0,1,22,6)),
    ("YYYYYYYYYYYYYYYYYYYYYYXXXXX","YYYXXXXYYYxYYYx"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYYYYXyyyxxyyyX","YYYXyyyXYYYxYYYXyyyXYYYxyyx"): (13,(0,-1,1,2),(1,1,4,5)),
    ("YYYYYXyyyXYYYxyyxYYYXyyyX","YYYXXXXYYYxyyxyyx"): (31,(0,-1,1,13),(5,1,8,8)),
    ("YYYYYYYYYYYYYYYYYYYYXYxxxYX","YXYxyXXyxYXYxyx"): (13,(0,-1,1,1),(6,12,0,11)),
    ("YYYYYYYYYYYYYYYYYYYYXyxxxyX","YXXYxyXyxYxyXyx"): (17,(0,-1,1,8),(0,3,11,7)),
    ("YYYYYXyXYYYYYXyXYxyyyyxYXyX","YYYYXYYYYXyXXyX"): (13,(0,-1,1,0),(1,4,7,3)),
    ("YYYYYYYXXXXXYYYYYYYXXXXXX","YYYYxyyyxyyyxyyyx"): (43,(0,-1,1,4),(2,4,35,6)),
    ("YYYYYYYYXXXYYYYYYYXXXYYYYYYYXXX","YXYXYXYXYxx"): (5,(0,-1,1,1),(0,1,4,0)),
    ("YYYYYXXYYYYYXXYYYxxxYYYXX","YYYXXYYXXYYYxYYYx"): (17,(0,-1,1,3),(3,8,6,5)),
    ("YYYYYYYYYYYYYYYYYYYYXXyxxxyXX","YXYXYxxyXXyxx"): (17,(0,-1,1,4),(1,8,7,6)),
    ("YYYYYYYYYYYYYYYYYYYYXXYxxxYXX","YXXYxxyXyXyxx"): (13,(0,-1,1,5),(0,3,4,4)),
    ("YYYYYYYYYXyyxxxxyyX","YYXXXYYxyyXyyxYYxyyXyyx"): (13,(0,-1,1,4),(3,6,1,11)),
    ("YYYYYXyyxYYXyyXYYxyyX","YYXXXXYYxyyXYYxYYXyyx"): (5,(0,-1,1,1),(0,1,4,1)),
    ("YYYXyyxxyyX","YYXyyXYYxYYXyyXYYxyxYYXyyXYYxyx"): (13,(0,-1,1,2),(1,4,7,3)),
    ("YYYXXYYYXyXyX","YYYXyXYYXyXYYXyXYYXyXYYYxyyyx"): (13,(0,-1,1,0),(0,3,4,6)),
    ("YYYYXXXYYYXYYYXXXYYYXYYYXXX","YYYXyXYYYXyxxyX"): (17,(0,-1,1,3),(1,6,6,3)),
    ("YYYYYYYYYYYXXXX","YYXXXYYxYYXXXYYxYYXXXYYxYYx"): (43,(0,-1,1,0),(0,1,42,4)),
    ("YYYYXXyyyxxYYYxxyyyXX","YYYXXXYYYxxyyyXXyyyxx"): (29,(0,-1,1,3),(0,23,5,5)),
    ("YYYYXYYYXXyxyyyxyXXYYYX","YYYXYxxYXYYYXXyXyXX"): (7,(0,-1,1,0),(1,3,0,1)),
    ("YYYYYYXyxxxxyXyxxxxyX","YXXXYXXXYxyXyxxxxyXyx"): (11,(0,-1,1,1),(0,1,10,2)),
    ("YYYYXyXYYYYXyXYYYYXyxyX","YYYXyxxyXyxxyXyxxyX"): (11,(0,-1,1,3),(0,10,1,5)),
    ("YYYYXXyxyxyXX","YXYxxyXXyxxYXYxxyXXyxxxyXXyxx"): (31,(0,-1,1,1),(1,14,3,12)),
    ("YYYYYYYYYYYXXXyyyyXXX","YYYYXXXXXXXXXXYYYYxxx"): (13,(0,-1,1,2),(3,3,2,11)),
    ("YYYYYXXXYYYXyyXYYYXXX","YYYXXXYYxYYXXXYYYXXXX"): (7,(0,-1,1,3),(0,3,2,3)),
    ("YYYYXXXyyyxyyyXXX","YYYXXXXYYYxxxyxxxyxxxyxxx"): (11,(0,-1,1,2),(3,2,8,2)),
    ("YYYYYXXXYxxyyyyxxYXXX","YYYYXXYYYYXXyxyxyxyXX"): (7,(0,-1,1,2),(0,3,2,3)),
    ("YYYYYXXyxxxyXXYYYYXXyxxxyXX","YXYXYXYxxyXXyxx"): (13,(0,-1,1,5),(0,3,4,1)),
    ("YYYYYYYYYYXYxxxxYxxxxYX","YXYxxxxxYXYxyXXXXyx"): (5,(0,-1,1,1),(1,2,0,1)),
    ("YYYYYYYYYYXXYxYxYXX","YXYxYXYxYXYxYXXyxxyXXYx"): (5,(0,-1,1,2),(1,1,0,1)),
    ("YYYXyXYYYXyXYYXyxxyXYYXyX","YYXyXYxYXXXYxYXyX"): (7,(0,-1,1,3),(1,6,0,1)),
    ("YYYYYYXyxyXyxYxyXyxyX","YXYxYXXYxYXYxyXyxyXyx"): (11,(0,-1,1,2),(1,8,0,1)),
    ("YYYXXYYYXXYYXyXYYXX","YYXXYxYXXYYXXYxYXXYYXXX"): (7,(0,-1,1,1),(0,3,2,3)),
    ("YYYYYYXXyxyxyxyxyxyXX","YYYYYXXyxxxyXXyxxxyXX"): (5,(0,-1,1,2),(1,1,3,4)),
    ("YYYYXXYXX","YYYXyxxyXyxxyXYYYXyxxyXyxxyXyxxyX"): (17,(0,-1,1,2),(1,3,11,0)),
    ("YYYYXXyxyXyxyXyxyXyxyXX","YYYXXyxyxyXXyxyxyXX"): (7,(0,-1,1,1),(0,1,6,0)),
    ("YYYYYYXyXyxxxyXyX","YXXYxYXXYxYXXYxYxyXyXyxYx"): (11,(0,-1,1,2),(0,3,7,2)),
    ("YYYYXyXYYYXyXYYYXyX","YXXYxYXXXYxYXXXYxYXXXYx"): (13,(0,-1,1,1),(0,5,5,2)),
    ("YYYYYYXyxxyXyxYxyXyxxyX","YXXYxYXXYxyXyxxyXyx"): (11,(0,-1,1,0),(0,1,10,2)),
    ("YYYYXyxYXyXYxyX","YXXYxyXYxYXyxYXXXYxyXYxYXyx"): (5,(0,-1,1,1),(0,1,4,1)),
    ("YYXyxYxyX","YXYxyXyxYXYxyXyxYXYxyXyxYXXYxyXyx"): (23,(0,-1,1,4),(3,5,9,0)),
    ("YYXyxYxyXYXyxYxyX","YXYxyXyxYXYxyXyxYXXYxyXyx"): (29,(0,-1,1,6),(1,15,10,6)),
}
def topology():
    letters={1:'x',2:'y',-1:'X',-2:'Y'}
    matched=set()
    results=[]
    for L in range(10,43):
        data,stats=enumerate_length(L)
        stats['length']=L
        stats['normalized_pairs']=len(data)
        for ww in data:
            words=tuple(''.join(letters[j] for j in w) for w in ww)
            p,x,y=certs[words]
            matched.add(words)
            assert p>2 and all(p%k for k in range(2,isqrt(p)+1))
            def inv(g):
                a,b,c,d=g
                assert (a*d-b*c)%p==1
                return d,-b,-c,a
            def mul(g,h):
                a,b,c,d=g
                r,s,t,u=h
                return ((a*r+b*t)%p,(a*s+b*u)%p,(c*r+d*t)%p,(c*s+d*u)%p)
            ident=(1,0,0,1)
            center=[ident,(p-1,0,0,p-1)]
            assert tuple(a%p for a in x) not in center
            sub={'x':x,'y':y,'X':inv(x),'Y':inv(y)}
            for w in words:
                g=ident
                for i in w:g=mul(g,sub[i])
                assert g in center
        results.append(stats)
    assert len(matched)==len(certs)==561
    return dict(rows=results,certificates=len(matched),
                primes=sorted(set(g[0] for g in certs.values())))


def run():
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument('--quick',action='store_true')
    modes.add_argument('--pairs',nargs=21,type=Q)
    modes.add_argument('--directed',nargs=42,type=Q)
    modes.add_argument('--median',nargs=42,type=Q)
    aux=parser.add_mutually_exclusive_group()
    aux.add_argument('--total',type=Q)
    aux.add_argument('--repeat',nargs=2,metavar=('EDGE','VALUE'))
    a=parser.parse_args()
    if (a.total is not None or a.repeat) and not a.pairs:parser.error('Укажите --pairs')
    if a.median:
        print('Медианы',*noisy42(a.median))
    elif a.pairs or a.directed:
        r=None
        if a.repeat:
            e,z=a.repeat
            if e not in [str(i+1)+str(j+1) for i,j in pairs]:parser.error('Нужен индекс i<j')
            r=(tuple(int(c)-1 for c in e),Q(z))
        ans=decode(a.pairs or a.directed,bool(a.directed),a.total,r)
        if not ans:print('Нет совместимых версий.')
        for v,t in ans.items():
            print('Вершины',*v)
            print('Расхождения',*t)
        if len(ans)==2:
            u,v=ans
            i,j=next((i,j) for i,j in pairs if u[i]+u[j]!=v[i]+v[j])
            print('Ребро для повтора',str(i+1)+str(j+1))
    else:
        funcs=[control,rh,ym,ns,hodge,bsd,logic]
        if not a.quick:funcs.append(topology)
        print(json.dumps({f.__name__:f() for f in funcs},indent=2,sort_keys=True))

if __name__=='__main__':run()

