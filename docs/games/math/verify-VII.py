"""S42-VII. Python 3.9+. Без аргументов запускаются проверки.
С аргументами передайте 15 рёбер в лексикографическом порядке.
Допуск задайте через --noise 1/10 до списка показаний.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, isqrt, comb
from fractions import Fraction as Q
import sys,json
if not __debug__: raise RuntimeError("Проверка требует включённых assert")
edges=list(combinations(range(6),2))
def record(x):
    return tuple(x[i]+x[j] for i,j in edges)

def limits(y,eps=0):
    # Difference constraints on nodes +x_i and -x_i (indices 2*i and 2*i+1).
    if len(y)!=15: raise ValueError("Нужно 15 показаний")
    eps=Q(eps)
    if eps<0: raise ValueError("Нужен неотрицательный допуск")
    y=tuple(map(Q,y))
    lo=hi=None
    for a,b in combinations(range(15),2):
        dist=[[None]*12 for _ in range(12)]
        for i in range(12): dist[i][i]=0
        for k,(i,j) in enumerate(edges):
            if k in (a,b):continue
            i,j=2*i,2*j
            dist[i+1][j]=dist[j+1][i]=y[k]+eps
            dist[i][j+1]=dist[j][i+1]=eps-y[k]
        valid=True
        for k in range(12):
            for row in dist:
                if row[k] is None:continue
                t=row[k]
                for j,w in enumerate(dist[k]):
                    if w is not None and (row[j] is None or row[j]>t+w): row[j]=t+w
            if any(dist[i][i]<0 for i in range(12)):
                valid=False
                break
        if valid:
            l=tuple(-dist[i][i+1]/2 for i in range(0,12,2))
            h=tuple(dist[i+1][i]/2 for i in range(0,12,2))
            lo=l if lo is None else tuple(map(min,lo,l))
            hi=h if hi is None else tuple(map(max,hi,h))
    if lo is None:return None
    assert all(0<=b-a<=5*eps for a,b in zip(lo,hi))
    return lo,hi,tuple((a+b)/2 for a,b in zip(lo,hi))

def exact(y):
    # A second implementation, independent of shortest paths.
    y=tuple(map(Q,y))
    if len(y)!=15:raise ValueError("Нужно 15 показаний")
    for omit in combinations(range(15),2):
        g={(i,j):y[t] for t,(i,j) in enumerate(edges) if t not in omit}
        g.update({(j,i):c for (i,j),c in list(g.items())})
        i,j,k=next((i,j,k) for i,j,k in combinations(range(6),3)
                   if (i,j) in g and (i,k) in g and (j,k) in g)
        x={i:(g[i,j]+g[i,k]-g[j,k])/2}
        while len(x)<6:
            u,v=next((u,v) for u,v in g if u in x and v not in x)
            x[v]=g[u,v]-x[u]
        if all(x[u]+x[v]==w for (u,v),w in g.items()):
            return tuple(x[i] for i in range(6))
    return None

def control():
    x=(0,0,0,1,1,1)
    patterns=0
    for k in range(3):
        for omit in combinations(range(15),k):
            y=list(record(x))
            for j,t in enumerate(omit):y[t]+=Q((-1)**j*(t+11),3)
            assert exact(y)==x
            assert limits(y)==(x,x,x)
            patterns+=1
    assert exact([1,2,4,8]+[0]*11) is None
    h=(Q(5,2),-Q(3,2))+4*(Q(1,2),)
    y=[0 if abs(v)<=1 else v if i in (1,2) else -v for i,v in enumerate(record(h))]
    lo,hi,mid=limits(y,1)
    assert lo[0]==-Q(5,2) and hi[0]==Q(5,2) and mid[0]==0
    for z in (h,tuple(-j for j in h)):
        assert sum(abs(a-b)>1 for a,b in zip(record(z),y))==2
    shapes=Counter()
    for omit in combinations(range(15),4):
        e=set(edges)-{edges[j] for j in omit}
        triangle=set()
        for t in combinations(range(6),3):
            if set(combinations(t,2))<=e: triangle.update(t)
        others=set(range(6))-triangle
        assert all(any(i in pair and triangle.intersection(pair) for pair in e) for i in others)
        shapes[len(others)]+=1
    d=15
    for z in product((-1,0,1),repeat=6):
        if any(z):
            w=sorted(map(abs,record(z)),reverse=True)
            assert 5*sum(w[:2])<=2*sum(w)
            d=min(d,sum(t>0 for t in w))
    assert d==5
    return dict(error_patterns=patterns,common_masks=shapes,nonzero_layers=728,
                noise_example=list(map(str,y)),sharp_constant='5/2',distance=d)

def rh():
    # Integral of x^(-1-delta)*log(x)^(m-1): algebraic recurrence.
    # Pole factor 1/(84s) is checked separately by the proof.
    for m in range(1,9):
        for n in range(1,16):
            vals=[Q(n)]
            for j in range(1,m): vals.append(j*n*vals[-1])
            from math import factorial
            assert vals[-1]==factorial(m-1)*n**m
    return {"pole_normalizations":120}

def ym():
    # Four-dimensional cube, faces of size two, P and Q at time 0 and 1.
    def square(x,a,b):
        def inc(v,i):
            return tuple(w+(k==i) for k,w in enumerate(v))
        return frozenset(((x,a),(inc(x,b),a),(x,b),(inc(x,a),b)))
    p=square((0,0,0,0),0,1)
    q=square((0,0,0,1),0,1)
    sides=[f for x in product((-1,0,1),repeat=4)
           for i,j in combinations(range(4),2) for f in [square(x,i,j)] if f&p and f&q]
    assert len(sides)==4
    cnt=Counter(x for f in [p,q]+sides for x in f)
    assert len(cnt)==12 and set(cnt.values())=={2}
    assert Q(2**8,2**(12+6))==Q(1,1024)
    moments=[[sum(Q(comb(6,j),32)*Q(j,7)**k for j in range(t,7,2))
              for k in range(7)] for t in (0,1)]
    assert moments[0][:6]==moments[1][:6] and moments[0][6]!=moments[1][6]
    return {"side_faces":4,"covariance_leading":"1/1024","matching_moments":6}

def ns():
    # A two-dimensional six-mode stream function; its Jacobian is not zero.
    modes=[(1,0),(0,2),(4,3),(8,5),(13,8),(21,13)]
    allm=modes+[(-i,-j) for i,j in modes]
    pairs=[(a,b) for a,b in product(allm,repeat=2)
           if tuple(i+j for i,j in zip(a,b))==(1,2)]
    assert len(pairs)==2
    coeff=sum((a[0]*b[1]-a[1]*b[0])*(b[0]**2+b[1]**2) for a,b in pairs)
    assert coeff==6
    return dict(real_modes=len(modes),ordered_contributions=len(pairs),jacobian_factor=coeff)

def hodge():
    units=[u for u in range(1,120) if gcd(u,120)==1]
    def sig(d,a,b,ts):
        return tuple(1 if a*t%d+b*t%d<d else -1 for t in ts)
    reps=[(3,1,1),(4,1,1),(5,1,1),(5,1,2),(8,1,1)]
    S=[sig(*w,units) for w in reps]
    counts={}
    for d in (3,4,5,6,8,10,12):
        v=[sig(d,a,b,units) for a in range(1,d) for b in range(1,d-a)]
        assert set(v)<=set(S)
        counts[d]=[v.count(s) for s in S]
    cols=[sig(*w,[1,7,11,13,17]) for w in reps]
    from math import prod
    det=sum((-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])*
            prod(cols[k][i] for k,i in enumerate(p)) for p in permutations(range(5)))
    assert det==16
    extra=[sig(7,a,b,range(1,7)) for a,b in [(1,1),(2,2),(4,4),(6,5)]]
    assert not any(map(sum,zip(*extra)))
    assert all(any(x+y for x,y in zip(a,b)) for a,b in combinations(extra,2))
    return dict(counts=counts,minor=det,degree7=extra)

def logic():
    data=[[r for r in product(range(2),repeat=6) if sum(r)%2==t] for t in (0,1)]
    for k in range(1,6):
        for cols in combinations(range(6),k):
            a,b=[Counter(tuple(row[j] for j in cols) for row in tab) for tab in data]
            assert a==b and set(a.values())=={2**(5-k)}
    dist=Counter()
    for a,b in combinations(product(range(2),repeat=6),2):
        dist[sum(i!=j for i,j in zip(record(a),record(b)))]+=1
    assert min(dist)==5
    return dict(common_projections=62,pointwise_distance=dist)


def bsd():
    assert 20**2==2**3+196*2
    assert not any((7*u**4+28*v**4-w*w)%49==0 for u,v in product(range(49),repeat=2)
                   if u%7 or v%7 for w in range(49))
    def chi(a):return (0,1,1,-1,1,-1,-1)[a%7]
    for a in range(1,7):
        b,=[j for j in range(1,7) if (32*a*j+1)%7==0]
        h=(32*a*b+1)//7
        assert chi(a)==-chi(b) and 7*h-32*a*b==1
        assert (-7*h+32*a*b,-7*32*b+7*32*b)==(-1,0)
    bound=4096
    k=[0]*(bound+1)
    for a in range(1,65,2):
        for j in range(-32,33):
            n=a*a+4*j*j
            if n<=bound:k[n]+=a*(-1)**((a-1)//2+abs(j))*chi(n)
    assert [(n,v) for n,v in enumerate(k[:29]) if v]==[(1,1),(5,2),(9,-3),(13,-6),(17,-2),(25,-1)]
    e=[0]*(bound+1)
    e[1]=1
    primes=[p for p in range(3,bound+1) if p!=7 and all(p%i for i in range(2,isqrt(p)+1))]
    for p in primes:
        squares=[0]*p
        for x in range(p):squares[x*x%p]+=1
        ap=p-sum(squares[(x**3-49*x)%p] for x in range(p))
        power=p
        prev,now=1,ap
        while power<=bound:
            for j in range(1,bound//power+1):
                if j%p:e[j*power]=e[j]*now
            power*=p
            prev,now=now,ap*now-p*prev
    assert e==k
    r,l=Q(87,100),Q(3,20)
    assert (1+l)*r>1 and l*l*392<Q(314,100)**2<Q(22,7)**2<Q(1,6)**2*392
    tail=sum(Q(-k[n],n*n)*r**n/l for n in [9,13,17,25])+2*r**29/(29*l*(1-r**4))
    assert tail<Q(7,50)
    return dict(primes=len(primes),bound=bound,modulus=49,tail_upper=str(tail),
                half_derivative_lower=str(Q(5,7)-Q(7,50)))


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

def enumer(L):
    out=Counter()
    stats=Counter()
    for q in range(5,L//2+1):
        p=L-q
        for arcs in graphs(p,q):
            stats['graphs']+=1
            for t,u in product(range(p),range(q)):
                stats['gluings']+=1
                data=curves(arcs,p,q,t,u)
                if data:
                    stats['kept']+=1
                    out[canon(tuple(map(canonical,data[0])))]+=1
    return out,stats


# Два слова и свидетельство в конечной группе для каждой пары.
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
}

def topology():
    letters={1:'x',2:'y',-1:'X',-2:'Y'}
    matched=set()
    results=[]
    for L in range(10,25):
        data,stats=enumer(L)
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
    assert len(matched)==len(certs)==52
    return dict(rows=results,certificates=len(matched),
                primes=sorted(set(g[0] for g in certs.values())))

if __name__=="__main__":
    if len(sys.argv)==1:
        print(json.dumps({f.__name__:f() for f in (control,rh,ym,ns,hodge,bsd,topology,logic)},
                         indent=2,sort_keys=True))
    elif sys.argv[1]=='--noise':
        ans=limits(sys.argv[3:],sys.argv[2])
        if ans is None:print('Совместимых версий нет.')
        else:
            for i,(a,b,c) in enumerate(zip(*ans),1):
                print('Вершина',i,'границы',a,b,'середина',c)
    else:
        y=tuple(map(Q,sys.argv[1:]))
        v=exact(y)
        if v is None:print('Совместимых версий нет.')
        else:
            print('Вершины',*v)
            print('Исправленные рёбра',*[f'{i+1}{j+1}' for (i,j),u,w in zip(edges,record(v),y) if u!=w])
            print('Запись',*record(v))

