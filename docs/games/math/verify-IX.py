"""S42-IX, Python 3.9+. Без ключей — аудит. С ключом --pairs укажите
28 попарных сумм в лексикографическом порядке 12 13 ... 18 23 ... 78.
Программа не использует общую сумму или повторные измерения."""
from itertools import combinations, product, permutations
from fractions import Fraction as Q
from collections import Counter
from math import isqrt, gcd, comb, factorial
import json, argparse
if not __debug__: raise RuntimeError("Включите assert, убрав -O")
V=range(8)
edges=list(combinations(V,2))
pos={p:i for i,p in enumerate(edges)}
def e(i,j):
    return pos[min(i,j),max(i,j)]
def encode(x):
    return [x[i]+x[j] for i,j in edges]
# All computations use twice the estimated coordinate.
plan=[[(e(i,j),[(e(j,k),e(j,l),e(k,l)) for k,l in combinations(V,2)
    if i not in (k,l) and j not in (k,l)]) for j in V if j!=i] for i in V]
def nested(y):
    return tuple(sorted(2*y[ij]-sorted(y[a]+y[b]-y[c] for a,b,c in ts)[7]
                        for ij,ts in row)[3] for row in plan)
def direct(y):
    for i in V:
        t=sorted(y[e(i,j)]+y[e(i,k)]-y[e(j,k)]
                 for j,k in edges if i not in (j,k))[10]
        z=tuple(t if i==j else 2*y[e(i,j)]-t for j in V)
        if sum(a!=2*b for a,b in zip(encode(z),y))<=3:return z
    return None
def inspect(y):
    u=nested(y)
    diffs=[(str(i+1)+str(j+1),str(Q(2*b-a)/2)) for (i,j),a,b in zip(edges,encode(u),y) if a!=2*b]
    x=direct(y)
    if x is not None:assert x==u
    return {"exact_within_three":x is not None,
            "median_estimate":[str(Q(i)/2) for i in u],
            "input_minus_reconstructed":dict(diffs)}
def control():
    x=(0,0,0,1,1,1,0,1)
    base=encode(x)
    n=0
    # Count potentially spoiled outer votes independently of error values.
    masks=[[(ij,[sum(1<<i for i in tri) for tri in ts]) for ij,ts in row] for row in plan]
    hist=Counter()
    for count in range(4):
        for J in combinations(range(28),count):
            bits=sum(1<<i for i in J)
            for row in masks:
                bad=sum(bool((1<<i)&bits) or sum(bool(t&bits) for t in ts)>=8 for i,ts in row)
                hist[bad]+=1
            y=base.copy()
            for k,t in enumerate(J):y[t]+=(k+1)*(-1)**k*(t+11)
            assert nested(y)==direct(y)==tuple(2*j for j in x)
            n+=1
    assert n==3683 and max(hist)==3
    # 2*h=(5,-3,1,...,1), 2*epsilon=2.
    h=(5,-3,1,1,1,1,1,1)
    y=[0,3,3,3,-3,-3,-3]+[0]*21
    for s in (-1,1):
        assert sum(abs(s*a-2*b)>2 for a,b in zip(encode(h),y))==3
    assert nested(y)[0]==0
    assert direct([1]*4+[0]*24)==(2,0,0,0,0,0,0,0)
    assert min(sum(a!=0 for a in encode(t)) for t in product((-1,0,1),repeat=8) if any(t))==7
    return dict(error_masks=n,spoiled_outer_votes=hist,min_distance=7,noise_constant="5/2")

def rh():
    # Exact interpolation on perturbed rational nodes. The asymptotic proof is in the text.
    for r in range(2,13):
        xs=[Q(j,r)+Q((-1)**j,1000*r) for j in range(r)]
        x=Q(1,3)
        ws=[]
        for i,t in enumerate(xs):
            a=Q(1)
            for j,v in enumerate(xs):
                if i!=j:a*=(x-v)/(t-v)
            ws.append(a)
        assert all(sum(w*y**k for w,y in zip(ws,xs))==x**k for k in range(r))
    return {"interpolation_identities":sum(range(2,13))}

def ym():
    # Simple support graphs of at most four distinct edges in an open 2^3 cube.
    pts=list(product(range(2),repeat=3))
    bonds=[(x,y) for x,y in combinations(pts,2) if sum(a!=b for a,b in zip(x,y))==1]
    cyclic=Counter()
    for n in range(1,5):
        for A in combinations(bonds,n):
            deg=Counter(v for edge in A for v in edge)
            if all(i%2==0 for i in deg.values()):cyclic[n]+=1
    assert cyclic=={4:6}
    assert Q(1,2**4)*Q(1,2**4)==Q(1,256)
    for j in range(1,10):
        for mask in product((0,1),repeat=j):
            h=sum(mask)
            assert sum(4 if i else 6 for i in mask)==4*j+2*(j-h)
    return dict(elementary_cycles=cyclic[4],one_step="1/256",patterns=1022)

def ns():
    assert 32*4/(1-2**(-0.5))<512
    for k in range(3,42):
        assert sum(2**l for l in range(k-2))<=2**(k-2)
    assert 3**2>5 and 4+3<8
    return dict(self_bound=512,mixed_bound=8,high_low_checks=39)

def hodge():
    U=(1,2,4,5,7,8)
    h=Counter()
    for i,j in product(range(1,9),repeat=2):
        if (i+j)%9 and (i%3 or j%3):
            h[tuple(t for t in U if (i*t)%9+(j*t)%9<9)]+=1
    assert len(h)==6 and set(h.values())=={9}
    assert set(h)=={tuple(sorted(t*u%9 for t in (1,2,4))) for u in U}
    assert len({(j%8,j%5,j%7,j%9) for j in range(2520) if gcd(j,2520)==1})==576
    return dict(types={str(k):v for k,v in h.items()},joint_units=576)

def bsd():
    assert 18**3-196*18==48**2
    for b,m in [(2,16),(7,49),(14,49)]:
        squares={x*x%m for x in range(m)}
        assert not any((b*u**4+784//b*v**4)%m in squares
                       for u,v in product(range(m),repeat=2) if gcd(gcd(u,v),m)==1)
    chi=lambda n:(0,1,1,-1,1,-1,-1)[n%7]
    for a in range(1,7):
        b,=[b for b in range(1,7) if (64*a*b+1)%7==0]
        assert chi(a)==-chi(b) and 7*((1+64*a*b)//7)-64*a*b==1
    N=4096
    c=[0]*(N+1)
    for i in range(1,65,2):
        for j in range(-32,33):
            n=i*i+4*j*j
            if n<=N:c[n]+=chi(n)*i*(-1)**((i-1)//2)
    assert [(n,v) for n,v in enumerate(c[:29]) if v]==[(1,1),(5,-2),(9,-3),(13,6),(17,-2),(25,-1)]
    a=[0]*(N+1)
    a[1]=1
    primes=[p for p in range(3,N+1) if p!=7 and all(p%i for i in range(2,isqrt(p)+1))]
    for p in primes:
        sq=[0]*p
        for j in range(p):sq[j*j%p]+=1
        ap=p-sum(sq[(x**3-196*x)%p] for x in range(p))
        power=p
        f,g=1,ap
        while power<=N:
            for i in range(1,N//power+1):
                if i%p:a[i*power]=g*a[i]
            f,g=g,ap*g-p*f
            power*=p
    assert a==c
    l,r=Q(11,100),Q(9,10)
    assert l*28<Q(314,100)<Q(22,7)<28*Q(9,80)
    assert (1+l+l*l/2)*r>1
    tail=sum(Q(-c[n],n*n)*r**n/l for n in (5,9,17,25))+2*r**29/(29*l*(1-r**4))
    assert tail<Q(2,3)
    return dict(primes=len(primes),limit=N,tail_upper=str(tail),half_derivative_lower=str(Q(71,89)-Q(2,3)))

def topology():
    # R rotates on the two copies of each circle in opposite orders.
    def faces(w):
        D={}
        for i,x in enumerate(w):
            j=(i+1)%len(w)
            a=2*i+(x>0)
            b=2*j+(w[j]<0)
            D[a]=b
            D[b]=a
        lists=[[i for i,x in enumerate(w) if abs(x)==v] for v in (1,2)]
        orders=[[(seq[0],)+p for p in permutations(seq[1:])] for seq in lists]
        hist=Counter()
        for a,b in product(*orders):
            R={}
            for seq in (a,b):
                for i,j in zip(seq,seq[1:]+seq[:1]):
                    R[2*i+1]=2*j+1
                    R[2*j]=2*i
            visited=set()
            count=0
            for i in D:
                if i in visited:continue
                count+=1
                while i not in visited:
                    visited.add(i)
                    i=R[D[i]]
            hist[count]+=1
        return dict(hist)
    five={}
    six={}
    for u,v in product((1,-1),repeat=2):
        five[str((u,v))]=faces([1,1,2,u,2*v])
        six[str((u,v))]=faces([1,1,2,2,u,2*v])
        assert six[str((u,v))]=={2:4}
        if v<0:assert max(five[str((u,v))])<3
    return dict(five=five,six=six)

def logic():
    tab=list(product((0,1),repeat=8))
    dist=Counter(sum(i!=j for i,j in zip(encode(a),encode(b))) for a,b in combinations(tab,2))
    assert min(dist)==7
    assert all(sum((-1)**k*comb(8,k)*k**j for k in range(9))==0 for j in range(8))
    return dict(distance=dist,moments=8)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pairs',nargs=28,type=Q)
    args=p.parse_args()
    if args.pairs:
        print(json.dumps(inspect(args.pairs),ensure_ascii=False,indent=2))
    else:
        print(json.dumps({f.__name__:f() for f in (control,rh,ym,ns,hodge,bsd,topology,logic)},indent=2,sort_keys=True))

