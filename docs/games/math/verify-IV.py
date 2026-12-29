"""S42-IV. Exact finite controls. Run python3 -B verify-IV.py without -O."""
import json
from math import isqrt, gcd
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def triangles():
    count=0
    for v in product((-1,0,1),repeat=4):
        b=lambda i,j:v[i]+v[j]
        for i,j,k,l in permutations(range(4)):
            assert b(i,j)+b(k,l)==b(i,k)+b(j,l)==b(i,l)+b(j,k)
            assert b(i,j)+b(i,k)-b(j,k)==2*v[i]
            count+=1
    for r in range(1,41):
        assert max(r-r,r-r,-2*r)==0
    return {"four_vertex_orders":count,"one_sided_failures":40}

def rh():
    # cos(theta)=x, cos(2theta)=2x^2-1. Rational samples.
    for i in range(-500,501):
        x=Q(i,500)
        assert 3+4*x+2*x*x-1==2*(x+1)**2>=0
    assert 3-4/Q(11,10)+Q(1,2)<0
    return {"rational_cosines":1001,"zero_free_strict_margin":str(4/Q(11,10)-3-Q(1,2))}

def wilson():
    # Unit edges of the 4-dimensional periodic torus with 4 sites per side.
    # Counts only the local geometry. No claim of a continuum limit.
    def step(x,j):
        return tuple((n+(i==j))%4 for i,n in enumerate(x))
    degree=Counter()
    uses=Counter()
    for x in product(range(4),repeat=4):
        for i,j in combinations(range(4),2):
            edges=[(x,i),(step(x,i),j),(step(x,j),i),(x,j)]
            degree.update(edges)
            for e,f in permutations(edges,2):
                assert e!=f
                uses[e]+=1
    assert set(degree.values())=={6} and set(uses.values())=={18}
    # e^x <= 1/(1-x) for 0<=x<1, beta=1/100
    x=Q(4,100)
    bound=18*x/(1-x)
    assert bound==Q(3,4)
    return {"lattice_edges":len(degree),"plaquettes_per_edge":6,
            "row_multiplicity":18,"q_upper_beta_0.01":str(bound)}

def ns():
    # Exact complex Fourier symbols, encoded as (real,imag), scaled by 2.
    def times_i(z): return (-z[1],z[0])
    def lin(a,z,b,w):return (a*z[0]-b*w[0],a*z[1]-b*w[1])
    def curl(k,u):
        return [times_i(lin(k[(j+1)%3],u[(j+2)%3],k[(j+2)%3],u[(j+1)%3])) for j in range(3)]
    modes=0
    for N,sign in product(range(1,51),(-1,1)):
        for r in range(3):
            k=[0,0,0];k[(r+2)%3]=N*sign
            v=[(0,0)]*3;v[r]=(0,-sign);v[(r+1)%3]=(1,0)
            assert curl(k,v)==[(N*a,N*b) for a,b in v]
            assert v[(r+2)%3]==(0,0)
            modes+=1
    k=(2,1,0)
    raw=(Q(1,4),Q(1,2),Q(0))
    dot=sum(a*b for a,b in zip(k,raw))
    coeff=tuple((a-b*dot/5)/4 for a,b in zip(raw,k))
    assert coeff==(-Q(3,80),Q(3,40),0)
    count=0
    for nu in (Q(1,2),Q(1),Q(2)):
        for amps in product(range(6),repeat=3):
            Y=sum(Q(v,i+1) for i,v in enumerate(amps))*nu/48
            Z=sum(v*(i+1) for i,v in enumerate(amps))*nu/48
            X=sum(amps)*nu/48
            assert Y<=nu/4 and X*X<=Y*Z
            for U in range(6):
                assert 2*U*X+X*X <= 3*nu*Z/4 + 2*U*U*Y/nu
                count+=1
    return {"curl_modes":modes,"residual_over_i":list(map(str,coeff)),"weighted_inequalities":count}

def hodge():
    count=0
    for N in range(5,16,2):
        for signs in product((-1,1),repeat=N):
            if signs.count(-1)%2:continue
            a,b=signs[:2]
            c=(-1)**signs[2:].count(-1)
            assert a*b==c
            x,y,z=[(1+t)//2 for t in (a,b,c)]
            assert x+y+z-2*x*y==1
            assert not z or 1 in signs[2:]
            rem=1
            s=0
            for t in signs:
                s+=rem*(1+t)//2
                rem*=(1-t)//2
            assert s==1 and rem==0
            count+=1
    assert (-1)**6==1 and not any((1+t)//2 for t in (-1,)*6)
    return {"sign_characters":count, "even_failure_dimension":1}

def bsd():
    limit=4096
    primes=[p for p in range(5,limit+1) if all(p%d for d in range(2,isqrt(p)+1))]
    # Omit 2 and 3 on all three sides. Build the Euler coefficients independently.
    E={d:[0]*(limit+1) for d in (1,2,3)}
    for row in E.values():row[1]=1
    for p in primes:
        sq=[0]*p
        for y in range(p):sq[y*y%p]+=1
        for d,row in E.items():
            ap=p-sum(sq[(x**3-d*d*x)%p] for x in range(p))
            power=p
            prev,now=1,ap
            while power<=limit:
                for m in range(1,limit//power+1):
                    if m%p:row[m*power]=row[m]*now
                prev,now=now,ap*now-p*prev
                power*=p
    # K1=A B; K2=A C; K3=A(2B9-B)+3 A9(3B9-2B).
    def kernel(scaleA=1,scaleB=1,alternate=True):
        out=[0]*(limit+1)
        for a in range(1,isqrt(limit//scaleA)+1,2):
            for c in range(0,isqrt(limit//(4*scaleB))+1):
                index=scaleA*a*a+4*scaleB*c*c
                if index<=limit:
                    out[index]+=(1 if c==0 else 2)*a*(-1)**((a-1)//2+(c if alternate else 0))
        return out
    k1=kernel()
    k2=kernel(alternate=False)
    k3=[2*v-u+9*x-6*w for u,v,w,x in zip(k1,kernel(1,9),kernel(9,1),kernel(9,9))]
    for d,K in enumerate((k1,k2,k3),start=1):
        assert [a if gcd(i,6)==1 else 0 for i,a in enumerate(K)]==E[d]
    # Stronger modular test for the four excluded square classes.
    exclusions=[]
    for d,b1,m in [(2,2,16),(3,2,27),(3,3,9),(3,6,9)]:
        squares={z*z%m for z in range(m)}
        b2=4*d*d//b1
        candidates=[(u,v) for u,v in product(range(m),repeat=2)
                    if gcd(gcd(u,v),m)==1 and (b1*u**4+b2*v**4)%m in squares]
        assert not candidates
        exclusions.append([d,b1,m])
    # The coefficients for each edge are a product, not the pointwise sum.
    for i,j in combinations((1,2,3),2):
        for p in primes:
            if pow(i*j,(p-1)//2,p)==1:
                assert E[i][p]==E[j][p]
            else:
                assert E[i][p]==-E[j][p]
    return {"good_primes_per_curve":len(primes),"coefficient_bound":limit,
            "compared_indices_coprime_to_6_per_curve":sum(gcd(n,6)==1 for n in range(1,limit+1)),
            "excluded_classes_d_class_modulus":exclusions}

def logic():
    exact=set()
    union=set()
    for x,y,z in product((0,1),repeat=3):
        a,b,c=x+y,x+z,y+z
        exact.add((a,b,c))
        union.add((bool(a),bool(b),bool(c)))
        assert a+b-c==2*x
    assert len(exact)==8 and len(union)==5
    return {"inputs":8,"sum_images":len(exact),"union_images":len(union)}

def ribbon():
    # Intersection labels 0..9 in the four cells of the 2x2 incidence matrix
    # [0,1,2]  [3,4]
    # [5,6]    [7,8,9]
    # Fix 0,1,2,5,6 in the first column, 3,4,7,8,9 in the second.
    # Permutations of labels in each cell allow us to impose a cyclic order
    # inside each column (two possible unsigned words). Rows run over all orders.
    rows = [range(5),range(5,10)]
    def rot(xs):
        return [(xs[0],)+p for p in permutations(xs[1:])]
    def waves(a,sg):
        return any(side[i]==side[j] and sg[i]!=sg[j] for i,j in zip(a,a[1:]+a[:1]))
    # b columns each has 3 occurrences of one index and 2 of the other.
    first = [(0,1,2,5,6),(0,1,5,2,6)]
    second= [(7,8,9,3,4),(7,8,3,9,4)]
    hist = Counter()
    counts=Counter()
    for sg in product((-1,1), repeat=10):
        if abs(sum(sg[:3])*sum(sg[7:])-sum(sg[3:5])*sum(sg[5:7]))!=1:
            continue
        counts['signs']+=1
        side=[0]*3+[1,1,0,0]+[1]*3
        perms=[[p for p in rot(row) if not waves(p,sg)] for row in rows]
        side=[0]*5+[1]*5
        for c,d in product(first,second):
            counts['orders_before_wave_filter']+=24**2
            if waves(c,sg) or waves(d,sg):continue
            # Darts 2i and 2i+1 are the minus/plus copies of intersection i.
            rev=[None]*20
            for col in [c,d]:
                for i,j in zip(col,col[1:]+col[:1]):
                    u=2*i+(sg[i]>0)
                    v=2*j+(sg[j]<0)
                    rev[u]=v; rev[v]=u
            for a,b in product(*perms):
                turn=[None]*20
                for row in [a,b]:
                    for i,j in zip(row,row[1:]+row[:1]):
                        turn[2*i+1]=2*j+1
                        turn[2*j]=2*i
                # Count components of the graph from its edge and rotation permutations.
                seen=set()
                components=0
                for i in range(20):
                    if i in seen: continue
                    components+=1
                    stack=[i]
                    while stack:
                        j=stack.pop()
                        if j not in seen:
                            seen.add(j); stack.extend((rev[j],turn[j]))
                seen=set()
                faces=0
                for i in range(20):
                    if i in seen:continue
                    faces+=1
                    while i not in seen:
                        seen.add(i)
                        i=turn[rev[i]]
                chi=4-10+faces
                assert (2*components-chi)%2==0
                genus=components-chi//2
                hist[genus]+=1
    return dict(counts=counts,genus=hist)
if __name__=="__main__":
    report={f.__name__:f() for f in (triangles,rh,wilson,ns,hodge,bsd,ribbon,logic)}
    assert not report["ribbon"]["genus"][0]
    print(json.dumps(report,indent=2))
