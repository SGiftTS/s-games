"""Finite controls for S42-II. Run with Python 3.9+ without -O."""
from itertools import combinations, product
from math import comb, factorial, isqrt, gcd
from fractions import Fraction as Q
from collections import Counter
import json

if not __debug__:
    raise RuntimeError("Do not disable assertions")

def rank(rows):
    basis = {}
    for row in rows:
        r = {k:Q(v) for k,v in row.items() if v}
        while r:
            k = min(r)
            val = r[k]
            if k not in basis:
                basis[k] = {j:a/val for j,a in r.items()}
                break
            for j,a in basis[k].items():
                r[j] = r.get(j,0)-a*val
                if not r[j]:
                    del r[j]
    return len(basis)

def gram():
    I=range(7)
    arrows=[(i,j) for i in I for j in I if i!=j]
    cols=[[(int(i==k)+int(j==k)) for i,j in arrows] for k in I]
    for i,j in product(I,repeat=2):
        assert sum(a*b for a,b in zip(cols[i],cols[j]))==10*(i==j)+2
    return {"arrows":len(arrows),"symmetric_rank":rank(map(lambda r:dict(enumerate(r)),cols))}

def mobius(n):
    d=2
    m=1
    while d*d<=n:
        if n%d==0:
            n//=d
            m=-m
            if n%d==0: return 0
        d+=1
    return m if n==1 else -m

def rh():
    tests=0
    # Integer surrogate supports. Both summation orders tested independently.
    for D,B in product(range(3,19),[2,3,5,7]):
        z=D*D
        L=D*B
        def f(t):
            return (t-z)*(2*z-t)*(3*t-4*z) if z<t<2*z else 0
        def chi(k): return min(L,max(0,2*L-k))  # actual weight divided by L
        def lam(j): return 1 if j%2 else -1
        def A(k): return sum(mobius(n)*f(n*k) for n in range(1,2*z//k+1))
        a=[0]+[A(k) for k in range(1,2*z+1)]
        V,edge=0,0
        for d in range(1,2*z+1):
            C=sum(lam(j)*chi(j*d)*a[j*d] for j in range(1,2*z//d+1))
            if d<=D:
                tail=sum(lam(j)*(chi(j*d)-L)*a[j*d] for j in range(1,2*z//d+1))
                assert C==tail
                edge+=mobius(d)*C
            else:
                V-=mobius(d)*C
                for j in range(1,(2*L-1)//d+1):
                    assert j<2*B
                    if j*d<2*z:
                        assert 2*B*(z//(j*d)+1)>D
                        assert (2*z-1)//(j*d)<2*D
        assert V-L*(2*a[2]-a[1])==edge
        tests+=1
    # |coefficients| of x(x-1)...(x-r+1)
    c=[1]
    for r in range(1,101):
        c=[(r-1)*u+v for u,v in zip(c+[0],[0]+c)]
        assert sum(c[l]*factorial(l) for l in range(r+1))<=sum(c[l]*r**l for l in range(r+1))<=4**r*factorial(r)
    return {"surrogate_windows":tests,"derivative_orders":100}

def ym():
    starts=Counter()
    usage=Counter()
    for t in combinations(range(7),3):
        for i in t:
            starts[i]+=1
            usage.update(combinations(t,2))
    assert len(usage)==21 and set(usage.values())==set(starts.values())=={15}
    vectors=list(product((-1,0,1),repeat=7))
    for v in vectors:
        energy=sum((a+b)**2 for a,b in combinations(v,2))
        assert energy==5*sum(a*a for a in v)+sum(v)**2
    count=0
    for L,B,S in product(range(1,6),range(-9,10),range(1,8)):
        A=Q(B*B,L)+S
        c=Q(S,1+Q(B,L)**2)
        t=min(c,L)/2
        assert A>=t and L>=t and (A-t)*(L-t)>=B**2
        count+=1
    return {"triangle_routes":sum(starts.values()),"test_vectors":len(vectors),"positive_block_tests":count}

def ns():
    # Exact heat on a finite Dirichlet path. Laplacian diagonal -2.
    # This is a control of the Duhamel expansion, not a PDE solver.
    def lap(v):
        w=[0]+v+[0]
        return [w[i]+w[i+2]-2*w[i+1] for i in range(len(v))]
    cmul=lambda z:(z[1],-z[0])  # multiply by -i
    cases=0
    for n in range(2,19):
        v0=[1]+[0]*(n-1)
        g=[0]*(n-1)+[1]
        vjets=[v0]
        wjets=[list(zip(g,[0]*n))]
        for r in range(n):
            vjets.append(lap(vjets[-1]))
            aa,bb=zip(*wjets[-1])
            u=list(zip(lap(list(aa)),lap(list(bb))))
            for h in range(r+1):
                for j in range(n):
                    x,y=cmul(wjets[r-h][j])
                    m=comb(r,h)*vjets[h][j]
                    u[j]=(u[j][0]+m*x,u[j][1]+m*y)
            wjets.append(u)
        assert all(z[1]==0 for w in wjets[:n] for z in w)
        assert sum(z[1] for z in wjets[n])==-(2**(n-1))
        cases+=1
    return {"finite_heat_paths":cases,"first_distinguishing_orders":[2,18]}

def hodge():
    out=[]
    for r in range(1,6):
        N=2*r
        weight_zero=list(combinations(range(N),r))
        # Replace one b by a.
        raising=rank(({tuple(sorted(A+(q,))):1 for q in range(N) if q not in A} for A in weight_zero))
        inv=len(weight_zero)-raising
        def vectors():
            for A in weight_zero:
                stack=[]
                pairs=[]
                for i in range(N):
                    if i in A:
                        stack.append(i)
                    elif stack:
                        pairs.append((stack.pop(),i))
                    else:
                        break
                if len(pairs)!=r: continue
                vector={}
                for bits in product((0,1),repeat=r):
                    key=tuple(sorted(p[d] for p,d in zip(pairs,bits)))
                    vector[key]=(-1)**sum(bits)
                image=Counter()
                for a,c in vector.items():
                    for j in range(N):
                        if j not in a: image[tuple(sorted(a+(j,)))]+=c
                assert not any(image.values())
                yield vector
        assert rank(vectors())==inv==comb(N,r)-comb(N,r-1)
        out.append(inv)
    return {"tensor_invariants":out}

def bsd():
    limit=4096
    primes=[p for p in range(2,limit+1) if all(p%j for j in range(2,isqrt(p)+1))]
    coeff=[0]*(limit+1)
    coeff[1]=1
    counts=0
    for p in primes:
        if p==2: continue
        # Independent point count using multiplicity of the square map.
        squares=[0]*p
        for y in range(p): squares[y*y%p]+=1
        ap=p-sum(squares[(x*x*x-x)%p] for x in range(p))
        if p%4==1:
            assert (p+1-ap)%8==0
        else:
            assert ap==0
        counts+=1
        power=p
        prev,now=1,ap
        while power<=limit:
            for d in range(1,limit//power+1):
                if d%p!=0: coeff[d*power]=coeff[d]*now
            power*=p
            prev,now=now,ap*now-p*prev
    gauss=[0]*(limit+1)
    theta=[0]*(limit+1)
    R=isqrt(limit)
    for a,b in product(range(-R,R+1),repeat=2):
        n=a*a+b*b
        if n<=limit and a%2 and b%2==0 and (a+b)%4==1: gauss[n]+=a
    for k,c in product(range(R//2+1),range(-R//2,R//2+1)):
        n=(2*k+1)**2+4*c*c
        if n<=limit: theta[n]+=(-1 if (k+c)%2 else 1)*(2*k+1)
    assert coeff==gauss==theta
    # Euler products from the two Jacobi products, truncated as polynomials.
    L=256
    jac=[0]*(L+1);jac[1]=1
    for n in range(1,L//4+1):
        for _ in range(4 if n%2==0 else 2):
            for i in range(L,4*n-1,-1): jac[i]-=jac[i-4*n]
    assert jac==coeff[:L+1]
    return {"good_primes":counts,"matching_coefficients":limit,"Jacobi_product_coefficients":L}

def pc():
    def mul(A,B):
        return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)
    I=tuple(tuple(int(i==j) for j in range(3)) for i in range(3))
    for orders in product((2,3),repeat=3):
        # Twice the Gram matrix; includes the singular affine case (3,3,3).
        G=[[2 if i==j else (2-orders[3-i-j]) for j in range(3)] for i in range(3)]
        R=[tuple(tuple(I[i][j]-(G[k][j] if i==k else 0) for j in range(3)) for i in range(3)) for k in range(3)]
        A=[mul(R[(i+1)%3],R[(i+2)%3]) for i in range(3)]
        for M,p in zip(A,orders):
            X=I
            for _ in range(p):
                assert M!=I
                X=mul(X,M)
            assert X==I
        assert mul(mul(A[0],A[1]),A[2])==I
    count=0
    for a,b,c,d in product(range(-8,9),repeat=4):
        if abs(a*d-b*c)!=1 or abs(b)!=1: continue
        # Column one is the meridian. Twist makes it (0,+/-1).
        k=-a//b
        assert (a+k*b)==0 and abs(c+k*d)==1
        count+=1
    return {"triangle_presentations":8,"solid_torus_maps":count}

def logic():
    groups={}
    for s in product((-1,0,1),repeat=7):
        key=tuple(x-y for x,y in combinations(s,2))
        groups.setdefault(key,set()).add((len(set(s))==1,all(v==1 for v in s)))
    assert all(len({a for a,b in states})==1 for states in groups.values())
    assert sum(len(states)>1 for states in groups.values())==1
    return {"antisymmetric_records":len(groups),"conflicted_records_for_all_plus":1}

if __name__=="__main__":
    print(json.dumps({f.__name__:f() for f in (gram,rh,ym,ns,hodge,bsd,pc,logic)},indent=2))

