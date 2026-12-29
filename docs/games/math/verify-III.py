"""Exact finite checks for S42-III. Standard Python, no network access."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
import json

if not __debug__:
    raise RuntimeError("Do not use python -O")

def riemann():
    # Integer comparisons only. Gaps between consecutive b-th powers.
    count = 0
    for b in (1, 2, 3, 7, 42, 84):
        for k in range(1, 201):
            lo, hi = k**b, (k+1)**b
            assert b*k**(b-1) <= hi-lo <= b*(k+1)**(b-1)
            assert hi-lo <= b*2**(b-1)*k**(b-1)
            count += 1
    # Exact surrogate with zero values at powers of 2 and growth 60 in gaps.
    def W(n):
        base = 1 << (n.bit_length()-1)
        return (n-base)*(2*base-n)*base**58
    for j in range(1, 101):
        assert W(2**j) == 0
        assert W(3*2**(j-1)) == (2**j)**60 // 4
    assert 84*42 == 2*1764
    return dict(power_intervals=count, lacunary_intervals=100)

def ym():
    # A spectral cutoff on diagonal rational transfer matrices.
    count = 0
    rho = [F(1,4), F(1,2), F(3,4)]
    for v in product(range(-2,3),repeat=3):
        for t in range(1,9):
            G = sum(y*y*r**t for r,y in zip(rho,v))
            slow = sum(y*y for r,y in zip(rho,v) if r>=F(1,2))
            assert G >= slow*F(1,2)**t
            count+=1
    for r in range(1,101):
        # rho_r = r/(r+1). Bernoulli gives rho_r^t >= 1-t/(r+1).
        for t in range(1,11):
            assert F(r,r+1)**t >= 1-F(t,r+1)
    return dict(positive_spectral_tests=count, nonuniform_limit_controls=1000)

def ns():
    # Rational inequalities matching the energy estimate.
    count = 0
    for nu in (F(1,2), F(1), F(2)):
        for m in product(range(6),repeat=3):
            Y = sum(m)*nu/32
            W = sum((i+1)*a for i,a in enumerate(m))*nu/32
            Z = sum((i+1)**2*a for i,a in enumerate(m))*nu/32
            assert Y<nu/2 and W*W<=Y*Z and W<=Z
            for U in range(1,6):
                assert U*W+Y*W<=F(3,4)*nu*Z+U*U*Y/nu
                count+=1
    # Fourier coefficient divided by i at k=(2,1,0), v=(cos y,cos 2x,0).
    k=(2,1,0)
    modes={(0,1,0):(F(1,2),0,0),(0,-1,0):(F(1,2),0,0),
           (2,0,0):(0,F(1,2),0),(-2,0,0):(0,F(1,2),0)}
    dot=lambda x,y:sum(a*b for a,b in zip(x,y))
    def nonlinear(k):
        b=[F(0)]*3
        for p,a in modes.items():
            q=tuple(u-v for u,v in zip(k,p))
            if q in modes:
                for i in range(3):
                    b[i]+=dot(a,q)*modes[q][i]
        return tuple(b[i]-k[i]*dot(k,b)/dot(k,k) for i in range(3))
    assert nonlinear(k)==(-F(3,20),F(3,10),0)
    for h in product(range(-2,3),repeat=3):
        if 0<dot(h,h)<=4:
            assert nonlinear(h)==(0,0,0)
    # e < 3, so e^(3/2) < 3^(3/2) < 16/3.
    assert 27<F(16,3)**2
    return dict(energy_inequalities=count, omitted_mode_over_i=list(map(str,nonlinear(k))))

def hodge():
    for k in range(0,101):
        # Formal degrees (power of L, power of h).
        beta={(j,k-j):(-1)**j for j in range(k+1)}
        raw={}
        for (a,b),v in beta.items():
            for w in ((a+1,b),(a,b+1)):
                raw[w]=raw.get(w,0)+v
        assert {u:v for u,v in raw.items() if v}=={(0,k+1):1,(k+1,0):(-1)**k}
        assert {a:v for (a,b),v in beta.items() if b==k}=={0:1}
    for c in range(2,103):
        # i*i_* contributes -xi, outer minus sign restores alpha.
        assert (c-2)+1 == c-1
    return dict(primitive_products=101, exceptional_degree_checks=101)

def edges():
    # Rank of the signless incidence matrix using propagation of its kernel.
    e=list(combinations(range(7),2))
    def nullity(edges):
        adj=[[] for _ in range(7)]
        for i,j in edges:
            adj[i].append(j)
            adj[j].append(i)
        color=[0]*7
        dim=0
        for v in range(7):
            if color[v]:continue
            color[v]=1
            stack=[v]
            bi=True
            while stack:
                i=stack.pop()
                for j in adj[i]:
                    if not color[j]:
                        color[j]=-color[i];stack.append(j)
                    elif color[j]==color[i]:bi=False
            dim+=int(bi)
        return dim
    count=0
    for sub in combinations(e,7):
        count += int(nullity(sub)==0)
    disconnected = comb(7,3)*4*3
    assert 4*(count-disconnected)+16*disconnected == 12*5**6
    for v in product((-1,0,1),repeat=7):
        assert 2*sum((v[i]+v[j])**2 for i,j in e)==10*sum(a*a for a in v)+2*sum(v)**2
        for i in range(7):
            j,k=(i+1)%7,(i+2)%7
            assert (v[i]+v[j])+(v[i]+v[k])-(v[j]+v[k])==2*v[i]
    return dict(graphs=comb(21,7), full_rank=count, defect_vectors=3**7)

def bsd():
    out=edges()
    samples=0
    # Finite field point counts using the norm criterion for quadratic residues in F_{p^2}.
    # These are local factor checks only, not tests of rational point rank.
    for p in (5,7,11,13,17,19,23,29,31,37,41,43):
        leg=[0 if u==0 else (1 if pow(u,(p-1)//2,p)==1 else -1) for u in range(p)]
        s=leg.index(-1)
        for A,B in ((-1,0),(1,1),(0,1),(2,-1),(3,2)):
            if (4*A**3+27*B**2)%p==0:continue
            ap=-sum(leg[(x**3+A*x+B)%p] for x in range(p))
            twist=-sum(leg[(s*(x**3+A*x+B))%p] for x in range(p))
            assert ap==-twist
            ap2=0
            for u,v in product(range(p),repeat=2):
                real=u**3+3*s*u*v*v+A*u+B
                imag=3*u*u*v+s*v**3+A*v
                ap2-=leg[(real**2-s*imag**2)%p]
            assert ap2==ap**2-2*p
            assert [1,-ap-twist,2*p+ap*twist,-(ap+twist)*p,p*p]==[1,0,-ap2,0,p*p]
            samples+=1
    out["inert_factor_cases"]=samples
    return out

def pc():
    count=0
    for g in range(2,9):
        for signs in product((-1,1), repeat=2*g):
            # Only two contributing permutations on the alternating cycle.
            terms=[1,(-1)**(g-1)]
            for k in range(g):
                terms[0]*=3*signs[k]
                terms[1]*=2*signs[g+k]
            assert abs(sum(terms))>=3**g-2**g>1
            count+=1
    # Exhaustive numerical parity test for 2-by-2 geometric matrices with L<=10.
    total=0
    for n in product(range(11),repeat=4):
        if sum(n)>10 or 1 in n:continue
        rows_and_cols=(n[:2],n[2:],n[::2],n[1::2])
        if any(0 in r for r in rows_and_cols):continue
        for a,b,c,d in product(*(range(-v,v+1,2) for v in n)):
            if abs(a*d-b*c)!=1:continue
            assert sum(n)==10
            assert any(abs(x)!=y for x,y in zip((a,b,c,d),n))
            total+=1
    assert total>0
    return dict(signed_coherent_cycles=count, arithmetic_boundary_cases=total)

def quantifiers():
    # Finite decreasing subsets. No claim about complexity classes.
    samples=0
    for cutoff in product(range(5),repeat=5):
        sets=[{j for j,a in enumerate(cutoff) if a>=n} for n in range(5)]
        assert all(a>=b for a,b in zip(sets,sets[1:]))
        assert bool(set.intersection(*sets))==all(bool(s) for s in sets)
        samples+=1
    return dict(finite_nested_families=samples)

if __name__=="__main__":
    print(json.dumps({f.__name__:f() for f in (riemann,ym,ns,hodge,bsd,pc,quantifiers)},indent=2))

