"""S42-V. Целочисленные и рациональные проверки. python3 -B verify-V.py"""
import json
from collections import Counter
from itertools import combinations, permutations, product
from math import isqrt, gcd, comb
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Требуется выполнение assert, отключите -O")


def control():
    pairs=list(combinations(range(4),2))
    opposite=[(0,5),(1,4),(2,3)]
    def code(x):
        return [x[i]+x[j] for i,j in pairs]
    tests=0
    for x in product(range(-1,2),repeat=4):
        correct=code(x)
        for bad,delta in product(range(6),(-5,-2,-1,1,2,5)):
            b=correct.copy()
            b[bad]+=delta
            sums=[b[i]+b[j] for i,j in opposite]
            total=sorted(sums)[1]
            k,=[p for p,z in enumerate(sums) if z!=total]
            choices=[]
            for index in opposite[k]:
                v=b.copy()
                v[index]-=sums[k]-total
                anchor=Q(v[2]+v[4]+v[5]-total,2)
                root=Q(v[0]+v[1]-v[3],2)
                reconstructed=(root,v[0]-root,v[1]-root,v[2]-root)
                assert code(reconstructed)==v and anchor==reconstructed[3]
                choices.append((index,anchor))
            assert [i for i,a in choices if a==x[3]]==[bad]
            assert abs(choices[0][1]-choices[1][1])==Q(abs(delta),2)
            tests+=1
    observed=[1,1,0,0,0,0]
    assert [sum(i!=j for i,j in zip(observed,code(x))) for x in [(0,0,0,0),(1,0,0,0)]]==[2,1]
    return {"single_errors_corrected":tests,"two_error_ambiguity":True}


def rh():
    w=[1,2,2,1]
    co=[sum(w[i]*w[i+k] for i in range(4-k))*(1 if k==0 else 2) for k in range(4)]
    assert co==[10,16,8,2]
    for i in range(-500,501):
        x=Q(i,500)
        assert 10+16*x+8*(2*x*x-1)+2*(4*x**3-3*x)==2*(1+x)*(1+2*x)**2>=0
    assert 10-Q(160,11)+1<0 and Q(2,8)==Q(1,4)
    return {"cosine_coefficients":co,"rational_cosines":1001}


def ym():
    moments=[]
    for parity in (0,1):
        moments.append([sum(Q(comb(4,j),8)*Q(j,5)**k for j in range(parity,5,2))
                        for k in range(5)])
    assert moments[0][:4]==moments[1][:4] and moments[0][4]!=moments[1][4]
    for m in moments:
        assert all(m[j]*m[j+2]>=m[j+1]**2 for j in (0,1))
    n=0
    for i,j in product(range(1,31),range(1,31)):
        root=1+Q(j,10)
        a=1/root**2+(1-1/root**2)*Q(i,30)
        b=root**2*a
        assert (b-1)*(1-a)/(b-a)<=(root-1)/(root+1)
        n+=1
    return {"TV_chords":n,"moments":[list(map(str,m)) for m in moments]}


def ns():
    L=200
    pos=[(L,L,L),(L,-L,-L),(-L,L,-L),(-L,-L,L+1)]
    modes=pos+[tuple(-x for x in k) for k in pos]
    norm=lambda k:sum(i*i for i in k)
    d2=min(v for k,l in product(modes,repeat=2)
           if (v:=norm([a+b for a,b in zip(k,l)])))
    n2=3*L**2
    for k in modes:
        assert norm(k)>=n2 and (norm(k)-n2-1)**2<=4*n2
    assert d2>=399**2 and 4*3**4<399
    return {"squared_radii":sorted(set(map(norm,modes))),"min_nonzero_squared_sum":d2,
            "upper_bound_residual_factor":"81/399"}


def hodge():
    for a,b in product((-1,1),repeat=2):
        x=[a,b,a*b]
        assert sum(Q(1+i,2) for i in x)-2*Q(1+sum(x),4)==1
    for n in range(2,101):
        assert (n-2)<n-1 and max(n-3,0)<n-1
    for u,v in product(range(-10,11),repeat=2):
        assert (-u**4)*v**4-(-v**4)*u**4==0
    return {"characters":4,"induction_steps_tested":99,"quartic_cancellations":441}


def logic():
    tables=[]
    for bit in (0,1):
        rows=[(a,b,c,a^b^c^bit) for a,b,c in product(range(2),repeat=3)]
        tables.append(rows)
    for k in (1,2,3):
        for columns in combinations(range(4),k):
            x,y=[Counter(tuple(row[i] for i in columns) for row in table) for table in tables]
            assert x==y and set(x.values())=={2**(3-k)}
    parity=[sum((-1)**sum(row) for row in table)//8 for table in tables]
    assert parity==[1,-1] and set(tables[0]).isdisjoint(tables[1])
    return {"shared_proper_nonempty_marginals":14,"full_parities":parity}


def bsd():
    limit=4096
    primes=[p for p in range(5,limit+1) if all(p%d for d in range(2,isqrt(p)+1))]
    # Omit 2 and 3 on all four sides. Build the Euler coefficients independently.
    E={d:[0]*(limit+1) for d in (1,2,3,6)}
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
    k6=[2*v-u+9*x-6*w for u,v,w,x in zip(k2,kernel(1,9,False),kernel(9,1,False),kernel(9,9,False))]
    assert all(k6[n]==0 for n in range(0,limit+1,3))
    for d,K in zip((1,2,3,6),(k1,k2,k3,k6)):
        assert [a if gcd(i,6)==1 else 0 for i,a in enumerate(K)]==E[d]
    # Stronger modular test for the excluded square classes.
    exclusions=[]
    for d,b1,m in [(2,2,16),(3,2,27),(3,3,9),(3,6,9),(6,2,16),(6,3,9),(6,6,9)]:
        squares={z*z%m for z in range(m)}
        b2=4*d*d//b1
        candidates=[(u,v) for u,v in product(range(m),repeat=2)
                    if gcd(gcd(u,v),m)==1 and (b1*u**4+b2*v**4)%m in squares]
        assert not candidates
        exclusions.append([d,b1,m])
    # The coefficients for each edge are a product, not the pointwise sum.
    for i,j in combinations((1,2,3,6),2):
        for p in primes:
            if pow(i*j,(p-1)//2,p)==1:
                assert E[i][p]==E[j][p]
            else:
                assert E[i][p]==-E[j][p]
    assert 12**3-36*12==36**2
    classes={(-1)**a*6**b*3**c//9**(b*c) for a,b,c in product((0,1),repeat=3)}
    assert classes=={-6,-3,-2,-1,1,2,3,6}
    coeff=[-1,2,-6,9]
    dual=[Q(coeff[3],81),Q(coeff[2],27),Q(coeff[1],3),Q(coeff[0])]
    assert dual==[-Q(v,9) for v in coeff]
    h=Q(2,5)
    assert (1+h**9)/(1-h**9)**3<2 and 144*h**8<3 and 8*Q(3,7)>3
    for I,J in product((0,1),repeat=2):
        assert -1+2*I+2*J-3*I*J=={0:0,1:1,2:-1}[(2-I-J)%3]
    return {"curves":[1,2,3,6],"edges":6,"dual_coefficients":list(map(str,dual)),
            "good_primes_per_curve":len(primes),"coefficient_bound":limit,
            "compared_indices_coprime_to_6_per_curve":sum(gcd(n,6)==1 for n in range(1,limit+1)),
            "excluded_classes_d_class_modulus":exclusions}


def ribbon():
    # Matrix [[3,3],[3,2]], row labels 0..5 and 6..10
    rows=[range(6),range(6,11)]
    def rot(xs):
        return [(xs[0],)+p for p in permutations(xs[1:])]
    def waves(a,sg):
        return any(side[i]==side[j] and sg[i]!=sg[j] for i,j in zip(a,a[1:]+a[:1]))
    def necklaces(group1, group2):
        for word in sorted(set(permutations([0]*len(group1)+[1]*len(group2)))):
            if word==min(word[i:]+word[:i] for i in range(len(word))):
                streams=[iter(group1),iter(group2)]
                yield tuple(next(streams[i]) for i in word)
    first=list(necklaces(range(3),range(6,9)))
    second=list(necklaces(range(3,6),range(9,11)))
    assert (len(first),len(second))==(4,2)
    hist = Counter()
    counts=Counter()
    uncut=Counter()
    def surface_genus(rows_and_cols, sg):
        # Local directions in positive cyclic order at a positive crossing:
        # alpha+, beta+, alpha-, beta-. Reverse order at a negative crossing.
        follow=[None]*44
        for index,word in enumerate(rows_and_cols):
            kind=index//2
            for i,j in zip(word,word[1:]+word[:1]):
                left=4*i+kind
                right=4*j+kind+2
                follow[left]=4*j+(kind+2+sg[j])%4
                follow[right]=4*i+(kind+sg[i])%4
        unseen=set(range(44))
        faces=0
        while unseen:
            at=next(iter(unseen))
            faces+=1
            while at in unseen:
                unseen.remove(at)
                at=follow[at]
        assert (13-faces)%2==0
        return (13-faces)//2
    for sg in product((-1,1), repeat=11):
        if abs(sum(sg[:3])*sum(sg[9:])-sum(sg[3:6])*sum(sg[6:9]))!=1:
            continue
        counts['signs']+=1
        side=[0]*3+[1]*3+[0]*3+[1]*2
        perms=[[p for p in rot(row) if not waves(p,sg)] for row in rows]
        side=[0]*6+[1]*5
        for c,d in product(first,second):
            counts['orders_before_wave_filter']+=120*24
            if waves(c,sg) or waves(d,sg):continue
            # Darts 2i and 2i+1 are the minus/plus copies of intersection i.
            rev=[None]*22
            for col in [c,d]:
                for i,j in zip(col,col[1:]+col[:1]):
                    u=2*i+(sg[i]>0)
                    v=2*j+(sg[j]<0)
                    rev[u]=v; rev[v]=u
            for a,b in product(*perms):
                turn=[None]*22
                for row in [a,b]:
                    for i,j in zip(row,row[1:]+row[:1]):
                        turn[2*i+1]=2*j+1
                        turn[2*j]=2*i
                # Count components of the graph from its edge and rotation permutations.
                seen=set()
                components=0
                for i in range(22):
                    if i in seen: continue
                    components+=1
                    stack=[i]
                    while stack:
                        j=stack.pop()
                        if j not in seen:
                            seen.add(j); stack.extend((rev[j],turn[j]))
                seen=set()
                faces=0
                for i in range(22):
                    if i in seen:continue
                    faces+=1
                    while i not in seen:
                        seen.add(i)
                        i=turn[rev[i]]
                chi=4-11+faces
                assert (2*components-chi)%2==0
                genus=components-chi//2
                hist[genus]+=1
                g0=surface_genus((a,b,c,d),sg)
                uncut[g0]+=1
                assert genus+2==g0
    assert counts["signs"]==936 and counts["orders_before_wave_filter"]==21565440
    assert hist=={1:1680,2:21936,3:44992,4:8576} and sum(hist.values())==77184
    assert not hist[0] and min(uncut)==3
    return dict(counts=counts,genus=hist,uncut=uncut)

if __name__=="__main__":
    print(json.dumps({func.__name__:func() for func in
                      (control,rh,ym,ns,hodge,bsd,ribbon,logic)},indent=2,sort_keys=True))
