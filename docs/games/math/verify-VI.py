"""S42-VI. Python 3.9+. Вызов без аргументов проверяет примеры.
Для точного восстановления передайте 11 чисел в порядке
12 13 14 15 23 24 25 34 35 45 T. Допустимы дроби вида 3/5.
"""
import sys, json
from fractions import Fraction as Q
from itertools import product, permutations, combinations
from collections import Counter
from functools import lru_cache
from math import isqrt, gcd, comb
if not __debug__:
    raise RuntimeError('Уберите ключ -O')

pairs=list(combinations(range(5),2))
mat=[tuple(int(i in e) for i in range(5)) for e in pairs]+[(1,)*5]
def record(v):
    return [v[i]+v[j] for i,j in pairs]+[sum(v)]

@lru_cache(None)
def inverse(indices):
    rows=[list(map(Q,mat[k]))+[Q(i==j) for j in range(5)] for i,k in enumerate(indices)]
    for i in range(5):
        pivot=next((j for j in range(i,5) if rows[j][i]),None)
        if pivot is None:return None
        rows[pivot],rows[i]=rows[i],rows[pivot]
        rows[i]=[v/rows[i][i] for v in rows[i]]
        for j in range(5):
            if i!=j:
                rows[j]=[a-rows[j][i]*b for a,b in zip(rows[j],rows[i])]
    return [r[5:] for r in rows]

def multiply(B,y):
    return tuple(sum(a*b for a,b in zip(r,y)) for r in B)

@lru_cache(None)
def basis_of(indices):
    return next((b for b in combinations(indices,5) if inverse(b) is not None),None)

def decode(y):
    if len(y)!=11:raise ValueError('Требуется ровно одиннадцать показаний')
    y=tuple(map(Q,y))
    candidates=set()
    for keep in combinations(range(11),9):
        b=basis_of(keep)
        v=multiply(inverse(b),[y[k] for k in b])
        u=record(v)
        if all(u[k]==y[k] for k in keep):candidates.add(v)
    if not candidates: return None
    assert len(candidates)==1
    v=candidates.pop()
    return v,tuple(j+1 for j,(u,w) in enumerate(zip(record(v),y)) if u!=w)

def noisy(y,eps):
    """Проекции множества решений на координатные оси, через вершины многогранников."""
    if len(y)!=11:raise ValueError('Требуется ровно одиннадцать показаний')
    eps=Q(eps)
    if eps<0:raise ValueError('Отрицательный допуск')
    y=list(map(Q,y))
    lo=hi=None
    for b in combinations(range(11),5):
        inv=inverse(b)
        if inv is None:continue
        for signs in product((-1,1),repeat=5):
            v=multiply(inv,[y[i]+eps*z for i,z in zip(b,signs)])
            if sum(abs(a-c)<=eps for a,c in zip(record(v),y))<9: continue
            if lo is None:
                lo=hi=v
            else:
                lo=tuple(map(min,lo,v))
                hi=tuple(map(max,hi,v))
    if lo is None:return None
    assert all(t-s<=8*eps for s,t in zip(lo,hi))
    return lo,hi,tuple((s+t)/2 for s,t in zip(lo,hi))



def five():
    common=list(combinations(range(11),7))
    assert all(basis_of(s) for s in common)
    x=(0,0,0,1,1)
    for a,b in combinations(range(11),2):
        y=record(x)
        y[a]-=11
        y[b]+=15
        assert decode(y)==(x,(a+1,b+1))
    assert decode(record(x))==(x,())
    for i in range(11):
        y=record(x)
        y[i]+=Q(1,3)
        assert decode(y)==(x,(i+1,))
    # Any vertex of the intersection of seven strips has five
    # independent active equalities with right sides in {-1,1}.
    bound=vertices=0
    for b in combinations(range(11),5):
        inv=inverse(b)
        if inv is None:continue
        for signs in product((-1,1),repeat=5):
            v=multiply(inv,signs)
            if sum(abs(t)<=1 for t in record(v))>=7:
                vertices+=1
                bound=max(bound,max(map(abs,v)))
    assert bound==4
    h=(-4,-4,3,3,3)
    y=record(h)
    assert sum(abs(t)==1 for t in y)==7
    assert sum(t!=0 for t in record((1,0,0,0,0)))==5
    # Four exceptional edges are 12,34,35,45. Split 12,34 versus 35,45.
    y=[0 if abs(a)==1 else a if i in (0,7) else -a for i,a in enumerate(record(h))]
    lo,hi,mid=noisy(y,1)
    assert hi[0]-lo[0]==8 and mid[0]==0
    return dict(worst_case_y=y,intervals=list(zip(map(str,lo),map(str,hi))),rank_five_subsets=len(common),tested_exact_patterns=67,
                feasible_signed_bases=vertices,sharp_noise_constant=int(bound))

def rh():
    # Algebraic check of the exponent comparison after cubing.
    for a in range(3,203):
        for b in range(1,a):
            assert a*a*b<a**3
    return {"exponent_checks":sum(range(2,202))}

def ym():
    m=[[sum(Q(comb(5,j),16)*Q(j,6)**k for j in range(t,6,2))
        for k in range(6)] for t in (0,1)]
    assert m[0][:5]==m[1][:5] and m[0][5]!=m[1][5]
    return {"moments":[list(map(str,x)) for x in m]}

def ns():
    L=100000
    p=[(j*L,1,j%2) for j in range(1,6)]
    modes=p+[tuple(-v for v in k) for k in p]
    sq=lambda k:sum(x*x for x in k)
    count=0
    for u,v in product(modes,repeat=2):
        s=sq([x+y for x,y in zip(u,v)])
        if not s:continue
        dot=sum(x*y for x,y in zip(u,v))
        assert s>=L*L
        assert (sq(u)*sq(v)-dot**2)*L*L<=16*sq(u)*s
        count+=1
    assert 8*81*4<L
    return {"ordered_nonopposite_pairs":count,"L":L}

def hodge():
    total={}
    for d,pattern in [(4,(1,1,2)),(5,(1,1,3))]:
        rows=[w for w in product(range(1,d),repeat=3) if sum(w)%d==0]
        for w in rows:
            u,=[k for k in range(1,d) if sorted(w)==sorted(k*x%d for x in pattern)]
            assert (sum(w)==d)==(u in ([1] if d==4 else [1,2]))
        total[d]=len(rows)
    assert len({(i%4,i%5) for i in range(20) if gcd(i,20)==1})==8
    return {"characters":total,"joint_units":8}

def logic():
    data=[[row for row in product((0,1),repeat=5) if sum(row)%2==t] for t in range(2)]
    for k in range(1,5):
        for cols in combinations(range(5),k):
            a,b=[Counter(tuple(row[j] for j in cols) for row in table) for table in data]
            assert a==b and set(a.values())=={2**(4-k)}
    assert [sum((-1)**sum(row) for row in table) for table in data]==[16,-16]
    return dict(equal_projections=30,rows=32)


def bsd():
    assert 25**2==5**3+100*5
    # Modulo 125, the implied divisibility of u and v is visible.
    m=125
    sq={i*i%m for i in range(m)}
    assert not any((2*u**4+50*v**4)%m in sq for u,v in product(range(m),repeat=2)
                   if u%5 or v%5)
    def ch(n):
        return (0,1,-1,-1,1)[n%5]
    for a in range(1,5):
        b,=[b for b in range(1,5) if (1+32*a*b)%5==0]
        assert ch(a)==-ch(b)
        h=(1+32*a*b)//5
        assert 5*h-32*a*b==1
        assert (160*a,-5*h+32*a*b,800,-5*32*b+160*b)==(160*a,-1,800,0)
    nmax=4096
    k=[0]*(nmax+1)
    for j in range(32):
        for z in range(-32,33):
            n=(2*j+1)**2+4*z*z
            if n<=nmax:k[n]+=ch(n)*(2*j+1)*(-1)**(j+abs(z))
    assert [(n,a) for n,a in enumerate(k[:29]) if a]==[(1,1),(9,-3),(13,-6),(17,-2)]
    e=[0]*(nmax+1)
    e[1]=1
    primes=[p for p in range(3,nmax+1) if p!=5 and all(p%j for j in range(2,isqrt(p)+1))]
    for p in primes:
        counts=[0]*p
        for j in range(p): counts[j*j%p]+=1
        ap=p-sum(counts[(x**3-25*x)%p] for x in range(p))
        power=p
        prev,now=1,ap
        while power<=nmax:
            for d in range(1,nmax//power+1):
                if d%p: e[d*power]=e[d]*now
            prev,now=now,ap*now-p*prev
            power*=p
    assert e==k
    r,l=Q(81,100),Q(11,50)
    assert r*(1+l+l*l/2)>1
    assert l*l*200<Q(314,100)**2<Q(22,7)**2<Q(9,40)**2*200
    tail=sum(Q(a,n)*r**n/l for n,a in [(9,3),(13,6),(17,2)])+2*r**29/(l*(1-r**4))
    assert tail<Q(21,50)<Q(31,49)
    return {"primes":len(primes),"indices":nmax,"modulus":m,
            "tail_upper":str(tail),"half_derivative_lower":str(Q(31,49)-Q(21,50))}

def representation(sg,r,s):
    # A permutation witness for a nontrivial group. Labels 0..4.
    ident=tuple(range(5))
    def comp(u,v):return tuple(u[i] for i in v)
    def inverse_perm(v):return tuple(v.index(i) for i in ident)
    def eval_word(col,x,y):
        out=ident
        for i,j in col:
            t=x if i<7 else y
            out=comp(out,t if sg[i]>0 else inverse_perm(t))
        return out
    x=(1,2,3,4,0)
    for y in permutations(ident):
        if eval_word(r,x,y)==eval_word(s,x,y)==ident:
            return x,y
    raise AssertionError('Нет свидетельства')


def trial(N):
    a,b,c,d=N
    cells=[tuple(range(i,i+j)) for i,j in [(0,a),(a,b),(a+b,c),(a+b+c,d)]]
    X,Y,Z,W=cells
    def rotations(group):
        return [(group[0],)+p for p in permutations(group[1:])]
    def words(u,v):
        for x in product(range(2),repeat=len(u)+len(v)):
            if sum(x)==len(v) and x==min(x[i:]+x[:i] for i in range(len(x))):
                streams=[iter(u),iter(v)]
                yield tuple(next(streams[i]) for i in x)
    def neighbors(w):
        return list(zip(w,w[1:]+w[:1]))
    def prep(ws):
        return [(neighbors(w),[(i,j) for i,j in neighbors(w) if side[i]==side[j]]) for w in ws]
    side=[0]*a+[1]*b+[0]*c+[1]*d
    rows=[prep(rotations(x)) for x in [X+Y,Z+W]]
    side=[0]*(a+b)+[1]*(c+d)
    cols=[prep(words(u,v)) for u,v in [(X,Z),(Y,W)]]
    witness=[]
    hist=Counter()
    steps=Counter()
    for sg in product((-1,1),repeat=12):
        A,B,C,D=[sum(sg[i] for i in cell) for cell in cells]
        if abs(A*D-B*C)!=1:continue
        steps['det']+=1
        if min(A,B,C)<0:continue
        steps['kept']+=1
        def allowed(data):
            return [edges for edges,pairs in data if all(sg[i]==sg[j] for i,j in pairs)]
        left,right=map(allowed,cols)
        if not left or not right: continue
        lo,hi=map(allowed,rows)
        moves=[]
        for p,q in product(lo,hi):
            turn=[0]*24
            for i,j in p+q:
                turn[2*i+1]=2*j+1
                turn[2*j]=2*i
            moves.append((turn,p,q))
        for r,s in product(left,right):
            rev=[0]*24
            for i,j in r+s:
                x=2*i+(sg[i]>0)
                y=2*j+(sg[j]<0)
                rev[x]=y
                rev[y]=x
            for turn,p,q in moves:
                seen=[0]*24
                faces=0
                for i in range(24):
                    if seen[i]:continue
                    faces+=1
                    while not seen[i]:
                        seen[i]=1
                        i=turn[rev[i]]
                hist[faces]+=1
                if faces>=10:
                    assert faces==10
                    if N==(4,3,3,2):
                        assert min(sg)==1
                        col_moves=sum((i<a+b)!=(j<a+b) for i,j in r+s)
                        row_moves=sum((i in X+Z)!=(j in X+Z) for i,j in p+q)
                        assert max(col_moves,row_moves)==10
                        steps["shortenable"]+=1
                    else:
                        x,y=representation(sg,r,s)
                        steps["nontrivial"]+=1
                        witness.append(dict(negative=[i for i,v in enumerate(sg) if v<0],
                            words=[[i for i,j in w] for w in [r,s,p,q]],x=x,y=y))
                        # Connectivity after cutting both rows, directly on darts.
                        seen=set()
                        stack=[0]
                        while stack:
                            i=stack.pop()
                            if i not in seen:
                                seen.add(i)
                                stack.extend([turn[i],rev[i]])
                        assert len(seen)==24
    return dict(faces=hist,steps=steps,witness=witness)

def topology():
    choices=[n for n in product(range(2,6),repeat=4) if sum(n)==12
             for a,b,c,d in [n] if a+b>=c+d and a+c>=b+d and
             min(c+d,b+d)>=5 and (a*d-b*c)%2]
    assert choices==[(4,3,3,2),(5,2,2,3)]
    data=[trial(n) for n in choices]
    assert data[0]['steps']['shortenable']==10 and data[1]['steps']['nontrivial']==2
    return data

if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=='--noise':
        result=noisy(sys.argv[3:],sys.argv[2])
        if result is None:
            print('Совместимых решений при данном допуске нет.')
        else:
            lo,hi,mid=result
            for j in range(5):
                print('x'+str(j+1), 'границы',lo[j],hi[j],'середина',mid[j])
    elif len(sys.argv)>1:
        ans=decode(sys.argv[1:])
        if ans is None:
            print('Совместимых решений при двух ошибках нет.')
        else:
            x,bad=ans
            print('Вершины',*map(str,x))
            print('Исправленные позиции с нумерацией от 1',*bad)
            print('Исправленная запись',*map(str,record(x)))
    else:
        print(json.dumps({f.__name__:f() for f in (five,rh,ym,ns,hodge,bsd,topology,logic)},
                         indent=2,sort_keys=True))

