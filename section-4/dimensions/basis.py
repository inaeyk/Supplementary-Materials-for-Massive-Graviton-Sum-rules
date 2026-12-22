"""independent even and odd quartic representatives.
The corresponding odd calculation is in appendix-d/contacts.
Adds even Gram minors and checks lower ranks. Run python -B basis.py.
The function quotient(d,D,parity)[2] returns independent seed monomials.
"""
import itertools as it
from collections import defaultdict
from fractions import Fraction
from functools import cache

# Labels 0..2 are momenta, 3..6 are the auxiliary vectors.
# Label -1 is temporarily p4. Scalar products are taken on the leading shell.
labels = range(7)
P = 65537
def residual(indices, D):
    return (D-sum(i < 3 for i in indices), *(2-indices.count(j) for j in range(3,7)))

def dots(mult):
    """Metric pairings in a fixed basis modulo the quadratic constraints."""
    n,*z = mult
    if n<0 or min(z)<0: return
    if not any(z):
        if n%2: return
        for k in range(n//2+1):
            yield ((0,1),)*k+((0,2),)*(n//2-k)
        return
    j = next(i for i,x in enumerate(z) if x)
    z[j] -= 1
    for i in zpeers(j):
        for rest in dots((n-1,*z)):
            yield tuple(sorted(((i,j+3),)+rest))
    for k in range(j+1,4):
        if z[k]:
            z[k] -= 1
            for rest in dots((n,*z)):
                yield tuple(sorted(((j+3,k+3),)+rest))
            z[k] += 1

@cache
def zpeers(j):
    return tuple(i for i in range(3) if i != j)[:2]

@cache
def pair(i,j):
    if i>j: return pair(j,i)
    if i==j: return ()
    if i==-1:
        return tuple((-s,t) for k in range(3) for s,t in pair(k,j))
    if j<3:
        if i==0: return ((1,(0,j)),)
        return ((-1,(0,1)),(-1,(0,2)))
    if i<3:
        if i==j-3: return ()
        if i not in zpeers(j-3): return tuple((-1,(k,j)) for k in zpeers(j-3))
    return ((1,(i,j)),)

@cache
def levi(seq):
    if -1 in seq:
        return tuple((-s,t) for k in range(3) for s,t in levi(tuple(k if j==-1 else j for j in seq)))
    if len(set(seq))<len(seq): return ()
    return (( (-1)**sum(i>j for i,j in it.combinations(seq,2)),tuple(sorted(seq)) ),)

def primitives(d,D):
    for e in it.combinations(labels,d):
        for q in sorted(set(dots(residual(e,D)))):
            yield e,q

def bose_relations(keys):
    for trans in [(0,1),(1,2),(2,3)]:
        f = list(range(4))
        a,b=trans
        f[a],f[b] = b,a
        relabel = [(-1 if k==3 else k) for k in f[:3]]+[k+3 for k in f]
        for e,q in keys:
            e2=tuple(relabel[i] for i in e)
            q2=tuple((relabel[i],relabel[j]) for i,j in q)
            if e==e2 and q==q2: continue
            rel=defaultdict(int)
            rel[e,q]-=1
            for s,u in levi(e2):
                for prod in it.product(*(pair(i,j) for i,j in q2)):
                    t=s
                    for v,_ in prod: t*=v
                    rel[u,tuple(sorted(x for _,x in prod))]+=t
            yield rel

def schouten(d,D):
    for a in it.combinations(labels,d+1):
        for j in labels:
            for q in sorted(set(dots(residual(a+(j,),D)))):
                rel=defaultdict(int)
                for k,i in enumerate(a):
                    for s,t in pair(i,j):
                        rel[a[:k]+a[k+1:],tuple(sorted(q+(t,)))]+=(-1)**k*s
                yield rel

def quotient(d,D,parity,prime=P):
    """Surviving columns by highest-index sparse elimination.

    Pass prime=None to eliminate over Q instead of F_p.
    """
    keys=list(primitives(d if parity else 0,D))
    index={k:i for i,k in enumerate(keys)}
    pivots={}
    def reduce_number(x):
        return x if prime is None else x%prime
    def constrain(relations):
        for rel in relations:
            a={index[k]:reduce_number(w) for k,w in rel.items() if reduce_number(w)}
            while a:
                i=max(a)
                c=a.pop(i)
                if i not in pivots:
                    h=Fraction(1,c) if prime is None else pow(c,-1,prime)
                    pivots[i]=[(j,reduce_number(w*h)) for j,w in a.items()]
                    break
                for j,w in pivots[i]:
                    r=reduce_number(a.get(j,0)-c*w)
                    if r: a[j]=r
                    elif j in a: del a[j]
    constrain(bose_relations(keys))
    bose=len(keys)-len(pivots)
    constrain(schouten(d,D) if parity else gram(d,D))
    return (len(keys),bose,[k for i,k in enumerate(keys) if i not in pivots])

def gram(d,D):
    if d>=7:return
    for a,b in it.combinations_with_replacement(it.combinations(labels,d+1),2):
        remains=sorted(set(dots(residual(a+b,D))))
        if not remains:continue
        for tail in remains:
            rel=defaultdict(int)
            for q in it.permutations(b):
                s=levi(q)[0][0]
                for t in it.product(*(pair(i,j) for i,j in zip(a,q))):
                    w=s
                    for c,_ in t:w*=c
                    rel[(),tuple(sorted(tuple(k for _,k in t)+tail))]+=w
            yield rel

def dot(a,b):
    return (sum(x*y for x,y in zip(a,b))-2*a[0]*b[0])%P

def sample(d,rng):
    x,y=rng.randrange(1,101),rng.randrange(1,101)
    a,b,c=x*x+y*y,x*x-y*y,2*x*y
    p=[(a,a,0),(a,-a,0),(-a,-b,-c),(-a,b,c)]
    p=[v+(0,)*(d-3) for v in p]
    z=[]
    for k in p:
        t=[rng.randrange(-9,10) for j in range(d-4)]
        w=sum(v*v for v in t)
        screen=[0,-k[2]*(1+w),k[1]*(1+w)]
        sign=rng.choice([-1,1])
        screen.extend(sign*256*a*v for v in [1-w]+[2*j for j in t])
        n=rng.randrange(-50,51)
        z.append(tuple((q+n*r)%P for q,r in zip(screen,k)))
        assert dot(z[-1],z[-1])==dot(k,z[-1])==dot(k,k)==0
    return p+z

def detmod(m):
    a=[list(r) for r in m]
    s=1
    for i in range(len(a)):
        p=next((j for j in range(i,len(a)) if a[j][i]%P),None)
        if p is None:return 0
        if p!=i:
            a[p],a[i]=a[i],a[p]
            s=-s
        s=s*a[i][i]%P
        u=pow(a[i][i],-1,P)
        for j in range(i+1,len(a)):
            if a[j][i]:
                v=a[j][i]*u%P
                a[j]=[(x-v*y)%P for x,y in zip(a[j],a[i])]
    return s

def evaluate(V,seeds):
    g=[[dot(a,b) for b in V] for a in V]
    @cache
    def alt(ids):return detmod([V[i] for i in ids])
    row=[0]*len(seeds)
    for f in it.permutations(range(4)):
        t=f[:3]+tuple(i+4 for i in f)
        for i,(e,q) in enumerate(seeds):
            a=alt(tuple(t[j] for j in e)) if e else 1
            for u,v in q:a=a*g[t[u]][t[v]]%P
            row[i]=(row[i]+a)%P
    return row

def full(d,D,parity,expected):
    from random import Random
    k,l,seeds=quotient(d,D,parity)
    assert len(seeds)==expected,(d,D,parity,len(seeds))
    rng=Random(9823*d+715*D+parity)
    # A nonzero minor over this prime proves a char-zero lower bound.
    if expected:
        a=[evaluate(sample(d,rng),seeds) for i in range(expected)]
        r=detmod(a)
        assert r,(d,D,parity)
    else:r='empty'
    print(d,D,'odd' if parity else 'even','raw Bose physical',k,l,len(seeds),'lower det',r,flush=True)
if __name__=='__main__':
    assert 256**2%P==P-1 and all(P%i for i in range(2,257))
    for d,e in ((5,(2,8,28,54)),(6,(2,8,29,55)),(7,(2,8,29,56))):
        for D,n in enumerate(e):
            full(d,2*D,0,n)
    for d,e in ((5,(0,3,17)),(6,(0,0,4,10)),(7,(0,1,3))):
        for D,n in enumerate(e):full(d,2*D+d%2,1,n)
