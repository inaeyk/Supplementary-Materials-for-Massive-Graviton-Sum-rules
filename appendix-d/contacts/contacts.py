""": algebraic upper bounds and contact representatives.
Run python -B contacts.py (Python 3.11+, standard library).
No input files, no floating-point tolerances.
"""
import itertools as it
from collections import defaultdict
from fractions import Fraction
from functools import cache

# Labels 0..2 are momenta, 3..6 are the auxiliary vectors.
# Label -1 is temporarily p4. Scalar products are taken on the leading shell.
labels = range(7)
P = 65537
expected = {4: {0:0, 2:4, 4:16, 6:29}, 5: {1:0, 3:3, 5:17},
            6: {0:0, 2:0, 4:4, 6:10}, 7: {1:0, 3:1, 5:3}}

def selections(d,D):
    """Two sufficient sets of growth exponents for each nonempty block."""
    even={(4,2):(6,), (4,4):(8,), (4,6):(8,10),
          (5,3):(6,), (5,5):(8,), (6,4):(6,), (6,6):(8,),
          (7,3):(6,), (7,5):(6,8)}
    return even[d,D],(8,9) if (d,D)==(4,6) else (7,)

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

def quotient(d,D,prime=P):
    """Surviving columns by highest-index sparse elimination.

    Pass prime=None to eliminate over Q instead of F_p.
    """
    keys=list(primitives(d,D))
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
    constrain(schouten(d,D))
    return (len(keys),bose,[k for i,k in enumerate(keys) if i not in pivots])

if __name__=="__main__":
    print("d D raw Bose Schouten (rational and modular elimination agree)")
    for dim,counts in expected.items():
        for n,target in counts.items():
            raw,mid,basis=quotient(dim,n)
            assert quotient(dim,n,None)==(raw,mid,basis)
            print(dim,n,raw,mid,len(basis),flush=True)
            assert len(basis)==target
