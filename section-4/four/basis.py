"""even contact spanning representatives by rational reduction.
Run python -B basis.py. Self-contained, standard library.
"""
from functools import cache
from itertools import combinations, product, permutations
from collections import defaultdict
from math import prod
from fractions import Fraction as F

# p0..p2=0,1,2; p3=3 redundant; z0..z3=4,5,6,7.
L = (0,1,2,4,5,6,7)
def peers(z):
    return tuple(i for i in range(3) if i!=z-4)[:2]

@cache
def dot(i,j):
    if i>j: return dot(j,i)
    if i==j or i+4==j: return ()
    if j<4:
        # opposite edges are equal.
        if j==3:
            return dot(*[k for k in range(3) if k!=i])
        if i==0: return ((1,(i,j)),)
        return ((-1,(0,1)),(-1,(0,2)))
    if i<4 and i not in peers(j):
        return tuple((-1,(k,j)) for k in peers(j))
    return ((1,(i,j)),)

@cache
def monomials(n,Z):
    if n<0 or min(Z)<0: return ()
    if not any(Z):
        assert n%2==0
        return tuple(((0,1),)*i+((0,2),)*(n//2-i) for i in range(n//2+1))
    i=next(k for k in range(4) if Z[k])
    z=list(Z); z[i]-=1
    terms=set()
    for p in peers(4+i):
        for m in monomials(n-1,tuple(z)):
            terms.add(tuple(sorted(((p,i+4),)+m)))
    for j in range(i+1,4):
        if z[j]:
            z[j]-=1
            for m in monomials(n,tuple(z)):
                terms.add(tuple(sorted(((4+i,4+j),)+m)))
            z[j]+=1
    return tuple(sorted(terms))

def expand(pairs,rel,c):
    for q in product(*(dot(i,j) for i,j in pairs)):
        rel[tuple(sorted(x for _,x in q))]+=c*prod(s for s,_ in q)

def bose(keys):
    for i in range(3):
        p=list(range(4)); p[i],p[i+1]=i+1,i
        p+=[j+4 for j in p]
        for m in keys:
            rel=defaultdict(int)
            expand(((p[a],p[b]) for a,b in m),rel,1)
            rel[m]-=1
            yield rel

def sign(seq):
    return (-1)**sum(i>j for i,j in combinations(seq,2))

def gram(D):
    subsets=list(combinations(L,5))
    for i,A in enumerate(subsets):
        for B in subsets[i:]:
            z=tuple(2-(k in A)-(k in B) for k in range(4,8))
            n=D-sum(k<4 for k in A+B)
            rest=monomials(n,z)
            if not rest: continue
            minor=defaultdict(int)
            for P in permutations(B):
                expand(zip(A,P),minor,sign(P))
            for m in rest:
                yield {tuple(sorted(x+m)):v for x,v in minor.items() if v}

@cache
def basis(D,verbose=False):
    assert D in (0,2,4,6)

    keys=monomials(D,(2,2,2,2))
    indices={m:i for i,m in enumerate(keys)}
    piv={}
    for stage,rels in enumerate([bose(keys),gram(D)]):
        for rel in rels:
            a={indices[m]:v for m,v in rel.items() if v}
            while a:
                i=max(a); v=a.pop(i)
                if i not in piv:
                    piv[i]=[(j,F(w,v)) for j,w in a.items()]
                    break
                for j,t in piv[i]:
                    b=a.get(j,0)-v*t
                    if b: a[j]=b
                    else: a.pop(j,None)
        if verbose:
            print('D',D,'raw',len(keys),'Bose' if stage==0 else '4D Gram',len(keys)-len(piv),flush=True)
        assert len(keys)-len(piv)==[[2,8,29,56],[2,7,23,37]][stage][D//2]
    return tuple(m for i,m in enumerate(keys) if i not in piv)

if __name__=='__main__':
    for d in range(0,7,2):
        basis(d,verbose=True)
