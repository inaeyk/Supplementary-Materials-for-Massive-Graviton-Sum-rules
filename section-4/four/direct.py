"""Four-dimensional contractions and polarization tensors.
Import only. No floating point. Requires basis.py and SymPy.
"""
from basis import basis
from functools import cache
from itertools import permutations,product,combinations
from math import prod,lcm,gcd

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from fractions import Fraction as Q

def dot(a,b):
    return -a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3]
def scale(c,x): return tuple(c*t for t in x)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def sub(x,y): return tuple(a-b for a,b in zip(x,y))
def square(x): return tuple(a*b for a in x for b in x)
def sym(x,y): return tuple(x[i]*y[j]+x[j]*y[i] for i in range(4) for j in range(4))
def tri(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]))
def star(x,y,z):
    return tuple((-1 if i==0 else 1)*(-1)**(3-i)*tri(*(a[:i]+a[i+1:] for a in (x,y,z))) for i in range(4))
g=tuple(-1 if i==j==0 else int(i==j) for i in range(4) for j in range(4))
def tr(X): return -X[0]+X[5]+X[10]+X[15]
def tensor(X,Y): return sum(x*y*(-1 if ((i<4) ^ (i%4==0)) else 1) for i,(x,y) in enumerate(zip(X,Y)))
def contracted(q,H):
    return tuple(dot(q,H[4*i:4*i+4]) for i in range(4))

def kinematics(u,v,n):
    b=u*u+v*v; c=u*u-v*v; s=2*u*v
    momenta=((b,0,0,b),(b,0,0,-b),(-b,-s,0,-c),(-b,s,0,c))
    screens=((0,b,0,0),(0,b,0,0),(0,c,0,-s),(0,c,0,-s))
    f=(0,0,b,0)
    # Slice screen representative for each leg.
    def adjust(k,z):
        a=dot(n,k); assert a
        return sub(scale(a,z),scale(dot(n,z),k))
    screens=tuple((adjust(k,e),adjust(k,f)) for k,e in zip(momenta,screens))
    return momenta,screens

def mode(k,e,f,h):
    def polar(a,b): return ((1,add(a,b)),(-1,sub(a,b)))
    M={'L':((1,k),),'P':((1,e),(-1,f)),'X':polar(e,f),'V':polar(k,e),'W':polar(k,f)}[h]
    assert all(dot(k,z)==0 for s,z in M) and sum(s*dot(z,z) for s,z in M)==0
    return M

@cache
def products(D):
    return tuple(tuple(tuple(tuple(sorted((p[a],p[b]))) for a,b in m) for p in (x+tuple(i+4 for i in x) for x in permutations(range(4)))) for m in basis(D))

def contacts(D,P,Z):
    rows=[0]*len(basis(D))
    for modes in product(*Z):
        sig=prod(s for s,z in modes)
        vecs=P+tuple(z for s,z in modes)
        dots={(i,j):dot(vecs[i],vecs[j]) for i,j in combinations(range(8),2)}
        for idx,terms in enumerate(products(D)):
            rows[idx]+=sig*sum(prod(dots[j] for j in term) for term in terms)
    return rows

def order(h):
    return sum({'L':2,'V':1,'W':1,'P':0,'X':0}[k] for k in h)

def insert(a,piv,p=1000000007):
    b=[v%p for v in a]
    for i in range(len(b)):
        c=b[i]
        if c:
            if i not in piv:
                inv=pow(c,-1,p)
                piv[i]=[(j,x*inv%p) for j,x in enumerate(b) if x]
                return True
            for j,t in piv[i]: b[j]=(b[j]-c*t)%p
    return False

normals={'flat':(1,0,0,0),'ds':(7,1,2,1),'ads':(1,3,2,2)}
