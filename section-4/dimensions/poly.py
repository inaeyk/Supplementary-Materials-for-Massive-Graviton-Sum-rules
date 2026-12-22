"""Small exact algebra for curved and flat rows.
Use with waves.py. A monomial is t^n x^j M^k sin(theta)^r cos(theta)^l
with n >= 0, k >= 0, l in {0,1}. x is the outgoing/incoming frequency
ratio. t=1/u, M=m_*^2 in curvature units. Keep n<=depth.
"""
from functools import lru_cache
from math import gcd,prod
from fractions import Fraction as F

# Disjoint centered signed exponents. A product of cosines reduces to 1-sin^2.
N,J,K,R = 1<<29,1<<20,1<<11,2
depth=7
def unpack(i):
    n=(i+N//2)//N
    j=((i-n*N)+J//2)//J
    k=((i-n*N-j*J)+K//2)//K
    r=(i-n*N-j*J-k*K)//R
    return n,j,k,r,i%2
def make(p,b=1):
    if not p:return zero
    a=tuple(sorted((i,c) for i,c in p.items() if c))
    if not a:return zero
    if b!=1:
        g=gcd(b,*(c for i,c in a))
        if g>1:
            b//=g
            a=tuple((i,c//g) for i,c in a)
    return P(a,b)
class P(tuple):
    def __new__(cls,a=(),b=1):
        self=tuple.__new__(cls,a)
        self.b=b
        self.h=hash((b,tuple.__hash__(self)))
        return self
    def __hash__(self):return self.h
    def __eq__(self,X):
        if not isinstance(X,P):return self==aspoly(X)
        return self.b==X.b and tuple.__eq__(self,X)
    def __ne__(self,X):return not self==X
    def __add__(self,X):
        if not X:return self
        if not self:return aspoly(X)
        return plus(self,aspoly(X))
    __radd__=__add__
    def __sub__(self,X):return self+(-X)
    def __rsub__(self,X):return -self+X
    def __neg__(self):return neg(self)
    def __mul__(self,X):
        if not self or not X:return zero
        return times(self,aspoly(X))
    __rmul__=__mul__
    def __truediv__(self,b):
        return self*F(1,b)
    def __repr__(self):
        return str([(unpack(i),F(c,self.b)) for i,c in self])
zero=P()

def aspoly(c):
    if isinstance(c,P):return c
    return P(((0,c.numerator),),c.denominator) if c else zero

@lru_cache(16000)
def plus(p,q):
    g=gcd(p.b,q.b)
    a,b=q.b//g,p.b//g
    r=dict(p) if a==1 else {i:a*c for i,c in p}
    for i,v in q:r[i]=r.get(i,0)+b*v
    return make(r,p.b*a)
@lru_cache(8000)
def neg(p):return P(((i,-v) for i,v in p),p.b)
@lru_cache(32000)
def times(p,q):
    r={}
    upper=(depth*N)+N//2
    for i,v in p:
        limit=upper-i
        for j,w in q:
            if j>=limit:break
            k=i+j
            z=v*w
            if i&j&1:
                r[k-2]=r.get(k-2,0)+z
                r[k+2]=r.get(k+2,0)-z
            else:r[k]=r.get(k,0)+z
    return make(r,p.b*q.b)
def euler(p,alpha):
    a,b=alpha.numerator,alpha.denominator
    return make({i:(a-b*((i+N//2)//N))*v for i,v in p},p.b*b)

def mon(n=0,j=0,k=0,r=0,l=0):
    assert 0<=n<=7 and l in (0,1)
    return P(((n*N+j*J+k*K+r*R+l,1),)) if n<=depth else zero
M=mon(k=1)
T=mon(n=1)
X=mon(j=1)
IX=mon(j=-1)
one=mon()
S=mon(r=1)
C=mon(l=1)
IS2=mon(r=-2)
def clear():
    for a in (plus,times,neg):a.cache_clear()

def extract(p,d,W):
    # Coefficients after integrating all mismatch factors at each order.
    r={}
    for i,v in p:
        n,j,k,u,c=unpack(i)
        assert n>=0 and k>=0
        for h in range(W-n):
            power=W+2-n-h
            factor=prod(range(d-3+power,d-3+power+h))*prod(j-l for l in range(h))
            if not factor:continue
            key=(power,k,u,c)
            r[key]=r.get(key,0)+F(v*factor,p.b*(2**h)*prod(range(1,h+1)))
    return {key:v for key,v in sorted(r.items()) if v}
