"""Conformal-coordinate longitudinal and mixed equations.
See the accompanying notes for conventions, hypotheses, input data, commands and limits.
Use python -B curved.py with assertions enabled.
"""
from fractions import Fraction as Fr
from functools import cache,lru_cache
from itertools import product,permutations
from math import comb,prod
from collections import defaultdict
import sympy as sp

# Keys (total degree, outgoing degree, mass degree) of a^i b^j M^k.
# a=1/u, b=1/(xu) with real phase analytically factored, x>0.
from math import gcd,lcm
class Poly:
    __slots__=('raw','den','hash')
    def __init__(self,raw=(),den=1):
        self.raw=tuple(raw)
        self.den=den
        self.hash=hash((self.raw,den))
    def __hash__(self):return self.hash
    def __eq__(self,other):return type(other)==Poly and self.den==other.den and self.raw==other.raw
    def __len__(self):return len(self.raw)
    def __iter__(self):return ((key,Fr(v,self.den)) for key,v in self.raw)
    def __add__(self, q):
        if not q: return self
        if not self: return convert(q)
        return plus(self,convert(q))
    __radd__=__add__
    def __neg__(self): return negate(self)
    def __sub__(self,q): return self+(-q)
    def __rsub__(self,q): return (-self)+q
    def __mul__(self,q):
        if not q or not self:return zero
        return times(self,convert(q))
    __rmul__=__mul__
    def __truediv__(self,q):
        return self*Fr(1,q)

zero=Poly()
def monomial(i=0,j=0,k=0,c=1):
    return Poly((((i+j,j,k),c.numerator),),c.denominator) if c else zero
def convert(x):
    return x if isinstance(x,Poly) else monomial(c=x)
def build(t,d):
    if not t:return zero
    g=gcd(d,*t.values()) if d>1 else 1
    return Poly(sorted((k,v//g) for k,v in t.items() if v),d//g)

@lru_cache(20000)
def plus(p,q):
    d=lcm(p.den,q.den)
    a,b=d//p.den,d//q.den
    r=dict(p.raw) if a==1 else {k:a*v for k,v in p.raw}
    for k,v in q.raw:r[k]=r.get(k,0)+v*b
    return build(r,d)
@lru_cache(10000)
def negate(p):return Poly(((k,-v) for k,v in p.raw),p.den)
@lru_cache(40000)
def times(p,q):
    r={}
    for (n,j,k),v in p.raw:
        for (nn,jj,kk),w in q.raw:
            if n+nn>PROFILE_DEPTH:break
            key=(n+nn,j+jj,k+kk)
            r[key]=r.get(key,0)+v*w
    return build(r,p.den*q.den)
def euler(p,alpha):
    assert int(alpha)==alpha
    a=int(alpha)
    return Poly(((key,(a-key[0])*v) for key,v in p.raw if a!=key[0]),p.den)

M=monomial(k=1)
one=monomial()
eta=lambda i:-1 if i==0 else 1
PIVOTS=((0,1,2,3),(0,2,1,3),(0,3,1,2))
def inds(d):return tuple((a,b) for a in range(d) for b in range(d))

def tensor():
    return defaultdict(lambda:zero)

def derivative(A,r,d,k,alpha):
    # Frame derivative, adding the differentiation slot on the left.
    B=tensor()
    for idx,v in list(A.items()):
        if not v:continue
        B[(0,)+idx]+=euler(v,alpha)
        for a,p in enumerate(k):
            if p:B[(a,)+idx]+=p*v
        for l,j in enumerate(idx):
            for a in (range(1,d) if j==0 else (j,)):
                m=idx[:l]+((a if j==0 else 0),)+idx[l+1:]
                B[(a,)+m]+=v
    return B

@cache
def external(d,i,label):
    assert d==4
    w={'L':2,'V':1,'W':1,'P':0,'X':0}[label]
    alpha=Fr(d-2,2)+w
    inv=monomial(int(i<2),int(i>=2),c=(1 if i<2 else -1))
    omega=monomial(-int(i<2),-int(i>=2),c=(1 if i<2 else -1))
    axis=1+i//2
    orient=(-1)**i
    trans=3-axis
    k=[omega]+[omega*orient if a==axis else zero for a in range(1,d)]
    f=one
    term=one
    for l in range(1,PROFILE_DEPTH+1):
        g=Fr(d-2,2)-l+1
        term=term*(M-g*(d-1-g))*inv/(2*l)
        f+=term
    def longitudinal(h):
        return h+inv*euler(h,alpha-d)
    h=tensor()
    if label=='L':
        t=longitudinal(f)
        z=longitudinal(t)
        h[0,0]=f
        h[0,axis]=h[axis,0]=orient*t
        h[axis,axis]=z
        for a in range(1,d):
            if a!=axis:h[a,a]=(f-z)/(d-2)
    if label=='W':trans=3
    if label in 'VW':
        h[0,trans]=h[trans,0]=f
        h[axis,trans]=h[trans,axis]=orient*longitudinal(f)
    if label=='X':h[trans,3]=h[3,trans]=f
    if label=='P':
        h[trans,trans]=f
        for a in range(3,d):h[a,a]=-f/(d-3)
    if i>=2:
        # Rotate the second spatial direction into (cosine,sine).
        h0=h; k0=k
        def entries(j):
            return {1:((1,sine),(2,cosine)),2:((1,-cosine),(2,sine))}.get(j,((j,1),))
        h=tensor()
        for a,b in inds(d):
            h[a,b]=sum(h0[l,m]*x*y for l,x in entries(a) for m,y in entries(b))
        k=[sum(k0[l]*x for l,x in entries(a)) for a in range(d)]
    g=derivative(h,2,d,k,alpha)
    dd=derivative(g,3,d,k,alpha)
    assert not sum(eta(a)*h[a,a] for a in range(d))
    for b in range(d):
        div=sum(eta(a)*g[a,a,b] for a in range(d))
        assert not any(n<PROFILE_DEPTH for (n,j,m),c in div), (b,div)
    for a,b in inds(d):
        v=sum(eta(c)*dd[c,c,a,b] for c in range(d))-(M+2)*h[a,b]
        assert not any(n<PROFILE_DEPTH for (n,j,m),c in v), (label,i,a,b,v)
    return h,g,dd,k,alpha

def inner(h,l,d):
    return sum(eta(a)*eta(b)*h[a,b]*l[a,b] for a,b in inds(d))

def link(A,B,d):
    h,g,dd,k,alpha=A
    l,t,nn,p,beta=B
    s=inner(h,l,d)
    kin=sum(eta(a)*eta(b)*eta(c)*g[a,b,c]*t[a,b,c] for a,b,c in product(range(d),repeat=3))
    scalar=((M+2)*s+kin)/2+2*s
    je=tensor()
    def half(a,b,h,g,l,t,nn):
        return sum(eta(c)*eta(e)*(
            g[a,c,e]*t[b,c,e]/2-g[c,b,e]*t[a,c,e]+g[c,e,b]*t[e,c,a]
            +h[c,e]*(nn[a,c,b,e]-nn[c,e,a,b]))
            for c,e in product(range(d),repeat=2)
        )+sum(eta(c)*h[a,c]*l[b,c] for c in range(d))
    for a,b in inds(d):
        if a>b:continue
        je[a,b]=je[b,a]=sum(half(c,e,h,g,l,t,nn)+half(c,e,l,t,h,g,dd)
            for c,e in ((a,b),(b,a)))/2 - (eta(a)*scalar if a==b else 0)
    freq=[u+v for u,v in zip(k,p)]
    weight=alpha+beta
    trace=sum(eta(a)*je[a,a] for a in range(d))
    expected=-(d-2)*(scalar-2*s)-M*s
    assert not any(n<=PROFILE_DEPTH-2 for (n,j,m),c in trace-expected),(trace-expected)
    dj=derivative(je,2,d,freq,weight)
    for b in range(d):
        div=sum(eta(a)*dj[a,a,b] for a in range(d))
        assert not any(n<=PROFILE_DEPTH-3 for (n,j,m),c in div), (b,div)
    return je,s,freq,weight

def boost(A,k,d):
    r=tensor()
    for a,b in inds(d):
        if a==0:r[a,b]+=sum(k[i]*A[i,b] for i in (1,2))
        else:r[a,b]+=k[a]*A[0,b]
        if b==0:r[a,b]+=sum(k[i]*A[a,i] for i in (1,2))
        else:r[a,b]+=k[b]*A[a,0]
    return r

def shift_box(A,k,d,alpha):
    # Lower-degree piece of Box-2 on rank two in the frame, apart from principal symbol.
    L=boost(A,k,d)
    v=tensor()
    omega=k[0]
    spatial=sum(A[i,i] for i in range(1,d))
    for a,b in inds(d):
        z=A[a,b]

        diag=omega*euler(z,alpha-Fr(d-2,2))*(-2)-euler(euler(z,alpha),alpha-(d-1))
        if a==b==0:diag+=2*(d-2)*z+2*spatial
        elif not a or not b:diag+=d*z
        elif a==b:diag+=2*A[0,0]
        v[a,b]=diag+2*L[a,b]
    return v

def scalar_shift(s,k,d,alpha):
    return k[0]*euler(s,alpha-Fr(d-2,2))*(-2)-euler(euler(s,alpha),alpha-(d-1))

def principal(k):
    q=-k[0]*k[0]+k[1]*k[1]+k[2]*k[2]
    assert len(q)==1, q
    ((n,j,m),c),=q
    assert n==-2 and not m
    return monomial(j-n,-j,c=-Fr(1,c))

def cuts(Q,limit):
    return Poly(((key,val) for key,val in Q.raw if key[0]<=limit),Q.den)
def product_series(A,B,d):
    J,S,k,a=A
    L,T,p,b=B
    lead=principal(k)
    out=[]
    for index in range(4):
        R=tensor()
        for j in range(PROFILE_DEPTH+1-2*index):
            if not j:D=J
            else:D=shift_box(D,k,d,a)
            D=defaultdict(lambda:zero,{v:cuts(z*lead,7) for v,z in D.items()})
            for v,z in D.items():R[v]+=z
        out.append(((-1)**index)*inner(R,L,d))
        J=R
    for index in range(2):
        R=zero
        for j in range(PROFILE_DEPTH-3-2*index):
            if not j:D=S
            else:D=scalar_shift(D,k,d,a)
            D=D*lead
            R+=D
        out.append(R*T)
        S=R
    return out

def extract(P,d,w,N):
    ans=defaultdict(Fr)
    for (t,j,m),c in P:
        r=w-N-t
        if r<0:continue
        exp=d-4+N+r
        u=prod(range(exp-r+1,exp+1))
        v=prod(-j-h for h in range(r))
        ans[m]+=Fr(c*u*v,2**r*prod(range(1,r+1)))
    x=sp.Symbol('M')
    return sp.Poly(sum(c*x**k for k,c in ans.items()),x).as_expr()


@cache
def contact_patterns(seed,d):
    words=seed.split(',')
    n=max(ord(c)-96 for w in words for c in w)
    assert sorted(''.join(words))==[chr(i+97) for i in range(n) for _ in range(2)]
    patterns=[]
    for vals in product(range(4),repeat=n):
        raw=[tuple(vals[ord(c)-97] for c in w) for w in words]
        if sum(t.count(3) for t in raw)%2:continue
        patterns.append(((-1)**vals.count(0),tuple(raw)))
    return patterns

def contact_seed(seed,L,d):
    terms=zero
    pol=[tuple(h[len(v)-2] for v in seed.split(',')) for h in L]
    for w,inds0 in contact_patterns(seed,d):
        for seq in permutations(range(4)):
            a=pol[seq[0]][0][inds0[0]]
            if not a:continue
            b=pol[seq[1]][1][inds0[1]]
            if not b:continue
            c=pol[seq[2]][2][inds0[2]]
            if not c:continue
            e=pol[seq[3]][3][inds0[3]]
            if not e:continue
            terms+=w*((a*b)*(c*e))
    return terms

def contacts(L,d):
    c0=contact_seed("ab,cd,cd,ab",L,d)
    c1=contact_seed("ab,cd,ac,bd",L,d)
    ce=zero
    for w,seed in [(16,'dab,cd,bce,ae'),(-16,'ab,bcd,dce,ae'),(8,'ab,cde,bde,ac'),
                   (d-2,'abc,de,ade,bc'),(-8,'ab,cde,bad,ce'),(8,'abc,de,abd,ce')]:
        ce+=w*contact_seed(seed,L,d)
    return c0,c1,ce/32

@cache
def pair(i,j,f,h):
    return link(external(4,i,f),external(4,j,h),4)

def run(d,labels,withcontacts=True,depth=6):
    global PROFILE_DEPTH
    if globals().get("PROFILE_DEPTH")!=depth:
        external.cache_clear();pair.cache_clear()
        plus.cache_clear();times.cache_clear();negate.cache_clear()
    PROFILE_DEPTH=depth
    assert 0<=PROFILE_DEPTH<=7
    w=sum({'L':2,'V':1,'W':1,'P':0,'X':0}[l] for l in labels)
    L=[external(d,i,v) for i,v in enumerate(labels)]
    data=[zero]*6
    for i,j,k,l in PIVOTS:
        A=pair(i,j,labels[i],labels[j])
        B=pair(k,l,labels[k],labels[l])
        out=product_series(A,B,d)
        data=[x+y for x,y in zip(data,out)]
    if withcontacts:
        C=contacts(L,d)
        data[0]-=C[2]
        data=list(C[:2])+data
    return {N:[extract(x,d,w,N) for x in data] for N in range(max(3,w+2-PROFILE_DEPTH),w+3)}


def set_angle(u,v):
    global cosine,sine
    cosine=Fr(u*u-v*v,u*u+v*v)
    sine=Fr(2*u*v,u*u+v*v)
    assert cosine**2+sine**2==1 and abs(cosine)<1
    external.cache_clear();pair.cache_clear()

def orbits():
    group=[p for p in permutations(range(4)) if set(p[:2]) in ({0,1},{2,3})]
    for h in product("LPXVW",repeat=4):
        if sum(a in "XW" for a in h)%2:continue
        if h!=min(tuple(h[i] for i in p) for p in group):continue
        w=sum({'L':2,'V':1,'W':1,'P':0,'X':0}[z] for z in h)
        yield w,''.join(h)

def solve():
    m,q=sp.symbols('M q')
    set_angle(1,1)
    rows={}
    for h,d in [('LLLL',7),('LLVV',5),('PLLL',5)]:
        for e,r in run(4,h,depth=d).items():rows[h,e]=r
    selected=[('LLLL',8),('LLVV',6),('PLLL',6),('LLLL',6),('LLLL',4)]
    A=sp.Matrix([rows[i] for i in selected])
    print('selected',selected,'matrix',A.tolist(),flush=True)
    L=A[:,[0,1,3,6,7]]
    det=sp.factor(L.det())
    assert det==15552
    a,b,c,f,g=(-L.inv()*A[:,[2,4,5]]*sp.Matrix([1,q**2,q**3])).applyfunc(sp.expand)
    assert c==4*m/3
    print('det',det,'solution',[a,b,c,f,g],flush=True)
    solution=sp.Matrix([a,b,1,c,q**2,q**3,f,g])
    assert (sp.Matrix(list(rows.values()))*solution).applyfunc(sp.expand).is_zero_matrix
    return solution

def test(solution,u,v):
    set_angle(u,v)
    # Sum the two ends per pairing in the order shown in PIVOTS.
    # Swapping either pair or reversing the process preserves vanishing.
    O=sorted(orbits(),reverse=True)
    assert len(O)==66
    tested=0
    for w,h in O:
        if w==0:continue
        for N,a in run(4,h,depth=w-1).items():
            residual=sp.expand((sp.Matrix([a])*solution)[0])
            assert residual==0,(u,v,h,N,residual)
            tested+=1
    print('PASS cosine',cosine,'sine',sine,'equations',tested,flush=True)

if __name__=='__main__':
    import sys
    solution=solve()
    angles=sorted(((a,b) for a in range(1,10) for b in range(1,10) if gcd(a,b)==1),key=lambda x:sum(y*y for y in x))[:24]
    assert len({Fr(a*a-b*b,a*a+b*b) for a,b in angles})==24
    start,end=map(int,sys.argv[1:] or (0,len(angles)))
    assert 0<=start<end<=len(angles)
    for a,b in angles[start:end]:test(solution,a,b)
