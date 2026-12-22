"""Wave and inverse recursions plus common quartic.
Inputs are d=5..11 (4 for cross-check), the polarization labels, depth and a
curvature flag. No data files.
"""
import poly as ring
from poly import F,T,M,X,IX,S,C,IS2,zero,one,euler,extract
from functools import lru_cache,cache
from itertools import permutations,product
from collections import defaultdict
PIVOTS=((0,1,2,3),(0,2,1,3),(0,3,1,2))
PERM=tuple(permutations(range(4)))
def sign(a):return -1 if a==0 else 1
def w(name):return 2 if name[0]=='L' else int(name[0] in 'UV')
def clean(a):return {k:v for k,v in a.items() if v}

# Orthogonal frame. Non-phase derivative and connection give one unit of deficit.
def deriv(A,k,alpha):
    B=defaultdict(lambda:zero)
    for ij,v in A.items():
        for i,a in enumerate(k):
            if a:B[(i,)+ij]+=a*v
        if not H:continue
        B[(0,)+ij]+=T*euler(v,alpha)
        for i,j in enumerate(ij):
            if not j:
                for a in range(1,d):
                    B[(a,)+ij[:i]+(a,)+ij[i+1:]]+=T*v
            else:
                B[(j,)+ij[:i]+(0,)+ij[i+1:]]+=T*v
    return clean(B)

@cache
def wave(i,name):
    card=w(name)
    b=F(d-2,2)
    alpha=b+card
    omega,inv=(one,one) if i<2 else ((-X,-IX) if H else (-one,-one))
    n=[zero,one,zero] if i<2 else [zero,C,S]
    n=[v*((-1)**i) for v in n]+[zero]*(d-3)
    u=[zero,zero,one] if i<2 else [zero,-S,C]
    u=u+[zero]*(d-3)

    def axis(j):return [one if i==int(j) else zero for i in range(d)]
    gamma=igamma=f=term=one
    if H:
        for j in range(1,ring.depth+1):
            g=b-j+1
            term=term*inv*T*(M-g*(d-1-g))/(2*j)
            f+=term
        def longitudinal(A):return A+T*inv*euler(A,alpha-d)
    else:
        q=r=one
        for j in range(1,ring.depth//2+1):
            q=q*M*T*T*(3-2*j)/(2*j)
            r=r*M*T*T*(1-2*j)/(2*j)
            gamma+=q
            igamma+=r
        assert gamma*igamma==1
        def longitudinal(A):return igamma*A
    k=[omega]+[gamma*omega*a for a in n[1:]]
    assert sum(sign(a)*z*z for a,z in enumerate(k))==M*T*T*(1-H)
    h=defaultdict(lambda:zero)
    def put(r,z,p):
        for a,v in enumerate(r):
            if v:
                for b,x in enumerate(z):
                    if x:h[a,b]+=v*x*p
    if name=='L':
        t=longitudinal(f)
        z=longitudinal(t)
        e=axis(0)
        put(e,e,f)
        put(e,n,t)
        put(n,e,t)
        put(n,n,z)
        for j in range(1,d):
            h[j,j]+=(f-z)/(d-2)
        put(n,n,(z-f)/(d-2))
    elif name[0] in 'UV':
        y=u if name[0]=='U' else axis(name[1:])
        e=[z*f+t*longitudinal(f) for z,t in zip(axis(0),n)]
        put(y,e,one)
        put(e,y,one)
    elif name=='T':
        put(u,u,f)
        for j in range(3,d):
            h[j,j]-=f/(d-3)
    elif name[0]=='X':
        y=axis(name[1:])
        put(y,u,f)
        put(u,y,f)
    elif name[0]=='Y':
        j,l=name[1:].split(',')
        v,y=axis(j),axis(l)
        put(y,v,f)
        put(v,y,f)
    elif name=='Z':
        assert d==5
        h[3,3]=f
        h[4,4]=-f
    else:raise ValueError(name)
    h=clean(h)
    g=deriv(h,k,alpha)
    dd=deriv(g,k,alpha+1)
    assert sum(sign(i)*z for (i,j),z in h.items() if i==j)==0
    assert not divergence(g)
    assert boxcheck(h,dd,M+2*H)
    return (h,g,dd,k,alpha)

def divergence(g):
    v=defaultdict(lambda:zero)
    for (c,a,b),f in g.items():
        if c==a:v[b]+=sign(c)*f
    return clean(v)
def rough(dd):
    v=defaultdict(lambda:zero)
    for (c,e,a,b),f in dd.items():
        if c==e:v[a,b]+=sign(c)*f
    return clean(v)
def boxcheck(h,dd,mass):return rough(dd)==clean({i:T*T*mass*f for i,f in h.items()})

def ip(A,B):
    return sum(((-1 if i.count(0)%2 else 1)*v*B[i] for i,v in A.items() if i in B),start=zero)

def joined(a,b,s,r):
    # Bilinear contraction of all common symbols, no self-contractions.
    words=[(i,r.index(c)) for i,c in enumerate(s) if c in r]
    lx=[i for i,c in enumerate(s) if c not in r]
    ly=[i for i,c in enumerate(r) if c not in s]
    tab=defaultdict(list)
    for v,q in b.items():
        tab[tuple(v[j] for i,j in words)].append((tuple(v[j] for j in ly),q))
    out=defaultdict(lambda:zero)
    for u,p in a.items():
        key=tuple(u[i] for i,j in words)
        if key not in tab:continue
        if key.count(0)%2:p=-p
        pref=tuple(u[i] for i in lx)
        for v,q in tab[key]:
            out[pref+v]+=p*q
    return clean(out)

@cache
def current(i,j,A,B):
    h,g,dd,k,alpha=wave(i,A)
    l,t,nn,p,beta=wave(j,B)
    s=ip(h,l)
    scalar=(T*T*(M+2*H)*s+ip(g,t))/2+T*T*2*H*s
    je=defaultdict(lambda:zero)
    def add(a,b,f):je[a,b]+=f/2;je[b,a]+=f/2
    for h,g,l,t,nn in ((h,g,l,t,nn),(l,t,h,g,dd)):
        for m,n,u,v,c in (
            (g,t,'ace','bce',F(1,2)),(g,t,'cbe','ace',-1),
            (g,t,'ceb','eca',1),(h,nn,'ce','acbe',1),
            (h,nn,'ce','ceab',-1),(h,l,'ac','bc',T*T*H)):
            for (a,b),f in joined(m,n,u,v).items():add(a,b,c*f)
    for a in range(d):je[a,a]-=sign(a)*scalar
    je=clean(je)
    freq=tuple(u+v for u,v in zip(k,p))
    weight=alpha+beta
    trace=sum(sign(a)*v for (a,b),v in je.items() if a==b)
    assert trace==-(d-2)*(scalar-2*T*T*H*s)-T*T*M*s
    dj=deriv(je,freq,weight+2)
    assert not divergence(dj)
    return je,s,freq,weight

def shift(A,k,alpha):
    # Box-2 stripped of principal symbol and common u^2.
    v=defaultdict(lambda:zero)
    for (a,b),p in A.items():
        v[a,b]+=shift0(p,k,alpha)
        if a==b==0:
            v[0,0]+=2*(d-2)*T*T*p
            for j in range(1,d):v[j,j]+=2*T*T*p
        elif a==0 or b==0:v[a,b]+=d*T*T*p
        elif a==b:v[0,0]+=2*T*T*p
        if a==0:
            for j in (1,2):v[j,b]+=2*T*k[j]*p
        else:v[0,b]+=2*T*k[a]*p
        if b==0:
            for j in (1,2):v[a,j]+=2*T*k[j]*p
        else:v[a,0]+=2*T*k[b]*p
    return clean(v)

def shift0(p,k,alpha):
    return -2*T*k[0]*euler(p,alpha-F(d-2,2))-T*T*euler(euler(p,alpha),alpha-d+1)

@cache
def response(i,j,A,B):
    J,Z,k,alpha=current(i,j,A,B)
    if not H:
        if (i,j) in ((0,1),(2,3)):lead=one/4
        else:
            geom=one
            for _ in range(ring.depth//2):geom=one-M*T*T*geom
            lead=-IS2*(1+((-1)**(i+j))*C)*geom/2
    elif i==0 and j==1:lead=one/4
    elif i==2 and j==3:lead=IX*IX/4
    else:lead=-IX*IS2*(1+((-1)**(i+j))*C)/2
    assert lead*sum(-sign(a)*p*p for a,p in enumerate(k))==1
    def part(r,a):
        x=defaultdict(lambda:zero)
        for n in range(ring.depth+1):
            r=clean({i:lead*v for i,v in r.items()})
            if not r:break
            for i,v in r.items():x[i]+=v
            if not H:break
            r=shift(r,k,a)
        return clean(x)
    out=[]
    for n in range(4):
        if 2*n>ring.depth:
            out.append({})
            continue
        J=part(J,alpha)
        out.append(J)
        J=clean({i:-T*T*v for i,v in J.items()})
    Z=T*T*T*T*Z
    for n in range(2):
        r=zero
        for j0 in range(ring.depth+1):
            if not Z:break
            Z*=lead
            r+=Z
            if not H:break
            Z=shift0(Z,k,alpha+2)
        out.append(r)
        Z=T*T*r
    return tuple(out)

@lru_cache(4096)
def contactpair(i,j,A,B,s,r):
    return joined(wave(i,A)[len(s)-2],wave(j,B)[len(r)-2],s,r)

@cache
def plan(seed):
    # Split each quartic contraction across two connected pairs.
    p=seed.split(',')
    z=max(PIVOTS,key=lambda z:len(set(p[z[0]])&set(p[z[1]]))+len(set(p[z[2]])&set(p[z[3]])))
    a,b,c,e=[p[j] for j in z]
    def openword(x,y):return ''.join(k for k in x+y if (x+y).count(k)==1)
    f,g=openword(a,b),openword(c,e)
    assert sorted(f)==sorted(g)
    return a,b,c,e,tuple(g.index(k) for k in f)
def quartic(labels,seed):
    a,b,c,e,perm=plan(seed)
    q=zero
    for i,j,k,l in PERM:
        r=contactpair(i,j,labels[i],labels[j],a,b)
        if not r:continue
        u=contactpair(k,l,labels[k],labels[l],c,e)
        if not u:continue
        for p,v in u.items():
            key=tuple(p[m] for m in perm)
            if key in r:
                q+=(-1 if p.count(0)%2 else 1)*(r[key]*v)
    return q
def contacts(labels):
    c0=T*T*quartic(labels,"ab,cd,cd,ab")
    c1=T*T*quartic(labels,"ab,cd,ac,bd")
    ce=zero
    for a,seed in [(16,'dab,cd,bce,ae'),(-16,'ab,bcd,dce,ae'),(8,'ab,cde,bde,ac'),
                   (d-2,'abc,de,ade,bc'),(-8,'ab,cde,bad,ce'),(8,'abc,de,abd,ce')]:
        ce+=a*quartic(labels,seed)
    return c0,c1,ce/32

def amplitude(labels,reverse=False):
    data=[zero]*6
    for i,j,k,l in PIVOTS:
        if reverse:i,j,k,l=k,l,i,j
        L,Z,p,b=current(k,l,labels[k],labels[l])
        out=response(i,j,labels[i],labels[j])
        for a in range(4):data[a]+=ip(out[a],L)
        for a in (4,5):data[a]+=out[a]*Z
    C0,C1,CE=contacts(labels)
    data[0]-=CE
    return [C0,C1]+data

def solution():
    a=((2*d+4)*M+(54-3*d)*H)/192
    b=-(M+3*H)/12
    t=-M*M+H*(2*M/3-F((d-2)*(2*d-3),4))
    u=4*M*M*M/3+H*(-2*d*M*M/3+(4*d*d-5*d-2)*M/3-F(2*d**3-10*d*d+17*d-10,2))
    return ((a,b,1,4*M/3,0,0,t,u),(0,0,0,0,1,0,F(6-d,16),F(3*d*H,8)-M/2),
            (0,0,0,0,0,1,0,F(d,16)))

def initialize(dim,depth,curved=1):
    global d,H
    assert curved in (0,1)
    d=dim;H=curved
    ring.depth=depth
    for q in (contactpair,wave,current,response):q.cache_clear()
    ring.clear()

def test(labels,reverse=False):
    W=sum(w(l) for l in labels)
    data=amplitude(labels)
    for coeffs in solution():
        q=sum((x*y for x,y in zip(data,coeffs)),start=zero)
        p=extract(q,d,W)
        assert not p,(d,labels,coeffs,len(p),list(p.items())[:16])
    if reverse:
        other=amplitude(labels,True)
        for u,v in zip(data,other):
            assert not extract(u-v,d,W)
