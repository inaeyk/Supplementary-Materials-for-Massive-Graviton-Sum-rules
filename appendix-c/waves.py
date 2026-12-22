"""Direct 3D local diagrams. Sparse exact integer Laurent polynomials in t, M, X, z, q.
t = growing frequency, M = m_*^2/K, X = internal squared mass/K. K=1 chart.
All contraction components are covariant, spatial +/- = 1 +/- i 2."""
from itertools import product
from functools import lru_cache
from math import factorial
import os
N=1<<32
M=1<<24
X=1<<16
Z=1<<8
Q=1
I=range(3)
flip=(0,2,1)
g=(-2,1,1) # twice inverse
def power(k):return (k+(N>>1))//N
def decode(k):return tuple(((k//u+128)%256-128) if u==1 else ((k+u//2)//u+128)%256-128 for u in (N,M,X,Z,Q))
def clean(d):return {k:v for k,v in d.items() if v}
def lin(*terms,lo=-20,div=1):
    out={}
    bottom=N*lo-(N>>1)
    for term in terms:
        if isinstance(term,dict):a,P,sh=1,term,0
        else:a,P,*shift=term;sh=shift[0] if shift else 0
        if not a:continue
        for k,v in P.items():
            m=k+sh
            if m>=bottom:out[m]=out.get(m,0)+a*v
    if div==1:return clean(out)
    assert not any(v%div for v in out.values())
    return {k:v//div for k,v in out.items() if v}
def cut(A,lo):return {k:v for k,v in A.items() if k>=N*lo-N//2}
def mul(A,B,lo=-7):
    out={}
    border=lo*N-N//2
    if len(A)>len(B):A,B=B,A
    if len(A)*len(B)<5000:
        for i,a in A.items():
            for j,b in B.items():
                k=i+j
                if k>=border:out[k]=out.get(k,0)+a*b
    else:
        groups={}
        for i,a in A.items():groups.setdefault(power(i),[]).append((i,a))
        for n,grp in groups.items():
            items=[(j,b) for j,b in B.items() if power(j)+n>=lo]
            for i,a in grp:
                for j,b in items:
                    k=i+j
                    out[k]=out.get(k,0)+a*b
    return clean(out)
@lru_cache(None)
def ix(n):return list(product(I,repeat=n))
def ts(fn,n=2):return {x:fn(*x) for x in ix(n)}
def plus(*args,div=1):
    t=args[0] if isinstance(args[0],dict) else args[0][1]
    return {i:lin(*(a[i] if isinstance(a,dict) else (a[0],a[1][i],*a[2:]) for a in args),div=div) for i in t}
def low(A,n):return {i:cut(p,n) for i,p in A.items()}
def zero(A):return not any(A.values())
def sym(A):return {i:lin(A[i],A[i[::-1]],div=2) for i in A}
def metric(p):return ts(lambda a,b:lin((2 if a else -1,p)) if flip[a]==b else {})
# g_{+-}=2. In all sums divide by two for each g entry.
def tr(A):return lin(*[(g[i],A[i,flip[i]]) for i in I],div=2)
def scalar(p):return {():p}
def boost(A,i,d):
    return lin(*[(1 if j==0 else 2,A[i[:a]+((d if j==0 else 0),)+i[a+1:]]) for a,j in enumerate(i) if j in (0,flip[d])])
def der(A,p,ext=False):
    # Each external wave carries an additional exp(time/2), a pair exp(time).
    def diff(d,i):
        L=[(a,A[i],s+N) for a,s in p[d]]
        if d:
            L.append(boost(A,i,d))
            return lin(*L)
        F=lin(*L)
        for k,v in A[i].items():
            n=power(k)
            if ext:assert v%2==0
            F[k]=F.get(k,0)+(n+1)*v-(v//2 if ext else 0)
        return clean(F)
    return {(d,)+i:diff(d,i) for d in I for i in A}
def divergence(A,p,ext=False):
    D=der(A,p,ext)
    return {i[1:]:lin(*[(g[d],D[d,flip[d],*i[1:]]) for d in I],div=2) for i in A if i[0]==0}
def box(A,p,ext=False):
    return divergence(der(A,p,ext),p,ext)
def translate(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(tuple((-c,k) for c,k in row) for row in a)
# covector w*(1,dir,1/dir) with dir=rot*z^angle, w=sign*q^scale
def momentum(sign,scale,rot,angle):
    return (((sign,scale),),((sign*rot,scale+Z*angle),),((sign*rot,scale-Z*angle),))
PARS=((1,0,1,0),(1,0,-1,0),(-1,1,1,1),(-1,1,-1,1))
P=[momentum(*a) for a in PARS]
MAX=11
UNIT=8**MAX*factorial(MAX)*2**10
def wave(odd,sign,scale,rot,angle):
    # independent longitudinal and mixed TT modes
    n0=2-odd
    A={n0*(N+scale):UNIT*sign**n0}
    c={n0*(N+scale):UNIT*sign**n0}
    for j in range(MAX):
        c=lin((((2*j+1)**2-4)*sign,c,-N-scale),(4*sign,c,M-N-scale),div=8*(j+1))
        A.update(c)
    def down(F):
        return lin(F,{k-N-scale:(2*power(k)-5)*sign*(v//2) for k,v in F.items()})
    B=down(A)
    C=down(B)
    def component(i,j):
        if i>j:i,j=j,i
        u=(0,1,-1)
        if odd:
            T=lin((u[j],A)) if i==0 else lin((u[i]+u[j],B))
        else:
            T=(A if j==0 else B) if i==0 else lin((1+u[i]*u[j],C),(-u[i]*u[j],A))
        return lin((rot**(bool(i)+bool(j)),T,(u[i]+u[j])*Z*angle))
    return ts(component)
def check_waves():
    for params in PARS:
        p=momentum(*params)
        for odd in (0,1):
            h=wave(odd,*params)
            assert not tr(h) and zero(divergence(h,p,True))
            e=plus(box(h,p,True),(-2,h),(-1,h,M))
            assert zero(low(e,3-odd-MAX)),[decode(k) for k in e[0,0]][:6]
    print('TT modes satisfy both constraints and the wave equation')
# pair currents, lower indices in external frame
def pair(i,j,a,b):
    p=translate(P[i],P[j])
    h=wave(a,*PARS[i]);k=wave(b,*PARS[j])
    dh=der(h,P[i],True);dk=der(k,P[j],True)
    def prod(*terms,den=4):
        return lin(*[(c,mul(v,w)) for c,v,w in terms],div=den)
    S=prod(*[(g[u]*g[v],h[u,v],k[flip[u],flip[v]]) for u,v in ix(2)])
    T=sym(ts(lambda u,v:prod(*[(g[c],h[u,c],k[v,flip[c]]) for c in I],den=2)))
    A=sym(ts(lambda u,v:prod(*[(g[c]*g[d],dh[u,c,d],dk[v,flip[c],flip[d]]) for c,d in ix(2)])))
    B3=ts(lambda c,u,v:prod(*[(g[d],l[v,d],dr[u,c,flip[d]]) for d in I for l,dr in ((h,dk),(k,dh))],den=2),3)
    B=plus((-1,sym(divergence(B3,p))))
    C3=ts(lambda c,u,v:prod(*[(g[d],l[c,d],dr[flip[d],u,v]) for d in I for l,dr in ((h,dk),(k,dh))],den=2),3)
    C=plus((-1,divergence(C3,p)))
    D=sym(ts(lambda u,v:prod(*[(g[c]*g[d],dh[c,d,u],dk[flip[d],flip[c],v]) for c,d in ix(2)])))
    return p,scalar(S),T,A,B,C,D
if __name__=='__main__':
    check_waves()
    p,S,T,A,B,C,D=pair(0,2,0,0)
    print([sum(map(len,f.values())) for f in [S,T,A,B,C,D]])
    print(tr(T)==S[()])
