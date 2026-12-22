"""Current changes and curvature terms, checked
against direct frame derivatives. Run python -B currents.py.
"""
from waves import (initialize,wave,current,deriv,sign,ip,joined,rough,divergence,clean,shift)
from poly import T,M,zero
from collections import defaultdict

def accum(a,b,v=1):
    for i,z in b.items():a[i]+=v*z
def sym(h):
    q=defaultdict(lambda:zero)
    for (i,j),v in h.items():
        q[i,j]+=v/2;q[j,i]+=v/2
    return clean(q)
def trace(h):return sum(sign(a)*v for (a,b),v in h.items() if a==b)
def empty():return defaultdict(lambda:zero)
def check(d,A,B,H):
    h,g,dd,k,alpha=wave(0,A)
    l,t,nn,p,beta=wave(2,B)
    JE,S,Q,U=current(0,2,A,B)
    def D(h,n):return deriv(h,Q,U+n)
    def div(h,n):return divergence(D(h,n))
    def metric(z):return {(i,i):sign(i)*z for i in range(d)}
    P=empty();J=empty();N=empty();F=empty()
    for a,b,c,f,r in ((h,g,l,t,nn),(l,t,h,g,dd)):
        accum(P,joined(a,c,'ae','be'))
        accum(J,joined(b,f,'ace','bce'),1)
        accum(N,joined(a,r,'ce','ceab'),-1)
        accum(N,joined(b,f,'cea','ecb'))
        for (i,j,k),z in joined(a,f,'ae','bce').items():F[k,i,j]+=z
    J2=joined(g,t,'ace','bce')
    assert sym(J)=={ij:2*v for ij,v in sym(J2).items()}
    J3=empty()
    for (c,e,a,b),z in D(F,1).items():
        if c==e:J3[a,b]-=sign(c)*z
    assert clean(N)==sym(N)
    SS=D(D({():S},0),1)
    V=div(P,0)
    DV=sym(D({(i,):v for i,v in V.items()},1))
    R=empty()
    for r,c in ((sym(J2),1),(sym(J3),2),(N,1),(P,(2*d+1)*H*T*T),
              (DV,1),(metric(trace(SS)/4+2*H*T*T*S),-1)):
        accum(R,r,c)
    assert clean(R)==JE, (A,B,'Einstein identity')
    L=empty()
    for r,c in ((sym(J2),4),(SS,-1),(P,4*H*T*T),(metric(S),(d-1)*H*T*T)):
        accum(L,r,c)
    assert not div(L,2), (A,B,'L',div(L,2))
    old=bool(div(N,2))
    accum(N,P,(d+1)*H*T*T)
    assert not div(N,2), (A,B,'N',div(N,2))
    if H:
        # Test the full rough Laplacian against the inverse recurrence defect.
        principal=sum(sign(i)*q*q for i,q in enumerate(Q))
        t=empty()
        accum(t,rough(D(D(JE,2),3)))
        accum(t,JE,-principal-2*T*T)
        accum(t,shift(JE,Q,U+2),-1)
        assert not clean(t)
    return old

def verify():
    for d in range(5,12):
        for H in (0,1):
            initialize(d,3,H)
            count=sum(check(d,a,b,H) for a,b in [('L','L'),('L','U'),('U','T'),('V3','X3'),('X4','L')])
            assert bool(count)==bool(H)
            print('PASS d',d,'K',H,'current, divergence and operator tests, nonconserved N before improvement',count)
if __name__=='__main__':verify()
