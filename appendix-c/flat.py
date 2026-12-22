"""Flat 2+1 dimensions. Separate direct evaluation with exact massive plane waves.
No passage to zero curvature is used. N indexes t^N, with t-t^-1 the time derivative.
The derivative is i times the physical momentum, so Box=4 in these units."""
from assemble import reduce_cross
from amplitude import *
def plane(i,a):
    sign,scale,rot,ang=PARS[i]
    tens=2**70
    u=(0,1,-1)
    n=[{0:1},{ang*Z:rot},{-ang*Z:rot}]
    p=[lin((sign,n[j],N),(sign if j else -sign,n[j],-N)) for j in I]
    L=[lin((1,n[j],N),(-1 if j else 1,n[j],-N)) for j in I]
    v=[lin((u[j],n[j])) for j in I]
    H=ts(lambda i,j:lin((1,mul(L[i],L[j])),(-4,mul(v[i],v[j]))) if not a else lin(mul(v[i],L[j]),mul(v[j],L[i])))
    H=plus((tens,H))
    assert not tr(H) and zero(dv(H,p))
    assert dot({(i,):p[i] for i in I},{(i,):p[i] for i in I},-4)=={0:4}
    return p,H
def grd(F,p):return {(a,)+i:mul(p[a],v,-16) for i,v in F.items() for a in I}
def dv(F,p):
    return {i[1:]:lin(*[(g[j],mul(p[j],F[flip[j],*i[1:]],-16)) for j in I],div=2) for i in F if i[0]==0}
def prod(A,B):return lin(*[(g[j],mul(A[j],B[flip[j]],-16)) for j in I],div=2)
def MV(H,k):return [prod([H[i,j] for j in I],k) for i in I]
def outer(l,r):return sym(ts(lambda i,j:mul(l[i],r[j],-16)))
def fpair(i,j,a,b):
    p,h=plane(i,a);q,k=plane(j,b);s0=[lin(c,d) for c,d in zip(p,q)]
    S=scalar(dot(h,k,-16))
    T=sym(ts(lambda i,j:prod([h[i,l] for l in I],[k[j,l] for l in I])))
    U=dv(T,s0);L=dv(U,s0)
    u=MV(h,q);v=MV(k,p)
    times=lambda H,t:{i:mul(z,t,-16) for i,z in H.items()}
    A=outer([mul(u0,S[()],-12) for u0 in p],q)
    B=plus((-1,outer(q,MV(h,v))),(-1,outer(p,MV(k,u))))
    C=plus((-1,times(k,prod(q,u))),(-1,times(h,prod(p,v))))
    D=outer(u,v)
    E=plus(A,(2,B),C,(2,D),(2,sym(grd(U,s0))),metric(lin((-4,S[()]),(-1,tr(A)),div=2)))
    assert zero(dv(E,s0))
    assert tr(D)==L[()]
    return s0,dict(S=S,T=T,U=U,L=L,A=A,B=B,C=C,D=D,E=E,R=L,j=scalar(tr(E)))
def fsource(J,p):
    V=dv(J,p);d=dv(V,p)[()]
    R=lin((1,tr(J),X),d)
    return plus((2,J,2*X),grd(grd(scalar(R),p),p),(-1,metric(R),X),(-4,sym(grd(V,p)),X),(2,metric(d),X))
def smooth(P,c,mass):
    # invert D=d*(t^2 + 2b + t^-2) + X. expand in X first.
    Y=defaultdict(int)
    b=1 if c else -1
    for key,v in P.items():
        n,mo,x,z,q=decode(key)
        assert mo==q==0
        for j in range((n-3)//2 if mass else int(n>=5)):
            for l in range((n-3)//2-j):
                h=n-2-2*j-2*l
                u=(-b)**l*math.comb(2*j+1+l,l)*(-1)**j*v
                if c:
                    for (a,e),k in reduce_cross_shift(z,j+1):
                        Y[h,a,e,x+j]+=u*k
                else:
                    assert u%4**(j+1)==0
                    Y[h,0,z,x+j]+=u//4**(j+1)
    return clean(Y)
@lru_cache(None)
def reduce_cross_shift(z,p):
    B={z+i:math.comb(2*(12-p),i+12-p)*(-1 if (12-p+i)%2 else 1) for i in range(p-12,13-p)}
    return list(reduce_cross(B).items())
def one(c,a,b,e,l):
    pairs=[(0,1,2,3),(0,2,1,3)]
    i,j,m,n=pairs[c]
    p,H=fpair(i,j,a,b)
    y,F=fpair(m,n,e,l)
    R={}
    for name in specification():
        ii,jj,k=name
        f=H[ii]
        for _ in range(int(k)):f=dv(grd(f,p),p)
        R[name]={(power(v),0,decode(v)[3],0):w for v,w in dot(f,F[jj]).items()}
    for L in 'TABCD':
        h=fsource(H[L],p)
        for O in 'TABCD'['TABCD'.index(L):]:
            R['X'+L+O]=smooth(dot(h,F[O],5),c,True)
    for pre,d in [('g',False),('m',True)]:
        R[pre+'1']=smooth(dot(H['E'],F['E'],5),c,d)
        R[pre+'2']=smooth(dot(H['j'],F['j'],5),c,d)
    V=plus((4,H['U'],X),(-4,grd(H['L'],p)))
    R['V']=smooth(dot(V,F['U'],5),c,True)
    for name in ['SS','SR','RR']:R[name]=smooth(dot(H[name[0]],F[name[1]],5),c,True)
    return R
def flatten():
    raw={(c,*h):one(c,*h) for c in (0,1) for h in product((0,1),repeat=4)}
    O=defaultdict(lambda:defaultdict(int))
    for (c,a,b,u,v),G in raw.items():
        for key,Y in G.items():
            for swap in (0,1):
                for (n,k,z,x),val in Y.items():
                    hh=(a,b,u,v) if not swap else (u,v,a,b)
                    A,B,C,D=hh
                    if swap and not c:
                        # Plane-wave odd tensors change sign under t -> -t.
                        val*=(-1)**(n+sum(hh));z=-z
                    label=key if key in specification() or key[0]=='g' else key+'.'+str(x)
                    if c:
                        O[label][((A,C,B,D),n,k,z),0]+=val
                        O[label][((A,C,D,B),n,-k,z),0]+=val*(-1 if z%2 else 1)
                    else:O[label][(hh,n,k,z),0]+=val
    g0=math.gcd(*[math.gcd(*r.values()) for r in O.values()])
    return {k:{i:v//g0 for i,v in C.items() if v} for k,C in O.items() if any(C.values())}
if __name__=='__main__':
    F=flatten()
    pickle.dump(F,open(OUT/'flat','wb'))
    print('direct flat columns',len(F))
