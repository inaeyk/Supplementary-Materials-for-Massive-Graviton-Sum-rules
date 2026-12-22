"""Direct local amplitude in a flat expanding chart. Formal derivative frequency w.
Degree n stores w^(W-n) with the mismatch coordinate u=(sum omega)w.
No geometrical reference solutions or predicted kernels enter.
"""
import sys, itertools as it, time
from flint import fmpq_mpoly_ctx, fmpq as Q
ctx=fmpq_mpoly_ctx.get(('d','m','x','u'))
D,M,X,u=ctx.gens()
O=ctx.constant(1)
# Coefficients are rational polynomials; only numerical division in series.
def S(a):
    if isinstance(a,F): return a
    return F([O*a]+[0]*N)
class F(list):
    def __add__(a,b):
        b=S(b)
        return F([x+y if x and y else x or y for x,y in zip(a,b)])
    __radd__=__add__
    __iadd__=__add__
    def __neg__(a):return F([-t if t else 0 for t in a])
    def __sub__(a,b):return a+-S(b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,F):
            return F([t*b if t and b else 0 for t in a])
        out=F([0]*(N+1))
        for i,x in enumerate(a):
            if not x:continue
            for j,y in enumerate(b[:N+1-i]):
                if y: out[i+j]=out[i+j]+x*y
        return out
    __rmul__=__mul__
    def __truediv__(a,b):return a* (Q(1)/b)
    def shift(a,i=1):
        return F(([0]*i+list(a))[:N+1])
    def t(a,wt): # logarithmic derivative of coefficient, without phase
        return F([t*(n-wt)-t.derivative(3)*u if t else 0 for n,t in enumerate(a)])
    def inv(a):
        c=O/a[0]
        b=S(c)
        for i in range(1,N+1): b[i]=-sum(a[j]*b[i-j] for j in range(1,i+1))*c
        return b
    def descend(a,W): # factor a^(d-1-4b), b=(d-2)/2
        out=[]
        for n,v in enumerate(a):
            y=O*0
            if v:
                for (i,j,k,l),coef in v.to_dict().items():
                    r=coef*D**i*M**j*X**k
                    for h in range(l): r*=d-3+W-n+h
                    y+=r
            out.append(y)
        return out
g=(-1,1,1,1,1)
I=range(5); sp=range(1,5)
pairs=list(it.product(I,repeat=2)); triples=list(it.product(I,repeat=3))
def mult(*idx):return d-4 if 4 in idx else 1
def mat(fn):return {(i,j):fn(i,j) if (i==4)==(j==4) else S(0) for i,j in pairs}
def mm(a,b):return mat(lambda i,j:sum(a[i,k]*b[k,j]*g[k] for k in I))
def tr(a):return sum(a[i,i]*g[i]*mult(i) for i in I)
def dot(a,b):return sum(a[i,j]*b[i,j]*(g[i]*g[j])*mult(i,j) for i,j in pairs)
def add(*mats):return {i:sum(a[i] for a in mats) for i in mats[0]}
def scale(a,t):return {i:v*t for i,v in a.items()}
def rot(a,l,idx): # lower indices, - boost
    return -sum((a[idx[:j]+(l if k==0 else 0,)+idx[j+1:]] for j,k in enumerate(idx) if k in (0,l)),S(0))
def grad(a,idx,l,k,w):
    return a[idx]*k[l]+(rot(a,l,idx) if l else a[idx].t(w)).shift()
def conn(a,k,w):
    der={(i,j,l):grad(a,(j,l),i,k,w) for i,j,l in triples}
    return {(i,j,l):(der[j,i,l]+der[l,i,j]-der[i,j,l])/2 for i,j,l in triples}
def act(h,c):
    return {(i,j,l):sum(h[i,a]*c[a,j,l]*g[a] for a in I) for i,j,l in triples}
def cc(a,b):
    return mat(lambda i,j:sum(a[k,i,l]*b[l,j,k]*(g[k]*g[l])*mult(i,j,k,l) if 4 not in (i,j)
                        else a[k,i,l]*b[l,j,k]*(g[k]*g[l]) for k,l in pairs))
def div(c,k,w):
    return mat(lambda i,j:sum(grad(c,(a,i,j),a,k,w)*g[a]*(mult(a) if 4 not in (i,j) else 1) for a in I)-(c[0,i,j].shift()*(d-5) if i==j==4 else 0))
def leg(i,typ,vec):
    # scalar mode w^(-b) in a notation where w=E/a: a^-b times oscillatory series
    sg=1 if i<2 else -1
    q=S(1) if i<2 else S(1)-S(u/2).shift()
    k=[q*sg]+[q*z for z in (*vec,0)]
    l=q*sg
    inv=l.inv()
    f=S(d-2 if typ=='P' else 1)
    for n in range(1,N+1):
        h=n-1-b
        f+= (S(f[n-1])*(-(h*(h+d-1)+m)/(2*n))*inv).shift(n) if i<2 else S(0)
    if i>=2:
        # denominator expansion mixes previous orders, build term by term
        term=f
        for n in range(1,N+1):
            h=n-1-b
            term=(term*inv*(-(h*(h+d-1)+m)/(2*n))).shift()
            f+=term
    t=(0,-vec[1],vec[0],0,0)
    z=(0,0,0,1,0)
    n=(0,*vec,0)
    def dt(f,W):return f*l+(f.t(W+b)+f*d).shift()
    if typ=='P':
        W=2
        a=f*q*q
        v=dt(a,2)*inv*sg
        j=dt(v,2)*inv*sg
        transverse=F([(a[p]-j[p])/(d-2) if a[p] or j[p] else 0 for p in range(N+1)])
        A=mat(lambda i,k:a if not(i or k) else v*n[i+k] if not(i*k) else
              j*(n[i]*n[k])+transverse*(int(i==k)-n[i]*n[k]))
    elif typ in ('U','V'):
        if typ=='V': t=z
        W=1
        a=f*q
        v=dt(a,1)*inv*sg
        A=mat(lambda i,k:a*t[i+k] if not i*k else v*(t[i]*n[k]+n[i]*t[k]))
    elif typ=='T':
        W=0
        A=mat(lambda i,k:f*((d-3)*t[i]*t[k]-int(i==k and i>=3)))
    elif typ=='X':
        W=0
        A=mat(lambda i,k:f*(t[i]*z[k]+t[k]*z[i]))
    else:raise ValueError(typ)
    return A,k,W
def wave(a,k,wt,mass): # -Box+mass; all powers measured relative to w^2
    k2=k[0]*k[0]-sum(q*q for q in k[1:])
    n=len(next(iter(a)))
    rots=[{ix:rot(a,l,ix) for ix in a} for l in sp]
    out={}
    for ix,v in a.items():
        dt=v.t(wt)
        second=dt.t(wt)+dt*(d-1)+v*mass
        first=(dt*2+v*(d-2))*k[0]
        for l,ro in zip(sp,rots):
            fac=mult(l) if 4 not in ix else 1
            first-=ro[ix]*k[l]*2*fac
            second-=rot(ro,l,ix)*fac
        out[ix]=v*k2+first.shift()+second.shift(2)
    return out
def solve(a,k,wt,mass):
    w=wt-2
    p=(k[0]*k[0]-sum(q*q for q in k[1:]))[0]
    inv=O/p
    y={i:S(0) for i in a}
    for n in range(N+1):
        defect=wave(y,k,w,mass)
        for ix in a:y[ix][n]=(a[ix][n]-defect[ix][n])*inv
    return y
def generate(types='PPPP',cos=0,sin=1,limit=4,dim=D,mass=M):
    global N,b,d,m
    d,m=dim,mass
    b=(d-2)/2
    W=sum({'P':2,'U':1,'T':0,'X':0,'V':1}[i] for i in types)
    N=W+2-limit
    H={};C={};K={};w={};J={};T={}
    for i,vec in enumerate(((1,0,0),(-1,0,0),(cos,sin,0),(-cos,-sin,0))):
        a,k,r=leg(i,types[i],vec)
        ix=(i,)
        assert not any(tr(a)) and not any(any(v) for v in wave(a,k,r+b,m+2).values())
        H[ix]=a;K[ix]=k;w[ix]=r+b
        C[ix]=conn(a,k,r+b)
    def splits(idx,n):
        for a in it.combinations(idx,n):
            yield a,tuple(i for i in idx if i not in a)
    def allsplits(idx):
        for n in range(1,len(idx)):yield from splits(idx,n)
    for n in (2,3):
        for ix in it.combinations(range(4),n):
            w[ix]=sum(w[i,] for i in ix)
            K[ix]=[sum(K[i,][l] for i in ix) for l in I]
            H[ix]=scale(add(*(mm(H[a],H[z]) for a,z in splits(ix,1))),Q(1,n))
            C[ix]=add(conn(H[ix],K[ix],w[ix]),*(scale(act(H[a],C[z]),-1) for a,z in allsplits(ix)))
            if n==2:
                T[ix]=tr(H[ix])
                A=add(div(C[ix],K[ix],w[ix]+1),
                    *(scale(cc(C[a],C[z]),-1) for a,z in splits(ix,1)),
                    scale({ij:h.shift(2) for ij,h in H[ix].items()},m-(d-1)))
                s=tr(A)-T[ix].shift(2)*m/2
                J[ix]=mat(lambda i,j:-2*A[i,j]+(s*g[i] if i==j else 0))
                check=tr(J[ix])+T[ix].shift(2)*m-wave({():T[ix]},K[ix],w[ix],0)[()]*(d-2)/4
                assert not any(check),('trace',ix,str(check)[:250])
                for j in I:
                    err=sum(grad(J[ix],(i,j),i,K[ix],w[ix]+2)*g[i]*mult(i) for i in I)
                    assert not any(err),('div',ix,j,str(err)[:250])
    # gamma^{-1} : (Ric + CC), constant determinant
    q=tuple(range(4))
    cyc=sum(dot(H[a],H[z]) for a,z in splits(q,1))*Q(3,4)
    eh=cyc.shift(2)*((d-1)/3)
    for a,z in allsplits(q):
        eh+=tr(cc(C[a],C[z]))
        for l,r in allsplits(z):
            eh+=dot(H[a],cc(C[l],C[r]))*((-1)**len(a))
    eh=eh*2
    contact=S(0);gpair=S(0);scalar=S(0);tensor=S(0)
    # clear d(d-1)(x-d+2)
    mult1=(X-d+2)*(d-1)*d
    for a,z in splits(q,2):
        if 0 not in a:continue
        def inv(v,y,wt):return solve({():v},K[z],wt,y)[()]
        gpair+=T[a]*T[z]
        c=(d-2)/4
        contact+=T[a]*(wave({():T[z]},K[z],w[z],0)[()]*c-T[z].shift(2)*(2*m+c*(X-2*(d-1))))*X*d/4
        scalar+=(T[a]*inv(T[z],X,w[z])).shift(4)
        jt=tr(J[z])
        tensor+=dot(J[a],solve(J[z],K[z],w[z]+2,2+X))*mult1
        tensor-=tr(J[a])*(inv(jt,2+X,w[z]+2)*((X-d+2)*(d-1))+inv(jt,2+X-2*d,w[z]+2)*(X-2*(d-1)))
    return {name:val.descend(W+2) for name,val in dict(cyclic=cyc.shift(2),pair=gpair.shift(2),scalar=scalar,EH=eh,tensor=tensor,full=tensor+eh*mult1-contact).items()}
if __name__=='__main__':
    for k,v in generate(sys.argv[1],limit=int(sys.argv[2]),dim=O*int(sys.argv[3]) if len(sys.argv)>3 else D).items():
        print(k,v)
