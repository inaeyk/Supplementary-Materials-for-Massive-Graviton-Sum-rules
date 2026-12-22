"""Sew the s and t channels in arbitrary-angle kinematics. u follows by 3<->4."""
from diagram import *
from functools import lru_cache
def jet(F,bottom):
    # q=1+epsilon. Powers epsilon^j lower the eventual energy degree by j.
    result={}
    for i,P0 in F.items():
        row={}
        for k,v in P0.items():
            a=(k+128)%256-128;n=power(k)
            if n<bottom:continue
            for j,c in pascal(a,n-bottom):
                m=k-a+j
                row[m]=row.get(m,0)+c*v
        result[i]=clean(row)
    return result
@lru_cache(None)
def pascal(a,n):
    L=[]
    v=1
    for j in range(n+1):
        L.append(((1-N)*j,v))
        v=v*(a-j)//(j+1)
        if not v:break
    return L
def integrate(F):
    R={}
    for k,v in F.items():
        j=k%256
        n=power(k)
        assert j<=11 and n>=3
        m=k-j
        R[m]=R.get(m,0)+v*(2048>>j)*factorial(n+j-1)//factorial(n-1)
    return clean(R)
def collapse(T):
    return integrate(jet(scalar(T),3)[()])
def sew(A,B):
    return integrate(dot(A,B))
def ltimes(A,B,sym=False):
    # signed metric multiplicities
    for i in A:
        if sym and i[0]>i[1]:continue
        yield A[i],B[tuple(flip[h] for h in i)],math.prod(g[h] for h in i)*(2 if sym and i[0]!=i[1] else 1)
def fastdot(A,B):
    ds=len(next(iter(A)))
    u={}
    for p,q,a in ltimes(A,B,ds==2):
        for k,v in mul(p,q,3).items():u[k]=u.get(k,0)+a*v
    assert all(v%(2**ds)==0 for v in u.values())
    return integrate({k:v//(2**ds) for k,v in u.items() if v})
def angular(P,l):
    # (z+1/z-2)^l
    Y={}
    for k,v in P.items():
        for j in range(-l,l+1):
            m=k+j*Z
            Y[m]=Y.get(m,0)+v*math.comb(2*l,l+j)*(-1 if (l+j)%2 else 1)
    return clean(Y)
def addup(A,B):
    for k,v in B.items():A[k]=A.get(k,0)+v
def operator(f,p,j):
    for _ in range(j):f=box(f,p)
    return f
def specification():
    return ('SS0 SS1 SL0 TT1 TA0 TC0 SS2 SL1 LL0 TT2 TA1 TB1 TC1 SS3 SL2 LL1 TT3 TA2 TB2 TC2'.split())
def setup(par):
    c,a,b=par
    p,D=get(c,a,b)
    right={}
    for u,v in channels():
        y,V=get(1 if c==0 else 2,u,v)
        if c:V={k:rotate(r) for k,r in V.items()}
        right[u,v]=V
    return p,D,right
def timer(*x):
    print(*x,flush=True)
if __name__=='__main__':
    p,V=make(2,0,0)
    J=tensor_source(V['C'],p)
    W=rotate(V['C'])
    WJ=jet(W,-5)
    t=time.time()
    for k,R in pieces(J,p,2,True,2):
        A=jet(R,-3)
        B=fastdot(A,WJ)
        print(k,size(A),len(B),time.time()-t,flush=True)
        if k in (10,12):
            assert B==feed(dot(R,W))
