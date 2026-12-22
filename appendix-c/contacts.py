"""Select a basis of 20 covariant quartics by evaluating the leading homogeneous terms."""
import itertools as it
from math import prod
import numpy as np
from fractions import Fraction
LEG=range(4)
PERMS=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]
# S,T; U=div T; L=div U; F=divergences of each J; S2=scalar currents
def choices():
    for n in [0,2,4,6]:
        for group in ('SL','TABCD','Uabcd','lmno','R'):
            for i,j in it.combinations_with_replacement(group,2):
                w=n-deg(i)-deg(j)
                if w>=0:yield n,i,j,w//2
def deg(i):
    return 0 if i in 'STR' else 1 if i=='U' else 2 if i in 'LABCD' else 3 if i in 'abcd' else 4
def testpair(p,q,h,k):
    dot=lambda a,b:np.sum((a@g)*(g@b))
    g=np.diag([-1,1,-1])
    s=p+q
    sym=lambda a:(a+a.T)//2
    S=dot(h,k)
    T=sym(h@g@k)
    U=T@g@s
    v=k@g@p;u=h@g@q
    A=S*sym(np.outer(p,q))
    B=-sym(np.outer(q,h@g@v)+np.outer(p,k@g@u))
    C=-q@g@u*k-p@g@v*h
    D=sym(np.outer(v,u))
    R=np.outer(h,k)+np.outer(k,h)
    L=U@g@s
    f=dict(S=S,T=T,U=U,L=L,A=A,B=B,C=C,D=D,R=R)
    for a,b in zip('ABCD','lmno'):
        Y=f[a]@g@s
        f[a.lower()]=Y
        f[b]=Y@g@s
    return f,s@g@s
def dot(a,b):
    eta=np.array([-1,1,-1])
    if np.isscalar(a):return a*b
    return np.sum(a*b*([1,eta,np.outer(eta,eta),1,np.outer(np.outer(eta,eta),np.outer(eta,eta))][2 if a.shape==(3,3) else 1 if a.shape==(3,) else 4]))
def sample(z,flags):
    D=z*z-1
    p=[np.array([D,D,0],dtype=object),np.array([D,-D,0],dtype=object),np.array([-D,-z*z-1,-2*z],dtype=object),np.array([-D,z*z+1,2*z],dtype=object)]
    def leg(v,j):
        t=np.array([0,v[2],v[1]],dtype=object)
        return 2*np.outer(v,v) if j==0 else np.outer(v,t)+np.outer(t,v)
    H=[leg(v,j) for v,j in zip(p,flags)]
    ret=[0]*len(list(choices()))
    for i,j,k,l in PERMS:
        a,f=testpair(p[i],p[j],H[i],H[j]);b,g=testpair(p[k],p[l],H[k],H[l])
        for n,(_,r,s,powr) in enumerate(choices()):
            ret[n]+=(dot(a[r],b[s])+dot(a[s],b[r]))*f**powr
    return ret
if __name__=='__main__':
    import sympy as s
    vals=[(z,flags) for z in (2,3,4,5) for flags in it.product((0,1),repeat=4)]
    A=s.Matrix([sample(*v) for v in vals])
    for n in range(0,7,2):
        inds=[j for j,(k,*_) in enumerate(choices()) if k==n]
        print(n,[list(choices())[inds[i]] for i in A[:,inds].rref()[1]])
