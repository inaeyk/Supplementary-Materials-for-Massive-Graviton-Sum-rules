"""Find the row space of the directly assembled amplitude. Work over Z[M] with unit pivots."""
import math, pickle,sys
from collections import defaultdict,Counter
from pathlib import Path
from amplitude import OUT,specification
from functools import lru_cache
def order(r):
    h,n,pole,z=r
    return (-n-sum(h),-n,h,abs(pole),pole,abs(z),z)
def data():
    t=pickle.load(open(OUT/'matrix','rb'))
    F=defaultdict(dict)
    for name,c in t.items():
        for (h,n,r,z,m,x),v in c.items():
            key=name if name in specification() or name[0]=='g' else name+'.'+str(x)
            F[key][((h,n,r,z),m)]=v
    return F
def isum(*terms):
    result=defaultdict(int)
    for t in terms:
        a,C,*shift=t; l=shift[0] if shift else 0
        if a:
            for (r,m),v in C.items():result[r,m+l]+=a*v
    return {k:v for k,v in result.items() if v}
def byrow(col,r):
    return {m:col[r,m] for m in range(20) if (r,m) in col}
def clearcol(col,B,r):
    d=byrow(B,r)
    assert set(d)=={0}
    pivot=d[0]
    if not any((r,m) in col for m in range(20)):return col
    res=isum((pivot,col),*[(-f,B,m) for m,f in byrow(col,r).items()])
    assert all(f%pivot==0 for f in res.values())
    return {k:f//pivot for k,f in res.items()}
def einstein(F):
    # decompose the conserved exchange as a polynomial in X and a simple pole 1/(X-1).
    # numerator scaled by six. g = same at zero. Store X powers and p=-1/(X-1).
    W=[isum((6,F['m1.'+str(j)]),(-2,F['m2.'+str(j)]),(-1,F['m3.'+str(j)])) for j in range(4)]
    for j in range(3):
        W[j]=isum((1,W[j]),*[(3,F['m3.'+str(a)]) for a in range(j+1,4)])
    P=isum(*[(-3,F['m3.'+str(a)]) for a in range(4)])
    g=isum((6,F['g1']),(-2,F['g2']),(-4,F['g3']))
    assert g==isum((1,W[0]),(1,P))
    return dict(zip(['W0','W1','W2','W3','P','S0','S1'],W+[P,isum((6,F['SS.0'],2)),isum((6,F['SS.1'],2))]))
def erank(keys,cols,point=7,prime=65537):
    import numpy as np
    rows=sorted({r for c in cols.values() for r,m in c},key=order)
    print('dimensions',len(rows),len(keys))
    lookup={r:i for i,r in enumerate(rows)}
    M=np.zeros((len(rows),len(keys)),dtype='int64')
    for j,k in enumerate(keys):
        for (r,m),v in cols[k].items():M[lookup[r],j]+=v*point**m%prime
    piv=[]
    for i in range(len(rows)):
        a=M[i]%prime
        ix=np.flatnonzero(a)
        if not len(ix):continue
        j=ix[0];piv.append((rows[i],keys[j]))
        a=a*pow(int(a[j]),-1,prime)%prime
        M[i+1:]=(M[i+1:]-M[i+1:,j,None]*a)%prime
    return piv
def rname(r):return ''.join(map(str,r[0]))+'_'+str(r[1])+'_'+str(r[2])+'_'+str(r[3])
if __name__=='__main__':
    F=data()
    E=einstein(F)
    C=specification()
    B={**{k:F[k] for k in C},**E}
    for k in (B,F,{**B,**F}):
        P=erank(C+sorted(set(k)-set(C)),k)
        print(len(P),[(rname(r),a) for r,a in P])
    print('N X mod powers',len(F))
