"""Symbolic d=3 tree inverse and contact operations. """
from waves import *
import math,time,itertools,pickle,sys
from collections import defaultdict
from pathlib import Path
from functools import reduce
OUT=Path('work')
OUT.mkdir(exist_ok=True)
def size(A):return sum(map(len,A.values()))
def terms(A):return [decode(k) for k in list(A)[:10]]
def make(side,a,b):
    i,j=[(0,1),(2,3),(0,2)][side]
    p,S,T,A,B,C,D=pair(i,j,a,b)
    A,B,C,D=[low(f,-5) for f in (A,B,C,D)]
    U=divergence(T,p)
    L=divergence(U,p)
    E=plus(A,(2,B),C,(2,D),(14,T),(2,sym(der(U,p))),metric(lin((-6,S[()]),(-1,S[()],M),(-1,tr(A)),div=2)))
    assert zero(low(divergence(E,p),-3))
    assert low(plus(L,(-1,scalar(tr(D))),(-3,S)),-4)=={():{}}
    return p,dict(S=S,T=T,A=A,B=B,C=C,D=D,E=low(E,-1),L=low(L,-5),U=low(U,-3),R=scalar(cut(tr(D),-3)))
def prepare(par):
    side,a,b=par
    p,V=make(side,a,b)
    with open(OUT/f'pair{side}{a}{b}','wb') as f:pickle.dump((p,V),f,5)
def get(i,a,b):
    with open(OUT/f'pair{i}{a}{b}','rb') as f:return pickle.load(f)
def rotate(t):
    return {i:lin(((-1)**sum(j>0 for j in i),v)) for i,v in t.items()}
def tensor_source(J,p):
    # rhs multiplied by 2 X(X-1)
    V=divergence(J,p)
    D=divergence(V,p)[()]
    T=lin((1,tr(J),X),D)
    Y=plus((2,sym(der(V,p))),(-1,metric(D)))
    return low(plus((2,J,2*X),(-2,J,X),der(der(scalar(T),p),p),(-1,metric(T),X),(-2,Y,X),(2,Y)), -1)
def dot(A,B,lo=3):
    l=len(next(iter(A)))
    return lin(*[(math.prod(g[j] for j in i),mul(v,B[tuple(flip[j] for j in i)],lo)) for i,v in A.items()],div=2**l)
def move(A,n):
    return {i:{j+n:v for j,v in p.items()} for i,p in A.items()}
def remainder(A,p,bias,mass,bottom=-5):
    # Box minus its degree-two part minus (bias + mass)
    out={}
    for i,T in A.items():
        a={}
        for k,v in T.items():
            n=power(k)
            if n+1<bottom:continue
            if n>=bottom:
                a[k]=a.get(k,0)+v*(1-n*n-bias)
                if mass:a[k+X]=a.get(k+X,0)-v
            for c,m in p[0]:
                u=k+m+N
                a[u]=a.get(u,0)-c*(2*n+1)*v
        out[i]=clean(a)
    for j in (1,2):
        R={i:boost(A,i,j) for i in A}
        for i in A:
            out[i]=lin(out[i],lin(boost(R,i,flip[j]),div=2),*[(c,R[i],k+N) for c,k in p[flip[j]]],lo=bottom)
    return out
def pieces(A,p,bias,mass,side,lo=-3):
    # t channel: reserve (z+1/z-2)^k until after contractions.
    # s channel: leading coefficient 4.
    F=low(A,lo+2)
    k=1
    while not zero(F):
        F=move(F,-2*N-(Q if side==2 else 0))
        if side!=2:F=plus(F,div=4)
        yield k,F
        k+=1
        F=remainder(F,p,bias,mass,lo+2)
def channels():return list(itertools.product((0,1),repeat=2))
BINO={}
def feed(T,den=0):
    # (q-1) t^n -> (n-1)/2 t^(n-1). Scale by 2^11.
    # coefficient of q^a includes inverse t-channel q factor already.
    out={}
    for k,v in T.items():
        a=(k+128)%256-128
        n=power(k)
        key=(n,a)
        base=k-a
        if key not in BINO:
            rows=[]
            c=2048
            for j in range(n-2):
                if not c:break
                rows.append((j*N,c))
                c=c*(a-j)*(n-1-j)//(2*(j+1))
            BINO[key]=rows
        for j,c in BINO[key]:
            idx=base-j
            out[idx]=out.get(idx,0)+c*v
    return clean(out)
if __name__=='__main__':
    t=time.time()
    p,V=make(2,0,0)
    print('ms',time.time()-t)
    print([(j,size(f)) for j,f in V.items()])
    for f in [V['T'],V['U'],V['L']]:
        dd=lin(*[(c*e,{N*2+i+j:1}) for c,i in p[0] for e,j in p[0]],*[(-c*e,{N*2+i+j:1}) for c,i in p[1] for e,j in p[2]])
        rem=remainder(f,p,2,True)
        assert zero(low(plus(rem,(-1,box(f,p)),(2,f),(1,f,X),(-1,{i:mul(dd,u,-6) for i,u in f.items()})),-4))
    print('box passed',time.time()-t)
    J=tensor_source(V['C'],p)
    print('source',size(J),time.time()-t)
    for k,R in pieces(J,p,2,True,2):
        print('inverse',k,size(R),round(time.time()-t,3),flush=True)
        A=dot(R,V['C'])
        B=feed(A)
        print('dot',len(A),len(B),round(time.time()-t,3),flush=True)
