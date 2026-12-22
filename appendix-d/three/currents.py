"""Apply TT and current curls. Drop a single factor of i from every odd structure. Restore i^2 for two of them."""
from flat import *
from functools import lru_cache
def curl(A,p,flat=False,external=False):
    J=grd(A,p) if flat else der(A,p,external)
    y={}
    for key in A:
        mu=key[0]
        a,b=((1,2),(1,0),(0,2))[mu]
        y[key]=lin(J[a,b,*key[1:]],(-1,J[b,a,*key[1:]]),div=2 if not mu else 1)
    return y if len(key)==1 else sym(y)
def sign(i,b,flat):
    return ((-1 if i>=2 else 1)*(4 if b==0 else -1),0) if flat else ((-1,0) if b else None)
def yflip(T,i,a,flat):
    u=sign(i,a,flat)
    if not u:return plus((1,T,M),(-1,T))
    return plus((u[0],T))
def check():
    for flat in (False,True):
        for i in range(4):
            def one(a):
                if flat:return plane(i,a)
                return P[i],wave(a,*PARS[i])
            for a in range(2):
                p,H=one(a)
                C=curl(H,p,flat,True)
                H1=yflip(one(1-a)[1],i,a,flat)
                assert zero(low(plus(C,(-1,H1)),-7)) and not zero(low(plus(C,H1),-7))
    check_waves()
    print("All sixteen external curl tests passed.")
def rot3(A):return {i:lin(((-1)**sum(j>0 for j in i),v)) for i,v in A.items()}
@lru_cache(None)
def source(side,a,b,flat):
    i,j=((0,1),(2,3),(0,2),(1,3))[side]
    if flat:return fpair(i,j,a,b)
    return make(side,a,b)
@lru_cache(None)
def both(side,a,b,flat):
    p,H0=source(side,a,b,flat)
    H=H0.copy()
    # Box div(Y) can reach degree 7 and needs U through at least t^(-4).
    if not flat:H['U']=divergence(H['T'],p)
    i,j=((0,1),(2,3),(0,2),(1,3))[side]
    dvv=(dv if flat else divergence)
    def y(k):
        return plus(yflip(source(side,1-a,b,flat)[1][k],i,a,flat),yflip(source(side,a,1-b,flat)[1][k],j,b,flat))
    H['P']=plus(y('S'),div=2)
    H['Y']=y('T')
    H['Z']=curl(H['T'],p,flat)
    H['W']=curl(H['U'],p,flat)
    H['O']=dvv(dvv(H['Y'],p),p)
    H['a']=y('A')
    H['b']=y('B')
    H['c']=y('C')
    H['d']=y('D')
    H['Q']=curl(H['A'],p,flat)
    H['F']=curl(H['B'],p,flat)
    H['G']=curl(H['C'],p,flat)
    H['H']=curl(H['D'],p,flat)
    H['J']=dvv(H['Y'],p)
    return p,H
if __name__=='__main__':check()
