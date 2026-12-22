from solve import *
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
import time,json
M=s.Symbol('M')
def matrix(cols,rows,keys):
    return s.Matrix([[sum(v*M**m for m,v in byrow(cols[k],r).items()) for k in keys] for r in rows])
def makepivot(F):
    C=specification()
    P=erank(C+sorted(set(F)-set(C)),F)
    return [r for r,k in P],[k for r,k in P]
def getdet(F,R,K):
    A=matrix(F,R,K)
    print('det',len(K),s.factor(DM.from_Matrix(A).domain.to_sympy(DM.from_Matrix(A).det())),flush=True)
    return A
def build():
    F=data()
    E=einstein(F)
    C=specification()
    B={**{k:F[k] for k in C},**E}
    R,K=makepivot(F)
    RC=[r for r,k in zip(R,K) if k in C]
    U=[r for r,k in zip(R,K) if k not in C]
    # A first pivot selection produced apparent exceptional masses 3 and 3/2.
    # T-T columns avoid those factors and give a constant determinant.
    T=[{'XAA.1':'XTT.3','XAA.2':'XTT.2'}.get(k,k) for k in K if k not in C]
    getdet(F,RC,C)
    H=getdet(F,RC+U,C+T)
    R0,K0=makepivot(B)
    U0=[r for r,k in zip(R0,K0) if k not in C]
    print(U0)
    H0=getdet(B,RC+U0,C+['W1','S0','S1'])
    return F,E,RC,U,T,U0
def transfer(F,R,base,keys):
    A=DM.from_Matrix(matrix(F,R,base))
    B=DM.from_Matrix(matrix(F,R,keys))
    print('solving',A.shape,B.shape,flush=True)
    sol,den=A.solve_den(B)
    sol,den=sol.cancel_denom(den)
    sden=s.sympify(sol.domain.to_sympy(den))
    print('denominator',s.factor(sden),flush=True)
    return sol.to_Matrix(),sden
def serial(A,d):
    return [[str(s.factor(v/d)) for v in row] for row in A.tolist()]
def test_all(F,base,keys,S,d):
    # Exact sparse polynomial multiplication, across all coefficients, over Z[M].
    def co(f):
        return [(i[0],int(v)) for i,v in s.Poly(f,M,domain=s.ZZ).terms() if v]
    den=co(d)
    for i,k in enumerate(keys):
        terms=[(-a,F[k],m) for m,a in den]
        for j,col in enumerate(base):
            terms.extend((a,F[col],m) for m,a in co(S[j,i]))
        diff=isum(*terms)
        if diff:
            print(k,len(diff),list(diff.items())[:2],flush=True)
            raise ArithmeticError
    print('all residuals exactly zero',len(keys),flush=True)
def main():
    F,E,RC,U,T,U0=build()
    C=specification()
    pack={}
    for label,V,Vr,subs in [('Einstein',{**{k:F[k] for k in C},**E},U0,['W1','S0','S1']),('general',F,U,T)]:
        base=C+subs
        keys=sorted(set(V)-set(base))
        R=RC+Vr
        sol,d=transfer(V,R,base,keys)
        if label=='Einstein':print('Einstein',keys,serial(sol[-3:,:],d))
        test_all(V,base,keys,sol,d)
        pack[label]=dict(base=base,other=keys,map=serial(sol,d),rows=list(map(rname,R)))
        Path('reduction.json').write_text(json.dumps(pack,indent=1))
        print(label,'saved')
if __name__=='__main__':main()
