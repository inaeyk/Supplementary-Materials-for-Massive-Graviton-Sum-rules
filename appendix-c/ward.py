from waves import *
import sympy as s
def cols(i,j,a,b):
    p,S,T,A,B,C,D=pair(i,j,a,b)
    U=divergence(T,p)
    L=divergence(U,p)[()]
    R=der(der(S,p),p)
    G=plus(A,(2,B),C,(2,D),(14,T))
    for f in (G,T,plus((1,T,M)),metric(S[()]),metric(lin((1,S[()],M))),metric(tr(A)),metric(L),R,sym(der(U,p))):
        yield low(divergence(f,p),2)
if __name__=='__main__':
    rows=set()
    import math
    for par in ((0,2,0,0),(0,2,0,1)):
        F=list(cols(*par))
        for i in F[0]:
            for k in set.union(*[set(q[i]) for q in F]):
                z=[q[i].get(k,0) for q in F]
                rows.add(tuple(n//math.gcd(*z) for n in z))
    A=s.Matrix(list(rows))
    print(A.shape,A.nullspace())
