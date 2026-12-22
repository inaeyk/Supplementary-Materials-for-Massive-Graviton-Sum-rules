"""curved4. Test the curved A-current divergence on exact TT waves.

Run python -B check_ward_waves.py with SymPy. No external input. Uses
two exact tensor waves with tangent frequencies 2,3 and arbitrary equal
mass. Direct coordinate derivatives must give a nonzero divergence
K E_{nu a}{}^a for both curvature signs. No tolerance.
"""
from itertools import permutations, product
import sympy as sp

u, lam, f, fp, g, gp = sp.symbols('u lambda f fp g gp')
dim = range(4)
I = sp.I


def check(s):
    # Orthonormal metric in conformal frame with coordinates u,k,1,2.
    sign = (s,-s,1,1)
    # Coordinate partial d/du on the free waves, including derivative of
    # their full oscillatory factors. The wave equation removes f'' and g''.
    def du(z):
        ddf = 2*fp/u + (lam/u**2-4)*f
        ddg = 2*gp/u + (lam/u**2-9)*g
        return (z.diff(u) + z.diff(f)*fp + z.diff(fp)*ddf
                + z.diff(g)*gp + z.diff(gp)*ddg)
    def gamma(a,i,j):
        top = (a == i)*(j == 0)+(a == j)*(i == 0)-s*sign[i]*(i == j)*(a == 0)
        return -sp.Integer(top)/u
    def covariant(T, rank, frequency):
        grad = {}
        for idx in product(dim,repeat=rank):
            z = T.get(idx,sp.S.Zero)
            for a in dim:
                x = du(z) if a == 0 else (I*frequency*z if a == 1 else 0)
                for i,c in enumerate(idx):
                    for j in dim:
                        y = T.get(idx[:i]+(j,)+idx[i+1:])
                        if y is not None:
                            x -= gamma(j,a,c)*y
                if x:
                    grad[a,*idx] = sp.expand(x)
        return grad
    h = {(2,2): f/u**2, (3,3): -f/u**2}
    k = {(2,3): g/u**2, (3,2): g/u**2}
    Dh,Dk = covariant(h,2,2),covariant(k,2,3)
    E = {}
    # epsilon_{ijbc} h^b{}_d (D_a k^{cd}) plus exchanged term.
    for i,j,b,c in permutations(dim):
        eps = sp.LeviCivita(i,j,b,c)*sign[b]*sign[c]*u**2
        for a,d in product(dim,repeat=2):
            term = (h.get((b,d),0)*Dk.get((a,c,d),0)
                    + k.get((b,d),0)*Dh.get((a,c,d),0))
            if term:
                E[i,j,a] = E.get((i,j,a),0) + eps*sign[d]*term
    E = {k: sp.expand(v) for k,v in E.items() if sp.expand(v) != 0}
    DE = covariant(E,3,5)
    J = {}
    for i,j in product(dim,repeat=2):
        z = sum(sign[a]*u**2*(DE.get((a,i,a,j),0)+DE.get((a,j,a,i),0))/2
                for a in dim)
        if sp.expand(z):
            J[i,j] = sp.expand(z)
    DJ = covariant(J,2,5)
    results = []
    for i in dim:
        div = sum(sign[m]*u**2*DJ.get((m,m,i),0) for m in dim)
        tr = sum(sign[m]*u**2*E.get((i,m,m),0) for m in dim)
        assert sp.expand(div+s*tr) == 0
        results.append(sp.factor(div))
    assert results[0] != 0
    print('s =',s,'covariant divergence:',results)


if __name__ == '__main__':
    check(-1)
    check(+1)
    print('Both directly differentiated Ward residuals match K times the trace.')
