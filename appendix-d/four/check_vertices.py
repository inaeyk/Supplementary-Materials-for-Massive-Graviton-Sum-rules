"""curved4. Exact 4D volume-tensor and Ward checks.

Run python -B check_vertices.py with SymPy. No external input.
Tests nonzero-curvature commutators for general E, trace and divergence
completions, the off-shell Schouten reductions, and the Bose and physical
polarization rows in two conformal slice gauges. Expected zero residuals
and a rank-three physical matrix at both signs. No tolerance.
"""
from itertools import product
import sympy as sp

diag = (-1, 1, 1, 1)
eta = sp.diag(*diag)
time, ex, ey, axis = sp.eye(4).columnspace()
indices = range(4)


def dot(a,b):
    return sp.expand((a.T*eta*b)[0])


def vol(*a):
    # [ell,n,v,w]=1, with epsilon = i times this determinant convention.
    return sp.expand(sp.Matrix.hstack(*a).det()/sp.I)


def ward_commutator():
    # All components of E arbitrary apart from antisymmetry in slots 0,1.
    def E(a,b,c):
        if a == b:
            return 0
        return (1 if a < b else -1)*sp.Symbol('E%d%d%d' % (min(a,b),max(a,b),c))
    # [D_a,D_b] on covariant E, evaluated at K=1 with orthonormal axes.
    def comm(a,b,*slots):
        result = 0
        for slot,c in enumerate(slots):
            def at(d):
                return E(*slots[:slot],d,*slots[slot+1:])
            result += diag[c]*(int(c == a)*at(b) - int(c == b)*at(a))
        return result
    for i in indices:
        trace = sum(diag[a]*E(i,a,a) for a in indices)
        D1 = sum(diag[a]*diag[b]*comm(a,b,a,b,i) for a,b in product(indices, repeat=2))/2
        D2 = sum(diag[a]*diag[b]*comm(a,b,i,b,a) for a,b in product(indices, repeat=2))
        assert not sp.expand(D1-trace) and not sp.expand(D2-trace)
    print('Commutator on antisymmetric E: 1 + 1 = 2 times its trace.')


def odd(p,k,x,y,z):
    q = p+k
    K0 = vol(p,k,x,y)
    W0 = vol(q,x,y,z)
    d = dot(x,y)
    a,b,l,t = dot(x,k),dot(y,p),dot(x,z),dot(y,z)
    C = l*t*K0
    A = d*dot(z,p-k)*W0/2
    B = (b*l-a*t)*W0
    return sp.Matrix([C,A,B])


def off_shell():
    p,k = time+axis,time-axis
    x,y = ex+sp.I*ey, time-axis+ex-sp.I*ey
    for u,r in ((x,p),(y,k)):
        assert dot(u,u) == dot(u,r) == dot(r,r) == 0
    z = sp.Matrix(sp.symbols('z0:4'))
    d = dot(x,y)
    a,b,l,t = dot(x,k),dot(y,p),dot(x,z),dot(y,z)
    q = p+k
    C,A,B = odd(p,k,x,y,z)
    U,W = vol(p,x,y,z),vol(k,x,y,z)
    F = d*(t*vol(p,k,x,z) - l*vol(p,k,y,z))
    G = b*l*U - a*t*W
    H = b*l*W - a*t*U
    D = dot(q,z)*d*(U-W)
    T = dot(z,z)*d*vol(p,k,x,y)
    assert not sp.expand(F-A+D/2-T)
    assert not sp.expand(F-H-2*C)
    assert not sp.expand(B-G-H)
    def gauge(current):
        return sp.expand(sum(q[i]*current.diff(z[i]) for i in indices))
    assert gauge(A) == gauge(B) == 0
    columns = sp.Matrix([[gauge(curr).coeff(j) for curr in (D,T)] for j in z])
    assert columns.rank() == 2
    print('D,T divergence columns on a hard configuration: rank',columns.rank())


def rows(s):
    ell,n = (time+axis)/sp.sqrt(2),(time-axis)/sp.sqrt(2)
    v,w = (ex+sp.I*ey)/sp.sqrt(2),(ex-sp.I*ey)/sp.sqrt(2)
    assert vol(ell,n,v,w) == 1
    p,k,q = ell+v,ell-v,2*ell
    normal = time if s < 0 else axis
    X,Y = w+n+s*p,w-n-s*k
    for a,b in ((X,p),(Y,k),(v,p),(w,q)):
        assert dot(a,a) == dot(b,b) == dot(a,b) == dot(normal,a) == 0
    assert dot(X,v) == 1
    t = sp.Symbol('t')
    def mixed(function,first,second):
        return sp.expand(function(first+t*second)).coeff(t,1)/2
    V = odd(p,k,p+t*v,Y,w)
    first = odd(p,k,p,Y,w)
    second = V.applyfunc(lambda x: sp.expand(x).coeff(t,1)/2)
    third = odd(p,k,X,Y,q)
    matrix = sp.Matrix.vstack(first.T, second.T, third.T)
    assert matrix == sp.Matrix([[0,4,4],[0,3,4],[-16,0,0]])
    print('s =',s,'physical C,A,B', matrix.tolist(),'det',matrix.det())
    # Verify hhh Bose-symmetry rank on the same physical screens.
    swap = (V-odd(-q,k,w,Y,p+t*v)).applyfunc(sp.expand)
    sym = sp.Matrix.vstack(swap.subs(t,0).T,swap.applyfunc(lambda x:x.coeff(t)/2).T)
    assert sym.rank() == 2 and sym*sp.Matrix([1,-1,0]) == sp.zeros(2,1)
    print('  self-symmetry differences', sym.tolist())
    # Scalar, massive vector, and the two-form dual scalar.
    scalar = mixed(lambda x: dot(x,Y)*vol(p,k,x,Y),p,X)
    crossed = mixed(lambda x: dot(x,Y)*dot(x,k)*dot(Y,p),p,X)
    vector = dot(p,Y)*vol(p-k,p,Y,w)
    assert (scalar,vector,crossed) == (4,-4,-4)
    print('  S, J, crossed derivative scalar',scalar,vector,crossed)
    # Test massless vector failure, and failure of a putative conservation
    # law for E_{nu a}{}^a at nonzero curvature.
    assert mixed(lambda x:dot(x,Y)*vol(p-k,x,Y,q),p,X) != 0
    # Direct rank-one evaluation of dual linearized Riemann coupling.
    z = sp.Matrix(sp.symbols('z0:4'))
    x = p+t*v
    curv = -vol(x,Y,q,z)*(dot(x,q)*dot(Y,z)-dot(Y,q)*dot(x,z))
    assert sp.expand(curv-odd(p,k,x,Y,z)[2]) == 0


if __name__ == '__main__':
    ward_commutator()
    off_shell()
    rows(-1)
    rows(+1)
    print('All vertex checks passed.')
