"""Recover the five pivots and compare sum rules.
Run python -B solve.py with SymPy. No data files or tolerance.
"""
import sympy as sp
from waves import initialize,amplitude,w,solution
from poly import extract
M,K,q,d=sp.symbols('M K q d')

def rightangle(p,D,W,N):
    return sum(sp.sympify(v)*M**k for (u,k,s,c),v in extract(p,D,W).items() if u==N and c==0)

def test(D,H):
    rows={}
    for labels in ('LLLL','LLUU','TLLL'):
        W=sum(w(l) for l in labels)
        initialize(D,6 if labels=='LLLL' else 2,H)
        a=amplitude(labels)
        for n in ([8,6,4] if labels=='LLLL' else [6]):
            rows[labels,n]=[rightangle(p,D,W,n) for p in a]
    r=sp.Matrix([rows[z] for z in [('LLLL',8),('LLUU',6),('TLLL',6),('LLLL',6),('LLLL',4)]])
    A=r[:,[0,1,3,6,7]]
    det=sp.factor(A.det())
    assert det==15552, (D,H,det)
    ans=(-A.inv()*r[:,[2,4,5]]*sp.Matrix([1,q**2,q**3])).applyfunc(sp.expand)
    c0,c1,X1,F0,F1=ans
    table=sp.Matrix([c0,c1,1,X1,q**2,q**3,F0,F1])
    assert (r*table).applyfunc(sp.expand).is_zero_matrix
    # Check both displayed polarization equations before taking their difference.
    ell1,ell2,G0,G1=sp.symbols('lambda1 lambda2 G0 G1')
    a,b=(r[:2,:]*sp.Matrix([ell1,ell2,G0/4,M*G1/4,0,0,0,0]))
    first=192*(2*ell1+ell2)/M+3*(D-10)*H*G0/(2*M)-3*(D-2)*G1/4
    assert sp.cancel(8*a/(3*M)-first)==0
    assert sp.cancel(-2*b/M-first-G0+3*G1/4)==0
    if __name__=='__main__':
        import json
        with open(f'pivots-d{D}-K{H}.json','w') as out:
            json.dump(dict(columns='lambda1 lambda2 X0 X1 X2 X3 F0 F1'.split(),
                rows=['LLLL 8','LLUU 6','TLLL 6','LLLL 6','LLLL 4'],
                matrix=r.tolist(),solved=[0,1,3,6,7],determinant=det,
                solution=table.tolist()),out,default=str,indent=1)
    # Check equality to precisely the symbolic amplitudes supplied to the all-angle test.
    pred=solution()
    from poly import aspoly
    for j,p in enumerate(table):
        v=[rightangle(aspoly(C[j]),D,1,3) for C in pred]
        assert sp.expand(v[0]+v[1]*q**2+v[2]*q**3-p)==0
    assert sp.expand(X1-4*M/3)==0
    assert (r[1,:]+r[0,:]*sp.Rational(4,3)).applyfunc(sp.expand)==sp.Matrix([[0,0,-2*M,sp.Rational(3,2),0,0,0,0]])
    assert (ans-closed().subs({d:D,K:H})).applyfunc(sp.expand).is_zero_matrix
    print('d',D,'K',H,'det',det,'solutions',list(ans),flush=True)
    if D==5:print('5x8 exact minor and accompanying columns',r,flush=True)

def closed():
    return sp.Matrix([
        (2*(d+2)*M+3*(18-d)*K)/192,
        -(M+3*K)/12,
        4*M/3,
        -M**2+2*M*K/3-(d-2)*(2*d-3)*K**2/4+(6-d)*q**2/16,
        4*M**3/3-2*d*K*M**2/3+(4*d**2-5*d-2)*K**2*M/3
          -(2*d**3-10*d**2+17*d-10)*K**3/2+(3*d*K/8-M/2)*q**2+d*q**3/16])

def polynomial_comparison():
    # Undo both trace divisions. Work before summing, dropping only 3q-4M.
    alpha=(d-2)/4
    z=q+2*K
    u=q-2*(d-1)*K
    den=q-(d-2)*K
    B=(M+alpha*z)**2/d
    C=(M+alpha*u)**2*u/(d*(d-1)*den)
    f,g=closed()[3:]
    P=(4*(d-1)**2*(q-M)*den-(d*q-4*M)**2)/(64*(d-1)*(d-2))
    Q=-u*P+(3*q-4*M)*den*(q-2*(d-3)*M/(d-2))/32
    for s in (f+B+C-4*q*P/den,g-z*B-u*C-4*q*Q/den):
        h=sp.cancel(s/(3*q-4*M))
        assert not h.has(q) and not sp.denom(h).has(K,M)
        print('multiple of 3q-4M',sp.factor(h))
    assert sp.cancel(C.subs(q,0)-2*(M-2*alpha*(d-1)*K)**2/(d*(d-2)))==0
    assert sp.cancel((B+C).subs(K,0)-(M+alpha*q)**2/(d-1))==0
    assert sp.cancel((B+C).subs(q,0).subs(K,0)-M**2/(d-2))==0
    print('PASS symbolic scale restoration, traces, both curvature signs and flat limits')
if __name__=='__main__':
    polynomial_comparison()
    for dim in range(4,12):
        for H in (0,1):test(dim,H)
