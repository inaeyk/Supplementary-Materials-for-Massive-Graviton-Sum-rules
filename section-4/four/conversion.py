"""Run python -B conversion.py. Input is the exact
right-angle solution in curved.py, checked by importing that calculation.
Homogenize the conserved source solution and check all trace terms.
"""
import sympy as s
import curved

def check():
    M,q,K,X=s.symbols('M q K X')
    out=curved.solve()
    def homogeneous(f,j):
        return s.expand(K**j*f.subs({q:q/K,M:M/K}))
    u,v,one,x1,x2,x3,f0,f1=[homogeneous(a,j) for a,j in zip(out,(1,1,0,1,2,3,2,3))]
    assert (one,x1,x2,x3)==(1,4*M/3,q**2,q**3)
    print('M=m_*^2, K=Lambda/3, q=m_X^2')
    print('homogeneous contacts',u,v)
    print('homogeneous F0, F1',f0,f1)
    a=s.Rational(1,2)
    z=q+2*K; t=q-6*K
    for y in (z,t):
        assert s.cancel((a*X-M)**2/(X+y)-(a*a*(X+y)-2*a*(M+a*y)+(M+a*y)**2/(X+y)))==0
    B=(M+a*z)**2/4
    C=(M+a*t)**2*t/(12*(q-2*K))
    massless_C=(M-3*K)**2/4
    assert s.cancel(C.subs(q,0)-massless_C)==0
    assert s.cancel((B+C).subs(K,0)-(M+a*q)**2/3)==0
    assert s.cancel((B.subs(q,0)+massless_C).subs(K,0)-M**2/2)==0
    # Solve in variables that absorb the first equation: no massless
    # contribution to the scalar rules, hence both corrections are fixed.
    F=f0+B+C
    G=f1-z*B-t*C
    rho,sigma=[s.factor(h.subs(q,0)/(-4*M)) for h in (F,G)]
    print('multipliers of 3q-4M',rho,sigma)
    p=s.cancel((F-rho*(3*q-4*M))*(q-2*K)/(4*q*M**2))
    g=s.cancel((G-sigma*(3*q-4*M))*(q-2*K)/(4*q*M**3))
    x,r=s.symbols('x r')
    P,Q=[s.factor(a.subs({q:x*M,K:r*M})) for a in (p,g)]
    print('P,Q',P,Q)
    assert s.cancel(P-(x-1)*(5*x+4-18*r)/96)==0
    assert s.cancel(Q-(6*r-x)*P-(3*x-4)*(x-2*r)*(x-1)/32)==0
    assert P.subs(x,1)==Q.subs(x,1)==0
    assert s.cancel(P.subs(r,0)-(5*x*x-x-4)/96)==0
    assert s.cancel(Q.subs(r,0)-x*(x-1)*(x-4)/24)==0
    # Fixed-ratio example in all three signs, one additional massive
    # coupling squared set to 1. This tests the algebra only for hhhh.
    for xx in (s.Rational(4,3),s.Integer(2)):
        for rr in (s.Rational(1,10),s.Integer(0),s.Rational(-1,10)):
            C0=s.cancel(xx*P.subs({x:xx,r:rr})/(xx-2*rr))
            y=s.cancel((-Q/P).subs({x:xx,r:rr}))
            b=s.cancel((3*xx/4-1)/4)
            assert C0>0 and y>0 and b>=0
            assert s.cancel(C0*y+xx*Q.subs({x:xx,r:rr})/(xx-2*rr))==0
            print('example x,r,b1^2,C0,y',xx,rr,b,C0,y)
    print('PASS both signs, scalar shift, flat and massless distinction')

if __name__=='__main__':check()
