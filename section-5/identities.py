"""Bounds in the dimensionless conventions in Paper I."""
import sympy as sp

x,d,t,z,k=sp.symbols('x d t z k')
h=sp.Rational(4,3)
delta=-t
lam=-(d-1)*t/(d-2)
P=(4*(d-1)**2*(x-1)*(x-delta)-(d*x-4)**2)/(64*(d-1)*(d-2))
Q=(2*lam-x)*P+(3*x-4)*(x-delta)*(x-2*(d-3)/(d-2))/32
F=Q+(z-2*lam)*P
H=64*(d-1)*x*F-(x+t)*k*(3*x-4)
c=4*(d-1)*(d-3)*t/((d-1)**2*t+4)
G=lambda a: a*(a-1)**2/(a+t)
def zero(label,expr):
    assert sp.factor(expr)==0,(label,sp.factor(expr))
    print('OK',label)

zero('at zero',F.subs(x,0)-P.subs(x,0)*(z-c))
zero('at h',F.subs(x,h)-(z-h)*P.subs(x,h))
zero('leading coefficient',sp.expand(H).coeff(x,4)-(3*d-4))
zero('four dimensions',F.subs({d:4,z:h})-(x-1)**2*(x-h)/24)
zero('four-dimensional pair comparison',
     G(sp.Rational(1,3))-G(h)-sp.Rational(4,27)/((t+sp.Rational(1,3))*(t+h)))
zero('massless term',H.subs(x,0)-4*t*k)
zero('sum of two positive roots',
     -sp.expand(H).coeff(x,3)/(2*(3*d-4))-
     (8*(2*d-3)-(3*d-2)*z-2*(d-1)*(d-4)*t/(d-2))/(2*(3*d-4)))
B=8*(3*d**2-3*d-2-2*sp.sqrt(d*(d-2)*(3*d-4)))/(3*d-2)**2
q=(8*(2*d-3)-(3*d-2)*B)/(2*(3*d-4))
zero('flat polynomial',
     H.subs({z:B,k:4*B/(d-2),t:0})-(3*d-4)*x*x*(x-q)**2)
N=(3*d-4)*x*(x-q)**2+(B-x)*t*(d*x-4)**2/((d-2)*(x+t))
zero('continuation of the flat combination',H.subs({z:B,k:4*B/(d-2)})-(x+t)*N)
zero('slope for higher dimensions',
     sp.diff(2*lam-Q/P,x).subs(x,h)-1
     +3*(h+t)*(h-2*(d-3)/(d-2))/(32*P.subs(x,h)))

def light(n,T):
    pp=P.subs({d:n,t:T})
    f=sp.factor((2*lam-Q/P).subs({d:n,t:T}))
    roots=sp.polys.polytools.intervals(sp.cancel(sp.diff(f,x)).as_numer_denom()[0],
                                       eps=sp.Rational(1,10**22),inf=h)
    v=[h]+[(a+b)/2 for (a,b),mult in roots if a>h]
    return max([f.subs(x,vv) for vv in v])
print('d    flat lightest, flat unrestricted, AdS lightest, threshold, AdS equality')
for n in range(4,12):
    T=sp.Rational(n-2,9)
    fl,un,ad,cross=light(n,0),B.subs(d,n),light(n,T),c.subs({d:n,t:T})
    assert un>fl
    print(n,*[f'{float(v):.9f}' for v in (fl,un,ad,cross)],ad<=cross)
