import sympy as s
x,K,r,t=s.symbols('x K r t')
q=s.Rational(4,3)
P=(36*(x-1)*(x-2*r)-(4*x-4)**2)/384
Q=(6*r-x)*P+(3*x-4)*(x-2*r)*(x-1)/32
h=1-3*x/4
F=s.cancel(x*(Q+(K-6*r)*P)/(x-2*r)+3*K*h/40)
D=25*x**2-32*x+16
H=20*x*(x-1)*(4-x)
assert s.cancel(F.diff(r)-x*(x-1)**2*(x-K)/(12*(x-2*r)**2))==0
assert s.cancel(F.subs(r,0)*480-K*D+H)==0
assert s.cancel(F.subs(r,2*x/9)*480-x*(36*x*x+(9*K-132)*x+96))==0
m=s.Poly(H.diff(x)*D-H*D.diff(x),x)
print(m.factor_list(),m.count_roots(q,4))
lo=s.Rational(1710349,10**6);hi=s.Rational(1710350,10**6)
assert m.count_roots(lo,hi)==1
assert s.Rational(1617,1000)<H.subs(x,lo)/D.subs(x,hi)<H.subs(x,hi)/D.subs(x,lo)<s.Rational(13,8)
assert (9*s.Rational(1617,1000)-132)**2<4*36*96
z=[a for a in m.nroots(n=30) if a.is_real and q<a<4][0]
print(z,(H/D).subs(x,z))
def moments(w):
 return s.cancel((w+h*0).subs({r:2*t/9})*h.subs(x,t)/(x-4*s.Rational(1,9)*t)*x + (-h)*s.Rational(9,5)*w.subs({r:2*t/9,x:t}))
c0=s.factor(moments(P).subs(t,0))
c1=s.factor(-moments(Q).subs(t,0))
print('C0',c0,'C1',c1,'K residual',s.cancel(c1/c0-H/D))
assert s.cancel(c1/c0-H/D)==0
print('K-13/8',(H/D).subs(x,z)-s.Rational(13,8))
