"""Flat-space mass bounds and table. Adapted from verify_flat.py."""
import sympy as s
D,x,b,l=s.symbols("D x b l")
U=(3*D-4)*x**3-8*(2*D-3)*x**2+16*(D-2)*x
Q=U+b*((3*D-2)*x**2-4*(D-2)*x)+l*(1-3*x/4)
h=s.Rational(4,3)
def same(y,z=0):
    assert s.simplify(s.expand(y-z))==0
same(4*Q.subs(x,1),12*(D-4)+4*b*(6-D)+l)
same(Q.subs({b:h,l:64*(8-3*D)/27}),(x-h)**2*((3*D-4)*x+4*(8-3*D)/3))
B=8*(3*D**2-3*D-2-2*s.sqrt(D*(D-2)*(3*D-4)))/(3*D-2)**2
q=(8*(2*D-3)-(3*D-2)*B)/(2*(3*D-4))
same(Q.subs({b:B,l:0}),(3*D-4)*x*(x-q)**2)
R=s.sqrt((D**2+14*D-24)/(3*D-4))
B0=(15*D**2+90*D-152-16*(3*D-4)*R)/(3*D-2)**2
q0=(4*(D-6)+8*R)/(3*D-2)
same(Q.subs(l,-12*(D-4)-4*b*(6-D)).subs(b,B0),(3*D-4)*(x-1)*(x-q0)**2)
V=s.diff(Q.subs(l,-16*b/(D-2)),b)
same((U+b*V).subs(x,1),(D-4)*(3-b*(D-4)/(D-2)))
same(V.subs(x,h),s.Rational(64,9))
same((U+h*V).subs(x,h))
def test(d,A,G,pairs,C,M):
    t=[sum(g*r**k for r,g in pairs) for k in range(4)]
    same(A+4*G+t[0]-3*s.sympify(t[1])/4)
    same(64*(d-1)*C-4*(6-d)*A-64*s.sympify(G)/(d-2)-(3*d-2)*t[2]+4*(d-2)*t[1])
    same(64*(d-1)*M+12*(d-4)*A+(3*d-4)*t[3]-8*(2*d-3)*t[2]+16*(d-2)*t[1])
test(D,0,4,[(4,8)],4*(D-1)/(D-2),0)
test(D,0,(3*x-4)/16,[(x,1)],V/(64*(D-1)),-U/(64*(D-1)))
test(5,0,s.Rational(1,32),[(s.Rational(3,2),1)],s.Rational(143,3072),s.Rational(135,2048))
for d in range(4,12):
    u,v=U.subs(D,d),V.subs(D,d)
    roots=s.Poly(s.diff(u,x)*v-u*s.diff(v,x),x).intervals(eps=s.Rational(1,10**18))
    pts=[h]+[(a+c)/2 for (a,c),_ in roots if a>h]
    endpoint=max((-u/v).subs(x,p) for p in pts)
    print('%2d   %.9f   %.9f   %.9f'%(d,B.subs(D,d),endpoint,h if d<=6 else B0.subs(D,d)))
