from proj import *
def coeffs(f):
    a,b=s.div(*s.fraction(s.cancel(f)),x)
    A=s.Poly(a,x)
    assert A.degree()<=3
    return [s.factor(A.nth(i)) for i in range(4)]+[s.factor(b/s.denom(s.cancel(f))*(x-d+2)/(2-d))]
def extract():
    A=generate()
    h1,h2,h3=[read(T,2) for T in (A,generate('PUUP',limit=6),generate('PTPP',limit=6))]
    y,z,t=s.symbols('q1 q2 X1')
    sys=[row[0]*y+row[1]*z+row[3].subs(x,t) for row in (h1,h2,h3)]
    sol=s.solve(sys,[y,z,t],dict=True)[0]
    assert len(sys)==3 and [s.cancel(sol[a]-b) for a,b in zip((y,z,t),(0,-m/6,4*m/3))]==[0]*3
    print('grade zero',sol)
    print('Three initial equations in column order [cyclic, pair, scalar, graviton]')
    for row in (h1,h2,h3):print(row)
    def reduce(n):
        a,b,c,j=read(A,n)
        return c,s.cancel(j+a*sol[y]+b*sol[z])
    c,j=reduce(4)
    print('Longitudinal E^6 [scalar, graviton] after substitution',c,s.factor(j))
    f=s.cancel(-j/c)
    c,j=reduce(6)
    print('Longitudinal E^4 [scalar, graviton] after substitution',c,s.factor(j))
    g=s.cancel(-(j+c.subs(x,0)*f)/c.coeff(x)) if c.is_Add else s.cancel(-(j+c.subs(x,0)*f)/s.diff(c,x))
    def norm(f):
        a=coeffs(f)
        return [s.factor(a[0]+sol[t]*a[1]),a[2],a[3],a[4]]
    for row in (f,g):
        print('raw',coeffs(row))
        print('normalized',norm(row))
    return f,g
if __name__=='__main__': extract()
