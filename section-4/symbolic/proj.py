from packet import *
import sympy as s
d,m,x,u=s.symbols('d m x u')
def cv(f):
    # Convert FLINT exponents as well as coefficients before doing SymPy arithmetic.
    result = s.S.Zero
    for powers, c in f.to_dict().items():
        i,j,k,l = map(int, powers)
        result += s.Rational(int(c.p), int(c.q))*d**i*m**j*x**k*u**l
    assert not result.has(s.Float)
    return result
def read(a,n):
    return [s.factor(cv(a[k][n])) for k in ['cyclic','pair','scalar']]+[s.factor(cv(a['full'][n])/d/(d-1)/(x-d+2))]
if __name__=='__main__':
    A=generate()
    for typ in ('PPPP','PUUP','PTPP','PUUU','UPTU','PTPT'):
        print(typ,read(A if typ=='PPPP' else generate(typ,limit=3),2))
    for n in (4,6):
        a,b,c,j=read(A,n)
        print(n,c,s.factor((j-m*b/6)))
