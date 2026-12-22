"""Derive the ten constraints on Einstein exchanges and reconstruct the non-Einstein example."""
import json,re
from pathlib import Path
import sympy as s
def read(f):return json.loads(Path('clean',f+'.json').read_text('utf8'))
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
r=s.Symbol('r')
q=s.Rational
S=read('dimensionless')
fam=read('scalar-free')
@lru_cache(None)
def get(a):
 assert re.fullmatch(r'[0-9r +*/()\-]+',a)
 return s.sympify(a,locals={'r':r})
c={k:s.Matrix([get(a) for a in v]) for k,v in S['columns'].items()}
def col(label,x):
 return sum((x**int(k.split('.')[1])*v for k,v in c.items() if k.startswith(label+'.')),s.zeros(30,1))
def T(x,e):
 w=s.zeros(30,1)
 for i in range(5):
  for j in range(i,5):
   w+=e[i]*e[j]*(1 if i==j else 2)*col('X'+'TABCD'[i]+'TABCD'[j],x)
 return w/(2*x)
C=s.Matrix.hstack(*(c[k] for k in S['basis'][:20]))
assert C==s.eye(30)[:,:20]
Y=[T(int(x),list(map(q,e))) for x,e in fam['massive']]
Y+=[col('V',x)/x for x in fam['vectors']]
G=c["g1"]-(c["g2"]+2*c["g3"])/3
D=s.Matrix.hstack(*Y,G)
M=D[20:,:10]
factors=[int(x)-r for x,e in fam['massive']]+[s.Integer(1)]*3
full=D[20:,:].subs(r,0)*s.diag(*[1/f.subs(r,0) for f in factors],1)
tab=s.Matrix([list(map(int,line.split())) for line in Path('table3-matrix.txt').read_text().splitlines()])
assert s.diag(28800,80,240,240,32,32,4,q(2,3),32,2)*full==tab
print('Matches printed 110 entries')
assert all(s.Poly(p,r,domain=s.QQ) is not None for p in D)
print('All 20 responses polynomial after rescaling, all 20 contact columns the identity')
def determinant(A): 
 m=DomainMatrix.from_Matrix(A,field=False).to_dense()
 return s.Poly(m.domain.to_sympy(m.det()),r,domain=s.QQ)
den=determinant(M)
def num(k):
 m=M.copy()
 m[:,k]=-G[20:,:]
 return determinant(m)
nums=[num(k) for k in range(10)]
l,u=q(-13,1000),q(1,125)
def checkroot(p):
 return p.count_roots(l,u)
print('degrees',[a.degree() for a in [den]+nums])
print('root counts',[checkroot(a) for a in [den]+nums])
print('couplings',[format(float(s.sqrt(f.subs(r,0)*n.eval(0)/den.eval(0))),'.6f') for n,f in zip(nums,factors)])
assert all(f.subs(r,u)>0 and n.eval(0)*den.eval(0)>0 for n,f in zip(nums,factors))
assert not any(checkroot(a) for a in [den]+nums)
nc=-D[:20,:10]*s.Matrix([p.as_expr() for p in nums])-G[:20,:]*den.as_expr()
assert all(s.expand(p)==0 for p in C*nc + D[:,:10]*s.Matrix([p.as_expr() for p in nums])+G*den.as_expr())
print('all 30 residuals zero identically. Common denominator nonzero on full interval.')

# The first 20 columns of the reduced matrix are the contact unit vectors.
# Reconstruct the quartic coefficients, then compare to the saved calculation.
weights=[s.factor(f*n.as_expr()/den.as_expr()) for f,n in zip(factors,nums)]
quartics={name:s.factor(nc[i]/den.as_expr()) for i,name in enumerate(S['basis'][:20])}
for a,b in zip(weights,fam['weights']): assert s.cancel(a-get(b))==0
for k,a in quartics.items():assert s.cancel(a-get(fam['quartics'][k]))==0
out=dict(weights=list(map(str,weights)), quartics={k:str(v) for k,v in quartics.items()})
Path('reconstructed.json').write_text(json.dumps(out,indent=2))
print('PASS all 10 squared couplings and all 20 quartics reconstructed')

# Independent route to the Einstein rules. Do not insert P,Q into the solve.
x=s.Symbol('x')
t0=col('SS',0)[20:,:]
t1=col('SS',1)[20:,:]-t0
Ein=s.Matrix.hstack(G[20:,:],t0,t1)
rows=[1,4,8]
pivot=Ein[rows,:]
print('determinant of rows 2,5,9 =',pivot.det())
assert pivot.det()!=0
massive=T(x,[14*r,1,2,1,2])[20:,:]/(x-r)
a=(pivot.inv()*massive[rows,:]).applyfunc(s.factor)
assert (Ein*a-massive).applyfunc(s.cancel)==s.zeros(10,1)
print('Coefficients of one unit e2^2, in the massless and two scalar directions:',list(a))
p=(16*(x-1)*(x-r)-(3*x-4)**2)/128
q=(4*r-x)*p+(3*x-4)*(x-r)*x/32
assert (a-s.Matrix([1-3*x/4,-4*x*p/(x-r),4*x*q/(x-r)])).applyfunc(s.cancel)==s.zeros(3,1)
print('PASS all ten rows reduce to R1/4, R2 and R3 in d=3 for symbolic curvature')
