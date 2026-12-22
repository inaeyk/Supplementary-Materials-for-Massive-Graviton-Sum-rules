"""Use symbolic reduction to solve for squared couplings of the scalar-free family."""
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from pathlib import Path
from functools import lru_cache
import json,itertools
M,x,r=s.symbols('M x r')
f=s.factor
Q=s.Rational
S=[(1,(-40,7,0,7,0)),(3,(3,Q(1,2),1,0,0)),(20,(20,Q(1,2),1,0,0)),
   (3,(62,Q(35,2),29,0,0)),(8,(-145,Q(-41,2),-29,0,0)),(10,(-221,-24,-34,0,0)),
   (2,(-116,Q(11,2),-29,0,0))]
data=json.loads(Path('reduction.json').read_text())
def lookup(section):
    d=data[section];base=d['base'];cols=d['other']
    return dict(zip(base+cols,[s.eye(len(base))[:,j] for j in range(len(base))]+
                    [s.Matrix([s.sympify(z[i]) for z in d['map']]) for i in range(len(cols))]))
L=lookup('general')
def val(prefix,t):
    return sum((w*t**int(k.split('.')[1]) for k,w in L.items() if k.startswith(prefix+'.')),s.zeros(30,1))
def grav():
    return L['g1']-L['g2']/3-L['g3']*Q(2,3)
def massive(v,es,curvature=0):
    t=M*v
    a,b,c,d,e=es
    B=dict(zip('TABCD',[M*a+curvature,b,c,d,e]))
    return sum((B[i]*B[j]*(1 if i==j else 2)*val('X'+i+j,t) for i,j in itertools.combinations_with_replacement('TABCD',2)),s.zeros(30,1))/(2*t*(t-1))
def vector(v):
    return val('V',M*v)/v
def scalar(v,c,d):
    return (c*M)**2*val('SS',v*M)+2*c*M*d*val('SR',v*M)+d*d*val('RR',v*M)
def einstein():
    ell=lookup('Einstein')
    # These are derived by imposing unit weights on W0,W2,W3,P respectively.
    U=s.Matrix.hstack(*[ell[k][-3:,:] for k in ('W0','W1','W2','W3','P','S0','S1')])
    W0,W1,W2,W3,P,S0,S1=s.symbols('W0 W1 W2 W3 P S0 S1')
    sol=s.solve(list(U*s.Matrix([W0,W1,W2,W3,P,S0,S1])),(W1,S0,S1))
    print('extracted', {str(k):str(f(v)) for k,v in sol.items()})
    # Only now compare with the proposed kernel, using the first relation.
    F=2*(1-x/2)**2-x*(4-3*x)**2/(32*(x-r))
    J=(x-4*r)*F-x*(x-4)*(3*x-4)/8
    for t,H in [(S0,F),(S1,J)]:
        L0=sol[t].subs({W0:1,W2:(M*x)**2,W3:(M*x)**3,P:-r/(x-r)})
        diff=f((L0/(1 if t==S0 else M)).subs(M,1/r)-H)
        print('kernel difference',t,diff)
        assert not f(diff/(x-Q(4,3))).has(x)
    # Full unrestricted matrix on coupling inputs. No geometric data.
    t=s.symbols('t')
    mt=massive(t,(0,1,2,1,2),14)[20:,:].applyfunc(s.cancel)
    g0=grav()[20:,:];g1=scalar(0,1,0)[20:,:];g2=scalar(1,1,0)[20:,:]-g1
    print('unrestricted Einstein rank control',s.Matrix.hstack(g0,g1,g2).rank())
    assert s.Matrix.hstack(g0,g1,g2).rank()==3
    kernel=(mt+F.subs({x:t,r:1/M})*g1+J.subs({x:t,r:1/M})*g2-(1-3*t/4)*(g0+2*g1-8*g2/M)).applyfunc(s.cancel)
    print('coupling restriction check',list(kernel))
    assert kernel==s.zeros(10,1)
def table():
    A=s.Matrix.hstack(*[massive(v,e) for v,e in S],*[vector(v) for v in (2,5,8)],grav()).applyfunc(s.cancel)
    T=A[20:,:]
    print('building ten equations')
    scales=[M*v-1 for v,e in S]+[1]*4
    H=(T*s.diag(*scales)).applyfunc(s.cancel)
    def prim(row):
        D=s.lcm([s.denom(a) for a in row])
        R=[s.expand(a*D) for a in row]
        G=s.gcd_list(R)
        return [s.cancel(a/G) for a in R]
    mat=s.Matrix([prim(row) for row in H.tolist()])
    dom=DM.from_Matrix(mat)
    print('matrix domain',dom.domain)
    D=f(dom.domain.to_sympy(dom[:,:10].det()))
    print('det',D,flush=True)
    Z,den=dom[:,:10].solve_den(-dom[:,10:])
    Z,den=Z.cancel_denom(den)
    d=dom.domain.to_sympy(den)
    w=[f(a*c/d) for c,a in zip(scales,Z.to_Matrix())]
    # Compute the quartic from the same solve
    assert (T*s.Matrix(w+[1])).applyfunc(s.cancel)==s.zeros(10,1)
    wr=[f(a.subs(M,1/r)) for a in w]
    rw=[s.cancel(a).subs(r,0) for a in wr]
    print('r=0',list(map(float,rw)),flush=True)
    flat=[Q(v) for v in json.loads(Path('flat_solution.json').read_text())['weights']]
    print('ratio to paper',[s.cancel(a/b) for a,b in zip(rw,flat)],flush=True)
    def near(expr):
        roots=[]
        for piece in expr.as_numer_denom():
            if not piece.has(r):continue
            for (l,u),mult in s.intervals(piece,eps=Q(1,10**12)):
                roots.append(float((l+u)/2))
        return max([v for v in roots if v<=0]+[float('-inf')]),min([v for v in roots if v>=0]+[float('inf')])
    for a in wr:print('neighboring roots',near(a))
    print('det roots after removing units',near(f(D.subs(M,1/r)*r**27)))
    rows=[]
    for rr in (0,Q(1,1000),Q(-1,1000),Q(1,100),Q(-1,100),Q(1,10),Q(-1,10)):
        vals=[float(v.subs(r,rr)) for v in wr]
        print('r',rr,'min',min(vals))
    coefficients=-(A[:20,:]*s.Matrix(w+[1])).applyfunc(s.cancel)
    assert (A*s.Matrix(w+[1])+coefficients.col_join(s.zeros(10,1))).applyfunc(s.cancel)==s.zeros(30,1)
    names=data['general']['base'][:20]
    result=dict(determinant=str(D),weights=[str(v) for v in wr],contacts={k:str(f(v)) for k,v in zip(names,coefficients)})
    Path('family.json').write_text(json.dumps(result,indent=1))
    print('Exact contact and exchange residuals vanish. Family saved.')
if __name__=='__main__':
    einstein()
    table()
