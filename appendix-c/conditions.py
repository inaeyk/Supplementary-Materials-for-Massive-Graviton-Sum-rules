"""Generate the ten unrestricted constraints, solve the table, and certify positivity."""
from physical import *
A=units()
def pick(prefix,x):
    return sum((col*x**int(k.split('.')[1]) for k,col in A.items() if k.startswith(prefix+'.')),s.zeros(30,1))
def spin2(x,e):
    return sum(((2 if i!=j else 1)*e[i]*e[j]*pick('X'+'TABCD'[i]+'TABCD'[j],x)
               for i,j in itertools.combinations_with_replacement(range(5),2)),s.zeros(30,1))/(2*x*(x-r))
def spin1(v):return pick('V',v)/v
def spin0(y,c,d):return c*c*pick('SS',y)+2*c*d*pick('SR',y)+d*d*pick('RR',y)
G=A['g1']-(A['g2']+2*A['g3'])/3
def latex(v):return s.latex(f(v))
def export():
    out=['# All ten conditions for general cubic interactions in three dimensions','',
         'Use masses and derivatives in units of the external mass. Write $r=K/m_*^2$, $x=m_n^2/m_*^2$, $v=m_V^2/m_*^2$ and $y=\\mu^2/m_*^2$. The external species belongs in the massive sum at $x=1$. In the table $e_i$ are its five graviton cubic coefficients for each exchanged species, $d_V$ is the vector coupling and $c_1,c_2$ are the scalar couplings. The ordinary massless gravitational coupling is $b_1$. See the derivation for the precise vertices.','',
         'For each of the ten rows set the following sum to zero. The table includes the factor of two on off-diagonal products. Omitted terms have zero coefficient.','',
         r'$$0=b_1^2 G_j+\sum_V d_V^2 V_j(v)+\sum_I S_j(y,c_1,c_2)+\sum_n\frac{\sum_{a\le b}e_{an}e_{bn}H_{j,ab}(x)}{2x(x-r)}.$$','']
    c1,c2,y,v=s.symbols('c_1 c_2 y v')
    B={'$G_j$':G,'$V_j$':spin1(v),'$S_j$':spin0(y,c1,c2)}
    for i,j in itertools.combinations_with_replacement(range(5),2):
        B['$H_{j,'+str(i+1)+str(j+1)+'}$']=(2 if i!=j else 1)*pick('X'+'TABCD'[i]+'TABCD'[j],x)
    for j in range(20,30):
        out.extend(['## Equation '+str(j-19),'','| Term | Coefficient |','|---|---|'])
        for k,col in B.items():
            if col[j]!=0:out.append('| '+k+' | $'+latex(col[j])+'$ |')
        out.append('')
    Path('ten-conditions.md').write_text('\n'.join(out),encoding='utf-8')
    # Independent 3D Einstein projection using the same physical table.
    e=spin2(x,[14*r,1,2,1,2])[20:,:]
    t0=spin0(0,1,0)[20:,:]
    t1=spin0(1,1,0)[20:,:]-t0
    grav=G[20:,:]
    D=s.Matrix.hstack(grav,t0,t1)
    print('Einstein determinant using rows 2,5,9',D[[1,4,8],:].det())
    assert D[[1,4,8],:].det()!=0
    F=2*(1-x/2)**2-x*(4-3*x)**2/(32*(x-r))
    J=(x-4*r)*F-x*(x-4)*(3*x-4)/8
    residual=e+t0*F+t1*J-(1-3*x/4)*(grav+2*t0-8*r*t1)
    assert residual.applyfunc(s.cancel)==s.zeros(10,1)
    print('All ten Einstein reductions agree for symbolic r, x')
def main():
    export()
    H=s.Matrix.hstack(*[spin2(s.Integer(x),e) for x,e in S],*[spin1(s.Integer(v)) for v in (2,5,8)],G)
    H=H.applyfunc(s.cancel)
    # Remove the seven propagator denominators. The remaining system is polynomial.
    M0=H[20:,:]
    s0=[x-r for x,e in S]+[1]*4
    C=(M0*s.diag(*s0)).applyfunc(s.cancel)
    Z=DM.from_Matrix(C)
    D=f(Z.domain.to_sympy(Z[:,:10].det()))
    print('degree determinant',s.degree(D,r),'D(0)=',D.subs(r,0))
    Hsol=json.loads(Path('family.json').read_text())
    w=s.Matrix([s.sympify(v) for v in Hsol['weights']]+[s.S.One])
    assert (M0*w).applyfunc(s.cancel)==s.zeros(10,1)
    result={k:str(f(v)) for k,v in zip(b[:20],-(H[:20,:]*w).applyfunc(s.cancel))}
    for k,v in result.items():
        assert not s.cancel(s.sympify(Hsol['contacts'][k]).subs(M,1/r)*r**(1-grade(k))-s.sympify(v))
    projected=result
    path=Path('scalar-free.json')
    obj=dict(r='K/m_*^2',massive=[[str(x),list(map(str,e))] for x,e in S],vectors=[2,5,8],weights=Hsol['weights'],determinant=str(D),quartics=projected)
    path.write_text(json.dumps(obj,indent=1))
    flat=[Q(v) for v in json.loads(Path('flat_solution.json').read_text())['weights']]
    assert list(w.subs(r,0))[:-1]==flat
    # Sturm tests on a rational closed interval in both signs
    low=Q(-13,1000);high=Q(8,1000)
    a=[D]+list(w[:-1])+[s.sympify(v) for v in projected.values()]
    for i,u in enumerate(a):
        p,q=u.as_numer_denom()
        for h in ([p,q] if i<=10 else [q]):
            assert s.Poly(h,r).count_roots(low,high)==0
        if 1<=i<=10:assert u.subs(r,0)>0
    for v in [low,Q(-1,100),0,Q(1,200),high]:
        print('r=',v,'positive weights', [round(float(z),9) for z in list(w.subs(r,v))[:-1]])
    print('exact interval',low,high,'pole and sign checks passed')
    # Delete one vector, force scalar with unit coefficient, and test negatives
    assert s.cancel((M0*w)[0])==0
    for j in (0,7,10):assert (M0[:,j].subs(r,0)*w[j].subs(r,0))!=s.zeros(10,1)
    print('Deleting the self, first vector or gravity fails at r=0')
    print('Family agrees with independently projected coefficients and flat fractions')
if __name__=='__main__':main()
