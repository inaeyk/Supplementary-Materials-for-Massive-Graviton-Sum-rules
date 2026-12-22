"""Check the extra couplings in the two positive combinations of Appendix D."""
from pathlib import Path
import sympy as s, json
r,x,v,y,u,z=s.symbols('r x v y u z')
def check(vec):
    for i,t in enumerate(vec):
        diff=s.cancel(t)
        assert diff==0,(i,str(diff)[:140])
def check_pair(m,g):
    assert s.cancel(m[0])==0 and s.cancel(m[1]+4*m[2]-g)==0
def read(n):
    basis,raw=json.loads(Path('projection'+str(n)+'.json').read_text())
    return basis,{key:s.Matrix([s.sympify(coef.get(k,'0')) for k in basis]) for key,coef in raw.items()}
B,E=read(False)
O,H=read(True)
q=json.loads(Path('dimensionless.json').read_text())
assert q['basis']==B
Q={k:s.Matrix([s.sympify(a) for a in row]) for k,row in q['columns'].items()}
def add(T,slug,m):
    return sum((a*m**int(k.split('.')[1]) for k,a in T.items() if k.startswith(slug+'.')),s.zeros(len(next(iter(T.values()))),1))
def tensor(m,e):
    t=s.zeros(30,1)
    for j,left in enumerate('TABCD'):
        for k in range(j,5):
            if not e[j] or not e[k]: continue
            t+=(1 if j==k else 2)*e[j]*e[k]*add(Q,'X'+left+'TABCD'[k],m)
    return t/(2*m*(m-r))
def three():
    # Ten mixed rows are independent even omitting the nonuniversal massless-graviton column.
    major=O[13:].copy()
    major[major.index("GE.0")]="WU.0"
    det=s.Matrix.hstack(*(H[k][13:,:] for k in major)).det()
    assert det==-4
    print("Mixed exchange minor excluding GE",det)
    for k in B:check(E[k]-Q[k])
    T=tensor(x,[14*r,1,2,1,2])
    G=Q["g1"]-Q["g2"]/3-2*Q["g3"]/3
    S=add(Q,'SS',y)
    for col in [T,G,S]:check_pair(col[20:,:],0)
    assert add(Q,'RR',y)[20]==1 and add(Q,'SR',y)[20]==0
    assert add(Q,'V',v)[20]==4
    L=(u*u*add(E,'XYY',x)+2*u*z*add(E,'XYZ',x)+z*z*add(E,'XZZ',x))/(2*x*(x-r))
    assert s.cancel(L[20]-z**2/(2*x))==0
    check_pair(L[20:,:].subs(z,0),u**2*(5*x-4*r)/(2*(x-r)))
    check_pair(E["GN.0"][20:,:],2)
    check_pair(add(E,"PP",y)[20:,:],1)
    print("Einstein positivity identities f1, f2+4f3 exact")
    old=add(Q,'V',v)/v
    diff=add(E,'WW',v)-v*old
    contact={'SS1':1,'TT1':-2,'TA0':-4,'TC0':-1}
    check(diff-s.Matrix([contact.get(k,0) for k in B]))
    assert set(k for k in H if k.startswith("WU."))=={'WU.0','WU.1'}
    print("Even curl-square difference is exactly",contact,"in all 30 coordinates. Mixed vector column is affine.")

if __name__=='__main__':three()
