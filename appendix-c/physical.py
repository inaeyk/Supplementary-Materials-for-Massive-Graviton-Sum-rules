"""Dimensionless transfer to m_* units and independent flat matrix comparison."""
from curvature import *
import pickle
from eliminate import getdet,isum,erank
def grade(k):
    if '.' not in k:
        if k.startswith('g'):return 1
        return int(k[-1])+int(k[0]=='L')+int(k[1]=='L')+int(k[1] in 'ABCD')
    n,i=k.split('.')
    return (3-n.count('T') if n[0]=='X' else 1 if n.startswith('m') else {'SS':-1,'RR':1,'V':1,'SR':0}[n])-int(i)
b=data['general']['base']
def units():
    res={}
    for k,col in L.items():
        new=[]
        for j,v in enumerate(col):
            power=grade(k)-grade(b[j])
            if not v:new.append(s.S.Zero);continue
            assert s.degree(v,M)<=power,(k,b[j],v,power)
            new.append(s.cancel(v.subs(M,1/r)*r**power))
        res[k]=s.Matrix(new)
    return res
def flatcheck(A):
    F=pickle.load(open('work/flat','rb'))
    # Direct use of 4 = m_*^2, and K=0.
    print('flat exact',len(F))
    for k in list(F):
        if k.startswith(('g2','m2')):F[k.replace('2','3',1)]=F[k]
    piv=erank(b,F)
    R=[row for row,n in piv]
    assert len(R)==30
    getdet(F,R,b)
    for k in A:
        poly=A[k]
        terms=[]
        for name,val in zip(b,poly):
            q=s.cancel(val.subs(r,0))*s.Integer(4)**(grade(k)-grade(name))
            if q:terms.append((q,F[name]))
        out=isum(*terms,(-1,F.get(k,{})))
        if out:raise ArithmeticError((k,len(out),list(out.items())[:3]))
    print('Flat test passed every monomial')
def save(A):
    Y={k:list(map(str,v)) for k,v in A.items()}
    Path('dimensionless.json').write_text(json.dumps(dict(basis=b,columns=Y),indent=1))
if __name__=='__main__':
    A=units();save(A)
    print('scaled. maximal degree',max(s.degree(v,r) for vv in A.values() for v in vv))
    flatcheck(A)
