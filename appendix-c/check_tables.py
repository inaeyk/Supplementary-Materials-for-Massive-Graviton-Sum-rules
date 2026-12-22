"""Substitute the physical examples into the archived CSVs using only standard Python.
Does not import the diagram generator, the reduction, or a symbolic algebra package.
"""
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
import ast, csv, gzip, json, operator, sys

folder = Path(sys.argv[1] if len(sys.argv)>1 else 'clean')
def number(expr, r):
    def visit(t):
        if isinstance(t,ast.Constant) and isinstance(t.value,int): return Q(t.value)
        if isinstance(t,ast.Name) and t.id=='r': return r
        if isinstance(t,ast.UnaryOp) and isinstance(t.op,ast.USub): return -visit(t.operand)
        if isinstance(t,ast.BinOp):
            a,b=visit(t.left),visit(t.right)
            if isinstance(t.op,ast.Pow) and b.denominator==1 and abs(b)<100: return a**int(b)
            return {ast.Mult:operator.mul, ast.Div:operator.truediv, ast.Add:operator.add,
                    ast.Sub:operator.sub}[type(t.op)](a,b)
        raise ValueError(expr)
    return visit(ast.parse(str(expr),mode='eval').body)

def read(name):
    table=defaultdict(lambda:defaultdict(int))
    with gzip.open(folder/(name+'.csv.gz'),'rt') as f:
        for h,n,p,j,c,m,x,value in list(csv.reader(f))[1:]:
            if '.' in c:
                c,x=c.split('.')
            table[(c,int(x),int(m))][h,n,p,j]+=int(value)
    return table

def check(table,r,einstein=False):
    D=json.loads((folder/('ds-example.json' if einstein else 'scalar-free.json')).read_text())
    # lambda is expressed in m_* units. Curved raw tables use K=1, flat raw tables m_*^2=4.
    M=1/r if r else Q(4)
    def val(x): return number(x,r)
    lam={k:val(w) for k,w in D['quartics'].items()}
    if einstein:
        tensor=[(val(t),val(w),[14*r,1,2,1,2]) for t,w in zip(D['x'][1:],D['weights'][1:])]
        vec=[]
    else:
        w=list(map(val,D['weights']))
        if min(w)<=0: raise ArithmeticError('nonpositive square')
        tensor=[(val(t),a,list(map(val,e))) for (t,e),a in zip(D['massive'],w)]
        vec=list(zip(D['vectors'],w[7:]))
    def weight(k,l):
        if k in lam:
            d=int(k[2])+k[:2].count('L')+int(k[1] in 'ABCD')
            return lam[k]*M**(1-d)
        if k=='g1': return Q(1)
        if k=='g2': return Q(-1,3) if r else Q(-1)
        if k=='g3': return Q(-2,3)
        if k=='V': return sum(a*(M*v)**l/v for v,a in vec)
        if k.startswith('X'):
            i,j=['TABCD'.index(q) for q in k[1:]]
            return M**k.count('T')*(1 if i==j else 2)*sum(
              a*e[i]*e[j]*(M*t)**l/(2*M**2*t*(t-r)) for t,a,e in tensor)
        if k in ('m1','m2','m3','SS','SR','RR'): return Q(0)
        raise KeyError(k)
    rows=defaultdict(int)
    for (c,l,m),terms in table.items():
        a=weight(c,l)*M**m
        for row,entry in terms.items(): rows[row]+=a*entry
    bad=[row for row,v in rows.items() if v]
    print('r =',r,'Einstein' if einstein else 'general','rows',len(rows),'failed',len(bad))
    if bad or len(rows)!=(1320 if r else 704): raise ArithmeticError(bad[:2])

if __name__=='__main__':
    check(read('flat'), Q(0))
    A=read('matrix')
    for r in (Q(-13,1000),Q(-1,100),Q(1,200),Q(1,125)): check(A,r)
    check(A,Q(15,16),True)
