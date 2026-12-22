"""Check the entire curvature interval against the archived 3D amplitude matrix.
Run from appendix-c with Python and SymPy. Inputs are exact rational expressions.
"""
import sympy as s, json, check_tables as c
from collections import defaultdict
from pathlib import Path
r=s.symbols('r')
lo,hi=-s.Rational(13,1000),s.Rational(1,125)
D=json.loads(Path("clean/scalar-free.json").read_text())
def parse(x):return s.cancel(c.number(x,r))
def numden(f):return [s.Poly(q,r,domain=s.QQ) for q in s.fraction(f)]
det=parse(D["determinant"])
print("determinant",s.degree(det,r),det.subs(r,0),flush=True)
assert s.degree(det,r)==15 and det.subs(r,0)==s.Rational(1366204518704161999677717,1024)
P=numden(det)+[p for x in D['weights'] for p in numden(parse(x))]+[numden(parse(x))[1] for x in D['quartics'].values()]
assert all(not q.is_zero and q.count_roots(lo,hi)==0 for q in set(P))
assert len(D['weights'])==10 and all(parse(x).subs(r,0)>0 for x in D['weights'])
print(len(D['weights']),'positive throughout;',len(D['quartics']),'contacts regular. Roots checked',len(set(P)),flush=True)
def family(table):
    # The archived curved table uses K=1. M is the external squared mass in these units.
    M=1/r
    lam={k:parse(v) for k,v in D['quartics'].items()}
    w=list(map(parse,D['weights']))
    tensor=[(parse(t),a,list(map(parse,e))) for (t,e),a in zip(D['massive'],w)]
    vec=list(zip(D['vectors'],w[7:]))
    def weight(k,l):
        if k in lam:
            j=int(k[2])+k[:2].count('L')+int(k[1] in 'ABCD')
            return lam[k]*M**(1-j)
        if k=='g1': return s.S.One
        if k=='g2': return -s.S.One/3
        if k=='g3': return -2*s.S.One/3
        if k=='V': return sum(a*(M*v)**l/v for v,a in vec)
        if k.startswith('X'):
            i,j=['TABCD'.index(q) for q in k[1:]]
            return M**k.count('T')*(1 if i==j else 2)*sum(a*e[i]*e[j]*(M*t)**l/(2*M**2*t*(t-r)) for t,a,e in tensor)
        if k in ('m1','m2','m3','SS','SR','RR'):return s.S.Zero
        raise KeyError(k)
    cache={(k,l):numden(s.cancel(weight(k,l))) for k,l in set((k,l) for k,l,_ in table)}
    weights={(k,l,m):(cache[k,l][0],cache[k,l][1]*s.Poly(r**m,r,domain=s.QQ)) for k,l,m in table}
    # Clear one common denominator before checking each polynomial coefficient.
    den=s.Poly(1,r,domain=s.QQ)
    for _,t in weights.values():den=den.lcm(t)
    print('cleared common denominator degree',den.degree(),flush=True)
    rows=defaultdict(lambda:s.Poly(0,r,domain=s.QQ))
    for k,terms in table.items():
        n,t=weights[k]
        a=n*den.exquo(t)
        for row,entry in terms.items(): rows[row]+=a*entry
    bad=[row for row,v in rows.items() if not v.is_zero]
    print('symbolic r',len(rows),'rows failed',len(bad))
    assert not bad and len(rows)==1320
family(c.read('matrix'))
