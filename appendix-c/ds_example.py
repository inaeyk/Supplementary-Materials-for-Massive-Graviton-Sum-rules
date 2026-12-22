"""One independent numerical substitution into the raw unrestricted dS matrix.
Use the three positive massive graviton weights. Determine the contacts with no scalar or vector."""
from conditions import *
from eliminate import data as load_raw,isum
from fractions import Fraction
import math
def test():
    rr=Q(15,16);m=1/rr
    vals=[(1,220),(Q(3,2),168),(Q(5,2),40)]
    U=G
    for x,w in vals:
        U=U+w*spin2(x,[14*r,1,2,1,2])
    U=U.subs(r,rr).applyfunc(s.cancel)
    assert U[20:,:]==s.zeros(10,1)
    quart={k:-u for k,u in zip(b[:20],U)}
    print('quartic',quart)
    cols=load_raw()
    def coef(key):
        if key in quart:return quart[key]*m**(1-grade(key))
        if key=='g1':return s.S.One
        if key=='g2':return Q(-1,3)
        if key=='g3':return Q(-2,3)
        if key[0]!='X':return s.S.Zero
        a,c,p=key[1],key[2],int(key[4:])
        e=dict(zip('TABCD',[14,1,2,1,2]))
        return sum(w*e[a]*e[c]*(1 if a==c else 2)*(x*m)**p/(2*x*m*(x*m-1)) for x,w in vals)
    results={}
    rows=set()
    gravity={}
    for key,col in cols.items():
        c=coef(key)
        if c==0:continue
        for (row,mp),value in col.items():
            rows.add(row)
            results[row]=results.get(row,0)+c*m**mp*value
            if key.startswith('g'):gravity[row]=gravity.get(row,0)+c*m**mp*value
    assert not any(results.values()) and any(gravity.values())
    print('Scalar-free Einstein dS example raw rows checked',len(rows),'residuals',sum(bool(v) for v in results.values()))
    print('Removing the massless exchange fails on',sum(bool(v) for v in gravity.values()),'rows with fixed contacts')
    for x,w in [(0,1),*vals]:
        x=s.sympify(x)
        f=2*(1-x/2)**2-x*(4-3*x)**2/(32*(x-rr))
        j=(x-4*rr)*f-x*(x-4)*(3*x-4)/8
        print(x,w,w*(4-3*x),w*f,w*j)
    Path('ds-example.json').write_text(json.dumps(dict(r=str(rr),weights=[1,220,168,40],x=['0','1','3/2','5/2'],quartics={k:str(v) for k,v in quart.items()}),indent=1))
if __name__=='__main__':test()
