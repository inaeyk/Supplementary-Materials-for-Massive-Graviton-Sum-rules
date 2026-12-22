"""Independent SO(3) character check and exact contact reduction, 3D."""
from collections import defaultdict
from math import comb
def character():
    # t records derivative degree and q records the rotation weight.
    def product(*xs):
        a={(0,0):1}
        for b in xs:
            y=defaultdict(int)
            for (n,i),u in a.items():
                for (m,j),v in b.items():
                    if n+m<=6:y[n+m,i+j]+=u*v
            a=y
        return a
    # One TT leg. Remove trace, then divergence and the wave equation.
    # The numerator of each leg before taking the fourth symmetric power.
    spin={(0,i):1 for i in range(-2,3)}|{(1,i):-1 for i in range(-1,2)}
    deriv_inv=[{(n,n*i):1 for n in range(7)} for i in (-1,0,1)]
    leg=product(spin,{(0,0):1,(2,0):-1},*deriv_inv)
    remove=[{(0,0):1,(1,i):-1} for i in (-1,0,1)]
    def sub(k):return {(i*k,j*k):v for (i,j),v in leg.items() if i*k<=6}
    singlets=[0]*7
    for wt,cycles in [(1,[1]*4),(6,[2,1,1]),(3,[2,2]),(8,[3,1]),(6,[4])]:
        p=product(*remove,*(sub(k) for k in cycles))
        for n in range(7):singlets[n]+=wt*(p[n,0]-p[n,1])
    assert singlets==[24*v for v in [1,2,5,4,7,7,7]],singlets
    print("3D quartic upper counts by degree:",[x//24 for x in singlets])
def reduction():
    from piv import cut,data,split,oddcontacts,getp,gr
    import sympy as s
    flat=split(cut(data(True)),True)
    c={k:{i:int(x[(0,)]) for i,x in vals.items()} for k,vals in flat.items() if k.startswith('C')}
    b,p=getp(flat,oddcontacts)
    assert b==oddcontacts
    S=s.Matrix([[c[key].get(i,0) for key in b] for i in p])
    assert S.det()!=0
    inv=S.inv()
    for key,v in c.items():
        weights=inv*s.Matrix([v.get(i,0) for i in p])
        chk=defaultdict(int)
        for w,k in zip(weights,b):
            if not w:continue
            assert gr(k)<=gr(key)
            for i,y in c[k].items():chk[i]+=w*y
        assert {i:y for i,y in chk.items() if y}==v
    print("Reduced all",len(c),"nonzero odd flat candidate contacts exactly onto",len(b))
if __name__=="__main__":
    character()
    reduction()
