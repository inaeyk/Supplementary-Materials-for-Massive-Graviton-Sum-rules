"""Angle-exact extraction of polynomial and crossed singular terms."""
from amplitude import *
def reduce_cross(F):
    # Write Laurent polynomials over (z-2+1/z)^12 as a Laurent polynomial
    # plus sum_{k=1}^12 (u_k+v_k z)/(z-2+1/z)^k.
    F=F.copy()
    A={}
    for k in range(12,0,-1):
        nxt={}
        for j in range(60,1,-1):
            v=F.get(j)
            if v:
                nxt[j-1]=v
                F[j-1]=F.get(j-1,0)+2*v
                F[j-2]=F.get(j-2,0)-v
                del F[j]
        for j in range(-60,0):
            v=F.get(j)
            if v:
                nxt[j+1]=v
                F[j+1]=F.get(j+1,0)+2*v
                F[j+2]=F.get(j+2,0)-v
                del F[j]
        for j,v in F.items():
            if v:
                assert j in (0,1)
                A[k,j]=v
        F=nxt
    for j,v in F.items():A[0,j]=v
    return A
def norm(Y):
    # Each leg normalization includes the common UNIT
    return {k:v for k,v in Y.items() if v}
def dec(P,divide,fn,legs):
    out=defaultdict(dict)
    for k,v in P.items():
        n,m,x,z,q=decode(k)
        assert q==0 and n>=3 and m>=0 and x>=0
        out[n,m,x][z]=v
    for (n,m,x),q in out.items():
        if divide:
            orig=q
            b=reduce_cross(q)
            # exact reconstruction
            rec={}
            for (k,z),a in b.items():
                for j in range(k-12,13-k):
                    r=12-k
                    v=math.comb(2*r,j+r)*(-1 if (r+j)%2 else 1)
                    rec[z+j]=rec.get(z+j,0)+v*a
            assert clean(rec)==orig
        else:b={(0,z):a for z,a in q.items()}
        for (pole,z),v in b.items():yield n,m,x,pole,z,v
def reverse(F,c):
    if c:return F
    G=feed({k+n-2*z*Z:(-1)**n*v for k,v in F.items() for n,m,x,z,q in [decode(k)]})
    assert all(v%2048==0 for v in G.values())
    return {k:v//2048 for k,v in G.items()}
def assemble():
    tab=defaultdict(lambda:defaultdict(int))
    for fn in sorted(OUT.glob('r[02][01][01]*')):
        if fn.name.endswith("con2"):continue
        c,a,b=map(int,fn.name[1:4])
        match=fn.name[4:]
        with open(fn,'rb') as f:raw=pickle.load(f)
        for u,v in channels():
          with open(OUT/f'r{c}{u}{v}{match}','rb') as f:other=pickle.load(f)
          for name in sorted({name for (name,uv) in raw if uv==(u,v)}|{name for (name,uv) in other if uv==(a,b)}):
            F=raw.get((name,(u,v)),{})
            otherend=reverse(other.get((name,(a,b)),{}),c)
            if name=='reverseDC':
                with open(OUT/f'r{c}{u}{v}C','rb') as f:assert reverse(pickle.load(f)['XCD',(a,b)],c)==F
                continue
            if (name in specification() and name[0]==name[1]) or (name.startswith('X') and name[1]==name[2]) or name in ['SS','RR','V','g1','g2','g3','m1','m2','m3']:
                assert F==otherend,(c,a,b,u,v,name)
            F=lin(F,otherend,div=2)
            for n,m,x,pole,z,val in dec(F,c and name not in specification(),fn,(a,b,u,v)):
                if c==0:tab[name][(a,b,u,v),n,pole,z,m,x]+=val
                else:
                    tab[name][(a,u,b,v),n,pole,z,m,x]+=val
                    tab[name][(a,u,v,b),n,-pole,z,m,x]+=val*(-1 if z%2 else 1)
    norm0=math.gcd(*[math.gcd(*Y.values()) for Y in tab.values()])
    assert UNIT**4*2048==32768*norm0
    print('common',norm0,'factor',UNIT**4*2048//norm0)
    data={i:{k:v//norm0 for k,v in Y.items() if v} for i,Y in tab.items()}
    for i,F in data.items():
        if F:print(i,len(F),'order',max(k[1] for k in F),'pole',max(abs(k[2]) for k in F),'max M, X',max(k[-2] for k in F),max(k[-1] for k in F))
        else:print(i,'zero')
    print('all diagonal, one mixed reciprocity and exact angular reconstruction checks passed')
    with open(OUT/'matrix','wb') as f:pickle.dump(data,f,5)
if __name__=='__main__':assemble()
