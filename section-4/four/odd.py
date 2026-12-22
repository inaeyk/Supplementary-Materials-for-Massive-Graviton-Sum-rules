"""homogeneous odd contacts. Run python -B odd.py.
Reuse Schouten reduction method of contacts47, real-polarization determinant check here.
"""
from basis import monomials,L,expand,sign,dot
from direct import star,dot as inner,mode,kinematics,normals,order,insert
from fractions import Fraction as F
from collections import defaultdict
from itertools import combinations,permutations,product
from functools import cache
from math import prod
from sympy.polys.matrices import DomainMatrix

def primitive(E,D):
    return monomials(D-sum(i<4 for i in E),tuple(2-E.count(i) for i in range(4,8)))
@cache
def epsilon(E):
    if len(set(E))<4:return ()
    if 3 in E:return tuple((-s,e) for k in range(3) for s,e in epsilon(tuple(k if i==3 else i for i in E)))
    return ((sign(E),tuple(sorted(E))),)
def bose(keys):
    for k in range(3):
        p=list(range(4));p[k],p[k+1]=p[k+1],p[k]
        p+=[4+j for j in p]
        for e,m in keys:
            r=defaultdict(int)
            r[e,m]-=1
            dots=defaultdict(int)
            expand(((p[i],p[j]) for i,j in m),dots,1)
            for s,E in epsilon(tuple(p[i] for i in e)):
                for n,v in dots.items():r[E,n]+=s*v
            yield r
def schouten(D):
    for e in combinations(L,5):
        for j in L:
            for m in primitive(e+(j,),D):
                r=defaultdict(int)
                for h,i in enumerate(e):
                    for s,d in dot(i,j):
                        r[e[:h]+e[h+1:],tuple(sorted(m+(d,)))]+=(-1)**h*s
                yield r
@cache
def basis(D):
    keys=[(e,m) for e in combinations(L,4) for m in primitive(e,D)]
    ind={k:i for i,k in enumerate(keys)};piv={}
    for relations in [bose(keys),schouten(D)]:
        for rel in relations:
            row={ind[k]:v for k,v in rel.items() if v}
            while row:
                i=max(row);a=row.pop(i)
                if i not in piv:
                    piv[i]=[(j,F(t,a)) for j,t in row.items()]
                    break
                for j,t in piv[i]:
                    x=row.get(j,0)-a*t
                    if x:row[j]=x
                    else:row.pop(j,None)
    out=[k for i,k in enumerate(keys) if i not in piv]
    assert len(out)==[0,4,16,29][D//2]
    return out

@cache
def columns(D):
    perm=[p+tuple(4+i for i in p) for p in permutations(range(4))]
    return tuple(tuple((tuple(p[j] for j in e),tuple(tuple(sorted((p[i],p[j]))) for i,j in m)) for p in perm) for e,m in basis(D))

def row(D,frame,H,u=2,v=1):
    P,EF=kinematics(u,v,normals[frame])
    all_modes=[mode(p,e,f,h) for p,(e,f),h in zip(P,EF,H)]
    out=[0]*len(basis(D))
    for modes in product(*all_modes):
        sig=prod(s for s,z in modes); V=P+tuple(z for s,z in modes)
        d={(i,j):inner(V[i],V[j]) for i,j in combinations(range(8),2)}
        @cache
        def eps(i,j,k,l):
            return inner(star(V[i],V[j],V[k]),V[l])
        for i,col in enumerate(columns(D)):
            out[i]+=sig*sum(eps(*e)*prod(d[t] for t in m) for e,m in col)
    return out
def check():
    print('odd D=0',len(basis(0)))
    for D,w in [(6,(2,4,3,5,1,6,0)),(4,(4,2,5,1,3)),(2,(4,))]:
        piv={};sel=[]
        probes=[''.join(h) for k in w for h in product('PXVWL',repeat=4)
             if order(h)==k and sum(i in 'XW' for i in h)%2]
        for u,v in [(2,1),(3,2),(3,1)]:
            for h in probes:
                if insert(row(D,'flat',h,u,v),piv):sel.append((h,u,v))
                if len(sel)==len(basis(D)):break
            if len(sel)==len(basis(D)):break
        assert len(sel)==len(basis(D))
        print('D',D,'growth',sorted({D+order(h) for h,u,v in sel}),'rows',sel,flush=True)
        for frame in normals:
            a=[row(D,frame,*key) for key in sel]
            det=DomainMatrix.from_list_sympy(len(a),len(a),a).det()
            assert det
            print(frame,'rank',len(a),'minor mod 1000000007',int(det)%1000000007,flush=True)

if __name__=='__main__':check()
