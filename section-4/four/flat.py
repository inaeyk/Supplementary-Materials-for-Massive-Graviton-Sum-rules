"""Independent Minkowski branch expansion from four-point diagrams.
Run python -B flat.py with assertions enabled. NumPy and SymPy.
"""
from functools import cache
import numpy as np
import sympy as sp
from itertools import product,permutations
from math import lcm,gcd
from fractions import Fraction as F
from direct import insert,order
from sympy.polys.matrices import DomainMatrix

# Integer evaluation at B. Each signed coefficient has magnitude below B/2.
BITS=144
B=1<<BITS
G=np.diag(np.array([-1,1,1,1],dtype=object))
def dot(a,b):return a@G@b
def sym(a,b):return np.outer(a,b)+np.outer(b,a)
def sq(a):return np.outer(a,a)
def unpack(v,n):
    # Return coefficients in descending powers, padded to degree n.
    coeff=[]
    for i in range(n+1):
        t=v%B
        if t>=B//2:t-=B
        coeff.append(t)
        v=(v-t)//B
    assert not v
    return tuple(reversed(coeff))

P4=list(permutations(range(4)))
# The group preserving the incoming/outgoing partition up to swap.
group=[p for p in P4 if set(p[:2]) in ({0,1},{2,3})]
def states():
    for hs in product("LPXVW",repeat=4):
        if sum(h in "XW" for h in hs)%2: continue
        if hs==min(tuple(hs[i] for i in p) for p in group):
            yield ''.join(hs)

def experiment(u,v):
    """Use Lambda=E+|p|. All vectors are multiplied by b*Lambda, b=2*(u²+v²)."""
    d=u*u+v*v; c=u*u-v*v; s=2*u*v
    assert d<96 and 2**46*d**12<B//2 and c*c+s*s==d*d
    b=2*d
    E=B*B+1; k=B*B-1
    P=[];H={}
    for i,(sig,nx,nz) in enumerate([(1,0,d),(1,0,-d),(-1,s,c),(-1,-s,-c)]):
        p=sig*np.array([d*E,nx*k,0,nz*k],dtype=object)
        P.append(p)
        l=np.array([d*k,nx*E,0,nz*E],dtype=object)
        e=np.array([0,2*B*nz,0,-2*B*nx],dtype=object)
        f=np.array([0,0,2*d*B,0],dtype=object)
        assert dot(p,p)==-(b*B)**2
        M=dict(L=2*sq(l)-sq(e)-sq(f),P=sq(e)-sq(f),X=sym(e,f),V=sym(l,e),W=sym(l,f))
        for h,T in M.items():
            assert np.trace(G@T)==0 and not any(p@G@T)
            H[i,h]=T
    assert not any(sum(P))
    PP=[[dot(x,y) for y in P] for x in P]

    @cache
    def pair(i,j,h,k):
        p,r=P[i],P[j]; X,Y=H[i,h],H[j,k]
        q=p+r;Z=r-p; z2=dot(q,q)
        U=X@G@Y@G; S=np.trace(U)
        a=X@G@r;z=Y@G@p
        F2=dot(p,z)*X+dot(r,a)*Y-sym(a,z)
        dF=X@G@z-Y@G@a
        A=-4*F2-2*sym(dF,Z)+S*(sq(q)-sq(Z)-z2*G)
        assert not any(q@G@A)
        T=np.trace(G@A)
        assert T==S*(4*(b*B)**2-2*z2)
        return U,S,A@G,T,z2

    def point(hel):
        # Full contact basis in the conserved representative.
        hs=[H[i,h] for i,h in enumerate(hel)]
        K=[x@G for x in hs]
        pairs={(i,j):pair(i,j,hel[i],hel[j]) for i in range(4) for j in range(4) if i!=j}
        U={ij:a[0] for ij,a in pairs.items()}
        S={ij:a[1] for ij,a in pairs.items()}
        pr={(i,j):P[i]@G@K[j] for i in range(4) for j in range(4) if i!=j}
        contributions=[0]*9
        for i,j,k,l in P4:
            pp=PP[i][j]; C=S[i,j]*S[k,l]; D=np.trace(U[i,j]@U[l,k])
            x=pr[i,j]; y=x@K[i]@U[l,k]
            terms=(C,D,pp*C,pp*D,(x@P[i])*np.trace(U[i,k]@K[l]),y@P[i],
                   (x@K[i]@P[j])*S[k,l],x@U[l,k]@K[i]@P[j],y@P[j])
            for count,a in enumerate(terms):
                contributions[count]+=a
        # 2 scalar moments C0,C1; massless b1²; massive spin-2 moments H0..H3.
        rows=[[F(0) for _ in range(16)] for _ in range(8)]
        for j,v in enumerate(contributions):
            n=8 if j<2 else 10
            co=unpack(v,2*n)
            for N in range(3,n+1):
                rows[N-3][j]=F(co[n-N],b**n)
        for i,j,k,l in [(0,1,2,3),(0,2,1,3),(0,3,1,2)]:
            _,S1,A,T1,q2=pairs[i,j]
            _,S2,C,T2,_=pairs[k,l]
            G2=np.trace(A@C); TT=T1*T2
            q=unpack(q2,4)
            assert q[1]==q[3]==0 and q[0]!=0
            # For N=10..3 solve q^2 F + m^2 F = numerator as a descending Laurent series.
            # n is the degree of the scaled numerator, c a constant divisor.
            for base,num,n,c,maxj in [(9,S1*S2,8,1,1),(11,2*G2-TT,12,32,0),(12,3*G2-TT,12,192,3)]:
                cv=unpack(num,2*n)
                series={}
                for N in range(n-2,2,-1):
                    for a in range(maxj+1):
                        t=F(cv[n-2-N], c*b**(n-2)) if a==0 else 0
                        t-=q[2]*series.get((N+2,a),0)+q[4]*series.get((N+4,a),0)
                        if a:t-=b*b*series.get((N+2,a-1),0)
                        t=F(t,q[0])
                        series[N,a]=t
                        rows[N-3][base+a]+=t
        for N,row in enumerate(rows,3):
            assert N<=2+order(hel) or not any(row)
            if any(row):
                d0=lcm(*(x.denominator for x in row))
                a=[int(x*d0) for x in row]
                common=gcd(*a)
                yield N,[x//common for x in a]
    return point

def check():
    angles=[(u,v) for u in range(1,9) for v in range(1,9) if gcd(u,v)==1 and u*u+v*v<96][:15]
    assert len({F(u*u-v*v,u*u+v*v) for u,v in angles})==15
    probes=list(states())
    print('physical orbits',len(probes),'angles',angles,flush=True)
    piv={}; keep=[]; labels=[];rows=[]
    for u,v in angles:
        point=experiment(u,v)
        for hel in probes:
            for N,a in point(hel):
                rows.append(a)
                if insert(a,piv):
                    keep.append(a); labels.append((u,v,hel,N))
    print('nonempty rows',len(rows),'pivot labels',labels,flush=True)
    R,P=DomainMatrix.from_list_sympy(len(keep),16,keep).rref()
    print('rank',len(P),'pivots',P,flush=True)
    R=R.to_Matrix()
    print('last three rows',R[-3:,9:].tolist(),flush=True)
    assert tuple(P)==tuple(range(12)) and len(rows)==1768
    T=sp.Matrix([[1,0,0,sp.Rational(4,96),sp.Rational(1,96),-sp.Rational(5,96),0],
                 [0,1,0,0,sp.Rational(4,24),-sp.Rational(5,24),sp.Rational(1,24)],
                 [0,0,1,sp.Rational(1,4),-sp.Rational(3,16),0,0]])
    assert R[9:,9:]==T
    W=R[:,12:]
    d=lcm(*(int(x.q) for x in W))
    Z=(W*d).tolist()
    for row in rows:
        for j in range(4):
            assert sum(a*int(v[j]) for a,v in zip(row,Z))==row[j+12]*d
    print('Exact all-angle flat exchange and contact elimination passed.')

if __name__=='__main__':check()
