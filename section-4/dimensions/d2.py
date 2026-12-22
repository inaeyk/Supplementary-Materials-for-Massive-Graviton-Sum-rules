"""Grade-six and grade-two exact minors.
Uses real frames to separate the form, scalar and graviton contributions.
Run python -B d2.py with SymPy. No data files.
"""
from itertools import permutations, product
from fractions import Fraction
from functools import reduce
from math import gcd, lcm
import sympy as sp

PERM = tuple(permutations(range(4)))
CHANNELS = ((0,1,2,3),(0,2,1,3),(0,3,1,2))

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))-2*a[0]*b[0]

def mix(*pairs):
    return tuple(sum(w*a[k] for w,a in pairs) for k in range(len(pairs[0][1])))

def frame(x,y,normal=None):
    r = x*x + y*y
    a,b = x*x - y*y, 2*x*y
    p = [(r,r,0,0,0),(r,-r,0,0,0),(-r,-a,-b,0,0),(-r,a,b,0,0)]
    assert all(dot(k,k)==0 for k in p) and not any(map(sum,zip(*p)))
    pol = []
    for k in p:
        u = [(0,-k[2],k[1],0,0),(0,0,0,r,0),(0,0,0,0,r)]
        if normal:
            assert dot(normal,k)
            u = [mix((dot(normal,k),e),(-dot(normal,e),k)) for e in u]
        assert all(dot(k,e)==0 for e in u)
        assert all(dot(e,f)==(i==j)*dot(u[0],u[0]) for i,e in enumerate(u) for j,f in enumerate(u))
        # Leading tensors as signed sums of outer squares.
        def cross(e,f):
            return [(1,mix((1,e),(1,f))),(-1,mix((1,e),(-1,f)))]
        bdict = {"L":[(1,k)]}
        for i,s in enumerate('abc'):
            bdict['V'+s] = cross(k,u[i])
            for j,t in enumerate('abc'):
                if j>i:
                    bdict[s+t] = cross(u[i],u[j])
            if i<2:
                bdict[s+s] = [(1,u[i]),(-1,u[2])]
        pol.append(bdict)
    return p,pol

def pair(pi,pj,zi,zj):
    # The auxiliary squares need not be traceless before linear combination.
    Q,H = mix((1,pi),(1,pj)),mix((-1,pi),(1,pj))
    A,b,c = dot(zi,zj),dot(zi,pj),dot(zj,pi)
    W = mix((b,zj),(-c,zi))
    U2 = mix((-A,H),(2,W))
    assert dot(Q,U2)==dot(Q,W)==dot(Q,H)==0
    return Q,A*b*c,A,H,W,U2

def symbols(p,z):
    zz = [[dot(a,b) for b in z] for a in z]
    zp = [[dot(a,b) for b in p] for a in z]
    pp = [[dot(a,b) for b in p] for a in p]
    C = [0]*8
    for i,j,k,l in PERM:
        u = zz[j][k]*zz[j][l]*zz[k][l]
        v = zz[i][l]*zz[j][k]*zz[k][l]
        w = zz[i][l]*zz[j][k]**2
        h = zz[i][k]*zz[i][l]*zz[j][k]*zz[j][l]
        C[0] += u*zp[i][j]*zp[i][k]
        C[1] += v*zp[i][k]*zp[j][i]
        C[2] += v*zp[i][j]*zp[j][k]
        C[3] += w*zp[i][k]*zp[l][j]
        C[4] += w*zp[i][j]*zp[l][i]
        C[5] += w*zz[i][l]*pp[i][k]
        C[6] += zz[i][k]*zz[j][k]*zz[j][l]*zp[i][k]*zp[l][j]
        C[7] += h*pp[i][k]
    S = D = 0
    G = [0]*6
    for i,j,k,l in CHANNELS:
        q,s,a,h,v,u = pair(p[i],p[j],z[i],z[j])
        q2,t,b,k0,w,x = pair(p[k],p[l],z[k],z[l])
        assert not any(map(sum,zip(q,q2)))
        m = dot(q,q)
        assert m
        S += Fraction(s*t,m)
        D += Fraction(a*b*(dot(h,k0)*dot(v,w)-dot(h,w)*dot(v,k0)),m)
        R = dot(h,k0)*a*b
        V = dot(h,w)*a
        T = dot(k0,v)*b
        W = dot(v,w)
        P = [Fraction(R*R,16),Fraction(-R*(V+T),4),Fraction(V*V+T*T,4),Fraction(R*W+T*V,2),-W*(V+T),W*W]
        assert sum(P)==Fraction(dot(u,x)**2,16)
        for t0,v0 in enumerate(P): G[t0]+=Fraction(v0,m)
    return C+[S,D]+G

def row(F,labels):
    p,pol = F
    out = [0]*16
    for terms in product(*(pi[li] for pi,li in zip(pol,labels))):
        signs,z = zip(*terms)
        sign = signs[0]*signs[1]*signs[2]*signs[3]
        for i,val in enumerate(symbols(p,z)):
            out[i] += sign*val
    den = lcm(*(x.denominator for x in out))
    vals = [int(x*den) for x in out]
    g = reduce(gcd, vals) or 1
    return [x//g for x in vals]


# Each configuration is a physical row of total boost two.
ROWS = ['bb L aa bb', 'ab ab aa L', 'aa bc Vb Vc', 'Vc aa aa Vc', 'L aa ac ac',
        'bb bb L aa', 'Va Va ab ab', 'ab Vb ab Vb', 'aa Va Va aa', 'aa ab L ab',
        'Vc Vc aa bb', 'ab L ac bc', 'bb Vc Vc aa', 'aa aa L aa', 'bb Vc bb Vc']
SCREENS=[('flat',None),('dS',(7,1,2,1,0)),('AdS',(1,3,2,1,0))]
def detect():
    # Grade six. These are subamplitudes on a multilinear combination of TT waves.
    cset=[sp.Rational(a,5) for a in [-4,-3,0,3,4]]
    a=sp.Matrix([[(1-c)**4*c**i for i in range(4)]+[(1-c**2)**3] for c in cset])
    assert a.det()!=0
    print('D=6 determinant',a.det(),'last projector',a.inv()[-1,:])
    # First 15 columns omit c^2. The null vector includes all products.
    z=sp.Matrix([0,16,-16,8,0,1,-8,8,0,0,32,32,32,32,32,32])
    for label,n in SCREENS:
        if n:assert (dot(n,n)<0)==(label=='dS')
        f=frame(2,1,n)
        assert all(sum(2*(t=='L')+t.startswith('V') for t in w.split())==2 for w in ROWS)
        m=sp.Matrix([row(f,w.split()) for w in ROWS])
        b=m[:,:15]
        assert b.det()!=0 and m*z==sp.zeros(15,1)
        proj=b.inv()*m
        if __name__=='__main__':
            import json
            with open('matrix-2-'+label+'.json','w') as out:
                json.dump(dict(rows=ROWS,matrix=m.tolist(),reduced=proj.tolist(),null=list(z)),out,default=str)
        assert proj[:,:15]==sp.eye(15) and proj[8:10,:]==sp.eye(16)[8:10,:]
        assert proj[10:,15]==-sp.ones(5,1)
        print('D=2',label,'determinant',b.det(),'rank 15, null',list(z))
        if label=='flat':
            for j,w in enumerate(ROWS):print(w,list(m[j,:]))
            print('Form projector',b.inv()[9,:])
        # Negative test: drop a row participating in the form witness.
        j=next(i for i,v in enumerate(b.inv()[9,:]) if v)
        t=m.copy(); t.row_del(j)
        assert t.rank()==14
        t.col_del(9)
        assert t.rank()==14
        print('Deleting row',j,'destroys form isolation')
if __name__=='__main__': detect()
