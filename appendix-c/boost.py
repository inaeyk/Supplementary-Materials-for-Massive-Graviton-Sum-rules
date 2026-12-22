"""Additional exact finite-field challenges away from COM.
Re-evaluate the individual pair waves and responses *before* forming a diagram.
The q paths here differ from those used for extracting the equations."""
from amplitude import *
import numpy as np
import multiprocessing as mp
import json
PR=65537
def rec(a):return pow(int(a),-1,PR)
def mod(a):return int(a.p)*rec(a.q)%PR
def expn(a,j):
    z=1
    for h in range(j):z=z*(a-h)*rec(h+1)%PR
    return z
def setupk(tag):
    m,tau,k=[(200,2,2),(-100,3,3)][tag]
    # e^boost rapidity = tau; tan(theta/2) = 1/k
    gamma=(tau+rec(tau))*rec(2)%PR;v=(tau-rec(tau))*rec(2)%PR
    c=(k*k-1)*rec(k*k+1)%PR
    d=2*k*rec(k*k+1)%PR
    w=[tau,rec(tau),(-gamma-v*c)%PR,(-gamma+v*c)%PR]
    z=[1,-1,(gamma*c+v+256*d)*rec(-w[2])%PR,(-gamma*c+v-256*d)*rec(-w[3])%PR]
    u=[-1,-1,0,0]
    assert sum(w)%PR==0 and sum(u)==-2
    for q in (w,u):
        assert all(sum(a*pow(int(b),t,PR) for a,b in zip(q,z))%PR==0 for t in (1,-1))
    return m,w,z,u
def rotate_wave(tag,i,j,si,n,q,z,pole):
    m,W,Z0,U=setupk(tag)
    D=Z0[j]*rec(Z0[i])%PR
    f=pow(int(D),z,PR)*pow(int(D+rec(D)-2),-pole,PR)*pow(int(Z0[i]),si,PR)%PR
    f=f*pow(int(W[i]),n-q,PR)*pow(int(-W[j]),q,PR)%PR
    return f
rotate_wave=lru_cache(None)(rotate_wave)
setupk=lru_cache(None)(setupk)
@lru_cache(None)
def tay(tag,i,j,n,q):
    m,W,Z0,U=setupk(tag)
    a,b=U[i]*rec(W[i])%PR,U[j]*rec(W[j])%PR
    return [sum(expn(n-q,k)*pow(a,k,PR)*expn(q,l-k)*pow(b,l-k,PR) for k in range(l+1))%PR for l in range(12)]
PART=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]
def vec(F,tag,i,j,depth=0,body=None):
    m=setupk(tag)[0]
    R=defaultdict(int)
    for h,T in F.items():
        spin=sum((0,1,-1)[a] for a in h)
        for key,v in T.items():
            n,d,x,z,q=decode(key)
            R[h,n,q,x]+=v%PR*pow(m,d,PR)*rotate_wave(tag,i,j,spin,n,q,z,depth)
    return R
def split(R,i,j,tag,threshold):
    G=defaultdict(lambda:defaultdict(int))
    for (h,n,q,x),v in R.items():
        if n<threshold:continue
        for l,b in enumerate(tay(tag,i,j,n,q)[:min(12,n-threshold+1)]):
            if b:G[h][n-l,x,l]+=b*(v%PR)
    return {h:{k:v%PR for k,v in row.items() if v%PR} for h,row in G.items()}
def contract(A,B):
    R=defaultdict(int)
    for h,T in A.items():
        G=math.prod(g[a] for a in h)*rec(2)**len(h)%PR
        for (n,x,j),v in T.items():
            for (k,y,l),u in B.get(tuple(flip[a] for a in h),{}).items():
                if n+k>=3:R[n+k,x+y,j+l]+=G*v*u
    return R
def project(R):
    out=defaultdict(int)
    for (n,x,j),v in R.items():out[n,x]+=v*factorial(n+j-1)*rec(factorial(n-1)*2**j)
    return {k:v%PR for k,v in out.items() if v%PR}
def pieces_to_test(D,p):
    for name in specification():
        a,b,j=name
        yield name,[(0,operator(D[a],p,int(j)))],b
    for i,a in enumerate('TABCD'):
        R=list(pieces(tensor_source(D[a],p),p,2,True,2,-3))
        for b in 'TABCD'[i:]:yield 'X'+a+b,R,b
    E=D['E'];t=scalar(tr(E))
    for massive in (True,False):
        pre='m' if massive else 'g'
        yield pre+'1',list(pieces(E,p,2,massive,2,-3)),'E'
        yield pre+'2',list(pieces(t,p,2,massive,2,-3)),'j'
        yield pre+'3',list(pieces(t,p,-4,massive,2,-3)),'j'
    V=plus((1,D['U'],X),(-1,der(D['L'],p)))
    yield 'V',[(k,plus((4,F))) for k,F in pieces(V,p,2,True,2,-2)],'U'
    for name in ['SS','SR','RR']:yield name,list(pieces(D[name[0]],p,0,True,2,-3)),name[1]
def chunk(ab):
    a,b=ab;p,D=get(2,a,b)
    R=defaultdict(int)
    right={}
    for u,v in channels():
        _,F=get(2,u,v)
        F['j']=scalar(tr(F['E']))
        for tag in (0,1):
            for i,j,k,l in PART+[t[2:]+t[:2] for t in PART]:
                for name in F:
                    right[tag,u,v,k,l,name]=split(vec(F[name],tag,k,l),k,l,tag,-7 if name in 'ST' else -5)
    previous=None
    for name,terms,s in pieces_to_test(D,p):
        if previous is not terms:cache={}
        previous=terms
        for tag in (0,1):
            for i,j,k,l in PART+[t[2:]+t[:2] for t in PART]:
                if (tag,i,j) not in cache:
                    L0=defaultdict(int)
                    for count,G in terms:
                        for t,tv in vec(G,tag,i,j,count).items():L0[t]+=tv
                    cache[tag,i,j]=split(L0,i,j,tag,-3)
                A=cache[tag,i,j]
                for u,v in channels():
                    B=right[tag,u,v,k,l,s]
                    flags=[None]*4
                    flags[i],flags[j],flags[k],flags[l]=a,b,u,v
                    for (n,x),val in project(contract(A,B)).items():
                        key=name if name[0]=='g' or name in specification() else name+'.'+str(x)
                        R[tag,tuple(flags),n,key]+=val
        print(ab,name,flush=True)
    return dict(R)
def compare(out):
    import sympy as sp
    r=sp.Symbol('r')
    packed=json.loads(Path('dimensionless.json').read_text())
    from physical import grade
    bases=packed['basis'];L=packed['columns']
    for tag in (0,1):
        m=setupk(tag)[0]
        rows=[(tuple(a),n) for a in product((0,1),repeat=4) for n in range(3,15)]
        X0=np.array([[out.get((tag,a,n,k),0)%PR for k in L] for a,n in rows],dtype=np.int64)
        for kk in out:
            if kk[0]==tag:assert kk[-1] in L
        G=np.array([[mod(sp.sympify(v).subs(r,sp.Rational(1,m))*sp.Integer(m)**(grade(k)-grade(b))) for v,b in zip(vec,bases)] for k,vec in L.items()],dtype=np.int64)
        B=X0[:,[list(L).index(k) for k in bases]]
        diff=(X0-B@G.T)%PR
        print('m_*^2/K=',m,'entries',diff.size,'nonzero',np.count_nonzero(X0),'failed',np.count_nonzero(diff),flush=True)
        if diff.any():
            for i,j in list(zip(*np.nonzero(diff)))[:8]:print(rows[i],list(L)[j],diff[i,j])
            raise ValueError
if __name__=='__main__':
    if 'recheck' in sys.argv:R=pickle.load(open(OUT/'boost','rb'))
    else:
        R=defaultdict(int)
        with mp.Pool(4) as pool:
            for partial in pool.imap_unordered(chunk,channels()):
                for k,v in partial.items():R[k]+=v
        pickle.dump(R,open(OUT/'boost','wb'))
    compare(R)
