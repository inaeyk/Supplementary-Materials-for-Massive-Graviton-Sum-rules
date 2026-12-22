"""Independent ranks for Appendix B. Python 3 + NumPy.
Exact small finite field P=65537. Only nonzero ranks give lower bounds.
The upper bounds are from a characteristic-zero permutation trace and
independent Gram relations evaluated on unconstrained scalar products."""
import numpy as np, itertools as it, json, math
from pathlib import Path
from functools import lru_cache
P=65537
assert all(P%i for i in range(2,257)) and 256**2%P==P-1
rng=np.random.default_rng(5781)
L=range(4)
perms=list(it.permutations(L))
parts=[(0,i,*[j for j in (1,2,3) if j!=i]) for i in (1,2,3)]
names=list(it.combinations(L,2))+[(i,j+4) for i in L for j in [k for k in L if k!=i][:2]]+[(4,5),(4,6)]
seeds=list(json.loads((Path(__file__).parent/'contact_seeds.json').read_text()).values())
def rank(M):
    A=np.asarray(M,dtype=np.int64)%P
    k=0
    for i in range(A.shape[1]):
        piv=np.flatnonzero(A[k:,i])
        if piv.size:
            j=k+piv[0]; A[[k,j]]=A[[j,k]]
            A[k]=A[k]*pow(int(A[k,i]),-1,P)%P
            A[k+1:]=(A[k+1:]-A[k+1:,i:i+1]*A[k])%P
            k+=1
    return k

# z.z entries permute. At each leg z.p spans the two-dimensional standard
# representation of the other three labels. For an orbit of legs of length l
# take the trace of Sym^m of the action after l steps. s,t,u are likewise
# the standard representation of the permutation of the three partitions.
def power(p,n):
    a=tuple(L)
    for _ in range(n):a=tuple(p[i] for i in a)
    return a
def char(fixed,m):
    # fixed points on 3 objects before removing the constant direction
    if fixed==3:return m+1
    if fixed==1:return int(m%2==0)
    assert fixed==0
    return (1,-1,0)[m%3]
def abstract():
    counts=np.zeros(4,dtype=int)
    for p in perms:
        for degs in it.product(range(3),repeat=6):
            if any(degs[n]!=degs[names.index(tuple(sorted((p[i],p[j]))))] for n,(i,j) in enumerate(names[:6])):continue
            rem=[2-sum(degs[n] for n,pair in enumerate(names[:6]) if i in pair) for i in L]
            if min(rem)<0 or sum(rem)>6:continue
            tr=1; visited=set()
            for i in L:
                if i in visited:continue
                j=i; ell=0
                while j not in visited:visited.add(j);j=p[j];ell+=1
                tr*=char(sum(a==b for a,b in enumerate(power(p,ell)))-1,rem[i])
            fixed=sum(set(p[j] for j in (0,i)) in ({0,i},set(L)-{0,i}) for i in (1,2,3))
            for k in range(sum(rem)//2,4):counts[k]+=tr*char(fixed,k-sum(rem)//2)
    assert all(counts%24==0)
    return counts//24
def orbit(G):
    v=np.array([list(p)+[4+i for i in p] for p in perms])
    return G[:,v[:,:,None],v[:,None,:]]
def mon(A,tup):
    c=np.ones(A.shape[:2],dtype=np.int64)
    for k in tup:
        i,j=names[k]; c=c*A[:,:,i,j]%P
    return c
def contacts(G):
    A=orbit(G)
    return np.array([mon(A,tuple(i for i,n in enumerate(vec) for _ in range(n))).sum(axis=1)%P for vec,_,_ in seeds]).T
def mprod(M):
    # Compute determinants division-free, on all samples and permutations.
    @lru_cache(None)
    def sub(cols):
        if len(cols)==1:return M[:,:,0,cols[0]]
        i=len(cols)-1
        return sum((-1)**(i+j)*M[:,:,i,c]*sub(cols[:j]+cols[j+1:]) for j,c in enumerate(cols))%P
    return sub(tuple(range(M.shape[-1])))
def products(rem,n,start=0):
    if n<0 or min(rem)<0:return
    if sum(rem)==0:yield (),n
    for i in range(start,16):
        a,b=names[i]; r=list(rem)
        if a<4:r[a]-=1
        if b<4:r[b]-=1
        for t,m in products(r,n-int(a>=4)-int(b>=4),i):
            yield (i,)+t,m
def grams(d,target):
    # Random formal Gram entries with only TT, nullness and conservation.
    G=np.zeros((79,8,8),dtype=np.int64)
    rnd=lambda:rng.integers(0,P,len(G))
    for i,j in names:G[:,i,j]=G[:,j,i]=rnd()
    for i in L:
        j=max(k for k in L if k!=i)
        G[:,i,j+4]=G[:,j+4,i]=-G[:,i,4:].sum(axis=1)%P
    G[:,4,7]=G[:,7,4]=(-G[:,4,5]-G[:,4,6])%P
    for _,i,j,k in parts:G[:,4+j,4+k]=G[:,4+k,4+j]=G[:,4,4+i]
    A=orbit(G); mats=[[] for _ in range(4)]
    S=list(it.combinations(range(7),d+1))
    pairs=list(it.combinations_with_replacement(S,2)); rng.shuffle(pairs)
    for a,b in pairs:
        n=6-sum(j>=4 for j in a+b)
        rem=[2-a.count(i)-b.count(i) for i in L]
        if n<0:continue
        det=mprod(A[:,:,np.array(a)[:,None],np.array(b)[None,:]])
        for t,m in products(rem,n):
            k=(6-m)//2
            if len(mats[k])==target[k]:continue
            trial=(det*mon(A,t)).sum(axis=1)%P
            if rank(mats[k]+[trial])>len(mats[k]):mats[k].append(trial)
        if [len(v) for v in mats]==list(target):break
    return np.array(list(map(len,mats)))
def inv(a):
    a=np.asarray(a)%P
    assert np.all(a!=0)
    return np.array([pow(int(x),-1,P) for x in a])
def pp(d,n):
    u=rng.integers(1,255,n)
    c,s=(1-u*u)*inv(1+u*u)%P,2*u*inv(1+u*u)%P
    p=np.zeros((n,4,d),dtype=np.int64)
    p[:,:,0]=[1,1,-1,-1];p[:,:2,1]=[1,-1];p[:,2,1]=-c;p[:,2,2]=-s
    p[:,3,1:]=-p[:,2,1:]
    return p%P
def dot(a,b):return ((a*b).sum(axis=-1)-2*a[...,0]*b[...,0])%P
def vec(a,v):return a[:,None]*v%P
def gram(p,z):
    X=np.concatenate([z,p],axis=1)
    G=dot(X[:,:,None,:],X[:,None,:,:])
    assert not G[:,range(4),np.arange(4)+4].any()
    return G
def channel(p,z):
    def left(i,j):
        e,h=z[:,i],z[:,j];a=dot(e,p[:,j]);b=dot(h,p[:,i]);c=dot(e,h)
        U=vec(c*((P+1)//2)%P,(p[:,i]-p[:,j])%P)
        V=(vec(a,h)-vec(b,e))%P
        return U,V,a*b%P*c%P,(a*b%P)**2%P
    E=np.zeros((len(p),10),dtype=np.int64)
    for i,j,k,l in parts:
        u,v,w,a=left(i,j); h,t,b,c=left(k,l)
        iv=inv(2*dot(p[:,i],p[:,j]))
        A,B,C,D=dot(u,h),dot(u,t),dot(v,h),dot(v,t)
        # Symmetric products LL LM LN MM MN NN and two scalar squares.
        E[:,:8]+=np.array([A*A,A*(B+C),B*B+C*C,(A*D+B*C)%P*((P+1)//2),D*(B+C),D*D,w*b,a*c]).T%P*iv[:,None]%P
        q=(A+B+C+D)%P
        E[:,8]+=(q*iv%P)**2%P
        # Extra diagnostic only. Exchange of a massive antisymmetric two-form
        # coupling to c P wedge V has leading contraction 2(AD-BC).
        E[:,9]+=(A*D-B*C)%P*iv%P
    return E%P
def lower(d):
    n=158 if d>3 else 13
    p=pp(d,n)
    T=np.zeros_like(p)
    T[:,:,1]=-p[:,:,2]
    T[:,:,2]=p[:,:,1]
    if d>3:
        T[:,:,1:3]*=np.array([1,1,-1,-1])[None,:,None]
        r=rng.integers(0,P,(n,4,d-4))
        s=(r*r).sum(axis=2)%P
        T[:,:,1:3]*=(1-s)[:,:,None]
        T[:,:,3]=(1+s)*rng.choice([256,-256],(n,4))
        T[:,:,4:]=2*r
        T%=P
        z=(T+rng.integers(0,P,(n,4,1))*p)%P
        G=gram(p,z); assert not np.diagonal(G,axis1=1,axis2=2).any()
        M=contacts(G); M[:,2:10]-=contacts(gram(p,T))[:,2:10]
        E=channel(p,z); E[:,:7]-=channel(p,T)[:,:7]
        R=[rank(M[:,i:j]) for i,j in ((0,2),(2,10),(10,39),(39,95))]
        L2=M[:,2:10]; L6=M[:,39:]
        assert rank(np.c_[L2,E[:,:7]])==R[1]+6
        extra=channel(p,z)[:,9]-channel(p,T)[:,9]
        print('Optional two-form increase relative to the original order-two columns',d,
              rank(np.c_[L2,E[:,:7],extra])-R[1]-6)
        assert rank(np.c_[L2,E[:,:7]@np.array([1,2,1,4,2,1,0])])==R[1]
        assert rank(np.c_[L6,E[:,7]])==R[3]+1
    else:
        # tensor product extraction of pp or sym(pt), avoiding t t
        vals=np.array(list(it.product((0,1,-1),repeat=4)))
        z=(p[:,None,:,:]+vals[None,:,:,None]*T[:,None,:,:]).reshape(-1,4,d)%P
        p=np.repeat(p,81,axis=0)
        M=np.c_[contacts(gram(p,z)),channel(p,z)[:,8]].reshape(n,3,3,3,3,96)
        for ax in range(1,5):M=np.stack([M.take(0,ax),M.take(1,ax)-M.take(2,ax)],axis=ax)
        M=M.reshape(-1,96)
        R=[rank(M[:,i:j]) for i,j in ((0,2),(2,10),(10,39),(39,95))]
        assert rank(M[:,[0,1,95]])==2
    return np.array(R)
if __name__=='__main__':
    counts=abstract()
    print('abstract',counts,flush=True)
    for d in (3,4,5,6,7,11):
        r=lower(d); rel=grams(d,counts-r) if d<7 else np.zeros(4,dtype=int)
        print('dimension',d,'contact ranks',r,'Gram rows',rel,flush=True)
        assert all(r+rel==counts)
