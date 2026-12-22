""": exact lower bounds on leading growth ranks.
Run python -B leading.py (Python 3.11+, NumPy), no external input files.
Every arithmetic rank is modular. A nonzero minor gives a rational rank lower bound.
"""
from functools import cache
from itertools import combinations, permutations
from random import Random
import numpy as np
from contacts import expected, quotient, selections, P

def samples(d,count=48,seed=47):
    """Conserved null k, z=b*k*x+e, e a complex transverse null vector."""
    rand=Random(seed+d)
    cases=[]
    for _ in range(count):
        u=rand.randint(1,127)
        h=pow(1+u*u,-1,P)
        c=(1-u*u)*h%P
        s=2*u*h%P
        point=[]
        for j,(a,b) in enumerate([(1,0),(-1,0),(c,s),(-c,-s)]):
            eps=1 if j<2 else -1
            k=[eps,eps*a,eps*b]+[0]*(d-3)
            r=[rand.randint(1,61) for _ in range(d-4)]
            h=sum(t*t for t in r)
            v=1-h
            e=[0,-b*v,a*v,rand.choice((-256,256))*(1+h)]+[2*t for t in r]
            point.append((k,e,rand.randint(1,79)))
        cases.append(point)
    return cases

def tensors(d,cases):
    # 4 is a primitive 16th root in F_65537.
    x=np.array([pow(4,j,P) for j in range(16)],dtype=np.int64)
    assert len(set(x))==16 and pow(4,16,P)==1 and (256*256)%P==P-1
    k=np.array([[w[0] for w in case] for case in cases],dtype=np.int64)%P
    e=np.array([[w[1] for w in case] for case in cases],dtype=np.int64)%P
    b=np.array([[w[2] for w in case] for case in cases],dtype=np.int64)%P
    z=(e[:,None]+(k*b[:,:,None]%P)[:,None]*x[None,:,None,None])%P
    m=np.concatenate((np.broadcast_to(k[:,None],z.shape),z),axis=2)
    assert not np.any(k.sum(axis=1)%P)
    sig=np.array([-1]+[1]*(d-1),dtype=np.int64)
    g=((m*sig)@m.swapaxes(-1,-2))%P
    assert not np.any(g.diagonal(axis1=-2,axis2=-1))
    assert not np.any(g.diagonal(4,axis1=-2,axis2=-1))
    @cache
    def minor(labels):
        r=len(labels)
        if not r: return np.ones(m.shape[:2],dtype=np.int64)
        return sum((-1)**(r+j+1)*m[:,:,idx,r-1]*minor(labels[:j]+labels[j+1:])
                   for j,idx in enumerate(labels))%P
    det={q:minor(q) for q in combinations(range(8),d)}
    return g,det,x

def leading(d,basis,data):
    g,det,x=data
    out=[]
    transform=np.array([[pow(int(t),-w,P)*pow(16,-1,P)%P for w in range(9)] for t in x],dtype=np.int64)
    for e,edges in basis:
        total=np.zeros(g.shape[:2],dtype=np.int64)
        for perm in permutations(range(4)):
            lab=perm[:3]+tuple(4+j for j in perm)
            seq=tuple(lab[i] for i in e)
            a=det[tuple(sorted(seq))]
            for i,j in edges:
                a=a*g[:,:,lab[i],lab[j]]%P
            total+=(-1)**sum(i>j for i,j in combinations(seq,2))*a
        out.append((total%P@transform)%P)
    return np.array(out).transpose(2,1,0)

def rank(mat):
    # Return indices of independent original rows, ordered by pivot column,
    # and determinant of the corresponding minor in that order.
    mat=np.array(mat,dtype=np.int64).reshape(-1,mat.shape[-1]).copy()
    ids=np.arange(len(mat))
    i=0
    det=1
    for j in range(mat.shape[1]):
        rows=np.flatnonzero(mat[i:,j])
        if not len(rows): continue
        k=i+rows[0]
        mat[[i,k]]=mat[[k,i]]
        ids[[i,k]]=ids[[k,i]]
        v=int(mat[i,j])%P
        det=det*v%P
        mat[i]=mat[i]*pow(v,-1,P)%P
        mat[i+1:]=(mat[i+1:]-mat[i+1:,j,None]*mat[i])%P
        i+=1
    return list(map(int,ids[:i])),det

if __name__=="__main__":
    print("d D rank powers determinant_mod_65537")
    for d,counts in expected.items():
        data=tensors(d,samples(d))
        for n,target in counts.items():
            if not target: continue
            raw,mid,basis=quotient(d,n)
            assert len(basis)==target
            a=leading(d,basis,data)
            assert not np.any(a[12-d:])
            for powers in selections(d,n):
                mat=a[[k-n for k in powers]]
                rows,det=rank(mat)
                assert len(rows)==target and det
                check=mat.reshape(-1,target)[rows]
                assert rank(check)==(list(range(target)),det)
                print(d,n,target,powers,det,flush=True)
