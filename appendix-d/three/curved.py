"""Curve test in the Paper I normal-coordinate frame, K=1 with symbolic squared masses M and X.
The three channels and all angular powers are assembled before the final rank calculation.
"""
from extra import *
import multiprocessing as mp
from functools import lru_cache
from pathlib import Path
chosen=set('CPS0 CZT0 CFT0 CGT0 CHT0 CJU0 CFA0 CFB0 CFC0 CFD0 CGA0 CGD0 CJU1'.split())
def prep(side):
    h={}
    for a,b in channels():
        p,W=both(side,a,b,False)
        channels_(W,p,False)
        h[a,b]=W
    with (OUT/('par'+str(side))).open('wb') as f:pickle.dump((p,h),f,5)
def loadpair(c):
    with (OUT/('par'+str(c))).open('rb') as f:return pickle.load(f)
def high(a):return max((power(k) for p in a.values() for k in p),default=-200)
def run(args):
    c,a,b=args
    start=time.time()
    p,W=loadpair(c)
    H=W[a,b]
    R=loadpair(1)[1] if not c else {key:{u:rotate(y) for u,y in V.items()} for key,V in W.items()}
    result={}
    @lru_cache(None)
    def right(u,v,i,top):return jet(R[u,v][i],3-top)
    @lru_cache(None)
    def topR(i):return max(high(V[i]) for V in R.values())
    def add(name,L,j,den=0,const=1):
        Lh=high(L)
        if Lh+topR(j)<3:return
        A=jet(L,3-topR(j))
        for u,v in channels():
            B=right(u,v,j,Lh)
            T=fastdot(A,B)
            if not T:continue
            if const!=1:T=lin((const,T))
            if den and c:T=angular(T,12-den)
            addup(result.setdefault((name,(u,v)),{}),T)
    for name,i,j,n in features:
        if name in chosen:
            add(name,operator(H[i],p,n),j)
    for i,group in itertools.groupby(exchange_spec(),key=lambda e:(e[1],e[3],e[4],e[5])):
        group=list(group)
        u,method,bias,has_x=i
        K=tensor_source(H[u],p) if method=='X' else H[u]
        max_j=max(topR(j) for _,_,j,*_ in group)
        for k,G in pieces(K,p,bias,has_x,c,3-max_j):
            for name,_,j,_,_,_,fac in group:
                add(name,G,j,k,fac*weight(name))
    with (OUT/('new%d%d%d'%args)).open('wb') as f:pickle.dump({k:clean(v) for k,v in result.items()},f,5)
    print(args,'done in',time.time()-start,flush=True)
def merge():
    nums=defaultdict(lambda:defaultdict(int))
    for c in (0,2):
        raw={}
        for a,b in channels():
            with (OUT/('new%d%d%d'%(c,a,b))).open('rb') as f:raw[a,b]=pickle.load(f)
        for a,b,u,v in itertools.product((0,1),repeat=4):
            h1=raw[a,b];h2=raw[u,v]
            for name in sorted(set(k[0] for k in h1)|set(k[0] for k in h2)):
                l=h1.get((name,(u,v)),{})
                rr=reverse(h2.get((name,(a,b)),{}),c)
                if name in ['SS','XTT','PP','XYY','XZZ','WW','GN1','GN2','GN3']:assert rr==l,(c,a,b,u,v,name)
                F=lin(l,rr,div=2)
                for n,m,x,po,j,val in dec(F,c and not name.startswith('C'),None,None):
                    if not c:nums[name][(a,b,u,v),n,po,j,m,x]+=val
                    else:
                        nums[name][(a,u,b,v),n,po,j,m,x]+=val
                        nums[name][(a,u,v,b),n,-po,j,m,x]+=val*(-1 if j%2 else 1)
    save(nums,False)
if __name__=='__main__':
    if 'merge' not in sys.argv:
        with mp.Pool(4) as pool:
            if 'run' not in sys.argv:pool.map(prep,[0,1,2])
            pool.map(run,[(c,a,b) for c in (2,0) for a,b in channels()])
    merge()
