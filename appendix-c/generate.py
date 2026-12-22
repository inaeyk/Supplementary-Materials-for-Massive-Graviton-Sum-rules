from amplitude import *
import multiprocessing as mp
def run(par):
    start=time.time()
    c,a,b,job=par
    fn=OUT/f'r{c}{a}{b}{job}'
    if fn.exists():return str(fn)+' cached'
    p,D,raw=setup((c,a,b))
    R=defaultdict(dict)
    cache={}
    def add(col,T,target,top,den=0,factor=1):
        if (target,top) not in cache:
            cache[target,top]={f:jet(dd[target],3-top) for f,dd in raw.items()}
        A=jet(T,3-{'S':4,'T':4,'U':5}.get(target,6))
        for uv,B in cache[target,top].items():
            pol=fastdot(A,B)
            if factor!=1:pol=lin((factor,pol))
            # Store crossed-channel common denominator at power 12, s unscaled
            if c and den:pol=angular(pol,12-den)
            addup(R[col,uv],pol)
    def inv(col,f,target,bias,hasX,top,factor=1):
        for k,G in pieces(f,p,bias,hasX,c,3-{'S':4,'T':4,'U':5}.get(target,6)):
            add(col,G,target,top,k,factor)
    if job=='con':
        for name in specification():
            i,j,m=name[0],name[1],int(name[2])
            f=D[i]
            for _ in range(m):
                f=box(f,p)
            add(name,f,j,(6 if i=='L' else 4)+2*m)
    if job in list('TABCD'):
        i=job
        # i=T needs one more step down on the rhs if calculating the
        # formal universal tensor response. Other end has order <=6.
        L=tensor_source(D[i],p)
        ts0='TABCD'
        for k,G in pieces(L,p,2,True,c,-3):
            for j in ts0[ts0.index(i):]:
                add('X'+i+j,G,j,6 if i=='T' else 8,k)
            if i=='D':add('reverseDC',G,'C',8,k)
    if job=='rest':
        for vv in raw.values():vv['j']=scalar(tr(vv['E']))
        E=D['E'];t=scalar(tr(E))
        # massless metric and a massive Einstein current, with traces separated
        for massive in (True,False):
            pre='m' if massive else 'g'
            inv(pre+'1',E,'E',2,massive,4)
            inv(pre+'2',t,'j',2,massive,4)
            inv(pre+'3',t,'j',-4,massive,4)
        # Proca and scalar. R is tr D.
        V=plus((1,D['U'],X),(-1,der(D['L'],p)))
        inv('V',V,'U',2,True,5,4)
        inv('SS',D['S'],'S',0,True,2)
        inv('SR',D['S'],'R',0,True,2)
        inv('RR',D['R'],'R',0,True,4)
    with open(fn.with_suffix('.part'),'wb') as f:pickle.dump({k:clean(v) for k,v in R.items()},f,5)
    fn.with_suffix('.part').replace(fn)
    return str(fn)+' '+str(round(time.time()-start,1))+'s'
if __name__=='__main__':
    with mp.Pool(int(os.environ.get('NWORK','8'))) as pool:
        todo=[(c,a,b) for c in (0,1,2) for a,b in channels() if not (OUT/f'pair{c}{a}{b}').exists()]
        pool.map(prepare,todo)
        print('External pairs, divergence identity, Einstein current conservation passed',flush=True)
        pars=[(c,a,b,j) for j in ('con','rest','A','C','B','D','T') for c in (2,0) for a,b in channels()]
        for ans in pool.imap_unordered(run,pars):timer(ans)
