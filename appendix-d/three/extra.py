"""All external assignments and angular coefficients for new d=3 exchanges."""
from currents import *
from assemble import dec,reverse
import gzip,csv
from functools import lru_cache
from collections import defaultdict
odds='PYZWOabcdQFGHJNp'
degree=dict(zip('STARBCDULPYZWOabcdQFGHJNp',[0,0,2,2,2,2,2,1,2,1,1,1,2,3,3,3,3,3,3,3,3,3,2,1,1]))
def ops():
    # fourth slot = number of powers of box
    for u,v in [('P','S'),('P','L'),('O','S'),('O','L'),('W','U'),('J','U')]+[(i,j) for i in 'YZabcdQFGH' for j in 'TABCD']:
        for n in range(1+(5-degree[u]-degree[v])//2):
            yield 'C'+u+v+str(n),u,v,n
def channels_(H,p,flat=False):
    H.update(N=plus(H['Y'],(-1,metric(H['P'][()]))),p=scalar(lin((-1,H['P'][()]))),j=scalar(tr(H['E'])))
    assert zero(low((dv if flat else divergence)(H['N'],p),-3))
    assert not cut(lin(tr(H['N']),H['P'][()]),-3)
def exchange_spec():
    # method, left, right, operator, bias, massive, coupling factor
    for i in 'YZ':
        for j in ('YZ' if i=='Y' else 'Z')+'TABCD':
            yield 'X'+i+j,i,j,'X',2,True,1
    for j in 'PSR':yield 'P'+j,'P',j,'plain',0,True,1
    yield 'WW','W','W','plain',2,True,4
    yield 'WU','W','U','plain',2,True,4
    for j in 'NE':
        u='p' if j=='N' else 'j'
        yield 'G'+j+'1','N',j,'plain',2,False,3
        yield 'G'+j+'2','p',u,'plain',2,False,-1
        yield 'G'+j+'3','p',u,'plain',-4,False,-2
    yield 'SS','S','S','plain',0,True,1
    yield 'XTT','T','T','X',2,True,1
def weight(key):
    if key in ['PP','WW','XYY','XYZ','XZZ'] or key.startswith('GN'):return -1
    return 1
def packpairs(c,flat,ab,vu):
    a,b=ab;u,v=vu
    p,H=both(c,a,b,flat)
    y,F=both((1 if c==0 else 3 if flat else 2),u,v,flat)
    channels_(H,p,flat)
    channels_(F,y,flat)
    if c and not flat:
        F={k:rotate(val) for k,val in F.items()}
    return p,H,F
features=list(ops())
def genflat(c,a,b):
    results={}
    for j in channels():
        p,H,F=packpairs(c,True,(a,b),j)
        memo={}
        def trg(i,n):
            if n==0:return H[i]
            if (i,n) not in memo:memo[i,n]=dv(grd(trg(i,n-1),p),p)
            return memo[i,n]
        for name,i,y,n in features:
            out=dot(trg(i,n),F[y],3)
            results[name,j]={(power(k),0,decode(k)[3],0):v for k,v in out.items()}
        for name,i,y,method,bias,m,f in exchange_spec():
            if (i,method) not in memo:memo[i,method]=fsource(H[i],p) if method=='X' else H[i]
            z=smooth(dot(memo[i,method],F[y],5),int(c>0),m)
            results[name,j]={k:v*f*weight(name) for k,v in z.items()}
    return results
def doflat():
    work={(c,a,b):genflat(c,a,b) for c in [0,2] for a,b in channels()}
    nums=defaultdict(lambda:defaultdict(int))
    for (c,a,b),entry in work.items():
        for (name,(u,v)),vec in entry.items():
            for (n,k,z,x),val in vec.items():
                for swap in (0,1):
                    if swap and not c:
                        va=val*(-1)**(n+a+b+u+v);w=-z
                    else:
                        va=val;w=z
                    i,j,h,l=(a,b,u,v) if not swap else (u,v,a,b)
                    if not c:nums[name][(i,j,h,l),n,0,w,0,x]+=va
                    else:
                        nums[name][(i,h,j,l),n,k,w,0,x]+=va
                        nums[name][(i,h,l,j),n,-k,w,0,x]+=va*(-1 if w%2 else 1)
    return nums
def save(nums,flat):
    ss=next(v for v in nums['SS'].values() if v)
    file='flat' if flat else 'matrix'
    with gzip.open(file+'.csv.gz','rt') as f:
        rd=csv.reader(f);next(rd)
        sample={(c.split('.')[0],(tuple(map(int,h)),int(n),int(k),int(z),int(m),int(c.split('.')[1] if '.' in c else x))):int(val) for h,n,k,z,c,m,x,val in rd if c.split('.')[0] in ('XTT','SS')}
    (key,row),base=next(iter(sample.items()))
    coef=nums[key][row]//base
    print('Normalization ratio',coef,'entries checked',len(sample),flush=True)
    for (k,row),v in sample.items():
        assert v*coef==nums[k][row],(k,row,nums[k][row],v,coef)
    with gzip.open('new-'+file+'.csv.gz','wt',newline='') as f:
        wr=csv.writer(f)
        for name in sorted(nums):
            for (pol,n,k,z,m,x),v in sorted(nums[name].items()):
                if not v:continue
                if name in ('XTT','SS'):assert (name,(pol,n,k,z,m,x)) in sample
                # scale by 2^24 * 11! for the pre-reduction coefficients
                assert (v*669692775628800)%coef==0,(name,v,coef)
                wr.writerow([''.join(map(str,pol)),n,k,z,name,m,x,v*669692775628800//coef])
    print('saved',len(nums),sum(sum(v!=0 for v in vec.values()) for vec in nums.values()))
if __name__=='__main__':
    save(doflat(),True)
