"""exhaustive angular identities. Run python -B run.py.
No inputs or tolerance. Optional dimensions supplied for development only.
"""
from itertools import product,combinations,combinations_with_replacement
from collections import Counter
from waves import w, initialize, test
import sys
def patterns(d):
    types='LUVTXY'
    deg=dict(zip(types,[0,0,1,0,1,2]))
    edges=list(combinations(range(4),2))
    if d==4:types=types[:-1]
    for p in product(types,repeat=4):
        W=sum(w(x) for x in p)
        if not W or p[0]>p[1] or p[2]>p[3]:continue
        n=[deg[x] for x in p]
        if sum(n)%2 or 2*max(n)>sum(n):continue
        if d==4:
            yield W,tuple(t+'3' if t in 'VX' else t for t in p)
        elif d==5 and sum(n)==6:
            # Full component test whenever three distinct normals are unavailable.
            options={'V':('V3','V4'),'X':('X3','X4'),'Y':('Y3,4','Z')}
            for names in product(*(options.get(t,(t,)) for t in p)):
                if ''.join(names).count('3')%2:continue
                yield W,names
        else:
            for g in combinations_with_replacement(edges,sum(n)//2):
                ix=[[str(3+j) for j,e in enumerate(g) if i in e] for i in range(4)]
                if [len(a) for a in ix]!=n:continue
                yield W,tuple(l+','.join(a) for l,a in zip(p,ix))
def alltests(d,curved):
    tests=sorted(set(patterns(d)),reverse=True)
    W0=None
    for W,labels in tests:
        if W!=W0:
            initialize(d,W-1,curved);W0=W
        test(labels,reverse=(W==8))
    counts=Counter(W for W,labels in tests)
    print('PASS','curved' if curved else 'flat','d',d,'polarizations by weight',tuple(counts[i] for i in range(1,9)),
          'coefficient identities',3*sum(W for W,labels in tests),flush=True)
if __name__=='__main__':
    for dim in (map(int,sys.argv[1:]) if sys.argv[1:] else range(4,12)):
        for curved in (0,1):alltests(dim,curved)
