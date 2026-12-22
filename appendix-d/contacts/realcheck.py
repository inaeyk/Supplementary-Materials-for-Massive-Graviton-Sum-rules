""": independent real, integer leading-row check.
Run python -B realcheck.py with standard-library Python 3.11+.
Shares the contact representatives from contacts.py. No previous output used.
Each selected minor is computed over the integers. No rounding or tolerance.
"""
from functools import lru_cache
from itertools import product, permutations
from math import prod
from random import Random
from contacts import expected, quotient, selections

def det(rows):
    """Integer determinant by fraction-free elimination."""
    a=[list(row) for row in rows]
    n=len(a)
    sign=prev=1
    for j in range(n-1):
        if not a[j][j]:
            i=next((i for i in range(j+1,n) if a[i][j]),None)
            if i is None: return 0
            a[i],a[j]=a[j],a[i]
            sign=-sign
        for i in range(j+1,n):
            for l in range(j+1,n):
                b=a[i][l]*a[j][j]-a[i][j]*a[j][l]
                a[i][l],rem=divmod(b,prev)
                assert rem==0
        prev=a[j][j]
    return sign*a[-1][-1]

def dot(e,f):
    return sum(x*y for x,y in zip(e,f))-2*e[0]*f[0]

def states(d,slot,gen,normal=None):
    # Equal-energy integer null vectors with nonzero sine.
    j,k=gen.randint(1,8),gen.randint(1,8)
    b=j*j+k*k
    x,y=j*j-k*k,2*j*k
    ps=[(b,b,0),(b,-b,0),(-b,-x,-y),(-b,x,y)]
    ps=[p+(0,)*(d-3) for p in ps]
    assert not any(map(sum,zip(*ps)))
    options=[]
    for p,w in zip(ps,slot):
        assert dot(p,p)==0
        if normal is not None:
            assert dot(p,normal)!=0
        if w==2:
            options.append([(1,p)])
            continue
        # An integer screen frame with equal-length orthogonal vectors,
        # rotated by a scaled Householder matrix.
        r=[gen.randint(1,6) for _ in range(d-2)]
        s=sum(u*u for u in r)
        def screen(i):
            c=[(s if i==l else 0)-2*r[i]*v for l,v in enumerate(r)]
            return (0,-p[2]*c[0],p[1]*c[0],*(b*u for u in c[1:]))
        e,f=screen(0),screen(1)
        if normal is not None:
            # Scaled projection of the same local screen onto the slicing
            # screen transverse to p and to the timelike or spacelike normal.
            def project(v):
                return tuple(dot(normal,p)*u-dot(normal,v)*k for u,k in zip(v,p))
            e,f=project(e),project(f)
            assert dot(normal,e)==dot(normal,f)==0
        assert dot(e,p)==dot(f,p)==dot(e,f)==0
        assert dot(e,e)==dot(f,f)>0
        if w==1:
            options.append([(t,tuple(v+t*u for v,u in zip(p,e))) for t in (1,-1)])
        else:
            options.append([(1,e),(-1,f)])
    return ps,options

def row(ps,options,basis):
    # Expand real physical tensors into signed sums of squares, then
    # sum the 24 leg orderings. No complex vectors or polynomial fitting.
    values=[0]*len(basis)
    scalar=lru_cache(None)(dot)
    volume=lru_cache(None)(det)
    for choice in product(*options):
        sign=prod(t for t,z in choice)
        for a,b,c,f in permutations(range(4)):
            v=(ps[a],ps[b],ps[c],choice[a][1],choice[b][1],choice[c][1],choice[f][1])
            for j,(eps,metric) in enumerate(basis):
                term=sign*volume(tuple(v[i] for i in eps))
                if not term: continue
                for m,n in metric: term*=scalar(v[m],v[n])
                values[j]+=term
    return values

def witness(d,D,basis,powers):
    # A prime only accelerates the choice of candidate independent rows.
    # The final witness is the nonzero integer determinant of the rows.
    q=1000000007
    gen=Random(100*d+D)
    patterns={n:[s for s in product(range(3),repeat=4) if sum(s)==n-D] for n in powers}
    pivots={}
    rows=[]
    indices=[]
    for i in range(256):
        n=powers[i%len(powers)]
        slot=gen.choice(patterns[n])
        a=row(*states(d,slot,gen),basis)
        r=[t%q for t in a]
        for j in range(len(r)):
            h=r[j]
            if not h: continue
            if j in pivots:
                r=[(u-h*v)%q for u,v in zip(r,pivots[j])]
                continue
            pivots[j]=[u*pow(h,-1,q)%q for u in r]
            rows.append(a)
            indices.append(i)
            break
        if len(rows)==len(basis):
            m=det(rows)
            assert m and m%q
            return indices,m%q
    raise RuntimeError((d,D,powers,len(rows),len(basis)))

def curved(d,D,basis,powers,indices):
    time=(7,1,2,1)+(0,)*(d-4)
    radial=(1,3,2,1)+(0,)*(d-4)
    assert dot(time,time)==-43 and dot(radial,radial)==13
    for normal in (time,radial):
        gen=Random(100*d+D)
        patterns={n:[s for s in product(range(3),repeat=4) if sum(s)==n-D] for n in powers}
        rows=[]
        for i in range(indices[-1]+1):
            n=powers[i%len(powers)]
            slot=gen.choice(patterns[n])
            ps,options=states(d,slot,gen,normal)
            if i in indices: rows.append(row(ps,options,basis))
        m=det(rows)
        assert m and m%1000000007
        yield m%1000000007

if __name__=="__main__":
    print("d D rank powers row_indices determinants_mod_1000000007(flat dS AdS)",flush=True)
    for d,counts in expected.items():
        for D,n in counts.items():
            if not n: continue
            basis=quotient(d,D)[2]
            assert len(basis)==n
            for powers in selections(d,D):
                ids,res=witness(d,D,basis,powers)
                print(d,D,n,powers,ids,res,*curved(d,D,basis,powers,ids),flush=True)
