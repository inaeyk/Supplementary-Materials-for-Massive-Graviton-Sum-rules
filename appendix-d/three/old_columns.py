"""Replay all archived metric projections in the same coordinates as the new calculation."""
from project import *
def grade(key):
    if key in metric['basis']:return grade2(key)
    if key[0]=='g':return 2
    a,i=key.split('.')
    if a[0]=='X':p=3-a.count('T')
    else:p=0 if a=='SR' else -1 if a=='SS' else 1
    return 2*(p-int(i))
def verify(flat):
    file='flat' if flat else 'matrix'
    raw=defaultdict(dict)
    for h,n,k,l,name,m,x,val in csv.reader(gzip.open(file+'.csv.gz','rt')):
        if h=='polarizations':continue
        if name not in metric['columns']:name+='.'+x
        assert name in metric['columns']
        key=(h,n,k,l,int(m))
        assert key not in raw[name]
        raw[name][key]=int(val)
    for col in metric['columns']:
        if col in metric['basis']:continue
        total=defaultdict(int)
        for b,c in zip(metric['basis'],metric['columns'][col]):
            c=s.sympify(c)
            if not c:continue
            g=grade(col)-grade(b)
            assert g%2==0
            if flat:
                terms=[(0,c.subs(r,0)*s.Integer(2)**g)]
            else:
                terms=[(p[0],a) for p,a in s.Poly(s.cancel(c.subs(r,1/M)*M**(g//2)),M).terms()]
            for p,y in terms:
                if not y:continue
                for (h,n,k,l,m),w in raw[b].items():total[h,n,k,l,m+p]+=y*w
        if flat and col in ['g3','m3.0','m3.1','m3.2','m3.3']:t=col[0]+'2'+col[2:]
        else:t=col
        diff={k:w for k,w in total.items() if w}
        assert diff==raw.get(t,{}),(col,len(diff),len(raw.get(t,{})))
    print(file,"metric projections",len(metric['columns']),"unique growth rows",len(set(k[:4] for v in raw.values() for k in v)))
if __name__=='__main__':verify(True);verify(False)
