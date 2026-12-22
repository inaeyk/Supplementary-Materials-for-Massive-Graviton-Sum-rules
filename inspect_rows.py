"""Verify the saved elimination matrices with just the Python standard library."""
from pathlib import Path
from fractions import Fraction as Q
import json,sys

def matrix(rows):
    return [[Q(v) for v in row] for row in rows]

def dot(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b))

def reduce_rows(a):
    a=[row[:] for row in a]
    i=0
    for j in range(len(a[0])):
        if i==len(a):break
        k=next((k for k in range(i,len(a)) if a[k][j]),None)
        if k is None:continue
        a[i],a[k]=a[k],a[i]
        pivot=a[i][j]
        a[i]=[x/pivot for x in a[i]]
        for k in range(len(a)):
            if k==i or not a[k][j]:continue
            a[k]=[x-a[k][j]*y for x,y in zip(a[k],a[i])]
        i+=1
    return a,i

def verify(root):
    w=json.loads((root/'vertices/row-weights.json').read_text())
    for prefix,weights in w.items():
        f=json.loads((root/'vertices'/('matrix-'+prefix+'.json')).read_text())
        a=matrix(f['matrix'])
        _,rank=reduce_rows(a)
        n=f['contacts']
        assert rank==len(a)==len(f['rows'])
        if not weights:
            assert rank==n
            continue
        out=[]
        for row in matrix(weights):
            projected=[dot(row,col) for col in zip(*a)]
            assert projected[:n]==[0]*n
            out.append({k:int(x) for k,x in zip(f['exchange'],projected[n:]) if x})
            assert all(x.denominator==1 for x in projected)
        expected=[{'DD':1},{'CC':1}] if prefix.startswith('6') else [
            {'EW':1},{'EU':1},{'WW':1,'BB':1},{'WU':1,'AB':-1},
            {'UU':1,'AA':1},{'YY':1},{'SS':1}]
        assert out==expected and rank==n+len(expected)
        print('d=4',prefix,'rank',rank,'contact-free combinations',out)
    for background in ['flat','dS','AdS']:
        f=json.loads((root/'higher'/('matrix-2-'+background+'.json')).read_text())
        a=matrix(f['matrix'])
        reduced,rank=reduce_rows(a)
        assert rank==15 and reduced==matrix(f['reduced'])
        null=[-r[-1] for r in reduced]+[Q(1)]
        assert all(dot(r,null)==0 for r in a)
        assert null[8:]==[0,0,1,1,1,1,1,1]
        print('d>=5',background,'rank',rank,'exchange entries of null vector',list(map(int,null[8:])))
    print('PASS exact row reductions')
if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable Python assertions')
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'reference')

