"""Recalculate Table 2. Compare the printed numbers only after solving."""
from plot_unified_bounds import light,point,M,mp
from pathlib import Path

def row(d):
    minkowski1=light(d,M(0))[0]
    minkowskiStar=8*(3*d*d-3*d-2-2*mp.sqrt(d*(d-2)*(3*d-4)))/(3*d-2)**2
    ads1,adsStar=point(d,3)[3:5]
    return [f'{float(a):.6f}' for a in (minkowski1,minkowskiStar,ads1,adsStar)]

expected="""4 1.333333 1.440000 2.000000 2.012183
5 1.420875 1.529445 2.318937 2.322501
6 1.521253 1.604356 2.643429 2.643429
7 1.601974 1.666809 2.943151 2.943151
8 1.667583 1.719542 3.224314 3.224314
9 1.722092 1.764717 3.492143 3.492143
10 1.768285 1.803938 3.750294 3.750294
11 1.808085 1.838390 4.001297 4.001297"""
if __name__=='__main__':
    data=['d,Minkowski1,MinkowskiStar,AdS1,AdSStar']
    for d,line in enumerate(expected.splitlines(),4):
        a=[str(d)]+row(d)
        print(*a)
        assert a==line.split(),(a,line)
        data.append(','.join(a))
    Path('table2.csv').write_text('\n'.join(data)+'\n',encoding='utf8')
    print('PASS all 32 entries at printed precision')

