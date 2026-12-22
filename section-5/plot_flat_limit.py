"""Compare each full AdS upper limit with its own flat value at fixed m_*."""
import csv
from pathlib import Path
from plot_unified_bounds import (M, mp, np, plt, Line2D, BLUE, RED, GRID, DIM, light,
                             point, NullLocator, FixedLocator, FuncFormatter)

out = Path(__file__).resolve().parent
axes = range(3)

records = []
for d, ax in zip([4,5,6],axes):
    flat_l = light(d,M(0))[0]
    flat_h = 8*(3*d*d-3*d-2-2*mp.sqrt(d*(d-2)*(3*d-4)))/(3*d-2)**2
    s = sorted(set(np.geomspace(10,2000,181)) | {12,15,20,25,30,50,100,200,500,1000})
    rows = [point(d,M(str(x))) for x in s]
    dl = [100*(p[3]/flat_l-1) for p in rows]
    dh = [100*(p[4]/flat_h-1) for p in rows]
    assert min(dl)>0 and dh[0]>0 and min(dh)<dh[-1]<0
    assert max(p[-1] for p in rows)<M('1e-28')
    for p,a,b in zip(rows,dl,dh):
        records.append([d]+[mp.nstr(v,17) for v in (p[0],flat_l,p[3],a,flat_h,p[4],b)])
    print(d, 'Flat values',float(flat_l),float(flat_h),'Sample at 20', [float(x) for x in rows[s.index(20)][3:5]])
with (out/'ads-flat-limit.csv').open('w',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['d','m_star_L','light_flat','light_ads','light_change_pct',
                     'heavier_flat','heavier_ads','heavier_change_pct'])
    writer.writerows(records)
