"""Fix orientations for coherently summed endpoints.
Run python -B dualcheck.py with forms.py and SymPy. No data or tolerances.
"""
import forms as f
for d in range(5,12):
    f.d=d
    f.k=(2,3,1)+(0,)*(d-3)
    f.lap=6
    f.m=5
    for fn in (f.axes,f.idx,f.eye,f.g,f.star,f.ext,f.cod,f.L,f.curl,f.G):fn.cache_clear()
    for p in (0,1,2,3):
        Td=f.adj(f.curl(p),p,d-1-p)
        assert Td*f.star(p+1)==-f.cod(p+1)
        assert Td*f.curl(p)==-f.L(p)
        if p in (0,2):
            r=d-2-p
            # Field strength of the massless dual is *F, hence the sign is minus.
            assert ((-1)**((p+1)*r+1))*f.star(r+1)*f.star(p+1)==-f.eye(p+1)
    if d==5:assert f.adj(f.curl(2),2,2)*f.cod(3)==-f.L(2)*f.star(3)
    if d==6:assert f.adj(f.curl(2),2,3)==-f.curl(3)
    if d==7:assert f.adj(f.curl(3),3,3)==f.curl(3)
    print('PASS oriented endpoints in d',d,'T_p^dagger * = -delta, T_p^dagger T_p = -L and massless sign')
