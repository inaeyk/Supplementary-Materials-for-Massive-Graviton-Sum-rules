"""Check source constraints via independent differential identities."""
from diagram import *
from multiprocessing import Pool
def proc(ab):
    a,b=ab;p,F=get(2,a,b)
    def D(Z,n):
        return plus((-1,box(Z,p)),(1,Z,X),(n,Z))
    for key in 'TABCD':
        J=F[key]
        V=divergence(J,p)
        t=scalar(lin((-1,tr(J),X),(-1,divergence(V,p)[()])))
        S=tensor_source(J,p)
        assert zero(low(plus(scalar(tr(S)),(-1,D(t,2))),0)),key
        G=plus(der(t,p),(2,V,X),(-2,V))
        # div D2 = (-Box - 2 + X) div + 2 grad tr in three dimensions
        assert zero(low(plus(divergence(S,p),(-1,D(G,-2)),(-2,der(t,p))),1)),key
    assert zero(low(divergence(F['E'],p),1))
    H=plus((1,F['U'],X),(-1,der(F['L'],p)))
    assert zero(low(plus(divergence(H,p),(-1,D(F['L'],0))),2))
    return ab
if __name__=='__main__':
    check_waves()
    with Pool(4) as pool:
        print('source trace, Bianchi and Proca identities',pool.map(proc,channels()))
