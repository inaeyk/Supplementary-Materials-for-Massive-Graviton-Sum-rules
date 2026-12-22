"""Matrix checks of exterior-algebra signs,
longitudinal and dual terms, and physical projectors. Python + SymPy.
Use python -B forms.py. Exact spacelike transfer, no external data.
"""
from itertools import combinations
from functools import cache
from math import comb
import sympy as s

@cache
def axes(p):return tuple(combinations(range(d),p))
@cache
def idx(p):return {a:i for i,a in enumerate(axes(p))}
@cache
def eye(p):return s.eye(comb(d,p),cls=s.SparseMatrix)
@cache
def g(p):
    return s.SparseMatrix(len(axes(p)),len(axes(p)),{(a,a):(-1 if 0 in I else 1) for a,I in enumerate(axes(p))})
def eps(I,J):return (-1)**sum(i>j for i in I for j in J)
@cache
def star(p):
    t={}
    for a,I in enumerate(axes(p)):
        J=tuple(j for j in range(d) if j not in I)
        t[idx(d-p)[J],a]=eps(I,J)*(-1 if 0 in I else 1)
    return s.SparseMatrix(len(axes(d-p)),len(axes(p)),t)
@cache
def ext(p):
    t={}
    for a,I in enumerate(axes(p)):
        for b,v in enumerate(k):
            if b not in I and v:t[idx(p+1)[tuple(sorted((b,)+I))],a]=s.I*v*eps((b,),I)
    return s.SparseMatrix(len(axes(p+1)),len(axes(p)),t)
def adj(A,p,q):return g(p)*A.H*g(q)
@cache
def cod(p):return adj(ext(p-1),p-1,p)
@cache
def L(p):return cod(p+1)*ext(p)
@cache
def curl(p):return star(p+1)*ext(p)
@cache
def G(p):return (eye(p)+(ext(p-1)*cod(p)/m**2 if p else 0*eye(p)))/(lap+m**2)
def check(p):
    q=d-1-p
    sgn=(-1)**(p*q+1)
    I=eye(p)
    A=curl(p)
    B=adj(A,p,q)
    assert B==sgn*curl(q)
    assert B*A==-L(p)
    assert star(d-p)*star(p)==(-1)**(p*(d-p)+1)*I
    assert adj(star(p),p,d-p)*star(p)==-I
    assert (L(p)+m*m*I)*G(p)==I
    if p:
        longitudinal=ext(p-1)*cod(p)
        assert longitudinal+L(p)==lap*I
        assert G(p)*ext(p-1)==ext(p-1)/m**2
        assert B*A==longitudinal-lap*I
    assert B*G(q)*A/m**2==G(p)-I/m**2
    assert G(q)*A==A*G(p)
    if p==2:assert A*cod(3)==L(d-3)*star(3)
    if p==3:
        assert G(p)==(I+ext(2)*cod(3)/m**2)/(lap+m**2)
        assert G(p)!=I/(lap+m**2)
    if d==6 and p==3:
        # Projection acts on field strength. Moving to the source reverses chirality.
        W=star(3)
        assert W*W==I and adj(W,3,3)==-W
        D=cod(3)
        J=D*W
        assert J==A or J==-A
        def sq(U):return adj(U,3,2)*U
        assert sq((D+J)/2)+sq((D-J)/2)==sq(D)-lap*I/2
    if p==q:
        H=A*(1 if p%2 else s.I)/m
        assert H==adj(H,p,p)
        assert H*H==-L(p)/m**2
        for sign in (-1,1):
            inv=(I+sign*H)*G(p)/2
            assert 2*m**2*(I-sign*H)*inv==I
            assert H*inv==sign*inv-sign*I/(2*m**2)

if __name__=='__main__':
    for d in range(5,12):
        k=(2,3,1)+(0,)*(d-3)
        lap=-k[0]**2+sum(x*x for x in k[1:])
        m=5
        for fn in (axes,idx,eye,g,star,ext,cod,L,curl,G):fn.cache_clear()
        for p in range(min(d-1,5)+1):check(p)
        print('PASS d',d,'ranks 0 to',min(d-1,5),'and duals, full longitudinal inverse and Hodge identities, projection tests where applicable',flush=True)
