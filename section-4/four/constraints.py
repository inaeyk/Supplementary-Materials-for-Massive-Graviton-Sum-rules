"""Ward rows on real hard momenta, curvature commutators and inverse.
Run python -B constraints.py. Standard library, SymPy, direct.py.
"""
from direct import dot,add,sub,scale,star,mode
import sympy as s
from itertools import product,combinations

def ward():
    p=(1,0,0,1);k=(1,0,0,-1);q=add(p,k)
    e=(0,1,0,0);f=(0,0,1,0)
    rows=[]
    for h,i,t in [('L','V',2),('P','X',0),('P','V',2)]:
        a=mode(p,e,f,h);b=mode(k,e,f,i)
        C=D=T=(0,)*4
        for (u,x),(v,y) in product(a,b):
            d=dot(x,y);l=dot(x,k);r=dot(y,p);sg=u*v;K=dot(star(p,k,x),y)
            J=scale(d,star(sub(p,k),x,y))
            assert dot(q,J)==2*d*K
            C=add(C,scale(sg*K,add(scale(r,x),scale(l,y))))
            D=add(D,scale(sg,add(scale(dot(q,q),J),scale(dot(q,J),q))))
            T=add(T,scale(2*sg*d*K,q))
        rows.append([C[t],D[t],T[t]])
    print('2q.J Ward matrix C,D,T',rows,'determinant',s.det(s.Matrix(rows)))
    assert s.det(s.Matrix(rows))!=0

def commutators():
    # r factored out. Check every unit tensor E_{mu,a,nu} antisymmetric in the first pair.
    g=[-1,1,1,1];indices=range(4)
    for (a,b),c in product(combinations(indices,2),indices):
        def E(i,j,k):
            return int((i,j,k)==(a,b,c))-int((i,j,k)==(b,a,c))
        def bracket(i,j,*args):
            out=0
            for t,m in enumerate(args):
                if i==m: out+=g[i]*E(*args[:t],j,*args[t+1:])
                if j==m: out-=g[j]*E(*args[:t],i,*args[t+1:])
            return g[i]*g[j]*out
        for v in indices:
            trace=sum(g[a]*E(v,a,a) for a in indices)
            first=sum(bracket(i,j,i,j,v) for i,j in product(indices,repeat=2))
            second=sum(bracket(i,j,v,j,i) for i,j in product(indices,repeat=2))
            assert (first,second)==(2*trace,trace)
    print('Both constant-curvature commutators hold on all 24 unit tensors.')

def response():
    # In the normalized Laurent principal part G=1/q^2, commutation through
    # the Hessian contributes +2r in the g sector.
    x,r,T,t,h,v,J=s.symbols('x r T t h v J')
    D=3*(x-2*r)
    R=J+t*h/x+(v+t*(2*r-(x-r)))*(T+2*h/x)/D
    canon=J-T*t/2+x*(T+2*h/x)*(t+2*v/x)/(6*(x-2*r))
    assert s.cancel(R-canon)==0
    assert s.cancel(R.subs({h:0,v:0})-J+(x-3*r)*T*t/D)==0
    assert s.cancel(R.subs({h:-r*T,v:-r*t})-J+T*t/2-(x-2*r)*T*t/(6*x))==0
    assert s.cancel(R.subs({h:-x*T/2,v:-x*t/2})-J+T*t/2)==0
    assert s.cancel(s.diff(R,h,v)-2/(x*D))==0
    assert s.cancel(R.subs(r,0)-J+T*t/3-(T*v+h*t)/(3*x)-2*h*v/(3*x*x))==0
    print('General response, conserved case, A, improved Einstein, C and flat limit verified.')

if __name__=='__main__':
    ward();commutators();response()
