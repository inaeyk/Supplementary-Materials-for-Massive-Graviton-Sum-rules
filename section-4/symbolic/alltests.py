"""Exact angular proof for terms four and more orders below the leading grade."""
from extended import generate,D,M,X,Q,O
from packet import generate as base
import sys,time
def at0(f,i):
    return sum((a*D**p*M**q for (p,q,k,l),a in f.to_dict().items() if k==i),0*O)
den=D*(D-1)*(X-D+2)
def bare(a,i):
    return a['full'][i]-M*a['pair'][i]*den/6
import functools
@functools.cache
def derive():
    a=base()
    f=-(D-2)**2*bare(a,4)/a['scalar'][4]
    g=-((D-2)**2*bare(a,6)+at0(a['scalar'][6],0)*f)/at0(a['scalar'][6],1)
    return f,g
def test(a,f,g):
    for i,sv in enumerate(a['scalar']):
        c0=at0(sv,0)
        c1=at0(sv,1)
        assert sv==c0+X*c1
        r=(D-2)**2*bare(a,i)+f*c0+g*c1
        fac=(4*M-3*X)*(X-D+2)
        assert r==fac*(-at0(r,2)/3),(i,str(r)[:120])
def run(t,vel):
    f,g=derive()
    for i in range(1,vel+1):
        z=Q(i,vel+1)
        c=(1-z*z)/(1+z*z)
        s=2*z/(1+z*z)
        a=(generate if 'V' in t else base)(t,c,s,3)
        test(a,f,g)
    print(t,vel,'PASS',round(time.process_time(),2),flush=True)
if __name__=='__main__':
    for t in sys.argv[2:]:run(t,int(sys.argv[1]))
